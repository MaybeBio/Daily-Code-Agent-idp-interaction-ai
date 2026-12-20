"""ProteinLM backbone and DisProt-SpMNet.

FC (in -> 256) -> Conv1d(k=9) + residual + LayerNorm -> [SpM A] -> 2-layer BiLSTM (256 per direction)
-> concat with its input (768) -> [SpM B] -> four task MLPs (768 -> 512 -> 256 -> d_t).
"""
import torch
import torch.nn as nn
import torch.nn.functional as F
from torch.nn.utils.rnn import pack_padded_sequence, pad_packed_sequence

from .spm import make_block

TASK_OUTPUTS = {"ss8": 8, "rsa": 1, "phi": 2, "psi": 2}


class MultiTaskNet(nn.Module):
    """arch: 'cnn_bilstm' (ProteinLM), 'only_fc' (ProteinLM*), 'fc_cnn', 'fc_bilstm'.
    block / block_positions: which block ('spm', 'se', ...) goes after the CNN (A) and/or
    after the BiLSTM concatenation (B)."""

    def __init__(self, in_dim=1024, arch="cnn_bilstm", block=None, block_positions=("A", "B"),
                 hidden=256, cnn_kernel=9, lstm_hidden=256, lstm_layers=2, head_dims=(512, 256),
                 dropout=0.3, spm_reduction=8, spm_kernel=3, spm_init_alpha=0.1, tasks=None):
        super().__init__()
        if arch not in ("cnn_bilstm", "only_fc", "fc_cnn", "fc_bilstm"):
            raise ValueError(f"unknown architecture: {arch}")
        self.arch = arch
        self.use_cnn = arch in ("cnn_bilstm", "fc_cnn")
        self.use_lstm = arch in ("cnn_bilstm", "fc_bilstm")
        self.tasks = dict(tasks or TASK_OUTPUTS)

        self.fc = nn.Linear(in_dim, hidden)
        self.drop = nn.Dropout(dropout)
        if self.use_cnn:
            self.cnn = nn.Conv1d(hidden, hidden, cnn_kernel, padding=cnn_kernel // 2)
            self.norm = nn.LayerNorm(hidden)
        if self.use_lstm:
            self.bilstm = nn.LSTM(hidden, lstm_hidden, num_layers=lstm_layers, batch_first=True,
                                  bidirectional=True, dropout=dropout if lstm_layers > 1 else 0.0)
        feat = hidden + (2 * lstm_hidden if self.use_lstm else 0)
        self.feat_dim = feat

        spm_kw = dict(reduction=spm_reduction, kernel=spm_kernel, init_alpha=spm_init_alpha)
        self.block_a = make_block(block, hidden, **spm_kw) if "A" in block_positions else None
        self.block_b = make_block(block, feat, **spm_kw) if "B" in block_positions else None

        def mlp(out_dim):
            dims, layers = [feat, *head_dims], []
            for a, b in zip(dims[:-1], dims[1:]):
                layers += [nn.Linear(a, b), nn.ReLU(), nn.Dropout(dropout)]
            return nn.Sequential(*layers, nn.Linear(dims[-1], out_dim))

        self.heads = nn.ModuleDict({t: mlp(d) for t, d in self.tasks.items()})

    def _bilstm(self, h, mask):
        # packed sequences, so padding never reaches the backward direction
        lengths = mask.sum(1).clamp_min(1).cpu()
        packed = pack_padded_sequence(h, lengths, batch_first=True, enforce_sorted=False)
        out, _ = self.bilstm(packed)
        out, _ = pad_packed_sequence(out, batch_first=True, total_length=h.shape[1])
        return out

    def forward(self, x, mask, return_aux=False):
        """x: [B, L, in_dim], mask: [B, L] (bool or 0/1). Returns a dict of raw head outputs."""
        mask_f = mask.to(x.dtype)
        m = mask_f.unsqueeze(1)                                       # [B, 1, L]
        aux = {}

        h = self.drop(F.relu(self.fc(x)))                             # H1
        if self.use_cnn:
            c = self.cnn((h * mask_f.unsqueeze(-1)).transpose(1, 2)).transpose(1, 2)
            h = F.relu(self.norm(h + c))                              # H2
        if self.block_a is not None:
            ha, a = self.block_a(h.transpose(1, 2), m, return_aux=True)
            h = ha.transpose(1, 2)
            aux["A"] = a

        feat = torch.cat([self._bilstm(h, mask), h], -1) if self.use_lstm else h   # H3
        if self.block_b is not None:
            fb, a = self.block_b(feat.transpose(1, 2), m, return_aux=True)
            feat = fb.transpose(1, 2)
            aux["B"] = a
        feat = self.drop(feat)

        out = {}
        for t, head in self.heads.items():
            y = head(feat)
            if t == "rsa":
                y = torch.sigmoid(y).squeeze(-1)
            elif t in ("phi", "psi"):
                y = torch.tanh(y)                                     # (sin, cos)
            out[t] = y                                                # ss8: logits
        return (out, aux) if return_aux else out


def count_parameters(model):
    return sum(p.numel() for p in model.parameters() if p.requires_grad)


def spm_alphas(model):
    """Current residual scales of the SpM blocks (None where a block is absent)."""
    out = {}
    for name in ("block_a", "block_b"):
        blk = getattr(model, name, None)
        out[name[-1].upper()] = float(blk.alpha) if blk is not None and hasattr(blk, "alpha") else None
    return out
