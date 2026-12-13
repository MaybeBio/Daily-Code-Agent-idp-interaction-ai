"""
model.py — ML stage 2 (option A): a physics-structured sequence model of the temperature response.

The network reads the sequence and outputs, for each force field, a smooth curve ln<Rg>(T) and the two 300 K forcing
covariances. The susceptibility is not a separate output but the analytic temperature derivative of that curve,
    ln Rg(T) = a0 + a1 tau + a2 tau^2,   tau = (T - 300 K) / 20 K,
    chi(T)   = 100 d ln Rg / dT = 5 (a1 + 2 a2 tau)        (% per K),
so values (ln Rg at 5 temperatures) and derivatives (fluctuation-response chi at 5 temperatures) constrain one function,
which is the Sobolev idea. The calibrated slope is then assembled with the analytic strengths,
    s = chi(300) + gamma_tea * tea + gamma_h * hyd.

Trunk: one-hot residues plus charge, hydropathy and CALVADOS-2 stickiness per residue -> dilated residual 1D CNN ->
masked mean and attention pooling, concatenated with log length -> shared MLP; a learned force-field embedding conditions
the heads (C = CALVADOS-2, R = Mpipi-Recharged, G = Mpipi-GG).
"""
import math

import torch
import torch.nn as nn
import torch.nn.functional as F

AA = 'ACDEFGHIKLMNPQRSTVWY'
CHARGE = dict(D=-1, E=-1, K=1, R=1)
KD = dict(A=1.8, R=-4.5, N=-3.5, D=-3.5, C=2.5, Q=-3.5, E=-3.5, G=-0.4, H=-3.2, I=4.5, L=3.8, K=-3.9, M=1.9, F=2.8,
          P=-1.6, S=-0.8, T=-0.7, W=-0.9, Y=-1.3, V=4.2)
FFS = {'C': 0, 'R': 1, 'G': 2}
TEMPS = [278, 288, 300, 310, 320]
TAU = torch.tensor([(t - 300) / 20 for t in TEMPS])


def residue_table(lambdas):
    """(21, 23) lookup: row 0 is padding; one-hot, charge, scaled hydropathy, stickiness."""
    tab = torch.zeros(len(AA) + 1, len(AA) + 3)
    for i, a in enumerate(AA, start=1):
        tab[i, i - 1] = 1.0
        tab[i, 20] = CHARGE.get(a, 0)
        tab[i, 21] = (KD[a] + 4.5) / 9.0
        tab[i, 22] = lambdas[a]
    return tab


def encode(seq):
    return torch.tensor([AA.index(a) + 1 for a in seq], dtype=torch.long)


class Block(nn.Module):
    def __init__(self, h, d):
        super().__init__()
        self.conv = nn.Conv1d(h, h, 5, padding=2 * d, dilation=d)
        self.norm = nn.GroupNorm(8, h)

    def forward(self, x, m):
        return x + F.gelu(self.norm(self.conv(x * m))) * m


class ResponseNet(nn.Module):
    def __init__(self, lambdas, hidden=128, dilations=(1, 2, 4, 8, 16), ff_dim=8, dropout=0.1, free_chi=False,
                 n_global=0, n_aux=0, attn_layers=0):
        super().__init__()
        # options (defaults reproduce the original model): n_global descriptors fused into the pooled vector;
        # n_aux auxiliary targets from a separate head; attn_layers transformer layers after the CNN (pairwise terms)
        self.n_global, self.n_aux = n_global, n_aux
        self.attn = (nn.TransformerEncoder(nn.TransformerEncoderLayer(hidden, 4, 2 * hidden, dropout, batch_first=True,
                                                                      norm_first=True), attn_layers)
                     if attn_layers else None)
        self.aux = nn.Linear(128, n_aux) if n_aux else None
        self.free_chi = free_chi              # ablation: chi from its own head, not the derivative of ln Rg(T)
        self.chi_head = nn.Linear(128, len(TEMPS)) if free_chi else None
        self.register_buffer('tab', residue_table(lambdas))
        self.inp = nn.Conv1d(self.tab.shape[1], hidden, 1)
        self.blocks = nn.ModuleList(Block(hidden, d) for d in dilations)
        self.att = nn.Conv1d(hidden, 1, 1)
        self.ff = nn.Embedding(len(FFS), ff_dim)
        self.mlp = nn.Sequential(nn.Linear(2 * hidden + 1 + ff_dim + n_global, 256), nn.GELU(), nn.Dropout(dropout),
                                 nn.Linear(256, 128), nn.GELU())
        self.curve = nn.Linear(128, 3)        # a0, a1, a2 of ln Rg(T)
        self.comp = nn.Linear(128, 2)         # hyd, tea at 300 K

    def forward(self, tok, ff, g=None):
        m = (tok > 0).float().unsqueeze(1)                        # (B, 1, L)
        x = self.tab[tok].transpose(1, 2)                         # (B, 23, L)
        x = self.inp(x) * m
        for b in self.blocks:
            x = b(x, m)
        if self.attn is not None:
            x = self.attn(x.transpose(1, 2), src_key_padding_mask=(tok == 0)).transpose(1, 2) * m
        n = m.sum(-1).clamp(min=1)
        mean = (x * m).sum(-1) / n
        w = self.att(x).masked_fill(m == 0, -1e9).softmax(-1)
        att = (x * w).sum(-1)
        z = torch.cat([mean, att, torch.log(n), self.ff(ff)] + ([g] if self.n_global else []), -1)
        h = self.mlp(z)
        a = self.curve(h)
        tau = TAU.to(a.device)
        lnrg = a[:, :1] + a[:, 1:2] * tau + a[:, 2:3] * tau ** 2  # (B, 5)
        chi = self.chi_head(h) if self.free_chi else 5.0 * (a[:, 1:2] + 2 * a[:, 2:3] * tau)   # (B, 5), % per K
        hyd, tea = self.comp(h).unbind(-1)
        out = {'lnRg': lnrg, 'chi': chi, 'hyd': hyd, 'tea': tea}
        if self.aux is not None:
            out['aux'] = self.aux(h)
        return out


def masked_mse(pred, target, weight=None):
    """mean of weight * (pred - target)^2 over entries where target is finite; 0 if none."""
    ok = torch.isfinite(target)
    if not ok.any():
        return pred.sum() * 0.0
    w = torch.ones_like(target) if weight is None else weight
    return (w[ok] * (pred[ok] - target[ok]) ** 2).sum() / ok.sum()


# Typical label spreads over the BENDER chains (SD across chains), for putting the terms on one scale if wanted:
# ln Rg 0.34; chi 0.057 (C), 0.15 (R), 0.076 (G) % per K; hyd 0.087 (C), 0.39 (R); tea 0.0030 (C), 0.012 (R).
# Median chi SE 0.016 (C), 0.019 (R), 0.013 (G), so chi labels carry noise of about a quarter of their spread.
SCALE = {'lnRg': 0.34, 'chi': 0.08, 'hyd': 0.2, 'tea': 0.006}


def sobolev_loss(out, batch, cfg):
    """Training loss: values (ln Rg), derivatives (chi) and the 300 K forcing covariances, each only where labelled.

    Available: out[k] and batch[k] for k in lnRg (B, 5), chi (B, 5), hyd (B,), tea (B,), all NaN where unlabelled;
    batch['chise'] (B, 5) is the standard error of each chi label; masked_mse(pred, target, weight) ignores NaNs.
    """
    # every term is divided by its typical spread, so each counts in units of "how far off, relative to the variation
    # between chains"; chi errors are also weighted by label precision (inverse variance relative to the median SE,
    # clipped to 0.25-4 so a few very precise or very noisy chains cannot dominate)
    se = batch['chise']
    w_chi = ((0.016 / se.clamp(min=1e-4)) ** 2).clamp(0.25, 4.0)
    w_chi = torch.where(torch.isfinite(w_chi), w_chi, torch.ones_like(w_chi))
    l_val = masked_mse(out['lnRg'] / SCALE['lnRg'], batch['lnRg'] / SCALE['lnRg'])
    l_der = masked_mse(out['chi'] / SCALE['chi'], batch['chi'] / SCALE['chi'], w_chi)
    l_comp = (masked_mse(out['hyd'] / SCALE['hyd'], batch['hyd'] / SCALE['hyd'])
              + masked_mse(out['tea'] / SCALE['tea'], batch['tea'] / SCALE['tea']))
    # ln Rg mainly regularises the curve (sizes are easy, mostly length); the scored slope is built from chi and the
    # components, so those carry full weight
    loss = cfg.get('w_val', 0.5) * l_val + cfg.get('w_der', 1.0) * l_der + cfg.get('w_comp', 1.0) * l_comp
    if 'aux' in out and 'aux' in batch:              # auxiliary targets are z-scored, so no scale is needed
        loss = loss + cfg.get('w_aux', 0.5) * masked_mse(out['aux'], batch['aux'])
    return loss, {'val': l_val.item(), 'der': l_der.item(), 'comp': l_comp.item()}


def n_params(model):
    return sum(p.numel() for p in model.parameters() if p.requires_grad) / 1e6


if __name__ == '__main__':
    lam = {a: 0.5 for a in AA}
    net = ResponseNet(lam)
    tok = nn.utils.rnn.pad_sequence([encode('MEEPQSDPSV' * 9), encode('GSGS' * 5)], batch_first=True)
    out = net(tok, torch.tensor([0, 1]))
    print({k: tuple(v.shape) for k, v in out.items()}, f'{n_params(net):.2f}M parameters', math.isfinite(out['chi'].sum().item()))
