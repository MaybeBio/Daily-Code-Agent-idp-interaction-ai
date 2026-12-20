"""One-dimensional, mask-aware splenic processing mechanism (SpM) and the SE control block."""
import torch
import torch.nn as nn

from .layers import ChannelLN, masked_mean_std


class SpM1D(nn.Module):
    """SpM block for [B, C, L] sequence features.

    channel screening -> local screening -> reliability map R -> uncertainty u
    -> inspection of X * u -> fusion of [X * R ; Z] -> Y = X + alpha * (F - X)

    The keyword switches turn single components off for the ablation runs; with the
    defaults the block is the full SpM used in DisProt-SpMNet.
    """

    def __init__(self, channels, reduction=8, kernel=3, init_alpha=0.1,
                 use_channel=True, use_local=True, use_inspection=True, use_std=True,
                 uncertainty_weighting=True, learn_alpha=True, gated=True):
        super().__init__()
        c = channels
        h = max(c // reduction, 16)
        self.use_channel = use_channel
        self.use_local = use_local
        self.use_inspection = use_inspection
        self.use_std = use_std
        self.uncertainty_weighting = uncertainty_weighting
        self.gated = gated

        # channel screening: [mu ; s] -> Linear(2C, h) -> GELU -> Linear(h, C) -> sigmoid
        stats_dim = 2 * c if use_std else c
        self.channel_screen = nn.Sequential(nn.Linear(stats_dim, h), nn.GELU(), nn.Linear(h, c), nn.Sigmoid())
        # local screening: depthwise conv (k = 3, zero padding of one residue) -> LN_c -> GELU -> 1x1 to one channel
        self.local_screen = nn.Sequential(
            nn.Conv1d(c, c, kernel, padding=kernel // 2, groups=c, bias=False),
            ChannelLN(c), nn.GELU(), nn.Conv1d(c, 1, 1), nn.Sigmoid())
        # reliability map: 1x1 conv on [X ; r_loc] -> LN_c -> sigmoid, then gated by r_ch
        self.reliability = nn.Sequential(nn.Conv1d(c + 1, c, 1, bias=False), ChannelLN(c), nn.Sigmoid())
        # inspection branch: depthwise conv -> LN_c -> GELU -> pointwise conv -> LN_c -> GELU
        self.inspection = nn.Sequential(
            nn.Conv1d(c, c, kernel, padding=kernel // 2, groups=c, bias=False), ChannelLN(c), nn.GELU(),
            nn.Conv1d(c, c, 1, bias=False), ChannelLN(c), nn.GELU())
        # fusion: 1x1 conv on [X * R ; Z] -> LN_c -> GELU
        self.fusion = nn.Sequential(nn.Conv1d(2 * c, c, 1, bias=False), ChannelLN(c), nn.GELU())

        alpha = torch.tensor(float(init_alpha))
        if learn_alpha:
            self.alpha = nn.Parameter(alpha)
        else:
            self.register_buffer("alpha", alpha)

    def forward(self, x, m, return_aux=False):
        # x: [B, C, L], m: [B, 1, L]
        x = x * m
        b, c, l = x.shape

        if not self.gated:
            # control block: same convolutions and fusion, no screening and no gating
            z = self.inspection(x) * m if self.use_inspection else torch.zeros_like(x)
            y = (x + self.alpha * (self.fusion(torch.cat([x, z], 1)) - x)) * m
            return (y, {}) if return_aux else y

        if self.use_channel:
            mean, std = masked_mean_std(x, m)
            stats = torch.cat([mean, std], 1) if self.use_std else mean
            r_ch = self.channel_screen(stats).view(b, c, 1)
        else:
            r_ch = x.new_ones(b, c, 1)

        r_loc = self.local_screen(x) if self.use_local else x.new_ones(b, 1, l)
        rel = self.reliability(torch.cat([x, r_loc], 1)) * r_ch      # R in (0, 1)^{C x L}
        u = 1.0 - rel.mean(1, keepdim=True)                           # [B, 1, L]

        if self.use_inspection:
            z = self.inspection(x * u if self.uncertainty_weighting else x) * m
        else:
            z = torch.zeros_like(x)
        f = self.fusion(torch.cat([x * rel, z], 1))
        y = (x + self.alpha * (f - x)) * m

        if return_aux:
            return y, {"reliability": rel * m, "uncertainty": u * m, "local": r_loc * m, "channel": r_ch}
        return y


class SE1D(nn.Module):
    """Squeeze-and-excitation with masked average pooling (control block)."""

    def __init__(self, channels, reduction=8):
        super().__init__()
        h = max(channels // reduction, 16)
        self.excite = nn.Sequential(nn.Linear(channels, h), nn.ReLU(), nn.Linear(h, channels), nn.Sigmoid())

    def forward(self, x, m, return_aux=False):
        mean, _ = masked_mean_std(x * m, m)
        y = x * self.excite(mean).unsqueeze(-1) * m
        return (y, {}) if return_aux else y


# block names used in the experiment definitions
BLOCK_KWARGS = {
    "spm": {},
    "spm_nogate": {"gated": False},
    "spm_no_channel": {"use_channel": False},
    "spm_no_local": {"use_local": False},
    "spm_no_inspection": {"use_inspection": False},
    "spm_no_std": {"use_std": False},
    "spm_no_uncertainty_weighting": {"uncertainty_weighting": False},
    "spm_fixed_alpha_1": {"init_alpha": 1.0, "learn_alpha": False},
    "spm_fixed_alpha_0.1": {"init_alpha": 0.1, "learn_alpha": False},
}


def make_block(kind, channels, reduction=8, kernel=3, init_alpha=0.1):
    if kind is None:
        return None
    if kind == "se":
        return SE1D(channels, reduction)
    if kind not in BLOCK_KWARGS:
        raise ValueError(f"unknown block type: {kind}")
    kw = dict(reduction=reduction, kernel=kernel, init_alpha=init_alpha)
    kw.update(BLOCK_KWARGS[kind])
    return SpM1D(channels, **kw)
