import torch
import torch.nn as nn


class ChannelLN(nn.Module):
    """LayerNorm over channels at every position of a [B, C, L] tensor.

    Used instead of BatchNorm so that padded positions never enter any statistics.
    """

    def __init__(self, channels):
        super().__init__()
        self.ln = nn.LayerNorm(channels)

    def forward(self, x):
        return self.ln(x.transpose(1, 2)).transpose(1, 2)


def masked_mean_std(x, m, eps=1e-5):
    """Mean and standard deviation of each channel over the valid positions.

    x: [B, C, L], m: [B, 1, L] with 1 for real residues.
    """
    n = m.sum(-1).clamp_min(1.0)                       # [B, 1]
    mean = (x * m).sum(-1) / n                         # [B, C]
    var = (((x - mean.unsqueeze(-1)) ** 2) * m).sum(-1) / n
    return mean, torch.sqrt(var + eps)
