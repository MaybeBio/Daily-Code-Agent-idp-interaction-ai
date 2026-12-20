import torch.nn.functional as F


def masked_mse(pred, target, mask):
    # pred/target: [B, L] or [B, L, 2]; mask: [B, L]
    err = (pred - target) ** 2
    if err.dim() == 3:
        err = err.mean(-1)          # average over the sin and cos components
    m = mask.to(err.dtype)
    return (err * m).sum() / m.sum().clamp_min(1.0)


def multitask_loss(out, batch, weights):
    """Weighted sum of the task losses; each task only sees residues with a valid label.

    SS8 cross-entropy and RSA use residues with DSSP labels, the angle losses use residues
    with defined phi/psi. Angles are compared as (sin, cos) pairs.
    """
    parts = {}
    if "ss8" in out:
        parts["ss8"] = F.cross_entropy(out["ss8"].float().reshape(-1, out["ss8"].shape[-1]),
                                       batch["ss8"].reshape(-1), ignore_index=-100)
    if "rsa" in out:
        parts["rsa"] = masked_mse(out["rsa"].float(), batch["rsa"], batch["struct"])
    for t in ("phi", "psi"):
        if t in out:
            parts[t] = masked_mse(out[t].float(), batch[t], batch["angle"])
    total = sum(weights.get(k, 0.0) * v for k, v in parts.items())
    return total, {k: float(v.detach()) for k, v in parts.items()}
