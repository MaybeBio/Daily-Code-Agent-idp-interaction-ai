"""Evaluation metrics: Q8/Q3, SOV'99, macro F1, RSA PCC/MAE, circular angle MAE, ECE."""
import numpy as np
from scipy import stats
from sklearn.metrics import f1_score

from .constants import SS8_TO_3


def circular_error(pred_deg, true_deg):
    d = np.abs(pred_deg - true_deg) % 360.0
    return np.minimum(d, 360.0 - d)


def ece_score(y, prob, n_bins=15):
    """Expected calibration error of the top-class probability."""
    conf, pred = prob.max(1), prob.argmax(1)
    correct = (pred == y).astype(float)
    edges = np.linspace(0.0, 1.0, n_bins + 1)
    e = 0.0
    for lo, hi in zip(edges[:-1], edges[1:]):
        k = (conf > lo) & (conf <= hi)
        if k.any():
            e += k.mean() * abs(correct[k].mean() - conf[k].mean())
    return float(e)


def _segments(lab, cls):
    segs, start = [], None
    for i, c in enumerate(lab):
        if c == cls and start is None:
            start = i
        if c != cls and start is not None:
            segs.append((start, i - 1))
            start = None
    if start is not None:
        segs.append((start, len(lab) - 1))
    return segs


def sov_counts(obs, pred, classes):
    """Numerator and normalizer of SOV'99 (Zemla et al., 1999) for one sequence.

    Residues labelled -1 (no DSSP label) are never part of a segment.
    """
    num, norm = 0.0, 0
    for c in classes:
        pred_segs = _segments(pred, c)
        for s1 in _segments(obs, c):
            l1 = s1[1] - s1[0] + 1
            overlapping = [s2 for s2 in pred_segs if s2[0] <= s1[1] and s2[1] >= s1[0]]
            if not overlapping:
                norm += l1
                continue
            for s2 in overlapping:
                l2 = s2[1] - s2[0] + 1
                minov = min(s1[1], s2[1]) - max(s1[0], s2[0]) + 1
                maxov = max(s1[1], s2[1]) - min(s1[0], s2[0]) + 1
                delta = min(maxov - minov, minov, l1 // 2, l2 // 2)
                num += (minov + delta) / maxov * l1
                norm += l1
    return num, norm


def sov_score(P, three=False):
    tot_n = tot_d = 0.0
    for idx in _by_sample(P["sample"]).values():
        st = P["struct"][idx]
        y, p = P["y_ss8"][idx], P["pred8"][idx]
        if three:
            y = np.where(st, SS8_TO_3[np.clip(y, 0, 7)], -1)
            p = np.where(st, SS8_TO_3[p], -1)
            classes = range(3)
        else:
            y, p, classes = np.where(st, y, -1), np.where(st, p, -1), range(8)
        n, d = sov_counts(list(y), list(p), classes)
        tot_n += n
        tot_d += d
    return 100.0 * tot_n / max(tot_d, 1)


def _by_sample(sample):
    order = np.argsort(sample, kind="stable")
    keys, starts = np.unique(sample[order], return_index=True)
    return {k: order[s:e] for k, s, e in zip(keys, starts, list(starts[1:]) + [len(order)])}


def compute_metrics(P, with_sov=True, n_bins=15):
    """P: per-residue prediction dict from train.predict()."""
    st, an = P["struct"], P["angle"]
    y8, p8 = P["y_ss8"][st], P["pred8"][st]
    M = {
        "Q8": float((y8 == p8).mean()),
        "Q3": float((SS8_TO_3[y8] == SS8_TO_3[p8]).mean()),
        "F1_macro": float(f1_score(y8, p8, average="macro", labels=range(8), zero_division=0)),
        "ECE": ece_score(y8, P["prob"][st], n_bins),
    }
    if with_sov:
        M["SOV8"] = sov_score(P)
        M["SOV3"] = sov_score(P, three=True)
    # task ablations without some heads simply skip those metrics
    if "rsa" in P:
        yr, pr = P["y_rsa"][st], P["rsa"][st]
        M["RSA_PCC"] = float(stats.pearsonr(yr, pr)[0]) if len(yr) > 1 and yr.std() > 0 else float("nan")
        M["RSA_MAE"] = float(np.abs(yr - pr).mean())
    for t in ("phi", "psi"):
        if t in P:
            M[f"{t}_MAE"] = float(circular_error(P[t][an], P[f"y_{t}"][an]).mean())
    return M


def subset(P, idx):
    n = len(P["sample"])
    return {k: (v[idx] if isinstance(v, np.ndarray) and len(v) == n else v) for k, v in P.items()}


def per_unit_metrics(P, unit_of_sample, min_struct=1):
    """Residue-level metrics computed separately for every unit (protein or cluster).

    unit_of_sample maps a sample index to its unit; returns {unit: metrics}.
    """
    units = np.array([unit_of_sample[s] for s in P["sample"]])
    out = {}
    for u in np.unique(units):
        Pu = subset(P, np.where(units == u)[0])
        if Pu["struct"].sum() < min_struct:
            continue
        out[u] = compute_metrics(Pu, with_sov=False)
    return out


KEY_METRICS = ["Q8", "Q3", "SOV8", "SOV3", "F1_macro", "RSA_PCC", "RSA_MAE", "phi_MAE", "psi_MAE", "ECE"]
LOWER_IS_BETTER = {"RSA_MAE", "phi_MAE", "psi_MAE", "ECE"}
