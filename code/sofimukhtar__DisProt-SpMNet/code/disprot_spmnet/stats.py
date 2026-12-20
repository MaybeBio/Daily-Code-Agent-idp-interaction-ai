"""Paired model comparisons: unit-level block bootstrap, Wilcoxon / t-tests and BH-FDR.

A "unit" is a test protein (accession-grouped split) or a test sequence cluster (cluster
split). Every resample draws units with replacement and keeps all of their regions,
windows and residues together.
"""
import warnings

import numpy as np
from scipy import stats

from .constants import SS8_TO_3
from .metrics import circular_error

BOOT_METRICS = ["Q8", "Q3", "RSA_PCC", "phi_MAE", "psi_MAE"]


def unit_sufficient_stats(P, unit_of_sample, units):
    """Per-unit sums from which the five residue-weighted metrics can be recombined."""
    u_res = np.array([unit_of_sample[s] for s in P["sample"]])
    pos = {u: k for k, u in enumerate(units)}
    ui = np.array([pos[u] for u in u_res])
    n_units = len(units)

    def add(values, mask):
        return np.bincount(ui[mask], weights=values[mask].astype(np.float64), minlength=n_units)

    st, an = P["struct"], P["angle"]
    y8, p8 = np.clip(P["y_ss8"], 0, 7), P["pred8"]
    x, y = P["rsa"].astype(np.float64), P["y_rsa"].astype(np.float64)
    ones = np.ones(len(ui))
    return dict(
        n_st=add(ones, st), q8=add((y8 == p8).astype(float), st), q3=add((SS8_TO_3[y8] == SS8_TO_3[p8]).astype(float), st),
        sx=add(x, st), sy=add(y, st), sxx=add(x * x, st), syy=add(y * y, st), sxy=add(x * y, st),
        n_an=add(ones, an), phi=add(circular_error(P["phi"], P["y_phi"]), an),
        psi=add(circular_error(P["psi"], P["y_psi"]), an))


def metrics_from_stats(S, w):
    """Residue-weighted metrics for a resample given unit weights w (counts of each unit)."""
    t = {k: float(np.dot(w, v)) for k, v in S.items()}
    n = max(t["n_st"], 1.0)
    cov = t["sxy"] / n - t["sx"] * t["sy"] / n ** 2
    vx = t["sxx"] / n - (t["sx"] / n) ** 2
    vy = t["syy"] / n - (t["sy"] / n) ** 2
    pcc = cov / np.sqrt(vx * vy) if vx > 0 and vy > 0 else np.nan
    na = max(t["n_an"], 1.0)
    return {"Q8": t["q8"] / n, "Q3": t["q3"] / n, "RSA_PCC": pcc, "phi_MAE": t["phi"] / na, "psi_MAE": t["psi"] / na}


def block_bootstrap_diff(preds_a, preds_b, unit_of_sample, n_boot=1000, seed=0):
    """Paired difference B - A with a unit-level block bootstrap.

    preds_a / preds_b: lists of prediction dicts, one per training seed, on the same test set.
    The metric of each model is averaged over its seeds inside every resample.
    Returns {metric: (observed difference, ci_low, ci_high)}.
    """
    units = sorted({unit_of_sample[s] for s in np.unique(preds_a[0]["sample"])})
    SA = [unit_sufficient_stats(P, unit_of_sample, units) for P in preds_a]
    SB = [unit_sufficient_stats(P, unit_of_sample, units) for P in preds_b]

    def diff(w):
        ma = [metrics_from_stats(S, w) for S in SA]
        mb = [metrics_from_stats(S, w) for S in SB]
        return {k: np.mean([m[k] for m in mb]) - np.mean([m[k] for m in ma]) for k in BOOT_METRICS}

    observed = diff(np.ones(len(units)))
    rng = np.random.default_rng(seed)
    draws = {k: [] for k in BOOT_METRICS}
    for _ in range(n_boot):
        w = np.bincount(rng.integers(0, len(units), len(units)), minlength=len(units)).astype(float)
        for k, v in diff(w).items():
            draws[k].append(v)
    return {k: (observed[k], *np.nanpercentile(draws[k], [2.5, 97.5])) for k in BOOT_METRICS}


def seed_averaged_unit_metrics(preds, unit_of_sample):
    """{metric: {unit: value averaged over seeds}} using the per-unit sufficient statistics."""
    units = sorted({unit_of_sample[s] for s in np.unique(preds[0]["sample"])})
    per_seed = []
    for P in preds:
        S = unit_sufficient_stats(P, unit_of_sample, units)
        rows = []
        for k in range(len(units)):
            w = np.zeros(len(units))
            w[k] = 1.0
            rows.append(metrics_from_stats(S, w))
        per_seed.append(rows)
    out = {}
    for m in BOOT_METRICS:
        vals = np.array([[row[m] for row in rows] for rows in per_seed], dtype=float)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)   # units without any angle residue
            out[m] = dict(zip(units, np.nanmean(vals, 0)))
    return out


def paired_unit_tests(preds_a, preds_b, unit_of_sample):
    """Paired Wilcoxon signed-rank and paired t-test across units on seed-averaged metrics.

    Units where a metric is undefined for either model (e.g. RSA PCC from too few residues,
    or no residue with angles) are left out of that metric's tests.
    """
    ua = seed_averaged_unit_metrics(preds_a, unit_of_sample)
    ub = seed_averaged_unit_metrics(preds_b, unit_of_sample)
    out = {}
    for m in BOOT_METRICS:
        keys = [u for u in ua[m] if np.isfinite(ua[m][u]) and np.isfinite(ub[m].get(u, np.nan))]
        a = np.array([ua[m][u] for u in keys])
        b = np.array([ub[m][u] for u in keys])
        d = b - a
        if len(d) < 2 or np.allclose(d, 0):
            out[m] = dict(n_units=len(d), mean_diff=float(d.mean()) if len(d) else np.nan,
                          wilcoxon_p=1.0, ttest_p=1.0)
            continue
        out[m] = dict(n_units=len(d), mean_diff=float(d.mean()),
                      wilcoxon_p=float(stats.wilcoxon(b, a).pvalue),
                      ttest_p=float(stats.ttest_rel(b, a).pvalue))
    return out


def benjamini_hochberg(pvalues):
    p = np.asarray(pvalues, dtype=float)
    n = len(p)
    order = np.argsort(p)
    ranked = p[order] * n / np.arange(1, n + 1)
    adj = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.clip(adj, 0, 1)
    return out
