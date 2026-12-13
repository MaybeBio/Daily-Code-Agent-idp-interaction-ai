#!/usr/bin/env python3
"""Recompute two-sided probe summaries without overwriting accepted-paper results.

Reads the original per-region outcomes; does not refit probes or change thresholds.
Outputs a separate, reviewable evidence snapshot for the camera-ready manuscript.
"""
import importlib.util
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "outputs" / "camera_ready"
SPEC = importlib.util.spec_from_file_location("comparisons", ROOT / "scripts/18_rebuild_paired.py")
COMPARISONS = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(COMPARISONS)


def f1(hit, tp, fp):
    recall = hit.mean(axis=-1)
    positives = tp.sum(axis=-1)
    precision = positives / (positives + fp + 1e-10)
    return 2 * precision * recall / (precision + recall + 1e-10)


def paired(ref, cmp, n_boot=10000, seed=0):
    def load(path):
        with np.load(path, allow_pickle=False) as z:
            keys = list(zip(z["uid"].tolist(), z["start"].tolist(), z["end"].tolist()))
            if len(set(keys)) != len(keys):
                raise ValueError(f"Duplicate region identifiers: {path}")
            return keys, z["hit"], z["tp"], int(z["fp"][0])

    kr, hr, tr, fr = load(ref)
    kc, hc, tc, fc = load(cmp)
    if set(kr) != set(kc) or len(kr) < 2:
        raise ValueError("Paired comparison requires the same biological regions")
    idx = {key: i for i, key in enumerate(kc)}
    order = [idx[key] for key in kr]
    hc, tc = hc[order], tc[order]
    # Match the original scripts' sorted biological region order and random draws.
    order = sorted(range(len(kr)), key=lambda i: kr[i])
    hr, tr, hc, tc = hr[order], tr[order], hc[order], tc[order]
    rng = np.random.default_rng(seed)
    gaps = np.empty(n_boot)
    for i in range(n_boot):
        j = rng.integers(0, len(kr), len(kr))
        gaps[i] = f1(hc[j], tc[j], fc) - f1(hr[j], tr[j], fr)
    # Inclusive tails handle ties; the +1 convention avoids reporting p=0.
    p = min(1.0, 2 * (min(int((gaps <= 0).sum()), int((gaps >= 0).sum())) + 1) / (n_boot + 1))
    lo, hi = np.percentile(gaps, [2.5, 97.5])
    return {
        "ref_f1": float(f1(hr, tr, fr)), "cmp_f1": float(f1(hc, tc, fc)),
        "gap": float(f1(hc, tc, fc) - f1(hr, tr, fr)),
        "ci95": [float(lo), float(hi)], "p_boot_two_sided": p,
        "ci_excludes_zero": bool(lo > 0 or hi < 0),
        "n_regions": len(kr), "n_proteins": len({k[0] for k in kr}),
        "n_boot": n_boot, "seed": seed,
    }


def main():
    results = {}
    for label, ref, cmp, axis, filename in COMPARISONS.COMPARISONS:
        rp = ROOT / "outputs/probe/regions" / f"{ref}_{axis}.npz"
        cp = ROOT / "outputs/probe/regions" / f"{cmp}_{axis}.npz"
        if not rp.exists() or not cp.exists():
            raise FileNotFoundError(f"Missing region dump for {label}")
        value = paired(rp, cp)
        archived = json.loads((ROOT / "outputs/probe" / filename).read_text())
        if abs(value["gap"] - archived["gap"]) > 0.00011:
            raise ValueError(f"Point estimate no longer matches archived result: {label}")
        value.update(label=label, ref=str(rp.relative_to(ROOT)), cmp=str(cp.relative_to(ROOT)))
        results[filename.removesuffix(".json")] = value
        print(f"{filename}: gap={value['gap']:+.4f}, two-sided tail={value['p_boot_two_sided']:.4f}")
    OUT.mkdir(parents=True, exist_ok=True)
    payload = {
        "method": "Paired percentile bootstrap over fixed out-of-fold region outcomes; background false positives fixed. Two-sided tail fraction with inclusive tails and +1 correction; exploratory, unadjusted for multiple comparisons.",
        "probe_comparisons": results,
        "sae_note": "SAE bootstrap draws are unavailable locally; retain their 95% CIs and omit one-sided p-values from the revised manuscript.",
    }
    (OUT / "evidence.json").write_text(json.dumps(payload, indent=2) + "\n")


if __name__ == "__main__":
    main()
