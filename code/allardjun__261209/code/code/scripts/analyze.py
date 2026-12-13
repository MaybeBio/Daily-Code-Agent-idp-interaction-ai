"""Analyse the long runs made by scripts/run_all.sh and make the report figures.

  free      Free Hst5 chain: Rg from both pipelines vs experiment.
            The CALVADOS run is analysed with CALVADOS's own tools (MDAnalysis + BlockAnalysis),
            the ab initio run with numpy and our own blocking.
  crosscheck  Anchored chain at the default charge density: CALVADOS pipeline vs ab initio pipeline.
  sweep     Anchored chain vs cylinder surface charge density.

Usage: uv run python scripts/analyze.py [part ...]   (default: all)
"""

import json
import sys

import numpy as np

from anchored_idp import analysis as an
from anchored_idp import physics
from anchored_idp import plotting as pl
from anchored_idp.config import HST5_RG_EXP
from anchored_idp.io import REPO_ROOT, REPORT_FIGURES, output_root
from anchored_idp.run import load

RUNS = output_root() / "runs"
DATA = REPO_ROOT / "reports" / "data"
RESULTS = DATA / "results.json"
CONTACT_H = 0.8  # nm; a bead counts as touching the cylinder when its centre is within this height.
SWEEP = [
    (0.0, "sweep_s+0.00"),
    (-0.1, "sweep_s-0.10"),
    (-0.2, "anchored_abinitio_s-0.20"),
    (-0.3, "sweep_s-0.30"),
    (-0.5, "sweep_s-0.50"),
    (-0.75, "sweep_s-0.75"),
]


def rg_calvados_tools(tag: str) -> np.ndarray:
    """Rg per frame computed by calvados.analysis.calc_rg on the CALVADOS DCD (the package route)."""
    import MDAnalysis as mda
    import pandas as pd
    from calvados.analysis import calc_rg

    params, _ = load(RUNS / tag)
    d = RUNS / tag
    u = mda.Universe(str(d / "top.pdb"), str(d / f"{params.chain.name}.dcd"), in_memory=True)
    ag = u.select_atoms("all")
    residues = pd.read_csv(params.chain.residues_file).set_index("three")
    skip = params.run.n_equil // params.run.save_every
    return calc_rg(u, ag, ag.resnames.tolist(), residues, start=skip)


def part_free():
    out = {"experiment": {"rg_nm": HST5_RG_EXP[0], "err": HST5_RG_EXP[1]}}
    _, d_ab = load(RUNS / "free_abinitio")
    rg_ab = an.radius_of_gyration(d_ab["positions"], d_ab["masses"])
    rg_cal = rg_calvados_tools("free_calvados")
    _, d_cal = load(RUNS / "free_calvados")
    rg_cal_np = an.radius_of_gyration(d_cal["positions"], d_cal["masses"])
    m, e = an.calvados_block_sem(rg_cal)
    out["calvados_pipeline_calvados_analysis"] = {"rg_nm": m, "sem": e, "n_frames": len(rg_cal)}
    m, e = an.block_sem(rg_cal_np)
    out["calvados_pipeline_numpy_analysis"] = {"rg_nm": m, "sem": e}
    m, e = an.block_sem(rg_ab)
    out["abinitio_pipeline_numpy_analysis"] = {"rg_nm": m, "sem": e, "n_frames": len(rg_ab)}
    out["max_abs_diff_analysis_routes_nm"] = float(np.max(np.abs(rg_cal - rg_cal_np)))

    pl.setup()
    fig, ax = pl.plt.subplots(figsize=(3.6, 2.7))
    bins = np.linspace(0.8, 2.6, 61)
    for k, (rg, lab) in enumerate([(rg_cal, "CALVADOS pipeline"), (rg_ab, "Ab initio pipeline")]):
        ax.hist(rg, bins=bins, density=True, histtype="step", lw=1.6, color=pl.CAT[k], label=lab)
    lo, hi = HST5_RG_EXP[0] - HST5_RG_EXP[1], HST5_RG_EXP[0] + HST5_RG_EXP[1]
    ax.axvspan(lo, hi, color=pl.GRID, zorder=0)
    ax.axvline(HST5_RG_EXP[0], color=pl.REFERENCE, lw=1.0, label="Experiment (SAXS)")
    ax.set_xlabel("Radius of gyration, Rg (nm)")
    ax.set_ylabel("Probability density (1/nm)")
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(REPORT_FIGURES / "val_free_chain_rg.png")
    return out


def chain_metrics(tag: str) -> dict:
    params, d = load(RUNS / tag)
    pos, masses = d["positions"], d["masses"]
    h = an.heights(pos, params)
    rg = an.radius_of_gyration(pos, masses)
    comps = an.gyration_components(pos, masses, params)
    contact = (h < CONTACT_H).mean(axis=1)  # Fraction of beads touching, per frame.
    res = {
        "n_frames": len(pos),
        "rg": an.block_sem(rg),
        "contact_fraction": an.block_sem(contact),
        "any_contact_probability": an.block_sem((contact > 0).astype(float)),
        "free_end_height": an.block_sem(h[:, -1]),
        "mean_height": an.block_sem(h.mean(axis=1)),
        "rg_axial": an.block_sem(comps["axial"]),
        "rg_radial": an.block_sem(comps["radial"]),
        "rg_azimuthal": an.block_sem(comps["azimuthal"]),
        "height_per_residue": [an.block_sem(h[:, i]) for i in range(h.shape[1])],
    }
    return res, h


def part_crosscheck():
    out = {}
    pl.setup()
    fig, ax = pl.plt.subplots(1, 2, figsize=(7.2, 2.7))
    for k, (tag, lab) in enumerate(
        [("anchored_calvados_s-0.20", "CALVADOS pipeline"), ("anchored_abinitio_s-0.20", "Ab initio pipeline")]
    ):
        res, h = chain_metrics(tag)
        out[tag] = {key: v for key, v in res.items() if key != "height_per_residue"}
        hm = np.array(res["height_per_residue"])
        idx = np.arange(1, len(hm) + 1)
        ax[0].errorbar(idx + (k - 0.5) * 0.25, hm[:, 0], yerr=2 * hm[:, 1], fmt="o", ms=3, color=pl.CAT[k], label=lab, elinewidth=1)
        ax[1].hist(h.ravel(), bins=np.linspace(0, 10, 81), density=True, histtype="step", lw=1.6, color=pl.CAT[k], label=lab)
    ax[0].set_xlabel("Residue (1 = anchored N-terminus)")
    ax[0].set_ylabel("Mean height above surface (nm)")
    ax[0].set_title("a  Height per residue (±2 SEM)", loc="left", fontsize=9)
    ax[0].legend(fontsize=7)
    ax[1].set_xlim(0, 6)
    ax[1].set_xlabel("Height above surface, h (nm)")
    ax[1].set_ylabel("Bead density (1/nm)")
    ax[1].set_title("b  All beads", loc="left", fontsize=9)
    fig.tight_layout()
    fig.savefig(REPORT_FIGURES / "val_anchored_crosscheck.png")
    return out


def part_sweep():
    out = {}
    params, _ = load(RUNS / SWEEP[0][1])
    props = physics.chain_properties(params.chain, params.solution)
    out["chain_net_charge"] = float(props.charges.sum())
    pl.setup()
    fig, ax = pl.plt.subplots(2, 2, figsize=(7.2, 5.2))
    colors = pl.SEQ[1:]  # Lightest step reads as "near zero"; skip it so sigma = 0 stays visible.
    rows = []
    for k, (sigma, tag) in enumerate(SWEEP):
        if not (RUNS / tag / "trajectory.npz").exists():
            print(f"missing {tag}")
            continue
        res, h = chain_metrics(tag)
        rows.append((sigma, res))
        hm = np.array(res["height_per_residue"])
        idx = np.arange(1, len(hm) + 1)
        ax[0, 0].plot(idx, hm[:, 0], "o-", ms=3, lw=1.2, color=colors[k], label=f"{sigma:g}")
        ax[0, 1].hist(h.ravel(), bins=np.linspace(0, 10, 81), density=True, histtype="step", lw=1.4, color=colors[k])
        out[f"{sigma:g}"] = {key: v for key, v in res.items() if key != "height_per_residue"}
        out[f"{sigma:g}"]["height_per_residue"] = res["height_per_residue"]
    ax[0, 0].set_xlabel("Residue (1 = anchored N-terminus)")
    ax[0, 0].set_ylabel("Mean height (nm)")
    ax[0, 0].set_title("a  Height per residue", loc="left", fontsize=9)
    ax[0, 0].legend(title="σ (e/nm²)", fontsize=7, title_fontsize=7, ncol=2)
    ax[0, 1].set_xlim(0, 6)
    ax[0, 1].set_xlabel("Height above surface, h (nm)")
    ax[0, 1].set_ylabel("Bead density (1/nm)")
    ax[0, 1].set_title("b  Distribution of all beads", loc="left", fontsize=9)

    s = np.array([r[0] for r in rows])
    cf = np.array([r[1]["contact_fraction"] for r in rows])
    ax[1, 0].errorbar(-s, cf[:, 0], yerr=2 * cf[:, 1], fmt="o-", color=pl.CAT[0], ms=5)
    ax[1, 0].set_xlabel("Cylinder charge density, −σ (e/nm²)")
    ax[1, 0].set_ylabel(f"Fraction of residues with h < {CONTACT_H} nm")
    ax[1, 0].set_title("c  Adsorption", loc="left", fontsize=9)
    for j, (key, lab) in enumerate([("rg_axial", "Axial (z)"), ("rg_azimuthal", "Azimuthal"), ("rg_radial", "Radial")]):
        v = np.array([r[1][key] for r in rows])
        ax[1, 1].errorbar(-s, v[:, 0], yerr=2 * v[:, 1], fmt="o-", color=pl.CAT[j], ms=5, label=lab)
    ax[1, 1].set_xlabel("Cylinder charge density, −σ (e/nm²)")
    ax[1, 1].set_ylabel("Rg component (nm)")
    ax[1, 1].set_title("d  Chain shape", loc="left", fontsize=9)
    ax[1, 1].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(REPORT_FIGURES / "sweep_sigma.png")
    return out


PARTS = {"free": part_free, "crosscheck": part_crosscheck, "sweep": part_sweep}


def main():
    names = sys.argv[1:] or list(PARTS)
    DATA.mkdir(parents=True, exist_ok=True)
    results = json.loads(RESULTS.read_text()) if RESULTS.exists() else {}
    for n in names:
        print(f"=== {n}")
        results[n] = PARTS[n]()
        RESULTS.write_text(json.dumps(results, indent=2, default=float))
        summary = {k: v for k, v in results[n].items()} if n != "sweep" else {
            k: {kk: vv for kk, vv in v.items() if kk != "height_per_residue"} if isinstance(v, dict) else v
            for k, v in results[n].items()
        }
        print(json.dumps(summary, indent=1, default=float))


if __name__ == "__main__":
    main()
