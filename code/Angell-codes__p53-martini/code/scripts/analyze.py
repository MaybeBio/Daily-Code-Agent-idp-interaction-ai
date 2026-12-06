#!/usr/bin/env python3
"""
analyze.py - basic analysis of a coarse-grained p53 trajectory.

Input: a protein-only structure (.gro) and trajectory (.xtc), made with
gmx trjconv so that p53 is whole and centred (see README, step 9).

Output (in the chosen folder):
  rmsd_dbd.csv / .png     - how far the DNA-binding domain drifts from its start
  rmsf.csv / .png         - how much each residue wobbles (flexibility map)
  rg.csv / .png           - how compact the whole protein is over time
  contact_map.csv / .png  - how often each pair of residues touch
  tail_dbd_contacts.csv / .png - how often each residue touches the DNA-binding domain
  summary.txt             - the key numbers

Usage:
  python analyze.py p53_protein.gro p53_protein.xtc --label WT --out results/WT
"""
import argparse
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import MDAnalysis as mda
from MDAnalysis.analysis import align, rms
from MDAnalysis.lib.distances import distance_array

# p53 regions (residue numbers)
REGIONS = [
    ("TAD", 1, 61, "disordered"),
    ("PRR", 64, 92, "disordered"),
    ("DBD", 94, 292, "folded"),
    ("Linker", 293, 324, "disordered"),
    ("TET", 325, 356, "folded"),
    ("CTD", 357, 393, "disordered"),
]
DBD_SEL = "name BB and resid 94:292"
CONTACT_CUTOFF = 10.0   # Angstrom (= 1.0 nm) between backbone beads
MIN_SEQ_SEP = 3         # ignore neighbours along the chain


def shade_regions(ax):
    """Grey bands for the folded domains, with labels."""
    for name, start, end, kind in REGIONS:
        if kind == "folded":
            ax.axvspan(start, end, color="0.88", zorder=0)
        ax.text((start + end) / 2, 1.0, name, transform=ax.get_xaxis_transform(),
                ha="center", va="bottom", fontsize=8)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("gro")
    p.add_argument("xtc")
    p.add_argument("--label", default="WT")
    p.add_argument("--out", default="results")
    p.add_argument("--skip-ns", type=float, default=10.0,
                   help="ignore the first N ns for averages (default 10)")
    a = p.parse_args()
    os.makedirs(a.out, exist_ok=True)

    u = mda.Universe(a.gro, a.xtc)
    bb = u.select_atoms("name BB")
    resids = bb.resids
    print(f"{a.label}: {len(bb)} backbone beads, {len(u.trajectory)} frames")

    # 1. Align every frame on the DNA-binding domain backbone
    align.AlignTraj(u, u, select=DBD_SEL, in_memory=True).run()

    times = np.array([ts.time for ts in u.trajectory]) / 1000.0   # ps -> ns
    keep = times >= a.skip_ns
    if keep.sum() < 2:
        keep[:] = True

    # 2. RMSD of the DNA-binding domain
    r = rms.RMSD(u, select=DBD_SEL).run()
    rmsd_nm = r.results.rmsd[:, 2] / 10.0
    np.savetxt(f"{a.out}/rmsd_dbd.csv", np.c_[times, rmsd_nm],
               delimiter=",", header="time_ns,rmsd_nm", comments="")
    fig, ax = plt.subplots(figsize=(7, 3.5))
    ax.plot(times, rmsd_nm, lw=1)
    ax.set(xlabel="Time (ns)", ylabel="RMSD (nm)",
           title=f"{a.label}: DNA-binding domain RMSD")
    fig.tight_layout(); fig.savefig(f"{a.out}/rmsd_dbd.png", dpi=150); plt.close(fig)

    # 3. RMSF per residue (after skipping the start)
    start = int(np.argmax(keep))
    f = rms.RMSF(bb).run(start=start)
    rmsf_nm = f.results.rmsf / 10.0
    np.savetxt(f"{a.out}/rmsf.csv", np.c_[resids, rmsf_nm], fmt=["%d", "%.5f"],
               delimiter=",", header="resid,rmsf_nm", comments="")
    fig, ax = plt.subplots(figsize=(9, 3.5))
    shade_regions(ax)
    ax.plot(resids, rmsf_nm, lw=1)
    ax.set(xlabel="Residue", ylabel="RMSF (nm)", xlim=(1, resids.max()))
    ax.set_title(f"{a.label}: flexibility per residue (aligned on DBD)", pad=14)
    fig.tight_layout(); fig.savefig(f"{a.out}/rmsf.png", dpi=150); plt.close(fig)

    # 4. Radius of gyration + contacts, frame by frame
    n = len(bb)
    contact_sum = np.zeros((n, n))
    seq_ok = np.abs(resids[:, None] - resids[None, :]) >= MIN_SEQ_SEP
    dbd_mask = (resids >= 94) & (resids <= 292)
    tail_dbd = np.zeros(n)
    rg = []
    n_used = 0
    for i, ts in enumerate(u.trajectory):
        x = bb.positions
        rg.append(np.sqrt(((x - x.mean(axis=0)) ** 2).sum(axis=1).mean()) / 10.0)
        if not keep[i]:
            continue
        d = distance_array(x, x)
        c = (d < CONTACT_CUTOFF) & seq_ok
        contact_sum += c
        tail_dbd += c[:, dbd_mask].any(axis=1)
        n_used += 1
    rg = np.array(rg)
    contact_freq = contact_sum / n_used
    tail_dbd /= n_used

    np.savetxt(f"{a.out}/rg.csv", np.c_[times, rg],
               delimiter=",", header="time_ns,rg_nm", comments="")
    fig, ax = plt.subplots(figsize=(7, 3.5))
    ax.plot(times, rg, lw=1)
    ax.set(xlabel="Time (ns)", ylabel="Rg (nm)",
           title=f"{a.label}: radius of gyration (whole protein)")
    fig.tight_layout(); fig.savefig(f"{a.out}/rg.png", dpi=150); plt.close(fig)

    np.savetxt(f"{a.out}/contact_map.csv", contact_freq, delimiter=",", fmt="%.4f")
    fig, ax = plt.subplots(figsize=(6, 5.2))
    im = ax.imshow(contact_freq, origin="lower", cmap="viridis", vmin=0, vmax=1,
                   extent=[resids.min() - .5, resids.max() + .5,
                           resids.min() - .5, resids.max() + .5])
    for _, s, e, _k in REGIONS:
        ax.axhline(s, color="w", lw=.4); ax.axvline(s, color="w", lw=.4)
    fig.colorbar(im, ax=ax, label="Fraction of frames in contact")
    ax.set(xlabel="Residue", ylabel="Residue", title=f"{a.label}: contact map")
    fig.tight_layout(); fig.savefig(f"{a.out}/contact_map.png", dpi=150); plt.close(fig)

    np.savetxt(f"{a.out}/tail_dbd_contacts.csv", np.c_[resids, tail_dbd], fmt=["%d", "%.4f"],
               delimiter=",", header="resid,fraction_frames_touching_DBD", comments="")
    fig, ax = plt.subplots(figsize=(9, 3.5))
    shade_regions(ax)
    ax.bar(resids, tail_dbd, width=1.0)
    ax.set(xlabel="Residue", ylabel="Fraction of frames", xlim=(1, resids.max()), ylim=(0, 1))
    ax.set_title(f"{a.label}: how often each residue touches the DNA-binding domain", pad=14)
    fig.tight_layout(); fig.savefig(f"{a.out}/tail_dbd_contacts.png", dpi=150); plt.close(fig)

    # 5. Summary
    def region_mean(values, s, e):
        m = (resids >= s) & (resids <= e)
        return values[m].mean()
    lines = [f"System: {a.label}",
             f"Frames: {len(times)} ({times[0]:.1f}-{times[-1]:.1f} ns); averages use t >= {times[keep][0]:.1f} ns",
             f"DBD RMSD: mean {rmsd_nm[keep].mean():.3f} nm, max {rmsd_nm.max():.3f} nm",
             f"Radius of gyration: mean {rg[keep].mean():.2f} nm (sd {rg[keep].std():.2f}), "
             f"min {rg.min():.2f}, max {rg.max():.2f}",
             "Mean RMSF per region (nm) / fraction of frames touching DBD:"]
    for name, s, e, _k in REGIONS:
        lines.append(f"  {name:7s} {s:3d}-{e:3d}: RMSF {region_mean(rmsf_nm, s, e):.3f}"
                     + ("" if name == "DBD" else f" | DBD contact {region_mean(tail_dbd, s, e):.2f}"))
    if (resids == 120).any():
        lines.append(f"  K120 (L1 loop): RMSF {rmsf_nm[resids == 120][0]:.3f} nm")
    text = "\n".join(lines)
    open(f"{a.out}/summary.txt", "w").write(text + "\n")
    print(text)


if __name__ == "__main__":
    main()
