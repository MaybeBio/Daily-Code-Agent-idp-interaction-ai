"""Overview of the MobiDB subsample (noodle-md/sequences/mobidb_idps_15k.csv): lengths, metapredict V3 disorder, the
nine idp-rg descriptors (idprg.descriptors.INPUTS) and the descriptor space, with noodle-md's human_idrs_12k.csv drawn as
a grey outline for reference.

    python proteome/plot_mobidb_set.py        (needs proteome/results/mobidb_disorder_15k*, from disorder_mobidb.py)

Writes proteome/results/mobidb_15k_overview.png.
"""
import pathlib

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = pathlib.Path(__file__).resolve().parent
RES = HERE / "results"
SEQS = HERE.parent.parent / "noodle-md" / "sequences"
FEATURES = ("log_seq_length", "scd_pos", "scd_neg", "mean_hydro", "contact_energy", "fcr", "patch_neg",
            "patch_neu", "frac_sticky")
LABEL = dict(scd_pos="SCD+ branch, asinh(5 SCD / N)", scd_neg="SCD− branch, asinh(5 SCD / N)",
             mean_hydro="mean hydropathy λ", contact_energy="contact energy (CE)", fcr="fraction of charged residues",
             patch_neg="negative charge patches", patch_neu="neutral patches", frac_sticky="sticky fraction (λ ≥ 0.85)")
BLUE, GREY, INK, MUTED = "#2a78d6", "#8d8c86", "#0b0b0b", "#52514e"


def style(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(labelsize=8, colors=MUTED)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(MUTED)


def hist(ax, a, b, bins, xlabel, logy=False):
    style(ax)
    ax.hist(a, bins, density=True, color=BLUE, alpha=0.75, lw=0, label="MobiDB 15k")
    if b is not None:
        ax.hist(b, bins, density=True, histtype="step", color=GREY, lw=1.4, label="human IDRs 12k")
    if logy:
        ax.set_yscale("log")
    ax.set_xlabel(xlabel, fontsize=9, color=INK)
    ax.set_yticks([])


def main():
    M = pd.read_csv(SEQS / "mobidb_idps_15k.csv")
    H = pd.read_csv(SEQS / "human_idrs_12k.csv")
    D = pd.read_csv(RES / "mobidb_disorder_15k.csv")
    M = M.merge(D[["pick", "mean_disorder", "frac_disordered", "frac_in_idr", "n_idr"]], on="pick")
    sc = np.load(RES / "mobidb_disorder_15k_scores.npz")["score"]
    hs = np.load(RES / "disorder_scores.npz")                    # human proteome: per-residue scores of the 12k chains
    off = dict(zip(hs["acc"], hs["offset"][:-1]))
    hres = np.concatenate([hs["score"][off[a] + s: off[a] + e] for a, s, e in zip(H.accession, H.start, H.end)])

    fig, axes = plt.subplots(4, 4, figsize=(16, 15), gridspec_kw=dict(hspace=0.45, wspace=0.22))
    fig.suptitle(f"MobiDB IDP subsample: {len(M):,} sequences (blue), against the human IDR set ({len(H):,}, grey outline)",
                 fontsize=14, color=INK, y=0.995)

    # row 1: length and disorder
    ax = axes[0, 0]
    hist(ax, M.N, H.N, np.arange(0, 610, 10), "length N (residues)")
    ax.set_title(f"length: median {M.N.median():.0f} (human {H.N.median():.0f})", fontsize=10, color=INK, loc="left")
    ax.legend(fontsize=8, frameon=False)
    ax = axes[0, 1]
    hist(ax, M.mean_disorder, H.mean_disorder, np.linspace(0.25, 1, 61), "mean disorder score per chain (metapredict V3)")
    ax.axvline(0.5, color=MUTED, lw=0.8, ls=":")
    ax.set_title(f"mean disorder: median {M.mean_disorder.median():.2f} (human {H.mean_disorder.median():.2f})",
                 fontsize=10, color=INK, loc="left")
    ax = axes[0, 2]
    hist(ax, sc, hres, np.linspace(0, 1, 51), "per-residue disorder score", logy=True)
    ax.axvline(0.5, color=MUTED, lw=0.8, ls=":")
    ax.set_title(f"all residues: {100 * (sc >= 0.5).mean():.1f}% ≥ 0.5 (human {100 * (hres >= 0.5).mean():.1f}%)",
                 fontsize=10, color=INK, loc="left")
    ax = axes[0, 3]
    hist(ax, M.frac_in_idr, None, np.linspace(0, 1, 41), "share of residues inside predicted IDRs", logy=True)
    ax.set_title(f"inside IDRs: median {M.frac_in_idr.median():.2f}; {100 * (M.frac_in_idr >= 0.9).mean():.1f}% ≥ 0.9",
                 fontsize=10, color=INK, loc="left")

    # rows 2-3: the eight descriptors other than length
    for ax, f in zip(axes[1:3].flat, FEATURES[1:]):
        lo, hi = np.percentile(np.concatenate([M[f], H[f]]), [0, 100])
        hist(ax, M[f], H[f], np.linspace(lo, hi, 50), LABEL[f], logy=f in ("scd_neg", "scd_pos", "patch_neg"))
        ax.set_title(f"median {M[f].median():.3g} (human {H[f].median():.3g})", fontsize=9.5, color=MUTED, loc="left")

    # row 4: descriptor space (PCA of the nine z-scored descriptors, axes fixed on MobiDB)
    X = M[list(FEATURES)].to_numpy(float)
    mu, sd = X.mean(0), X.std(0)
    Z = (X - mu) / sd
    _, s, vt = np.linalg.svd(Z, full_matrices=False)
    var = s ** 2 / (s ** 2).sum()
    PM = Z @ vt[:2].T
    PH = ((H[list(FEATURES)].to_numpy(float) - mu) / sd) @ vt[:2].T
    for ax in axes[3, :2]:
        ax.remove()
    ax = fig.add_subplot(axes[3, 0].get_gridspec()[3, :2])
    style(ax)
    lim = np.percentile(np.abs(np.vstack([PM, PH])), 99.7, axis=0) * 1.1
    ext = (-lim[0], lim[0], -lim[1], lim[1])
    hb = ax.hexbin(PM[:, 0], PM[:, 1], gridsize=60, extent=ext, bins="log", cmap="Blues", mincnt=1, lw=0)
    Hh, xe, ye = np.histogram2d(PH[:, 0], PH[:, 1], bins=50, range=[ext[:2], ext[2:]])
    from scipy.ndimage import gaussian_filter
    Hh = gaussian_filter(Hh, 1.2)
    lv = np.quantile(Hh[Hh > 0], [0.5, 0.9])
    ax.contour((xe[1:] + xe[:-1]) / 2, (ye[1:] + ye[:-1]) / 2, Hh.T, levels=lv, colors=GREY, linewidths=1.2)
    load = vt[:2].T * 3.2
    for f, (u, v) in zip(FEATURES, load):
        ax.annotate("", (u, v), (0, 0), arrowprops=dict(arrowstyle="->", color=INK, lw=0.9))
        ax.text(u * 1.08, v * 1.08, f, fontsize=8, color=INK, ha="center", va="center")
    ax.set_xlim(ext[:2])
    ax.set_ylim(ext[2:])
    ax.set_xlabel(f"PC1 ({100 * var[0]:.0f}% of variance)", fontsize=9)
    ax.set_ylabel(f"PC2 ({100 * var[1]:.0f}%)", fontsize=9)
    ax.set_title("descriptor space: blue = MobiDB density (log), grey contours = human set (50% / 90% density levels); "
                 "arrows = descriptor loadings", fontsize=9.5, color=INK, loc="left")
    fig.colorbar(hb, ax=ax, fraction=0.025, pad=0.01).set_label("sequences per cell", fontsize=8)
    ax = axes[3, 2]
    style(ax)
    ax.hexbin(M.N, M.mean_disorder, gridsize=40, bins="log", cmap="Blues", mincnt=1, lw=0)
    ax.set_xlabel("length N", fontsize=9)
    ax.set_ylabel("mean disorder score", fontsize=9)
    ax.set_title("disorder vs length", fontsize=10, color=INK, loc="left")
    ax = axes[3, 3]
    style(ax)
    ax.hexbin(M.mean_hydro, M.mean_disorder, gridsize=40, bins="log", cmap="Blues", mincnt=1, lw=0)
    r = np.corrcoef(M.mean_hydro, M.mean_disorder)[0, 1]
    ax.set_xlabel("mean hydropathy λ", fontsize=9)
    ax.set_ylabel("mean disorder score", fontsize=9)
    ax.set_title(f"disorder vs hydropathy (r = {r:.2f})", fontsize=10, color=INK, loc="left")

    out = RES / "mobidb_15k_overview.png"
    fig.savefig(out, dpi=140, bbox_inches="tight")
    print(f"PC variance {np.round(var[:4], 3)}; corr(disorder, N) = {np.corrcoef(M.N, M.mean_disorder)[0, 1]:.2f}, "
          f"corr(disorder, fcr) = {np.corrcoef(M.fcr, M.mean_disorder)[0, 1]:.2f}, corr(disorder, mean_hydro) = {r:.2f}")
    print(M[["N"] + list(FEATURES[1:])].describe().round(3).to_string())
    print(f"-> {out}")


if __name__ == "__main__":
    main()
