"""
make_si_figures.py, Supplementary Figures S1 to S5 for the journal version.

Reuses the palette, data helpers and save() of make_figures.py; every value is read from the NAS result
files. Run with the openmpipi env:
    python make_si_figures.py          # writes si/figS1..figS5 (PDF + PNG)
"""
import glob
import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from sklearn.metrics import r2_score

import make_figures as mf
from make_figures import C, CAL, FROZEN, LINE, NU, RECH, SHUF, SRC, TARGETS, TL, W, ood, style, tint

OUT = os.path.join(mf.HERE, "si")
os.makedirs(OUT, exist_ok=True)
mf.HERE = OUT                     # save() writes next to HERE
NAS = mf.NAS
TAXA = mf.TAXA

NAMES = {"K_kestrel": "KESTREL", "A_scratch": "ESM2-8M, trained from random weights",
         "B_evo_ft": "ESM2-8M, fine-tuned from IDP-ESM2-8M"}
for name, sh, dp, _, _ in FROZEN:
    NAMES[sh], NAMES[dp] = f"{name}, shallow", f"{name}, deep"


def shuffle_run_results():
    ab = pd.concat([pd.read_csv(f) for f in glob.glob(f"{SHUF}/ft_results_shuffle/results_[AB]_*_s*.csv")])
    return ab[ab.split == "ood_viruses"]


def figS1():
    """R2 on the held-out sequences from Viruses, every model and property, both force fields."""
    oc = pd.concat([ood(CAL), shuffle_run_results()])
    orc = ood(RECH)
    order = ["K_kestrel", "A_scratch", "B_evo_ft"] + [a for _, sh, dp, _, _ in FROZEN for a in (sh, dp)]
    fig, axes = plt.subplots(1, 2, figsize=(W, 4.6), gridspec_kw=dict(wspace=0.08))
    fig.subplots_adjust(left=0.27, right=0.995)
    cm = plt.matplotlib.colors.LinearSegmentedColormap.from_list("r2", ["#FFFFFF", "#A9D2EE", "#3F7FB0"])
    cm.set_bad(C["grid"])
    rows = []
    for ax, o, title in ((axes[0], oc, "CALVADOS-2 labels"), (axes[1], orc, "Mpipi-Recharged labels")):
        m = o.groupby("arm")[TARGETS].mean().reindex(order)
        ax.imshow(np.ma.masked_invalid(m.values), cmap=cm, vmin=0, vmax=1, aspect="auto")
        for i in range(len(order)):
            for j in range(len(TARGETS)):
                v = m.values[i, j]
                ax.text(j, i, "–" if np.isnan(v) else f"{v:.2f}".replace("-", "−"), ha="center", va="center",
                        fontsize=6.5, color="white" if (not np.isnan(v) and v > 0.75) else C["ink"])
        ax.set_xticks(range(5)); ax.set_xticklabels([TL[t] for t in TARGETS])
        ax.set_yticks(range(len(order)))
        ax.set_yticklabels([NAMES[a] for a in order] if ax is axes[0] else [], fontsize=7)
        ax.tick_params(length=0); ax.set_title(title, fontsize=7.5, pad=3)
        for sp in ax.spines.values():
            sp.set_visible(False)
        rows += [{"labels": title, "model": NAMES[a], **m.loc[a].to_dict()} for a in order]
    pd.DataFrame(rows).to_csv(f"{SRC}/figS1_r2.csv", index=False)
    mf.letter(fig, 0.0, 0.93, "a"); mf.letter(fig, 0.62, 0.93, "b")
    mf.save(fig, "figS1_r2_heatmaps")


def figS2():
    """Rg against SAXS for every model, under both label sets."""
    s = pd.read_csv(mf.SAXS)
    s = s[(s.set == "strict") & (s.n_res <= 256)].set_index("traj_id")
    st = s.saxs_rg_nm
    fig, axes = plt.subplots(2, 7, figsize=(W, 2.9), sharex=True, sharey=True,
                             gridspec_kw=dict(wspace=0.12, hspace=0.35))
    rows = []
    for r_, (run, lab) in enumerate(((CAL[0], "CALVADOS-2"), (RECH[0], "Mpipi-Recharged"))):
        for c_, (name, arm, col, mk) in enumerate(mf.SAXS_ARMS):
            ax = axes[r_, c_]
            ps = [pd.read_csv(f).set_index("traj_id").rg_pred.reindex(st.index)
                  for f in glob.glob(f"{run}/preds_{arm}_s*_saxs_eval_63.csv")]
            p = pd.concat(ps, axis=1).mean(axis=1)
            mare = np.mean([100 * np.mean(np.abs(q - st) / st) for q in ps])
            ax.plot([0.9, 8.5], [0.9, 8.5], color=C["light"], lw=0.7, zorder=1)
            ax.scatter(st, p, s=6, marker=mk, facecolor=tint(col, 0.55), edgecolor=col, lw=0.4, zorder=3)
            ax.set_xscale("log"); ax.set_yscale("log"); ax.minorticks_off()
            ax.set_xticks([1, 2, 5]); ax.set_xticklabels(["1", "2", "5"]); ax.set_yticks([1, 2, 5])
            ax.set_yticklabels(["1", "2", "5"]); ax.set_xlim(0.9, 8.5); ax.set_ylim(0.9, 8.5)
            ax.text(0.05, 0.95, f"{mare:.1f}%", transform=ax.transAxes, va="top", fontsize=6.5)
            if r_ == 0:
                ax.set_title(name.replace(", ", "\n"), fontsize=6.5, pad=2)
            if c_ == 0:
                ax.set_ylabel(f"{lab}\nR$_g$ (nm)", fontsize=7)
            if r_ == 1:
                ax.set_xlabel("SAXS", fontsize=7)
            ax.tick_params(labelsize=6.5)
            style(ax, None)
            rows.append({"labels": lab, "model": name, "mare_pct": mare})
    pd.DataFrame(rows).to_csv(f"{SRC}/figS2_saxs_models.csv", index=False)
    mf.save(fig, "figS2_saxs_every_model")


def figS3():
    """Predicted against simulated change in nu for every shuffle configuration, seed 42."""
    fig, axes = plt.subplots(3, 5, figsize=(W, 4.7), sharex=True, sharey=True,
                             gridspec_kw=dict(wspace=0.14, hspace=0.38))
    lim = [-0.07, 0.13]
    rows = []
    for ax, (lab, arm, col, mk, filled, grp) in zip(axes.flat, mf.SHUF_ROWS):
        x, y = mf.shuffle_pairs(mf.RUN_OF[arm], arm, 42)
        slope = np.polyfit(x, y, 1)[0]; r = np.corrcoef(x, y)[0, 1]
        ax.plot(lim, lim, color=C["ink"], lw=0.7, zorder=1)
        ax.axhline(0, color=C["grid"], lw=0.6, zorder=0); ax.axvline(0, color=C["grid"], lw=0.6, zorder=0)
        ax.scatter(x, y, s=6, marker=mk, facecolor=col if filled else "white", edgecolor=LINE.get(col, col),
                   lw=0.4, zorder=3)
        ax.set_xlim(lim); ax.set_ylim(lim)
        short = {"F_random_shallow": "random weights, shallow", "D_frozen_random": "random weights, deep",
                 "A_scratch": "trained, random start", "B_evo_ft": "trained, IDP-ESM2-8M start"}
        ax.set_title(short.get(arm, lab), fontsize=6.5, pad=2)
        ax.text(0.05, 0.95, f"slope {slope:.2f}\nr = {r:.2f}".replace("-", "−"), transform=ax.transAxes,
                va="top", fontsize=6.3, linespacing=1.15)
        ax.tick_params(labelsize=6.5); ax.set_xticks([-0.05, 0, 0.05, 0.1]); ax.set_yticks([-0.05, 0, 0.05, 0.1])
        style(ax, None)
        rows.append({"model": lab, "arm": arm, "seed": 42, "slope": slope, "r": r, "n": len(x)})
    for ax in axes[-1]:
        ax.set_xlabel("Simulated change in " + NU, fontsize=7)
    for ax in axes[:, 0]:
        ax.set_ylabel("Predicted", fontsize=7)
    pd.DataFrame(rows).to_csv(f"{SRC}/figS3_shuffle_models.csv", index=False)
    mf.save(fig, "figS3_shuffles_every_model")


def figS4():
    """Label budget for all five properties."""
    n = [890, 2000, 4000, 7408]
    four = ["A_scratch", "B_evo_ft", "C_frozen_deep", "K_kestrel"]
    runs = {890: {"A_scratch": f"{NAS}/ft_results_bender_small_lrsel", "B_evo_ft": f"{NAS}/ft_results_bender_small_lrsel",
                  "C_frozen_deep": f"{NAS}/ft_results_bender_small", "K_kestrel": f"{NAS}/ft_results_bender_small_lrsel"},
            2000: dict.fromkeys(four, f"{NAS}/ft_results_bender_n2000"),
            4000: dict.fromkeys(four, f"{NAS}/ft_results_bender_n4000"),
            7408: {"A_scratch": f"{SHUF}/ft_results_shuffle", "B_evo_ft": f"{SHUF}/ft_results_shuffle",
                   "C_frozen_deep": CAL[0], "K_kestrel": CAL[0]}}
    lines = [("B_evo_ft", "fine-tuned, IDP-ESM2-8M", C["esm2"], "P", "-"),
             ("A_scratch", "trained, random weights", C["random"], "P", "-"),
             ("C_frozen_deep", "frozen, deep probe", C["esm2"], "o", "--"),
             ("K_kestrel", "KESTREL, batch 256", C["kestrel"], "X", "-")]
    fig, axes = plt.subplots(1, 5, figsize=(W, 2.1), sharey=True, gridspec_kw=dict(wspace=0.12))
    rows = []
    for ax, t_ in zip(axes, TARGETS):
        for arm, lab, col, mk, ls in lines:
            ms = []
            for k in n:
                d = runs[k][arm]
                o = pd.concat([pd.read_csv(f) for f in glob.glob(f"{d}/results_{arm}_s*.csv")]) \
                    if d.endswith("ft_results_shuffle") else pd.read_csv(f"{d}/all_results.csv")
                v = o[(o.split == "ood_viruses") & (o.arm == arm)][t_]
                ms.append(v.mean()); rows.append({"target": t_, "arm": arm, "n_train": k, "r2": v.mean()})
            dk = LINE.get(col, col)
            ax.plot(n, ms, color=dk, lw=1.0, ls=ls, marker=mk, ms=4, mfc=col if ls == "-" else "white", mec=dk,
                    mew=0.6, label=lab)
        ax.set_xscale("log"); ax.set_xticks(n); ax.set_xticklabels(["890", "2k", "4k", "7.4k"], fontsize=6.5)
        ax.minorticks_off(); ax.set_ylim(-0.1, 1.0); ax.set_title(TL[t_], fontsize=7.5, pad=2)
        ax.set_xlabel("Training sequences", fontsize=7)
        style(ax)
    axes[0].set_ylabel("R$^2$ on Viruses")
    fig.legend(*axes[0].get_legend_handles_labels(), loc="upper center", bbox_to_anchor=(0.5, 1.12), ncol=4,
               fontsize=6.5, columnspacing=1.0, handletextpad=0.3)
    pd.DataFrame(rows).to_csv(f"{SRC}/figS4_label_budget.csv", index=False)
    mf.save(fig, "figS4_label_budget_all")


def figS5():
    """ES within each taxon for further frozen encoders (deep probe), against KESTREL."""
    R_ = f"{SHUF}/ft_results_shuffle"

    def per_taxon(arm):
        out = []
        for seed in (42, 67, 93):
            for sp in ("bender_test", "ood_viruses"):
                p = pd.read_csv(f"{R_}/preds_{arm}_s{seed}_{sp}.csv")
                for k, g in p.groupby("kingdom"):
                    out.append({"seed": seed, "kingdom": k,
                                **{t: r2_score(g[t + "_true"], g[t + "_pred"]) for t in TARGETS}})
        return pd.DataFrame(out).groupby("kingdom")[TARGETS].mean().reindex(TAXA)

    ref = per_taxon("K_kestrel")
    arms = [("IDP-ESM2-8M, deep", "C_frozen_deep"), ("IDP-ESM2-150M, deep", "N_idp150_deep"),
            ("ProtT5-XL, deep", "I_prott5_deep"), ("SeqDance-35M, deep", "G_seqdance_deep"),
            ("GeoGraph-2.2M, deep", "L_geograph_deep")]
    fig, axes = plt.subplots(1, 5, figsize=(W, 2.0), gridspec_kw=dict(wspace=0.08))
    cm = plt.matplotlib.colors.LinearSegmentedColormap.from_list("es", ["#C0703C", "#F3CBA9", "#FFFFFF", "#A9D8D1"])
    rows = []
    for ax, (name, arm) in zip(axes, arms):
        es = per_taxon(arm) / ref
        ax.imshow(es.values.clip(0.3, 1.2), cmap=cm, vmin=0.3, vmax=1.2, aspect="auto")
        for i in range(len(TAXA)):
            for j in range(len(TARGETS)):
                v = es.values[i, j]
                ax.text(j, i, f"{v:.2f}".replace("-", "−"), ha="center", va="center", fontsize=5.6,
                        color="white" if v < 0.55 else C["ink"])
        ax.set_xticks(range(5)); ax.set_xticklabels([TL[t] for t in TARGETS], fontsize=6.5)
        ax.set_yticks(range(len(TAXA))); ax.set_yticklabels(TAXA if ax is axes[0] else [], fontsize=6.5)
        ax.tick_params(length=0); ax.set_title(name, fontsize=6.8, pad=2)
        for sp in ax.spines.values():
            sp.set_visible(False)
        rows += [{"model": name, "taxon": k, **es.loc[k].to_dict()} for k in TAXA]
    pd.DataFrame(rows).to_csv(f"{SRC}/figS5_es_taxa_models.csv", index=False)
    mf.save(fig, "figS5_es_taxa_models")


if __name__ == "__main__":
    import sys
    which = sys.argv[1:] or ["1", "2", "3", "4", "5"]
    for w in which:
        {"1": figS1, "2": figS2, "3": figS3, "4": figS4, "5": figS5}[w]()
