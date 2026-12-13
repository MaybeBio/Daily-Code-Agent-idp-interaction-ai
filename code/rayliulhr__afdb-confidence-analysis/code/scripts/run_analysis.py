"""Run the full analysis on the bundled public AlphaFold DB models -> results/*.csv, results/summary.json, figures/*.png."""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from afconf import benchmark, domains, io, regions, seqfeatures  # noqa: E402
from afconf.proteins import PROTEINS  # noqa: E402

DATA, RES, FIG = ROOT / "data", ROOT / "results", ROOT / "figures"
BAND_COL = ["#ff7d45", "#ffdb13", "#65cbf3", "#0053d6"]   # AlphaFold DB colour convention


def load(acc):
    m = io.read_model(DATA / "models" / f"{acc}.pdb.gz")
    pae = io.read_pae(DATA / "pae" / f"{acc}.npz")
    ann = io.read_uniprot_features(DATA / "uniprot" / f"{acc}.json")
    return m, pae, ann


def main():
    RES.mkdir(exist_ok=True); FIG.mkdir(exist_ok=True)
    rows, seg_rows, dom_rows, res_rows = [], [], [], []
    per_protein, per_protein_ent = {}, {}
    cache = {}
    for acc, meta in PROTEINS.items():
        m, pae, ann = load(acc)
        cache[acc] = (m, pae, ann)
        dmask = regions.disordered_mask(m.plddt)
        bf = regions.band_fractions(m.plddt)
        comp = seqfeatures.composition_table(m.sequence)
        doms = domains.pae_domains(pae, m.plddt)
        dis_ann, str_ann = benchmark.annotation_masks(ann["features"], len(m))
        score = 100 - m.plddt
        if dis_ann.any() and str_ann.any():
            per_protein[meta["name"]] = (score[dis_ann], score[str_ann])
        ent = seqfeatures.windowed_entropy(m.sequence)
        rows.append({"accession": acc, "protein": meta["name"], "class": meta["class"], "length": len(m),
                     "mean_plddt": round(float(m.plddt.mean()), 2), "frac_disordered_pred": round(float(dmask.mean()), 3),
                     **{f"frac_{k.split()[0]}_{k.split()[1]}": round(v, 3) for k, v in bf.items()},
                     "frac_QNSGY": round(comp["frac_QNSGY"], 3), "frac_G": round(comp["frac_G"], 3),
                     "n_pae_domains": len(doms), "n_annotated_disordered_res": int(dis_ann.sum()),
                     "n_annotated_structured_res": int(str_ann.sum())})
        for s in regions.segments(m.plddt):
            seg_rows.append({"protein": meta["name"], **s})
        for d in doms:
            dom_rows.append({"protein": meta["name"], **d})
        res_rows.append(pd.DataFrame({"protein": meta["name"], "resnum": np.arange(1, len(m) + 1), "aa": list(m.sequence),
                                      "plddt": m.plddt, "pred_disordered": dmask, "entropy25": ent,
                                      "qnsgy41": seqfeatures.prion_like_fraction(m.sequence),
                                      "annot_disordered": dis_ann, "annot_structured": str_ann}))
    summary = pd.DataFrame(rows)
    summary.to_csv(RES / "protein_summary.csv", index=False)
    pd.DataFrame(seg_rows).round(2).to_csv(RES / "segments_by_plddt.csv", index=False)
    pd.DataFrame(dom_rows).round(2).to_csv(RES / "pae_domains.csv", index=False)
    per_res = pd.concat(res_rows, ignore_index=True)

    # 1. Does low pLDDT recover UniProt disordered regions (vs annotated domains)?
    pos = per_res.loc[per_res.annot_disordered, "plddt"].rsub(100).to_numpy()
    neg = per_res.loc[per_res.annot_structured, "plddt"].rsub(100).to_numpy()
    auc = benchmark.auroc(pos, neg)
    lo, hi = benchmark.leave_one_protein_out_range(per_protein)
    pp_auc = benchmark.per_protein_auroc(per_protein)
    pd.Series(pp_auc, name="auroc").round(3).to_csv(RES / "auroc_per_protein.csv")
    # operating point of the 50-threshold on raw pLDDT
    sens = float((per_res.loc[per_res.annot_disordered, "plddt"] < 50).mean())
    spec = float((per_res.loc[per_res.annot_structured, "plddt"] >= 50).mean())
    pred_mask_sens = float(per_res.loc[per_res.annot_disordered, "pred_disordered"].mean())
    pred_mask_spec = float((~per_res.loc[per_res.annot_structured, "pred_disordered"]).mean())

    # 2. Low pLDDT vs sequence composition
    rho_ent = spearmanr(per_res.plddt, per_res.entropy25)
    rho_q = spearmanr(per_res.plddt, per_res.qnsgy41)
    # 3. Prion-like RBPs vs folded controls
    cls = summary.groupby("class")[["mean_plddt", "frac_disordered_pred", "frac_QNSGY"]].mean().round(3)
    cls.to_csv(RES / "class_means.csv")

    # 4. Domain recovery: fraction of UniProt domain/zinc-finger residues inside a PAE-derived domain
    dom_in = []
    for acc, meta in PROTEINS.items():
        m, pae, ann = cache[acc]
        _, str_ann = benchmark.annotation_masks(ann["features"], len(m))
        if not str_ann.any():
            continue
        dm = np.zeros(len(m), bool)
        for d in domains.pae_domains(pae, m.plddt):
            dm[d["start"] - 1: d["end"]] = True
        dom_in.append({"protein": meta["name"], "annotated_structured_res": int(str_ann.sum()),
                       "recall": round(float(dm[str_ann].mean()), 3),
                       "precision_vs_annot": round(float(str_ann[dm].mean()), 3) if dm.any() else float("nan")})
    dom_df = pd.DataFrame(dom_in)
    dom_df.to_csv(RES / "pae_domain_recovery.csv", index=False)

    out = {"auroc_lowplddt_vs_uniprot_disorder": round(auc, 3), "auroc_leave_one_protein_out_range": [round(lo, 3), round(hi, 3)],
           "auroc_per_protein_median": round(float(np.median(list(pp_auc.values()))), 3),
           "n_annotated_disordered_res": int(len(pos)), "n_annotated_structured_res": int(len(neg)),
           "plddt_lt50_sensitivity": round(sens, 3), "plddt_ge50_specificity": round(spec, 3),
           "segmenter_sensitivity": round(pred_mask_sens, 3), "segmenter_specificity": round(pred_mask_spec, 3),
           "spearman_plddt_vs_entropy25": [round(rho_ent.statistic, 3), float(rho_ent.pvalue)],
           "spearman_plddt_vs_qnsgy41": [round(rho_q.statistic, 3), float(rho_q.pvalue)],
           "pae_domain_recall_mean": round(float(dom_df.recall.mean()), 3),
           "pae_domain_precision_mean": round(float(dom_df.precision_vs_annot.mean()), 3)}
    (RES / "summary.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))
    make_figures(cache, summary, per_res, auc)
    return out


def track(ax, m, ann, title):
    x = np.arange(1, len(m) + 1)
    dm = regions.disordered_mask(m.plddt)
    for s, e in regions.runs(dm):
        ax.axvspan(s + 1, e, color="0.9", zorder=0)
    ax.scatter(x, m.plddt, c=[BAND_COL[0] if v < 50 else BAND_COL[1] if v < 70 else BAND_COL[2] if v < 90 else BAND_COL[3] for v in m.plddt],
               s=4, zorder=2)
    ax.plot(x, regions.smooth(m.plddt, 11), color="k", lw=0.8, zorder=3)
    for f in ann["features"]:
        if f["type"] in ("Domain", "Zinc finger", "DNA binding"):
            ax.axvspan(f["start"], f["end"], ymin=0.0, ymax=0.06, color="tab:green", zorder=4)
            ax.text((f["start"] + f["end"]) / 2, 4.5, f["description"][:14], ha="center", fontsize=6, color="k", zorder=5)
    ax.axhline(50, color="r", lw=0.5, ls="--")
    ax.set_ylim(0, 100); ax.set_xlim(1, len(m)); ax.set_ylabel("pLDDT"); ax.set_title(title, fontsize=9, loc="left")


def make_figures(cache, summary, per_res, auc):
    names = ["P35637", "Q13148", "P09874", "P42212"]
    fig, axs = plt.subplots(len(names), 1, figsize=(9, 8))
    for ax, acc in zip(axs, names):
        m, _, ann = cache[acc]
        track(ax, m, ann, f"{PROTEINS[acc]['name']} ({acc}); grey = predicted disordered; green bars = UniProt domains")
    axs[-1].set_xlabel("residue")
    fig.tight_layout(); fig.savefig(FIG / "01_plddt_tracks.png", dpi=150); plt.close(fig)

    m, pae, ann = cache["P09874"]
    doms = domains.pae_domains(pae, m.plddt)
    fig, ax = plt.subplots(figsize=(6, 5.3))
    im = ax.imshow(pae, cmap="Greens_r", vmin=0, vmax=30)
    for d in doms:
        ax.add_patch(plt.Rectangle((d["start"] - 1, d["start"] - 1), d["length"], d["length"], fill=False, ec="crimson", lw=1.2))
    for f in ann["features"]:
        if f["type"] in ("Domain", "Zinc finger", "DNA binding"):
            ax.plot([f["start"], f["end"]], [-12, -12], color="tab:blue", lw=3, clip_on=False)
    ax.set_title("PARP1 predicted aligned error\nred boxes: PAE domains; blue bars: UniProt domains", fontsize=9)
    fig.colorbar(im, label="PAE (A)"); ax.set_xlabel("aligned residue"); ax.set_ylabel("scored residue")
    fig.tight_layout(); fig.savefig(FIG / "02_parp1_pae_domains.png", dpi=150); plt.close(fig)

    fig, axs = plt.subplots(1, 2, figsize=(10, 4))
    d = per_res[per_res.annot_disordered | per_res.annot_structured]
    for lab, g, c in (("UniProt disordered", d[d.annot_disordered], "tab:orange"), ("UniProt domain / zinc finger", d[d.annot_structured], "tab:blue")):
        axs[0].hist(g.plddt, bins=np.arange(0, 101, 4), alpha=0.65, color=c, label=f"{lab} (n={len(g)})", density=True)
    axs[0].axvline(50, color="r", ls="--", lw=0.8); axs[0].set_xlabel("pLDDT"); axs[0].set_ylabel("density")
    axs[0].legend(fontsize=7); axs[0].set_title(f"pLDDT separates annotated disorder (AUROC {auc:.2f})", fontsize=9)
    sub = per_res.sample(4000, random_state=0)
    axs[1].scatter(sub.entropy25, sub.plddt, s=3, alpha=0.4, c=sub.qnsgy41, cmap="viridis")
    axs[1].set_xlabel("window Shannon entropy (bits, w=25)"); axs[1].set_ylabel("pLDDT")
    axs[1].set_title("Low complexity / QNSGY-rich windows (colour) are low-pLDDT", fontsize=9)
    fig.tight_layout(); fig.savefig(FIG / "03_benchmark.png", dpi=150); plt.close(fig)

    fig, ax = plt.subplots(figsize=(7, 3.5))
    s = summary.sort_values("frac_disordered_pred")
    ax.barh(s.protein, s.frac_disordered_pred, color="0.5")
    ax.set_xlabel("fraction of residues in predicted disordered regions"); fig.tight_layout()
    fig.savefig(FIG / "04_disorder_fraction.png", dpi=150); plt.close(fig)


if __name__ == "__main__":
    main()
