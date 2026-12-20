"""
make_si_tables.py: Supporting Information tables for the journal version (10,282 release).
Every value is read from the NAS outputs. Run with env openmpipi:   python make_si_tables.py
Writes tableS_*.tex next to this script (the reference-robustness table comes from make_tableS_reference.py).
"""
import glob
import os

import numpy as np
import pandas as pd
from sklearn.metrics import r2_score

HERE = os.path.dirname(os.path.abspath(__file__))
N = os.environ.get("ES_RESULTS", os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, "results_journal")) + "/"
CAL = [N + "ft_results_calvados_saxs", N + "ft_results_calvados_extra"]
SHUF = N + "shuffle_test/"
T = ["rg", "ree", "delta", "nu", "a0"]
HEAD = r"R$_g$ & R$_{ee}$ & $\Delta$ & $\nu$ & $A_0$"
NAMES = {"K_kestrel": "KESTREL", "A_scratch": "ESM2-8M, trained from random weights",
         "B_evo_ft": "ESM2-8M, fine-tuned from IDP-ESM2-8M",
         "E_frozen_shallow": "IDP-ESM2-8M, shallow", "C_frozen_deep": "IDP-ESM2-8M, deep",
         "O_idp150_shallow": "IDP-ESM2-150M, shallow", "N_idp150_deep": "IDP-ESM2-150M, deep",
         "J_prott5_shallow": "ProtT5-XL, shallow", "I_prott5_deep": "ProtT5-XL, deep",
         "H_seqdance_shallow": "SeqDance-35M, shallow", "G_seqdance_deep": "SeqDance-35M, deep",
         "M_geograph_shallow": "GeoGraph-2.2M, shallow", "L_geograph_deep": "GeoGraph-2.2M, deep",
         "F_random_shallow": "ESM2-8M random weights, shallow", "D_frozen_random": "ESM2-8M random weights, deep",
         "P_esm2_deep": "ESM2-8M, deep", "Q_esm2_shallow": "ESM2-8M, shallow"}
ORDER = ["K_kestrel", "A_scratch", "B_evo_ft", "E_frozen_shallow", "C_frozen_deep", "O_idp150_shallow", "N_idp150_deep",
         "J_prott5_shallow", "I_prott5_deep", "H_seqdance_shallow", "G_seqdance_deep", "M_geograph_shallow",
         "L_geograph_deep", "F_random_shallow", "D_frozen_random"]


def table(name, caption, label, colspec, header, rows, small=True):
    """Write one table; wide tables are scaled to the text width with resizebox."""
    import re
    rows = [re.sub(r"(?<![\w$.])-(?=\d)", "$-$", re.sub(r"(?<![\w.])-0\.0+(?![\d])", lambda m: m.group(0)[1:], r))
            for r in rows]
    body = "\n".join("    " + r + r" \\" for r in rows)
    tab = (f"  \\begin{{tabular}}{{{colspec}}}\n    \\toprule\n    {header} \\\\\n    \\midrule\n{body}\n"
           f"    \\bottomrule\n  \\end{{tabular}}")
    tex = (f"%% made by make_si_tables.py\n\\begin{{table}}[p]\n  \\caption{{{caption}}}\n  \\label{{{label}}}\n"
           f"  \\centering{chr(92) + 'small' if small else ''}\n  \\resizebox{{\\ifdim\\width>\\linewidth\\linewidth\\else\\width\\fi}}{{!}}{{%\n{tab}}}\n\\end{{table}}\n")
    open(os.path.join(HERE, f"{name}.tex"), "w").write(tex)
    print("wrote", name)


def ood(dirs, files=None):
    d = pd.concat([pd.read_csv(f"{x}/all_results.csv") for x in dirs] + [pd.read_csv(f) for f in (files or [])])
    return d[d.split == "ood_viruses"].drop_duplicates(["arm", "seed"])


def pm(v):
    return f"{v.mean():.3f} $\\pm$ {v.sem():.3f}"


# S1, S2: viral R2 for every configuration, both force fields
AB = glob.glob(SHUF + "ft_results_shuffle/results_[AB]_*_s*.csv")
for lab, dirs, files, name in (("CALVADOS-2", CAL, AB, "tableS_r2_calvados"),
                               ("Mpipi-Recharged", [N + "ft_results_recharged_saxs"], [], "tableS_r2_recharged")):
    o = ood(dirs, files)
    rows = [f"{NAMES[a]} & " + " & ".join(pm(o[o.arm == a][t]) for t in T) for a in ORDER if a in set(o.arm)]
    table(name, f"Accuracy (R$^2$) on the 1,015 held-out sequences from Viruses with {lab} labels, mean and standard "
          f"error over three seeds.", f"tbl:r2_{'cal' if lab.startswith('C') else 'rech'}", "lccccc",
          "Model & " + HEAD, rows)

# S3: SAXS per model (primary 51 constructs)
s = pd.read_csv(os.environ.get("SAXS_EVAL", N + "saxs_eval_63.csv"))
s = s[(s.set == "strict") & (s.n_res <= 256)].set_index("traj_id")
st, nres = s.saxs_rg_nm, s.n_res
nu_eff = lambda rg: np.log(rg / 0.1963) / np.log(nres)
rows = []
for lab, col in (("CALVADOS-2 simulations", "cal_rg_nm"), ("Mpipi-Recharged simulations", "rech_rg_nm")):
    p = s[col]
    rows.append(f"{lab} & {100*np.mean(np.abs(p-st)/st):.1f} & {np.corrcoef(st, p)[0,1]:.2f} & "
                f"{np.corrcoef(nu_eff(st), nu_eff(p))[0,1]:.2f}")
bio = pd.read_csv(os.environ.get("BIOEMU_RG", N + "BioEmu/bioemu_rg_per_construct.csv"))
b = bio.set_index("traj_id").bioemu_rg_nm.reindex(st.index)
rows.append(f"BioEmu ensembles & {100*np.mean(np.abs(b-st)/st):.1f} & {np.corrcoef(st, b)[0,1]:.2f} & "
            f"{np.corrcoef(nu_eff(st), nu_eff(b))[0,1]:.2f}")
for lab, run in (("CALVADOS-2", N + "ft_results_calvados_saxs"), ("Mpipi-Recharged", N + "ft_results_recharged_saxs")):
    for a in ["K_kestrel", "E_frozen_shallow", "C_frozen_deep", "N_idp150_deep", "I_prott5_deep", "G_seqdance_deep",
              "L_geograph_deep"]:
        m, r, rn = [], [], []
        for f in glob.glob(f"{run}/preds_{a}_s*_saxs_eval_63.csv"):
            p = pd.read_csv(f).set_index("traj_id").rg_pred.reindex(st.index)
            m.append(100 * np.mean(np.abs(p - st) / st)); r.append(np.corrcoef(st, p)[0, 1])
            rn.append(np.corrcoef(nu_eff(st), nu_eff(p))[0, 1])
        rows.append(f"{NAMES[a]}, {lab} labels & {np.mean(m):.1f} & {np.mean(r):.2f} & {np.mean(rn):.2f}")
table("tableS_saxs", "Radius of gyration against SAXS for the 51 disordered constructs of up to 256 residues, as mean "
      "absolute relative error (\\%), Pearson correlation, and correlation of the length-normalized exponent "
      "$\\nu_\\mathrm{eff}$. Model values are means over three seeds.", "tbl:saxs_all", "lccc",
      "Ensemble or model & Error (\\%) & r (R$_g$) & r ($\\nu_\\mathrm{eff}$)", rows)

# S4: ATLAS
o = ood([N + "ft_results_atlas"])
AT = ["log_rmsf", "rg_nm", "helix_frac", "strand_frac", "coil_frac"]
rows = [f"{NAMES[a]} & " + " & ".join(pm(o[o.arm == a][t]) for t in AT)
        for a in ["K_kestrel", "A_scratch", "B_evo_ft", "E_frozen_shallow", "C_frozen_deep", "Q_esm2_shallow",
                  "P_esm2_deep", "N_idp150_deep", "I_prott5_deep"] if a in set(o.arm)]
table("tableS_atlas", "Accuracy (R$^2$) on the 201 folded proteins of the 101 held-out fold groups of ATLAS, mean and "
      "standard error over three seeds (874 training proteins).", "tbl:atlas", "lccccc",
      "Model & log RMSF & R$_g$ & helix & strand & coil", rows)

# S5: per taxon, shallow-probe ES and gains of simulation-pretrained encoders over training from random weights
R = SHUF + "ft_results_shuffle/"
def per_taxon(arm):
    out = []
    for seed in (42, 67, 93):
        for sp in ("bender_test", "ood_viruses"):
            p = pd.read_csv(f"{R}preds_{arm}_s{seed}_{sp}.csv")
            for k, g in p.groupby("kingdom"):
                out.append({"seed": seed, "kingdom": k, "n": len(g),
                            **{t: r2_score(g[t + "_true"], g[t + "_pred"]) for t in T}})
    return pd.DataFrame(out).groupby("kingdom")[T + ["n"]].mean()
E, K, A, G, L = (per_taxon(a) for a in ("E_frozen_shallow", "K_kestrel", "A_scratch", "G_seqdance_deep", "L_geograph_deep"))
es = E[T] / K[T]
rows = [f"{k} & {E.loc[k,'n']:.0f} & " + " & ".join(f"{es.loc[k,t]:.2f}" for t in T) + " & "
        + f"{G.loc[k,'nu']-A.loc[k,'nu']:+.3f} & {L.loc[k,'nu']-A.loc[k,'nu']:+.3f}" for k in es.index]
table("tableS_taxa", "Results within each taxon (test splits of the three seeds and the held-out sequences from Viruses). "
      "Shallow-probe ES of frozen IDP-ESM2-8M against KESTREL, and the gain in R$^2$ on $\\nu$ of frozen SeqDance and "
      "GeoGraph (deep probe) over ESM2-8M trained from random weights. Per-taxon test sets are small, so single entries "
      "are noisy, and ES is undefined in sign where the reference itself scores near zero.", "tbl:taxa", "lrccccccc",
      "Taxon & n & R$_g$ & R$_{ee}$ & $\\Delta$ & $\\nu$ & $A_0$ & SeqDance & GeoGraph", rows)

# S6: shuffle test, every configuration
sc = pd.concat([pd.read_csv(SHUF + "shuffle_scores_wt_vs_shuffle_per_seed.csv"),
                pd.read_csv(SHUF + "shuffle_scores_extra_wt_vs_shuffle_per_seed.csv")])
am = pd.concat([pd.read_csv(SHUF + "shuffle_scores_among_shuffles_per_seed.csv"),
                pd.read_csv(SHUF + "shuffle_scores_extra_among_shuffles_per_seed.csv")])
h, v = sc[sc.subset == "held-out wild types"], sc[sc.subset == "viral wild types"]
rows = []
for a in ORDER:
    x, y, z = h[h.arm == a], v[v.arm == a], am[am.arm == a]
    rows.append(f"{NAMES[a]} & {pm(x.pearson_r)} & {x.spearman_rho.mean():.2f} & {pm(x.slope)} & "
                f"{y.pearson_r.mean():.2f} & {y.slope.mean():.2f} & {z.pearson_r.mean():.2f}")
table("tableS_shuffles", "Shuffle test. Predicted against simulated change in $\\nu$ from parent to the mean of its "
      "three shuffles, for parents never seen in training (105 to 108 per seed) and for the 54 parents from Viruses, "
      "mean (and standard error) over three seeds. The last column correlates predicted and simulated $\\nu$ among the "
      "three shuffles of each parent after subtracting the parent mean (1,749 shuffles).", "tbl:shuffles", "lcccccc",
      "Model & r & $\\rho$ & slope & r (Viruses) & slope (Viruses) & r (among shuffles)", rows)

# S7: log p, embedding and descriptor baselines
P = N + "probe_analyses_10282/"
lp = pd.read_csv(P + "logp_baseline.csv").groupby(["features", "model", "target"]).r2_ood.mean()
db = pd.read_csv(P + "descriptor_baseline.csv").groupby(["features", "model", "target"]).r2_ood.mean()
rows = []
for feats, lab in (("length", "length"), ("logp", "log p"), ("logp+length", "log p + length"),
                   ("IDP-ESM2-8M", "IDP-ESM2-8M embedding")):
    for mod in ("ridge", "gbt"):
        rows.append(f"{lab} & {'boosted trees' if mod=='gbt' else 'ridge'} & " + " & ".join(f"{lp[(feats,mod,t)]:.2f}" for t in T))
for feats, lab in (("composition+length", "composition + length"), ("composition-derived", "+ net charge, FCR, hydropathy"),
                   ("descriptors", "+ $\\kappa$, SCD, SHD")):
    for mod in ("ridge", "gbt"):
        rows.append(f"{lab} & {'boosted trees' if mod=='gbt' else 'ridge'} & " + " & ".join(f"{db[(feats,mod,t)]:.2f}" for t in T))
table("tableS_baselines", "Accuracy (R$^2$) on sequences from Viruses of regressors on the PLM log-likelihood, length, the "
      "mean-pooled IDP-ESM2-8M embedding and hand-crafted sequence descriptors, mean of three seeds.", "tbl:baselines",
      "llccccc", "Features & Regressor & " + HEAD, rows)

# S8: charge decoding and charge from log p
cd = pd.read_csv(P + "charge_decoding.csv").groupby(["representation", "feature"]).r2_ood.mean()
cl = pd.read_csv(P + "charge_from_logp.csv").groupby(["model", "feature"]).r2_ood.mean()
F = ["FCR", "NCPR", "abs_NCPR", "kappa", "SCD", "SHD"]
rows = [f"{lab} & " + " & ".join(f"{cd[(rep,f)]:.2f}" for f in F)
        for rep, lab in (("IDP-ESM2-8M", "IDP-ESM2-8M, ridge"), ("random-init", "random weights, ridge"),
                         ("composition", "composition, ridge"))]
rows += [f"log p + length, {'boosted trees' if m=='gbt' else 'ridge'} & " + " & ".join(f"{cl[(m,f)]:.2f}" for f in F)
         for m in ("ridge", "gbt")]
table("tableS_charge", "Decoding of charge descriptors on sequences from Viruses (R$^2$, mean of three seeds). $\\kappa$ is "
      "scored on the 1,014 sequences where it is defined.", "tbl:charge", "lcccccc",
      "Representation & FCR & NCPR & |NCPR| & $\\kappa$ & SCD & SHD", rows)

# S9: DMS
dms = pd.read_csv(N + "ProteinGym/idr_dms_llr_spearman.csv")
names = {"GCN4_YEAST_Staller_2018": "GCN4 activation domain (binding)",
         "B2L11_HUMAN_Dutta_2010_binding-Mcl-1": "BIM BH3 motif (binding to Mcl-1)",
         "SYUA_HUMAN_Newberry_2020": "$\\alpha$-synuclein (yeast growth)",
         "TADBP_HUMAN_Bolognesi_2019": "TDP-43 low-complexity domain (toxicity)",
         "REV_HV1H2_Fernandes_2016": "HIV Rev (viral replication)", "TAT_HV1BR_Fernandes_2016": "HIV Tat (viral replication)"}
pv = dms.pivot_table(index="assay", columns="model", values="spearman")
nv = dms.groupby("assay").n_variants.first()
rows = [f"{names[a]} & {nv[a]:,} & " + " & ".join(f"{pv.loc[a,m]:.2f}" for m in ("IDP-ESM2-8M", "ESM2-8M (UniRef50)", "IDP-ESM2-150M"))
        for a in names]
rows.append("Mean & & " + " & ".join(f"{pv[m].mean():.2f}" for m in ("IDP-ESM2-8M", "ESM2-8M (UniRef50)", "IDP-ESM2-150M")))
table("tableS_dms", "Spearman correlation between masked log-likelihood ratios and measured fitness for six deep "
      "mutational scanning assays of disordered regions from ProteinGym.", "tbl:dms", "lrccc",
      "Assay (phenotype) & Variants & IDP-ESM2-8M & ESM2-8M & IDP-ESM2-150M", rows)

# S10: label budget
lb = pd.read_csv(N + "ACS_figures_source_data/fig5b_label_budget.csv")
pvt = lb.pivot_table(index="arm", columns="n_train", values="nu_r2")
se = lb.pivot_table(index="arm", columns="n_train", values="sem")
rows = [f"{NAMES[a]} & " + " & ".join(f"{pvt.loc[a,n]:.2f} $\\pm$ {se.loc[a,n]:.2f}" for n in pvt.columns)
        for a in ["B_evo_ft", "A_scratch", "C_frozen_deep", "K_kestrel"]]
k32 = pd.read_csv(N + "ft_results_bender_small_k32/all_results.csv")
k32 = k32[(k32.split == "ood_viruses") & (k32.arm == "K_kestrel")].nu
rows.append(f"KESTREL, batch of 32 & {k32.mean():.2f} $\\pm$ {k32.sem():.2f} & & &")
table("tableS_budget", "Accuracy on $\\nu$ (R$^2$ on sequences from Viruses, mean and standard error over three seeds) "
      "against the number of training sequences. KESTREL uses its original batch of 256 unless stated.", "tbl:budget",
      "lcccc", "Model & 890 & 2,000 & 4,000 & 7,408", rows)
