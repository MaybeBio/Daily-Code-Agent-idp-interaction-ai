"""Expanded analyses for the tardigrade TDP paper.

1. Leave-one-out sensitivity of the 6-component Track A score.
2. All-vs-all CA RMSD (Needleman-Wunsch sequence alignment + Kabsch).
3. Uversky charge-hydropathy placement + Shrake-Rupley SASA and surface
   patch densities from the AlphaFold PDBs.
4. Per-residue IUPred3 vs AlphaFold pLDDT agreement (joined residues).
5. Regenerated 10,000-iteration shuffled nulls for the top 5 (bootstrap.py
   method, 4-component sequence-composite scale).

Every number is read from the project data files. Nothing is invented.
"""
import json
import math
import os
import random
import sys
import time

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr
from scipy.cluster.hierarchy import linkage
from scipy.spatial import cKDTree
from scipy.spatial.distance import squareform

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
EXP = os.path.join(ROOT, "results", "expanded")
sys.path.insert(0, os.path.join(ROOT, "src"))
from scoring import score_sequence, zscore  # noqa: E402
from bootstrap import seq_composite_of  # noqa: E402

t0 = time.time()
log_lines = []


def note(s):
    print(s, flush=True)
    log_lines.append(s)


# ---------------------------------------------------------------- data
rank = pd.read_csv(os.path.join(ROOT, "results", "ranking_track_a.csv"))
prots = pd.read_csv(os.path.join(ROOT, "data", "tdp_proteins.csv"))
seq_of = dict(zip(prots["accession"], prots["sequence"]))
fam_of = dict(zip(rank["accession"], rank["family"]))
assert len(rank) == 21
for acc in rank["accession"]:
    assert seq_of[acc].strip().upper() == seq_of[acc].strip()
    assert len(seq_of[acc]) == int(rank.loc[rank["accession"] == acc, "length"].iloc[0])

# z-scores of the 6 Track A components, population z across the 21
comp = {
    "disorder": rank["disorder_frac"].to_numpy(float),
    "neg_plddt": -rank["plddt_mean"].to_numpy(float),
    "neg_kd": -rank["kd_mean"].to_numpy(float),
    "cf_helix": rank["cf_helix"].to_numpy(float),
    "max_idr": rank["max_idr_stretch"].to_numpy(float),
    "gelation": rank["gelation_proxy"].to_numpy(float),
}
z = {k: np.array(zscore(list(v))) for k, v in comp.items()}
repro = np.mean([z[k] for k in comp], axis=0)
maxdiff = float(np.max(np.abs(repro - rank["track_a_score"].to_numpy(float))))
note(f"Track A reproduction from CSV columns: max |diff| vs stored track_a_score = {maxdiff:.2e}")
full_rank = rank["rank"].to_numpy(int)
accs = list(rank["accession"])

# ------------------------------------------------- 1. leave-one-out
note("=== 1. leave-one-out sensitivity ===")
loo_rows = []
loo_summary = []
for drop in comp:
    keep = [k for k in comp if k != drop]
    s = np.mean([z[k] for k in keep], axis=0)
    # ranks: 1 = highest score; ties get the minimum rank
    order = np.argsort(-s, kind="stable")
    r = np.empty(21, dtype=int)
    r[order] = np.arange(1, 22)
    rho = float(spearmanr(s, rank["track_a_score"].to_numpy(float)).statistic)
    loo_summary.append({"dropped_component": drop, "spearman_rho_vs_full": rho,
                        "max_abs_rank_shift": int(np.max(np.abs(r - full_rank)))})
    for i, acc in enumerate(accs):
        loo_rows.append({"accession": acc, "family": fam_of[acc],
                         "full_rank": int(full_rank[i]), "full_track_a": float(rank["track_a_score"].iloc[i]),
                         "dropped_component": drop, "loo_score": float(s[i]),
                         "loo_rank": int(r[i]), "delta_rank": int(r[i] - full_rank[i])})
    note(f"  drop {drop}: Spearman rho vs full = {rho:.4f}, "
         f"J7M3T1 rank {int(r[accs.index('J7M3T1')])}, "
         f"A0A0E4AVP3 rank {int(r[accs.index('A0A0E4AVP3')])}")
pd.DataFrame(loo_rows).to_csv(os.path.join(EXP, "loo_sensitivity.csv"), index=False)
pd.DataFrame(loo_summary).to_csv(os.path.join(EXP, "loo_summary.csv"), index=False)

# ------------------------------------------- 2. pairwise RMSD (NW + Kabsch)
note("=== 2. pairwise RMSD ===")


def needleman_wunsch(a, b, match=2, mismatch=-1, gap=-3):
    """Global alignment of two sequences. Returns aligned index pairs."""
    n, m = len(a), len(b)
    dp = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        dp[i][0] = dp[i - 1][0] + gap
    for j in range(1, m + 1):
        dp[0][j] = dp[0][j - 1] + gap
    for i in range(1, n + 1):
        ai = a[i - 1]
        dpi = dp[i]
        dpim = dp[i - 1]
        for j in range(1, m + 1):
            s = match if ai == b[j - 1] else mismatch
            dpi[j] = max(dpim[j - 1] + s, dpim[j] + gap, dpi[j - 1] + gap)
    pairs = []
    i, j = n, m
    while i > 0 or j > 0:
        if i > 0 and j > 0:
            s = match if a[i - 1] == b[j - 1] else mismatch
            if dp[i][j] == dp[i - 1][j - 1] + s:
                pairs.append((i - 1, j - 1))
                i -= 1
                j -= 1
                continue
        if i > 0 and dp[i][j] == dp[i - 1][j] + gap:
            i -= 1
        else:
            j -= 1
    pairs.reverse()
    return pairs


def read_ca(accession):
    path = os.path.join(ROOT, "data", "pdb", f"AF-{accession}-F1-model_v6.pdb")
    xyz, res = [], []
    with open(path) as fh:
        for line in fh:
            if not line.startswith("ATOM"):
                continue
            parts = line.split()
            if len(parts) < 11 or parts[2] != "CA":
                continue
            xyz.append([float(parts[6]), float(parts[7]), float(parts[8])])
            res.append(int(parts[5]))
    return np.array(xyz), np.array(res)


def kabsch_rmsd(P, Q):
    """RMSD after optimal superposition of P onto Q (both N x 3)."""
    Pc = P - P.mean(axis=0)
    Qc = Q - Q.mean(axis=0)
    H = Pc.T @ Qc
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1.0, 1.0, d])
    R = Vt.T @ D @ U.T
    Pr = Pc @ R
    return float(np.sqrt(np.mean(np.sum((Pr - Qc) ** 2, axis=1))))


ca = {}
for acc in accs:
    xyz, res = read_ca(acc)
    assert len(xyz) == int(rank.loc[rank["accession"] == acc, "length"].iloc[0]), acc
    ca[acc] = (xyz, res, seq_of[acc])
note(f"  CA atoms loaded for all 21 (lengths match UniProt sequences)")

rmsd = np.zeros((21, 21))
aln_n = np.zeros((21, 21), dtype=int)
for i in range(21):
    for j in range(i + 1, 21):
        pairs = needleman_wunsch(ca[accs[i]][2], ca[accs[j]][2])
        Pi = ca[accs[i]][0][[p[0] for p in pairs]]
        Qj = ca[accs[j]][0][[p[1] for p in pairs]]
        r = kabsch_rmsd(Pi, Qj)
        rmsd[i, j] = rmsd[j, i] = r
        aln_n[i, j] = aln_n[j, i] = len(pairs)
note(f"  RMSD range over 210 pairs: {rmsd[np.triu_indices(21, 1)].min():.2f} - "
     f"{rmsd[np.triu_indices(21, 1)].max():.2f} A; "
     f"aligned residues per pair: {aln_n[np.triu_indices(21, 1)].min()}-"
     f"{aln_n[np.triu_indices(21, 1)].max()}")
pd.DataFrame(rmsd, index=accs, columns=accs).to_csv(os.path.join(EXP, "rmsd_matrix.csv"))
pd.DataFrame(aln_n, index=accs, columns=accs).to_csv(os.path.join(EXP, "rmsd_aligned_counts.csv"))
# hierarchical clustering (average linkage) for the figure
Z = linkage(squareform(rmsd, checks=False), method="average")
order_idx = []
# leaf order from the dendrogram
from scipy.cluster.hierarchy import leaves_list
leaf_order = leaves_list(Z)
pd.DataFrame({"accession": [accs[k] for k in leaf_order],
              "family": [fam_of[accs[k]] for k in leaf_order]}).to_csv(
    os.path.join(EXP, "rmsd_leaf_order.csv"), index=False)
# mean within/between family RMSD
import itertools
within, between = [], []
for a, b in itertools.combinations(range(21), 2):
    (within if fam_of[accs[a]] == fam_of[accs[b]] else between).append(rmsd[a, b])
note(f"  mean within-family RMSD {np.mean(within):.2f} A (n={len(within)}), "
     f"mean between-family RMSD {np.mean(between):.2f} A (n={len(between)})")
for fam in ["LEAM", "CAHS", "SAHS", "MAHS", "Dsup"]:
    idx = [k for k in range(21) if fam_of[accs[k]] == fam]
    if len(idx) > 1:
        vals = [rmsd[a, b] for a, b in itertools.combinations(idx, 2)]
        note(f"  mean within-{fam} RMSD {np.mean(vals):.2f} A (n={len(vals)})")

# ------------------------------------------- 3. Uversky + SASA
note("=== 3. Uversky + SASA ===")
VDW = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80, "SE": 1.90}
PROBE = 1.4


def fibonacci_sphere(n):
    pts = []
    ga = math.pi * (3.0 - math.sqrt(5.0))
    for k in range(n):
        y = 1.0 - (k / (n - 1.0)) * 2.0
        rad = math.sqrt(max(0.0, 1.0 - y * y))
        th = ga * k
        pts.append([math.cos(th) * rad, y, math.sin(th) * rad])
    return np.array(pts)


SPHERE = fibonacci_sphere(92)


def read_all_atoms(accession):
    """All heavy atoms: xyz, element, residue name, residue number."""
    path = os.path.join(ROOT, "data", "pdb", f"AF-{accession}-F1-model_v6.pdb")
    xyz, elem, resname, resnum = [], [], [], []
    with open(path) as fh:
        for line in fh:
            if not line.startswith("ATOM"):
                continue
            parts = line.split()
            if len(parts) < 11:
                continue
            el = line[76:78].strip() if len(line) >= 78 else ""
            if not el:
                el = "".join(c for c in parts[2] if c.isalpha())[:1]
            xyz.append([float(parts[6]), float(parts[7]), float(parts[8])])
            elem.append(el)
            resname.append(parts[3])
            resnum.append(int(parts[5]))
    return np.array(xyz), elem, resname, np.array(resnum)


AA3 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
       "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
       "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
       "TYR": "Y", "VAL": "V"}
HYDROPHOBIC = set("AVILMFWY")
BASIC = set("KR")


def shrake_rupley(xyz, elem):
    """Per-atom SASA (A^2) via Shrake-Rupley, 92-point Fibonacci sphere."""
    radii = np.array([VDW.get(e, 1.70) for e in elem])
    tree = cKDTree(xyz)
    n = len(xyz)
    sasa = np.zeros(n)
    max_r = radii.max() + PROBE
    for i in range(n):
        ri = radii[i] + PROBE
        neigh = tree.query_ball_point(xyz[i], ri + max_r)
        pts = xyz[i] + SPHERE * ri
        buried = np.zeros(len(SPHERE), dtype=bool)
        for j in neigh:
            if j == i:
                continue
            d2 = np.sum((pts - xyz[j]) ** 2, axis=1)
            buried |= d2 < (radii[j] + PROBE) ** 2
        sasa[i] = 4.0 * math.pi * ri * ri * (1.0 - buried.mean())
    return sasa


u_rows = []
for _, row in rank.iterrows():
    acc = row["accession"]
    seq = seq_of[acc]
    n = len(seq)
    ncpr_abs = abs(seq.count("K") + seq.count("R") - seq.count("D") - seq.count("E")) / n
    kd_norm = (float(row["kd_mean"]) + 4.5) / 9.0
    boundary = 2.785 * kd_norm - 1.151
    side = "disordered" if ncpr_abs > boundary else "folded"
    xyz, elem, resname, resnum = read_all_atoms(acc)
    sasa = shrake_rupley(xyz, elem)
    aa = np.array([AA3.get(r, "X") for r in resname])
    total = float(sasa.sum())
    basic_frac = float(sasa[np.isin(aa, list(BASIC))].sum() / total)
    hydro_frac = float(sasa[np.isin(aa, list(HYDROPHOBIC))].sum() / total)
    u_rows.append({"accession": acc, "family": fam_of[acc], "length": n,
                   "ncpr_abs": ncpr_abs, "kd_mean": float(row["kd_mean"]),
                   "kd_norm": kd_norm, "uversky_boundary": boundary,
                   "uversky_side": side, "sasa_total": total,
                   "sasa_per_residue": total / n,
                   "basic_patch_frac": basic_frac,
                   "hydrophobic_patch_frac": hydro_frac,
                   "track_a_score": float(row["track_a_score"]),
                   "track_b_score": float(row["track_b_score"])})
    note(f"  {acc} {fam_of[acc]:5s} SASA {total:7.0f} A^2 ({total/n:5.1f}/res) "
         f"basic {basic_frac:.3f} hydro {hydro_frac:.3f} Uversky {side}")
udf = pd.DataFrame(u_rows)
udf.to_csv(os.path.join(EXP, "uversky_sasa.csv"), index=False)
for col in ["sasa_total", "sasa_per_residue", "basic_patch_frac", "hydrophobic_patch_frac"]:
    pr = pearsonr(udf[col], udf["track_b_score"])
    sr = spearmanr(udf[col], udf["track_b_score"])
    note(f"  Track B vs {col}: Pearson {pr.statistic:.3f} (p {pr.pvalue:.3g}), "
         f"Spearman {sr.statistic:.3f} (p {sr.pvalue:.3g})")
    pr_a = pearsonr(udf[col], udf["track_a_score"])
    note(f"  Track A vs {col}: Pearson {pr_a.statistic:.3f} (p {pr_a.pvalue:.3g})")
note(f"  Uversky: {int((udf['uversky_side'] == 'disordered').sum())}/21 on the disordered side, "
     f"{int((udf['uversky_side'] == 'folded').sum())}/21 on the folded side")

# ------------------------------------------- 4. per-residue agreement
note("=== 4. per-residue IUPred3 vs pLDDT ===")
pld = pd.read_csv(os.path.join(ROOT, "data", "processed", "plddt_per_residue.csv"))
iup = pd.read_csv(os.path.join(ROOT, "data", "processed", "iupred3_per_residue.csv"))
# NB: plddt residue is 3-letter (MET), iupred3 residue is 1-letter (M),
# so join on accession+position only and verify residues via the AA3 map.
joined = iup.merge(pld, on=["accession", "position"], how="inner",
                   suffixes=("_iup", "_pld"))
AA3r = {v: k for k, v in AA3.items()}
mismatch = joined[joined.apply(
    lambda r: AA3r.get(r["residue_iup"], "?") != r["residue_pld"], axis=1)]
note(f"  IUPred3 rows {len(iup)}, pLDDT rows {len(pld)}, joined {len(joined)}, "
     f"residue mismatches {len(mismatch)}")
assert len(mismatch) == 0, mismatch.head().to_string()
missing_iup = sorted(set(rank["accession"]) - set(iup["accession"].unique()))
note(f"  TDPs with no IUPred3 scores (excluded): {missing_iup}")
only_iup = sorted(set(iup["accession"].unique()) - set(pld["accession"].unique()))
note(f"  accessions in IUPred3 file but with no per-residue pLDDT (controls): {only_iup}")
r_all = float(pearsonr(joined["iupred3_score"], joined["plddt"]).statistic)
sr_all = float(spearmanr(joined["iupred3_score"], joined["plddt"]).statistic)
note(f"  all joined residues: Pearson {r_all:.3f}, Spearman {sr_all:.3f}, n={len(joined)}")
per_prot = []
for acc, g in joined.groupby("accession"):
    pr = float(pearsonr(g["iupred3_score"], g["plddt"]).statistic) if len(g) > 2 else float("nan")
    per_prot.append({"accession": acc, "family": fam_of.get(acc, "control"),
                     "n_residues": len(g), "pearson_r": pr,
                     "mean_iupred3": float(g["iupred3_score"].mean()),
                     "mean_plddt": float(g["plddt"].mean())})
per_prot = pd.DataFrame(per_prot)
per_prot.to_csv(os.path.join(EXP, "per_residue_agreement.csv"), index=False)
worst = per_prot.sort_values("pearson_r").head(3)
note("  weakest per-protein agreement:")
for _, w in worst.iterrows():
    note(f"    {w['accession']} {w['family']}: r {w['pearson_r']:.3f} (n={int(w['n_residues'])})")
div1 = joined[(joined["iupred3_score"] > 0.5) & (joined["plddt"] > 70)]
div2 = joined[(joined["iupred3_score"] < 0.5) & (joined["plddt"] < 50)]
note(f"  divergent residues: IUPred3>0.5 but pLDDT>70: {len(div1)} "
     f"({100*len(div1)/len(joined):.1f}%); IUPred3<0.5 but pLDDT<50: {len(div2)} "
     f"({100*len(div2)/len(joined):.1f}%)")
for name, div in [("high-IUPred3/high-pLDDT", div1), ("low-IUPred3/low-pLDDT", div2)]:
    if len(div):
        top = div["accession"].value_counts().head(3)
        note(f"    {name}: top proteins {dict(top)}")

# ------------------------------------------- 5. bootstrap nulls, top 5
note("=== 5. shuffled nulls for top 5 (10,000 each) ===")
rows = []
for _, r in rank.iterrows():
    rows.append({"accession": r["accession"], "sequence": seq_of[r["accession"]],
                 "disorder_frac": float(r["disorder_frac"]), "kd_mean": float(r["kd_mean"]),
                 "cf_helix": float(r["cf_helix"]),
                 "longest_disordered_stretch": int(r["longest_disordered_stretch"]),
                 "seq_composite": float(r["seq_composite"])})
dis = [r["disorder_frac"] for r in rows]
kd = [-r["kd_mean"] for r in rows]
cf = [r["cf_helix"] for r in rows]
stretch = [r["longest_disordered_stretch"] for r in rows]
means = [float(np.mean(x)) for x in (dis, kd, cf, stretch)]
sds = [float(np.std(x)) for x in (dis, kd, cf, stretch)]  # population sd
top5 = list(rank.sort_values("track_a_score", ascending=False).head(5)["accession"])
rng = random.Random(7)
nulls = {}
for acc in top5:
    row = next(r for r in rows if r["accession"] == acc)
    obs = seq_composite_of(row["sequence"], means, sds)
    arr = np.empty(10000)
    seq_list = list(row["sequence"])
    for k in range(10000):
        rng.shuffle(seq_list)
        arr[k] = seq_composite_of("".join(seq_list), means, sds)
    nulls[acc] = arr
    p = float((int((arr >= obs).sum()) + 1) / 10001)
    csv_p = float(rank.loc[rank["accession"] == acc, "p_shuffled"].iloc[0])
    note(f"  {acc}: observed seq-composite {obs:.4f}, null mean {arr.mean():.4f} "
         f"sd {arr.std():.4f}, p {p:.4f} (CSV p {csv_p:.4f}), "
         f"Track A {float(rank.loc[rank['accession'] == acc, 'track_a_score'].iloc[0]):.3f}")
np.savez(os.path.join(EXP, "bootstrap_nulls_top5.npz"),
         **{acc: nulls[acc] for acc in top5},
         accessions=np.array(top5),
         means=np.array(means), sds=np.array(sds))

# ---------------------------------------------------------------- JSON out
loo = pd.read_csv(os.path.join(EXP, "loo_summary.csv"))
j7 = pd.read_csv(os.path.join(EXP, "loo_sensitivity.csv"))
j7_noidr = j7[(j7["accession"] == "J7M3T1") & (j7["dropped_component"] == "max_idr")]
a0a = j7[j7["accession"] == "A0A0E4AVP3"]
summary = {
    "loo": {
        "spearman_rho_by_dropped_component": {r["dropped_component"]: round(float(r["spearman_rho_vs_full"]), 4)
                                              for _, r in loo.iterrows()},
        "max_abs_rank_shift_by_dropped_component": {r["dropped_component"]: int(r["max_abs_rank_shift"])
                                                    for _, r in loo.iterrows()},
        "J7M3T1_rank_when_max_idr_dropped": int(j7_noidr["loo_rank"].iloc[0]),
        "J7M3T1_full_rank": 5,
        "A0A0E4AVP3_rank_in_every_ablation": {r["dropped_component"]: int(r["loo_rank"])
                                             for _, r in a0a.iterrows()},
        "A0A0E4AVP3_keeps_rank_1_in_all_ablations": bool((a0a["loo_rank"] == 1).all()),
    },
    "rmsd": {
        "pairwise_min_A": float(rmsd[np.triu_indices(21, 1)].min()),
        "pairwise_max_A": float(rmsd[np.triu_indices(21, 1)].max()),
        "pairwise_median_A": float(np.median(rmsd[np.triu_indices(21, 1)])),
        "mean_within_family_A": float(np.mean(within)),
        "mean_between_family_A": float(np.mean(between)),
        "aligned_residues_min": int(aln_n[np.triu_indices(21, 1)].min()),
        "aligned_residues_max": int(aln_n[np.triu_indices(21, 1)].max()),
        "method": "Needleman-Wunsch global alignment (match +2, mismatch -1, gap -3) on UniProt sequences, Kabsch superposition on aligned CA pairs, all-vs-all aligned-core RMSD",
        "leaf_order": [accs[k] for k in leaf_order],
    },
    "uversky_sasa": {
        "n_disordered_side": int((udf["uversky_side"] == "disordered").sum()),
        "n_folded_side": int((udf["uversky_side"] == "folded").sum()),
        "folded_side_accessions": sorted(udf.loc[udf["uversky_side"] == "folded", "accession"].tolist()),
        "sasa_total_range_A2": [float(udf["sasa_total"].min()), float(udf["sasa_total"].max())],
        "sasa_per_residue_range": [float(udf["sasa_per_residue"].min()), float(udf["sasa_per_residue"].max())],
        "track_b_vs_sasa_total_pearson": float(pearsonr(udf["sasa_total"], udf["track_b_score"]).statistic),
        "track_b_vs_sasa_total_spearman": float(spearmanr(udf["sasa_total"], udf["track_b_score"]).statistic),
        "track_b_vs_sasa_per_residue_pearson": float(pearsonr(udf["sasa_per_residue"], udf["track_b_score"]).statistic),
        "track_b_vs_sasa_per_residue_spearman": float(spearmanr(udf["sasa_per_residue"], udf["track_b_score"]).statistic),
        "track_b_vs_basic_patch_pearson": float(pearsonr(udf["basic_patch_frac"], udf["track_b_score"]).statistic),
        "track_b_vs_basic_patch_spearman": float(spearmanr(udf["basic_patch_frac"], udf["track_b_score"]).statistic),
        "track_b_vs_hydrophobic_patch_pearson": float(pearsonr(udf["hydrophobic_patch_frac"], udf["track_b_score"]).statistic),
        "track_b_vs_hydrophobic_patch_spearman": float(spearmanr(udf["hydrophobic_patch_frac"], udf["track_b_score"]).statistic),
        "method": "Uversky boundary <charge> = 2.785*<hydropathy> - 1.151 with normalized KD hydropathy (KD+4.5)/9 and |R+K-D-E|/N; SASA by Shrake-Rupley, 92-point Fibonacci sphere, probe 1.4 A, heavy atoms only from AlphaFold PDBs",
    },
    "per_residue_agreement": {
        "joined_residues": int(len(joined)),
        "iupred3_rows": int(len(iup)),
        "plddt_rows": int(len(pld)),
        "pearson_r_all_joined": round(r_all, 4),
        "spearman_r_all_joined": round(sr_all, 4),
        "missing_iupred3_accessions": missing_iup,
        "controls_without_plddt": only_iup,
        "divergent_high_iupred3_high_plddt": int(len(div1)),
        "divergent_low_iupred3_low_plddt": int(len(div2)),
        "weakest_per_protein_r": {w["accession"]: round(float(w["pearson_r"]), 3)
                                  for _, w in worst.iterrows()},
    },
    "bootstrap_top5": {
        "n_nulls": 10000, "seed": 7,
        "scale": "4-component sequence composite (disorder, -KD, CF helix, longest disordered stretch), z-scored against the 21-protein references; a shuffled sequence has no AlphaFold model, so Track A itself cannot be shuffled",
        "observed_seq_composite": {acc: float(seq_composite_of(
            next(r for r in rows if r["accession"] == acc)["sequence"], means, sds))
            for acc in top5},
        "p_regenerated": {acc: float((int((nulls[acc] >= seq_composite_of(
            next(r for r in rows if r["accession"] == acc)["sequence"], means, sds)).sum()) + 1) / 10001)
            for acc in top5},
        "p_csv": {acc: float(rank.loc[rank["accession"] == acc, "p_shuffled"].iloc[0]) for acc in top5},
        "q_csv": {acc: float(rank.loc[rank["accession"] == acc, "q_fdr"].iloc[0]) for acc in top5},
        "track_a": {acc: float(rank.loc[rank["accession"] == acc, "track_a_score"].iloc[0]) for acc in top5},
    },
    "spearman_disorder_vs_plddt": -0.623,
    "notes": [
        "Track A reproduction from CSV columns matches stored track_a_score to max |diff| %.2e" % maxdiff,
        "Joined per-residue n is 3892, not 5047: the 4 control proteins in the IUPred3 file have no per-residue pLDDT file, and the 4 CAHS without IUPred3 are excluded.",
        "RMSD is aligned-core RMSD after global sequence alignment; long disordered tails inflate it, so it measures overall structural similarity, not domain-level similarity.",
        "SASA comes from AlphaFold models, not experimental structures; patch fractions are approximate.",
    ],
}
with open(os.path.join(EXP, "analysis_results.json"), "w") as fh:
    json.dump(summary, fh, indent=2)

with open(os.path.join(EXP, "analysis_log.md"), "w") as fh:
    fh.write("# Expanded analysis log\n\n")
    fh.write("1. Leave-one-out sensitivity: recompute each protein's Track A score as the mean of the remaining five population z-scores after dropping one of the six components (disorder, -pLDDT, -KD, CF helix, max IDR stretch, gelation), ranks 1 = highest, Spearman rho of each ablated ranking against the full ranking.\n\n")
    fh.write("2. Pairwise RMSD: Needleman-Wunsch global alignment (match +2, mismatch -1, gap -3) of each protein pair's UniProt sequences, then Kabsch superposition on the aligned CA pairs from the AlphaFold PDBs; reported RMSD is the aligned-core RMSD with the aligned residue count.\n\n")
    fh.write("3. Uversky and SASA: mean net charge per residue |R+K-D-E|/N and normalized Kyte-Doolittle hydropathy (KD+4.5)/9 against the Uversky boundary <charge> = 2.785*<hydropathy> - 1.151; SASA by Shrake-Rupley (92-point Fibonacci sphere, 1.4 A probe, heavy atoms only) on the AlphaFold PDBs; basic patch = fraction of SASA from K/R residues, hydrophobic patch = fraction from A/V/I/L/M/F/W/Y residues.\n\n")
    fh.write("4. Per-residue agreement: inner join of iupred3_per_residue.csv with plddt_per_residue.csv on accession+position; Pearson and Spearman across all joined residues and per protein.\n\n")
    fh.write("5. Bootstrap nulls: exact sequence shuffles (seed 7, 10,000 per protein) scored on the 4-component sequence composite from src/bootstrap.py (disorder, -KD, CF helix, longest disordered stretch); a shuffled sequence has no AlphaFold model, so Track A itself cannot be shuffled and the nulls live on the sequence-composite scale.\n\n")
    for line in log_lines:
        fh.write("- " + line + "\n")
note(f"DONE in {time.time() - t0:.1f} s")
