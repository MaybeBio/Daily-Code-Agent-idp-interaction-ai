"""
make_atlas_bender.py

Folded-protein version of the benchmark, a control asking whether the shortfall is specific to
IDPs. Builds a BENDER-style CSV from the ATLAS summary table (ATLAS v2, 2024-11-18,
1,938 chains, all-atom CHARMM36m MD; CC BY-NC 4.0) that finetune_arms.py --target_set atlas
reads with the same arms, probes and training code.

Targets (five, so every probe head keeps its shape; KESTREL uses its geometric slots)
  log_rmsf     ln(avg_RMSF / Å)      MD flexibility, heavy-tailed so on a log scale
  rg_nm        avg_gyration / 10     MD radius of gyration
  helix_frac   alpha% / 100          secondary-structure fractions from the ATLAS table,
  strand_frac  beta%  / 100          a positive control where PLMs are known to do well
  coil_frac    coil%  / 100

Split
  cluster_id   fold group: CATH topology (C.A.T) of the first CATH domain, else ECOD X.H of
               the first ECOD domain, else the chain itself; groups that share a UniProt
               accession are merged, so the same protein never sits on both sides.
  is_ood       whole fold groups held out (about 15% of chains, fixed seed). This plays the
               role of the viral holdout; make_splits() splits the rest by cluster_id.
  kingdom      "Unknown" for every chain: organism is not the shift here, and KESTREL then
               uses one shared kingdom vector.
Only chains of <= 256 residues are kept, the length limit of every arm.
"""

import hashlib
import json
import os

import numpy as np
import pandas as pd

SRC = "/path/to/ES_results/ATLAS/2024_11_18_ATLAS_info.tsv"
OUT = "/path/to/ES_results/ATLAS/ATLAS_bender_format.csv"
MAX_LEN, OOD_FRAC, SEED = 256, 0.15, 0
TARGETS = ["log_rmsf", "rg_nm", "helix_frac", "strand_frac", "coil_frac"]


def first_id(s, depth):
    s = str(s).strip().strip('"')
    if s in ("", "-", "nan"):
        return None
    first = s.split(",")[0].strip()
    parts = first.split(".")
    return ".".join(parts[:depth]) if len(parts) >= depth else None


class UnionFind:
    def __init__(self):
        self.p = {}

    def find(self, x):
        self.p.setdefault(x, x)
        while self.p[x] != x:
            self.p[x] = self.p[self.p[x]]
            x = self.p[x]
        return x

    def union(self, a, b):
        self.p[self.find(a)] = self.find(b)


def sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def main():
    a = pd.read_csv(SRC, sep="\t")
    a = a[a["sequence"].str.len() <= MAX_LEN].reset_index(drop=True)

    fold = []
    for _, r in a.iterrows():
        c, e = first_id(r["CATH_ID"], 3), first_id(r["ECOD_ID"], 2)
        fold.append(f"CATH:{c}" if c else f"ECOD:{e}" if e else f"PDB:{r['PDB']}")
    a["fold_group"] = fold

    uf = UnionFind()
    for _, r in a.iterrows():
        uf.find(r["fold_group"])
        u = str(r["UniProt"]).strip()
        if u and u not in ("-", "nan"):
            uf.union(r["fold_group"], f"UNIPROT:{u}")
    roots = [uf.find(g) for g in a["fold_group"]]
    codes = {g: i for i, g in enumerate(sorted(set(roots)))}
    a["cluster_id"] = [codes[g] for g in roots]

    rng = np.random.default_rng(SEED)
    sizes = a["cluster_id"].value_counts()
    order = rng.permutation(sizes.index.values)
    held, n = set(), 0
    for c in order:
        if n >= OOD_FRAC * len(a):
            break
        if sizes[c] > 0.05 * len(a):      # never hold out one giant group
            continue
        held.add(c); n += sizes[c]
    a["is_ood"] = a["cluster_id"].isin(held)

    out = pd.DataFrame({
        "UniProt_ID": a["PDB"], "uniprot": a["UniProt"], "organism": a["organism"],
        "sequence": a["sequence"], "length": a["sequence"].str.len(),
        "kingdom": "Unknown", "cluster_id": a["cluster_id"], "fold_group": a["fold_group"],
        "is_ood": a["is_ood"], "non_redundant_protein": a["non_redundant_protein"],
        "avg_RMSF_A": a["avg_RMSF"], "avg_gyration_A": a["avg_gyration"],
        "log_rmsf": np.log(a["avg_RMSF"]), "rg_nm": a["avg_gyration"] / 10.0,
        "helix_frac": a["alpha%"] / 100.0, "strand_frac": a["beta%"] / 100.0,
        "coil_frac": a["coil%"] / 100.0,
    })
    assert out[TARGETS].notna().all().all()
    out.to_csv(OUT, index=False)

    ood, rest = out[out.is_ood], out[~out.is_ood]
    print(f"{len(out)} chains <= {MAX_LEN} aa -> {OUT}")
    print(f"  fold groups {out.cluster_id.nunique()}  (largest {sizes.max()})")
    print(f"  OOD {len(ood)} chains in {ood.cluster_id.nunique()} groups;"
          f" rest {len(rest)} in {rest.cluster_id.nunique()} groups")
    print(out.groupby("is_ood")[TARGETS + ["length"]].mean().round(3).to_string())

    json.dump({"output": OUT, "source": SRC, "source_sha256": sha(SRC),
               "source_url": "https://www.dsimb.inserm.fr/ATLAS/data/download/"
                             "distributions/2024_11_18_ATLAS_info.tsv",
               "license": "CC BY-NC 4.0", "rows": len(out), "ood_rows": int(len(ood)),
               "max_len": MAX_LEN, "ood_frac": OOD_FRAC, "seed": SEED,
               "script_sha256": sha(__file__)},
              open(OUT + ".provenance.json", "w"), indent=2)


if __name__ == "__main__":
    main()
