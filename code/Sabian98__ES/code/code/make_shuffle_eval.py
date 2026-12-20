"""
make_shuffle_eval.py

Patterning test set for finetune_arms.py --extra_eval. The BENDER-DYN "Hub Shuffle" set holds three
composition-preserving shuffles of each of 597 BENDER proteins, simulated with CALVADOS-2 at 300 K by
the same pipeline as the BENDER labels, so ν, Rg, Δ and A0 already exist for every shuffle. Shuffles
of one protein share their composition exactly, so differences between them come from residue
arrangement alone. Only the shuffles are used (the wild types sit in BENDER's training split).

Columns: UniProt_ID (shuffle name), parent, sequence, kingdom (the parent's), n_res, the targets
(rg, ree, nu, delta, A0 and the contact-network descriptors), and the charge-patterning descriptors
kappa (Das & Pappu 2013, blobs 5 and 6, as in BENDER-code/analysis/sequence_descriptors.py) and
SCD (sequence charge decoration, Sawle & Ghosh 2015), with the parent's values for reference.
Sequences longer than 256 residues are dropped (the length limit of every arm).
"""

import hashlib
import json
import os

import numpy as np
import pandas as pd

NU = "/path/to/projects"
SCALARS = f"{NU}/BENDER-DYN/Hub Shuffle/Shuffle NPZ/scalar_features.csv"
SEQS = f"{NU}/BENDER-DYN/Hub Shuffle/shuffle_sequences.csv"
BIO = f"{NU}/BENDER-BIO/BENDER_BIO.csv"
OUT = "/path/to/ES_results/shuffle_test/shuffle_eval.csv"
MAX_LEN = 256
BLOBS = (5, 6)


# kappa, copied unchanged from BENDER-code/analysis/sequence_descriptors.py
def _delta(q, g):
    n = len(q)
    pos, neg = (q > 0).astype(float), (q < 0).astype(float)
    def sig(fp, fn):
        tot = fp + fn
        return np.divide((fp - fn) ** 2, tot, out=np.zeros_like(tot), where=tot > 0)
    s_all = sig(np.array([pos.mean()]), np.array([neg.mean()]))[0]
    if n < g:
        return 0.0
    w = np.ones(g)
    fp = np.convolve(pos, w, 'valid') / g
    fn = np.convolve(neg, w, 'valid') / g
    return float(np.mean((sig(fp, fn) - s_all) ** 2))


def _delta_max(n_pos, n_neg, n_neu, g):
    best = 0.0
    small = range(0, g + 2)
    for first, second in ((1, -1), (-1, 1)):
        for a in small:
            for b in small:
                for c_rest in (True, False):
                    if a + b > n_neu:
                        continue
                    rest = n_neu - a - b
                    mid = b + (0 if c_rest else rest)
                    end = rest if c_rest else 0
                    q = np.concatenate([np.zeros(a), np.full(n_pos if first > 0 else n_neg, first),
                                        np.zeros(mid), np.full(n_neg if first > 0 else n_pos, second),
                                        np.zeros(end)])
                    best = max(best, _delta(q, g))
    return best


def kappa(seq):
    q = np.array([1 if c in 'KR' else -1 if c in 'DE' else 0 for c in seq])
    n_pos, n_neg = int((q > 0).sum()), int((q < 0).sum())
    if n_pos + n_neg == 0:
        return float('nan')
    vals = []
    for g in BLOBS:
        dmax = _delta_max(n_pos, n_neg, len(q) - n_pos - n_neg, g)
        vals.append(_delta(q, g) / dmax if dmax > 0 else 0.0)
    return float(np.mean(vals))


def scd(seq):
    """SCD = (1/N) sum_{i<j} q_i q_j |i - j|^(1/2), with K, R = +1 and D, E = -1."""
    q = np.array([1 if c in 'KR' else -1 if c in 'DE' else 0 for c in seq], float)
    i, j = np.triu_indices(len(q), 1)
    return float((q[i] * q[j] * np.sqrt(j - i)).sum() / len(q))


def sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def main():
    assert abs(kappa('EK' * 25)) < 0.01 and abs(kappa('E' * 25 + 'K' * 25) - 1) < 0.01
    s = pd.read_csv(SCALARS)
    seqs = pd.read_csv(SEQS).rename(columns={"UniProt_ID": "protein_name", "kingdom": "kingdom_seq"})
    s = s.merge(seqs[["protein_name", "sequence"]], on="protein_name", how="left")
    s["parent"] = s.protein_name.str.replace(r"_global_\d+$", "", regex=True)
    bio = pd.read_csv(BIO, low_memory=False).set_index("UniProt_ID")
    s = s[s.parent.isin(bio.index)].copy()
    s["wt_sequence"] = s.parent.map(bio.sequence)
    assert (s.apply(lambda r: sorted(r.sequence) == sorted(r.wt_sequence), axis=1)).all()
    assert (s.sequence.str.len() == s.n_residues).all()
    s = s[s.n_residues <= MAX_LEN].reset_index(drop=True)

    s["kappa"] = s.sequence.map(kappa); s["SCD"] = s.sequence.map(scd)
    wt = s.drop_duplicates("parent").set_index("parent").wt_sequence
    wk = {p: kappa(q) for p, q in wt.items()}; ws = {p: scd(q) for p, q in wt.items()}
    s["wt_kappa"] = s.parent.map(wk); s["wt_SCD"] = s.parent.map(ws)
    s["wt_nu"] = s.parent.map(bio.nu); s["kingdom"] = s.parent.map(bio.kingdom)

    targets = ["rg", "ree", "nu", "delta", "A0", "global_efficiency", "fragmentation_index",
               "avg_clustering", "transitivity", "degree_assortativity"]
    out = s.rename(columns={"protein_name": "UniProt_ID", "n_residues": "n_res"})[
        ["UniProt_ID", "parent", "sequence", "kingdom", "n_res"] + targets +
        ["kappa", "SCD", "wt_kappa", "wt_SCD", "wt_nu"]]
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    out.to_csv(OUT, index=False)
    json.dump({"output": OUT, "rows": len(out), "parents": int(out.parent.nunique()),
               "scalars_sha256": sha(SCALARS), "sequences_sha256": sha(SEQS),
               "script_sha256": sha(__file__)}, open(OUT + ".provenance.json", "w"), indent=2)
    full = out.groupby("parent").filter(lambda g: len(g) == 3)
    print(f"{len(out)} shuffles of {out.parent.nunique()} parents ({full.parent.nunique()} with all 3) -> {OUT}")
    print("kingdoms:", out.drop_duplicates("parent").kingdom.value_counts().to_dict())
    c = out.assign(dnu=out.nu - out.groupby("parent").nu.transform("mean"),
                   dk=out.kappa - out.groupby("parent").kappa.transform("mean"),
                   ds=out.SCD - out.groupby("parent").SCD.transform("mean"))
    print("within-parent r(Δκ, Δν) =", round(c.dk.corr(c.dnu), 3), " r(ΔSCD, Δν) =", round(c.ds.corr(c.dnu), 3))


if __name__ == "__main__":
    main()
