#!/usr/bin/env python3
"""
All-against-all identity audit across the sets of the cluster split.

Every cross-set pair (train-val, train-test, val-test) is aligned globally
(Needleman-Wunsch, BLOSUM62, gap open -10, gap extend -0.5). A pair counts when the
alignment covers at least 80% of the shorter sequence; identity is the number of identical
aligned pairs divided by the aligned columns between the first and last aligned residue.

  python preprocessing/identity_audit.py                 # full UniProt sequences
  python preprocessing/identity_audit.py --level region  # DisProt region sequences

Output: data/splits/identity_audit_<level>.tsv (one row per set pair) and the highest
identity pairs in identity_audit_<level>_top.tsv.
"""
import argparse
import csv
import json
import os
import sys
from itertools import product
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from disprot_spmnet.config import load_config, resolve  # noqa: E402

_aligner = None


def get_aligner():
    global _aligner
    if _aligner is None:
        from Bio import Align
        from Bio.Align import substitution_matrices

        al = Align.PairwiseAligner()
        al.mode = "global"
        al.substitution_matrix = substitution_matrices.load("BLOSUM62")
        al.open_gap_score = -10.0
        al.extend_gap_score = -0.5
        _aligner = al
    return _aligner


def clean(seq):
    return "".join(c if c in "ACDEFGHIKLMNPQRSTVWY" else "X" for c in seq.upper())


def pair_identity(a, b):
    """(identity, coverage of the shorter sequence) of the best global alignment."""
    aln = get_aligner().align(a, b)[0]
    coords = aln.aligned                     # matched blocks in a and in b
    if len(coords[0]) == 0:
        return 0.0, 0.0
    same = aligned = 0
    for (a0, a1), (b0, b1) in zip(coords[0], coords[1]):
        aligned += a1 - a0
        same += sum(1 for x, y in zip(a[a0:a1], b[b0:b1]) if x == y)
    # columns between the first and last aligned residue, internal gaps included
    span_a = coords[0][-1][1] - coords[0][0][0]
    span_b = coords[1][-1][1] - coords[1][0][0]
    columns = aligned + (span_a - aligned) + (span_b - aligned)
    coverage = aligned / min(len(a), len(b))
    return same / max(columns, 1), coverage


def work(job):
    (ida, sa), (idb, sb) = job
    ident, cov = pair_identity(sa, sb)
    return ida, idb, ident, cov


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default=None)
    ap.add_argument("--level", choices=["protein", "region"], default="protein")
    ap.add_argument("--min-coverage", type=float, default=0.8)
    ap.add_argument("--workers", type=int, default=os.cpu_count())
    ap.add_argument("--top", type=int, default=50)
    a = ap.parse_args()

    cfg = load_config(a.config)
    split_dir = resolve(cfg["data"]["splits_dir"])
    assign = json.load(open(os.path.join(split_dir, "cluster_assignment.json")))

    if a.level == "protein":
        seqs, name = {}, None
        for line in open(os.path.join(split_dir, "idr_seqs.fasta")):
            if line.startswith(">"):
                name = line[1:].split()[0]
                seqs[name] = ""
            else:
                seqs[name] += line.strip()
        items = {s: [(acc, clean(seqs[acc])) for acc, v in assign.items() if v["set"] == s]
                 for s in ("train", "val", "test")}
    else:
        import pandas as pd
        idx = pd.read_csv(resolve(cfg["data"]["index"]), sep="\t", dtype=str)
        from disprot_spmnet.data.dataset import IDRData
        data = IDRData(resolve(cfg["data"]["dataset"]), resolve(cfg["data"]["index"]))
        seq_of_sample = dict(zip(data.ids, data.sequences()))
        regions = {}
        for r in idx.itertuples():
            regions.setdefault(r.primary_id, [r.uniprot_acc, ""])
            regions[r.primary_id][1] += seq_of_sample[r.sample_id]
        items = {s: [(pid, clean(seq)) for pid, (acc, seq) in regions.items() if assign[acc]["set"] == s]
                 for s in ("train", "val", "test")}

    rows, top = [], []
    with Pool(a.workers) as pool:
        for s1, s2 in (("train", "val"), ("train", "test"), ("val", "test")):
            jobs = list(product(items[s1], items[s2]))
            best, n_cov, results = 0.0, 0, []
            for ida, idb, ident, cov in pool.imap_unordered(work, jobs, chunksize=256):
                if cov >= a.min_coverage:
                    n_cov += 1
                    best = max(best, ident)
                    results.append((ident, cov, ida, idb))
            results.sort(reverse=True)
            top += [(s1, s2, *r) for r in results[:a.top]]
            rows.append(dict(sets=f"{s1}-{s2}", n_a=len(items[s1]), n_b=len(items[s2]), pairs=len(jobs),
                             pairs_with_coverage=n_cov, max_identity=round(100 * best, 2)))
            print(rows[-1])

    out = os.path.join(split_dir, f"identity_audit_{a.level}.tsv")
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    with open(out.replace(".tsv", "_top.tsv"), "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["set_a", "set_b", "identity", "coverage", "id_a", "id_b"])
        w.writerows(top)
    print("saved", out)


if __name__ == "__main__":
    main()
