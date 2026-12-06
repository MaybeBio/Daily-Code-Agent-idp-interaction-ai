"""TM-align on a bounded subset of the domains (comparison with an existing structural aligner).

Run from the project folder:  pixi run tmalign-subset
Subset: the first tmalign.per_fold domains of every fold in metadata/domains.tsv, by rank
        (the seeded candidate order from select_dataset.py), so no new randomness is added.
Residues: the same residues as the networks (psn.residues_of); one-letter sequence, MSE -> M.
TM-align (Zhang & Skolnick 2005) via tmtools, on every pair. Both TM-scores are saved
(normalised by domain a and by domain b); compare_tmalign.py picks the one in the config.
Writes: results/tmalign/subset.tsv  the chosen domains
        results/tmalign/pairs.tsv   domain_a, domain_b, len_a, len_b, tm_a, tm_b, rmsd, seconds
Resumable: finished rows are appended as they come in; a rerun skips them.
"""
import csv
import os
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import yaml
from Bio.PDB.Polypeptide import index_to_one, is_aa, three_to_index
from tmtools import tm_align

sys.path.insert(0, str(Path(__file__).parent))
from psn import DOMAINS, _parser, residues_of  # noqa: E402
from evaluation_lib import read_tsv  # noqa: E402

cfg = yaml.safe_load(open("config/config.yaml"))["tmalign"]
OUT = Path("results/tmalign")
COLS = ["domain_a", "domain_b", "len_a", "len_b", "tm_a", "tm_b", "rmsd", "seconds"]


def ca_and_sequence(domain):
    """Cα coordinates + one-letter sequence; same residue rule as psn.residues_of (checked)."""
    chain = next(iter(next(iter(_parser.get_structure(domain, DOMAINS / f"{domain}.pdb")))))
    coords, seq = [], []
    for r in chain:
        name = r.get_resname()
        keep = (r.id[0] == " " and is_aa(r, standard=True)) or name == "MSE"
        if not keep or "CA" not in r:
            continue
        coords.append(r["CA"].coord)
        seq.append("M" if name == "MSE" else index_to_one(three_to_index(name)))
    coords = np.array(coords, dtype=float)
    ref, _, _ = residues_of(domain)
    assert coords.shape == ref.shape and np.allclose(coords, ref), f"{domain}: residues differ from psn"
    return coords, "".join(seq)


STRUCT = {}


def _init(struct):
    global STRUCT
    STRUCT = struct


def align_row(task):
    """Align domain a against every domain listed after it."""
    a, others = task
    ca, sa = STRUCT[a]
    rows = []
    for b in others:
        cb, sb = STRUCT[b]
        t0 = time.perf_counter()
        res = tm_align(ca, cb, sa, sb)
        rows.append([a, b, len(sa), len(sb), round(res.tm_norm_chain1, 5),
                     round(res.tm_norm_chain2, 5), round(res.rmsd, 3),
                     round(time.perf_counter() - t0, 5)])
    return a, rows


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    meta = read_tsv("metadata/domains.tsv")
    by_fold = {}
    for m in meta:
        by_fold.setdefault(m["fold"], []).append(m)
    subset = []
    for fold in sorted(by_fold):
        ranked = sorted(by_fold[fold], key=lambda m: int(m["rank"]))
        if len(ranked) < cfg["per_fold"]:
            raise SystemExit(f"fold {fold} has only {len(ranked)} domains")
        subset += ranked[:cfg["per_fold"]]
    with open(OUT / "subset.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["domain", "class", "fold", "superfamily", "length"])
        w.writerows([m["domain"], m["class"], m["fold"], m["superfamily"], m["length"]] for m in subset)
    names = [m["domain"] for m in subset]
    n_pairs = len(names) * (len(names) - 1) // 2
    print(f"{len(names)} domains ({len(by_fold)} folds x {cfg['per_fold']}) -> {n_pairs:,} pairs")

    pairs_path = OUT / "pairs.tsv"
    done = set()
    if pairs_path.exists():
        rows = read_tsv(pairs_path)
        counts = {}
        for r in rows:
            counts[r["domain_a"]] = counts.get(r["domain_a"], 0) + 1
        order = {d: i for i, d in enumerate(names)}
        done = {d for d, c in counts.items() if d in order and c == len(names) - 1 - order[d]}
        # drop any half-written row block, keep complete ones
        keep = [r for r in rows if r["domain_a"] in done]
        with open(pairs_path, "w", newline="") as f:
            w = csv.writer(f, delimiter="\t", lineterminator="\n")
            w.writerow(COLS)
            w.writerows([r[c] for c in COLS] for r in keep)
    else:
        with open(pairs_path, "w", newline="") as f:
            csv.writer(f, delimiter="\t", lineterminator="\n").writerow(COLS)

    tasks = [(a, names[i + 1:]) for i, a in enumerate(names) if a not in done and i < len(names) - 1]
    if not tasks:
        print("all pairs already aligned")
        return
    print(f"loading {len(names)} structures; {len(done)} rows already done, {len(tasks)} to go")
    struct = {d: ca_and_sequence(d) for d in names}
    tasks.sort(key=lambda t: -len(t[1]))          # longest rows first for load balance
    jobs = cfg.get("jobs") or os.cpu_count()
    t0, n_done = time.time(), 0
    with Pool(jobs, initializer=_init, initargs=(struct,)) as pool, open(pairs_path, "a", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        for i, (a, rows) in enumerate(pool.imap_unordered(align_row, tasks), 1):
            w.writerows(rows)
            f.flush()
            n_done += len(rows)
            if i % 20 == 0 or i == len(tasks):
                el = time.time() - t0
                left = sum(len(t[1]) for t in tasks) - n_done
                print(f"  {i}/{len(tasks)} rows, {n_done:,} pairs, {el / 60:.1f} min, "
                      f"~{el / n_done * left / 60:.0f} min left", flush=True)
    print(f"done -> {pairs_path}")


if __name__ == "__main__":
    main()
