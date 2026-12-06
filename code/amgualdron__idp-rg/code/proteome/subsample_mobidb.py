"""A subsample of the MobiDB disordered sequences in data/mobidb_idps_77k.csv to simulate: space-filling picks plus a
random fill.

    python proteome/subsample_mobidb.py [--k 12000] [--total 15000] [--out proteome/results/mobidb_subsample_15k]

The same method as proteome/subsample.py: drop sequences with non-standard residues, drop repeated sequences (keeping
the first ID), compute the network's nine inputs (idprg.descriptors.INPUTS), z-score them over the unique sequences, and
pick K by greedy farthest-point sampling (k-center). The tails and corners of descriptor space are covered first, and
the dense core is filled in as K grows. Picks whose exact sequence is already simulated (data/proteins.csv) are then
dropped, and the set is topped up to TOTAL with uniform random draws from the remaining unsimulated, unpicked
sequences (seed 0), so that typical sequences are represented in proportion.

The descriptors of every unique sequence are cached in proteome/results/mobidb_descriptors.parquet (computed in
parallel on the first run). Writes <out>.fasta (header: ID N=..) and <out>.csv (pick order,
`source` farthest or random, ID, name, descriptors, coverage radius at pick for the farthest-point picks), and prints
coverage (counting the already-simulated sequences as covered) against random subsamples of the same size.
"""
import argparse
import os
import pathlib
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path[:0] = [str(ROOT / "proteome"), str(ROOT)]
from idprg.descriptors import table  # noqa: E402
from subsample import FEATURES, coverage, farthest_points  # noqa: E402

RES = ROOT / "proteome" / "results"
SRC = ROOT / "data" / "mobidb_idps_77k.csv"
CACHE = RES / "mobidb_descriptors.parquet"


def load():
    D = pd.read_csv(SRC).rename(columns={"ID": "id", "Name": "name", "Sequence": "sequence"})
    n0 = len(D)
    D = D[D.sequence.str.fullmatch("[ACDEFGHIKLMNPQRSTVWY]+")]
    n1 = len(D)
    D = D.drop_duplicates("sequence", keep="first").reset_index(drop=True)
    print(f"{n0} rows, {n1} with standard residues only, {len(D)} unique sequences", file=sys.stderr)
    if CACHE.exists():
        C = pd.read_parquet(CACHE)
        if len(C) == len(D) and (C.id.to_numpy() == D.id.to_numpy()).all():
            return C
    chunks = np.array_split(D.sequence.to_numpy(), 120)
    with ProcessPoolExecutor(os.cpu_count()) as ex:
        X = pd.concat(list(ex.map(table, chunks)), ignore_index=True)
    C = pd.concat([D, X], axis=1)
    C.to_parquet(CACHE, index=False)
    return C


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--k", type=int, default=12000)
    ap.add_argument("--total", type=int, default=15000, help="final size after the random fill")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out", help="default: proteome/results/mobidb_subsample_<TOTAL/1000>k")
    args = ap.parse_args(argv)

    D = load()
    X = D[list(FEATURES)].to_numpy(float)
    Z = (X - X.mean(0)) / X.std(0)
    idx, radius = farthest_points(Z, args.k)

    simulated = D.sequence.isin(set(pd.read_csv(ROOT / "data" / "proteins.csv", usecols=["sequence"]).sequence))
    keep = ~simulated.to_numpy()[idx]
    idx, radius = idx[keep], radius[keep]
    rng = np.random.default_rng(args.seed)
    pool = np.setdiff1d(np.flatnonzero(~simulated.to_numpy()), idx)
    extra = rng.choice(pool, args.total - len(idx), replace=False)

    S = D.iloc[np.concatenate([idx, extra])][["id", "name", "N", *FEATURES, "sequence"]].reset_index(drop=True)
    S.insert(0, "pick", np.arange(1, len(S) + 1))
    S.insert(1, "source", ["farthest"] * len(idx) + ["random"] * len(extra))
    S.insert(S.columns.get_loc("sequence"), "radius_at_pick", np.concatenate([radius, np.full(len(extra), np.nan)]))

    out = pathlib.Path(args.out or RES / f"mobidb_subsample_{args.total / 1000:g}k")
    S.to_csv(out.with_suffix(".csv"), index=False, float_format="%.6g")
    with open(out.with_suffix(".fasta"), "w") as f:
        for r in S.itertuples():
            f.write(f">{r.id} N={r.N}\n")
            f.write("\n".join(r.sequence[i:i + 60] for i in range(0, len(r.sequence), 60)) + "\n")

    sim_idx = np.flatnonzero(simulated.to_numpy())
    chosen = np.concatenate([idx, extra])
    rand = np.array([coverage(Z, np.concatenate([sim_idx, rng.choice(pool, len(chosen), replace=False)]))
                     for _ in range(5)])
    print(f"{args.k} farthest-point picks, {(~keep).sum()} already simulated and dropped; {len(extra)} random picks "
          f"added -> {len(S)}", file=sys.stderr)
    print("distance to nearest pick or simulated sequence (z units)   median    p99     max", file=sys.stderr)
    print(f"  this set                                                {'  '.join(f'{v:6.3f}' for v in coverage(Z, np.concatenate([sim_idx, chosen])))}",
          file=sys.stderr)
    print(f"  random set of the same size (mean of 5)                 {'  '.join(f'{v:6.3f}' for v in rand.mean(0))}",
          file=sys.stderr)
    print(f"-> {out.with_suffix('.fasta')}, {out.with_suffix('.csv')}", file=sys.stderr)

if __name__ == "__main__":
    main()
