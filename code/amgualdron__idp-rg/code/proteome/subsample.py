"""A space-filling subsample of the disordered chains of the human proteome.

    python proteome/subsample.py [--k 12000] [--out proteome/results/subsample_12k]

Takes the chains of proteome/results/predictions.parquet (characterize.py: every metapredict V3 IDR, plus whole
proteins with >= 90% of their residues in IDRs, 20 <= N <= 600, standard residues only), drops repeated sequences, and
picks K of them by greedy farthest-point sampling (k-center) in the network's nine inputs, each z-scored over the
unique chains. Each new pick is the chain farthest from everything picked so far, so the subsample minimizes the
largest distance from any chain to its nearest pick: the tails and corners of descriptor space are covered first, and
the dense core is filled in as K grows. The first pick is the chain nearest the centroid.

Writes <out>.fasta (header: chain accession gene N) and <out>.csv (pick order, chain metadata, descriptors, and each
pick's coverage radius at the moment it was chosen), and prints coverage against random subsamples of the same size.
"""
import argparse
import pathlib
import sys

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

HERE = pathlib.Path(__file__).resolve().parent
RES = HERE / "results"
FEATURES = ("log_seq_length", "scd_pos", "scd_neg", "mean_hydro", "contact_energy", "fcr", "patch_neg",
            "patch_neu", "frac_sticky")   # idprg.descriptors.INPUTS
META = ("chain", "kind", "accession", "entry", "gene", "description", "whole_protein", "start", "end",
        "mean_disorder", "N")


def farthest_points(Z, k):
    """Greedy k-center: indices in pick order, and the coverage radius just before each pick."""
    first = int(np.argmin(((Z - Z.mean(0)) ** 2).sum(1)))
    picks, radius = [first], [np.inf]
    d = ((Z - Z[first]) ** 2).sum(1)
    for _ in range(k - 1):
        i = int(np.argmax(d))
        picks.append(i)
        radius.append(np.sqrt(d[i]))
        d = np.minimum(d, ((Z - Z[i]) ** 2).sum(1))
    return np.array(picks), np.array(radius)


def coverage(Z, idx):
    """Distance from every chain to its nearest picked chain: median, 99th percentile, max."""
    r, _ = cKDTree(Z[idx]).query(Z)
    return np.median(r), np.quantile(r, 0.99), r.max()


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--k", type=int, default=12000)
    ap.add_argument("--out", help="default: proteome/results/subsample_<K/1000>k")
    args = ap.parse_args(argv)

    D = pd.read_parquet(RES / "predictions.parquet")
    # Prefer the IDR row when a whole-protein row has the same sequence (an IDR spanning its protein), then the first.
    D = D.sort_values(["kind", "chain"]).drop_duplicates("sequence", keep="first").reset_index(drop=True)
    X = D[list(FEATURES)].to_numpy(float)
    Z = (X - X.mean(0)) / X.std(0)
    print(f"{len(D)} unique chains ({(D.kind == 'idr').sum()} IDRs, {(D.kind == 'protein').sum()} whole proteins); "
          f"picking {args.k}", file=sys.stderr)

    idx, radius = farthest_points(Z, args.k)
    S = D.iloc[idx][list(META) + list(FEATURES[1:]) + ["tier", "sequence"]].reset_index(drop=True)
    S.insert(0, "pick", np.arange(1, len(S) + 1))
    S.insert(S.columns.get_loc("tier"), "radius_at_pick", radius)

    out = pathlib.Path(args.out or RES / f"subsample_{args.k / 1000:g}k")
    S.to_csv(out.with_suffix(".csv"), index=False, float_format="%.6g")
    with open(out.with_suffix(".fasta"), "w") as f:
        for r in S.itertuples():
            f.write(f">{r.chain} {r.accession} {r.gene if isinstance(r.gene, str) else ''} N={r.N}\n")
            f.write("\n".join(r.sequence[i:i + 60] for i in range(0, len(r.sequence), 60)) + "\n")

    rng = np.random.default_rng(0)
    rand = np.array([coverage(Z, rng.choice(len(Z), args.k, replace=False)) for _ in range(5)])
    print("distance to nearest pick (z units)   median    p99     max", file=sys.stderr)
    print(f"  farthest-point                      {'  '.join(f'{v:6.3f}' for v in coverage(Z, idx))}", file=sys.stderr)
    print(f"  random (mean of 5)                  {'  '.join(f'{v:6.3f}' for v in rand.mean(0))}", file=sys.stderr)
    print(f"-> {out.with_suffix('.fasta')}, {out.with_suffix('.csv')}", file=sys.stderr)


if __name__ == "__main__":
    main()
