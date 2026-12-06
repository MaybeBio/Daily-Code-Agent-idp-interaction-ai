"""Disorder of the MobiDB subsample (noodle-md/sequences/mobidb_idps_15k.csv), with metapredict V3, scored exactly as
proteome/disorder.py scores the human proteome (and hence noodle-md's human_idrs_12k.csv).

    conda run -n disorder python proteome/disorder_mobidb.py [--csv ../noodle-md/sequences/mobidb_idps_15k.csv]
                                                            [--limit N] [--batch 32]

metapredict V3 per-residue scores (0-1) and its default IDR caller (threshold 0.5, IDRs >= 12 residues; the caller
smooths the scores and merges nearby regions). The MobiDB set has standard residues only. Writes to proteome/results/:

    mobidb_disorder_15k.csv      one row per sequence, in the input's order: pick, id, N, mean_disorder (mean score over
                                 the chain, the human set's `mean_disorder`), frac_disordered (share of residues
                                 scoring >= 0.5), frac_in_idr (share inside predicted IDRs), n_idr, longest_idr
    mobidb_disorder_15k_idrs.csv one row per predicted IDR: id, start (0-based), end (exclusive), length, mean score
    mobidb_disorder_15k_scores.npz per-residue scores, concatenated: id, offset (len + 1), score
"""
import argparse
import pathlib
import sys
import time

import metapredict as meta
import numpy as np
import pandas as pd

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "results"
CSV = HERE.parent.parent / "noodle-md" / "sequences" / "mobidb_idps_15k.csv"
THRESHOLD = 0.5


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--csv", default=str(CSV))
    ap.add_argument("--limit", type=int, default=0, help="score only the first N rows (timing test)")
    ap.add_argument("--batch", type=int, default=32)
    args = ap.parse_args(argv)

    S = pd.read_csv(args.csv, usecols=["pick", "id", "N", "sequence"])
    if args.limit:
        S = S.head(args.limit)
    assert S.id.is_unique and S.sequence.str.fullmatch("[ACDEFGHIKLMNPQRSTVWY]+").all()
    t0 = time.time()
    res = meta.predict_disorder(dict(zip(S.id, S.sequence)), version="V3", return_domains=True,
                                show_progress_bar=True, batch_size=args.batch)
    print(f"metapredict V3: {len(S)} sequences in {time.time() - t0:.0f} s", file=sys.stderr)

    rows, idrs, scores = [], [], []
    for r in S.itertuples():
        o = res[r.id]
        d = np.asarray(o.disorder, np.float32)
        assert len(d) == r.N
        bounds = o.disordered_domain_boundaries
        lengths = [e - s for s, e in bounds]
        rows.append(dict(pick=r.pick, id=r.id, N=r.N, mean_disorder=float(d.mean()),
                         frac_disordered=float(np.mean(d >= THRESHOLD)), frac_in_idr=sum(lengths) / len(d),
                         n_idr=len(bounds), longest_idr=max(lengths, default=0)))
        idrs += [dict(id=r.id, start=s, end=e, length=e - s, mean_disorder=float(d[s:e].mean())) for s, e in bounds]
        scores.append(d)

    tag = "mobidb_disorder_15k" if not args.limit else f"mobidb_disorder_test{args.limit}"
    pd.DataFrame(rows).to_csv(OUT / f"{tag}.csv", index=False, float_format="%.4g")
    pd.DataFrame(idrs).to_csv(OUT / f"{tag}_idrs.csv", index=False, float_format="%.4g")
    np.savez_compressed(OUT / f"{tag}_scores.npz", id=S.id.to_numpy(),
                        offset=np.concatenate([[0], np.cumsum([len(s) for s in scores])]), score=np.concatenate(scores))
    print(f"{len(rows)} sequences, {len(idrs)} IDRs -> {OUT / tag}.csv", file=sys.stderr)


if __name__ == "__main__":
    main()
