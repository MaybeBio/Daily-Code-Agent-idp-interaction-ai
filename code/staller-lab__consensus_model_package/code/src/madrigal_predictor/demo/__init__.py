"""
Self-contained demo for the madrigal-predictor package.

Scores the sixteen yeast transcription factors of the held-out classification
test set with the trained MADRIGAL model, and reports the activation domains it
predicts in each. These are the same sixteen proteins (12,981 residues) used to
evaluate the model in the paper, so the demo exercises the model on sequences it
was never trained on.

The sequences ship inside the installed package, so nothing has to be
downloaded and the repository does not have to be cloned. After
``pip install madrigal-predictor``, run:

    madrigal-demo

From a clone of the repository, ``python demo/run_demo.py`` does the same
thing. Either way, results are written to ``madrigal_demo_output/`` in the
current working directory.

Requires only the madrigal-predictor package. No GPU and no cluster are needed.
See demo/README.md in the repository for the expected output and runtime.
"""

from importlib.resources import as_file, files
from pathlib import Path
import time

THRESHOLD = 0.6     # passed to the model; residues at or above this are called AD
MIN_LENGTH = 10     # applied by this demo afterwards, when listing results.
                    # The package has no length filter and returns every run
                    # above the threshold. Set to 1 to list all of them.
OUTPUT_DIRNAME = "madrigal_demo_output"

__all__ = ["main", "demo_fasta", "THRESHOLD", "MIN_LENGTH"]


def demo_fasta():
    """Return a context manager yielding a real path to the bundled FASTA.

    Used as::

        with demo_fasta() as path:
            ...

    ``as_file`` is used rather than a plain path so that the demo still works
    when the package is installed as a zip import.
    """
    return as_file(files(__package__).joinpath("demo_seqs.fasta"))


def main(threshold=THRESHOLD, min_length=MIN_LENGTH, out_dir=None):
    """Run the demo. Returns 0 on success, for use as a console entry point."""
    from madrigal_predictor import analyze_fasta_file

    out = Path(out_dir) if out_dir is not None else Path.cwd() / OUTPUT_DIRNAME
    out.mkdir(parents=True, exist_ok=True)

    print("MADRIGAL demo: sixteen yeast transcription factors (held-out test set)")
    print(f"Consensus threshold {threshold} (package default)")
    print(f"Listing domains of at least {min_length} aa; shorter runs are omitted "
          f"by this demo\n")

    with demo_fasta() as fasta:
        t0 = time.perf_counter()
        titles, above_runs, below_runs, above_starts, above_ends = analyze_fasta_file(
            fasta, threshold=threshold
        )
        compute_time = time.perf_counter() - t0

    rows = []
    no_ad = []
    for title, runs, starts, ends in zip(titles, above_runs, above_starts, above_ends):
        kept = [(s, a, b) for s, a, b in zip(runs, starts, ends)
                if len(s) >= min_length]
        if not kept:
            no_ad.append(title)
            print(f"{title:8s}  no activation domain predicted")
            continue
        print(f"{title:8s}  {len(kept)} predicted activation domain"
              f"{'s' if len(kept) > 1 else ''}")
        for seq, start, end in kept:
            # coordinates from the package are 0-based and inclusive;
            # report 1-based residue numbers, as used in the literature
            print(f"          residues {start + 1:4d}-{end + 1:4d}"
                  f"  ({len(seq):3d} aa)  {seq}")
            rows.append((title, start + 1, end + 1, len(seq), seq))

    outfile = out / "predicted_ADs.csv"
    with outfile.open("w", encoding="utf-8") as fh:
        fh.write("protein,start,end,length,sequence\n")
        for r in rows:
            fh.write(f"{r[0]},{r[1]},{r[2]},{r[3]},{r[4]}\n")

    print(f"\n{len(rows)} predicted activation domains across "
          f"{len(titles) - len(no_ad)} of {len(titles)} proteins.")
    if no_ad:
        print(f"No domain predicted in: {', '.join(no_ad)}")
    print(f"Written to {outfile}")
    print(f"\nModel evaluation: {compute_time:.2f} s. The rest of the runtime is "
          f"importing PyTorch and loading the model.")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
