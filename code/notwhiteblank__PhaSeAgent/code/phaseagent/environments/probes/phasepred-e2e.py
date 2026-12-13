"""Compute both human PhaSePred scores from one offline sequence."""

import csv
import math
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

SEQUENCE = (
    "MADQLTEEQIAEFKEAFSLFDKDGDGTITTKELGTVMRSLGQNPTEAELQDMINEVDADGNGTIDFPEFL"
    "TMMARKMKDTDSEEEIREAFRVFDKDGNGYISAAELRHVMTNLGEKLTDEEVDEMIREADIDGDGQVNYE"
    "EFVQMMTAK"
)


def main() -> None:
    phasepred = str(Path(sys.prefix) / "bin" / "phasepred")
    subprocess.run([phasepred, "check-tools", "--strict"], check=True, timeout=60)
    with TemporaryDirectory(prefix="phaseagent-phasepred-check-") as work:
        directory = Path(work)
        fasta = directory / "probe.fasta"
        fasta.write_text(f">P0DP23\n{SEQUENCE}\n", encoding="utf-8")
        for mode in ("hSaPS", "hPdPS"):
            output = directory / f"{mode}.csv"
            subprocess.run(
                [phasepred, "predict", "--fasta", str(fasta), "--mode", mode, "--output", str(output)],
                cwd=directory,
                check=True,
                timeout=300,
            )
            with output.open(encoding="utf-8", newline="") as stream:
                rows = list(csv.DictReader(stream))
            if len(rows) != 1 or rows[0]["UniprotEntry"] != "P0DP23":
                raise RuntimeError(f"{mode}: expected one prediction for the input record")
            for feature in ("PScore", "score"):
                if not rows[0][feature] or not math.isfinite(float(rows[0][feature])):
                    raise RuntimeError(f"{mode}: no finite {feature} for the input record")


if __name__ == "__main__":
    main()
