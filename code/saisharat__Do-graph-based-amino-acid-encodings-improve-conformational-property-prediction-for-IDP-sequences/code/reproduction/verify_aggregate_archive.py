"""Verify the aggregate archive's published content and principal record counts."""
import argparse
import csv
import hashlib
from pathlib import Path

COUNTS = {
    "A05/A05_seed_metrics.csv": 169,
    "A05/A05_route_summary.csv": 59,
    "A05/A05_per_class.csv": 507,
    "A05/A05_paired_bootstrap.csv": 1110,
    "B03_B04/013_B03_strategy_metrics.csv": 654,
    "B03_B04/015_B04_consistency_metrics.csv": 18,
    "B03_B04/016_B04_O1_minus_O0.csv": 9,
    "A03_E4/A03_E4_corrected_summary.csv": 54,
    "A03_E4/E4_shift_quantiles.csv": 108,
    "A03_E4/E4_temperature_strata.csv": 378,
}

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    root = p.parse_args().root.resolve()
    with (root / "SUPPLEMENTARY_DATA_INDEX.csv").open(newline="", encoding="utf-8") as f:
        index = list(csv.DictReader(f))
    for row in index:
        rel = Path(row["file"])
        if rel.is_absolute() or ".." in rel.parts:
            raise ValueError("Unsafe path in index")
        data = (root / rel).read_bytes()
        if hashlib.sha256(data).hexdigest() != row["sha256"]:
            raise ValueError(f"Hash mismatch: {rel}")
        with (root / rel).open(newline="", encoding="utf-8") as f:
            n = sum(1 for _ in csv.DictReader(f))
        if n != int(row["rows"]):
            raise ValueError(f"Row count mismatch: {rel}")
    for rel, expected in COUNTS.items():
        with (root / rel).open(newline="", encoding="utf-8") as f:
            n = sum(1 for _ in csv.DictReader(f))
        if n != expected:
            raise ValueError(f"Expected {expected} rows in {rel}, got {n}")
    print(f"PASS: {len(index)} indexed aggregate files and {len(COUNTS)} headline row counts.")
