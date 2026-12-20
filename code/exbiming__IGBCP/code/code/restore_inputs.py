#!/usr/bin/env python3
"""Restore the working paths used by the study scripts in a new directory."""

import argparse
import csv
import gzip
import shutil
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def rows(path):
    with path.open(encoding="utf-8", newline="") as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def inside(folder, name):
    path = (folder / name).resolve()
    if not path.is_relative_to(folder) or Path(name).is_absolute():
        raise ValueError(f"Invalid relative path: {name}")
    return path


def restore(work):
    work = work.resolve()
    work.mkdir(parents=True, exist_ok=False)
    paths = {}
    for record in rows(ROOT / "data/provenance.tsv"):
        name = record["repository_file"]
        src = inside(ROOT, name)
        dest = inside(work, record["work_path"])
        dest.parent.mkdir(parents=True, exist_ok=True)
        reader = gzip.open if record["operation"] == "gzip" else open
        with reader(src, "rb") as inp, dest.open("xb") as out:
            shutil.copyfileobj(inp, out)
        paths[name] = dest

    # Stage 06 looks for the same feature dictionary beside each 90D matrix.
    dictionary = paths["data/reference/feature_manifest.tsv"]
    for path in paths.values():
        if path.name == "all_idrs_w_zscores.tsv.gz":
            target = path.with_name(dictionary.name)
            if target != dictionary:
                with target.open("xb") as out:
                    out.write(dictionary.read_bytes())

    # Final models are stored once, but Stage 07 reads all K from one sweep.
    evidence = {}
    for path in paths.values():
        if path.name == "source_universe_summary.tsv":
            key = path.parent.parts[-3:]
            if key in evidence:
                raise ValueError(f"Duplicate enrichment results for {key}")
            evidence[key] = path.parent
    for name, table in paths.items():
        if not name.endswith("_gate_comparison.tsv"):
            continue
        for row in rows(table):
            key = (*row["branch_label"].split("/"), row["gate_id"])
            source = evidence.pop(key)
            target = inside(table.parent, Path(*key))
            if source != target:
                shutil.copytree(source, target)
            for filename in ("source_universe_summary.tsv", "cluster_enrichment_test_status.tsv"):
                if not (target / filename).is_file():
                    raise FileNotFoundError(target / filename)
    if evidence:
        raise ValueError(f"Unlisted enrichment results: {sorted(evidence)}")
    return work


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="A directory that does not exist yet")
    print(restore(parser.parse_args().directory))
