"""Extract the candidate domains' structure files from CATH's S40 archive.

Run from the project folder:  pixi run extract-domains
Reads:  metadata/domain_candidates.tsv
        data/raw/cath/cath-dataset-nonredundant-S40-v4_4_0.pdb.tgz  (archive layout: dompdb/<domain>)
Writes: data/raw/cath/domains/<domain>.pdb   (unchanged copies of CATH's domain files)
"""
import csv
import tarfile
from pathlib import Path

ARCHIVE = Path("data/raw/cath/cath-dataset-nonredundant-S40-v4_4_0.pdb.tgz")
OUT = Path("data/raw/cath/domains")
OUT.mkdir(parents=True, exist_ok=True)

with open("metadata/domain_candidates.tsv") as f:
    wanted = {row["domain"] for row in csv.DictReader(f, delimiter="\t")}
missing = {d for d in wanted if not (OUT / f"{d}.pdb").exists()}
print(f"{len(wanted)} candidate domains; {len(wanted) - len(missing)} already extracted")

if missing:
    found = set()
    with tarfile.open(ARCHIVE, "r:gz") as tar:          # one pass through the archive
        for member in tar:
            name = member.name.split("/")[-1]
            if member.isfile() and name in missing:
                data = tar.extractfile(member).read()
                tmp = OUT / f"{name}.pdb.part"
                tmp.write_bytes(data)
                tmp.rename(OUT / f"{name}.pdb")
                found.add(name)
                if found == missing:
                    break
    not_found = sorted(missing - found)
    print(f"extracted {len(found)} files to {OUT}")
    if not_found:
        raise SystemExit(f"{len(not_found)} candidates not in the archive, e.g. {not_found[:5]}")
print("all candidate structure files present")
