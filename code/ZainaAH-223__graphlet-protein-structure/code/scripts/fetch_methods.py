"""Look up the experimental method of every candidate's PDB entry at RCSB.

Run from the project folder:  pixi run fetch-methods
Reads:  metadata/domain_candidates.tsv
Writes: metadata/pdb_methods.tsv  (pdb_id, method; committed)
The CATH domain files have no header, so the method (X-ray, cryo-EM, NMR) comes
from the RCSB PDB Data API (GraphQL, https://data.rcsb.org/graphql, field exptl.method).
The result is committed, so later runs only query RCSB for PDB IDs not yet listed.
"""
import csv
import json
import urllib.request
from pathlib import Path

URL = "https://data.rcsb.org/graphql"
OUT = Path("metadata/pdb_methods.tsv")
BATCH = 200

with open("metadata/domain_candidates.tsv") as f:
    pdb_ids = sorted({row["domain"][:4].upper() for row in csv.DictReader(f, delimiter="\t")})

known = {}
if OUT.exists():
    with OUT.open() as f:
        known = {r["pdb_id"]: r["method"] for r in csv.DictReader(f, delimiter="\t")}
todo = [p for p in pdb_ids if p not in known]
print(f"{len(pdb_ids)} PDB entries; {len(pdb_ids) - len(todo)} already in {OUT}; querying {len(todo)}")


def query(ids):
    q = "{entries(entry_ids: %s) {rcsb_id exptl {method}}}" % json.dumps(ids)
    req = urllib.request.Request(URL, data=json.dumps({"query": q}).encode(),
                                 headers={"Content-Type": "application/json"})
    with urllib.request.urlopen(req, timeout=120) as r:
        return json.load(r)["data"]["entries"] or []


for i in range(0, len(todo), BATCH):
    batch = todo[i:i + BATCH]
    for e in query(batch):
        if e:
            known[e["rcsb_id"]] = ";".join(sorted(m["method"] for m in (e["exptl"] or [])))
    for p in batch:                       # entries RCSB did not return (e.g. obsolete)
        known.setdefault(p, "NOT_FOUND")
    print(f"  queried {min(i + BATCH, len(todo))}/{len(todo)}")

keep = {p: known[p] for p in pdb_ids}     # only the current candidates, sorted: deterministic file
with OUT.open("w") as f:
    f.write("pdb_id\tmethod\n")
    for p, m in sorted(keep.items()):
        f.write(f"{p}\t{m}\n")

counts = {}
for m in keep.values():
    counts[m] = counts.get(m, 0) + 1
print("methods:", ", ".join(f"{m}: {n}" for m, n in sorted(counts.items(), key=lambda x: -x[1])))
