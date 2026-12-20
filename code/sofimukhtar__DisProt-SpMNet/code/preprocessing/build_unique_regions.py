#!/usr/bin/env python3
"""
Collapse the DisProt FASTA entries to unique regions (one row per protein + start-end) and
attach the PDB entries of each protein.

Inputs
  DisProt FASTA (IDPO-GO export), headers like
      >disprot|DP00003r002 pos=294-334 term=IDPO:0000002 ec=ECO:0006220 pmid:8632448
  disprot_proteins_pdb.tsv from disprot_to_pdb.py (disprot_id, uniprot_acc, n_pdb, pdb_ids)

Output
  An Excel workbook with the sheets "Unique regions with PDB" and "Unique regions without PDB".
  region_id, term, eco and pmid list every value of the merged FASTA entries, joined by '; '.

Usage
  python build_unique_regions.py DisProt_2025_12_IDPO-GO.fasta disprot_proteins_pdb.tsv \
         --out DisProt_2025_12_unique_regions_PDB.xlsx
"""
import argparse
import re

import pandas as pd

HEADER_RE = re.compile(r"^>disprot\|(DP\d+)(r\d+)?\s*(.*)$")
COLUMNS = ["region_id", "disprot_id", "uniprot_acc", "start", "end", "term", "eco", "pmid",
           "n_pdb", "pdb_ids", "region_sequence"]


def read_fasta(path):
    entries, cur = [], None
    for line in open(path):
        line = line.rstrip("\n")
        if line.startswith(">"):
            m = HEADER_RE.match(line)
            cur = None
            if m:
                rest = m.group(3)
                pos = re.search(r"pos=(\d+)-(\d+)", rest)
                cur = dict(disprot_id=m.group(1), region_id=m.group(1) + (m.group(2) or ""),
                           start=int(pos.group(1)) if pos else None, end=int(pos.group(2)) if pos else None,
                           term=(re.search(r"term=(\S+)", rest) or [None, ""])[1],
                           eco=(re.search(r"ec=(\S+)", rest) or [None, ""])[1],
                           pmid=(re.search(r"pmid:(\S+)", rest) or [None, ""])[1], seq=[])
                entries.append(cur)
        elif cur is not None:
            cur["seq"].append(line.strip())
    for e in entries:
        e["seq"] = "".join(e["seq"])
    return entries


def join_unique(values):
    out = []
    for v in values:
        if v and v not in out:
            out.append(v)
    return "; ".join(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("fasta")
    ap.add_argument("proteins_tsv")
    ap.add_argument("--out", default="DisProt_unique_regions_PDB.xlsx")
    a = ap.parse_args()

    entries = [e for e in read_fasta(a.fasta) if e["start"] is not None]
    prot = pd.read_csv(a.proteins_tsv, sep="\t", dtype=str).fillna("")
    acc_of = dict(zip(prot["disprot_id"], prot["uniprot_acc"]))
    pdb_of = dict(zip(prot["disprot_id"], prot["pdb_ids"]))

    groups = {}
    for e in entries:                       # first occurrence keeps the FASTA order
        groups.setdefault((e["disprot_id"], e["start"], e["end"]), []).append(e)

    rows = []
    for (dp, start, end), grp in groups.items():
        pdbs = [p for p in pdb_of.get(dp, "").split(";") if p]
        rows.append(dict(region_id=join_unique(g["region_id"] for g in grp), disprot_id=dp,
                         uniprot_acc=acc_of.get(dp, ""), start=start, end=end,
                         term=join_unique(g["term"] for g in grp), eco=join_unique(g["eco"] for g in grp),
                         pmid=join_unique(g["pmid"] for g in grp), n_pdb=len(pdbs), pdb_ids=";".join(pdbs),
                         region_sequence=grp[0]["seq"]))
    df = pd.DataFrame(rows, columns=COLUMNS)
    with_pdb, without = df[df["n_pdb"] > 0], df[df["n_pdb"] == 0]

    with pd.ExcelWriter(a.out) as xl:
        with_pdb.to_excel(xl, sheet_name="Unique regions with PDB", index=False)
        without.to_excel(xl, sheet_name="Unique regions without PDB", index=False)
    print(f"{len(entries)} FASTA entries -> {len(df)} unique regions "
          f"({len(with_pdb)} with PDB IDs, {len(without)} without). Saved {a.out}")


if __name__ == "__main__":
    main()
