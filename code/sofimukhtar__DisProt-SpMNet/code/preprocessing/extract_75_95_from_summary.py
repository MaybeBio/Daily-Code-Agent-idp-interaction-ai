#!/usr/bin/env python3
"""
Take the regions whose best match in summary.tsv is between 75% and <95%, and write them
out using the PDB entry and chain already listed there (no new search).

Needs match_regions_to_pdb.py in the same folder and the first run's results folder
(the extracted chain sequences in <results>/_cache are reused).

Usage:
  python extract_75_95_from_summary.py DisProt_2025_12_unique_regions_PDB_1.xlsx \
         --results pdb_match_results --min-percent 75 --max-percent 95

Outputs in <results>/PDB75-95/:
  matches_75_95.txt   4 lines per region: PDB id | region sequence | chain sequence | positions
  pdb_files/          structure file of each listed entry (.pdb, or .cif if no PDB format)
"""
import argparse, csv, os, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pandas as pd  # noqa: E402
import match_regions_to_pdb as m  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("excel")
    ap.add_argument("--sheet", default="Unique regions with PDB")
    ap.add_argument("--results", default="pdb_match_results")
    ap.add_argument("--min-percent", type=float, default=75.0)
    ap.add_argument("--max-percent", type=float, default=95.0)
    a = ap.parse_args()

    with open(os.path.join(a.results, "summary.tsv")) as f:
        picks = [r for r in csv.DictReader(f, delimiter="\t")
                 if r["best_pdb"] and a.min_percent <= float(r["match_percent"]) < a.max_percent]
    m.log(f"{len(picks)} regions with a best match of {a.min_percent}-{a.max_percent}%")

    df = pd.read_excel(a.excel, sheet_name=a.sheet, dtype=str).fillna("")
    rows = {r["region_id"]: r for _, r in df.iterrows()}

    out = os.path.join(a.results, "PDB75-95")
    pdb_dir = os.path.join(out, "pdb_files")
    os.makedirs(pdb_dir, exist_ok=True)
    cache = m.EntryCache(os.path.join(a.results, "_cache"))

    n = 0
    with open(os.path.join(out, "matches_75_95.txt"), "w") as txt:
        for s in picks:
            row = rows.get(s["region_id"])
            if row is None:
                m.log(f"  {s['region_id']}: not found in the Excel sheet, skipped")
                continue
            region = row["region_sequence"].strip().upper()
            data = cache.get(s["best_pdb"])
            ch = next((c for c in data["chains"] if c["chain"] == s["best_chain"]), None)
            if ch is None:
                m.log(f"  {s['region_id']}: chain {s['best_chain']} of {s['best_pdb']} not available, skipped")
                continue
            length, ra, sb = m.longest_match(region, ch["seq"])
            best = dict(pdb=s["best_pdb"], chain=ch["chain"], len=length, ra=ra, sb=sb,
                        seq=ch["seq"], auth=ch["auth"])
            txt.write(f"{best['pdb']}_{best['chain']} | {s['region_id']} | {row['uniprot_acc']} "
                      f"{row['start']}-{row['end']}\n{region}\n{best['seq']}\n"
                      f"{m.describe(region, row, best, int(float(row['start'])))}\n\n")
            m.save_structure(best["pdb"], pdb_dir)
            n += 1
            if n % 25 == 0:
                m.log(f"  {n}/{len(picks)} written")
    m.log(f"Done: {n} regions written to {out}")


if __name__ == "__main__":
    main()
