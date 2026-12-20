#!/usr/bin/env python3
"""
Second pass: find matches covering 75% to <95% of the region.

Regions that already have a perfect or >=95% match in the first run are skipped. All other
regions ('below_threshold' and 'none' in summary.tsv) are searched again with the lower
threshold, because the first run only examined PDB entries that could reach 95%.

Needs match_regions_to_pdb.py in the same folder (its functions are reused) and the
first run's results folder (its _cache is reused, so entries are not downloaded twice).

Usage (same folder as the first run):
  python match_regions_75_95.py DisProt_2025_12_unique_regions_PDB_1.xlsx \
         --results pdb_match_results --min-percent 75 --max-percent 95

Outputs in <results>/PDB75-95/:
  matches_75_95.txt    4 lines per region: PDB id | region sequence | chain sequence | positions
  pdb_files/           structure file of each matched entry (.pdb, or .cif if no PDB format)
  summary_75_95.tsv    one row per re-examined region (status 'match_75_95' or below)
Run it again after an interruption: finished regions are skipped.
"""
import argparse, csv, os, sys
from concurrent.futures import ThreadPoolExecutor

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
    ap.add_argument("--threads", type=int, default=8)
    a = ap.parse_args()

    first = os.path.join(a.results, "summary.tsv")
    if not os.path.exists(first):
        sys.exit(f"Cannot find {first}. Run match_regions_to_pdb.py first.")
    with open(first) as f:
        prev = {r["region_id"]: r["status"] for r in csv.DictReader(f, delimiter="\t")}
    todo_ids = {rid for rid, s in prev.items() if s not in ("perfect", "near")}

    out = os.path.join(a.results, "PDB75-95")
    pdb_dir = os.path.join(out, "pdb_files")
    os.makedirs(pdb_dir, exist_ok=True)
    cache = m.EntryCache(os.path.join(a.results, "_cache"))

    df = pd.read_excel(a.excel, sheet_name=a.sheet, dtype=str).fillna("")
    df = df[df["region_id"].isin(todo_ids)].reset_index(drop=True)
    m.log(f"{len(df)} regions to re-examine at {a.min_percent}-{a.max_percent}%")

    seqres_path = os.path.join(a.results, "_cache", "pdb_seqres.txt.gz")
    m.fetch(m.SEQRES_URL, seqres_path)
    seqres = m.load_seqres(seqres_path)

    summary_path = os.path.join(out, "summary_75_95.tsv")
    done = set()
    if os.path.exists(summary_path):
        with open(summary_path) as f:
            done = {r["region_id"] for r in csv.DictReader(f, delimiter="\t")}
        m.log(f"Resuming: {len(done)} regions already finished")
    else:
        with open(summary_path, "w") as f:
            f.write("region_id\tdisprot_id\tuniprot_acc\tstart\tend\tregion_length\tn_pdb_listed\t"
                    "n_pdb_examined\tstatus\tbest_pdb\tbest_chain\tmatch_length\tmatch_percent\n")

    txt = open(os.path.join(out, "matches_75_95.txt"), "a")
    pool = ThreadPoolExecutor(max_workers=a.threads)
    n_match = n_below = 0

    for idx, row in df.iterrows():
        rid = row["region_id"]
        if rid in done:
            continue
        region = row["region_sequence"].strip().upper()
        start = int(float(row["start"]))
        pdbs = [p.strip().upper() for p in row["pdb_ids"].split(";") if p.strip()]
        low = a.min_percent / 100.0 * len(region)

        # screen with deposited sequences: keep entries that can reach the lower threshold
        cands = []
        for p in pdbs:
            chains = seqres.get(p)
            if chains is None or max(m.longest_match(region, s)[0] for s in chains) >= low:
                cands.append(p)

        best = None
        for k in range(0, len(cands), a.threads):
            batch = cands[k:k + a.threads]
            for p, data in zip(batch, pool.map(cache.get, batch)):
                for ch in data["chains"]:
                    cand = m.make_candidate(p, data, ch, region)
                    if best is None or m.rank_key(cand) > m.rank_key(best):
                        best = cand

        pct = 100.0 * best["len"] / len(region) if best and region else 0.0
        if best and a.min_percent <= pct < a.max_percent:
            status = "match_75_95"
            txt.write(f"{best['pdb']}_{best['chain']} | {rid} | {row['uniprot_acc']} "
                      f"{row['start']}-{row['end']}\n{region}\n{best['seq']}\n"
                      f"{m.describe(region, row, best, start)}\n\n")
            txt.flush()
            m.save_structure(best["pdb"], pdb_dir)
            n_match += 1
        else:
            status = "below_75" if best and best["len"] > 0 else "none"
            n_below += 1

        with open(summary_path, "a") as f:
            f.write(f"{rid}\t{row['disprot_id']}\t{row['uniprot_acc']}\t{row['start']}\t{row['end']}\t"
                    f"{len(region)}\t{len(pdbs)}\t{len(cands)}\t{status}\t"
                    f"{best['pdb'] if best else ''}\t{best['chain'] if best else ''}\t"
                    f"{best['len'] if best else 0}\t{pct:.1f}\n")
        if (idx + 1) % 25 == 0:
            m.log(f"region {idx + 1}/{len(df)}: 75-95% matches {n_match}, below {n_below}")

    txt.close()
    pool.shutdown()
    m.log(f"Done. This run: {n_match} regions with a {a.min_percent}-{a.max_percent}% match, "
          f"{n_below} below. Results in {out}")


if __name__ == "__main__":
    main()
