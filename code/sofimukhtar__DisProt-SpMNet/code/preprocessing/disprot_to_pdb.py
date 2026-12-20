#!/usr/bin/env python3
"""
Map every DisProt region in a DisProt FASTA file to PDB IDs.

How it works
  1. Reads your DisProt FASTA (headers like ">disprot|DP00003r002 pos=294-334 term=...").
  2. Looks up each DisProt ID's UniProt accession through the DisProt API
     (https://disprot.org/api/DPxxxxx). Results are cached in disprot_acc_cache.json.
  3. Downloads the SIFTS UniProt->PDB mapping (pdb_chain_uniprot.tsv.gz, from EBI),
     which says which UniProt residues each PDB chain covers.
  4. Writes two tables:
       disprot_regions_pdb.tsv  - one row per FASTA region:
            all PDB IDs for the protein, and the PDB IDs whose chain covers
            (overlaps) that specific region's residues
       disprot_proteins_pdb.tsv - one row per DisProt protein: UniProt acc + all PDB IDs

Usage
  pip install requests
  python disprot_to_pdb.py DisProt_2025_12_IDPO-GO.fasta

Notes
  * DisProt positions are UniProt numbering, so they're compared directly to the
    SIFTS SP_BEG/SP_END columns.
  * Proteins with no experimental structure get an empty PDB column. That's
    common for intrinsically disordered proteins.
"""
import csv, gzip, json, os, re, sys, time
from collections import defaultdict

import requests

SIFTS_URL = ("https://ftp.ebi.ac.uk/pub/databases/msd/sifts/flatfiles/tsv/"
             "pdb_chain_uniprot.tsv.gz")
SIFTS_FILE = "pdb_chain_uniprot.tsv.gz"
CACHE_FILE = "disprot_acc_cache.json"
HEADER_RE = re.compile(r"^>disprot\|(DP\d+)(r\d+)?\s*(.*)$")


def parse_fasta(path):
    regions = []
    cur = None
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                m = HEADER_RE.match(line)
                if not m:
                    cur = None
                    continue
                dp, rnum, rest = m.group(1), m.group(2) or "", m.group(3)
                pos = re.search(r"pos=(\d+)-(\d+)", rest)
                term = re.search(r"term=(\S+)", rest)
                pmid = re.search(r"pmid:(\S+)", rest)
                cur = {
                    "disprot_id": dp,
                    "region_id": dp + rnum,
                    "start": int(pos.group(1)) if pos else None,
                    "end": int(pos.group(2)) if pos else None,
                    "term": term.group(1) if term else "",
                    "pmid": pmid.group(1) if pmid else "",
                    "seq": [],
                }
                regions.append(cur)
            elif cur is not None:
                cur["seq"].append(line.strip())
    for r in regions:
        r["seq"] = "".join(r["seq"])
    return regions


def get_accessions(dp_ids):
    cache = {}
    if os.path.exists(CACHE_FILE):
        with open(CACHE_FILE) as fh:
            cache = json.load(fh)
    todo = [d for d in dp_ids if d not in cache]
    s = requests.Session()
    for i, dp in enumerate(todo, 1):
        for attempt in range(3):
            try:
                r = s.get(f"https://disprot.org/api/{dp}", timeout=30)
                if r.status_code == 200:
                    cache[dp] = r.json().get("acc", "")
                else:
                    cache[dp] = ""
                break
            except requests.RequestException:
                time.sleep(2 * (attempt + 1))
        if i % 100 == 0 or i == len(todo):
            print(f"  DisProt lookups: {i}/{len(todo)}", flush=True)
            with open(CACHE_FILE, "w") as fh:
                json.dump(cache, fh)
    return cache


def load_sifts(wanted_accs):
    if not os.path.exists(SIFTS_FILE):
        print("Downloading SIFTS mapping (~10 MB)...", flush=True)
        with requests.get(SIFTS_URL, stream=True, timeout=120) as r:
            r.raise_for_status()
            with open(SIFTS_FILE, "wb") as fh:
                for chunk in r.iter_content(1 << 20):
                    fh.write(chunk)
    # acc -> list of (pdb, chain, sp_beg, sp_end)
    m = defaultdict(list)
    with gzip.open(SIFTS_FILE, "rt") as fh:
        rows = (l for l in fh if not l.startswith("#"))
        for row in csv.DictReader(rows, delimiter="\t"):
            acc = row["SP_PRIMARY"]
            if acc not in wanted_accs:
                continue
            try:
                b, e = int(row["SP_BEG"]), int(row["SP_END"])
            except ValueError:
                continue
            m[acc].append((row["PDB"].upper(), row["CHAIN"], b, e))
    return m


def main():
    if len(sys.argv) < 2:
        sys.exit("usage: python disprot_to_pdb.py <DisProt.fasta>")
    regions = parse_fasta(sys.argv[1])
    dp_ids = sorted({r["disprot_id"] for r in regions})
    print(f"{len(regions)} regions, {len(dp_ids)} DisProt proteins")

    acc_of = get_accessions(dp_ids)
    # isoform accessions like P12345-2 -> map on the canonical P12345 as well
    wanted = {a for a in acc_of.values() if a} | {a.split("-")[0] for a in acc_of.values() if a}
    sifts = load_sifts(wanted)

    def chains_for(acc):
        return sifts.get(acc) or sifts.get(acc.split("-")[0], [])

    with open("disprot_regions_pdb.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["region_id", "disprot_id", "uniprot_acc", "start", "end", "term",
                    "pmid", "n_pdb_total", "all_pdb_ids",
                    "n_pdb_covering_region", "pdb_chains_covering_region", "region_sequence"])
        for r in regions:
            acc = acc_of.get(r["disprot_id"], "")
            ch = chains_for(acc) if acc else []
            all_pdb = sorted({p for p, _, _, _ in ch})
            cover = []
            if r["start"] is not None:
                cover = sorted({f"{p}_{c}" for p, c, b, e in ch
                                if b <= r["end"] and e >= r["start"]})
            w.writerow([r["region_id"], r["disprot_id"], acc, r["start"], r["end"],
                        r["term"], r["pmid"], len(all_pdb), ";".join(all_pdb),
                        len(cover), ";".join(cover), r["seq"]])

    with open("disprot_proteins_pdb.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["disprot_id", "uniprot_acc", "n_pdb", "pdb_ids"])
        n_with = 0
        for dp in dp_ids:
            acc = acc_of.get(dp, "")
            pdbs = sorted({p for p, _, _, _ in chains_for(acc)}) if acc else []
            n_with += bool(pdbs)
            w.writerow([dp, acc, len(pdbs), ";".join(pdbs)])

    print(f"Done. {n_with}/{len(dp_ids)} proteins have at least one PDB entry.")
    print("Wrote disprot_regions_pdb.tsv and disprot_proteins_pdb.tsv")


if __name__ == "__main__":
    main()
