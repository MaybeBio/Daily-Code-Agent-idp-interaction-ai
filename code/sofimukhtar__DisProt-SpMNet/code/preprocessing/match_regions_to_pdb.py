#!/usr/bin/env python3
"""
For every IDP region in the Excel sheet, search the PDB entries listed for it and find
the chain whose MODELLED residues (residues with coordinates) contain the region.

For each region (rows in the order of the sheet):
  * All listed PDB entries are checked and the chain with the highest coverage (longest
    contiguous stretch of the region with coordinates) is taken. Ties are broken by
    experimental resolution (lower is better; entries without a resolution go last) and
    then by sequence identity over the whole region.
  * --first-perfect keeps the older, faster behaviour: entries are checked in the order of
    the pdb_ids column and the first perfect match is taken.
  * A match is reported if it covers at least --min-percent of the region (default 95).

Outputs (folder --out):
  perfect_matches.txt      4 lines per region: PDB id | region sequence | chain sequence | positions
  near_matches.txt         same format, best match >= min-percent but not perfect
  perfect_match_pdbs/      the structure file of every perfect-match entry (.pdb, or .cif
                           when RCSB has no PDB-format file)
  near_match_pdbs/         the structure file of every near-match entry
  summary.tsv              one row per region: status, best PDB/chain, match length, percent
In the chain sequence, '-' marks a residue of the deposited sequence without coordinates.

Speed-up (does not change the result): every candidate is first screened against the
wwPDB file of all deposited chain sequences (pdb_seqres.txt.gz). The modelled residues are a
subset of the deposited sequence, so an entry whose deposited sequence cannot reach the
threshold is never downloaded.

Requirements:  pip install gemmi pandas openpyxl
Usage:         python match_regions_to_pdb.py DisProt_2025_12_unique_regions_PDB_1.xlsx
Options:       --out FOLDER  --min-percent 95  --threads 8  --sheet "Unique regions with PDB"
               --first-perfect
Run it again after an interruption: finished regions are skipped.
"""
import argparse, csv, gzip, json, os, shutil, sys, time, urllib.error, urllib.request
from concurrent.futures import ThreadPoolExecutor
from difflib import SequenceMatcher

import gemmi
import pandas as pd

SEQRES_URL = "https://files.wwpdb.org/pub/pdb/derived_data/pdb_seqres.txt.gz"
CIF_URL = "https://files.rcsb.org/download/{}.cif.gz"
PDB_URL = "https://files.rcsb.org/download/{}.pdb"
CIF_PLAIN_URL = "https://files.rcsb.org/download/{}.cif"


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def fetch(url, path, tries=3):
    if os.path.exists(path) and os.path.getsize(path) > 0:
        return path
    tmp = path + ".part"
    for k in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "region-pdb-matcher/1.0"})
            with urllib.request.urlopen(req, timeout=120) as r, open(tmp, "wb") as f:
                shutil.copyfileobj(r, f)
            os.replace(tmp, path)
            return path
        except urllib.error.HTTPError as e:
            if e.code == 404:
                raise
            if k == tries - 1:
                raise
        except Exception:  # noqa: BLE001
            if k == tries - 1:
                raise
        time.sleep(3 * (k + 1))


# ------------------------------------------------------------------ sequence helpers
def longest_match(region, seq):
    """(length, region_start0, seq_start0) of the longest common contiguous stretch."""
    if not seq:
        return 0, 0, 0
    m = SequenceMatcher(None, region, seq, autojunk=False).find_longest_match(
        0, len(region), 0, len(seq))
    return m.size, m.a, m.b


def load_seqres(path):
    """{PDBID: [sequence of each protein chain]} from pdb_seqres.txt.gz."""
    seqs = {}
    with gzip.open(path, "rt") as f:
        head = None
        for line in f:
            if line.startswith(">"):
                head = line
            elif head is not None:
                if "mol:protein" in head:
                    seqs.setdefault(head[1:5].upper(), []).append(line.strip().upper())
                head = None
    return seqs


def one_letter(name):
    info = gemmi.find_tabulated_residue(name)
    if info is not None:
        c = info.one_letter_code
        if c and c.strip() and c != "?":
            return c.upper()
    return "X"


def extract_chains(cif_gz, with_resolution=False):
    """[{chain, seq (with '-'), auth (author residue id per position or '')}] for protein chains."""
    st = gemmi.read_structure(cif_gz)
    resolution = st.resolution if st.resolution and st.resolution > 0 else None
    st.setup_entities()
    out = []
    model = st[0]
    for ch in model:
        poly = ch.get_polymer()
        if not poly or poly.check_polymer_type() not in (
                gemmi.PolymerType.PeptideL, gemmi.PolymerType.PeptideD):
            continue
        ent = st.get_entity_of(poly)
        full = list(ent.full_sequence) if ent and ent.full_sequence else []
        if full:
            seq = ["-"] * len(full)
            auth = [""] * len(full)
            for res in poly:
                i = res.label_seq
                if i is None or not (1 <= i <= len(full)):
                    continue
                seq[i - 1] = one_letter(res.name)
                auth[i - 1] = f"{res.seqid.num}{res.seqid.icode.strip()}"
        else:                       # no deposited sequence: use modelled residues only
            seq = [one_letter(r.name) for r in poly]
            auth = [f"{r.seqid.num}{r.seqid.icode.strip()}" for r in poly]
        out.append({"chain": ch.name, "seq": "".join(seq), "auth": auth})
    return (out, resolution) if with_resolution else out


def region_identity(region, seq, ra, sb):
    """Fraction of region residues identical to the chain when the two are placed at the match offset."""
    off = sb - ra
    same = sum(1 for j, aa in enumerate(region) if 0 <= j + off < len(seq) and seq[j + off] == aa)
    return same / max(len(region), 1)


def rank_key(cand):
    # coverage first, then resolution (missing resolution counts as worst), then identity
    res = cand.get("resolution")
    return (cand["len"], -(res if res is not None else 1e9), cand["identity"])


def make_candidate(pdb, data, ch, region):
    n, ra, sb = longest_match(region, ch["seq"])
    return dict(pdb=pdb, chain=ch["chain"], len=n, ra=ra, sb=sb, seq=ch["seq"], auth=ch["auth"],
                resolution=data.get("resolution"), identity=region_identity(region, ch["seq"], ra, sb))


# ------------------------------------------------------------------ per-entry cache
class EntryCache:
    """Downloads each mmCIF once, keeps only the extracted chain sequences."""

    def __init__(self, folder):
        self.folder = folder
        os.makedirs(folder, exist_ok=True)

    def get(self, pdb):
        js = os.path.join(self.folder, f"{pdb}.json")
        if os.path.exists(js):
            with open(js) as f:
                return json.load(f)
        gz = os.path.join(self.folder, f"{pdb}.cif.gz")
        try:
            fetch(CIF_URL.format(pdb), gz)
            chains, resolution = extract_chains(gz, with_resolution=True)
            data = {"ok": True, "chains": chains, "resolution": resolution}
        except Exception as e:  # noqa: BLE001
            data = {"ok": False, "error": str(e)[:200], "chains": []}
        with open(js, "w") as f:
            json.dump(data, f)
        if os.path.exists(gz):
            os.remove(gz)
        return data


def save_structure(pdb, folder):
    os.makedirs(folder, exist_ok=True)
    for url, ext in ((PDB_URL, ".pdb"), (CIF_PLAIN_URL, ".cif")):
        path = os.path.join(folder, pdb + ext)
        if os.path.exists(path):
            return path
        try:
            return fetch(url.format(pdb), path)
        except Exception:  # noqa: BLE001
            if os.path.exists(path + ".part"):
                os.remove(path + ".part")
    return None


# ------------------------------------------------------------------ main
def describe(region, r, best, start_uniprot):
    n, a, b = best["len"], best["ra"], best["sb"]
    auth = best["auth"]
    au = f"{auth[b]}-{auth[b + n - 1]}" if n and auth[b] and auth[b + n - 1] else "n/a"
    pct = 100.0 * n / len(region)
    return (f"Match: region {a + 1}-{a + n} (UniProt {start_uniprot + a}-{start_uniprot + a + n - 1})"
            f" = chain {best['chain']} sequence {b + 1}-{b + n} (author residues {au});"
            f" {n}/{len(region)} residues = {pct:.1f}%")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("excel")
    ap.add_argument("--sheet", default="Unique regions with PDB")
    ap.add_argument("--out", default="pdb_match_results")
    ap.add_argument("--min-percent", type=float, default=95.0)
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--first-perfect", action="store_true",
                    help="stop at the first perfect match in pdb_ids order (no tie-break)")
    a = ap.parse_args()

    os.makedirs(a.out, exist_ok=True)
    cache = EntryCache(os.path.join(a.out, "_cache"))
    df = pd.read_excel(a.excel, sheet_name=a.sheet, dtype=str).fillna("")
    log(f"{len(df)} regions in sheet '{a.sheet}'")

    seqres_path = os.path.join(a.out, "_cache", "pdb_seqres.txt.gz")
    log("Downloading the wwPDB sequence file (about 70 MB, once) ...")
    fetch(SEQRES_URL, seqres_path)
    seqres = load_seqres(seqres_path)
    log(f"Deposited sequences for {len(seqres)} entries")

    summary_path = os.path.join(a.out, "summary.tsv")
    done = set()
    if os.path.exists(summary_path):
        with open(summary_path) as f:
            done = {r["region_id"] for r in csv.DictReader(f, delimiter="\t")}
        log(f"Resuming: {len(done)} regions already finished")
    else:
        with open(summary_path, "w") as f:
            f.write("region_id\tdisprot_id\tuniprot_acc\tstart\tend\tregion_length\tn_pdb_listed\t"
                    "n_pdb_downloaded\tstatus\tbest_pdb\tbest_chain\tmatch_length\tmatch_percent\n")

    perfect_f = open(os.path.join(a.out, "perfect_matches.txt"), "a")
    near_f = open(os.path.join(a.out, "near_matches.txt"), "a")
    pool = ThreadPoolExecutor(max_workers=a.threads)
    counts = {"perfect": 0, "near": 0, "below": 0, "none": 0}

    for idx, row in df.iterrows():
        rid = row["region_id"]
        if rid in done:
            continue
        region = row["region_sequence"].strip().upper()
        start = int(float(row["start"]))
        pdbs = [p.strip().upper() for p in row["pdb_ids"].split(";") if p.strip()]
        need = len(region) if region else 1
        threshold = a.min_percent / 100.0 * len(region)

        # screen with the deposited sequences (upper bound of what the coordinates can give)
        cands = []
        for p in pdbs:
            chains = seqres.get(p)
            if chains is None:          # not in the file (very new entry): check it directly
                cands.append(p)
                continue
            if any(region in s for s in chains) or \
                    max(longest_match(region, s)[0] for s in chains) >= threshold:
                cands.append(p)

        best, status, downloaded = None, "none", 0
        for k in range(0, len(cands), a.threads):
            batch = cands[k:k + a.threads]
            results = list(pool.map(cache.get, batch))
            downloaded += len(batch)
            for p, data in zip(batch, results):
                for ch in data["chains"]:
                    cand = make_candidate(p, data, ch, region)
                    if a.first_perfect:
                        if best is None or cand["len"] > best["len"]:
                            best = cand
                    elif best is None or rank_key(cand) > rank_key(best):
                        best = cand
                if a.first_perfect and best and best["len"] == need:
                    break
            if a.first_perfect and best and best["len"] == need:
                break

        if best and best["len"] == need:
            status = "perfect"
        elif best and best["len"] >= threshold and best["len"] > 0:
            status = "near"
        elif best and best["len"] > 0:
            status = "below_threshold"

        if status in ("perfect", "near"):
            out_f = perfect_f if status == "perfect" else near_f
            out_f.write(f"{best['pdb']}_{best['chain']} | {rid} | {row['uniprot_acc']} "
                        f"{row['start']}-{row['end']}\n{region}\n{best['seq']}\n"
                        f"{describe(region, row, best, start)}\n\n")
            out_f.flush()
            save_structure(best["pdb"], os.path.join(
                a.out, "perfect_match_pdbs" if status == "perfect" else "near_match_pdbs"))

        with open(summary_path, "a") as f:
            f.write(f"{rid}\t{row['disprot_id']}\t{row['uniprot_acc']}\t{row['start']}\t"
                    f"{row['end']}\t{len(region)}\t{len(pdbs)}\t{downloaded}\t{status}\t"
                    f"{best['pdb'] if best else ''}\t{best['chain'] if best else ''}\t"
                    f"{best['len'] if best else 0}\t"
                    f"{100.0 * best['len'] / len(region) if best and region else 0:.1f}\n")
        counts[{"perfect": "perfect", "near": "near", "below_threshold": "below"}.get(status, "none")] += 1
        if (idx + 1) % 25 == 0:
            log(f"region {idx + 1}/{len(df)}: perfect {counts['perfect']}, near {counts['near']}, "
                f"below threshold {counts['below']}, no match {counts['none']}")

    perfect_f.close()
    near_f.close()
    pool.shutdown()
    log(f"Done. This run: perfect {counts['perfect']}, near {counts['near']}, "
        f"below threshold {counts['below']}, no match {counts['none']}. See {summary_path}")


if __name__ == "__main__":
    main()
