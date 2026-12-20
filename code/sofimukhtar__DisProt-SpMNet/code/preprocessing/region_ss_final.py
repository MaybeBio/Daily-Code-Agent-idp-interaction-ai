#!/usr/bin/env python3
"""
Final region secondary-structure dataset from the three match files and the DSSP folder.
Self-contained (needs only gemmi and pandas).

Regions used: those in perfect_matches.txt, near_matches.txt and PDB75-95/matches_75_95.txt.
For each region:
  1. The region is lined up with its matched PDB chain over its full length, using the
     match positions (region a-b = chain sequence c-d).
  2. Every chain position with coordinates is paired with its residue in the DSSP file
     (same order in both; residues whose one-letter code differs, e.g. modified residues,
     are paired by position).
  3. Each region position gets the residue and the DSSP values found in the structure at
     that position: uppercase residue = same as the region, lowercase = different residue
     (its DSSP label is still used), '-' = no residue in the structure at that position.

Every region gets a primary ID: IDP_1, IDP_2, ... (in the order of the Excel sheet).

Outputs (in --results):
  region_ss_final.txt         4 lines per region + blank line:
                                IDP_n | region_id | disprot_id | acc start-end | PDB_chain |
                                match type | counts
                                region sequence / structure residues / DSSP 8-state labels
  region_columns/IDP_n.txt    one file per region, one row per residue, tab-separated:
                                REGION_AA  STRUCT_AA  SS  ACC  TCO  KAPPA  ALPHA  PHI  PSI
                                X-CA  Y-CA  Z-CA      ('-' where the structure has no residue)
  region_ss_final.tsv         one row per region (primary_id, ids, counts, cross-check)
  regions_without_labels.txt  regions with no match >=75% or no usable DSSP file, with reason
Labels: H G I E B T S, C for coil (DSSP blank; polyproline 'P' -> C).

Usage:
  pip -q install gemmi pandas openpyxl
  python region_ss_final.py DisProt_2025_12_unique_regions_PDB_1.xlsx --results pdb_match_results
"""
import argparse, csv, os, re
from difflib import SequenceMatcher

import gemmi
import pandas as pd

MATCH_FILES = [("perfect", "perfect_matches.txt"), ("near (>=95%)", "near_matches.txt"),
               ("75-95%", os.path.join("PDB75-95", "matches_75_95.txt"))]
MATCH_RE = re.compile(r"Match: region (\d+)-(\d+) \(UniProt (-?\d+)-(-?\d+)\) = chain (\S+) "
                      r"sequence (\d+)-(\d+)")
SS_OK = set("HGIEBTS")
FIELDS = ["ACC", "TCO", "KAPPA", "ALPHA", "PHI", "PSI", "X-CA", "Y-CA", "Z-CA"]
CLASSIC_COLS = {"ACC": (34, 38), "TCO": (83, 91), "KAPPA": (91, 97), "ALPHA": (97, 103),
                "PHI": (103, 109), "PSI": (109, 115), "X-CA": (115, 122), "Y-CA": (122, 129),
                "Z-CA": (129, 136)}
CIF_FIELDS = {"ACC": ("accessibility", "accesssibility"), "TCO": ("TCO",), "KAPPA": ("kappa",),
              "ALPHA": ("alpha",), "PHI": ("phi",), "PSI": ("psi",), "X-CA": ("x_ca",),
              "Y-CA": ("y_ca",), "Z-CA": ("z_ca",)}
CONF_TYPES = {"HELX_RH_AL_P": "H", "HELX_RH_3T_P": "G", "HELX_RH_PI_P": "I",
              "HELX_LH_PP_P": "C", "TURN_TY1_P": "T", "TURN_P": "T", "BEND": "S",
              "STRN": "E", "OTHER": "C"}


# ---------------------------------------------------------------- DSSP readers
# each residue: dict(aa=..., ss=..., ACC=..., TCO=..., ...); chains: {chain: [residue or None]}
def read_classic(path):
    chains, seen = {}, False
    for line in open(path, errors="replace"):
        if line.startswith("  #  RESIDUE"):
            seen = True
            continue
        if not seen or len(line) < 17:
            continue
        if line[13] == "!":
            for lst in chains.values():
                if lst and lst[-1] is not None:
                    lst.append(None)
            continue
        line = line.rstrip("\n").ljust(136)
        r = {"aa": "C" if line[13].islower() else line[13],
             "ss": line[16] if line[16] in SS_OK else "C"}
        for k, (s, e) in CLASSIC_COLS.items():
            r[k] = line[s:e].strip() or "NA"
        chains.setdefault(line[11], []).append(r)
    return chains


def one_letter(name):
    info = gemmi.find_tabulated_residue(name)
    if info is not None and info.one_letter_code.strip() and info.one_letter_code != "?":
        return info.one_letter_code.upper()
    return "X"


def read_cif(path):
    block = gemmi.cif.read(path).sole_block()
    scheme = block.find("_pdbx_poly_seq_scheme.",
                        ["asym_id", "seq_id", "mon_id", "pdb_strand_id", "pdb_mon_id"])
    res, order = {}, []
    for r in scheme:
        key = (r[0], int(r[1]))
        res[key] = {"chain": r[3], "aa": one_letter(r[2]), "ss": "C",
                    "obs": r[4] not in ("?", "."), **{k: "NA" for k in FIELDS}}
        order.append(key)
    summ = block.find_mmcif_category("_dssp_struct_summary.")
    if summ:
        tags = [t.split(".")[-1] for t in summ.tags]
        ia, isq, iss = tags.index("label_asym_id"), tags.index("label_seq_id"), tags.index("secondary_structure")
        col = {k: next((tags.index(n) for n in names if n in tags), None) for k, names in CIF_FIELDS.items()}
        for r in summ:
            try:
                key = (r[ia], int(r[isq]))
            except ValueError:
                continue
            if key in res:
                res[key]["ss"] = r[iss] if r[iss] in SS_OK else "C"
                for k, ci in col.items():
                    if ci is not None and r[ci] not in ("?", "."):
                        res[key][k] = r[ci]
    else:
        for r in block.find("_struct_conf.", ["conf_type_id", "beg_label_asym_id",
                                              "beg_label_seq_id", "end_label_seq_id"]):
            for s in range(int(r[2]), int(r[3]) + 1):
                if (r[1], s) in res:
                    res[(r[1], s)]["ss"] = CONF_TYPES.get(r[0], "C")
        for r in block.find("_struct_sheet_range.", ["beg_label_asym_id", "beg_label_seq_id",
                                                     "end_label_seq_id"]):
            for s in range(int(r[1]), int(r[2]) + 1):
                if (r[0], s) in res:
                    res[(r[0], s)]["ss"] = "E"
    chains = {}
    for key in order:
        r = res[key]
        lst = chains.setdefault(r["chain"], [])
        if r["obs"]:
            lst.append(r)
        elif lst and lst[-1] is not None:
            lst.append(None)
    return chains


# ---------------------------------------------------------------- inputs
def read_match_files(results):
    blocks = {}
    for mtype, rel in MATCH_FILES:
        path = os.path.join(results, rel)
        if not os.path.exists(path):
            print(f"(not found: {path})")
            continue
        lines = [l.rstrip("\n") for l in open(path, errors="replace")]
        n = 0
        for i in range(len(lines) - 3):
            m = MATCH_RE.search(lines[i + 3])
            parts = [p.strip() for p in lines[i].split(" | ")]
            if not m or len(parts) < 2 or "_" not in parts[0]:
                continue
            pdb, chain = parts[0].split("_", 1)
            if parts[1] in blocks:                 # perfect > near > 75-95
                continue
            blocks[parts[1]] = dict(type=mtype, pdb=pdb.upper(), chain=chain,
                                    region=lines[i + 1].strip().upper(), chain_seq=lines[i + 2].strip(),
                                    a=int(m.group(1)), c=int(m.group(6)))
            n += 1
        print(f"{rel}: {n} regions")
    return blocks


def read_chain_map(results):
    cmap = {}
    path = os.path.join(results, "dssp_files", "chain_map.tsv")
    if os.path.exists(path):
        for r in csv.DictReader(open(path), delimiter="\t"):
            cmap[(r["pdb_id"].upper(), r["original_chain"])] = r["dssp_chain"]
    return cmap


def dssp_index(folder):
    files = {}
    for f in os.listdir(folder):
        if f.endswith(".dssp") or f.endswith(".dssp.cif"):
            pid = f[:4].upper()
            if pid not in files or f.endswith(".dssp"):
                files[pid] = os.path.join(folder, f)
    return files


# ---------------------------------------------------------------- alignment
def pair_in_order(a, b):
    """Pairs (i, j) between two residue strings kept in order. Identical stretches are paired
    first; gaps of equal length between them are then paired by position (modified residues,
    X, small differences)."""
    if len(a) == len(b):
        return list(zip(range(len(a)), range(len(b))))
    blocks = [blk for blk in SequenceMatcher(None, a, b, autojunk=False).get_matching_blocks()]
    pairs, pa, pb = [], 0, 0
    for blk in blocks:                        # the last block is the (len(a), len(b), 0) sentinel
        ga, gb = blk.a - pa, blk.b - pb
        if ga == gb and ga > 0:
            pairs += [(pa + k, pb + k) for k in range(ga)]
        pairs += [(blk.a + k, blk.b + k) for k in range(blk.size)]
        pa, pb = blk.a + blk.size, blk.b + blk.size
    return pairs


def label_region(blk, residues):
    region, cs = blk["region"], blk["chain_seq"]
    obs_idx = [i for i, ch in enumerate(cs) if ch != "-"]
    dres = [r for r in residues if r]
    pairs = pair_in_order("".join(cs[i] for i in obs_idx), "".join(r["aa"] for r in dres))
    pos2res = {obs_idx[i]: dres[j] for i, j in pairs}
    offset = blk["c"] - blk["a"]
    rows, expected = [], 0
    for j, aa in enumerate(region):
        ci = j + offset
        r = None
        if 0 <= ci < len(cs) and cs[ci] != "-":
            expected += 1
            r = pos2res.get(ci)
        if r is None:
            rows.append((aa, "-", "-", ["-"] * len(FIELDS)))
        else:
            sa = cs[ci]
            rows.append((aa, sa if sa == aa else sa.lower(), r["ss"], [r[k] for k in FIELDS]))
    return rows, expected


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("excel")
    ap.add_argument("--sheet", default="Unique regions with PDB")
    ap.add_argument("--results", default="pdb_match_results")
    ap.add_argument("--columns-dir", default="region_columns")
    a = ap.parse_args()

    blocks = read_match_files(a.results)
    cmap = read_chain_map(a.results)
    files = dssp_index(os.path.join(a.results, "dssp_files"))
    df = pd.read_excel(a.excel, sheet_name=a.sheet, dtype=str).fillna("")
    col_dir = os.path.join(a.results, a.columns_dir)
    os.makedirs(col_dir, exist_ok=True)
    print(f"{len(df)} regions in the sheet; {len(blocks)} in the match files; {len(files)} DSSP files\n")

    out = open(os.path.join(a.results, "region_ss_final.txt"), "w")
    miss = open(os.path.join(a.results, "regions_without_labels.txt"), "w")
    tsv = open(os.path.join(a.results, "region_ss_final.tsv"), "w", newline="")
    w = csv.writer(tsv, delimiter="\t")
    w.writerow(["primary_id", "region_id", "disprot_id", "uniprot_acc", "start", "end",
                "region_length", "match_type", "pdb_id", "chain", "dssp_chain",
                "expected_positions", "labelled_positions", "identical_positions", "check",
                "region_sequence", "structure_residues", "ss8", "columns_file"])
    cache, counts, n_id = {}, {}, 0

    for _, row in df.iterrows():
        rid = row["region_id"]
        region = row["region_sequence"].strip().upper()
        info = f"{rid} | {row['disprot_id']} | {row['uniprot_acc']} {row['start']}-{row['end']}"
        blk = blocks.get(rid)
        reason, chains = None, None
        if blk is None:
            reason = "no match of 75% or more (not in the three match files)"
        elif blk["region"] != region:
            reason = "region sequence in the match file differs from the sheet"
        elif blk["pdb"] not in files:
            reason = f"no DSSP file for {blk['pdb']}"
        else:
            if blk["pdb"] not in cache:
                if len(cache) > 300:
                    cache.clear()
                path = files[blk["pdb"]]
                try:
                    cache[blk["pdb"]] = read_classic(path) if path.endswith(".dssp") else read_cif(path)
                except Exception:  # noqa: BLE001
                    cache[blk["pdb"]] = None
            chains = cache[blk["pdb"]]
            dchain = cmap.get((blk["pdb"], blk["chain"]), blk["chain"])
            if not chains:
                reason = f"DSSP file of {blk['pdb']} could not be read"
            elif not chains.get(dchain):
                reason = f"chain {blk['chain']} not found in the DSSP file of {blk['pdb']}"
        if reason:
            counts["without labels"] = counts.get("without labels", 0) + 1
            miss.write(f"{info}\n{region}\n{reason}\n\n")
            continue

        n_id += 1
        pid = f"IDP_{n_id}"
        rows, expected = label_region(blk, chains[dchain])
        seq = "".join(r[1] for r in rows)
        ss = "".join(r[2] for r in rows)
        labelled = sum(c != "-" for c in ss)
        identical = sum(c.isupper() for c in seq if c != "-")
        check = "OK" if labelled == expected else f"{expected - labelled} expected position(s) not found in DSSP"
        counts[blk["type"]] = counts.get(blk["type"], 0) + 1
        if check != "OK":
            counts["check not OK"] = counts.get("check not OK", 0) + 1
        L = len(region)
        out.write(f"{pid} | {info} | {blk['pdb']}_{blk['chain']} | {blk['type']} | "
                  f"labelled {labelled}/{L}, identical {identical}/{L}\n{region}\n{seq}\n{ss}\n\n")
        col_file = os.path.join(col_dir, f"{pid}.txt")
        with open(col_file, "w") as f:
            f.write(f"# {pid} | {info} | {blk['pdb']}_{blk['chain']} | {blk['type']}\n")
            f.write("\t".join(["REGION_AA", "STRUCT_AA", "SS"] + FIELDS) + "\n")
            for aa, sa, s, vals in rows:
                f.write("\t".join([aa, sa, s] + vals) + "\n")
        w.writerow([pid, rid, row["disprot_id"], row["uniprot_acc"], row["start"], row["end"], L,
                    blk["type"], blk["pdb"], blk["chain"], dchain, expected, labelled, identical,
                    check, region, seq, ss, f"{a.columns_dir}/{pid}.txt"])

    out.close(); miss.close(); tsv.close()
    for k, v in counts.items():
        print(f"  {k}: {v}")
    print(f"\nFiles in {a.results}: region_ss_final.txt, region_ss_final.tsv, "
          f"regions_without_labels.txt, {a.columns_dir}/IDP_*.txt")


if __name__ == "__main__":
    main()
