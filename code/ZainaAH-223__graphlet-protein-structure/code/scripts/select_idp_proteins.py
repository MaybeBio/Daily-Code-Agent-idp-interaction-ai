"""Disorder extension, data step: choose DisProt proteins and download their AlphaFold models.

Run from the project folder:  pixi run select-idp-proteins
Reads:  data/raw/disprot/disprot_2026_06_consensus.json (DisProt release 2026_06, consensus)
Writes: metadata/idp_proteins.tsv          the chosen proteins (committed)
        metadata/alphafold_models.tsv      model URL, AlphaFold DB version, sha256 (committed)
        data/raw/alphafold/AF-<acc>-F1.pdb  the AlphaFold models
Selection (data-driven, seeded):
  - DisProt entries on canonical UniProt sequences (no isoforms)
  - length min_length..max_length residues
  - "mixed" proteins: DisProt disorder content (disorder_content_pure) between
    min_disorder and max_disorder, so each protein has ordered and disordered parts
  - seeded random order; proteins are taken in that order until n_proteins have an
    AlphaFold DB model whose sequence is identical to the DisProt sequence (so residue
    numbering matches); proteins without such a model are recorded as skipped.
Models come from the AlphaFold DB API (https://alphafold.ebi.ac.uk/api/prediction/<acc>);
the model URL and version are recorded, and each file's sha256 is checked on later runs.
"""
import csv
import hashlib
import json
import time
import urllib.error
import urllib.request
from pathlib import Path

import numpy as np
import yaml

full = yaml.safe_load(open("config/config.yaml"))
cfg, SEED = full["extension"], full["seed"]
API = "https://alphafold.ebi.ac.uk/api/prediction/{}"
MODELS = Path("data/raw/alphafold")
MODELS.mkdir(parents=True, exist_ok=True)
CHOSEN = Path("metadata/idp_proteins.tsv")
AF_TABLE = Path("metadata/alphafold_models.tsv")


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def with_retries(fn, url, tries=6):
    """Call fn(url); on HTTP 429 (too many requests) or 5xx, wait and try again."""
    for attempt in range(1, tries + 1):
        try:
            return fn(url)
        except urllib.error.HTTPError as err:
            if err.code != 429 and err.code < 500 or attempt == tries:
                raise
            wait = 30 * attempt
            print(f"    HTTP {err.code}; waiting {wait} s", flush=True)
            time.sleep(wait)


def get_json(url):
    def _get(u):
        with urllib.request.urlopen(u, timeout=60) as r:
            return json.load(r)
    return with_retries(_get, url)


def download(url, path):
    tmp = path.with_name(path.name + ".part")
    with_retries(lambda u: urllib.request.urlretrieve(u, tmp), url)
    tmp.rename(path)


def save_tables(chosen, af_rows):
    """Written after every protein, so an interrupted run keeps what it has done."""
    for path_, rows in [(CHOSEN, chosen), (AF_TABLE, af_rows)]:
        if rows:
            with path_.open("w", newline="") as f:
                w = csv.DictWriter(f, list(rows[0]), delimiter="\t", lineterminator="\n")
                w.writeheader(); w.writerows(rows)


entries = json.load(open(cfg["disprot"]))["data"]
eligible = [e for e in entries
            if "-" not in e["acc"]
            and cfg["min_length"] <= e["length"] <= cfg["max_length"]
            and cfg["min_disorder"] <= e["disorder_content_pure"] <= cfg["max_disorder"]]
eligible.sort(key=lambda e: e["acc"])
order = np.random.default_rng(SEED).permutation(len(eligible))
print(f"DisProt entries: {len(entries)}; eligible (canonical, {cfg['min_length']}-{cfg['max_length']} aa, "
      f"disorder {cfg['min_disorder']}-{cfg['max_disorder']}): {len(eligible)}")

known = {}
if AF_TABLE.exists():
    known = {r["acc"]: r for r in csv.DictReader(AF_TABLE.open(), delimiter="\t")}

chosen, af_rows, skipped = [], [], {}
for idx in order:
    if len(chosen) == cfg["n_proteins"]:
        break
    e = eligible[idx]
    acc = e["acc"]
    path = MODELS / f"AF-{acc}-F1.pdb"
    if acc in known and known[acc]["status"] != "ok":
        skipped[acc] = known[acc]["status"]
        af_rows.append(known[acc])
        continue
    if acc in known and path.exists():
        if sha256(path) != known[acc]["sha256"]:
            raise SystemExit(f"checksum mismatch for {path}")
        row = known[acc]
    else:
        status = "no AlphaFold model"
        try:
            preds = get_json(API.format(acc))
        except urllib.error.HTTPError as err:
            if err.code == 429 or err.code >= 500:        # server busy even after retries: stop,
                raise                                     # never record it as "no model"
            preds, status = [], f"no AlphaFold model (HTTP {err.code})"
        rec = next((p for p in preds if p.get("entryId") == f"AF-{acc}-F1"), None)
        if rec is not None:
            af_seq = rec.get("uniprotSequence", rec.get("sequence"))
            if af_seq is None or "pdbUrl" not in rec:
                raise SystemExit(f"AlphaFold API record has unexpected fields: {sorted(rec)}")
            status = "ok" if af_seq == e["sequence"] else "sequence differs from DisProt"
        elif preds:
            status = "no canonical F1 model"
        if status != "ok":
            row = {"acc": acc, "status": status, "url": "", "version": "", "sha256": ""}
            skipped[acc] = status
            af_rows.append(row)
            save_tables(chosen, af_rows)
            time.sleep(1)
            continue
        if not path.exists():                             # left from an interrupted run: keep
            download(rec["pdbUrl"], path)
        row = {"acc": acc, "status": "ok", "url": rec["pdbUrl"],
               "version": rec.get("latestVersion", ""), "sha256": sha256(path)}
        time.sleep(1)                                     # be polite to the API
    af_rows.append(row)
    chosen.append({"acc": acc, "disprot_id": e["disprot_id"], "name": e["name"],
                   "organism": e["organism"], "length": e["length"],
                   "disorder_content": round(e["disorder_content_pure"], 4),
                   "disprot_regions": ";".join(f"{r['start']}-{r['end']}"
                                               for r in e["disprot_consensus"].get("structuralState", [])
                                               if r.get("type") == "D")})
    save_tables(chosen, af_rows)
    print(f"  {len(chosen)}/{cfg['n_proteins']} {acc}", flush=True)

if len(chosen) < cfg["n_proteins"]:
    raise SystemExit(f"only {len(chosen)} proteins with a matching AlphaFold model")
save_tables(chosen, af_rows)
print(f"\n{len(chosen)} proteins -> {CHOSEN}; models in {MODELS}/")
print(f"skipped {len(skipped)}: " + ", ".join(sorted(set(skipped.values()))) if skipped else "skipped 0")
print(f"median length {int(np.median([c['length'] for c in chosen]))}, "
      f"median DisProt disorder {np.median([c['disorder_content'] for c in chosen]):.2f}")
