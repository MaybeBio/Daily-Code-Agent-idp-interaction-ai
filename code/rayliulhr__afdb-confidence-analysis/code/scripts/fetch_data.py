"""Download public AlphaFold DB models, PAE matrices and UniProt feature annotations.

AlphaFold DB data are released under CC-BY 4.0 (Varadi et al., NAR 2024); UniProt under CC-BY 4.0.
Files are written compactly to ../data/ so that the analysis and the tests run offline.
"""
import gzip
import json
import sys
import time
from pathlib import Path

import numpy as np
import requests

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from afconf.proteins import PROTEINS  # noqa: E402

DATA = ROOT / "data"


def get(url, **kw):
    for attempt in range(4):
        r = requests.get(url, timeout=60, **kw)
        if r.status_code == 200:
            return r
        time.sleep(2 * (attempt + 1))
    r.raise_for_status()


def main():
    (DATA / "models").mkdir(parents=True, exist_ok=True)
    (DATA / "pae").mkdir(exist_ok=True)
    (DATA / "uniprot").mkdir(exist_ok=True)
    manifest = {}
    for acc, meta in PROTEINS.items():
        info = get(f"https://alphafold.ebi.ac.uk/api/prediction/{acc}").json()[0]
        pdb = get(info["pdbUrl"]).content
        (DATA / "models" / f"{acc}.pdb.gz").write_bytes(gzip.compress(pdb, 9))
        pae = np.array(get(info["paeDocUrl"]).json()[0]["predicted_aligned_error"], dtype=float)
        # PAE is reported to 0.01 A in [0, 31.75]; store at 0.125 A resolution as uint8 (max error 0.06 A)
        np.savez_compressed(DATA / "pae" / f"{acc}.npz", pae8=np.round(pae * 8).astype(np.uint8))
        feats = get(f"https://rest.uniprot.org/uniprotkb/{acc}.json",
                    params={"fields": "ft_domain,ft_region,ft_zn_fing,ft_repeat,ft_dna_bind,ft_motif,sequence,gene_primary,length"}).json()
        slim = {"accession": acc, "gene": feats["genes"][0]["geneName"]["value"],
                "length": feats["sequence"]["length"],
                "features": [{"type": f["type"], "start": f["location"]["start"]["value"],
                              "end": f["location"]["end"]["value"], "description": f.get("description", "")}
                             for f in feats.get("features", [])]}
        (DATA / "uniprot" / f"{acc}.json").write_text(json.dumps(slim, indent=1))
        manifest[acc] = {"model_entry": info["entryId"], "model_version": info["latestVersion"],
                         "model_created": info["modelCreatedDate"], "tool": info["toolUsed"],
                         "mean_plddt_reported": info["globalMetricValue"]}
        print(acc, meta["name"], info["entryId"], "v%s" % info["latestVersion"], slim["length"])
    (DATA / "manifest.json").write_text(json.dumps(manifest, indent=1))


if __name__ == "__main__":
    main()
