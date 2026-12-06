"""Build residue contact networks (protein structure networks, PSNs) for every domain
at every contact cutoff, and record the GRAFENE/Newaz network filters.

Run from the project folder:  pixi run build-networks
Reads:  metadata/domains.tsv, data/raw/cath/domains/<domain>.pdb, config/config.yaml
Writes: data/processed/networks/<domain>.npz   one file per domain:
          pos            sequence position of each node (PDB residue number)
          edges_<cutoff> (m x 2) node-index pairs i < j with Cα–Cα distance <= cutoff
        results/networks/network_summary.tsv     one row per domain x cutoff
Method (Faisal et al. 2017, GRAFENE; Cα 7.5 Å = GR-Align default): nodes = residues
at their Cα; edge if Cα–Cα distance <= cutoff; sequence neighbours (i, i+1) kept
(near-sequence contacts are handled later by the long-range K filter).
Every domain passes at the main cutoff (enforced in finalize_domains.py); at the
other cutoffs, failures are recorded and those domains are left out of cutoff comparisons.
"""
import csv
from pathlib import Path

import numpy as np
import yaml

from psn import contact_edges, network_stats, passes_filters, residues_of

cfg = yaml.safe_load(open("config/config.yaml"))["network"]
CUTOFFS = sorted(set(cfg["cutoffs_sweep"]) | {cfg["cutoff"]})
OUT = Path("data/processed/networks")
RES = Path("results/networks")
OUT.mkdir(parents=True, exist_ok=True)
RES.mkdir(parents=True, exist_ok=True)

with open("metadata/domains.tsv") as f:
    domains = [r["domain"] for r in csv.DictReader(f, delimiter="\t")]

rows = []
for n_done, d in enumerate(domains, 1):
    coords, pos, fixed = residues_of(d)
    arrays = {"pos": pos}
    for c in CUTOFFS:
        edges = contact_edges(coords, c)
        arrays[f"edges_{c}"] = edges
        connected, diameter = network_stats(len(pos), edges)
        rows.append({"domain": d, "cutoff": c, "nodes": len(pos), "edges": len(edges),
                     "mean_degree": round(2 * len(edges) / len(pos), 2),
                     "connected": connected, "diameter": diameter, "positions_adjusted": fixed,
                     "passes": passes_filters(len(pos), connected, diameter,
                                              cfg["min_nodes"], cfg["min_diameter"])})
    np.savez_compressed(OUT / f"{d}.npz", **arrays)
    if n_done % 200 == 0:
        print(f"  {n_done}/{len(domains)} domains")

with open(RES / "network_summary.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, list(rows[0]), delimiter="\t", lineterminator="\n")
    w.writeheader(); w.writerows(rows)

print(f"Built networks for {len(domains)} domains at cutoffs {CUTOFFS}")
print(f"{'cutoff':>7} {'mean degree':>12} {'pass':>6} {'fail: <nodes':>13} {'disconnected':>13} {'small diam':>11}")
for c in CUTOFFS:
    r = [x for x in rows if x["cutoff"] == c]
    print(f"{c:>7} {np.mean([x['mean_degree'] for x in r]):>12.2f} {sum(x['passes'] for x in r):>6} "
          f"{sum(x['nodes'] < cfg['min_nodes'] for x in r):>13} {sum(not x['connected'] for x in r):>13} "
          f"{sum(x['connected'] and x['diameter'] < cfg['min_diameter'] for x in r):>11}")
all_pass = {d for d in domains if all(x["passes"] for x in rows if x["domain"] == d)}
print(f"\nPass at every cutoff: {len(all_pass)} of {len(domains)}")
main = [x for x in rows if x["cutoff"] == cfg["cutoff"]]
if not all(x["passes"] for x in main):
    raise SystemExit(f"{sum(not x['passes'] for x in main)} domains fail at the main cutoff "
                     f"{cfg['cutoff']} Å: rerun finalize-domains")
