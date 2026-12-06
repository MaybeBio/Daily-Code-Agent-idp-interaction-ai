"""Count whole graphlets (3-4 nodes, G1-G8) in each domain's contact network at every cutoff.

Run from the project folder:  pixi run count-graphlets          (all domains)
                     or:      python scripts/count_graphlets.py 1abcA00 2xyzB01   (some domains)
Reads:  data/processed/networks/<domain>.npz  (from build_networks.py)
Writes: data/processed/graphlets/<domain>.tsv  columns: cutoff, G1..G8 (raw counts)
Method: GRAFENE (Faisal et al. 2017) uses counts of the 8 connected graphlets with
3-4 nodes (Pržulj 2004 numbering: G1 3-path, G2 triangle, G3 4-path, G4 3-star,
G5 4-cycle, G6 tailed triangle, G7 diamond, G8 4-clique). ORCA (Hočevar & Demšar
2014) counts node orbits; each graphlet count = (sum over nodes of one of its
orbits) / (number of nodes in that orbit within the graphlet). Normalisation
(count / total) happens later, in the feature step.
"""
import csv
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import yaml

cfg = yaml.safe_load(open("config/config.yaml"))
CUTOFFS = sorted(set(cfg["network"]["cutoffs_sweep"]) | {cfg["network"]["cutoff"]})
ORCA = cfg["graphlets"]["orca"]
NETS = Path("data/processed/networks")
OUT = Path("data/processed/graphlets")
OUT.mkdir(parents=True, exist_ok=True)

# graphlet -> (ORCA orbit used, number of nodes in that orbit within the graphlet)
GRAPHLET_ORBIT = {"G1": (2, 1), "G2": (3, 3), "G3": (5, 2), "G4": (7, 1),
                  "G5": (8, 4), "G6": (11, 1), "G7": (13, 2), "G8": (14, 4)}


def orca_orbits(n_nodes, edges, workdir):
    """Node orbit counts (n_nodes x 15) for 4-node graphlets, via ORCA."""
    inp, out = Path(workdir) / "g.in", Path(workdir) / "g.out"
    with inp.open("w") as f:
        f.write(f"{n_nodes} {len(edges)}\n")
        for u, v in edges:
            f.write(f"{u} {v}\n")
    subprocess.run([ORCA, "node", "4", str(inp), str(out)], check=True, capture_output=True)
    return np.loadtxt(out, dtype=np.int64, ndmin=2)


def graphlet_counts(orbits):
    counts = {}
    for g, (orbit, k) in GRAPHLET_ORBIT.items():
        total = int(orbits[:, orbit].sum())
        assert total % k == 0, f"{g}: orbit sum {total} not divisible by {k}"
        counts[g] = total // k
    return counts


def count_domain(domain):
    net = np.load(NETS / f"{domain}.npz")
    n = len(net["pos"])
    rows = []
    with tempfile.TemporaryDirectory() as tmp:
        for c in CUTOFFS:
            edges = net[f"edges_{c}"]
            orbits = orca_orbits(n, edges, tmp)
            assert orbits.shape == (n, 15), orbits.shape
            assert orbits[:, 0].sum() == 2 * len(edges), "orbit 0 should sum to 2 x edges"
            rows.append({"cutoff": c, **graphlet_counts(orbits)})
    tmp_out = OUT / f"{domain}.tsv.part"
    with tmp_out.open("w", newline="") as f:
        w = csv.DictWriter(f, ["cutoff", *GRAPHLET_ORBIT], delimiter="\t", lineterminator="\n")
        w.writeheader(); w.writerows(rows)
    tmp_out.rename(OUT / f"{domain}.tsv")


if __name__ == "__main__":
    if len(sys.argv) > 1:
        domains = sys.argv[1:]
    else:
        with open("metadata/domains.tsv") as f:
            domains = [r["domain"] for r in csv.DictReader(f, delimiter="\t")]
    for i, d in enumerate(domains, 1):
        count_domain(d)
        if i % 200 == 0:
            print(f"  {i}/{len(domains)} domains")
    print(f"Counted graphlets G1-G8 for {len(domains)} domains at cutoffs {CUTOFFS} -> {OUT}/")
