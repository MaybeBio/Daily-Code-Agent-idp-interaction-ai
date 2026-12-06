"""Seven simple network measures per domain and cutoff: GRAFENE's "Existing-all" baseline.

Run from the project folder:  pixi run network-measures      (--jobs N; default all cores)
Reads:  data/processed/networks/<domain>.npz
Writes: data/processed/network_measures/<domain>.tsv   one row per cutoff
Measures (Faisal et al. 2017, GRAFENE "existing network approaches"):
  average_degree, average_distance (mean shortest-path length), maximum_distance (diameter),
  average_closeness (mean closeness centrality), average_clustering (mean local clustering
  coefficient), intra_hub_connectivity, assortativity (degree assortativity).
  Intra-hub connectivity: hubs = nodes with degree >= 3; value = m / (k(k-1)/2), where k is
  the number of hubs and m the number of edges between them (as defined in GRAFENE).
Distance-based measures are undefined for disconnected networks (left empty); those
networks fail the filters and are not used at that cutoff.
"""
import argparse
import csv
import os
from multiprocessing import Pool
from pathlib import Path

import networkx as nx
import numpy as np
import yaml

cfg = yaml.safe_load(open("config/config.yaml"))
CUTOFFS = sorted(set(cfg["network"]["cutoffs_sweep"]) | {cfg["network"]["cutoff"]})
NETS = Path("data/processed/networks")
OUT = Path("data/processed/network_measures")
COLUMNS = ["average_degree", "average_distance", "maximum_distance", "average_closeness",
           "average_clustering", "intra_hub_connectivity", "assortativity"]


def intra_hub_connectivity(G):
    hubs = [v for v, d in G.degree() if d >= 3]
    k = len(hubs)
    if k < 2:
        return 0.0
    return G.subgraph(hubs).number_of_edges() / (k * (k - 1) / 2)


def measures(G):
    connected = nx.is_connected(G)
    return {
        "average_degree": 2 * G.number_of_edges() / G.number_of_nodes(),
        "average_distance": nx.average_shortest_path_length(G) if connected else "",
        "maximum_distance": nx.diameter(G) if connected else "",
        "average_closeness": float(np.mean(list(nx.closeness_centrality(G).values()))),
        "average_clustering": nx.average_clustering(G),
        "intra_hub_connectivity": intra_hub_connectivity(G),
        "assortativity": nx.degree_assortativity_coefficient(G),
    }


def measure_domain(domain):
    net = np.load(NETS / f"{domain}.npz")
    n = len(net["pos"])
    rows = []
    for c in CUTOFFS:
        G = nx.Graph()
        G.add_nodes_from(range(n))
        G.add_edges_from(net[f"edges_{c}"].tolist())
        rows.append({"cutoff": c, **measures(G)})
    tmp = OUT / f"{domain}.tsv.part"
    with tmp.open("w", newline="") as f:
        w = csv.DictWriter(f, ["cutoff", *COLUMNS], delimiter="\t", lineterminator="\n")
        w.writeheader(); w.writerows(rows)
    tmp.rename(OUT / f"{domain}.tsv")
    return domain


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("domains", nargs="*")
    ap.add_argument("--jobs", type=int, default=os.cpu_count())
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    domains = args.domains
    if not domains:
        with open("metadata/domains.tsv") as f:
            domains = [r["domain"] for r in csv.DictReader(f, delimiter="\t")]
    todo = [d for d in domains if not (OUT / f"{d}.tsv").exists()]
    print(f"{len(domains)} domains; {len(domains) - len(todo)} already done; "
          f"computing {len(todo)} with {args.jobs} processes")
    with Pool(args.jobs) as pool:
        for i, _ in enumerate(pool.imap_unordered(measure_domain, todo), 1):
            if i % 200 == 0 or i == len(todo):
                print(f"  {i}/{len(todo)} domains", flush=True)
    print(f"7 network measures x cutoffs {CUTOFFS} -> {OUT}/")
