"""Count ordered graphlets (3-4 nodes) with GRAFENE's long-range K filter, for each
domain's contact network at every cutoff.

Run from the project folder:  pixi run count-ordered-graphlets          (all domains)
                     or:      python scripts/count_ordered_graphlets.py 1abcA00 ...
Options: --jobs N   number of parallel processes (default: all CPU cores)
Reads:  data/processed/networks/<domain>.npz  (pos = sequence positions, edges_<cutoff>)
Writes: data/processed/ordered_graphlets/<domain>.tsv
        columns: cutoff, K, O3_1..O3_4 (3-node), O4_1..O4_38 (4-node)  (raw counts)
Method (Faisal et al. 2017, GRAFENE; ordered graphlets from Malod-Dognin & Pržulj 2014):
  - an ordered graphlet is a connected induced subgraph on 3 or 4 residues, together with
    the order of those residues along the sequence. Two are the same ordered graphlet only
    if their edges match with the residues in sequence order, so there are 4 ordered
    3-node graphlets and 38 ordered 4-node graphlets (42 in total).
  - long-range(K): a graphlet is counted only if every pair of residues joined by an edge
    in it is at least K apart in sequence (|pos_i - pos_j| >= K). K = 1 counts all graphlets.
  - K values as in GRAFENE: 1-10 in steps of 1, then 15-35 in steps of 5 (config: graphlets.K).
  - All K values are counted in one pass: each subgraph is counted once with its smallest
    edge sequence separation, then counts are accumulated over K.
Subgraphs are enumerated with the ESU algorithm (Wernicke 2006), each exactly once.
"""
import argparse
import csv
import os
from itertools import combinations
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import yaml

cfg = yaml.safe_load(open("config/config.yaml"))
CUTOFFS = sorted(set(cfg["network"]["cutoffs_sweep"]) | {cfg["network"]["cutoff"]})
KS = sorted(cfg["graphlets"]["K"])
NETS = Path("data/processed/networks")
OUT = Path("data/processed/ordered_graphlets")


def _connected_patterns(k):
    """All edge patterns on k ordered nodes (upper-triangle bit tuples) that are connected."""
    pairs = list(combinations(range(k), 2))
    out = []
    for mask in range(1, 1 << len(pairs)):
        bits = tuple((mask >> b) & 1 for b in range(len(pairs)))
        adj = {v: set() for v in range(k)}
        for (a, b), on in zip(pairs, bits):
            if on:
                adj[a].add(b); adj[b].add(a)
        seen, stack = {0}, [0]
        while stack:
            for w in adj[stack.pop()] - seen:
                seen.add(w); stack.append(w)
        if len(seen) == k:
            out.append(bits)
    return out


PATTERNS = {3: _connected_patterns(3), 4: _connected_patterns(4)}
assert len(PATTERNS[3]) == 4 and len(PATTERNS[4]) == 38
COLUMNS = [f"O3_{i + 1}" for i in range(4)] + [f"O4_{i + 1}" for i in range(38)]
INDEX = {**{(3, p): i for i, p in enumerate(PATTERNS[3])},
         **{(4, p): 4 + i for i, p in enumerate(PATTERNS[4])}}


def count_network(n, edges, pos):
    """counts[K index, ordered graphlet index] for one network."""
    adj = [set() for _ in range(n)]
    for u, v in edges:
        adj[u].add(v); adj[v].add(u)
    # bucket b = largest K index with K <= separation; separation < KS[0] cannot happen (>= 1)
    ks = np.array(KS)
    hist = np.zeros((len(KS), len(COLUMNS)), dtype=np.int64)

    def record(sub):
        nodes = sorted(sub, key=lambda x: pos[x])           # sequence order
        k = len(nodes)
        bits, min_sep = [], None
        for a, b in combinations(range(k), 2):
            on = nodes[b] in adj[nodes[a]]
            bits.append(1 if on else 0)
            if on:
                s = abs(int(pos[nodes[b]]) - int(pos[nodes[a]]))
                min_sep = s if min_sep is None or s < min_sep else min_sep
        b = np.searchsorted(ks, min_sep, side="right") - 1
        hist[b, INDEX[(k, tuple(bits))]] += 1

    def extend(sub, ext, v, nbr_sub):
        if len(sub) >= 3:
            record(sub)
        if len(sub) == 4:
            return
        ext = list(ext)
        while ext:
            w = ext.pop()
            new_ext = set(ext) | {u for u in adj[w] if u > v and u not in sub and u not in nbr_sub}
            extend(sub | {w}, new_ext, v, nbr_sub | adj[w])

    for v in range(n):
        extend({v}, {u for u in adj[v] if u > v}, v, adj[v] | {v})
    return np.cumsum(hist[::-1], axis=0)[::-1]              # counts for separation >= K


def count_domain(domain):
    net = np.load(NETS / f"{domain}.npz")
    pos = net["pos"]
    rows = []
    for c in CUTOFFS:
        counts = count_network(len(pos), net[f"edges_{c}"], pos)
        for ki, K in enumerate(KS):
            rows.append([c, K, *counts[ki].tolist()])
    tmp = OUT / f"{domain}.tsv.part"
    with tmp.open("w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["cutoff", "K", *COLUMNS]); w.writerows(rows)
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
          f"counting {len(todo)} with {args.jobs} processes")
    with Pool(args.jobs) as pool:
        for i, _ in enumerate(pool.imap_unordered(count_domain, todo), 1):
            if i % 50 == 0 or i == len(todo):
                print(f"  {i}/{len(todo)} domains", flush=True)
    print(f"Ordered graphlets ({len(COLUMNS)} types) x K {KS} x cutoffs {CUTOFFS} -> {OUT}/")
