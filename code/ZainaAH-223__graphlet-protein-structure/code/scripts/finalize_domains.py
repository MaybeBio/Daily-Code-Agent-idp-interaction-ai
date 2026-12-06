"""Structure checks on the candidate domains, then the final dataset.

Run from the project folder:  pixi run finalize-domains
Reads:  metadata/domain_candidates.tsv, metadata/pdb_methods.tsv,
        data/raw/cath/domains/<domain>.pdb
Writes: metadata/domains.tsv            (final set: first `per_fold` passing candidates per fold)
        metadata/domains_rejected.tsv   (every failed candidate and why)
Checks, in order (first failure is recorded):
  1. X-ray only (RCSB exptl.method)                         -- PISCES-style quality filter
  2. one chain in the domain file
  3. only standard amino acids (MSE selenomethionine counted as MET)
  4. every residue has a Cα atom
  5. network filters at the main contact cutoff (Faisal et al. 2017; Newaz et al. 2020):
     >= min_nodes nodes, one connected component, diameter >= min_diameter.
     Applied here, before the per-fold count, so failures are replaced by spares
     and every fold keeps per_fold domains (GRAFENE's >= 30 rule).
Chain breaks (missing loops) are allowed, as in GRAFENE (Faisal et al. 2017); badly
broken structures are caught later by the network filters (connected, diameter >= 6).
The largest consecutive Cα gap is recorded per domain (column max_ca_gap) for reporting.
"""
import csv
from pathlib import Path

import numpy as np
import yaml

from psn import contact_edges, network_stats, passes_filters, residues_of
from Bio.PDB import PDBParser
from Bio.PDB.Polypeptide import is_aa

full_cfg = yaml.safe_load(open("config/config.yaml"))
cfg, net = full_cfg["dataset"], full_cfg["network"]
PER_FOLD = cfg["per_fold"]
DOMAINS = Path("data/raw/cath/domains")
parser = PDBParser(QUIET=True)

with open("metadata/pdb_methods.tsv") as f:
    method = {r["pdb_id"]: r["method"] for r in csv.DictReader(f, delimiter="\t")}
with open("metadata/domain_candidates.tsv") as f:
    cands = list(csv.DictReader(f, delimiter="\t"))


def check(domain):
    """Return (reason, max_ca_gap): reason is None if the domain passes."""
    m = method.get(domain[:4].upper(), "NOT_FOUND")
    if m != "X-RAY DIFFRACTION":
        return f"method: {m}", ""
    model = next(iter(parser.get_structure(domain, DOMAINS / f"{domain}.pdb")))
    chains = list(model)
    if len(chains) != 1:
        return f"{len(chains)} chains", ""
    residues, bad = [], set()
    for r in chains[0]:
        het = r.id[0]
        if het == "W":
            continue                                   # water
        if het.startswith("H_"):                       # HETATM record
            if r.get_resname() == "MSE":
                residues.append(r)                     # selenomethionine, counted as MET
            elif is_aa(r, standard=False):
                bad.add(r.get_resname())               # modified amino acid in the chain
            # anything else is a ligand or ion: not part of the network, ignored
        elif is_aa(r, standard=True):
            residues.append(r)
        else:
            bad.add(r.get_resname())                   # e.g. UNK
    bad = sorted(bad)
    if bad:
        return "non-standard residues: " + ",".join(bad), ""
    if any("CA" not in r for r in residues):
        return "residue without Cα", ""
    ca = np.array([r["CA"].coord for r in residues])
    gaps = np.linalg.norm(np.diff(ca, axis=0), axis=1)
    ca2, pos, _ = residues_of(domain)                   # same residue rules as the networks
    edges = contact_edges(ca2, net["cutoff"])
    connected, diameter = network_stats(len(pos), edges)
    if not passes_filters(len(pos), connected, diameter, net["min_nodes"], net["min_diameter"]):
        why = ("< %d nodes" % net["min_nodes"] if len(pos) < net["min_nodes"]
               else "disconnected" if not connected else f"diameter {diameter}")
        return f"network at {net['cutoff']} Å: {why}", ""
    return None, f"{gaps.max():.1f}" if len(gaps) else ""


final, rejected, short = [], [], []
folds = {}
for c in cands:
    folds.setdefault(c["fold"], []).append(c)
for fold, members in folds.items():
    members.sort(key=lambda c: int(c["rank"]))
    taken = 0
    for c in members:
        if taken == PER_FOLD:
            break                         # remaining candidates are not needed
        reason, gap = check(c["domain"])
        if reason:
            rejected.append({**c, "reason": reason})
        else:
            final.append({**c, "max_ca_gap": gap})
            taken += 1
    if taken < PER_FOLD:
        short.append((fold, taken))

cols = list(cands[0].keys())
with open("metadata/domains.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, cols + ["max_ca_gap"], delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(final)
with open("metadata/domains_rejected.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, cols + ["reason"], delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rejected)

print(f"{len(final)} domains in metadata/domains.tsv ({len(folds)} folds, target {PER_FOLD} per fold)")
n_gap = sum(1 for d in final if d["max_ca_gap"] and float(d["max_ca_gap"]) > 4.2)
print(f"  {n_gap} of them have at least one chain break (Cα gap > 4.2 Å; allowed, as in GRAFENE)")
print(f"{len(rejected)} candidates rejected (metadata/domains_rejected.tsv):")
reasons = {}
for r in rejected:
    key = r["reason"].split(":")[0]
    reasons[key] = reasons.get(key, 0) + 1
for k, n in sorted(reasons.items(), key=lambda x: -x[1]):
    print(f"  {k}: {n}")
if short:
    print(f"\nWARNING: {len(short)} folds have fewer than {PER_FOLD} passing domains:")
    for fold, n in short:
        print(f"  {fold}: {n}")
else:
    print(f"\nAll folds reached {PER_FOLD} domains.")
