"""Shared helpers for building protein structure networks (PSNs).

Used by finalize_domains.py (network filter at the main cutoff) and
build_networks.py (networks at every cutoff), so both use identical rules.
"""
from pathlib import Path

import networkx as nx
import numpy as np
from Bio.PDB import PDBParser
from Bio.PDB.Polypeptide import is_aa

DOMAINS = Path("data/raw/cath/domains")
_parser = PDBParser(QUIET=True)


def residues_of(domain):
    """Cα coordinates and sequence positions of a domain's residues.

    Residues = standard amino acids + MSE (selenomethionine), with a Cα atom.
    Sequence position = PDB residue number, so missing loops keep their real
    sequence distance; an insertion code or a non-increasing number is moved to
    previous + 1 so positions are strictly increasing. Returns (coords, pos, n_adjusted).
    """
    chain = next(iter(next(iter(_parser.get_structure(domain, DOMAINS / f"{domain}.pdb")))))
    coords, pos, fixed = [], [], 0
    for r in chain:
        keep = (r.id[0] == " " and is_aa(r, standard=True)) or r.get_resname() == "MSE"
        if not keep or "CA" not in r:
            continue
        p = r.id[1]
        if r.id[2] != " " or (pos and p <= pos[-1]):
            p, fixed = pos[-1] + 1, fixed + 1
        coords.append(r["CA"].coord)
        pos.append(p)
    return np.array(coords, dtype=float), np.array(pos, dtype=int), fixed


def contact_edges(coords, cutoff):
    """(m x 2) node-index pairs i < j with Cα–Cα distance <= cutoff; (i, i+1) kept."""
    dist = np.linalg.norm(coords[:, None] - coords[None, :], axis=-1)
    i, j = np.where(np.triu(dist <= cutoff, k=1))
    return np.stack([i, j], axis=1).astype(np.int32)


def network_stats(n_nodes, edges):
    """(connected, diameter); diameter = -1 if the network is disconnected."""
    G = nx.Graph()
    G.add_nodes_from(range(n_nodes))
    G.add_edges_from(edges.tolist())
    connected = nx.is_connected(G)
    return connected, (nx.diameter(G) if connected else -1)


def passes_filters(n_nodes, connected, diameter, min_nodes, min_diameter):
    """GRAFENE / Newaz et al. 2020 network filters."""
    return n_nodes >= min_nodes and connected and diameter >= min_diameter
