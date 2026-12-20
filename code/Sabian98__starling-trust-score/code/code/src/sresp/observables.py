"""
Per-sample observables from distance maps (nm), with the BENDER-MT definitions (mpipi_temperature_hpc.geometry_per_frame
and graph_per_frame, bender_common.adjacency).

Asphericity needs the gyration tensor. Its eigenvalues are the nonzero eigenvalues of the Gram matrix
G = -1/2 J D^2 J divided by N (J the centring matrix), which is exact for maps of 3D coordinates; for maps that are not
exactly embeddable (generated maps) the top three eigenvalues are used, as in classical MDS, and `embed_residual`
reports the share of |eigenvalues| outside them.
"""
from __future__ import annotations

import warnings

import numpy as np

CONTACT_CUTOFF_NM = 0.8
CONTACT_MIN_SEP = 3
GEOMETRY = ('rg', 'ree', 'delta')
NETWORK = ('fragmentation_index', 'global_efficiency', 'avg_clustering', 'transitivity', 'degree_assortativity')


def geometry_from_maps(maps: np.ndarray) -> dict[str, np.ndarray]:
    n = maps.shape[1]
    J = np.eye(n) - 1.0 / n
    out = {k: np.empty(len(maps)) for k in GEOMETRY + ('embed_residual',)}
    for f, d in enumerate(maps):
        G = -0.5 * J @ (d * d) @ J
        ev = np.linalg.eigvalsh(G)
        top = np.clip(ev[-3:], 0.0, None) / n
        tr = top.sum()
        out['rg'][f] = np.sqrt(tr)
        out['delta'][f] = 1.5 * ((top - top.mean()) ** 2).sum() / (tr ** 2 + 1e-12)
        out['embed_residual'][f] = np.abs(ev[:-3]).sum() / np.abs(ev).sum()
    out['ree'] = maps[:, 0, n - 1].astype(np.float64)
    return out


def adjacency(maps: np.ndarray, cutoff: float = CONTACT_CUTOFF_NM, min_sep: int = CONTACT_MIN_SEP) -> np.ndarray:
    n = maps.shape[1]
    sep = np.abs(np.arange(n)[:, None] - np.arange(n)[None, :])
    return (maps < cutoff) & (sep >= min_sep)[None]


def network_from_maps(maps: np.ndarray) -> dict[str, np.ndarray]:
    import networkx as nx
    n = maps.shape[1]
    out = {m: np.full(len(maps), np.nan) for m in NETWORK}
    for f, a in enumerate(adjacency(maps)):
        G = nx.from_numpy_array(a.astype(int))
        out['fragmentation_index'][f] = len(max(nx.connected_components(G), key=len)) / n
        out['global_efficiency'][f] = nx.global_efficiency(G)
        out['avg_clustering'][f] = nx.average_clustering(G)
        out['transitivity'][f] = nx.transitivity(G)
        try:
            with warnings.catch_warnings():
                warnings.simplefilter('ignore')
                out['degree_assortativity'][f] = nx.degree_assortativity_coefficient(G)
        except Exception:
            pass
    return out
