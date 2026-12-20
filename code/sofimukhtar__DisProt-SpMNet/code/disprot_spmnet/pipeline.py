"""Glue used by the command-line scripts: data, features and split for one run."""
import os

import numpy as np

from .config import resolve
from .data.dataset import IDRData, input_features
from .data.splits import load_split

_EMB_CACHE = {}


def load_data(cfg):
    return IDRData(resolve(cfg["data"]["dataset"]), resolve(cfg["data"]["index"]))


def load_embeddings(cfg):
    path = resolve(cfg["data"]["embeddings"])
    if path not in _EMB_CACHE:
        if not os.path.exists(path):
            raise FileNotFoundError(f"{path} not found; run preprocessing/compute_embeddings.py first")
        _EMB_CACHE[path] = np.load(path)          # ~1 GB in float16, read once
    return _EMB_CACHE[path]


def features_for(cfg, spec, data):
    kind = spec.get("features", "prott5")
    emb = load_embeddings(cfg) if "prott5" in kind else None
    return input_features(data, kind, emb)


def load_protocol_split(cfg, data, protocol=None):
    protocol = protocol or cfg["split"]["protocol"]
    name = {"accession": "accession_split.json", "cluster": "cluster_split.json"}[protocol]
    path = os.path.join(resolve(cfg["data"]["splits_dir"]), name)
    if not os.path.exists(path):
        raise FileNotFoundError(f"{path} not found; run preprocessing/make_splits.py first")
    return load_split(path, data.ids)


def unit_map(cfg, data, protocol):
    """Sample index -> statistical unit (UniProt accession, or CD-HIT cluster)."""
    if protocol == "accession":
        return dict(enumerate(data.accessions))
    import json
    assign = json.load(open(os.path.join(resolve(cfg["data"]["splits_dir"]), "cluster_assignment.json")))
    return {i: assign[acc]["cluster"] for i, acc in enumerate(data.accessions)}


def run_dir(cfg, protocol, name):
    from .experiments import slug
    return os.path.join(resolve(cfg.get("output_dir", "results")), protocol, slug(name))
