"""Accession-grouped and sequence-cluster-grouped train/validation/test splits."""
import json
import re
from collections import defaultdict

import numpy as np


def grouped_split(groups, fractions=(0.70, 0.15, 0.15), seed=42):
    """Split samples so that every group ends up in exactly one set.

    Groups are shuffled and assigned in turn until the training and validation sets hold
    their share of samples; the remaining groups form the test set.
    """
    groups = np.asarray(groups)
    n = len(groups)
    n_train = int(round(fractions[0] * n))
    n_val = int(round(fractions[1] * n))
    uniq = np.array(sorted(set(groups.tolist())))
    np.random.default_rng(seed).shuffle(uniq)
    members = defaultdict(list)
    for i, g in enumerate(groups):
        members[g].append(i)
    tr, va, te = [], [], []
    for g in uniq:
        if len(tr) < n_train:
            tr += members[g]
        elif len(va) < n_val:
            va += members[g]
        else:
            te += members[g]
    return np.array(sorted(tr)), np.array(sorted(va)), np.array(sorted(te))


def cluster_split(cluster_of, fractions=(0.70, 0.15, 0.15), seed=42):
    """Split whole clusters by count: {cluster id -> 'train' | 'val' | 'test'}."""
    clusters = np.array(sorted(set(cluster_of.values())))
    np.random.default_rng(seed).shuffle(clusters)
    n = len(clusters)
    n_train = int(round(fractions[0] * n))
    n_val = int(round(fractions[1] * n))
    names = {}
    for k, c in enumerate(clusters):
        names[c] = "train" if k < n_train else ("val" if k < n_train + n_val else "test")
    return names


def read_cdhit_clusters(path):
    """{sequence id -> cluster number} from a CD-HIT .clstr file."""
    cluster_of, current = {}, None
    for line in open(path):
        if line.startswith(">Cluster"):
            current = int(line.split()[1])
        else:
            m = re.search(r">(.+?)\.\.\.", line)
            if m:
                cluster_of[m.group(1).split("|")[0]] = current
    return cluster_of


def cdhit_representatives(path):
    reps, current = {}, None
    for line in open(path):
        if line.startswith(">Cluster"):
            current = int(line.split()[1])
        elif line.rstrip().endswith("*"):
            reps[current] = re.search(r">(.+?)\.\.\.", line).group(1).split("|")[0]
    return reps


def save_split(path, ids, tr, va, te, **extra):
    ids = np.asarray(ids)
    out = {"train": ids[tr].tolist(), "val": ids[va].tolist(), "test": ids[te].tolist()}
    out.update(extra)
    with open(path, "w") as f:
        json.dump(out, f, indent=1)


def load_split(path, ids):
    s = json.load(open(path))
    pos = {sid: i for i, sid in enumerate(ids)}
    return tuple(np.array(sorted(pos[x] for x in s[k])) for k in ("train", "val", "test"))
