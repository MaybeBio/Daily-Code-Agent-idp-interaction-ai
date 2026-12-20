"""Loading the serialized IDR dataset and turning it into training tensors."""
import os

import numpy as np
import pandas as pd
import torch
from torch.utils.data import DataLoader, Dataset

from ..constants import AA21, COL_CONSERVATION, COL_ONEHOT, COL_PHI, COL_PHYS, COL_PSI, COL_RSA, COL_SS

NO_STRUCTURE = 8          # index of '-' in the SS9 one-hot
IGNORE = -100


class IDRData:
    """All arrays of the dataset, already split into inputs, labels and masks.

    Accepts either the .npz written by preprocessing/build_numpy_dataset.py or the raw
    (N, L, 41) features .npy; masks are rebuilt from the columns in the second case.
    """

    def __init__(self, path, index_path=None):
        if path.endswith(".npz"):
            d = np.load(path, allow_pickle=False)
            feats = d["features"].astype(np.float32)
            ids = d["ids"].astype(str) if "ids" in d else None
        else:
            feats, ids = np.load(path).astype(np.float32), None

        if feats.shape[-1] == 40:            # file saved without the empty column 28
            feats = np.insert(feats, 28, 0.0, axis=2)
        self.features = feats
        self.onehot = np.ascontiguousarray(feats[:, :, COL_ONEHOT])
        self.phys = np.ascontiguousarray(feats[:, :, COL_PHYS])
        self.mask = self.onehot.sum(-1) > 0
        ss9 = feats[:, :, COL_SS].argmax(-1)
        self.struct = self.mask & (ss9 != NO_STRUCTURE)
        # undefined angles are stored as exactly 0 for both phi and psi
        self.angle = self.struct & ~((feats[:, :, COL_PHI] == 0) & (feats[:, :, COL_PSI] == 0))
        self.ss8 = np.where(self.struct, ss9, IGNORE).astype(np.int64)
        self.rsa = feats[:, :, COL_RSA].astype(np.float32)
        self.phi = (feats[:, :, COL_PHI] * 180.0).astype(np.float32)
        self.psi = (feats[:, :, COL_PSI] * 180.0).astype(np.float32)
        self.lengths = self.mask.sum(1)
        self.n, self.max_len = self.mask.shape

        self.index = None
        if index_path and os.path.exists(index_path):
            self.index = pd.read_csv(index_path, sep="\t", dtype=str)
            if len(self.index) != self.n:
                raise ValueError(f"index has {len(self.index)} rows for {self.n} samples")
            self.ids = self.index["sample_id"].to_numpy()
        else:
            self.ids = ids if ids is not None else np.array([f"sample_{i}" for i in range(self.n)])

        if np.abs(feats[:, :, COL_CONSERVATION]).max() > 0:
            print("note: column 28 is not empty; it is ignored by the models")

    @property
    def accessions(self):
        if self.index is None:
            raise ValueError("the index TSV is needed for accession-level grouping")
        return self.index["uniprot_acc"].to_numpy()

    @property
    def regions(self):
        return self.index["primary_id"].to_numpy() if self.index is not None else self.ids

    def sequences(self):
        return ["".join(AA21[a] for a in self.onehot[i, :self.lengths[i]].argmax(-1)) for i in range(self.n)]

    def summary(self):
        return dict(samples=int(self.n), residues=int(self.mask.sum()),
                    struct_residues=int(self.struct.sum()), angle_residues=int(self.angle.sum()))


def input_features(data, kind, embeddings=None):
    """Per-residue input matrix for one feature setting.

    kind: prott5 | onehot | phys | onehot_phys | prott5_onehot | prott5_phys | prott5_onehot_phys
    """
    parts = []
    if "prott5" in kind:
        if embeddings is None:
            raise ValueError(f"feature set '{kind}' needs the ProtT5 embedding file")
        parts.append(embeddings)
    if "onehot" in kind:
        parts.append(data.onehot)
    if "phys" in kind:
        parts.append(data.phys)
    if not parts:
        raise ValueError(f"unknown feature set: {kind}")
    x = parts[0] if len(parts) == 1 else np.concatenate([p.astype(np.float32) for p in parts], -1)
    return x


class SeqDataset(Dataset):
    def __init__(self, data, x, idx):
        self.d, self.x, self.idx = data, x, np.asarray(idx)

    def __len__(self):
        return len(self.idx)

    def __getitem__(self, k):
        i, d = self.idx[k], self.d
        phi, psi = np.deg2rad(d.phi[i]), np.deg2rad(d.psi[i])
        return dict(i=i, x=np.asarray(self.x[i], dtype=np.float32), mask=d.mask[i], struct=d.struct[i],
                    angle=d.angle[i], ss8=d.ss8[i], rsa=d.rsa[i],
                    phi=np.stack([np.sin(phi), np.cos(phi)], -1).astype(np.float32),
                    psi=np.stack([np.sin(psi), np.cos(psi)], -1).astype(np.float32))


def collate(batch):
    # cut the batch to its longest sample; the rest is padding anyway
    lmax = max(int(b["mask"].sum()) for b in batch)
    out = {"i": torch.tensor([b["i"] for b in batch])}
    for k in batch[0]:
        if k != "i":
            out[k] = torch.as_tensor(np.stack([b[k][:lmax] for b in batch]))
    return out


def make_loader(data, x, idx, batch_size=64, shuffle=False, num_workers=0, seed=None):
    g = None
    if seed is not None:
        g = torch.Generator()
        g.manual_seed(seed)
    return DataLoader(SeqDataset(data, x, idx), batch_size=batch_size, shuffle=shuffle, collate_fn=collate,
                      num_workers=num_workers, pin_memory=torch.cuda.is_available(), generator=g)
