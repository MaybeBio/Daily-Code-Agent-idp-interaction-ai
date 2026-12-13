"""Functional offline probe for llps-motif: PhaSeMotif classification, guided-backprop attribution, and UMAP clustering."""

import json
import math
import os
from pathlib import Path
import sys
import tempfile

os.environ.setdefault("MPLBACKEND", "Agg")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import numpy as np
import torch
import PhaseMotif as pm

assert sys.version_info[:2] == (3, 8), f"Expected Python 3.8, got {sys.version}"
torch.set_num_threads(1)

pkg_root = Path(pm.__file__).resolve().parent
for rel in ("model_save/8.pth", "model_save/umap_model.joblib", "dicts/amino2Vector_dict.pkl"):
    asset = pkg_root / rel
    assert asset.is_file(), f"Missing PhaseMotif asset: {asset}"

sequence = (
    "HNSNRQLERSGRFGGNPGGFGNQGGFGNSRGGGAGLGNNQGSNMGGGMNFGAFSINPAMMAAAQAALQSSWGMMGML"
    "ASQQNQSGPSGNNQNQGNMQREPNQAFGSGNNSYSGSNSGAAIGWGSASNAGSGSGFNGGFGSSMDSKSSGWGM"
)

with tempfile.TemporaryDirectory(prefix="phaseagent-phasemotif-") as directory:
    os.environ["MPLCONFIGDIR"] = str(Path(directory) / "mpl")
    previous = Path.cwd()
    try:
        os.chdir(directory)
        pred = pm.predict_main([sequence], ["author-readme-example"])
        assert len(pred) == 1
        score = float(pred.iloc[0]["Predict Score"])
        assert math.isfinite(score) and 0.0 <= score <= 1.0
        assert score > 0.5, f"Author example did not pass attribution gate: {score}"

        attribution = pm.analyse_main([sequence], ["author-readme-example"], paint=True)
        row = attribution.iloc[0]
        for col in ("Density", "Times"):
            vals = np.asarray(row[col], dtype=float)
            assert vals.shape == (len(sequence),) and np.isfinite(vals).all()
            assert float(vals.min()) >= 0.0 and float(vals.max()) <= 1.0
        assert row["Choose_result"] and all(0 <= int(i) < len(sequence) for i in row["Choose_result"])
        assert len(row["Key Region"]) == len(row["Cluster_label"]) > 0
        print(
            "llps-motif probe OK "
            + json.dumps(
                {
                    "score": round(score, 4),
                    "length": len(sequence),
                    "motifs": list(row["Key Region"]),
                    "clusters": [str(x) for x in row["Cluster_label"]],
                }
            )
        )
    finally:
        os.chdir(previous)
