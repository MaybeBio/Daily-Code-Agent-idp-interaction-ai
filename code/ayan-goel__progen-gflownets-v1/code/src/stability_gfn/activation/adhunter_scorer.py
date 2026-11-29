"""Frozen native-length ADhunter ensemble for final user-run evaluation only."""

import argparse
import csv
from pathlib import Path

import numpy as np
import torch

from .adhunter_assets import DEFAULT_ASSETS, check_assets
from .adhunter_model import AdhunterHead
from .assets import project_path

AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWY")


def validate_sequences(sequences):
    """Require generated tails only: no prefixes, padding, cropping or repair."""
    if isinstance(sequences, str):
        raise TypeError("Pass a collection of 53-residue tails, not one string.")
    sequences = list(sequences)
    for sequence in sequences:
        if not isinstance(sequence, str) or len(sequence) != 53:
            raise ValueError("ADhunter requires exactly 53 residues per tail.")
        if set(sequence) - AMINO_ACIDS:
            raise ValueError("ADhunter tails must use canonical uppercase amino acids.")
    return sequences


def ensemble_moments(models, embeddings):
    """Match upstream NumPy mean/variance; variance uses ddof=0, not stderr."""
    predictions = [
        model(embeddings).detach().float().cpu().numpy().reshape(-1)
        for model in models
    ]
    stacked = np.stack(predictions, axis=0)
    if not np.isfinite(stacked).all():
        raise RuntimeError("ADhunter produced a nonfinite member prediction.")
    return stacked.mean(axis=0), stacked.var(axis=0, ddof=0)


class AdhunterScorer:
    """ESM2 layer-33 residue representations followed by all 20 fixed heads.

    Construction loads pretrained models and is for user-run commands only.
    Call ``check_assets`` for read-only setup. No model downloads are implicit.
    """

    def __init__(
        self, device="cpu", batch_size=16, assets=DEFAULT_ASSETS, data_root=None,
    ):
        if batch_size < 1:
            raise ValueError("ADhunter batch size must be positive.")
        self.provenance = check_assets(assets=assets, data_root=data_root)
        self.device = torch.device(device)
        if self.device.type not in {"cpu", "cuda"}:
            raise ValueError("ADhunter supports explicit cpu or cuda execution.")
        if self.device.type == "cuda" and not torch.cuda.is_available():
            raise RuntimeError("CUDA was requested but is unavailable; no silent fallback.")
        self.batch_size = batch_size
        self.assets = project_path(assets)
        root = Path(self.provenance["data_root"])

        # fair-esm's legacy loader relies on unsafe pickle defaults in older torch.
        # The hash-verified official checkpoint only needs argparse.Namespace in
        # addition to PyTorch's safe tensor globals. No weights_only=False fallback.
        import esm

        with torch.serialization.safe_globals([argparse.Namespace]):
            model_data = torch.load(
                root / "esm/esm2_t33_650M_UR50D.pt",
                map_location="cpu", weights_only=True,
            )
        regression_data = torch.load(
            root / "esm/esm2_t33_650M_UR50D-contact-regression.pt",
            map_location="cpu", weights_only=True,
        )
        self.embedding_model, alphabet = esm.pretrained.load_model_and_alphabet_core(
            "esm2_t33_650M_UR50D", model_data, regression_data
        )
        self.embedding_model.eval().requires_grad_(False).to(self.device)
        self.batch_converter = alphabet.get_batch_converter()
        del model_data, regression_data

        self.models = []
        parameter_file = root / "upstream/03-run/ADhunter_ensemble_params_n20.csv"
        with parameter_file.open() as handle:
            parameter_rows = list(csv.DictReader(handle))
        if len(parameter_rows) != 20:
            raise ValueError("The published ADhunter ensemble must contain 20 heads.")
        for row in parameter_rows:
            parameters = {key: int(value) for key, value in row.items()}
            name = (
                f"ADhunter_h{parameters['hidden_size']}"
                f"_k{parameters['kernel_size']}_d{parameters['dilation']}"
                f"_r{parameters['num_res_blocks']}_b{parameters['batch_size']}"
                "_harmonized.pt"
            )
            # batch_size in the CSV records training, not an architectural input.
            parameters.pop("batch_size")
            model = AdhunterHead(**parameters)
            state = torch.load(
                root / "upstream/03-run/models" / name,
                map_location="cpu", weights_only=True,
            )
            model.load_state_dict(state, strict=True)
            self.models.append(model.eval().requires_grad_(False).to(self.device))
        self.provenance.update({
            "device": str(self.device),
            "batch_size": batch_size,
            "precision": "float32; no autocast or TF32",
            "representation": "layer 33; residue tokens 1:54; exclude BOS/EOS",
            "score": "arithmetic mean of 20 harmonized quantitative predictions",
            "uncertainty": "population variance across the same 20 heads",
            "real_model_executed": False,
        })

    @torch.inference_mode()
    def predict_with_uncertainty(self, sequences):
        """Return arrays of mean activity scores and ensemble disagreements."""
        sequences = validate_sequences(sequences)
        if not sequences:
            return np.empty(0, dtype=np.float32), np.empty(0, dtype=np.float32)
        means = []
        variances = []
        # Keep inference precision explicit even if a previous caller enabled TF32.
        previous_matmul = torch.backends.cuda.matmul.allow_tf32
        previous_cudnn = torch.backends.cudnn.allow_tf32
        try:
            torch.backends.cuda.matmul.allow_tf32 = False
            torch.backends.cudnn.allow_tf32 = False
            for start in range(0, len(sequences), self.batch_size):
                batch = sequences[start:start + self.batch_size]
                labelled = [(str(start + offset), sequence) for offset, sequence in enumerate(batch)]
                _, _, tokens = self.batch_converter(labelled)
                outputs = self.embedding_model(
                    tokens.to(self.device), repr_layers=[33], return_contacts=False
                )
                embeddings = outputs["representations"][33][:, 1:54].float()
                if embeddings.shape != (len(batch), 53, 1280):
                    raise RuntimeError("Unexpected ADhunter residue embedding shape.")
                mean, variance = ensemble_moments(self.models, embeddings)
                means.append(mean)
                variances.append(variance)
            self.provenance["real_model_executed"] = True
        finally:
            torch.backends.cuda.matmul.allow_tf32 = previous_matmul
            torch.backends.cudnn.allow_tf32 = previous_cudnn
        return np.concatenate(means), np.concatenate(variances)

    def predict(self, sequences):
        """Return one numeric activity prediction per canonical 53-residue tail."""
        return self.predict_with_uncertainty(sequences)[0]
