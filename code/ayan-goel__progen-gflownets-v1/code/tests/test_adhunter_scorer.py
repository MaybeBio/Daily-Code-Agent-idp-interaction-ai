"""Synthetic CPU checks only: never load a pretrained checkpoint or run ESM."""

import ast
import json
from pathlib import Path

import numpy as np
import pytest
import torch
from torch import nn

from stability_gfn.activation.adhunter_model import AdhunterHead
from stability_gfn.activation.adhunter_scorer import (
    AdhunterScorer,
    ensemble_moments,
    validate_sequences,
)
from stability_gfn.activation.assets import sha256

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(autouse=True)
def bounded_cpu_threads():
    previous = torch.get_num_threads()
    torch.set_num_threads(1)
    yield
    torch.set_num_threads(previous)


@pytest.mark.parametrize("sequence", ["A" * 52, "A" * 54, "X" * 53, "a" * 53])
def test_native_support_is_required(sequence):
    with pytest.raises(ValueError):
        validate_sequences([sequence])


def test_single_string_is_not_a_batch():
    with pytest.raises(TypeError):
        validate_sequences("A" * 53)


class ConstantHead(nn.Module):
    def __init__(self, value):
        super().__init__()
        self.value = value

    def forward(self, embeddings):
        return torch.full((len(embeddings), 1), float(self.value))


def test_ensemble_uses_population_variance_and_preserves_singletons():
    means, variances = ensemble_moments(
        [ConstantHead(index) for index in range(20)], torch.zeros(1, 53, 8)
    )
    assert means.shape == variances.shape == (1,)
    np.testing.assert_allclose(means, [9.5])
    np.testing.assert_allclose(variances, [33.25])


class FakeEsm(nn.Module):
    def forward(self, tokens, repr_layers, return_contacts):
        assert repr_layers == [33]
        assert return_contacts is False
        return {"representations": {33: tokens[:, :, None].expand(-1, -1, 1280)}}


class EndpointHead(nn.Module):
    def forward(self, embeddings):
        assert embeddings.shape[1:] == (53, 1280)
        return embeddings[:, 0, :1] + embeddings[:, -1, :1]


def test_embeddings_exclude_bos_eos_and_batching_preserves_rows():
    scorer = object.__new__(AdhunterScorer)
    scorer.device = torch.device("cpu")
    scorer.batch_size = 2
    scorer.embedding_model = FakeEsm()
    scorer.models = [EndpointHead() for _ in range(20)]
    scorer.provenance = {}

    def converter(labelled):
        # Huge boundary sentinels would expose accidental inclusion in the head.
        tokens = torch.arange(55).repeat(len(labelled), 1).float()
        tokens[:, 0] = 1000
        tokens[:, -1] = 2000
        return None, None, tokens

    scorer.batch_converter = converter
    means, variances = scorer.predict_with_uncertainty(["A" * 53] * 3)
    np.testing.assert_allclose(means, [54, 54, 54])
    np.testing.assert_allclose(variances, [0, 0, 0])
    assert scorer.predict([]).shape == (0,)


def _upstream_classes():
    """Execute only two inspected class definitions with random initialization.

    This avoids upstream Lightning imports, network side effects and checkpoints.
    The optional source assets are fetched by setup; tests never download them.
    """
    manifest = json.loads((ROOT / "configs/adhunter-assets.json").read_text())
    entries = {entry["path"]: entry for entry in manifest["files"]}
    namespace = {
        "torch": torch, "nn": nn, "HIDDEN_SIZE": 8, "KERNEL_SIZE": 3,
        "DILATION": 2, "NUM_RES_BLOCKS": 1, "SEQ_LEN": 53,
        "AMINO_ACIDS": "ACDEFGHIKLMNPQRSTVWY",
    }
    for filename, class_name in (("models.py", "ResBlock"), ("adhunter.py", "ADhunter")):
        relative = f"upstream/01-scripts/{filename}"
        path = ROOT / "data/adhunter-v1" / relative
        if not path.exists():
            pytest.skip("Run setup_adhunter.sh to install pinned upstream source fixtures")
        assert sha256(path) == entries[relative]["sha256"]
        tree = ast.parse(path.read_text())
        node = next(item for item in tree.body if isinstance(item, ast.ClassDef) and item.name == class_name)
        module = ast.Module(body=[node], type_ignores=[])
        exec(compile(module, str(path), "exec"), namespace)
    return namespace["ADhunter"]


@pytest.mark.parametrize("kernel,dilation,blocks", [(3, 3, 0), (4, 5, 2), (10, 4, 3)])
def test_forward_matches_pinned_upstream_with_random_weights(kernel, dilation, blocks):
    original_class = _upstream_classes()
    original = original_class(
        encoding="esm", embedding_size=8, hidden_size=8, kernel_size=kernel,
        dilation=dilation, num_res_blocks=blocks, seq_len=53,
    ).eval()
    adapted = AdhunterHead(
        embedding_size=8, hidden_size=8, kernel_size=kernel,
        dilation=dilation, num_res_blocks=blocks,
    ).eval()
    adapted.model.load_state_dict(original.state_dict(), strict=True)
    embeddings = torch.randn(3, 53, 8)
    with torch.inference_mode():
        torch.testing.assert_close(adapted(embeddings), original(embeddings), rtol=0, atol=0)
    assert all(key.startswith("model.") for key in adapted.state_dict())
