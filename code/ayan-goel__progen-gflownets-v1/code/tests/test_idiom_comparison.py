"""Verify the IDiom prior, trainable copies, reward and final panel on tiny CPU fixtures."""

import copy
import json
import tempfile
import unittest
from pathlib import Path

import torch
from test_activation_generation import prompts
from test_activation_retention_training import (
    SyntheticPaddle,
    synthetic_disorder,
    synthetic_target,
)

from stability_gfn.activation.assets import ROOT
from stability_gfn.activation.generation_cli import _read_frozen_inputs
from stability_gfn.activation.generation_experiment import fit_and_generate
from stability_gfn.activation.policy import make_head, sample_batch, trajectory_terms
from stability_gfn.artifacts import file_hash, write_json
from stability_gfn.idr.idiom_backbone import FrozenIDiom, LastBlockIDiom
from stability_gfn.vendor.idiom.config import ModelConfig
from stability_gfn.vendor.idiom.transformer import IDiomTransformer


class ComparisonTests(unittest.TestCase):
    def setUp(self):
        self.config = json.loads((ROOT / "configs/idiom-comparison.json").read_text())
        self.config.update(
            steps=1,
            bank_samples_per_prompt=2,
            evaluation_samples_per_prompt=2,
            hidden_size=8,
            batch_size=8,
        )
        with torch.random.fork_rng():
            torch.manual_seed(14)
            model = IDiomTransformer(ModelConfig(n_layers=2, n_heads=2, d_model=16))
        self.reference = FrozenIDiom(model.requires_grad_(False).eval())

    def test_adapted_path_and_immutable_prior_match_native_forward(self):
        reference = self.reference
        policy = LastBlockIDiom(reference)
        head = make_head(reference, 2, self.config, 61)
        with torch.no_grad():
            policy.last_block.ffn.w_down.weight.mul_(3)
        rows = sample_batch(
            policy,
            head,
            prompts(),
            [0, 1],
            self.config,
            torch.Generator().manual_seed(98),
            arm="gfn",
            replicate="test",
            batch_id="sample",
        )
        seqs = [row["sequence"][:-1] for row in rows]
        features, logits = policy.forward(seqs)
        q, _, _ = trajectory_terms(features, logits, head, rows, self.config, 2)
        torch.testing.assert_close(q, torch.tensor([r["log_policy"] for r in rows]))
        native = reference.model(reference.encode(seqs))[:, 19:, :20].log_softmax(-1)
        labels = torch.tensor([reference.residue_ids(r["tail"]) for r in rows])
        expected = native.gather(-1, labels.unsqueeze(-1)).squeeze(-1).sum(-1)
        torch.testing.assert_close(
            expected, torch.tensor([r["log_prior"] for r in rows])
        )
        self.assertFalse(torch.allclose(q, expected))

    def test_train_and_freeze(self):
        panel = prompts()
        target = synthetic_target(panel)
        original = copy.deepcopy(self.reference.model.state_dict())
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            out = root / "fit"
            write_json(root / "target.json", target)
            self.config["target_sha256"] = file_hash(root / "target.json")
            sources = {
                f"source/{name}.py": ROOT / f"src/stability_gfn/activation/{name}.py"
                for name in ("generation_cli", "generation_evaluation")
            }
            fit_and_generate(
                self.config,
                out,
                self.reference,
                SyntheticPaddle(),
                synthetic_disorder,
                panel,
                panel,
                provenance={},
                sources=sources,
                frozen_target=target,
            )
            _, _, rows, _, _ = _read_frozen_inputs(out)
            self.assertEqual(
                file_hash(out / "calibration.json"), self.config["target_sha256"]
            )
            self.assertTrue(all(len(r["tail"]) == 53 for r in rows))
            for arm in ("gfn", "supervised"):
                saved = torch.load(
                    out / self.config["replicates"][0]["name"] / f"{arm}.pt",
                    weights_only=True,
                )
                self.assertTrue(
                    any(
                        not torch.equal(
                            t, self.reference.model.blocks[-1].state_dict()[k]
                        )
                        for k, t in saved["last_block"].items()
                    )
                )
            for k, t in self.reference.model.state_dict().items():
                self.assertTrue(torch.equal(t, original[k]))
