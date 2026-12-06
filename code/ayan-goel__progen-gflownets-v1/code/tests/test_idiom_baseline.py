"""CPU fixtures for prompt placement, canonical path mass and EOS handling."""

import math
import unittest

import torch

from stability_gfn.activation.idiom_baseline import draw_batch
from stability_gfn.vendor.idiom.config import ModelConfig
from stability_gfn.vendor.idiom.tokenizer import Tokenizer
from stability_gfn.vendor.idiom.transformer import IDiomTransformer


class IDiomSamplingTest(unittest.TestCase):
    def test_cached_path_matches_teacher_forced_path(self):
        tok = Tokenizer()
        with torch.random.fork_rng():
            torch.manual_seed(591)
            model = IDiomTransformer(
                ModelConfig(n_layers=2, n_heads=2, d_model=16)
            ).eval()
        prefixes = ["ACDE", "RADA"]
        rows = draw_batch(model, prefixes, 7, False, torch.Generator().manual_seed(4))
        for prefix, row in zip(prefixes, rows):
            prompt = [
                tok.start_id,
                tok.fim_prefix_id,
                tok.fim_suffix_id,
                tok.fim_middle_id,
                *tok.encode(prefix),
            ]
            residues = tok.encode(row["tail"])
            self.assertEqual(len(residues), 7)
            logits = model(torch.tensor([prompt + residues[:-1]]))[
                0, len(prompt) - 1 :, :20
            ]
            expected = logits.log_softmax(-1)[torch.arange(7), residues].sum().item()
            self.assertAlmostEqual(row["log_prior"], expected, places=5)

    def test_stop_and_cap_in_one_batch(self):
        class Stub:
            cfg = ModelConfig(n_layers=1)

            def __call__(self, tokens, cache):
                logits = torch.full((*tokens.shape, 27), -1000.0)
                logits[0, :, 25] = 0.0
                logits[1, :, :2] = 0.0
                return logits

        rows = draw_batch(
            Stub(), ["AAA", "CCC"], 4, True, torch.Generator().manual_seed(5)
        )
        self.assertEqual(
            (rows[0]["termination"], rows[0]["tail"], rows[0]["log_prior"]),
            ("eos", "", 0.0),
        )
        self.assertEqual((rows[1]["termination"], len(rows[1]["tail"])), ("cap", 4))
        self.assertAlmostEqual(rows[1]["log_prior"], -4 * math.log(2), places=6)
