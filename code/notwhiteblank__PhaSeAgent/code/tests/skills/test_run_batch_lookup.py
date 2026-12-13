import argparse
import importlib.util
import json
import sys
import types
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[2]
SPEC = importlib.util.spec_from_file_location("run_batch", ROOT / "skills/phase-separation-predict/scripts/run_batch.py")
run_batch = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(run_batch)


class RunBatchLookupTest(unittest.TestCase):
    def setUp(self):
        self.temp = TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.records = {"P1": {"accession": "P1", "sequence": "ACD", "human_eligible": False},
                        "P2": {"accession": "P2", "sequence": "EFG", "human_eligible": False}}
        self.rows = [
            {"accession": "P1", "sequence": "ACD", "source": "archive",
             "scores": {"SaPS-8fea": 0.1, "PdPS-8fea": 0.2, "SaPS-10fea": 0.3, "PdPS-10fea": 0.4}},
            {"accession": "P2", "sequence": "EFG", "source": "archive",
             "scores": {"SaPS-8fea": 0.5, "PdPS-8fea": 0.6, "SaPS-10fea": 0.7, "PdPS-10fea": 0.8}},
        ]
        self.fake = types.SimpleNamespace(lookup_many=lambda *a, **k: self.rows)
        self.saved = sys.modules.get("phasepred_lookup")

    def tearDown(self):
        if self.saved is None:
            sys.modules.pop("phasepred_lookup", None)
        else:
            sys.modules["phasepred_lookup"] = self.saved
        self.temp.cleanup()

    def test_sequence_mismatch_is_not_reused(self):
        sys.modules["phasepred_lookup"] = self.fake
        self.rows[1]["sequence"] = "XXX"
        covered, info = run_batch.lookup_archive(self.records, ["SaPS", "PdPS"], self.root, self.root / "cache")
        self.assertEqual(set(covered), {"P1"})
        self.assertEqual(info["sequence_mismatch"], ["P2"])
        self.assertEqual(info["local"], 1)

    def test_all_modes_required(self):
        sys.modules["phasepred_lookup"] = self.fake
        for row in self.rows:
            row["scores"].pop("PdPS-8fea")
        covered, info = run_batch.lookup_archive(self.records, ["SaPS", "PdPS"], self.root, self.root / "cache")
        self.assertEqual(covered, {})


    def test_mixed_lookup_and_local_scores(self):
        sys.modules["phasepred_lookup"] = types.SimpleNamespace(
            lookup_many=lambda *a, **k: [self.rows[0]])
        source = self.root / "source"; source.mkdir()
        models = self.root / "models"; models.mkdir()
        resource = self.root / "resources.json"
        resource.write_text(json.dumps({"phasepred": {"source_root": str(source), "runtime_id": "t",
                                                       "models_dir": str(models), "web_archive": str(self.root)}}))
        fasta = self.root / "input.fasta"
        fasta.write_text(">P1\nACD\n>P2\nEFG\n")
        args = argparse.Namespace(resources=resource, fasta=fasta, human_reference=None, modes="SaPS,PdPS",
                                  out=self.root / "out", cache=self.root / "cache", lookup=True,
                                  lookup_web=False)

        def compute(config, component, payload, directory):
            if component == "score":
                return [{"UniprotEntry": r["accession"], "mode": mode, "score": 0.9,
                         "status": "completed", "missing_features": [], "stale": False}
                        for r in payload["records"] for mode in ("SaPS", "PdPS")]
            return {r["accession"]: {c: 0.0 for c in run_batch.COMPONENTS[component]}
                    for r in payload["records"]}

        with patch.object(run_batch, "child", compute):
            self.assertEqual(run_batch.execute(args), "completed")
        status = json.loads((args.out / "status.json").read_text())
        self.assertEqual(status["lookup"]["reused"], 1)
        self.assertEqual(status["lookup"]["local"], 1)
        text = (args.out / "scores.tsv").read_text()
        self.assertIn("P1\tSaPS\t0.1", text)
        self.assertIn("P2\tSaPS\t0.9", text)

    def test_all_covered_execute_skips_local_models(self):
        sys.modules["phasepred_lookup"] = self.fake
        source = self.root / "source"; source.mkdir()
        models = self.root / "models"; models.mkdir()
        resource = self.root / "resources.json"
        resource.write_text(json.dumps({"phasepred": {"source_root": str(source), "runtime_id": "t",
                                                       "models_dir": str(models), "web_archive": str(self.root)}}))
        fasta = self.root / "input.fasta"
        fasta.write_text(">P1\nACD\n>P2\nEFG\n")
        args = argparse.Namespace(resources=resource, fasta=fasta, human_reference=None, modes="SaPS,PdPS",
                                  out=self.root / "out", cache=self.root / "cache", lookup=True,
                                  lookup_web=False)
        with patch.object(run_batch, "child") as child:
            self.assertEqual(run_batch.execute(args), "completed")
            child.assert_not_called()
        status = json.loads((args.out / "status.json").read_text())
        self.assertEqual(status["lookup"]["reused"], 2)
        rows = (args.out / "scores.tsv").read_text().splitlines()
        self.assertEqual(len(rows), 5)
        self.assertIn("archive-lookup", rows[1])


if __name__ == "__main__":
    unittest.main()
