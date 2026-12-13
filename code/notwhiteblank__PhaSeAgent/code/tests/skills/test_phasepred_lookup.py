import importlib.util
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[2]
SPEC = importlib.util.spec_from_file_location(
    "phasepred_lookup", ROOT / "skills/phase-separation-predict/scripts/phasepred_lookup.py"
)
lookup = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(lookup)


class LookupTest(unittest.TestCase):
    def setUp(self):
        self.temp = TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.archive = self.root / "phasepred_web"
        self.archive.mkdir()
        (self.archive / "human_reviewed.json").write_text(
            "{\n"
            '    "P12345": {\n'
            '        "Entry name": "TEST_HUMAN",\n'
            '        "PhaSePred": {"SaPS-8fea": 0.1, "PdPS-8fea": 0.2, '
            '"SaPS-10fea": 0.3, "PdPS-10fea": 0.4, "SaPS-8fea_rnk": 0.5}\n'
            "    },\n"
            '    "Q99999": {\n'
            '        "Entry name": "OTHER_HUMAN",\n'
            '        "PhaSePred": {"SaPS-8fea": 0.6, "PdPS-8fea": 0.7, '
            '"SaPS-10fea": 0.8, "PdPS-10fea": 0.9, "SaPS-8fea_rnk": 0.1}\n'
            "    }\n"
            "}\n"
        )

    def tearDown(self):
        self.temp.cleanup()

    def test_archive_hit_and_missing(self):
        results = lookup.lookup_many(
            ["P12345", "MISSING"], self.archive, "human", self.root / "cache", allow_web=False
        )
        self.assertEqual(results[0]["source"], "archive-2022-02-11")
        self.assertEqual(results[0]["scores"]["SaPS-8fea"], 0.1)
        self.assertEqual(results[0]["rnk"]["SaPS-8fea_rnk"], 0.5)
        self.assertEqual(results[1]["source"], "not_found")
        self.assertEqual(results[1]["scores"], {})

    def test_index_reuse(self):
        first = lookup.load_index(self.archive, "human", self.root / "cache")
        second = lookup.load_index(self.archive, "human", self.root / "cache")
        self.assertEqual(first, second)
        self.assertIn("P12345", second)

    def test_fasta_sequences(self):
        fasta = self.root / "input.fasta"
        fasta.write_text(">sp|P12345|TEST\nACD\n>Q99999\nEFG\n")
        self.assertEqual(lookup._fasta(fasta), {"P12345": "ACD", "Q99999": "EFG"})


if __name__ == "__main__":
    unittest.main()
