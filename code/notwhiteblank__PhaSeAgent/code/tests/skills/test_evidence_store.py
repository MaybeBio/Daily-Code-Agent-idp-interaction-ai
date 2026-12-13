import json
import subprocess
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "skills/disease-llps-discovery/scripts/evidence_store.py"
HEADER = "gene\tcategory\tsource\tquery\thit\tstatus\tevidence\n"


class EvidenceStoreTest(unittest.TestCase):
    def setUp(self):
        self.temp = TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.store = self.root / "evidence_store.tsv"

    def tearDown(self):
        self.temp.cleanup()

    def test_merge_updates_same_key(self):
        first = self.root / "batch1.tsv"
        first.write_text(HEADER + "FTL\tB\tPubMed\tFTL LLPS\treview\tverified\tevidence 1\n")
        run = subprocess.run([sys.executable, str(SCRIPT), "--store", str(self.store), "--add", str(first)],
                             text=True, capture_output=True)
        self.assertEqual(run.returncode, 0, run.stderr)
        second = self.root / "batch2.tsv"
        second.write_text(HEADER + "FTL\tB\tPubMed\tFTL LLPS\treview\tuncertain\tevidence 2\n")
        run = subprocess.run([sys.executable, str(SCRIPT), "--store", str(self.store), "--add", str(second)],
                             text=True, capture_output=True)
        self.assertEqual(run.returncode, 0, run.stderr)
        lines = self.store.read_text().splitlines()
        self.assertEqual(len(lines), 2)
        self.assertIn("uncertain", lines[1])
        self.assertIn("evidence 2", lines[1])

    def test_missing_columns_rejected(self):
        bad = self.root / "bad.tsv"
        bad.write_text("gene\tstatus\nFTL\tverified\n")
        run = subprocess.run([sys.executable, str(SCRIPT), "--store", str(self.store), "--add", str(bad)],
                             text=True, capture_output=True)
        self.assertNotEqual(run.returncode, 0)
        self.assertIn("missing columns", run.stderr)


if __name__ == "__main__":
    unittest.main()
