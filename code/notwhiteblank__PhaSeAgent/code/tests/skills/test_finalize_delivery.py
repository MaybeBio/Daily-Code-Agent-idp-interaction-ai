import json
import subprocess
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[2]


class FinalizeDeliveryTest(unittest.TestCase):
    def setUp(self):
        self.temp = TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.delivery = self.root / "delivery"
        self.delivery.mkdir()
        self.candidates = self.root / "candidates.tsv"
        self.candidates.write_text("candidate_id\tgene\nc1\tAAA\nc2\tBBB\n")
        (self.delivery / "report.md").write_text("result\n")
        (self.delivery / "table.tsv").write_text("gene\tvalue\nAAA\t1\n")

    def tearDown(self):
        self.temp.cleanup()

    def run_script(self):
        return subprocess.run(
            [sys.executable, str(ROOT / "skills/disease-llps-discovery/scripts/finalize_delivery.py"),
             "--delivery", str(self.delivery), "--freeze", str(self.candidates),
             "--package", str(self.root / "package.zip")],
            text=True, capture_output=True,
        )

    def test_finalize_once_and_refuse_changed_order(self):
        first = self.run_script()
        self.assertEqual(first.returncode, 0, first.stderr)
        manifest = json.loads((self.delivery / "delivery_manifest.json").read_text())
        self.assertEqual(manifest["file_count"], 2)
        self.assertEqual(manifest["freeze"]["count"], 2)
        self.assertTrue((self.delivery / "completion.json").is_file())
        self.assertTrue((self.root / "package.zip").is_file())
        rows = {item["path"]: item["rows"] for item in manifest["files"]}
        self.assertEqual(rows["table.tsv"], 1)

        same = self.run_script()
        self.assertEqual(same.returncode, 0, same.stderr)

        self.candidates.write_text("candidate_id\tgene\nc2\tBBB\nc1\tAAA\n")
        changed = self.run_script()
        self.assertNotEqual(changed.returncode, 0)
        self.assertIn("refusing to replace", changed.stderr)

        refreshed = subprocess.run(
            [sys.executable, str(ROOT / "skills/disease-llps-discovery/scripts/finalize_delivery.py"),
             "--delivery", str(self.delivery), "--freeze", str(self.candidates), "--refresh"],
            text=True, capture_output=True,
        )
        self.assertEqual(refreshed.returncode, 0, refreshed.stderr)

    def test_literature_closure_check(self):
        cands = self.root / "cands_lit.tsv"
        cands.write_text("candidate_id\tllps_report_status\nc1\treported\nc2\tnot_found\n")
        lit_incomplete = self.root / "lit_incomplete.tsv"
        lit_incomplete.write_text("candidate_id\tsource_id\nc1\tPMID:1\n")

        failed = subprocess.run(
            [sys.executable, str(ROOT / "skills/disease-llps-discovery/scripts/finalize_delivery.py"),
             "--delivery", str(self.delivery), "--freeze", str(cands),
             "--status-column", "llps_report_status", "--literature-table", str(lit_incomplete)],
            text=True, capture_output=True,
        )
        self.assertNotEqual(failed.returncode, 0)
        self.assertIn("c2", failed.stderr)

        lit_complete = self.root / "lit_complete.tsv"
        lit_complete.write_text("candidate_id\tsource_id\nc1\tPMID:1\nc2\tsearch_log\n")
        passed = subprocess.run(
            [sys.executable, str(ROOT / "skills/disease-llps-discovery/scripts/finalize_delivery.py"),
             "--delivery", str(self.delivery), "--freeze", str(cands),
             "--status-column", "llps_report_status", "--literature-table", str(lit_complete), "--refresh"],
            text=True, capture_output=True,
        )
        self.assertEqual(passed.returncode, 0, passed.stderr)

    def test_scientific_guardrails_reject_max_llps_and_filament_shortlist(self):
        script = str(ROOT / "skills/disease-llps-discovery/scripts/finalize_delivery.py")
        delivery = self.root / "delivery_guard"
        delivery.mkdir()
        bad_master = delivery / "candidates_bad.tsv"
        bad_master.write_text("candidate_id\tmax_llps_percentile\nA\t95.0\n", encoding="utf-8")
        proc = subprocess.run(
            [sys.executable, script, "--delivery", str(delivery), "--freeze", str(bad_master)],
            text=True, capture_output=True,
        )
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("forbidden cross-mode max LLPS", proc.stderr)

        good_master = delivery / "candidates_good.tsv"
        good_master.write_text("candidate_id\thSaPS\thPdPS\nA\t0.8\t0.6\n", encoding="utf-8")
        bad_shortlist = delivery / "shortlist.tsv"
        bad_shortlist.write_text(
            "candidate_id\tarchitecture_class\nA\tcytoskeletal_or_structural_filament_reference\n",
            encoding="utf-8",
        )
        proc2 = subprocess.run(
            [sys.executable, script, "--delivery", str(delivery), "--freeze", str(good_master), "--shortlist", str(bad_shortlist)],
            text=True, capture_output=True,
        )
        self.assertEqual(proc2.returncode, 0, proc2.stderr)
        manifest = json.loads((delivery / "delivery_manifest.json").read_text(encoding="utf-8"))
        self.assertTrue(any("structural filament" in w for w in manifest.get("warnings", [])))

        proc3 = subprocess.run(
            [
                sys.executable, script, "--delivery", str(delivery), "--freeze", str(good_master),
                "--shortlist", str(bad_shortlist), "--exclude-structural-filaments", "--refresh",
            ],
            text=True, capture_output=True,
        )
        self.assertNotEqual(proc3.returncode, 0)
        self.assertIn("structural filament", proc3.stderr)


if __name__ == "__main__":
    unittest.main()
