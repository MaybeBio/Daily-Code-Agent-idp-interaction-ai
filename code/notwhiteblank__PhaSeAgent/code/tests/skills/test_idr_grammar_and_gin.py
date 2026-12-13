import importlib.util
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GRAMMAR_SCRIPT = ROOT / "skills" / "seq-properties" / "scripts" / "idr_grammar_screen.py"
GIN_SCRIPT = ROOT / "skills" / "gin" / "scripts" / "gin_query.py"


def _load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


class TestIdrGrammarAndGin(unittest.TestCase):
    def test_idr_grammar_screen_separates_folded_core_and_detects_charge_blocks(self):
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            fasta = tdir / "candidates.fasta"
            modules = tdir / "modules.tsv"
            out_json = tdir / "screen.json"

            # 100-aa folded-like globular core + 80-aa charge-block IDR (KKKKKDDDDD repeats)
            folded_core = "MVLSPADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTKTYFPHFDLSH" * 2  # 102 aa
            block_idr = ("KKKKKDDDDDEEEEERRRRR" * 4)  # 80 aa strong pos-neg block polyampholyte
            sticker_idr = ("GGSGYGSGGSGFGSGGSGYG" * 4)  # 80 aa dispersed aromatic sticker-spacer
            seq1 = folded_core + block_idr
            seq2 = folded_core + sticker_idr

            fasta.write_text(
                f">Q00001\n{seq1}\n>Q00002\n{seq2}\n>Q00003\n{folded_core}\n",
                encoding="utf-8",
            )
            modules.write_text(
                "\n".join(
                    [
                        "accession\tmodule_type\tstart\tend\tlabel\tsource",
                        "Q00001\tfolded_domain\t1\t102\tGlobular_core\tInterPro",
                        f"Q00001\tIDR\t103\t{len(seq1)}\tC_IDR\tMobiDB-lite",
                        "Q00002\tfolded_domain\t1\t102\tGlobular_core\tInterPro",
                        f"Q00002\tIDR\t103\t{len(seq2)}\tLCD_IDR\tMobiDB-lite",
                        "Q00003\tfolded_domain\t1\t102\tOligomer_domain\tInterPro",
                    ]
                )
                + "\n",
                encoding="utf-8",
            )

            proc = subprocess.run(
                [
                    sys.executable,
                    str(GRAMMAR_SCRIPT),
                    "--fasta",
                    str(fasta),
                    "--modules",
                    str(modules),
                    "--n-scrambles",
                    "200",
                    "--out",
                    str(out_json),
                ],
                capture_output=True,
                text=True,
                check=True,
            )
            stdout_meta = json.loads(proc.stdout)
            self.assertTrue(stdout_meta["ok"])
            data = json.loads(out_json.read_text(encoding="utf-8"))
            by_acc = {r["accession"]: r for r in data["results"]}

            # Q00001: charge-block IDR + folded domain
            r1 = by_acc["Q00001"]
            self.assertIn("folded_domain_plus_idr_modular", r1["architecture_tags"])
            self.assertIn("charge_block_polyampholyte", r1["architecture_tags"])
            self.assertGreater(r1["max_idr_z_pos_neg"], 2.0)
            self.assertLess(r1["min_idr_scd"], -1.0)

            # Q00002: dispersed aromatic sticker-spacer IDR + folded domain
            r2 = by_acc["Q00002"]
            self.assertIn("aromatic_sticker_spacer_idr", r2["architecture_tags"])
            self.assertLess(r2["idrs"][0]["metrics"]["block_zscores"]["aro-aro"], 0.5)

            # Q00003: folded domain without long IDR
            r3 = by_acc["Q00003"]
            self.assertEqual(r3["idr_count"], 0)
            self.assertIn("folded_domain_without_long_idr", r3["architecture_tags"])

    def test_filament_reference_and_clustered_aromatic_direction(self):
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            fasta = tdir / "edge.fasta"
            modules = tdir / "edge_mods.tsv"
            out_json = tdir / "edge.json"

            # Cytoskeletal keratin IF rod + glycine-rich tails must stay structural filament reference
            tail = "GGGSGGGSGGGSGGGSGGGSGGGSGGGSGGGS"  # 32 aa
            rod = "A" * 100
            keratin_seq = tail + rod + tail
            # Clustered aromatic block: 12 consecutive Y/F in one end of an 80-aa IDR
            clustered_aro_idr = "YYYYYYYYFFFF" + ("GSGSGSGSGSGSGSGSGS" * 3) + "GSGSGSGSGSGSGS"  # 80 aa

            fasta.write_text(
                f">K00001\n{keratin_seq}\n>A00002\n{clustered_aro_idr}\n",
                encoding="utf-8",
            )
            modules.write_text(
                "\n".join(
                    [
                        "accession\tmodule_type\tstart\tend\tlabel\tsource",
                        "K00001\tIDR\t1\t32\tN_gly_tail\tMobiDB-lite",
                        "K00001\tfolded_domain\t33\t132\tIntermediate_filament_PF00038\tPfam",
                        "K00001\tIDR\t133\t164\tC_gly_tail\tMobiDB-lite",
                        f"A00002\tIDR\t1\t{len(clustered_aro_idr)}\tClumped_IDR\tMobiDB-lite",
                    ]
                )
                + "\n",
                encoding="utf-8",
            )

            subprocess.run(
                [
                    sys.executable,
                    str(GRAMMAR_SCRIPT),
                    "--fasta",
                    str(fasta),
                    "--modules",
                    str(modules),
                    "--n-scrambles",
                    "200",
                    "--out",
                    str(out_json),
                ],
                capture_output=True,
                text=True,
                check=True,
            )
            data = json.loads(out_json.read_text(encoding="utf-8"))
            by_acc = {r["accession"]: r for r in data["results"]}
            self.assertIn("cytoskeletal_or_structural_filament_reference", by_acc["K00001"]["architecture_tags"])
            self.assertEqual(by_acc["K00001"]["idr_count"], 2)
            self.assertIn("aromatic_clustered_aggregation_prone_idr", by_acc["A00002"]["architecture_tags"])
            self.assertGreater(by_acc["A00002"]["idrs"][0]["metrics"]["block_zscores"]["aro-aro"], 1.5)

    def test_gin_zsv_feature_classification_and_summary(self):
        gin_mod = _load_module("gin_query_test", GIN_SCRIPT)
        cols = [
            "Uniprot w IDRnum",
            "Uniprot",
            "Gene",
            "Cluster Number",
            "Start Pos",
            "End Pos",
            "pos-neg",
            "aro-aro",
            "pol-pol",
            "Frac_R",
            "NCPR",
            "FCR",
        ]
        pat_cols, comp_cols = gin_mod._classify_feature_columns(cols)
        self.assertEqual(pat_cols, ["pos-neg", "aro-aro", "pol-pol"])
        self.assertEqual(comp_cols, ["Frac_R", "NCPR", "FCR"])

        summary = gin_mod._summarize_zsv_row(
            {"pos-neg": 4.25, "aro-aro": -1.8, "pol-pol": 0.3, "Frac_R": 2.1, "NCPR": 0.1, "FCR": 1.9},
            pat_cols,
            comp_cols,
            top_k=3,
            z_threshold=1.5,
            full_zscores=True,
        )
        self.assertEqual(summary["max_abs_patterning_z"], 4.25)
        self.assertEqual(summary["significant_patterning"][0]["feature"], "pos-neg")
        self.assertEqual(summary["significant_composition"][0]["feature"], "Frac_R")
        self.assertIn("pos-neg", summary["zscores"])


if __name__ == "__main__":
    unittest.main()
