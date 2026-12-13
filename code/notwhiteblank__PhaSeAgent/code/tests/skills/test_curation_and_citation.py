#!/usr/bin/env python3
"""Unit tests for literature-data-curation and citation-verification skills."""
from __future__ import annotations

import csv
import importlib.util
import json
import subprocess
import sys
import tempfile
import unittest
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
UNPACK_SCRIPT = ROOT / "skills" / "literature-data-curation" / "scripts" / "unpack_paper_bundle.py"
VERIFY_PROV_SCRIPT = ROOT / "skills" / "literature-data-curation" / "scripts" / "verify_provenance.py"
VERIFY_CIT_SCRIPT = ROOT / "skills" / "citation-verification" / "scripts" / "verify_citations.py"
CLAIM_AUDIT_SCRIPT = ROOT / "skills" / "citation-verification" / "scripts" / "build_claim_audit_table.py"


def _load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _write_minimal_xlsx(path: Path) -> None:
    """Create a valid 2-sheet XLSX without needing openpyxl installed."""
    with zipfile.ZipFile(path, "w") as zf:
        zf.writestr(
            "xl/sharedStrings.xml",
            '<?xml version="1.0" encoding="UTF-8"?>'
            '<sst xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
            "<si><t>Protein</t></si><si><t>Salt_mM</t></si><si><t>Conc_uM</t></si>"
            "<si><t>FUS_LC</t></si><si><t>Condition</t></si><si><t>Droplets</t></si>"
            "</sst>",
        )
        zf.writestr(
            "xl/workbook.xml",
            '<?xml version="1.0" encoding="UTF-8"?>'
            '<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" '
            'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">'
            '<sheets><sheet name="AssayConditions" sheetId="1" r:id="rId1"/>'
            '<sheet name="Notes" sheetId="2" r:id="rId2"/></sheets></workbook>',
        )
        zf.writestr(
            "xl/_rels/workbook.xml.rels",
            '<?xml version="1.0" encoding="UTF-8"?>'
            '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
            '<Relationship Id="rId1" Target="worksheets/sheet1.xml"/>'
            '<Relationship Id="rId2" Target="worksheets/sheet2.xml"/></Relationships>',
        )
        zf.writestr(
            "xl/worksheets/sheet1.xml",
            '<?xml version="1.0" encoding="UTF-8"?>'
            '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"><sheetData>'
            '<row r="1"><c r="A1" t="s"><v>0</v></c><c r="B1" t="s"><v>1</v></c><c r="C1" t="s"><v>2</v></c></row>'
            '<row r="2"><c r="A2" t="s"><v>3</v></c><c r="B2"><v>150</v></c><c r="C2"><v>10</v></c></row>'
            "</sheetData></worksheet>",
        )
        zf.writestr(
            "xl/worksheets/sheet2.xml",
            '<?xml version="1.0" encoding="UTF-8"?>'
            '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"><sheetData>'
            '<row r="1"><c r="A1" t="s"><v>4</v></c><c r="B1" t="s"><v>5</v></c></row>'
            "</sheetData></worksheet>",
        )


def _write_minimal_docx(path: Path) -> None:
    with zipfile.ZipFile(path, "w") as zf:
        zf.writestr(
            "word/document.xml",
            '<?xml version="1.0" encoding="UTF-8"?>'
            '<w:document xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main"><w:body>'
            "<w:p><w:r><w:t>Supplementary Protocol: 10 uM protein in 150 mM NaCl, pH 7.4.</w:t></w:r></w:p>"
            "<w:tbl>"
            "<w:tr><w:tc><w:p><w:r><w:t>Construct</w:t></w:r></w:p></w:tc>"
            "<w:tc><w:p><w:r><w:t>FRAP_t12_s</w:t></w:r></w:p></w:tc></w:tr>"
            "<w:tr><w:tc><w:p><w:r><w:t>WT_1_214</w:t></w:r></w:p></w:tc>"
            "<w:tc><w:p><w:r><w:t>12.5</w:t></w:r></w:p></w:tc></w:tr>"
            "</w:tbl></w:body></w:document>",
        )


class LiteratureCurationTests(unittest.TestCase):
    def test_unpack_and_verify_provenance_end_to_end(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            papers = tdir / "papers"
            papers.mkdir()
            (papers / "paper_a.txt").write_text(
                "At 10 \u03bcM protein and 150 mM KCl (pH 7.4), FUS\u2010LC formed liquid-\ndroplets with FRAP t1/2 = 12 s.\n",
                encoding="utf-8",
            )
            _write_minimal_xlsx(papers / "supp_tables.xlsx")
            _write_minimal_docx(papers / "supp_methods.docx")

            # Zip containing both a valid CSV and a zip-slip attempt
            zpath = papers / "archive.zip"
            with zipfile.ZipFile(zpath, "w") as zf:
                zf.writestr("extra.csv", "Gene,Csat_uM\nTDP43,5.2\n")
                zf.writestr("../escape.txt", "should_not_extract")

            bundle = tdir / "bundle"
            res = subprocess.run(
                [sys.executable, str(UNPACK_SCRIPT), "--input", str(papers), "--out-dir", str(bundle)],
                capture_output=True,
                text=True,
                check=True,
            )
            info = json.loads(res.stdout)
            self.assertEqual(info["documents"], 4)
            self.assertGreaterEqual(info["tables"], 4)
            self.assertFalse((tdir / "escape.txt").exists())

            records = tdir / "records.jsonl"
            records.write_text(
                "\n".join(
                    [
                        json.dumps(
                            {
                                "record_id": "R1",
                                "protein": "FUS",
                                "salt_mM": 150,
                                "provenance": {
                                    "paper_id": "PMID:1",
                                    "source_file": "paper_a.txt",
                                    "locator": "fulltext",
                                    "row_anchor": "FUS-LC",
                                    "verbatim_quote": "10 uM protein and 150 mM KCl (pH 7.4), FUS-LC formed liquiddroplets",
                                    "fields": {
                                        "salt_mM": {"verbatim_quote": "150 mM KCl", "normalized": 150},
                                    },
                                },
                            }
                        ),
                        json.dumps(
                            {
                                "record_id": "R2",
                                "protein": "FUS_LC",
                                "salt_mM": 150,
                                "provenance": {
                                    "paper_id": "PMID:1",
                                    "source_file": "supp_tables.xlsx",
                                    "locator": "AssayConditions!row2",
                                    "row_anchor": "FUS_LC",
                                    "verbatim_quote": "FUS_LC\t150\t10",
                                },
                            }
                        ),
                        json.dumps(
                            {
                                "record_id": "R3_HALLUCINATED",
                                "protein": "FAKE",
                                "salt_mM": 999,
                                "provenance": {
                                    "paper_id": "PMID:1",
                                    "source_file": "paper_a.txt",
                                    "locator": "fulltext",
                                    "verbatim_quote": "999 mM LiCl completely dissolved FAKE condensates",
                                },
                            }
                        ),
                    ]
                )
                + "\n",
                encoding="utf-8",
            )

            out_dir = tdir / "out"
            proc_strict = subprocess.run(
                [
                    sys.executable,
                    str(VERIFY_PROV_SCRIPT),
                    "--records",
                    str(records),
                    "--bundle-dir",
                    str(bundle),
                    "--out-dir",
                    str(out_dir),
                    "--strict",
                ],
                capture_output=True,
                text=True,
            )
            self.assertEqual(proc_strict.returncode, 1)
            summary = json.loads((out_dir / "curation_summary.json").read_text(encoding="utf-8"))
            self.assertEqual(summary["total_records"], 3)
            self.assertEqual(summary["verified_records"], 2)
            self.assertEqual(summary["status_counts"]["UNVERIFIED"], 1)


class CitationVerificationTests(unittest.TestCase):
    def test_evaluate_match_and_circuit_breaker(self) -> None:
        mod = _load_module("verify_citations", VERIFY_CIT_SCRIPT)

        hit = {
            "source": "crossref",
            "doi": "10.1038/s41586-019-1234-5",
            "pmid": "31391587",
            "pmcid": "PMC6700000",
            "title": "RNA polymerase II phosphorylation regulates condensate partitioning",
            "year": "2019",
            "first_author": "Guo YE",
            "venue": "Nature",
            "oa_url": "https://example.org",
        }
        st_ok, sim_ok, _ = mod.evaluate_match(
            {
                "doi": "10.1038/s41586-019-1234-5",
                "pmid": "",
                "title": "RNA polymerase II phosphorylation regulates condensate partitioning",
                "raw_citation": "",
                "author": "Guo et al.",
                "year": "2019",
            },
            hit,
            [],
        )
        self.assertEqual(st_ok, "VERIFIED")
        self.assertGreaterEqual(sim_ok, 0.99)

        st_minor, _, disc_minor = mod.evaluate_match(
            {
                "doi": "10.1038/s41586-019-1234-5",
                "pmid": "",
                "title": "RNA polymerase II phosphorylation regulates condensate partitioning",
                "raw_citation": "",
                "author": "Guo",
                "year": "2020",
            },
            hit,
            [],
        )
        self.assertEqual(st_minor, "MINOR_DISCREPANCY")
        self.assertTrue(any("year_off_by_1" in d for d in disc_minor))

        st_major, _, _ = mod.evaluate_match(
            {
                "doi": "10.1038/s41586-019-1234-5",
                "pmid": "",
                "title": "Completely unrelated quantum gravity theory",
                "raw_citation": "",
                "author": "Einstein",
                "year": "2019",
            },
            hit,
            [],
        )
        self.assertEqual(st_major, "MAJOR_INCONSISTENCY")

        st_api, _, _ = mod.evaluate_match(
            {"doi": "10.1/x", "pmid": "", "title": "", "raw_citation": "", "author": "", "year": ""},
            None,
            ["crossref:NET_TimeoutError"],
        )
        self.assertEqual(st_api, "API_UNAVAILABLE")

        cb = mod.CircuitBreaker(limit=3)
        self.assertFalse(cb.is_open("crossref"))
        cb.record_fail("crossref")
        cb.record_fail("crossref")
        cb.record_fail("crossref")
        self.assertTrue(cb.is_open("crossref"))

    def test_offline_extract_and_claim_audit_gate(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            md = tdir / "report.md"
            md.write_text(
                "SRSF2 forms liquid droplets in vitro (PMID: 31391587).\n"
                "NUPR1 drives condensate formation in PDAC (doi:10.1038/s41467-024-45678-9).\n",
                encoding="utf-8",
            )
            out_dir = tdir / "audit"
            subprocess.run(
                [sys.executable, str(VERIFY_CIT_SCRIPT), "--input", str(md), "--out-dir", str(out_dir), "--offline"],
                capture_output=True,
                text=True,
                check=True,
            )
            meta_tsv = out_dir / "citation_metadata_audit.tsv"
            with meta_tsv.open(encoding="utf-8") as f:
                rows = list(csv.DictReader(f, delimiter="\t"))
            self.assertEqual(len(rows), 2)

            # Missing source_quote on SUPPORTED must fail validation
            bad_v = tdir / "bad_verdicts.jsonl"
            bad_v.write_text(json.dumps({"ref_id": "ref-001", "verdict": "SUPPORTED"}) + "\n", encoding="utf-8")
            bad_proc = subprocess.run(
                [
                    sys.executable,
                    str(CLAIM_AUDIT_SCRIPT),
                    "--metadata-audit",
                    str(meta_tsv),
                    "--verdicts",
                    str(bad_v),
                    "--out-dir",
                    str(out_dir),
                ],
                capture_output=True,
                text=True,
            )
            self.assertNotEqual(bad_proc.returncode, 0)

            good_v = tdir / "good_verdicts.jsonl"
            good_v.write_text(
                json.dumps(
                    {
                        "ref_id": "ref-001",
                        "claim_id": "c1",
                        "claim_text": "SRSF2 forms liquid droplets in vitro",
                        "verdict": "SUPPORTED",
                        "source_locator": "Results, Fig. 2A",
                        "source_quote": "Purified SRSF2 formed spherical droplets in vitro",
                        "rationale": "Exact match to in vitro droplet assay.",
                    }
                )
                + "\n"
                + json.dumps({"ref_id": "ref-002", "claim_id": "c2", "verdict": "FULLTEXT_UNAVAILABLE"})
                + "\n",
                encoding="utf-8",
            )
            subprocess.run(
                [
                    sys.executable,
                    str(CLAIM_AUDIT_SCRIPT),
                    "--metadata-audit",
                    str(meta_tsv),
                    "--verdicts",
                    str(good_v),
                    "--out-dir",
                    str(out_dir),
                ],
                capture_output=True,
                text=True,
                check=True,
            )
            summary = json.loads((out_dir / "claim_audit_summary.json").read_text(encoding="utf-8"))
            self.assertEqual(summary["total_claims"], 2)
            self.assertEqual(summary["verdict_counts"]["SUPPORTED"], 1)


if __name__ == "__main__":
    unittest.main()
