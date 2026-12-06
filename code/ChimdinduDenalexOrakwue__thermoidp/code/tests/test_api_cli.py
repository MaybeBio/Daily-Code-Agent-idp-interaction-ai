"""API, CSV scoring, zero-leakage, and CLI end-to-end tests."""

from __future__ import annotations

import csv
import gzip
import json
from pathlib import Path
import subprocess
import sys

import pytest

from thermoidp import (
    PRESETS,
    __version__,
    apply_mutation,
    get_preset,
    scan_single_mutants,
    score_dms_csv,
    score_mutations,
)
from thermoidp.cli import main as cli_main


def test_presets_and_aliases() -> None:
    assert set(PRESETS.keys()) == {"A4_HUMAN", "TADBP_HUMAN", "SYUA_HUMAN"}
    assert len(PRESETS["A4_HUMAN"].sequence) == 42
    assert len(PRESETS["TADBP_HUMAN"].sequence) == 148
    assert len(PRESETS["SYUA_HUMAN"].sequence) == 140
    assert get_preset("abeta42").key == "A4_HUMAN"
    assert get_preset("TDP-43").key == "TADBP_HUMAN"
    assert get_preset("alpha-synuclein").key == "SYUA_HUMAN"
    with pytest.raises(KeyError):
        get_preset("NONEXISTENT_PROTEIN")


def test_scan_single_mutants_and_apply_mutation() -> None:
    ab = PRESETS["A4_HUMAN"].sequence
    scanned = scan_single_mutants(ab, mode="zs_additive", backend="pure")
    assert len(scanned) == 19 * len(ab)
    by_mut = {r.mutant: r for r in scanned}
    assert by_mut["E22G"].score > 0.0
    assert by_mut["I31D"].score < -0.5

    mut_seq = apply_mutation(ab, "E22G:D23N", offset=1)
    assert mut_seq[21] == "G" and mut_seq[22] == "N"
    assert len(mut_seq) == len(ab)

    with pytest.raises(ValueError, match="WT residue mismatch"):
        score_mutations(ab, ["A22G"])
    with pytest.raises(ValueError, match="Duplicate position"):
        score_mutations(ab, ["E22G:E22Q"])


def test_score_dms_csv_zero_leakage_and_gzip(tmp_path: Path) -> None:
    ab = PRESETS["A4_HUMAN"].sequence
    in_clean = tmp_path / "dms_clean.csv"
    in_noisy = tmp_path / "dms_noisy.csv.gz"
    out_csv = tmp_path / "scored.csv"

    rows_data = [
        {"mutant": "E22G", "plm": "1.2", "plddt": "55.0", "DMS_score": "2.4"},
        {"mutant": "A21G", "plm": "0.6", "plddt": "62.0", "DMS_score": "1.1"},
        {"mutant": "D23N", "plm": "0.9", "plddt": "58.0", "DMS_score": "1.8"},
        {"mutant": "I31D", "plm": "-1.5", "plddt": "90.0", "DMS_score": "-3.2"},
        {"mutant": "E22G:D23N", "plm": "1.7", "plddt": "56.5", "DMS_score": "2.9"},
    ]
    with in_clean.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["mutant", "plm", "plddt", "DMS_score"])
        w.writeheader()
        w.writerows(rows_data)

    noisy_rows = [dict(r, DMS_score=str(-99999.0 * (i + 1))) for i, r in enumerate(rows_data)]
    with gzip.open(in_noisy, "wt", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["mutant", "plm", "plddt", "DMS_score"])
        w.writeheader()
        w.writerows(noisy_rows)

    res_clean = score_dms_csv(
        in_clean,
        ab,
        output_csv=out_csv,
        include_components=True,
        plm_col="plm",
        plddt_col="plddt",
    )
    res_noisy = score_dms_csv(
        in_noisy,
        ab,
        include_components=True,
        plm_col="plm",
        plddt_col="plddt",
    )
    assert out_csv.is_file()
    # Bitwise identical scores regardless of DMS_score corruption (strict zero leakage)
    assert [r["thermoidp_score"] for r in res_clean] == [r["thermoidp_score"] for r in res_noisy]
    assert [r["thermoidp_fused_score"] for r in res_clean] == [r["thermoidp_fused_score"] for r in res_noisy]

    # Verify written CSV has all expected columns
    with out_csv.open("r", encoding="utf-8") as fh:
        written = list(csv.DictReader(fh))
    assert len(written) == 5
    assert "thermoidp_score" in written[0]
    assert "d_phi_mix_beta" in written[0]
    assert "thermoidp_fused_score" in written[0]


def test_cli_subcommands(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    # presets --format json
    assert cli_main(["presets", "--format", "json"]) == 0
    presets_out = json.loads(capsys.readouterr().out)
    assert "A4_HUMAN" in presets_out

    # score --preset A4_HUMAN
    assert cli_main(["score", "--preset", "A4_HUMAN", "E22G", "I31D", "--format", "json"]) == 0
    scored_out = json.loads(capsys.readouterr().out)
    assert len(scored_out) == 2
    assert scored_out[0]["score"] > scored_out[1]["score"]

    # fuse subcommand with pLDDT
    fuse_in = tmp_path / "fuse_in.csv"
    fuse_out = tmp_path / "fuse_out.csv"
    with fuse_in.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["mutant", "plm", "plddt"])
        w.writerow(["E22G", "1.1", "55.0"])
        w.writerow(["A21G", "0.4", "65.0"])
        w.writerow(["I31D", "-1.2", "90.0"])

    assert (
        cli_main(
            [
                "fuse",
                str(fuse_in),
                "--preset",
                "A4_HUMAN",
                "--plm-col",
                "plm",
                "--plddt-col",
                "plddt",
                "-o",
                str(fuse_out),
            ]
        )
        == 0
    )
    msg = capsys.readouterr().out
    assert "untouched=1" in msg
    assert fuse_out.is_file()

    # --version via python -m thermoidp.cli
    proc = subprocess.run(
        [sys.executable, "-m", "thermoidp.cli", "--version"],
        capture_output=True,
        text=True,
        check=True,
    )
    assert __version__ in proc.stdout
