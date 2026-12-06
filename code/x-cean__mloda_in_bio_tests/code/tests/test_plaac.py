"""The PLAAC wrapper: column parsing, 1-based alignment (no shift, unlike
PScore), and the real JAR on FUS when Java is available."""

import shutil

import pandas as pd
import pytest

from bio_plugins.plaac import (
    PLAAC_JAR,
    PlaacAlignmentError,
    PlaacError,
    PlaacFeatureGroup,
    parse_prd_posterior,
    run_plaac,
)

SEQ = "MASNQ"

HEADER = ("ORDER\tSEQid\tAANUM\tAA\tVIT\tMAP\tCHARGE\tHYDRO\tFI\tPLAAC\tPAPA"
          "\tFIx2\tPLAACx2\tPAPAx2\tHMM.background\tHMM.PrD-like")


def _row(num, aa, posterior):
    filler = "\t".join(["0"] * 10)
    return f"1\tT\t{num}\t{aa}\t{filler}\t{1 - posterior}\t{posterior}"


def _canned(rows):
    return "\n".join(["## params", HEADER] + rows)


def test_parses_posterior_per_residue():
    rows = [_row(i + 1, aa, p)
            for i, (aa, p) in enumerate(zip(SEQ, [0.9, 0.8, 0.7, 0.99, 0.5]))]
    profile = parse_prd_posterior(_canned(rows), SEQ)
    assert profile == [0.9, 0.8, 0.7, 0.99, 0.5]


def test_letter_mismatch_raises():
    rows = [_row(1, "W", 0.9)]  # SEQ[0] is M
    with pytest.raises(PlaacError, match="letter mismatch"):
        parse_prd_posterior(_canned(rows), SEQ)


def test_incomplete_coverage_raises():
    rows = [_row(1, "M", 0.9)]  # only 1 of 5 residues
    with pytest.raises(PlaacError, match="scored only 1/5"):
        parse_prd_posterior(_canned(rows), SEQ)


def test_missing_table_raises():
    with pytest.raises(PlaacError, match="no per-residue table"):
        parse_prd_posterior("## only comments", SEQ)


def test_nonstandard_residues_skip_without_running(monkeypatch, capsys):
    def boom(seq, name):
        raise AssertionError("subprocess must not run")
    monkeypatch.setattr("bio_plugins.plaac.run_plaac", boom)
    data = pd.DataFrame({"protein_sequence": ["MASNU"], "uniprot_id": ["P1"]})
    row = PlaacFeatureGroup.calculate_feature(data, []).iloc[0]
    assert row["pld_profile"] is None
    assert "non-standard residues" in capsys.readouterr().out


FUS_SEQ = (
    "MASNDYTQQATQSYGAYPTQPGQGYSQQSSQPYGQQSYSGYSQSTDTSGYGQSSYSSYGQSQNTGYGT"
    "QSTPQGYGSTGGYGSSQSSQSSYGQQSSYPGYGQQPAPSSTSGSYGSSSQSSSYGQPQSGSYSQQPSY"
    "GGQQQSYGQQQSYNPPQGYGQQNQYNSSSGGGGGGGGGGNYGQDQSSMSSGGGSGGGYGNQDQSGGGG"
    "SGGYGQQDRGGRGRGGSGGGGGGGGGGYNRSSGGYEPRGRGGGRGGRGGMGGSDRGGFNKFGGPRDQG"
    "SRHDSEQDNSDNNTIFVQGLGENVTIESVADYFKQIGIIKTNKKTGQPMINLYTDRETGKLKGEATVS"
    "FDDPPSAKAAIDWFDGKEFSGNPIKVSFATRRADFNRGGGNGRGGRGRGGPMGRGGYGGGGSGGGGRG"
    "GFPSGGGGGGGQQRAGDWKCPNPTCENMNFSWRNECNQCKAPKPDGPGGGPGGSHMGGNYGDDRRGGR"
    "GGYDRGGYRGRGGDRGGFRGGRGGGDRGGFGPGKMDSRGEHRQDRRERPY"
)


@pytest.mark.skipif(
    shutil.which("java") is None or not PLAAC_JAR.is_file(),
    reason="Java or plaac.jar not available",
)
def test_real_jar_on_fus_finds_the_prion_like_domain():
    profile = parse_prd_posterior(run_plaac(FUS_SEQ, "FUS"), FUS_SEQ)
    assert len(profile) == 526
    assert all(0.0 <= v <= 1.0 for v in profile)
    assert profile[99] > 0.99   # residue 100, inside the N-terminal PLD
    assert profile[299] < 0.01  # residue 300, inside the RRM


def test_missing_java_annotates_panel_instead_of_crashing(monkeypatch, capsys):
    monkeypatch.setattr("bio_plugins.plaac.shutil.which", lambda _: None)
    data = pd.DataFrame({"protein_sequence": [SEQ], "uniprot_id": ["P1"]})
    row = PlaacFeatureGroup.calculate_feature(data, []).iloc[0]
    assert row["pld_profile"] is None
    assert "No Java runtime" in capsys.readouterr().out


def test_alignment_failure_is_never_swallowed(monkeypatch):
    monkeypatch.setattr("bio_plugins.plaac.run_plaac",
                        lambda seq, name: _canned([_row(1, "W", 0.9)]))
    data = pd.DataFrame({"protein_sequence": [SEQ], "uniprot_id": ["P1"]})
    with pytest.raises(PlaacAlignmentError):
        PlaacFeatureGroup.calculate_feature(data, [])
