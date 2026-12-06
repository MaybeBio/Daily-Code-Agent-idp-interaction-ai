"""The PScore wrapper: off-by-one mapping, edge-filler masking, silent-skip
handling, and (when the DBS data is present) the real program on FUS."""

import pandas as pd
import pytest

from bio_plugins.pscore import (
    PSCORE_DIR,
    PScoreAlignmentError,
    PScoreError,
    PScoreFeatureGroup,
    parse_residue_scores,
    run_pscore,
)

SEQ = "MASNDYTQQA"  # 10 residues; program scores positions 1..7 -> residues 2..8


def _line(pos, letter, score):
    return f"ResiduePScore:  {pos:>4} {letter}    {score:.3f}  NAME: >T"


def _canned_output():
    # Leading filler run of 2, real values, trailing filler run of 2.
    rows = [
        _line(1, SEQ[1], 3.7), _line(2, SEQ[2], 3.7),
        _line(3, SEQ[3], 4.1), _line(4, SEQ[4], 4.5), _line(5, SEQ[5], 4.2),
        _line(6, SEQ[6], 4.9), _line(7, SEQ[7], 4.9),
    ]
    rows.append("PScore:               13.96              >T")
    return "\n".join(rows)


def test_off_by_one_mapping_and_missing_termini():
    profile, mask, whole = parse_residue_scores(_canned_output(), SEQ)
    assert len(profile) == len(SEQ)
    assert profile[0] is None                 # residue 1: never scored
    assert profile[8] is None and profile[9] is None  # n-1, n: never scored
    assert profile[3] == pytest.approx(4.1)   # position 3 -> residue 4
    assert whole == pytest.approx(13.96)


def test_edge_mask_covers_filler_runs_and_gaps():
    _, mask, _ = parse_residue_scores(_canned_output(), SEQ)
    #            M     A     S     N     D     Y     T     Q     Q     A
    assert mask == [True, True, True, False, False, False, True, True, True, True]


def test_letter_mismatch_raises():
    bad = _line(3, "W", 4.1)  # SEQ[3] is N, not W
    with pytest.raises(PScoreError, match="letter mismatch"):
        parse_residue_scores(bad, SEQ)


def test_no_rows_is_explicit_skip(monkeypatch, capsys):
    monkeypatch.setattr(
        "bio_plugins.pscore.run_pscore",
        lambda seq, name: "PScore:               1.00              >T",
    )
    data = pd.DataFrame({"protein_sequence": [SEQ], "uniprot_id": ["P1"]})
    row = PScoreFeatureGroup.calculate_feature(data, []).iloc[0]
    assert row["pipi_profile"] is None
    assert "no residue scores" in capsys.readouterr().out


def test_nonstandard_residues_skip_without_running(monkeypatch, capsys):
    def boom(seq, name):
        raise AssertionError("subprocess must not run")
    monkeypatch.setattr("bio_plugins.pscore.run_pscore", boom)
    data = pd.DataFrame({"protein_sequence": ["MASNUXTQQA"], "uniprot_id": ["P1"]})
    row = PScoreFeatureGroup.calculate_feature(data, []).iloc[0]
    assert row["pipi_profile"] is None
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
    not (PSCORE_DIR / "DBS").is_dir(),
    reason="PScore DBS data not unpacked (see SETUP.md)",
)
def test_real_program_on_fus_matches_published_run():
    text = run_pscore(FUS_SEQ, "FUS_P35637")
    profile, mask, whole = parse_residue_scores(text, FUS_SEQ)
    assert whole == pytest.approx(13.96, abs=0.01)
    assert len(profile) == 526
    assert profile[22] == pytest.approx(3.588, abs=0.001)  # pos 22 -> residue 23
    assert profile[0] is None and profile[524] is None and profile[525] is None


def test_missing_dbs_annotates_panel_instead_of_crashing(monkeypatch, capsys):
    """A fresh clone has no DBS data (135MB, gitignored). That must cost
    panel 2, not the whole figure."""
    monkeypatch.setattr("bio_plugins.pscore.PSCORE_DIR", __import__("pathlib").Path("/nonexistent"))
    data = pd.DataFrame({"protein_sequence": [SEQ], "uniprot_id": ["P1"]})
    row = PScoreFeatureGroup.calculate_feature(data, []).iloc[0]
    assert row["pipi_profile"] is None
    assert "DBS data directory missing" in capsys.readouterr().out


def test_alignment_failure_is_never_swallowed(monkeypatch):
    """A broken residue mapping must crash, not silently drop the panel."""
    monkeypatch.setattr("bio_plugins.pscore.run_pscore",
                        lambda seq, name: _line(3, "W", 4.1))
    data = pd.DataFrame({"protein_sequence": [SEQ], "uniprot_id": ["P1"]})
    with pytest.raises(PScoreAlignmentError):
        PScoreFeatureGroup.calculate_feature(data, [])
