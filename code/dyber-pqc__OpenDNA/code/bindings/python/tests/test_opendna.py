"""Tests for the Python bindings.

Split by what they need. The refusals need only the binary, so they run
anywhere it can be built. The predictions need trained heads, which are not in
the repository, so they skip with a message rather than failing on every
machine that has not downloaded them -- the same trade the Rust exit-code test
makes, and for the same reason: a test that fails for everybody gets disabled,
and then it checks nothing.
"""

from __future__ import annotations

import os
import shutil
from pathlib import Path

import pytest

import opendna

UBIQUITIN = "MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG"


def models_dir() -> Path | None:
    """Where the heads are, if they are anywhere."""
    candidate = Path(os.environ.get("OPENDNA_MODELS", "models"))
    for path in (candidate, Path(__file__).resolve().parents[3] / "models"):
        if (path / "disorder.safetensors").is_file():
            return path
    return None


needs_heads = pytest.mark.skipif(models_dir() is None, reason="no trained heads installed")


def test_the_binary_is_found_or_the_error_says_how_to_get_one():
    try:
        assert Path(opendna.binary()).exists()
    except opendna.ToolMissing as error:
        assert "releases" in str(error) or "OPENDNA_BIN" in str(error)


def test_an_unknown_task_is_refused_before_anything_runs():
    with pytest.raises(opendna.InputRejected) as caught:
        opendna.predict("folding", {"u": UBIQUITIN})
    assert "folding" in str(caught.value)


def test_stability_without_mutations_says_what_it_needs():
    with pytest.raises(opendna.InputRejected) as caught:
        opendna.predict("stability", {"u": UBIQUITIN})
    # The message has to name the argument and show its shape, because this is
    # the mistake every first-time caller makes.
    assert "mutations" in str(caught.value)
    assert "L8P" in str(caught.value)


def test_mutations_are_refused_on_a_task_that_cannot_use_them():
    with pytest.raises(opendna.InputRejected):
        opendna.predict("disorder", {"u": UBIQUITIN}, mutations=[("u", "L8P")])


@pytest.mark.parametrize(
    "sequences",
    [
        {},
        {"u": ""},
        {"has\nnewline": UBIQUITIN},
        {"has>bracket": UBIQUITIN},
    ],
)
def test_sequences_that_would_corrupt_the_fasta_are_refused(sequences):
    with pytest.raises(opendna.InputRejected):
        opendna.predict("disorder", sequences)


def test_a_missing_head_raises_rather_than_estimating(tmp_path):
    """The binding must inherit the tool's refusal, not soften it."""
    empty = tmp_path / "no-models"
    empty.mkdir()
    with pytest.raises(opendna.HeadMissing) as caught:
        opendna.predict("disorder", {"u": UBIQUITIN}, models=empty)
    assert "not installed" in str(caught.value)


def test_models_reports_an_empty_directory_without_failing(tmp_path):
    empty = tmp_path / "no-models"
    empty.mkdir()
    report = opendna.models(models_dir=empty)
    assert "not installed" in report


@needs_heads
def test_disorder_returns_a_row_per_residue_with_its_provenance():
    run = opendna.predict("disorder", {"ubiquitin": UBIQUITIN}, models=models_dir())
    assert len(run) == len(UBIQUITIN)
    assert {"name", "position", "residue", "probability", "disordered"} <= set(run.rows[0])
    # The point of the binding: the numbers do not arrive without their source.
    assert run.build, "a run with no build id cannot be traced to a model"
    assert run.limitations, "the card's limitations must travel with the numbers"
    assert run.manifest["input"]["sha256"], "the manifest must record what went in"
    assert run.head_version in run.cite()


@needs_heads
def test_stability_scores_the_mutations_it_was_given():
    run = opendna.predict(
        "stability",
        {"ubiquitin": UBIQUITIN},
        mutations=[("ubiquitin", "L8P"), ("ubiquitin", "I44D")],
        models=models_dir(),
    )
    assert [row["mutation"] for row in run.rows] == ["L8P", "I44D"]
    # Every regressor reports an interval beside the point, and a caller who
    # reads only the point is the reason it is there.
    for row in run.rows:
        assert row["interval_low"] < row["ddg_kcal_per_mol"] < row["interval_high"]


@needs_heads
def test_a_mutation_the_sequence_contradicts_is_refused():
    with pytest.raises(opendna.InputRejected) as caught:
        opendna.predict(
            "stability",
            {"ubiquitin": UBIQUITIN},
            mutations=[("ubiquitin", "Q8P")],
            models=models_dir(),
        )
    assert "position 8" in str(caught.value)


@needs_heads
@pytest.mark.skipif(shutil.which("python") is None, reason="needs an interpreter")
def test_the_frame_has_a_row_per_result_when_pandas_is_installed():
    pytest.importorskip("pandas")
    run = opendna.predict("burial", {"ubiquitin": UBIQUITIN}, models=models_dir())
    frame = run.frame
    assert len(frame) == len(UBIQUITIN)
    assert "accessibility" in frame.columns


# --- What the frame carries -------------------------------------------------


def test_chunk_without_a_checkpoint_is_refused():
    """`chunk` bounds what an interruption costs, so it needs something to
    resume from. Accepting it alone would silently do nothing."""
    with pytest.raises(opendna.InputRejected) as caught:
        opendna.predict("disorder", {"u": UBIQUITIN}, chunk=16)
    assert "checkpoint" in str(caught.value)


def test_a_run_repr_names_its_build_so_a_notebook_shows_it():
    run = opendna.Run(
        task="disorder",
        rows=[{"position": 1}],
        manifest={"head": {"build": "abc123"}},
        device="cpu",
    )
    assert "abc123" in repr(run)
    assert "disorder" in repr(run)


def test_a_run_with_no_build_says_so_rather_than_looking_complete():
    run = opendna.Run(task="disorder", rows=[], manifest={})
    assert "unrecorded" in repr(run)


def test_share_alike_is_read_from_the_manifest_not_assumed():
    """Three heads are permissive and one is not. A caller redistributing a
    result has to be able to tell which it is holding."""
    permissive = opendna.Run(
        task="disorder", rows=[], manifest={"head": {"license": {"share_alike": False}}}
    )
    restricted = opendna.Run(
        task="solubility", rows=[], manifest={"head": {"license": {"share_alike": True}}}
    )
    assert not permissive.share_alike
    assert restricted.share_alike
    # Unstated is not the same as absent, and must not read as permissive.
    assert not opendna.Run(task="disorder", rows=[], manifest={}).share_alike


def test_the_frame_carries_its_provenance_into_attrs():
    """The hole this package exists to close: a frame handed to somebody
    else's function still has to know which build produced it."""
    pytest.importorskip("pandas")
    run = opendna.Run(
        task="disorder",
        rows=[{"position": 1, "probability": 0.5}],
        manifest={"head": {"build": "abc123", "license": {"share_alike": False}}},
        limitations=["measured on one workstation"],
        head_version="1.0.0",
        device="cpu",
    )
    frame = run.frame
    carried = frame.attrs["opendna"]
    assert carried["build"] == "abc123"
    assert carried["task"] == "disorder"
    assert carried["limitations"] == ["measured on one workstation"]
    assert "1.0.0" in carried["citation"]
    # attrs is the one thing pandas preserves across a copy, which is what
    # makes this worth doing rather than documenting.
    assert frame.copy().attrs["opendna"]["build"] == "abc123"


def test_a_result_without_its_manifest_is_refused(tmp_path):
    """Returning numbers whose provenance was not recorded would defeat the
    point of the package more quietly than failing does."""
    output = tmp_path / "out.json"
    output.write_text("{}", encoding="utf-8")
    with pytest.raises(opendna.OpenDnaError) as caught:
        opendna._manifest_beside(output)
    assert "provenance" in str(caught.value)


@needs_heads
def test_installed_reports_heads_as_data_with_their_digests():
    heads = opendna.installed(models_dir=models_dir())
    assert heads, "the heads are installed, so the lockfile must list them"
    for head in heads:
        assert head.task in opendna.TASKS
        # The digest is the point: it is what `opendna models` checks against.
        assert len(head.weights_sha256) == 64 or head.weights_sha256 == "unrecorded"


@needs_heads
def test_solubility_is_one_row_per_sequence_not_per_residue():
    """Two of the four heads are per-residue and two are not. A caller who
    assumes otherwise gets a length they cannot explain."""
    run = opendna.solubility({"ubiquitin": UBIQUITIN}, models=models_dir())
    assert len(run) == 1
    assert "solubility_percent" in run.rows[0]


@needs_heads
def test_the_task_wrappers_agree_with_predict():
    direct = opendna.predict("burial", {"u": UBIQUITIN}, models=models_dir())
    wrapped = opendna.burial({"u": UBIQUITIN}, models=models_dir())
    assert [r["accessibility"] for r in direct.rows] == [r["accessibility"] for r in wrapped.rows]


# --- Humanness --------------------------------------------------------------


def humanness_table() -> Path | None:
    """The prevalence table, if it has been built."""
    for path in (
        Path(os.environ.get("OPENDNA_HUMANNESS_TABLE", "nonexistent")),
        Path(__file__).resolve().parents[3] / "datasets" / "out" / "humanness" / "table.bin",
    ):
        if path.is_file():
            return path
    return None


needs_table = pytest.mark.skipif(
    humanness_table() is None, reason="no humanness prevalence table built"
)

# Trastuzumab's heavy chain: humanised, so its grafted murine CDRs are exactly
# the stretches this measure should find unlike human repertoires.
TRASTUZUMAB_VH = (
    "EVQLVESGGGLVQPGGSLRLSCAASGFNIKDTYIHWVRQAPGKGLEWVARIYPTNGYTRYADSVKGRFTISADTS"
    "KNTAYLQMNSLRAEDTAVYYCSRWGGDGFYAMDYWGQGTLVTVSS"
)


def test_a_humanness_result_is_not_a_run():
    """Nothing was predicted, so it must not carry a head, a device or an
    interval the way a prediction does."""
    assert not hasattr(opendna.Humanness(results=[], stringency="medium"), "device")
    assert not hasattr(opendna.Humanness(results=[], stringency="medium"), "build")


def test_window_detail_that_was_not_requested_raises_rather_than_empty():
    """An empty frame would read as 'no windows found', which is a different
    claim from 'you did not ask for them'."""
    result = opendna.Humanness(results=[{"name": "a"}], stringency="medium", windows_included=False)
    with pytest.raises(opendna.OpenDnaError) as caught:
        result.window_frame()
    assert "all_windows=True" in str(caught.value)


def test_an_identity_that_could_not_be_evaluated_stays_none():
    result = opendna.Humanness(
        results=[{"name": "a", "identity": None}], stringency="loose"
    )
    assert result.identity("a") is None
    with pytest.raises(KeyError):
        result.identity("absent")


def test_the_citation_says_no_model_ran():
    result = opendna.Humanness(
        results=[], stringency="medium", table={"donors": 141}, limitations=["shallow donors"]
    )
    cited = result.cite()
    assert "No model was run" in cited
    assert "141 donors" in cited
    assert "shallow donors" in cited


@needs_table
def test_humanness_finds_the_grafted_cdrs_of_a_humanised_antibody():
    """The measure's whole claim: it says which stretches are unlike human
    repertoires. On a humanised antibody those are the grafted murine CDRs."""
    result = opendna.humanness({"trastuzumab_vh": TRASTUZUMAB_VH}, humanness_table())
    assert len(result) == 1
    assert result.donors == 141
    # 141 donors, so the floor is 1/141 and a 1% threshold would be a lie.
    assert abs(result.smallest_expressible_prevalence - 1 / 141) < 1e-6
    stretches = result.stretches("trastuzumab_vh")
    assert stretches, "a humanised antibody has stretches unlike human repertoires"
    # CDR1 and CDR2 sit in the first half of the variable domain.
    assert any(s["residue_start"] < 70 for s in stretches)
    # The caveats have to arrive with the numbers, not be looked up later.
    assert any("count, not a prediction" in limit for limit in result.limitations)


@needs_table
def test_humanness_windows_arrive_only_when_asked_for():
    without = opendna.humanness({"ab": TRASTUZUMAB_VH}, humanness_table())
    assert not without.windows_included
    withal = opendna.humanness({"ab": TRASTUZUMAB_VH}, humanness_table(), all_windows=True)
    assert withal.windows_included
    pytest.importorskip("pandas")
    frame = withal.window_frame()
    assert {"name", "start", "peptide", "prevalence"} <= set(frame.columns)
    assert frame.attrs["opendna"]["measure"] == "humanness"


@needs_table
def test_every_threshold_is_expressible_against_this_table():
    """The reason the table was built with 141 donors rather than 20.

    With n donors the smallest non-zero prevalence is 1/n, so a threshold
    below that would mean "at least one donor" while being reported as a
    percentage. At 141 the floor is 0.71% and the loosest threshold is 1%, so
    all three mean what they say. A table small enough to break that is
    refused, which is covered on the Rust side where a table can be built with
    three donors.
    """
    for stringency in ("loose", "medium", "strict"):
        result = opendna.humanness(
            {"ab": TRASTUZUMAB_VH}, humanness_table(), stringency=stringency
        )
        assert result.smallest_expressible_prevalence <= 0.01
        assert result.identity("ab") is not None, f"{stringency} should be evaluable"


def test_redistribution_restriction_is_the_wider_question():
    """A licence can reserve redistribution without being share-alike, which
    is exactly what three of these heads now do."""
    community = opendna.Run(
        task="disorder",
        rows=[],
        manifest={"head": {"license": {"share_alike": False, "carries_obligations": True}}},
    )
    assert not community.share_alike
    assert community.redistribution_restricted

    permissive = opendna.Run(
        task="disorder",
        rows=[],
        manifest={"head": {"license": {"share_alike": False, "carries_obligations": False}}},
    )
    assert not permissive.redistribution_restricted


def test_an_older_manifest_falls_back_rather_than_claiming_nothing_to_check():
    """A manifest written before the field existed must not read as 'no
    conditions'; it reads as whatever it did record."""
    older = opendna.Run(
        task="solubility", rows=[], manifest={"head": {"license": {"share_alike": True}}}
    )
    assert older.redistribution_restricted
