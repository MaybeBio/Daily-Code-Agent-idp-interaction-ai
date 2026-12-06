"""PScore (Vernon et al., eLife 2018;7:e31486) as a FeatureGroup.

Runs the authors' own program (vendor/pscore/, numpy-only, Python 3) as a
subprocess and maps its -residue_scores output onto the sequence.

Known quirks of the program, all handled here:
- Off-by-one: output position p corresponds to sequence residue p+1
  (verified letter-by-letter on FUS; a shift of 0 or 2 mismatches 413
  letters). Residues 1, n-1, and n get no score at all.
- The first 21 and last 22 scored residues carry a constant filler value;
  pipi_edge_mask marks them (plus the unscored residues) so the figure can
  draw them lighter.
- Sequences with residues outside the standard alphabet, or shorter than
  the training minimum, get NO output rows at all (silently). The alphabet
  is pre-checked and an empty result is an explicit skip, never a crash.

The whole-protein PScore is the value the authors validated; the
per-residue curve is their own unvalidated extrapolation, which the figure
caption states.
"""

import subprocess
import sys
import tempfile
from pathlib import Path

import pandas as pd
from mloda.provider import FeatureGroup

from ._alphabet import nonstandard_residues
from ._cache import cache_read, cache_write, sequence_key

PSCORE_DIR = Path(__file__).resolve().parent.parent / "vendor" / "pscore"
PSCORE_SCRIPT = "elife_phase_separation_predictor.py"
TIMEOUT_S = 120


class PScoreError(RuntimeError):
    """Base for PScore failures."""


class PScoreUnavailable(PScoreError):
    """The tool could not run here (missing data, timeout, bad exit).

    An environment problem, not a data problem: the panel says so and the
    rest of the figure is still worth drawing.
    """


class PScoreAlignmentError(PScoreError):
    """The output did not line up with the sequence.

    A correctness problem: never degraded, always raised, because a
    silently dropped panel would hide a broken residue mapping.
    """


def run_pscore(sequence: str, name: str) -> str:
    """Run the vendored predictor on one sequence; return raw stdout."""
    if not (PSCORE_DIR / "DBS").is_dir():
        raise PScoreUnavailable(
            f"PScore DBS data directory missing at {PSCORE_DIR / 'DBS'}; "
            "see SETUP.md (Vendored tools)."
        )

    with tempfile.NamedTemporaryFile(
        "w", suffix=".fasta", prefix="pscore_", delete=False
    ) as fasta:
        fasta.write(f">{name}\n{sequence}\n")
        fasta_path = fasta.name

    try:
        completed = subprocess.run(
            [sys.executable, PSCORE_SCRIPT, fasta_path, "-residue_scores"],
            cwd=PSCORE_DIR,
            capture_output=True,
            text=True,
            timeout=TIMEOUT_S,
        )
    except subprocess.TimeoutExpired:
        raise PScoreUnavailable(f"PScore timed out after {TIMEOUT_S}s for {name}")
    finally:
        Path(fasta_path).unlink(missing_ok=True)

    if completed.returncode != 0:
        raise PScoreUnavailable(
            f"PScore exited {completed.returncode} for {name}: "
            f"{completed.stderr.strip()[:500]}"
        )
    return completed.stdout


def parse_residue_scores(text: str, sequence: str):
    """Parse -residue_scores output into (profile, edge_mask, whole_score).

    profile has exactly len(sequence) entries; unscored residues are None.
    Raises PScoreAlignmentError if the letters do not align at shift +1.
    """
    n = len(sequence)
    profile = [None] * n
    whole_score = None

    for line in text.splitlines():
        if line.startswith("ResiduePScore:"):
            parts = line.split()
            position, letter, score = int(parts[1]), parts[2], float(parts[3])
            index = position  # position p -> residue p+1 -> 0-based index p
            if index >= n:
                raise PScoreAlignmentError(
                    f"PScore position {position} exceeds sequence length {n}"
                )
            if sequence[index] != letter:
                raise PScoreAlignmentError(
                    f"PScore letter mismatch at position {position}: program "
                    f"says {letter}, sequence residue {index + 1} is "
                    f"{sequence[index]} (off-by-one mapping broken?)"
                )
            profile[index] = score
        elif line.startswith("PScore:"):
            whole_score = float(line.split()[1])

    scored = [i for i, v in enumerate(profile) if v is not None]
    if not scored:
        return None, None, whole_score

    # Constant filler runs at both ends, drawn lighter by the figure.
    edge_mask = [v is None for v in profile]
    first, last = scored[0], scored[-1]
    i = first
    while i <= last and profile[i] == profile[first]:
        edge_mask[i] = True
        i += 1
    i = last
    while i >= first and profile[i] == profile[last]:
        edge_mask[i] = True
        i -= 1

    return profile, edge_mask, whole_score


class PScoreFeatureGroup(FeatureGroup):
    """
    Per-residue pi-pi contact propensity (pipi_profile) and the validated
    whole-protein PScore (pscore_whole), from the authors' own program.
    pipi_edge_mask marks unscored and constant-filler residues.
    """

    PROVIDES = ["pipi_profile", "pipi_edge_mask", "pscore_whole"]

    @classmethod
    def match_feature_group_criteria(cls, feature_name: str, *args, **kwargs) -> bool:
        return feature_name in cls.PROVIDES

    def input_features(self, options, feature_name):
        from mloda.user import Feature
        return {Feature(name="protein_sequence"), Feature(name="uniprot_id")}

    @classmethod
    def calculate_feature(cls, data: pd.DataFrame, features: list) -> pd.DataFrame:
        profiles, masks, wholes = [], [], []

        for seq, uid in zip(data["protein_sequence"], data["uniprot_id"]):
            nonstandard = nonstandard_residues(seq)
            if nonstandard:
                print(
                    f"Warning: {uid} contains non-standard residues "
                    f"{nonstandard}; PScore skipped (the program silently "
                    f"emits nothing for them)."
                )
                profiles.append(None)
                masks.append(None)
                wholes.append(None)
                continue

            key = sequence_key(uid, seq)
            cached = cache_read("pscore", key)
            if cached is None:
                try:
                    text = run_pscore(seq, uid)
                except PScoreUnavailable as exc:
                    # Environment problem (no DBS data, timeout, bad exit):
                    # annotate panel 2 and keep the other six. An
                    # AlignmentError is NOT caught — that means the residue
                    # mapping is broken and must not be drawn or hidden.
                    print(f"Warning: {exc}")
                    profiles.append(None)
                    masks.append(None)
                    wholes.append(None)
                    continue
                profile, mask, whole = parse_residue_scores(text, seq)
                cached = {"profile": profile, "edge_mask": mask, "whole": whole}
                cache_write("pscore", key, cached)

            if cached["profile"] is None:
                print(
                    f"Warning: PScore produced no residue scores for {uid} "
                    f"(sequence below the program's training-set minimum "
                    f"length); panel will state the reason."
                )

            profiles.append(cached["profile"])
            masks.append(cached["edge_mask"])
            wholes.append(cached["whole"])

        data["pipi_profile"] = profiles
        data["pipi_edge_mask"] = masks
        data["pscore_whole"] = wholes
        return data
