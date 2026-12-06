"""PLAAC (Lancaster et al., Bioinformatics 2014) as a FeatureGroup.

Runs the authors' precompiled JAR (vendor/plaac/plaac.jar, MIT, from
https://github.com/whitehead/plaac) as a Java subprocess with -p all and
takes the HMM.PrD-like column: the per-residue posterior probability of
the prion-like HMM state (0-1). This replaces the old N/Q/Y/G/S-fraction
heuristic for pld_profile.

Defaults are the program's own: alpha=1.0 (pure S. cerevisiae background
frequencies, the cross-species convention), core length 60. Stated in the
figure caption rather than hidden.
"""

import shutil
import subprocess
import tempfile
from pathlib import Path

import pandas as pd
from mloda.provider import FeatureGroup

from ._alphabet import nonstandard_residues
from ._cache import cache_read, cache_write, sequence_key

PLAAC_JAR = Path(__file__).resolve().parent.parent / "vendor" / "plaac" / "plaac.jar"
TIMEOUT_S = 120


class PlaacError(RuntimeError):
    """Base for PLAAC failures."""


class PlaacUnavailable(PlaacError):
    """The tool could not run here (no JRE, missing JAR, timeout, bad exit).

    An environment problem: panel 3 says so and the rest of the figure is
    still drawn.
    """


class PlaacAlignmentError(PlaacError):
    """The output did not line up with the sequence — always raised."""


def run_plaac(sequence: str, name: str) -> str:
    """Run the vendored PLAAC JAR on one sequence; return raw stdout."""
    if shutil.which("java") is None:
        raise PlaacUnavailable(
            "No Java runtime on PATH; PLAAC needs one "
            "(sudo apt install default-jre, see SETUP.md)."
        )
    if not PLAAC_JAR.is_file():
        raise PlaacUnavailable(f"PLAAC JAR missing at {PLAAC_JAR}; see SETUP.md.")

    with tempfile.NamedTemporaryFile(
        "w", suffix=".fasta", prefix="plaac_", delete=False
    ) as fasta:
        fasta.write(f">{name}\n{sequence}\n")
        fasta_path = fasta.name

    try:
        completed = subprocess.run(
            ["java", "-jar", str(PLAAC_JAR), "-i", fasta_path, "-p", "all"],
            capture_output=True,
            text=True,
            timeout=TIMEOUT_S,
        )
    except subprocess.TimeoutExpired:
        raise PlaacUnavailable(f"PLAAC timed out after {TIMEOUT_S}s for {name}")
    finally:
        Path(fasta_path).unlink(missing_ok=True)

    if completed.returncode != 0:
        raise PlaacUnavailable(
            f"PLAAC exited {completed.returncode} for {name}: "
            f"{completed.stderr.strip()[:500]}"
        )
    return completed.stdout


def parse_prd_posterior(text: str, sequence: str):
    """Extract the HMM.PrD-like column, validated against the sequence."""
    header = None
    profile = [None] * len(sequence)

    for line in text.splitlines():
        if line.startswith("#") or not line.strip():
            continue
        fields = line.rstrip("\n").split("\t")
        if header is None:
            if fields[0] == "ORDER":
                header = {name: i for i, name in enumerate(fields)}
                if "HMM.PrD-like" not in header:
                    raise PlaacAlignmentError(
                        "PLAAC output has no HMM.PrD-like column; "
                        "was -p all passed?"
                    )
            continue

        position = int(fields[header["AANUM"]])
        letter = fields[header["AA"]]
        index = position - 1  # AANUM is 1-based and NOT shifted (unlike PScore)
        if index >= len(sequence) or sequence[index] != letter:
            raise PlaacAlignmentError(
                f"PLAAC letter mismatch at residue {position}: program says "
                f"{letter}, sequence has "
                f"{sequence[index] if index < len(sequence) else 'nothing'}."
            )
        value = fields[header["HMM.PrD-like"]]
        profile[index] = None if value == "NaN" else float(value)

    if header is None:
        raise PlaacAlignmentError("PLAAC output contained no per-residue table.")
    missing = sum(1 for v in profile if v is None)
    if missing:
        raise PlaacAlignmentError(
            f"PLAAC scored only {len(sequence) - missing}/{len(sequence)} residues."
        )
    return profile


class PlaacFeatureGroup(FeatureGroup):
    """
    pld_profile: per-residue prion-like domain posterior from PLAAC's HMM
    (the authors' own program), replacing the composition-fraction heuristic.
    """

    @classmethod
    def match_feature_group_criteria(cls, feature_name: str, *args, **kwargs) -> bool:
        return feature_name == "pld_profile"

    def input_features(self, options, feature_name):
        from mloda.user import Feature
        return {Feature(name="protein_sequence"), Feature(name="uniprot_id")}

    @classmethod
    def calculate_feature(cls, data: pd.DataFrame, features: list) -> pd.DataFrame:
        profiles = []
        for seq, uid in zip(data["protein_sequence"], data["uniprot_id"]):
            nonstandard = nonstandard_residues(seq)
            if nonstandard:
                print(
                    f"Warning: {uid} contains non-standard residues "
                    f"{nonstandard}; PLAAC skipped (untested letters); "
                    f"panel will state the reason."
                )
                profiles.append(None)
                continue

            key = sequence_key(uid, seq)
            cached = cache_read("plaac", key)
            if cached is None:
                try:
                    text = run_plaac(seq, uid)
                except PlaacUnavailable as exc:
                    # No JRE / no JAR / timeout: annotate panel 3, keep the
                    # rest. AlignmentError is not caught.
                    print(f"Warning: {exc}")
                    profiles.append(None)
                    continue
                cached = {"profile": parse_prd_posterior(text, seq)}
                cache_write("plaac", key, cached)
            profiles.append(cached["profile"])

        data["pld_profile"] = profiles
        return data
