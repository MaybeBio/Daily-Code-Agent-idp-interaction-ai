#!/usr/bin/env python3

"""Source-aligned NARDINI+ core utilities for batch stage 3 execution.

Primary references:
- ./Colab/nardini+_from_fasta.py
- ./Colab/nardini+_from_accession.py
- ./NARDINI.pdf
- ./NARDINI+ description_application.pdf

This module intentionally preserves the feature definitions and ordering used
by the source Colab code. Where the Colab implementation is interactive or
single-sequence-oriented, this module only adapts the code into reusable
functions suitable for batch execution.
"""

from __future__ import annotations

import hashlib
import math
import random
import re
from typing import Iterable

import numpy as np
from localcider.sequenceParameters import SequenceParameters
from scipy import stats

try:
    from numba import njit

    NUMBA_AVAILABLE = True
except Exception:  # noqa: BLE001
    NUMBA_AVAILABLE = False

    def njit(*args, **kwargs):  # type: ignore[misc]
        def _decorator(func):
            return func

        return _decorator


STAGE2_META_COLUMNS = [
    "panel_id",
    "display_name",
    "scientific_label",
    "protein_id",
    "idr_id",
    "idr_index",
    "start",
    "end",
    "length",
    "sequence",
    "full_protein_length",
    "position_class",
    "source_db",
    "source_release",
    "download_date",
    "predictor_version",
    "predictor_output_mode",
    "predictor_raw_feature",
    "segmentation_rule",
    "has_bad_residue",
]

PATTERNING_TYPE_NAMES = ["pol", "hyd", "pos", "neg", "aro", "ala", "pro", "gly"]
PATTERNING_TYPES = [
    ["S", "T", "N", "Q", "C", "H"],
    ["I", "L", "M", "V"],
    ["R", "K"],
    ["E", "D"],
    ["F", "W", "Y"],
    ["A"],
    ["P"],
    ["G"],
]

PATTERNING_FEATURES = [
    "pol-pol",
    "pol-hyd",
    "pol-pos",
    "pol-neg",
    "pol-aro",
    "pol-ala",
    "pol-pro",
    "pol-gly",
    "hyd-hyd",
    "hyd-pos",
    "hyd-neg",
    "hyd-aro",
    "hyd-ala",
    "hyd-pro",
    "hyd-gly",
    "pos-pos",
    "pos-neg",
    "pos-aro",
    "pos-ala",
    "pos-pro",
    "pos-gly",
    "neg-neg",
    "neg-aro",
    "neg-ala",
    "neg-pro",
    "neg-gly",
    "aro-aro",
    "aro-ala",
    "aro-pro",
    "aro-gly",
    "ala-ala",
    "ala-pro",
    "ala-gly",
    "pro-pro",
    "pro-gly",
    "gly-gly",
]

COMPOSITIONAL_FEATURES = [
    "Frac A",
    "Frac C",
    "Frac D",
    "Frac E",
    "Frac F",
    "Frac G",
    "Frac H",
    "Frac I",
    "Frac K",
    "Frac L",
    "Frac M",
    "Frac N",
    "Frac P",
    "Frac Q",
    "Frac R",
    "Frac S",
    "Frac T",
    "Frac V",
    "Frac W",
    "Frac Y",
    "Frac K+R",
    "Frac D+E",
    "Frac Polar",
    "Frac Aliphatic",
    "Frac Aromatic",
    "R/K Ratio",
    "E/D Ratio",
    "Frac Chain Expanding",
    "FCR",
    "NCPR",
    "Hydrophobicity",
    "Disorder Promoting",
    "Iso point",
    "PPII",
    "A Patch",
    "C Patch",
    "D Patch",
    "E Patch",
    "F Patch",
    "G Patch",
    "H Patch",
    "I Patch",
    "K Patch",
    "L Patch",
    "M Patch",
    "N Patch",
    "P Patch",
    "Q Patch",
    "R Patch",
    "S Patch",
    "T Patch",
    "V Patch",
    "Y Patch",
    "RG Frac",
]

ALL_FEATURES = PATTERNING_FEATURES + COMPOSITIONAL_FEATURES

PATCH_AAS = list("ACDEFGHIKLMNPQRSTVY")
BAD_RESIDUES = set("XUZJBO")
PATCH_NUM_INTERRUPTION = 2
PATCH_MIN_BLOCK_LEN = 4
PATTERNING_WINDOW_SIZE = 5
PATTERNING_GROUP_COUNT = 8
PATTERNING_GROUP_INDEX = {
    aa: group_idx
    for group_idx, residues in enumerate(PATTERNING_TYPES)
    for aa in residues
}


def stable_seed_from_key(key: str, base_seed: int = 1729) -> int:
    digest = hashlib.sha256(key.encode("utf-8")).hexdigest()
    return (int(digest[:12], 16) + int(base_seed)) % (2**31 - 1)


def contains_bad_residue(seq: str) -> bool:
    return any(residue in BAD_RESIDUES for residue in seq)


def require_valid_sequence(seq: str) -> None:
    if not seq:
        raise ValueError("Sequence is empty")
    if contains_bad_residue(seq):
        raise ValueError(f"Sequence contains disallowed residues: {seq}")


def _patch_fraction(currseq: str, aa: str) -> float:
    just_mask = "0" * len(currseq)
    pos = [i for i, residue in enumerate(currseq) if residue == aa]
    pos2 = list(pos)
    for idx in range(0, len(pos) - 1):
        gap = pos[idx + 1] - pos[idx]
        if gap > 1 and gap <= PATCH_NUM_INTERRUPTION + 1:
            for item in range(pos[idx] + 1, pos[idx + 1]):
                pos2.append(item)

    just_mask = list(just_mask)
    for position in pos2:
        just_mask[position] = "1"
    just_mask = "".join(just_mask)

    the_ones = re.findall(r"1+", just_mask)
    idx_ones = [[m.start(0), m.end(0)] for m in re.finditer(r"1+", just_mask)]

    patches_combined = ""
    for count, _ in enumerate(the_ones):
        myrange = idx_ones[count]
        subseq = currseq[myrange[0] : myrange[1]]
        actual_positions = [i for i, residue in enumerate(subseq) if residue == aa]
        if len(actual_positions) >= PATCH_MIN_BLOCK_LEN:
            patches_combined += subseq

    return len(patches_combined) / len(currseq)


def _rg_fraction(currseq: str) -> float:
    just_mask = "0" * len(currseq)
    pos = [i for i, residue in enumerate(currseq) if residue == "R" or residue == "G"]
    pos2 = list(pos)
    for idx in range(0, len(pos) - 1):
        gap = pos[idx + 1] - pos[idx]
        if gap > 1 and gap <= PATCH_NUM_INTERRUPTION + 1:
            for item in range(pos[idx] + 1, pos[idx + 1]):
                pos2.append(item)

    just_mask = list(just_mask)
    for position in pos2:
        just_mask[position] = "1"
    just_mask = "".join(just_mask)

    the_ones = re.findall(r"1+", just_mask)
    idx_ones = [[m.start(0), m.end(0)] for m in re.finditer(r"1+", just_mask)]

    patches_combined = ""
    for count, _ in enumerate(the_ones):
        myrange = idx_ones[count]
        subseq = currseq[myrange[0] : myrange[1]]
        if subseq.count("RG") >= 2:
            patches_combined += subseq

    return len(patches_combined) / len(currseq)


def compute_compositional_raw(currseq: str) -> dict[str, float]:
    """Compute the 54 source-aligned compositional features for one IDR."""

    require_valid_sequence(currseq)

    seq_obj = SequenceParameters(currseq)
    slen = seq_obj.get_length()
    aa_frac = seq_obj.get_amino_acid_fractions()

    values = {
        "Frac A": aa_frac["A"],
        "Frac C": aa_frac["C"],
        "Frac D": aa_frac["D"],
        "Frac E": aa_frac["E"],
        "Frac F": aa_frac["F"],
        "Frac G": aa_frac["G"],
        "Frac H": aa_frac["H"],
        "Frac I": aa_frac["I"],
        "Frac K": aa_frac["K"],
        "Frac L": aa_frac["L"],
        "Frac M": aa_frac["M"],
        "Frac N": aa_frac["N"],
        "Frac P": aa_frac["P"],
        "Frac Q": aa_frac["Q"],
        "Frac R": aa_frac["R"],
        "Frac S": aa_frac["S"],
        "Frac T": aa_frac["T"],
        "Frac V": aa_frac["V"],
        "Frac W": aa_frac["W"],
        "Frac Y": aa_frac["Y"],
        "Frac K+R": aa_frac["K"] + aa_frac["R"],
        "Frac D+E": aa_frac["D"] + aa_frac["E"],
        "Frac Polar": aa_frac["Q"]
        + aa_frac["N"]
        + aa_frac["S"]
        + aa_frac["T"]
        + aa_frac["G"]
        + aa_frac["C"]
        + aa_frac["H"],
        "Frac Aliphatic": aa_frac["A"] + aa_frac["L"] + aa_frac["M"] + aa_frac["I"] + aa_frac["V"],
        "Frac Aromatic": aa_frac["F"] + aa_frac["W"] + aa_frac["Y"],
        "R/K Ratio": math.log10(((slen * aa_frac["R"]) + 1) / ((slen * aa_frac["K"]) + 1)),
        "E/D Ratio": math.log10(((slen * aa_frac["E"]) + 1) / ((slen * aa_frac["D"]) + 1)),
        "Frac Chain Expanding": seq_obj.get_fraction_expanding(),
        "FCR": seq_obj.get_FCR(),
        "NCPR": seq_obj.get_NCPR(),
        "Hydrophobicity": seq_obj.get_mean_hydropathy(),
        "Disorder Promoting": seq_obj.get_fraction_disorder_promoting(),
        "Iso point": seq_obj.get_isoelectric_point(),
        "PPII": seq_obj.get_PPII_propensity(mode="hilser"),
    }

    for aa in PATCH_AAS:
        values[f"{aa} Patch"] = _patch_fraction(currseq, aa)
    values["RG Frac"] = _rg_fraction(currseq)

    return values


def patterning_group_fracs(seq: str) -> list[float]:
    fracs = []
    for residue_group in PATTERNING_TYPES:
        residue_count = 0
        for residue in residue_group:
            residue_count += seq.count(residue)
        fracs.append(residue_count / len(seq))
    return fracs


def encode_patterning_sequence(seq: str) -> np.ndarray:
    require_valid_sequence(seq)
    encoded = np.empty(len(seq), dtype=np.int8)
    for idx, residue in enumerate(seq):
        try:
            encoded[idx] = PATTERNING_GROUP_INDEX[residue]
        except KeyError as exc:
            raise ValueError(f"Sequence contains unsupported residue for patterning: {residue}") from exc
    return encoded


def _patterning_group_fracs_from_encoded(encoded: np.ndarray) -> list[float]:
    counts = np.bincount(encoded.astype(np.int64), minlength=PATTERNING_GROUP_COUNT)
    return [float(value) / float(len(encoded)) for value in counts.tolist()]


def _active_patterning_metadata(fracsall: list[float]) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    feature_positions = []
    group1_indices = []
    group2_indices = []
    self_flags = []

    feature_index = 0
    for p1 in range(0, len(PATTERNING_TYPES)):
        for p2 in range(p1, len(PATTERNING_TYPES)):
            is_active = False
            if p1 == p2 and fracsall[p1] > 0.10:
                is_active = True
            if p1 != p2 and fracsall[p1] > 0.10 and fracsall[p2] > 0.10:
                is_active = True

            if is_active:
                feature_positions.append(feature_index)
                group1_indices.append(p1)
                group2_indices.append(p2)
                self_flags.append(1 if p1 == p2 else 0)

            feature_index += 1

    return (
        np.asarray(feature_positions, dtype=np.int64),
        np.asarray(group1_indices, dtype=np.int64),
        np.asarray(group2_indices, dtype=np.int64),
        np.asarray(self_flags, dtype=np.int64),
    )


def get_kappa(seq: str, type1: Iterable[str], type2: Iterable[str]) -> float:
    blobsz = [5]
    kappab = []
    for b in blobsz:
        count1 = sum(seq.count(residue) for residue in type1)
        count2 = sum(seq.count(residue) for residue in type2)
        sig_all = ((count1 / len(seq)) - (count2 / len(seq))) ** 2 / (
            (count1 / len(seq)) + (count2 / len(seq))
        )

        sig_x = []
        for x in range(0, len(seq) - b + 2):
            subseq = seq[x : x + b]
            count1 = sum(subseq.count(residue) for residue in type1)
            count2 = sum(subseq.count(residue) for residue in type2)
            if count1 + count2 == 0:
                sig_x.append(0)
            else:
                sig_x.append(((count1 / b) - (count2 / b)) ** 2 / ((count1 / b) + (count2 / b)))

        asym = [(value - sig_all) ** 2 for value in sig_x]
        kappab.append(np.mean(asym))

    return float(np.mean(kappab))


def get_omega(seq: str, type1: Iterable[str]) -> float:
    blobsz = [5]
    omegab = []
    for b in blobsz:
        count = sum(seq.count(residue) for residue in type1)
        sig_all = ((count / len(seq)) - (1 - (count / len(seq)))) ** 2

        sig_x = []
        for x in range(0, len(seq) - b + 2):
            subseq = seq[x : x + b]
            count = sum(subseq.count(residue) for residue in type1)
            sig_x.append(((count / b) - (1 - (count / b))) ** 2)

        asym = [(value - sig_all) ** 2 for value in sig_x]
        omegab.append(np.mean(asym))

    return float(np.mean(omegab))


def get_org_seq_vals(myseq: str, fracsall: list[float]) -> np.ndarray:
    org_seq_arr = np.zeros((len(PATTERNING_TYPES), len(PATTERNING_TYPES)))

    for count1 in range(0, len(PATTERNING_TYPES)):
        type1 = PATTERNING_TYPES[count1]
        for count2 in range(count1, len(PATTERNING_TYPES)):
            type2 = PATTERNING_TYPES[count2]
            if type1 == type2 and fracsall[count1] > 0.10:
                org_seq_arr[count1, count2] = get_omega(myseq, type1)
            if type1 != type2 and fracsall[count1] > 0.10 and fracsall[count2] > 0.10:
                org_seq_arr[count1, count2] = get_kappa(myseq, type1, type2)

    return org_seq_arr.reshape([1, len(PATTERNING_TYPES) ** 2])


def get_scramble_seqs_vals(myseq: str, num_seqs: int, fracsall: list[float], rng: random.Random) -> tuple[list[float], list[float], list[float], np.ndarray]:
    scr_vals = np.zeros((num_seqs, len(PATTERNING_TYPES) ** 2))
    goodrows: list[int] = []

    for x in range(0, num_seqs):
        currseq = "".join(rng.sample(myseq, len(myseq)))
        scr_seq_arr = np.zeros((len(PATTERNING_TYPES), len(PATTERNING_TYPES)))

        for count1 in range(0, len(PATTERNING_TYPES)):
            type1 = PATTERNING_TYPES[count1]
            for count2 in range(count1, len(PATTERNING_TYPES)):
                type2 = PATTERNING_TYPES[count2]
                rowcount = count1 * len(PATTERNING_TYPES) + count2

                if type1 == type2 and fracsall[count1] > 0.10:
                    scr_seq_arr[count1, count2] = get_omega(currseq, type1)
                    if x == 0:
                        goodrows.append(rowcount)

                if type1 != type2 and fracsall[count1] > 0.10 and fracsall[count2] > 0.10:
                    scr_seq_arr[count1, count2] = get_kappa(currseq, type1, type2)
                    if x == 0:
                        goodrows.append(rowcount)

        scr_vals[x, 0 : len(PATTERNING_TYPES) ** 2] = scr_seq_arr.reshape([1, len(PATTERNING_TYPES) ** 2])

    alpha = []
    amean = []
    avar = []
    scr_vals_t = scr_vals.transpose()
    for row_idx in range(0, scr_vals_t.shape[0]):
        if row_idx in goodrows:
            fit_alpha, fit_loc, fit_beta = stats.gamma.fit(scr_vals_t[row_idx, :])
            cmean = stats.gamma.mean(fit_alpha, fit_loc, fit_beta)
            cvar = stats.gamma.var(fit_alpha, fit_loc, fit_beta)
            alpha.append(float(fit_alpha))
            amean.append(float(cmean))
            avar.append(float(cvar))
        else:
            alpha.append(np.nan)
            amean.append(np.nan)
            avar.append(np.nan)

    return alpha, amean, avar, scr_vals


@njit(cache=True)
def _build_prefix_counts(encoded: np.ndarray, n_groups: int) -> np.ndarray:
    prefix = np.zeros((n_groups, encoded.shape[0] + 1), dtype=np.int32)
    for pos in range(encoded.shape[0]):
        for group_idx in range(n_groups):
            prefix[group_idx, pos + 1] = prefix[group_idx, pos]
        prefix[encoded[pos], pos + 1] += 1
    return prefix


@njit(cache=True)
def _omega_from_prefix(prefix: np.ndarray, seq_len: int, group_idx: int) -> float:
    full_count = prefix[group_idx, seq_len]
    sig_all = ((full_count / seq_len) - (1 - (full_count / seq_len))) ** 2
    n_windows = seq_len - PATTERNING_WINDOW_SIZE + 2
    total_asym = 0.0

    for start in range(n_windows):
        stop = start + PATTERNING_WINDOW_SIZE
        if stop > seq_len:
            stop = seq_len
        window_count = prefix[group_idx, stop] - prefix[group_idx, start]
        window_value = ((window_count / PATTERNING_WINDOW_SIZE) - (1 - (window_count / PATTERNING_WINDOW_SIZE))) ** 2
        total_asym += (window_value - sig_all) ** 2

    return total_asym / n_windows


@njit(cache=True)
def _kappa_from_prefix(prefix: np.ndarray, seq_len: int, group1: int, group2: int) -> float:
    full_count1 = prefix[group1, seq_len]
    full_count2 = prefix[group2, seq_len]
    frac1 = full_count1 / seq_len
    frac2 = full_count2 / seq_len
    sig_all = ((frac1 - frac2) ** 2) / (frac1 + frac2)

    n_windows = seq_len - PATTERNING_WINDOW_SIZE + 2
    total_asym = 0.0
    for start in range(n_windows):
        stop = start + PATTERNING_WINDOW_SIZE
        if stop > seq_len:
            stop = seq_len

        window_count1 = prefix[group1, stop] - prefix[group1, start]
        window_count2 = prefix[group2, stop] - prefix[group2, start]
        if window_count1 + window_count2 == 0:
            window_value = 0.0
        else:
            frac1_w = window_count1 / PATTERNING_WINDOW_SIZE
            frac2_w = window_count2 / PATTERNING_WINDOW_SIZE
            window_value = ((frac1_w - frac2_w) ** 2) / (frac1_w + frac2_w)
        total_asym += (window_value - sig_all) ** 2

    return total_asym / n_windows


@njit(cache=True)
def _active_patterning_values_from_encoded(
    encoded: np.ndarray,
    group1_indices: np.ndarray,
    group2_indices: np.ndarray,
    self_flags: np.ndarray,
) -> np.ndarray:
    prefix = _build_prefix_counts(encoded, PATTERNING_GROUP_COUNT)
    values = np.empty(group1_indices.shape[0], dtype=np.float64)
    seq_len = encoded.shape[0]

    for idx in range(group1_indices.shape[0]):
        if self_flags[idx] == 1:
            values[idx] = _omega_from_prefix(prefix, seq_len, group1_indices[idx])
        else:
            values[idx] = _kappa_from_prefix(prefix, seq_len, group1_indices[idx], group2_indices[idx])

    return values


@njit(cache=True)
def _shuffle_in_place(encoded: np.ndarray) -> None:
    for idx in range(encoded.shape[0] - 1, 0, -1):
        swap_idx = np.random.randint(0, idx + 1)
        tmp = encoded[idx]
        encoded[idx] = encoded[swap_idx]
        encoded[swap_idx] = tmp


@njit(cache=True)
def _scramble_active_values_numba(
    encoded: np.ndarray,
    group1_indices: np.ndarray,
    group2_indices: np.ndarray,
    self_flags: np.ndarray,
    num_scrams: int,
    seed: int,
) -> np.ndarray:
    np.random.seed(seed)
    scramble_values = np.empty((group1_indices.shape[0], num_scrams), dtype=np.float64)
    work = np.empty(encoded.shape[0], dtype=np.int8)

    for scramble_idx in range(num_scrams):
        work[:] = encoded
        _shuffle_in_place(work)
        scramble_values[:, scramble_idx] = _active_patterning_values_from_encoded(
            work,
            group1_indices,
            group2_indices,
            self_flags,
        )

    return scramble_values


def _fit_active_gamma(scramble_values: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    means = np.empty(scramble_values.shape[0], dtype=np.float64)
    variances = np.empty(scramble_values.shape[0], dtype=np.float64)
    for row_idx in range(scramble_values.shape[0]):
        fit_alpha, fit_loc, fit_beta = stats.gamma.fit(scramble_values[row_idx, :])
        means[row_idx] = float(stats.gamma.mean(fit_alpha, fit_loc, fit_beta))
        variances[row_idx] = float(stats.gamma.var(fit_alpha, fit_loc, fit_beta))
    return means, variances


def _patterning_feature_dict_from_positions(
    feature_positions: np.ndarray,
    active_values: np.ndarray,
) -> dict[str, float]:
    values = {feature_name: 0.0 for feature_name in PATTERNING_FEATURES}
    for array_idx, feature_idx in enumerate(feature_positions.tolist()):
        values[PATTERNING_FEATURES[int(feature_idx)]] = float(active_values[array_idx])
    return values


def compute_patterning_feature_values(seq: str, engine: str = "auto") -> dict[str, float]:
    require_valid_sequence(seq)
    if engine == "auto":
        engine = "numba" if NUMBA_AVAILABLE else "python"

    if engine == "python":
        fracsall = patterning_group_fracs(seq)
        org_vals = get_org_seq_vals(seq, fracsall)
        values: dict[str, float] = {}
        feature_index = 0
        for p1 in range(0, len(PATTERNING_TYPES)):
            for p2 in range(p1, len(PATTERNING_TYPES)):
                currpos = p1 * len(PATTERNING_TYPES) + p2
                values[PATTERNING_FEATURES[feature_index]] = float(org_vals[0, currpos])
                feature_index += 1
        return values

    if engine != "numba":
        raise ValueError(f"Unknown patterning engine: {engine}")
    if not NUMBA_AVAILABLE:
        raise RuntimeError("numba engine requested but numba is not available")

    encoded = encode_patterning_sequence(seq)
    fracsall = _patterning_group_fracs_from_encoded(encoded)
    feature_positions, group1_indices, group2_indices, self_flags = _active_patterning_metadata(fracsall)
    if len(feature_positions) == 0:
        return {feature_name: 0.0 for feature_name in PATTERNING_FEATURES}
    active_values = _active_patterning_values_from_encoded(
        encoded,
        group1_indices,
        group2_indices,
        self_flags,
    )
    return _patterning_feature_dict_from_positions(feature_positions, active_values)


def _compute_patterning_zscores_python(seq: str, num_scrams: int, seed: int) -> dict[str, float]:
    fracsall = patterning_group_fracs(seq)
    org_vals = get_org_seq_vals(seq, fracsall)
    rng = random.Random(seed)
    _, amean, avar, _ = get_scramble_seqs_vals(seq, num_scrams, fracsall, rng)

    zscores: dict[str, float] = {}
    feature_index = 0
    for p1 in range(0, len(PATTERNING_TYPES)):
        for p2 in range(p1, len(PATTERNING_TYPES)):
            currpos = p1 * len(PATTERNING_TYPES) + p2
            if org_vals[0, currpos] == 0:
                zscores[PATTERNING_FEATURES[feature_index]] = 0.0
            else:
                zscores[PATTERNING_FEATURES[feature_index]] = float(
                    (org_vals[0, currpos] - amean[currpos]) / math.sqrt(avar[currpos])
                )
            feature_index += 1

    return zscores


def _compute_patterning_zscores_numba(seq: str, num_scrams: int, seed: int) -> dict[str, float]:
    encoded = encode_patterning_sequence(seq)
    fracsall = _patterning_group_fracs_from_encoded(encoded)
    feature_positions, group1_indices, group2_indices, self_flags = _active_patterning_metadata(fracsall)

    zscores = {feature_name: 0.0 for feature_name in PATTERNING_FEATURES}
    if len(feature_positions) == 0:
        return zscores

    org_active_values = _active_patterning_values_from_encoded(
        encoded,
        group1_indices,
        group2_indices,
        self_flags,
    )
    scramble_values = _scramble_active_values_numba(
        encoded,
        group1_indices,
        group2_indices,
        self_flags,
        int(num_scrams),
        int(seed),
    )
    active_means, active_variances = _fit_active_gamma(scramble_values)

    for array_idx, feature_idx in enumerate(feature_positions.tolist()):
        variance_value = float(active_variances[array_idx])
        if variance_value <= 0 or math.isnan(variance_value):
            z_value = 0.0
        else:
            z_value = float((org_active_values[array_idx] - active_means[array_idx]) / math.sqrt(variance_value))
        zscores[PATTERNING_FEATURES[int(feature_idx)]] = z_value

    return zscores


def compute_patterning_zscores(seq: str, num_scrams: int, seed: int, engine: str = "auto") -> dict[str, float]:
    """Compute the 36 source-aligned patterning z-scores for one IDR."""

    require_valid_sequence(seq)
    if engine == "auto":
        engine = "numba" if NUMBA_AVAILABLE else "python"

    if engine == "python":
        return _compute_patterning_zscores_python(seq, num_scrams, seed)
    if engine == "numba":
        if not NUMBA_AVAILABLE:
            raise RuntimeError("numba engine requested but numba is not available")
        return _compute_patterning_zscores_numba(seq, num_scrams, seed)
    raise ValueError(f"Unknown patterning engine: {engine}")


def zscore_from_prior(raw_value: float, mean_value: float, std_value: float) -> float:
    if math.isnan(std_value) or std_value == 0:
        return 0.0
    return float((raw_value - mean_value) / std_value)
