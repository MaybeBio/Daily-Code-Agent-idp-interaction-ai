"""Native labels, eligibility and stratified sampling."""
from __future__ import annotations

import csv
import gzip
import hashlib
import math
import random
import re
from collections import Counter, defaultdict
from pathlib import Path
from typing import Iterable

GO_RE = re.compile(r"GO:\d+")
VALID_AA = set("ACDEFGHIKLMNPQRSTVWY")
TERM_FILES = {
    "GO_BP": "go_bp_enrichment_all_clusters.tsv",
    "GO_MF": "go_mf_enrichment_all_clusters.tsv",
    "GO_CC": "go_cc_enrichment_all_clusters.tsv",
    "KEGG": "kegg_enrichment_all_clusters.tsv",
}
LENGTH_BINS = (20, 40, 70, 100, 200, 301)


def open_text(path: Path):
    return gzip.open(path, "rt", newline="") if path.suffix == ".gz" else path.open(newline="")


def read_tsv(path: Path) -> Iterable[dict[str, str]]:
    with open_text(path) as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def write_tsv(path: Path, rows: Iterable[dict[str, object]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "wt", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fields})


def write_fasta(path: Path, rows: Iterable[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for row in rows:
            handle.write(f">{row['query_id']}\n{row['sequence']}\n")


def sha256_bytes(value: bytes) -> str:
    return hashlib.sha256(value).hexdigest()


def sha256_text(value: str) -> str:
    return sha256_bytes(value.encode())


def normalize_sequence(value: object) -> str:
    return re.sub(r"\s+", "", str(value)).upper()


def cluster_label(value: object) -> str:
    text = str(value).strip()
    if not text:
        return ""
    try:
        return f"Cluster_{int(float(text)):02d}"
    except ValueError:
        return text if text.startswith("Cluster_") else ""


def kegg_base(description: object) -> str:
    text = str(description).strip()
    if not text:
        return ""
    text = re.sub(r"\s+\[[^\]]+\]\s*$", "", text).strip()
    text = re.sub(r"\s+-\s+[^-]+$", "", text).strip()
    return text


def length_bin(length: int) -> str:
    if length < 40:
        return "20-39"
    if length < 70:
        return "40-69"
    if length < 100:
        return "70-99"
    if length < 200:
        return "100-199"
    if length <= 300:
        return "200-300"
    return ">300"


def length_bin_index(label: str) -> int:
    labels = ("20-39", "40-69", "70-99", "100-199", "200-300", ">300")
    return labels.index(label)


def load_cluster_terms(stage7_dir: Path) -> dict[str, dict[str, set[str]]]:
    terms: dict[str, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
    for namespace, filename in TERM_FILES.items():
        path = stage7_dir / filename
        if not path.exists() or path.stat().st_size == 0:
            continue
        for row in read_tsv(path):
            label = cluster_label(row.get("cluster_label", ""))
            if not label:
                continue
            try:
                adjusted_p = float(row.get("p.adjust", "1"))
            except (TypeError, ValueError):
                continue
            if adjusted_p > 0.05:
                continue
            if namespace.startswith("GO"):
                terms[label][namespace].update(GO_RE.findall(row.get("ID", "")))
            else:
                base = kegg_base(row.get("Description", ""))
                if base:
                    terms[label][namespace].add(base)
    return terms


def load_projected_pifcs(path: Path, species: str) -> dict[str, str]:
    values: dict[str, set[str]] = defaultdict(set)
    for row in read_tsv(path):
        if row.get("species", "") != species:
            continue
        value = row.get("projected_pifc_id", "").strip()
        if value and value != "NA":
            values[cluster_label(row.get("cluster_label", ""))].add(value)
    conflicts = {key: value for key, value in values.items() if len(value) > 1}
    if conflicts:
        raise RuntimeError(f"conflicting pIFC projections for {species}: {conflicts}")
    return {key: next(iter(value)) for key, value in values.items()}


def source_rows(manifest_row: dict[str, str]) -> tuple[list[dict[str, object]], Counter]:
    species = manifest_row["species"]
    terms = load_cluster_terms(Path(manifest_row["stage7_dir"]))
    projections = load_projected_pifcs(Path(manifest_row["stage8_projection_table"]), species)
    seen_within_species: set[str] = set()
    rows: list[dict[str, object]] = []
    counts: Counter = Counter()
    for row in read_tsv(Path(manifest_row["stage6_assignment"])):
        counts["stage6_rows"] += 1
        seq = normalize_sequence(row.get("sequence", ""))
        try:
            d_min = float(row.get("d_min", ""))
        except (TypeError, ValueError):
            counts["excluded_invalid_d_min"] += 1
            continue
        if d_min < 1.5:
            counts["excluded_d_min_lt_1_5"] += 1
            continue
        if not seq or set(seq) - VALID_AA:
            counts["excluded_invalid_sequence"] += 1
            continue
        if seq in seen_within_species:
            counts["excluded_within_species_exact_duplicate"] += 1
            continue
        seen_within_species.add(seq)
        label = cluster_label(row.get("assigned_cluster", ""))
        if not label:
            counts["excluded_missing_cluster"] += 1
            continue
        term_sets = terms.get(label, {})
        annotation_mask = "+".join(ns for ns in TERM_FILES if term_sets.get(ns))
        if not annotation_mask:
            counts["excluded_no_comparable_annotation"] += 1
            continue
        length = len(seq)
        reported_length = row.get("length", "")
        if reported_length:
            try:
                if int(float(reported_length)) != length:
                    counts["excluded_length_mismatch"] += 1
                    continue
            except ValueError:
                counts["excluded_length_mismatch"] += 1
                continue
        expected = projections.get(label, "")
        rows.append(
            {
                "source_query_id": f"{species}|{row.get('idr_id', '')}",
                "species": species,
                "validation_panel": manifest_row["validation_panel"],
                "scientific_name": manifest_row["scientific_name"],
                "chinese_name": manifest_row["chinese_name"],
                "source_idr_id": row.get("idr_id", ""),
                "protein_id": row.get("protein_id", ""),
                "gene_id": row.get("gene_id", row.get("protein_id", "")),
                "protein_group_id": f"{species}|{row.get('protein_id', '')}",
                "sequence": seq,
                "sequence_sha256": sha256_text(seq),
                "length": length,
                "length_bin": length_bin(length),
                "position_class": row.get("position_class", ""),
                "native_species_cluster_label": label,
                "native_d_min": d_min,
                "native_nearest_centroid_sqdist": row.get("nearest_centroid_sqdist", ""),
                "native_nearest_centroid_euclid": row.get("nearest_centroid_euclid", ""),
                "truth_go_bp_ids": "|".join(sorted(term_sets.get("GO_BP", set()))),
                "truth_go_mf_ids": "|".join(sorted(term_sets.get("GO_MF", set()))),
                "truth_go_cc_ids": "|".join(sorted(term_sets.get("GO_CC", set()))),
                "truth_kegg_bases": "|".join(sorted(term_sets.get("KEGG", set()))),
                "annotation_mask": annotation_mask,
                "annotation_namespace_n": len(annotation_mask.split("+")),
                "expected_pifc_id": expected,
                "pifc_truth_positive": bool(expected),
            }
        )
        counts["eligible_before_holdout_exclusion"] += 1
    return rows, counts


def quota_sample(
    rows: list[dict[str, object]],
    n: int,
    rng: random.Random,
    used_sequences: set[str],
) -> list[dict[str, object]]:
    available = [row for row in rows if row["sequence"] not in used_sequences]
    if len(available) < n:
        raise RuntimeError(f"quota {n} exceeds unique available {len(available)}")
    return rng.sample(sorted(available, key=lambda row: str(row["source_query_id"])), n)


def stratified_sample(
    rows: list[dict[str, object]],
    n: int,
    rng: random.Random,
    used_sequences: set[str],
) -> list[dict[str, object]]:
    available = [row for row in rows if row["sequence"] not in used_sequences]
    # Each source was already exact-deduplicated.  The used set enforces global
    # uniqueness against pools/sources selected earlier.
    if len(available) < n:
        raise RuntimeError(f"requested {n}, only {len(available)} unique rows remain")
    strata: dict[tuple[str, str], list[dict[str, object]]] = defaultdict(list)
    for row in available:
        strata[(str(row["length_bin"]), str(row["annotation_mask"]))].append(row)
    total = len(available)
    quotas: dict[tuple[str, str], int] = {}
    fractional: list[tuple[float, tuple[str, str]]] = []
    for key, members in strata.items():
        ideal = n * len(members) / total
        base = min(len(members), math.floor(ideal))
        quotas[key] = base
        fractional.append((ideal - base, key))
    remainder = n - sum(quotas.values())
    for _, key in sorted(fractional, key=lambda item: (-item[0], item[1])):
        if remainder == 0:
            break
        if quotas[key] < len(strata[key]):
            quotas[key] += 1
            remainder -= 1
    if remainder:
        for key in sorted(strata):
            while remainder and quotas[key] < len(strata[key]):
                quotas[key] += 1
                remainder -= 1
    if remainder:
        raise RuntimeError(f"could not allocate {remainder} rows across strata")
    selected: list[dict[str, object]] = []
    for key in sorted(strata):
        members = sorted(strata[key], key=lambda row: str(row["source_query_id"]))
        selected.extend(rng.sample(members, quotas[key]))
    return selected


def negative_match_tier(positive: dict[str, object], negative: dict[str, object]) -> int:
    same_bin = positive["length_bin"] == negative["length_bin"]
    same_mask = positive["annotation_mask"] == negative["annotation_mask"]
    same_ns_n = positive["annotation_namespace_n"] == negative["annotation_namespace_n"]
    adjacent_bin = abs(length_bin_index(str(positive["length_bin"])) - length_bin_index(str(negative["length_bin"]))) <= 1
    if same_bin and same_mask:
        return 0
    if same_bin and same_ns_n:
        return 1
    if adjacent_bin and same_mask:
        return 2
    if adjacent_bin and same_ns_n:
        return 3
    return 4


def match_negatives(
    positives: list[dict[str, object]],
    negatives_by_species: dict[str, list[dict[str, object]]],
    used_sequences: set[str],
    rng: random.Random,
) -> tuple[list[dict[str, object]], list[dict[str, object]]]:
    matched_negatives: list[dict[str, object]] = []
    positive_output: list[dict[str, object]] = []
    # Randomized order prevents the original table order from determining which
    # positives receive the closest matches; the seed makes it reproducible.
    ordered_positives = list(positives)
    rng.shuffle(ordered_positives)
    for pair_index, positive in enumerate(ordered_positives, start=1):
        candidates = [
            row
            for row in negatives_by_species[str(positive["species"])]
            if row["sequence"] not in used_sequences
        ]
        if not candidates:
            raise RuntimeError(f"no negative remains for {positive['source_query_id']}")
        chosen = min(
            candidates,
            key=lambda row: (
                negative_match_tier(positive, row),
                abs(float(positive["native_d_min"]) - float(row["native_d_min"])),
                abs(int(positive["length"]) - int(row["length"])),
                str(row["sequence_sha256"]),
            ),
        )
        pair_id = f"stage25_pair_{pair_index:04d}"
        tier = negative_match_tier(positive, chosen)
        pos = dict(positive)
        neg = dict(chosen)
        for row, role in ((pos, "positive"), (neg, "negative")):
            row["matched_pair_id"] = pair_id
            row["matched_pair_role"] = role
            row["matching_tier"] = tier
            row["matched_length_delta"] = abs(int(positive["length"]) - int(chosen["length"]))
            row["matched_d_min_delta"] = abs(float(positive["native_d_min"]) - float(chosen["native_d_min"]))
        positive_output.append(pos)
        matched_negatives.append(neg)
        used_sequences.add(str(chosen["sequence"]))
    return positive_output, matched_negatives


def finalize_pool(pool: str, rows: list[dict[str, object]]) -> list[dict[str, object]]:
    ordered = sorted(
        rows,
        key=lambda row: (
            str(row["species"]),
            0 if bool(row["pifc_truth_positive"]) else 1,
            str(row.get("expected_pifc_id", "")),
            str(row["sequence_sha256"]),
        ),
    )
    for index, row in enumerate(ordered, start=1):
        row["pool"] = pool
        row["query_id"] = f"s25_{pool}_{index:05d}"
        row["binary_truth"] = "positive" if row["pifc_truth_positive"] else "negative"
    return ordered


TRUTH_FIELDS = [
    "query_id",
    "pool",
    "source_query_id",
    "species",
    "validation_panel",
    "scientific_name",
    "chinese_name",
    "source_idr_id",
    "protein_id",
    "gene_id",
    "protein_group_id",
    "length",
    "length_bin",
    "sequence",
    "sequence_sha256",
    "position_class",
    "native_species_cluster_label",
    "native_d_min",
    "native_nearest_centroid_sqdist",
    "native_nearest_centroid_euclid",
    "truth_go_bp_ids",
    "truth_go_mf_ids",
    "truth_go_cc_ids",
    "truth_kegg_bases",
    "annotation_mask",
    "annotation_namespace_n",
    "expected_pifc_id",
    "pifc_truth_positive",
    "binary_truth",
    "matched_pair_id",
    "matched_pair_role",
    "matching_tier",
    "matched_length_delta",
    "matched_d_min_delta",
]
