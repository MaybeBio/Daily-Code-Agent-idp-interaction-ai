"""Sample positives by species and class, then match within species."""
import random
from collections import Counter, defaultdict

from . import native as old


def require(condition, message):
    if not condition:
        raise ValueError(message)


def positive(row):
    return bool(row.get("expected_pifc_id", ""))


def finalize_new(pool, records):
    result = old.finalize_pool(pool, records)
    for row in result:
        row["query_id"] = row["query_id"].replace("s25_", "s31_", 1)
        if row.get("matched_pair_id"):
            row["matched_pair_id"] = row["matched_pair_id"].replace("stage25_", "stage31_", 1)
    return result


def filter_candidates(candidates, development, reference):
    labels = defaultdict(set)
    for row in candidates:
        labels[row["sequence"]].add(row["expected_pifc_id"] or "negative")
    conflicts = {seq for seq, values in labels.items() if len(values) > 1}
    eligible, exclusions = [], []
    for row in candidates:
        sequence = row["sequence"]
        reasons = []
        if sequence in conflicts:
            reasons.append("conflicting_expected_pifc_for_exact_sequence")
        if sequence in development:
            reasons.append("used_in_stage09_or_stage10_development")
        if sequence in reference:
            reasons.append("exact_match_to_plant17_reference")
        if reasons:
            exclusions.append({"species": row["species"], "source_idr_id": row["source_idr_id"],
                "sequence_sha256": row["sequence_sha256"], "expected_pifc_id": row["expected_pifc_id"],
                "exclusion_reasons": "+".join(reasons)})
        else:
            eligible.append(row)
    conflict_records = [{"sequence_sha256": old.sha256_text(seq), "labels": "|".join(sorted(labels[seq]))}
                        for seq in sorted(conflicts, key=old.sha256_text)]
    return eligible, exclusions, conflict_records


def positive_quotas(candidates, target, seed, used):
    # Use species and class as the two strata for the largest-remainder allocator.
    shadows = [dict(row, length_bin=str(row["species"]), annotation_mask=str(row["expected_pifc_id"]))
               for row in candidates if positive(row) and row["sequence"] not in used]
    sampled = old.stratified_sample(shadows, target, random.Random(seed), used)
    return Counter((str(row["species"]), str(row["expected_pifc_id"])) for row in sampled)


def choose_balanced(candidates, target, seed, used):
    quotas = positive_quotas(candidates, target, seed, used)
    availability = defaultdict(list)
    negatives = defaultdict(list)
    for row in candidates:
        if row["sequence"] in used:
            continue
        if positive(row):
            availability[(str(row["species"]), str(row["expected_pifc_id"]))].append(row)
        else:
            negatives[str(row["species"])].append(row)
    rng, selected = random.Random(seed), []
    order = sorted(quotas, key=lambda key: (len(availability[key])/quotas[key], key[0], key[1]))
    for key in order:
        chosen = old.quota_sample(availability[key], quotas[key], rng, used)
        selected.extend(chosen)
        used.update(str(row["sequence"]) for row in chosen)
    require(len(selected) == target, "Positive quota did not reach the frozen target")
    positives, matched = old.match_negatives(selected, negatives, used, rng)
    require(len(matched) == target, "Negative matching did not reach the frozen target")
    return finalize_new("pifc_binary_balanced", positives+matched), quotas, rng
