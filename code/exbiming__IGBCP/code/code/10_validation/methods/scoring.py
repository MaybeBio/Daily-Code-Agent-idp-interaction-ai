"""Annotation concordance and matched-pair class metrics for global predictions."""
from __future__ import annotations

import re
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd


GO_RE = re.compile(r"GO:\d+")
NAMESPACES = ("GO_BP", "GO_MF", "GO_CC", "KEGG", "combined")
TRUTH_COLUMNS = {
    "GO_BP": "truth_go_bp_ids",
    "GO_MF": "truth_go_mf_ids",
    "GO_CC": "truth_go_cc_ids",
    "KEGG": "truth_kegg_bases",
}
PRED_COLUMNS = {
    "GO_BP": "go_bp_terms",
    "GO_MF": "go_mf_terms",
    "GO_CC": "go_cc_terms",
    "KEGG": "kegg_terms",
}
BOOTSTRAP_REPLICATES = 2000
BOOTSTRAP_SEED = 20260907


def split_pipe(value: object) -> set[str]:
    text = str(value or "").strip()
    return {token.strip() for token in text.split("|") if token.strip() and token.strip() != "nan"}


def parse_kegg(value: object) -> set[str]:
    output = set()
    for token in str(value or "").split(";"):
        text = token.strip()
        if not text:
            continue
        # Public pIFCmap output has already removed the terminal organism label
        # from Stage7 KEGG descriptions before appending the pathway identifier.
        # Internal pathway qualifiers such as ``- plant``, ``- other``, or
        # ``- HIV-1`` are part of the canonical pathway name and must remain.
        text = re.sub(r"\s+\[[^\]]+\]\s*$", "", text).strip()
        if text:
            output.add(text)
    return output


def truth_terms(row: pd.Series, namespace: str) -> set[str]:
    if namespace == "combined":
        output: set[str] = set()
        for item in TRUTH_COLUMNS:
            output.update(f"{item}:{term}" for term in truth_terms(row, item))
        return output
    return split_pipe(row[TRUTH_COLUMNS[namespace]])


def predicted_terms(row: pd.Series, namespace: str) -> set[str]:
    if namespace == "combined":
        output: set[str] = set()
        for item in PRED_COLUMNS:
            output.update(f"{item}:{term}" for term in predicted_terms(row, item))
        return output
    if namespace == "KEGG":
        return parse_kegg(row.get(PRED_COLUMNS[namespace], ""))
    return set(GO_RE.findall(str(row.get(PRED_COLUMNS[namespace], "") or "")))


def d_min_bin(value: object) -> str:
    number = float(value)
    if number < 3:
        return "1.5-<3"
    if number < 5:
        return "3-<5"
    if number < 10:
        return "5-<10"
    return ">=10"


def choose_rows(group: pd.DataFrame, mode: str, topk: int) -> pd.DataFrame:
    if mode != "cross_global":
        raise ValueError("Only global cluster rankings are evaluated.")
    rank = pd.to_numeric(group["prediction_rank"], errors="coerce").fillna(999999)
    return group.loc[rank <= topk].copy()


def probability_no_match_without_replacement(total: int, matching: int, draws: int) -> float:
    draws = min(draws, total)
    if draws <= 0 or matching <= 0:
        return 1.0
    if total - matching < draws:
        return 0.0
    probability = 1.0
    for offset in range(draws):
        probability *= (total - matching - offset) / (total - offset)
    return probability


def matched_random_probability(
    selected: pd.DataFrame,
    query_truth: set[str],
    namespace: str,
    lookup_by_species: dict[str, list[set[str]]],
    *,
    condition_on_annotation_presence: bool = False,
) -> float:
    p_none = 1.0
    for species, selected_species_rows in selected.groupby("species", sort=False):
        cluster_term_sets = lookup_by_species.get(species, [])
        if condition_on_annotation_presence:
            # Preserve how many emitted rows in this species actually carried
            # an annotation in the evaluated namespace.  This controls for the
            # function reranker's preference for well-annotated clusters and is
            # therefore more conservative than preserving species slots alone.
            draw_n = sum(
                bool(predicted_terms(row, namespace))
                for _, row in selected_species_rows.iterrows()
            )
            cluster_term_sets = [terms for terms in cluster_term_sets if terms]
        else:
            draw_n = len(selected_species_rows)
        match_n = sum(bool(query_truth & terms) for terms in cluster_term_sets)
        p_none *= probability_no_match_without_replacement(len(cluster_term_sets), match_n, draw_n)
    return 1.0 - p_none


def build_lookup(path: Path) -> dict[str, dict[str, list[set[str]]]]:
    frame = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    output: dict[str, dict[str, list[set[str]]]] = {
        namespace: defaultdict(list) for namespace in NAMESPACES
    }
    for _, row in frame.iterrows():
        for namespace in NAMESPACES:
            output[namespace][str(row["species"])].append(predicted_terms(row, namespace))
    return output


def evaluate_cluster_mode(
    truth: pd.DataFrame,
    prediction_path: Path,
    lookup_path: Path,
    mode: str,
) -> pd.DataFrame:
    predictions = pd.read_csv(prediction_path, sep="\t", dtype=str, keep_default_na=False)
    prediction_groups = {query: group for query, group in predictions.groupby("query_id", sort=False)}
    lookup = build_lookup(lookup_path)
    rows = []
    for _, truth_row in truth.iterrows():
        query_id = str(truth_row["query_id"])
        group = prediction_groups.get(query_id)
        if group is None or group.empty:
            raise RuntimeError(f"missing public cluster prediction for {query_id} in {mode}")
        for topk in (1, 3):
            selected = choose_rows(group, mode, topk)
            for namespace in NAMESPACES:
                expected = truth_terms(truth_row, namespace)
                evaluable = bool(expected)
                hit = evaluable and any(expected & predicted_terms(row, namespace) for _, row in selected.iterrows())
                species_slot_baseline = (
                    matched_random_probability(selected, expected, namespace, lookup[namespace])
                    if evaluable
                    else float("nan")
                )
                annotation_presence_baseline = (
                    matched_random_probability(
                        selected,
                        expected,
                        namespace,
                        lookup[namespace],
                        condition_on_annotation_presence=True,
                    )
                    if evaluable
                    else float("nan")
                )
                rows.append(
                    {
                        "query_id": query_id,
                        "protein_group_id": truth_row["protein_group_id"],
                        "species": truth_row["species"],
                        "length_bin": truth_row["length_bin"],
                        "d_min_bin": d_min_bin(truth_row["native_d_min"]),
                        "native_d_min": float(truth_row["native_d_min"]),
                        "mode": mode,
                        "topk": topk,
                        "namespace": namespace,
                        "evaluable": evaluable,
                        "hit": bool(hit),
                        "matched_random_probability": species_slot_baseline,
                        "annotation_presence_matched_random_probability": annotation_presence_baseline,
                        "emitted_row_n": len(selected),
                        "emitted_reference_species": "|".join(selected["species"].astype(str)),
                        "emitted_clusters": "|".join(
                            selected["species"].astype(str) + ":" + selected["nearest_cluster_label"].astype(str)
                        ),
                    }
                )
    return pd.DataFrame(rows)


def grouped_bootstrap(
    frame: pd.DataFrame,
    value_column: str,
    rng: np.random.Generator,
    replicates: int = BOOTSTRAP_REPLICATES,
) -> tuple[float, float]:
    grouped = frame.groupby("protein_group_id", sort=False)[value_column].agg(["sum", "count"])
    if grouped.empty:
        return float("nan"), float("nan")
    sums = grouped["sum"].to_numpy(dtype=float)
    counts = grouped["count"].to_numpy(dtype=float)
    group_n = len(grouped)
    values = np.empty(replicates, dtype=float)
    for index in range(replicates):
        draw = rng.integers(0, group_n, size=group_n)
        values[index] = sums[draw].sum() / counts[draw].sum()
    return float(np.quantile(values, 0.025)), float(np.quantile(values, 0.975))


def grouped_bootstrap_delta(
    frame: pd.DataFrame,
    first: str,
    second: str,
    rng: np.random.Generator,
    replicates: int = BOOTSTRAP_REPLICATES,
) -> tuple[float, float]:
    tmp = frame.assign(_delta=pd.to_numeric(frame[first]) - pd.to_numeric(frame[second]))
    return grouped_bootstrap(tmp, "_delta", rng, replicates)


def summarize_cluster_metrics(long_frame: pd.DataFrame, states=None) -> pd.DataFrame:
    rng = np.random.default_rng(BOOTSTRAP_SEED)
    output = []
    strata = [("all", "all", long_frame)]
    for column in ("species", "length_bin", "d_min_bin"):
        strata.extend((column, str(value), group) for value, group in long_frame.groupby(column, sort=True))
    for stratum_type, stratum, stratum_frame in strata:
        # The study shared one RNG across panels. Resume each retained block
        # without requiring unrelated samples from the original analysis.
        if states is not None and stratum_type in {"all", "species"}:
            rng.bit_generator.state = states[stratum]
        for keys, group in stratum_frame.groupby(["mode", "topk", "namespace"], sort=True):
            evaluable = group[group["evaluable"]].copy()
            if evaluable.empty:
                continue
            observed = float(evaluable["hit"].mean())
            baseline = float(evaluable["matched_random_probability"].mean())
            annotation_baseline = float(
                evaluable["annotation_presence_matched_random_probability"].mean()
            )
            if stratum_type in {"all", "species"}:
                ci_low, ci_high = grouped_bootstrap(evaluable, "hit", rng)
                delta_low, delta_high = grouped_bootstrap_delta(
                    evaluable, "hit", "matched_random_probability", rng
                )
                annotation_delta_low, annotation_delta_high = grouped_bootstrap_delta(
                    evaluable,
                    "hit",
                    "annotation_presence_matched_random_probability",
                    rng,
                )
            else:
                ci_low = ci_high = delta_low = delta_high = float("nan")
                annotation_delta_low = annotation_delta_high = float("nan")
            output.append(
                {
                    "stratum_type": stratum_type,
                    "stratum": stratum,
                    "mode": keys[0],
                    "topk": keys[1],
                    "namespace": keys[2],
                    "evaluable_query_n": len(evaluable),
                    "hit_n": int(evaluable["hit"].sum()),
                    "observed_concordance": observed,
                    "bootstrap_95ci_low": ci_low,
                    "bootstrap_95ci_high": ci_high,
                    "matched_random_expected_concordance": baseline,
                    "observed_minus_random": observed - baseline,
                    "delta_bootstrap_95ci_low": delta_low,
                    "delta_bootstrap_95ci_high": delta_high,
                    "observed_to_random_ratio": observed / baseline if baseline else float("nan"),
                    "annotation_presence_matched_random_expected_concordance": annotation_baseline,
                    "observed_minus_annotation_presence_random": observed - annotation_baseline,
                    "annotation_presence_delta_bootstrap_95ci_low": annotation_delta_low,
                    "annotation_presence_delta_bootstrap_95ci_high": annotation_delta_high,
                    "observed_to_annotation_presence_random_ratio": (
                        observed / annotation_baseline if annotation_baseline else float("nan")
                    ),
                }
            )
    return pd.DataFrame(output)


def pifc_query_table(truth_path: Path, run_dir: Path) -> pd.DataFrame:
    truth = pd.read_csv(truth_path, sep="\t", dtype=str, keep_default_na=False)
    candidates = pd.read_csv(run_dir / "pifcmap_pifc_candidates.tsv", sep="\t", dtype=str, keep_default_na=False)
    calls = pd.read_csv(run_dir / "pifcmap_pifc_calls.tsv", sep="\t", dtype=str, keep_default_na=False)
    candidate_sets = candidates.groupby("query_id")["pifc_id"].agg(lambda values: "|".join(sorted(set(values))))
    call_map = calls.set_index("query_id")["pifc_id"].to_dict()
    rows = []
    for _, row in truth.iterrows():
        query = row["query_id"]
        expected = row["expected_pifc_id"]
        candidate_set = split_pipe(candidate_sets.get(query, ""))
        called = call_map.get(query, "")
        rows.append(
            {
                "query_id": query,
                "protein_group_id": row["protein_group_id"],
                "matched_pair_id": row["matched_pair_id"],
                "species": row["species"],
                "length_bin": row["length_bin"],
                "expected_pifc_id": expected,
                "truth_positive": bool(expected),
                "candidate_set": "|".join(sorted(candidate_set)),
                "expected_in_candidate_set": bool(expected and expected in candidate_set),
                "any_candidate": bool(candidate_set),
                "called_pifc_id": called,
                "any_formal_call": bool(called),
                "formal_call_correct": bool(expected and called == expected),
                "formal_call_wrong_class": bool(called and expected and called != expected),
                "false_positive_call_on_negative": bool(called and not expected),
            }
        )
    return pd.DataFrame(rows)


def pifc_metric_values(frame: pd.DataFrame) -> dict[str, float]:
    positive = frame[frame["truth_positive"]]
    negative = frame[~frame["truth_positive"]]
    tp = int(positive["formal_call_correct"].sum())
    accepted = int(frame["any_formal_call"].sum())
    fn = len(positive) - tp
    fp_negative = int(negative["any_formal_call"].sum())
    tn = len(negative) - fp_negative
    precision = tp / accepted if accepted else float("nan")
    recall = tp / len(positive) if len(positive) else float("nan")
    f1 = 2 * precision * recall / (precision + recall) if precision + recall else float("nan")
    return {
        "query_n": len(frame),
        "truth_positive_n": len(positive),
        "truth_negative_n": len(negative),
        "tp_exact_class": tp,
        "fn_no_or_wrong_class": fn,
        "fp_call_on_negative": fp_negative,
        "tn_no_call_on_negative": tn,
        "wrong_class_call_on_positive_n": int(positive["formal_call_wrong_class"].sum()),
        "formal_call_n": accepted,
        "formal_call_coverage": accepted / len(frame),
        "no_call_rate": 1 - accepted / len(frame),
        "precision_exact_class_among_accepted": precision,
        "selective_risk": 1 - precision,
        "recall_exact_class": recall,
        "f1": f1,
        "specificity": tn / len(negative),
        "false_positive_rate": fp_negative / len(negative),
        "false_negative_rate": fn / len(positive),
        "candidate_recall_exact_class": float(positive["expected_in_candidate_set"].mean()),
        "candidate_coverage": float(frame["any_candidate"].mean()),
    }


def bootstrap_pifc_metrics(frame: pd.DataFrame) -> dict[str, tuple[float, float]]:
    rng = np.random.default_rng(BOOTSTRAP_SEED + 2)
    pairs = sorted(frame["matched_pair_id"].unique())
    by_pair = {pair: group for pair, group in frame.groupby("matched_pair_id", sort=False)}
    collected: dict[str, list[float]] = defaultdict(list)
    for _ in range(BOOTSTRAP_REPLICATES):
        sampled = rng.choice(pairs, size=len(pairs), replace=True)
        boot = pd.concat([by_pair[pair] for pair in sampled], ignore_index=True)
        for metric, value in pifc_metric_values(boot).items():
            if isinstance(value, float):
                collected[metric].append(value)
    return {
        metric: (float(np.nanquantile(values, 0.025)), float(np.nanquantile(values, 0.975)))
        for metric, values in collected.items()
    }


def summarize_pifc(frame: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    overall = pifc_metric_values(frame)
    intervals = bootstrap_pifc_metrics(frame)
    metric_rows = []
    for metric, value in overall.items():
        low, high = intervals.get(metric, (float("nan"), float("nan")))
        metric_rows.append({"scope": "all", "metric": metric, "value": value, "bootstrap_95ci_low": low, "bootstrap_95ci_high": high})
    for species, group in frame.groupby("species", sort=True):
        for metric, value in pifc_metric_values(group).items():
            metric_rows.append({"scope": species, "metric": metric, "value": value, "bootstrap_95ci_low": float("nan"), "bootstrap_95ci_high": float("nan")})

    per_class = []
    positives = frame[frame["truth_positive"]]
    for pifc, group in positives.groupby("expected_pifc_id", sort=True):
        per_class.append(
            {
                "pifc_id": pifc,
                "positive_n": len(group),
                "candidate_hit_n": int(group["expected_in_candidate_set"].sum()),
                "candidate_recall": float(group["expected_in_candidate_set"].mean()),
                "formal_correct_n": int(group["formal_call_correct"].sum()),
                "formal_recall": float(group["formal_call_correct"].mean()),
                "wrong_class_call_n": int(group["formal_call_wrong_class"].sum()),
                "no_call_n": int((~group["any_formal_call"]).sum()),
            }
        )

    confusion = (
        frame.assign(
            expected_label=frame["expected_pifc_id"].replace("", "negative"),
            called_label=frame["called_pifc_id"].replace("", "no_call"),
        )
        .groupby(["expected_label", "called_label"], sort=True)
        .size()
        .reset_index(name="query_n")
    )
    return pd.DataFrame(metric_rows), pd.DataFrame(per_class), confusion


def pifc_intuitive_summary(queries, source_order):
    output = []
    scopes = [("all", queries)]+[(species, queries[queries["species"].eq(species)]) for species in source_order]
    for scope, group in scopes:
        n = len(group)
        if not n:
            output.append({"scope": scope, "query_n": 0, "positive_n": 0, "negative_n": 0, "status": "no_eligible_panel_queries"})
            continue
        original = pifc_metric_values(group)
        pos = group[group["truth_positive"]]
        neg = group[~group["truth_positive"]]
        tp_any = int(pos["any_formal_call"].sum())
        fn_none = len(pos)-tp_any
        tp_exact = int(original["tp_exact_class"])
        tn = int(original["tn_no_call_on_negative"])
        fp = int(original["fp_call_on_negative"])
        safe = lambda a, b: a/b if b else float("nan")
        output.append({"scope": scope, "status": "evaluated", "query_n": n, "positive_n": len(pos), "negative_n": len(neg),
            "correct_class_positive_n": tp_exact, "wrong_class_positive_n": int(original["wrong_class_call_on_positive_n"]),
            "no_call_positive_n": fn_none, "correct_negative_n": tn, "false_positive_negative_n": fp,
            "exact_class_overall_accuracy": (tp_exact+tn)/n,
            "exact_class_precision_among_calls": original["precision_exact_class_among_accepted"],
            "exact_class_positive_recall": original["recall_exact_class"],
            "exact_class_miss_rate_including_wrong_class": original["false_negative_rate"],
            "binary_presence_accuracy": (tp_any+tn)/n,
            "binary_false_positive_rate": safe(fp, len(neg)), "binary_false_negative_rate_no_call": safe(fn_none, len(pos)),
            "binary_specificity": safe(tn, len(neg)), "candidate_recall_exact_class": original["candidate_recall_exact_class"],
            "formal_call_coverage": original["formal_call_coverage"]})
    return pd.DataFrame(output)
