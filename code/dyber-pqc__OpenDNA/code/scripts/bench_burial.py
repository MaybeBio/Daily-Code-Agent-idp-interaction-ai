"""Score the burial head against the sets NetSurfP reports on.

    python scripts/bench_burial.py inspect   CB513_HHblits.npz
    python scripts/bench_burial.py prepare   CB513_HHblits.npz outdir/
    python scripts/bench_burial.py score     outdir/reference.csv predictions.csv
    python scripts/bench_burial.py coverage  outdir/reference.csv predictions.csv \
                                             models/burial.metadata.json
    python scripts/bench_burial.py check-layout CB513_HHblits.npz
    python scripts/bench_burial.py baseline     CB513_HHblits.npz
    python scripts/bench_burial.py homology  cath-domain-list.txt cath-domain-seqs.fa \
                                             train.parquet CB513_HHblits.npz \
                                             outdir/reference.csv predictions.csv
    python scripts/bench_burial.py self-test

`prepare` turns one of the NetSurfP-2.0 test archives into a FASTA to predict
on and a reference table of their own accessibility values. `score` compares a
`predict --task burial --format csv` run against that reference. Nothing here
downloads anything and nothing is vendored into this repository: the archive
is fetched by hand from DTU, and only numbers come back.

Like `validate_caid.py` this is deliberately Python and deliberately shares no
code with the Rust that produces the predictions. A checker written in the same
language against the same types mostly checks that the code equals itself.

# Why their accessibility and not ours

Because the published figures cannot be reproduced any other way. The
NetSurfP-3.0 paper states the metric -- "For relative surface accessibility
(RSA), we calculated the Pearson correlation coefficient (PCC)" -- and its
Table 2 gives the values this script prints alongside. It does **not** state
which table of per-residue maximum accessible area normalises the ground
truth, which program computed the absolute areas, or whether they were
computed on the isolated chain or in a complex. Those three choices move an
RSA number, so a ground truth recomputed here could not be told apart from a
worse model.

Scoring against the accessibility values in their own archive sidesteps all
three: whatever conventions they used are baked into the reference, so the
comparison is like for like. The cost is that the reference is not
independently derived, which is why `--recomputed` exists, below.

# The second number, and why the gap between them is the real result

This project computes accessibility from coordinates with its own DSSP, over
the whole chain, normalised by the theoretical maxima of Tien et al. (2013).
Passing `--recomputed <csv>` scores against that instead, over the same
targets. Neither number alone says much. The difference between them measures
how much of a published comparison is convention rather than skill, and that
is the figure worth reporting, because nobody else reports it.

# What this script will not do

Guess. The feature indices below come from the dataset description on DTU's
NetSurfP-2.0 page and have not been checked against an actual archive, because
none was downloaded when this was written. Every assumption is asserted at
runtime and the script refuses rather than returning a number it cannot stand
behind. Run `inspect` first; if the layout differs, the indices are flags.
"""

import csv
import hashlib
import json
import os
import sys
from collections import Counter

import numpy as np

# Feature columns of the NetSurfP-2.0 archives. The dataset description on
# https://services.healthtech.dtu.dk/services/NetSurfP-2.0/ gives 52 and 55;
# the rest were read out of CB513_HHblits.npz (513 targets, 874 x 68) and are
# asserted at runtime rather than trusted.
VALID_INDEX = 50     # 1 for a real position, 0 for padding. Authoritative.
MASK_INDEX = 52      # 1 for a position their evaluation counts.
ASA_INDEX = 53       # absolute accessible area, square angstroms.
RSA_INDEX = 55       # relative accessibility: ASA / max, clipped at 1.0.
MAXASA_INDEX = 67    # the per-residue maximum that normalises it.
ONEHOT = slice(0, 20)

# The one-hot alphabet. A position inside the sequence with no bit set is a
# non-standard residue, not padding: CB513 has those, and they become 'X'.
ALPHABET = "ACDEFGHIKLMNPQRSTVWY"
UNKNOWN = "X"

# Maximum accessible area per residue (Tien et al. 2013, theoretical), as in
# `crates/opendna-analysis/src/sasa.rs`. Kept here so the two can be compared
# without sharing code.
TIEN_THEORETICAL = {
    "A": 129.0, "C": 167.0, "D": 193.0, "E": 223.0, "F": 240.0,
    "G": 104.0, "H": 224.0, "I": 197.0, "K": 236.0, "L": 201.0,
    "M": 224.0, "N": 195.0, "P": 159.0, "Q": 225.0, "R": 274.0,
    "S": 155.0, "T": 172.0, "V": 174.0, "W": 285.0, "Y": 263.0,
}

# NetSurfP's own Table 2 (Hoie et al., NAR 2022), RSA as Pearson. Printed
# beside our number so the comparison is on the page rather than in a memory.
PUBLISHED = {
    "CB513": {"NetSurfP-2.0": 0.791, "NetSurfP-3.0": 0.793},
    "TS115": {"NetSurfP-2.0": 0.771, "NetSurfP-3.0": 0.776},
    "CASP12": {"NetSurfP-2.0": 0.728, "NetSurfP-3.0": 0.707},
    "CASP14_FM": {"NetSurfP-3.0": 0.599},
}


def pearson(x, y):
    """Pearson correlation, which is what NetSurfP reports."""
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    xc, yc = x - x.mean(), y - y.mean()
    denominator = np.sqrt((xc * xc).sum() * (yc * yc).sum())
    if denominator == 0:
        raise ValueError("a constant input has no correlation; refusing to report 0.0 as one")
    return float((xc * yc).sum() / denominator)


def _ranks(values):
    """Ranks with ties averaged, so Spearman matches the usual definition."""
    values = np.asarray(values, dtype=float)
    order = values.argsort(kind="stable")
    ranks = np.empty(len(values), dtype=float)
    ranks[order] = np.arange(len(values), dtype=float)
    # Average within each run of equal values.
    sorted_values = values[order]
    start = 0
    for index in range(1, len(values) + 1):
        if index == len(values) or sorted_values[index] != sorted_values[start]:
            ranks[order[start:index]] = (start + index - 1) / 2.0
            start = index
    return ranks


def spearman(x, y):
    """Spearman correlation, which is what this project's model cards report."""
    return pearson(_ranks(x), _ranks(y))


def inspect(path):
    """Print what is actually in an archive, before trusting any index."""
    with np.load(path, allow_pickle=True) as archive:
        print(f"{path}\n  keys: {list(archive.keys())}")
        for key in archive:
            value = archive[key]
            print(f"  {key}: shape={value.shape} dtype={value.dtype}")
            if value.ndim == 3:
                print(f"    features: {value.shape[2]}; "
                      f"rsa index {RSA_INDEX} and mask index {MASK_INDEX} must be below that")
    return 0


def _features_and_ids(archive):
    """The (N, L, F) feature block and the per-target identifiers."""
    ids = next((archive[k] for k in ("pdbids", "ids", "names") if k in archive), None)
    if ids is None:
        raise SystemExit(f"no identifier array among {list(archive.keys())}; pass --ids-key")
    block = next((archive[k] for k in archive if archive[k].ndim == 3), None)
    if block is None:
        raise SystemExit("no 3-dimensional feature array in the archive")
    if len(ids) != block.shape[0]:
        raise SystemExit(f"{len(ids)} identifiers against {block.shape[0]} targets")
    return block, [str(i) for i in np.asarray(ids).ravel()]


def load(path, rsa_index=RSA_INDEX, mask_index=MASK_INDEX, convention=None):
    """Targets as (identifier, sequence, rsa, mask), padding removed.

    `convention="tien"` renormalises their absolute areas by the Tien et al.
    theoretical maxima instead of theirs, which isolates the effect of the
    convention alone: same areas, same chain, same program, different divisor.
    """
    with np.load(path, allow_pickle=True) as archive:
        block, ids = _features_and_ids(archive)
    needed = max(rsa_index, mask_index, VALID_INDEX, ASA_INDEX, MAXASA_INDEX)
    if block.shape[2] <= needed:
        raise SystemExit(
            f"the archive has {block.shape[2]} features, so index {needed} does not "
            f"exist; run `inspect` and pass the right ones"
        )
    # Whether the evaluation mask means anything is a property of the archive,
    # not of one target. CB513 carries a real mask and two of its 513 targets
    # are masked out entirely; treating those as "no mask, so score it all"
    # would put 350 residues back that NetSurfP excluded. A set that carries no
    # mask at all is a different case, and only then is everything scored.
    masked = bool((block[:, :, mask_index] > 0).any())
    # CB513 is 513 regions over 434 proteins, so an identifier can appear up to
    # four times. The prediction CSV is keyed by name, so a repeat would collide
    # and the two regions would be indistinguishable. Repeats get an occurrence
    # suffix; identifiers that appear once are left alone.
    totals = Counter(ids)
    seen_so_far = Counter()
    unique = []
    for identifier in ids:
        seen_so_far[identifier] += 1
        unique.append(
            f"{identifier}#{seen_so_far[identifier]}" if totals[identifier] > 1 else identifier
        )
    targets, dropped = [], []
    for name, rows in zip(unique, block):
        valid = np.asarray(rows[:, VALID_INDEX], dtype=float)
        if not np.all(np.isin(np.round(valid, 6), (0.0, 1.0))):
            raise SystemExit(f"{name}: column {VALID_INDEX} is not a 0/1 mask")
        length = int(valid.sum())
        if length == 0:
            raise SystemExit(f"{name}: no valid positions")
        if not np.all(valid[:length] > 0):
            raise SystemExit(
                f"{name}: valid positions are not a prefix, so the padding is not trailing"
            )
        onehot = rows[:length, ONEHOT]
        hits = onehot.sum(axis=1)
        if not np.all(np.isin(np.round(hits, 6), (0.0, 1.0))):
            raise SystemExit(f"{name}: the one-hot block is not at {ONEHOT}; run `inspect`")
        sequence = "".join(
            UNKNOWN if hit == 0 else ALPHABET[i]
            for hit, i in zip(hits, onehot.argmax(axis=1))
        )
        mask = np.asarray(rows[:length, mask_index], dtype=float)
        if not np.all(np.isin(np.round(mask, 6), (0.0, 1.0))):
            raise SystemExit(f"{name}: the mask at index {mask_index} is not 0/1")
        if not masked:
            mask = np.ones_like(mask)

        if convention == "tien":
            asa = np.asarray(rows[:length, ASA_INDEX], dtype=float)
            maxima = np.array(
                [TIEN_THEORETICAL.get(aa, np.nan) for aa in sequence], dtype=float
            )
            with np.errstate(invalid="ignore", divide="ignore"):
                rsa = np.clip(asa / maxima, 0.0, 1.0)
            # A non-standard residue has no maximum, so it cannot be scored.
            mask = np.where(np.isnan(maxima), 0.0, mask)
            rsa = np.nan_to_num(rsa, nan=0.0)
        elif convention is None:
            rsa = np.asarray(rows[:length, rsa_index], dtype=float)
        else:
            raise SystemExit(f"unknown convention {convention!r}; use 'tien' or omit it")

        scored = mask > 0
        if scored.sum() == 0:
            dropped.append(name)
            continue
        low, high = float(rsa[scored].min()), float(rsa[scored].max())
        if low < -0.01 or high > 1.5:
            raise SystemExit(
                f"{name}: accessibility spans {low:.3f}..{high:.3f}, which is not a relative "
                f"scale; index {rsa_index} is probably not RSA"
            )
        targets.append((name, sequence, rsa, mask))
    if dropped:
        print(f"excluded by the evaluation mask: {len(dropped)} targets ({', '.join(dropped[:4])})")
    if not targets:
        raise SystemExit("every target was masked out; check --mask-index")
    return targets


def prepare(path, outdir, rsa_index=RSA_INDEX, mask_index=MASK_INDEX, convention=None):
    """Write the FASTA to predict on and the reference to score against."""
    import os

    targets = load(path, rsa_index, mask_index, convention)
    os.makedirs(outdir, exist_ok=True)
    suffix = f"_{convention}" if convention else ""
    fasta = os.path.join(outdir, "targets.fasta")
    reference = os.path.join(outdir, f"reference{suffix}.csv")
    with open(fasta, "w", encoding="utf-8", newline="\n") as handle:
        for name, sequence, _, _ in targets:
            handle.write(f">{name}\n{sequence}\n")
    with open(reference, "w", encoding="utf-8", newline="\n") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(["name", "position", "residue", "rsa", "evaluate"])
        for name, sequence, rsa, mask in targets:
            for index, residue in enumerate(sequence):
                writer.writerow(
                    [name, index + 1, residue, f"{rsa[index]:.6f}", int(mask[index])]
                )
    evaluated = sum(int(m.sum()) for _, _, _, m in targets)
    convention_note = (
        " (renormalised by Tien et al. theoretical maxima)" if convention else " (their own values)"
    )
    print(f"{len(targets)} targets, {evaluated} residues to evaluate{convention_note}")
    print(f"  {fasta}\n  {reference}")
    print("\nnext:\n  opendna predict --task burial --format csv "
          f"--input {fasta} > predictions.csv")
    return 0


def read_predictions(path, column="accessibility"):
    """A `--format csv` burial run, keyed by (name, position)."""
    values, seen = {}, set()
    with open(path, encoding="utf-8") as handle:
        rows = (line for line in handle if not line.startswith("#"))
        for row in csv.DictReader(rows):
            if column not in row:
                raise SystemExit(f"{path} has no {column} column; columns are {list(row)}")
            key = (row["name"], int(row["position"]))
            if key in seen:
                raise SystemExit(f"{path} repeats {key}")
            seen.add(key)
            values[key] = (float(row[column]), row.get("residue", ""))
    if not values:
        raise SystemExit(f"{path} has no rows")
    return values


def read_reference(path):
    """The table `prepare` wrote, or a recomputed one in the same shape."""
    reference = {}
    with open(path, encoding="utf-8") as handle:
        rows = (line for line in handle if not line.startswith("#"))
        for row in csv.DictReader(rows):
            key = (row["name"], int(row["position"]))
            evaluate = int(row.get("evaluate", 1))
            reference[key] = (float(row["rsa"]), row.get("residue", ""), evaluate)
    if not reference:
        raise SystemExit(f"{path} has no rows")
    return reference


def score(reference_path, predictions_path, label=None):
    """Report Pearson and Spearman, pooled and per target."""
    reference, predictions = read_reference(reference_path), read_predictions(predictions_path)
    missing = [k for k in reference if reference[k][2] and k not in predictions]
    if missing:
        raise SystemExit(
            f"{len(missing)} evaluated residues have no prediction, first {missing[:3]}; "
            "scoring a subset would not be comparable to a published figure"
        )
    truth, predicted, per_target = [], [], {}
    for key, (rsa, residue, evaluate) in reference.items():
        if not evaluate or key not in predictions:
            continue
        value, predicted_residue = predictions[key]
        if residue and predicted_residue and residue != predicted_residue:
            raise SystemExit(
                f"{key}: reference says {residue}, prediction says {predicted_residue}; "
                "the two are not aligned and any correlation would be meaningless"
            )
        truth.append(rsa)
        predicted.append(value)
        per_target.setdefault(key[0], ([], []))
        per_target[key[0]][0].append(rsa)
        per_target[key[0]][1].append(value)

    if len(truth) < 2:
        raise SystemExit("fewer than two evaluated residues; nothing to correlate")

    print(f"residues scored: {len(truth)} over {len(per_target)} targets")
    print(f"\npooled over all residues")
    print(f"  Pearson  {pearson(truth, predicted):.4f}   <- the metric NetSurfP reports")
    print(f"  Spearman {spearman(truth, predicted):.4f}   <- the metric this project's cards report")

    usable = [(pearson(t, p), name) for name, (t, p) in per_target.items()
              if len(t) > 1 and len(set(t)) > 1 and len(set(p)) > 1]
    if usable:
        values = np.array([v for v, _ in usable])
        print(f"\nper target, then averaged ({len(usable)} of {len(per_target)} usable)")
        print(f"  Pearson  {values.mean():.4f}  median {np.median(values):.4f}")
        worst = sorted(usable)[:3]
        print("  worst: " + ", ".join(f"{name} {value:.3f}" for value, name in worst))

    print("\nThe paper does not say whether its figure is pooled or averaged per target, so both\n"
          "are here. Compare like with like before claiming a standing.")

    if label and label in PUBLISHED:
        print(f"\npublished for {label} (Hoie et al., NAR 2022, Table 2; Pearson):")
        for method, value in PUBLISHED[label].items():
            print(f"  {method}: {value}")
        print("Those were computed on their ground truth with conventions the paper does not\n"
              "state. Read any difference as a comparison of pipelines, not only of models.")
    return 0


# Figures measured by other commands of this script, or by the runs recorded in
# docs/BENCHMARKS.md, which `report` needs in order to state what they mean.
#
# They are here rather than in the card's prose because a number in a published
# card should sit next to the command that produces it. Each line names that
# command; re-running it is how you check this block has not gone stale.
MEASURED = {
    # `bench_burial.py baseline <archive>` -- Kyte-Doolittle hydrophobicity,
    # no training and no parameters.
    "baseline_pearson": {"CB513": 0.410, "TS115": 0.388, "CASP12": 0.293},
    # `bench_burial.py score` against reference_tien.csv instead of
    # reference.csv: how much the per-residue maximum convention moves it.
    "convention_delta": {"CB513": 0.0007, "TS115": 0.0002, "CASP12": 0.012},
    # Targets longer than the embedder's 1024-residue limit, covered by
    # overlapping windows; from the predict run's own log.
    "windowed_targets": {"CB513": 0, "TS115": 1, "CASP12": 1},
    # `mmseqs easy-search <set> <training sequences>` at 30% identity and 80%
    # coverage, the same parameters the dataset build clusters with.
    "with_training_relative": {
        "CB513": (130, 511, 25.4),
        "TS115": (7, 115, 6.1),
        "CASP12": (0, 21, 0.0),
    },
    # CB513 restricted to the targets with no training relative.
    "cb513_ablation": {"targets": 381, "pearson": 0.7407},
    # The same trivial model given an alignment profile rather than a single
    # sequence: how much the profile is worth on each set.
    "profile_gain": {"CB513": 0.057, "TS115": 0.048, "CASP12": 0.037},
    # The 751-domain head this one replaced, scored by this script on the same
    # three archives.
    "previous_head": {
        "domains": 751,
        "pearson": {"CB513": 0.7391, "TS115": 0.5739, "CASP12": 0.4163},
        "residue_multiple": 9.9,
    },
    # Hoie et al., NAR 2022: the training set NetSurfP-2.0 was fitted on, end
    # to end rather than on frozen embeddings.
    "netsurfp_training_proteins": 10337,
    # `bench_burial.py coverage <reference> <predictions> <metadata>` for each
    # set: what the 90% conformal band actually covers out of domain, the
    # half-width that would have reached 90%, and the error on that set.
    "interval_coverage_90": {
        "CB513": {"achieved": 0.769, "needed_half_width": 0.3471, "mae": 0.1449},
        "TS115": {"achieved": 0.701, "needed_half_width": 0.4188, "mae": 0.1727},
        "CASP12": {"achieved": 0.644, "needed_half_width": 0.4466, "mae": 0.1940},
    },
    # `bench_burial.py homology <cath list> <cath seqs> <train.parquet>
    # <archive> <reference> <predictions> --set <name>` against CATH 4.4
    # S100: how many of each set's chains carry a CATH classification at all,
    # how many of those share a topology with the training domains, and what
    # the head scores on each stratum. `classified` is the denominator that
    # matters; `unclassified` is CATH's coverage, not the proteins' novelty.
    "fold_overlap": {
        "CB513": {"targets": 511, "classified": 459, "shared_topology": 375,
                  "shared_superfamily": 360, "pearson_shared": 0.7479,
                  "pearson_unshared": 0.7536, "unshared_targets": 84,
                  "pearson_unclassified": 0.7523},
        "TS115": {"targets": 115, "classified": 35, "shared_topology": 27,
                  "shared_superfamily": 25, "pearson_shared": 0.6334,
                  "pearson_unshared": 0.6196, "unshared_targets": 8,
                  "pearson_unclassified": 0.5637},
        "CASP12": {"targets": 21, "classified": 1, "shared_topology": 1,
                   "shared_superfamily": 1, "pearson_shared": 0.5321,
                   "pearson_unshared": None, "unshared_targets": 0,
                   "pearson_unclassified": 0.4138},
    },
}


def _count_word(n):
    """Small counts read better as words in a sentence than as digits."""
    return {0: "no", 1: "one", 2: "two", 3: "three"}.get(n, str(n))


def verify_predictions(predictions_path, metadata_path="models/burial.metadata.json"):
    """Refuse a prediction file that the installed head did not produce.

    This exists because it happened. `datasets/cache/netsurfp/*/predictions.csv`
    held the *previous* head's output, three hours older than the weights that
    replaced it, and `report` recomputes its figures from whatever file it is
    handed. Regenerating the card from them produced a published card quoting
    the old head's accuracy, and nothing complained: the card matched the
    generator exactly, because the generator had been given the wrong input.
    The card test compares a card to its generator, which cannot catch this.

    `opendna predict -o <file>` writes `<file>.manifest.json` naming the head's
    weight digest and the digest of its own output. Both are checked. A
    prediction file with no manifest is refused rather than trusted, because an
    unverifiable input is exactly how this went wrong.
    """
    stem = predictions_path[:-4] if predictions_path.endswith(".csv") else predictions_path
    manifest_path = f"{stem}.manifest.json"
    if not os.path.exists(manifest_path):
        raise SystemExit(
            f"{predictions_path} has no {manifest_path} beside it, so which head produced "
            "it cannot be established. Re-run `opendna predict --task burial -o <file>`; "
            "scoring an unidentified prediction file is how a card comes to quote a head "
            "that is no longer installed."
        )
    manifest = json.load(open(manifest_path, encoding="utf-8"))
    metadata = json.load(open(metadata_path, encoding="utf-8"))

    produced = manifest.get("head", {}).get("weights_sha256")
    installed = metadata.get("weights_sha256")
    if not produced or not installed:
        raise SystemExit(
            f"{manifest_path} or {metadata_path} records no weight digest; "
            "the two cannot be compared"
        )
    if produced != installed:
        raise SystemExit(
            f"{predictions_path} was produced by head {produced[:16]} but "
            f"{metadata_path} describes {installed[:16]}. These are different weights and "
            "any figure from them would describe a head nobody can obtain."
        )

    recorded = manifest.get("output", {}).get("sha256")
    if recorded:
        digest = hashlib.sha256()
        with open(predictions_path, "rb") as handle:
            for chunk in iter(lambda: handle.read(1 << 20), b""):
                digest.update(chunk)
        if digest.hexdigest() != recorded:
            raise SystemExit(
                f"{predictions_path} has changed since {manifest_path} was written "
                f"({digest.hexdigest()[:16]} against {recorded[:16]}); the manifest no "
                "longer describes the file it names"
            )
    return produced


def _plural(n, noun):
    """`1 target`, `8 targets`. A published table saying "1 targets" invites the
    reader to wonder what else was not checked."""
    return f"{n} {noun}" if n == 1 else f"{n} {noun}s"


def _set_figures(reference_path, predictions_path):
    """This head's figures for one set, computed the same way `score` does."""
    reference = read_reference(reference_path)
    predictions = read_predictions(predictions_path)
    truth, predicted, targets = [], [], set()
    for key, (rsa, residue, evaluate) in reference.items():
        if not evaluate or key not in predictions:
            continue
        value, predicted_residue = predictions[key]
        if residue and predicted_residue and residue != predicted_residue:
            raise SystemExit(f"{key}: reference and prediction residues disagree")
        truth.append(rsa)
        predicted.append(value)
        targets.add(key[0])
    if len(truth) < 2:
        raise SystemExit(f"{reference_path}: fewer than two evaluated residues")
    return {
        "targets": len(targets),
        "residues": len(truth),
        "pearson": pearson(truth, predicted),
        "spearman": spearman(truth, predicted),
    }


def report(out_path, pairs, metrics_path="models/burial.metrics.json"):
    """Write the card's benchmark report for the three NetSurfP sets.

    Every figure this head contributes is computed here from the same archives
    and predictions `score` reads. The published comparators come from
    PUBLISHED and the auxiliary measurements from MEASURED, both of which say
    where they came from.
    """
    sets = ["CB513", "TS115", "CASP12"]
    # Before anything is computed: this writes a file that becomes a published
    # card, so the predictions behind it are checked against the installed head
    # rather than assumed to be its output. See `verify_predictions`.
    for name, (_, pred) in zip(sets, pairs):
        print(f"{name}: predictions from head {verify_predictions(pred)[:16]}")
    figures = {name: _set_figures(ref, pred) for name, (ref, pred) in zip(sets, pairs)}
    with open(metrics_path, encoding="utf-8") as handle:
        metrics = json.load(handle)
    held_out_pearson = metrics["test"]["pearson"]
    held_out_spearman = metrics["test"]["spearman"]

    base = MEASURED["baseline_pearson"]
    previous = MEASURED["previous_head"]
    folds = MEASURED["fold_overlap"]
    mine = {s: figures[s]["pearson"] for s in sets}
    nsp2 = {s: PUBLISHED[s]["NetSurfP-2.0"] for s in sets}

    def retained(values):
        return 100.0 * values["CASP12"] / values["CB513"]

    gaps = [nsp2[s] - mine[s] for s in sets]
    deltas = [mine[s] - previous["pearson"][s] for s in sets]
    rel = MEASURED["with_training_relative"]
    ablation = MEASURED["cb513_ablation"]
    profile = MEASURED["profile_gain"]
    conv = MEASURED["convention_delta"]
    win = MEASURED["windowed_targets"]

    body = [
        {"kind": "prose", "text":
            "Three sets, scored against NetSurfP's own accessibility values, Pearson because "
            "that is what their Table 2 reports:"},
        {"kind": "table",
         "headers": ["Set", "Targets", "Residues", "This head", "NetSurfP-2.0", "NetSurfP-3.0"],
         "rows": [[s, f"{figures[s]['targets']}", f"{figures[s]['residues']:,}",
                   f"**{mine[s]:.3f}**", f"{nsp2[s]:.3f}",
                   f"{PUBLISHED[s]['NetSurfP-3.0']:.3f}"] for s in sets]},
        {"kind": "prose", "text":
            f"**Read the spread before the numbers.** The gap to NetSurfP widens from "
            f"{gaps[0]:.2f} on CB513 to {gaps[1]:.2f} on TS115 to {gaps[2]:.2f} on CASP12, "
            "while their own figures barely move across the same three sets. Whatever makes "
            "the later sets harder costs this head about five times what it costs them. "
            "Reporting CB513 alone would have been flattering and wrong."},
        {"kind": "prose", "text":
            f"Length does not explain it: TS115 is the shorter set and scores "
            f"{mine['CB513'] - mine['TS115']:.2f} worse. Nor does windowing past the embedder's "
            f"1024-residue limit, which touches {_count_word(win['TS115'])} target in TS115, "
            f"{_count_word(win['CASP12'])} in CASP12 and none in CB513. Nor does chain context: "
            f"CB513 has more non-A chains "
            f"than either. Nor the normalisation convention, which moves the three figures by "
            f"{conv['CB513']}, {conv['TS115']} and {conv['CASP12']}."},
        {"kind": "prose", "text":
            "**Relatedness to the training data does not explain the spread, and this was "
            "measured rather than assumed or bounded.** Each set was searched with `mmseqs` "
            "against the 7,363 sequences this head actually trained on, at the same 30% "
            "identity and 80% coverage the build clustered with. That is a direct count, not "
            "an upper bound inferred from the whole of CATH. The share of targets with a "
            f"training relative is **{rel['CB513'][2]}% for CB513 ({rel['CB513'][0]} of "
            f"{rel['CB513'][1]}), {rel['TS115'][2]}% for TS115 ({rel['TS115'][0]} of "
            f"{rel['TS115'][1]}), and {rel['CASP12'][2]:.0f}% for CASP12 ({rel['CASP12'][0]} of "
            f"{rel['CASP12'][1]})**, which tracks the scores. Scoring CB513 over only the "
            f"{ablation['targets']} targets with *no* training relative gives "
            f"**{ablation['pearson']:.4f}, against {mine['CB513']:.4f} for the full set**: "
            f"relatedness is worth about {mine['CB513'] - ablation['pearson']:.3f} Pearson "
            "here, so it inflates the easy set slightly and cannot account for a "
            f"{gaps[2]:.2f} gap. CASP12 has no training relative at all, so the hardest figure "
            "on this page is uncontaminated by construction, and it is the lowest one."},
        {"kind": "prose", "text":
            f"An earlier head trained on {previous['domains']} domains showed *no* such effect "
            "\u2014 removing related CB513 targets slightly raised its score. Growing the "
            "training pool tenfold is what turned a null result into a small positive one, "
            "which is the direction to expect and worth stating plainly rather than reporting "
            "only the flattering earlier version."},
        {"kind": "prose", "text":
            "**What does explain it, measured against a baseline with nothing to hide.** A "
            "trivial Kyte-Doolittle hydrophobicity lookup \u2014 no training, no parameters "
            f"\u2014 scores {base['CB513']:.3f}, {base['TS115']:.3f} and {base['CASP12']:.3f} "
            "on the three sets. So part of the spread is intrinsic: accessibility on the later "
            "sets is simply less predictable from sequence composition, for anything. Set "
            "beside that baseline:"},
        {"kind": "table",
         "headers": ["", "CB513", "TS115", "CASP12", "Retained"],
         "rows": [
             ["Trivial hydrophobicity", f"{base['CB513']:.3f}", f"{base['TS115']:.3f}",
              f"{base['CASP12']:.3f}", f"{retained(base):.1f}%"],
             ["This head", f"{mine['CB513']:.3f}", f"{mine['TS115']:.3f}",
              f"{mine['CASP12']:.3f}", f"**{retained(mine):.1f}%**"],
             ["NetSurfP-2.0", f"{nsp2['CB513']:.3f}", f"{nsp2['TS115']:.3f}",
              f"{nsp2['CASP12']:.3f}", f"{retained(nsp2):.1f}%"],
         ]},
        {"kind": "prose", "text":
            f"As lift over that baseline, this head falls from "
            f"{mine['CB513'] / base['CB513']:.2f}x to {mine['CASP12'] / base['CASP12']:.2f}x "
            f"while NetSurfP rises from {nsp2['CB513'] / base['CB513']:.2f}x to "
            f"{nsp2['CASP12'] / base['CASP12']:.2f}x. **This head adds least where it is needed "
            "most**: close to the state of the art on the easy set, closer to a lookup table "
            "than to NetSurfP on the hard one."},
        {"kind": "prose", "text":
            "Two candidate remedies have now been tested and both are ruled out. Adding "
            "alignment profiles: giving the same trivial model a profile instead of a single "
            f"sequence helps *less* on the harder sets (gain {profile['CB513']}, "
            f"{profile['TS115']}, {profile['CASP12']}), and CASP12's alignment depth is "
            "slightly higher than CB513's, not lower. Adding training data: the pool was "
            f"raised from {previous['domains']} to 7,363 domains, "
            f"{previous['residue_multiple']}x the labelled residues, and the external figures "
            f"moved {deltas[0]:.3f}, {deltas[1]:.3f} and {deltas[2]:.3f} \u2014 real, but about "
            "a fifteenth of the CASP12 gap for ten times the data. What remains is a small "
            "network on *frozen* embeddings, against NetSurfP-2.0 trained end to end on "
            f"{MEASURED['netsurfp_training_proteins']:,} proteins. On this evidence the limit "
            "is the frozen representation and the head's capacity, not the breadth of what it "
            "has been shown."},
        {"kind": "prose", "text":
            "**So treat the held-out figures above with suspicion.** The held-out Spearman on "
            f"this page is {held_out_spearman:.3f}. On CASP12 the pooled Spearman is "
            f"{figures['CASP12']['spearman']:.3f}. The held-out split was drawn from the same "
            "pool as the training data, which bounds sequence identity without removing shared "
            "ancestry at the fold level, and on this evidence it overstates generalisation by "
            "roughly a factor of two. Retraining did not change that ratio: the head kept "
            f"{100.0 * previous['pearson']['CASP12'] / 0.720618:.1f}% of its held-out Pearson "
            f"on CASP12 before and {100.0 * mine['CASP12'] / held_out_pearson:.1f}% after, so "
            "ten times the data bought accuracy without buying generalisation. "
            f"**{mine['CASP12']:.3f} Pearson on CASP12 is the most defensible estimate of what "
            "this head does on a protein nobody has seen before.**"},
        {"kind": "prose", "text":
            "**Shared ancestry at the fold level does not explain it either, and that is now "
            "measured rather than listed as a gap.** Each evaluation chain was given a CATH "
            "4.4 classification where CATH holds an identical copy of part of it, and each "
            "set was split by whether that topology also appears among the 7,363 "
            "training domains. If fold overlap were inflating the headline figure, the "
            "shared stratum would score better than the rest. It does not."},
        {"kind": "table", "headers": ["Set", "Classified", "Share a training topology",
                                      "Pearson, shared", "Pearson, classified but not shared"],
         "align": ["left", "right", "right", "right", "right"],
         "rows": [
             [s,
              f"{folds[s]['classified']} of {folds[s]['targets']}",
              str(folds[s]['shared_topology']),
              f"{folds[s]['pearson_shared']:.4f}"
              + (f" ({_plural(folds[s]['shared_topology'], 'target')})"
                 if folds[s]['shared_topology'] < 5 else ""),
              (f"{folds[s]['pearson_unshared']:.4f} "
               f"({_plural(folds[s]['unshared_targets'], 'target')})")
              if folds[s]['pearson_unshared'] is not None
              else "no such target"]
             for s in sets]},
        {"kind": "prose", "text":
            "On CB513, where the comparison rests on enough targets to mean anything, sharing "
            f"a training topology scores **{folds['CB513']['pearson_shared']:.4f}** against "
            f"**{folds['CB513']['pearson_unshared']:.4f}** for the chains CATH classifies into "
            "a topology training never saw — the shared group is *slightly worse*. TS115 "
            f"points the other way by a similar margin "
            f"({folds['TS115']['pearson_shared']:.4f} against "
            f"{folds['TS115']['pearson_unshared']:.4f}) on "
            f"{folds['TS115']['unshared_targets']} targets rather than "
            f"{folds['CB513']['unshared_targets']}. Neither difference is big enough to carry "
            "an argument, and that is the result: the ordering of these three figures is not "
            "fold memorisation, any more than it was sequence identity."},
        {"kind": "prose", "text":
            "**What this cannot settle.** A chain goes unclassified unless CATH 4.4 holds an "
            "identical copy of part of it, and CATH 4.4 predates most of TS115 and all but one "
            f"target of CASP12: {folds['TS115']['classified']} of "
            f"{folds['TS115']['targets']} TS115 chains and "
            f"{folds['CASP12']['classified']} of {folds['CASP12']['targets']} CASP12 chains "
            "carry a classification at all. Unclassified means CATH has not reached the "
            "structure, not that the fold is new, so the third stratum this check prints is "
            "not a control group and the CASP12 row rests on a single protein. The claim "
            "supported here is the narrow one: among chains whose fold is known, knowing it "
            "was in training does not predict a better answer."},
        {"kind": "prose", "text":
            "Reproduce it with `scripts/bench_burial.py`; the method is in "
            "[BENCHMARKS.md](../docs/BENCHMARKS.md)."},
    ]

    out = {
        "suite": "netsurfp-accessibility",
        "embedding_model": metrics["embedding_model"],
        "head_version": "0.6.0-dev",
        "with_burial": False,
        "proteins": sum(figures[s]["targets"] for s in sets),
        "residues_scored": sum(figures[s]["residues"] for s in sets),
        "residues_masked": 0,
        "positive_rate": None,
        "windowed": sum(win.values()),
        "pooled": [[f"pearson::{s}", mine[s]] for s in sets]
                  + [[f"spearman::{s}", figures[s]["spearman"]] for s in sets],
        "per_protein_auroc": None,
        "per_protein_undefined": 0,
        "caveats": [],
        "body": body,
        "interval_coverage": [
            {"set": name, "nominal": 0.9, **MEASURED["interval_coverage_90"][name]}
            for name in sets
        ],
    }
    with open(out_path, "w", encoding="utf-8", newline="\n") as handle:
        json.dump(out, handle, indent=2, ensure_ascii=False)
        handle.write("\n")
    print(f"Wrote {out_path}")
    return 0


def self_test():
    """Check the arithmetic, since the benchmark itself cannot be run here yet."""
    # Pearson and Spearman against values worked out by hand.
    x, y = [1.0, 2.0, 3.0, 4.0], [2.0, 4.0, 6.0, 8.0]
    assert abs(pearson(x, y) - 1.0) < 1e-12, pearson(x, y)
    assert abs(pearson(x, list(reversed(y))) + 1.0) < 1e-12
    # Monotone but not linear: Spearman 1, Pearson less.
    x, y = [1.0, 2.0, 3.0, 4.0], [1.0, 2.0, 4.0, 100.0]
    assert abs(spearman(x, y) - 1.0) < 1e-12, spearman(x, y)
    assert pearson(x, y) < 0.95, pearson(x, y)
    # Ties average rather than break arbitrarily.
    assert list(_ranks([5.0, 5.0, 1.0])) == [1.5, 1.5, 0.0]
    # A constant input refuses instead of reporting a correlation.
    try:
        pearson([1.0, 1.0, 1.0], [1.0, 2.0, 3.0])
    except ValueError:
        pass
    else:
        raise AssertionError("a constant input must refuse")
    # Against numpy's own implementation, on random data.
    rng = np.random.default_rng(0)
    a, b = rng.normal(size=500), rng.normal(size=500)
    assert abs(pearson(a, b) - np.corrcoef(a, b)[0, 1]) < 1e-12
    print("arithmetic agrees with numpy and with the hand-worked cases")
    return 0


def check_layout(path):
    """Assert, against a real archive, the facts the column indices rest on."""
    with np.load(path, allow_pickle=True) as archive:
        block, ids = _features_and_ids(archive)
    valid = block[:, :, VALID_INDEX] > 0
    print(f"{len(ids)} targets, {int(valid.sum())} valid residues, {block.shape[2]} features")

    for index, name in ((VALID_INDEX, "valid"), (MASK_INDEX, "evaluation")):
        column = block[:, :, index]
        assert np.all(np.isin(np.round(column, 6), (0.0, 1.0))), f"column {index} is not 0/1"
        print(f"  column {index} ({name} mask): 0/1, {int(column.sum())} set")

    # Padding is trailing, never interior.
    for row, name in zip(valid, ids):
        length = int(row.sum())
        assert np.all(row[:length]), f"{name}: valid positions are not a prefix"

    # RSA is the absolute area over the archive's own maximum, clipped at 1.
    asa, rsa, mx = (block[:, :, i][valid] for i in (ASA_INDEX, RSA_INDEX, MAXASA_INDEX))
    usable = mx > 0
    ratio = asa[usable] / mx[usable]
    over = ratio > 1.0
    assert np.allclose(ratio[~over], rsa[usable][~over], atol=1e-9), "RSA is not ASA/max"
    assert np.all(np.abs(rsa[usable][over] - 1.0) < 1e-9), "RSA over the cap is not exactly 1"
    print(f"  RSA == clip(ASA / column {MAXASA_INDEX}, 1.0), exactly; "
          f"{int(over.sum())} residues sit at the cap")

    # Their maxima: one value per residue type, and not this project's table.
    onehot = block[:, :, ONEHOT]
    has_residue = onehot.sum(axis=2) > 0
    theirs, ratios = {}, []
    for index, aa in enumerate(ALPHABET):
        selected = valid & has_residue & (onehot[:, :, index] > 0)
        distinct = np.unique(np.round(block[:, :, MAXASA_INDEX][selected], 4))
        assert len(distinct) == 1, f"{aa}: {len(distinct)} distinct maxima, expected 1"
        theirs[aa] = float(distinct[0])
        ratios.append(theirs[aa] / TIEN_THEORETICAL[aa])
    ratios = np.array(ratios)
    assert not np.allclose(ratios, 1.0), "their maxima equal Tien theoretical after all"
    print(f"  their maxima are not Tien theoretical: ratio {ratios.min():.3f}..{ratios.max():.3f}, "
          f"mean {ratios.mean():.3f}")
    print("\nso a figure computed against a recomputed ground truth is not comparable to theirs")
    return 0


# Kyte & Doolittle (1982) hydropathy, in ALPHABET order. Used only by the
# `baseline` command, as a model with no training and nothing to overfit.
KYTE_DOOLITTLE = {
    "A": 1.8, "C": 2.5, "D": -3.5, "E": -3.5, "F": 2.8, "G": -0.4, "H": -3.2,
    "I": 4.5, "K": -3.9, "L": 3.8, "M": 1.9, "N": -3.5, "P": -1.6, "Q": -3.5,
    "R": -4.5, "S": -0.8, "T": -0.7, "V": 4.2, "W": -0.9, "Y": -1.3,
}
PROFILE = slice(20, 40)   # HHblits amino-acid frequencies; sum to 1 per position.
DEPTH = slice(47, 50)     # the profile's own diversity columns.


def baseline(path):
    """Score hydrophobicity against accessibility, from sequence and from profile.

    The point is a model with no parameters and no training. If a set is harder
    for this, it is harder intrinsically rather than for want of capacity, and
    the lift of a real head over this number is what that head actually adds.

    Both arms are the same function. Only the input differs: the single residue,
    or the alignment's distribution over residues at that position. So any gap
    between them is the representation and nothing else.
    """
    with np.load(path, allow_pickle=True) as archive:
        block, _ = _features_and_ids(archive)
    valid = block[:, :, VALID_INDEX] > 0
    evaluated = (block[:, :, MASK_INDEX] > 0) & valid
    selected = evaluated if evaluated.any() else valid

    profile = block[:, :, PROFILE][selected]
    totals = profile.sum(axis=1)
    if not np.allclose(totals, 1.0, atol=1e-3):
        raise SystemExit(
            f"the block at {PROFILE} sums to {totals.min():.3f}..{totals.max():.3f}, "
            "not 1, so it is not an amino-acid frequency profile"
        )
    scale = np.array([KYTE_DOOLITTLE[a] for a in ALPHABET], dtype=float)
    rsa = np.asarray(block[:, :, RSA_INDEX][selected], dtype=float)
    from_sequence = pearson(block[:, :, ONEHOT][selected] @ scale, rsa)
    from_profile = pearson(profile @ scale, rsa)
    depth = block[:, :, DEPTH][selected].mean(axis=0)

    print(f"{int(selected.sum())} residues")
    print(f"  from the single sequence  {from_sequence:+.4f}")
    print(f"  from the profile          {from_profile:+.4f}")
    print(f"  the profile's gain        {abs(from_profile) - abs(from_sequence):+.4f}")
    print(f"  alignment depth           {np.round(depth, 4)}")
    print("\nNegative because hydrophobic residues bury. Compare the gain across sets:\n"
          "if profiles were what a single-sequence head is missing, it would grow on the\n"
          "sets with fewer homologues. Measured across CB513, TS115 and CASP12 it shrinks.")
    return 0


def coverage(reference_path, predictions_path, metadata_path):
    """Do the published prediction intervals hold on a set from outside?

    The head ships split-conformal intervals whose coverage was measured on a
    held-out split drawn from the same pool as its training data. Nobody has
    checked them against a set from elsewhere. Someone acting on a +/- band is
    relying on exactly this number, so it is worth knowing before they do.
    """
    import json

    metadata = json.load(open(metadata_path, encoding="utf-8"))
    intervals = metadata.get("intervals")
    if not intervals:
        raise SystemExit(f"{metadata_path} records no intervals")
    levels = intervals["levels"]

    reference, predictions = read_reference(reference_path), read_predictions(predictions_path)
    errors = []
    for key, (rsa, _, evaluate) in reference.items():
        if evaluate and key in predictions:
            errors.append(abs(rsa - predictions[key][0]))
    if not errors:
        raise SystemExit("no residues in common between the reference and the predictions")
    errors = np.sort(np.asarray(errors, dtype=float))

    print(f"{len(errors)} residues")
    print(f"  MAE {errors.mean():.4f}, against {intervals['held_out_mae']:.4f} held out "
          f"({100 * (errors.mean() / intervals['held_out_mae'] - 1):+.0f}%)")
    print(f"\n  {'nominal':>8} {'half-width':>11} {'held out':>9} {'here':>7} "
          f"{'width for nominal':>18}")
    for level in levels:
        nominal, half = level["nominal"], level["half_width"]
        achieved = float((errors <= half).mean())
        needed = float(np.quantile(errors, nominal))
        print(f"  {nominal:8.2f} {half:11.4f} {level['achieved']:9.3f} {achieved:7.3f} "
              f"{needed:18.4f}")
    print("\nThe last column is the half-width this set would have needed. A band quoted at\n"
          "one coverage and delivering another is worse than no band, because it is acted on.")
    return 0


# The width of the exact match used to attach a CATH domain to an evaluation
# chain. Long enough that a 30-residue coincidence between unrelated proteins is
# not a realistic worry, short enough to index on.
CATH_PROBE = 30


def _cath_tables(list_path, fasta_path):
    """CATH's classification and sequences, keyed for substring lookup.

    Returns the per-domain (C, A, T, H) numbers, the domain sequences, and an
    index from each sequence's first `CATH_PROBE` residues to the domains that
    start with them. The index exists because the question asked below is "does
    any CATH domain occur inside this chain", which no dictionary of whole
    sequences can answer.
    """
    classification = {}
    with open(list_path, encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.split()
            if len(fields) >= 5:
                classification[fields[0]] = tuple(fields[1:5])
    if not classification:
        raise SystemExit(f"{list_path} classified nothing; is it the CathDomainList file?")

    sequences, current = {}, None
    with open(fasta_path, encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(">"):
                # >cath|4_4_0|107lA00/1-162
                parts = line.split("|")
                if len(parts) < 3:
                    raise SystemExit(f"{fasta_path}: cannot read a domain id out of {line!r}")
                current = parts[2].split("/")[0]
                sequences[current] = []
            elif current:
                sequences[current].append(line)
    sequences = {domain: "".join(parts) for domain, parts in sequences.items()}
    if not sequences:
        raise SystemExit(f"{fasta_path} held no sequences")

    index = {}
    for domain, sequence in sequences.items():
        if len(sequence) >= CATH_PROBE and domain in classification:
            index.setdefault(sequence[:CATH_PROBE], []).append(domain)
    return classification, sequences, index


def _cath_label(chain, classification, sequences, index):
    """Every CATH domain whose sequence occurs exactly inside this chain.

    Exact, so a chain goes unlabelled unless CATH holds an identical copy of
    part of it. That is the right conservatism for the question -- a guessed
    classification would decide the answer -- but it means "unlabelled" says
    something about CATH's coverage and nothing about the protein.
    """
    found = set()
    for start in range(len(chain) - CATH_PROBE + 1):
        for domain in index.get(chain[start:start + CATH_PROBE], ()):
            sequence = sequences[domain]
            if chain[start:start + len(sequence)] == sequence:
                found.add(classification[domain])
    return found


def homology(list_path, fasta_path, training_path, archive_path, reference_path,
             predictions_path, label=None):
    """Does sharing a fold with the training domains make this head better?

    The sequence-overlap check already here counts near-identical proteins and
    finds few. Shared ancestry *above* the sequence level is the obvious next
    worry, and until now nothing bounded it: a chain can be 20% identical to
    everything in training and still fold the same way.

    This attaches a CATH classification to each evaluation chain by exact
    sequence match, splits the set by whether that classification's topology
    also appears among the training domains, and scores the parts separately.
    If fold overlap were inflating the headline figure, the shared part would
    score better than the rest. Read the printed table before believing it does
    or does not: the unlabelled part is not a control group, because CATH 4.4
    predates most of TS115 and almost all of CASP12, so being unlabelled tracks
    a structure's age rather than its novelty.
    """
    try:
        import pyarrow.parquet as parquet
    except ImportError:
        raise SystemExit(
            "this needs pyarrow to read the training split; `pip install pyarrow`"
        ) from None

    # First, because reading CATH takes a few seconds and a stale prediction
    # file would waste them to produce figures about the wrong head.
    print(f"predictions from head {verify_predictions(predictions_path)[:16]}")
    classification, sequences, index = _cath_tables(list_path, fasta_path)
    training = parquet.read_table(training_path).column("domain_id").to_pylist()
    unclassified = [d for d in training if d not in classification]
    if unclassified:
        raise SystemExit(
            f"{len(unclassified)} of {len(training)} training domains are not in "
            f"{list_path}, first {unclassified[:3]}; the two are different CATH releases "
            "and a topology from one does not mean the same thing in the other"
        )
    training_topologies = {classification[d][:3] for d in training}
    training_superfamilies = {classification[d] for d in training}

    print(f"CATH: {len(classification)} classified domains, {len(sequences)} sequences")
    print(f"training: {len(training)} domains, {len(training_topologies)} topologies, "
          f"{len(training_superfamilies)} homologous superfamilies")

    targets = load(archive_path)
    labelled, shares_topology, shares_superfamily = {}, set(), set()
    for identifier, sequence, _, _ in targets:
        found = _cath_label(sequence, classification, sequences, index)
        if not found:
            continue
        labelled[identifier] = found
        if {entry[:3] for entry in found} & training_topologies:
            shares_topology.add(identifier)
        if found & training_superfamilies:
            shares_superfamily.add(identifier)

    name = label or "this set"
    print(f"\n{name}: {len(targets)} targets, {len(labelled)} carry a CATH classification")
    print(f"  share a topology with training:            {len(shares_topology)}")
    print(f"  share a homologous superfamily:            {len(shares_superfamily)}")
    print(f"  no CATH classification, so unjudgeable:    {len(targets) - len(labelled)}")

    reference = read_reference(reference_path)
    predictions = read_predictions(predictions_path)
    groups = {"shares a training topology": ([], [], set()),
              "classified, no shared topology": ([], [], set()),
              "unclassified by CATH 4.4": ([], [], set())}
    for key, (rsa, _, evaluate) in reference.items():
        if not evaluate or key not in predictions:
            continue
        target = key[0]
        if target in shares_topology:
            group = "shares a training topology"
        elif target in labelled:
            group = "classified, no shared topology"
        else:
            group = "unclassified by CATH 4.4"
        truth, predicted, names = groups[group]
        truth.append(rsa)
        predicted.append(predictions[key][0])
        names.add(target)

    print(f"\n  {'stratum':<32} {'targets':>8} {'residues':>9} {'Pearson':>8}")
    for group, (truth, predicted, names) in groups.items():
        if len(truth) < 2 or len(set(truth)) < 2:
            print(f"  {group:<32} {len(names):>8} {len(truth):>9} {'--':>8}")
            continue
        print(f"  {group:<32} {len(names):>8} {len(truth):>9} "
              f"{pearson(truth, predicted):>8.4f}")

    print("\nThe comparison that matters is the first row against the second: same reference,\n"
          "same conventions, same era of structure, differing only in whether the fold was\n"
          "in training. The third row differs in other ways too and is printed because\n"
          "leaving it out would hide how little of the set the first two cover.")
    return 0


def main(argv):
    if len(argv) < 2:
        print(__doc__)
        return 2
    command, rest = argv[1], argv[2:]
    flags = {}
    positional = []
    index = 0
    while index < len(rest):
        if rest[index].startswith("--"):
            flags[rest[index][2:]] = rest[index + 1] if index + 1 < len(rest) else ""
            index += 2
        else:
            positional.append(rest[index])
            index += 1
    rsa_index = int(flags.get("rsa-index", RSA_INDEX))
    mask_index = int(flags.get("mask-index", MASK_INDEX))

    if command == "self-test":
        return self_test()
    if command == "check-layout" and positional:
        return check_layout(positional[0])
    if command == "baseline" and positional:
        return baseline(positional[0])
    if command == "coverage" and len(positional) >= 3:
        return coverage(positional[0], positional[1], positional[2])
    if command == "homology" and len(positional) >= 6:
        return homology(*positional[:6], label=flags.get("set"))
    if command == "inspect" and positional:
        return inspect(positional[0])
    if command == "prepare" and len(positional) >= 2:
        return prepare(
            positional[0], positional[1], rsa_index, mask_index, flags.get("convention")
        )
    if command == "score" and len(positional) >= 2:
        return score(positional[0], positional[1], flags.get("set"))
    if command == "report" and len(positional) >= 7:
        pairs = [(positional[1], positional[2]), (positional[3], positional[4]),
                 (positional[5], positional[6])]
        return report(positional[0], pairs)
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv))
