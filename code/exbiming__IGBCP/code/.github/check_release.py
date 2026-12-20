"""Read-only integrity checks for the manuscript snapshot (standard library only)."""
import csv
import gzip
import hashlib
import json
import math
import re
import runpy
from collections import Counter, defaultdict
from pathlib import Path
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
REF = DATA / "reference"
SPECIES = ROOT / "results/species"
PIFC = ROOT / "results/pifc"
FUNC = ROOT / "results/functional_validation"
PAIR = ROOT / "results/pifc_validation"
PANEL = set("arath atrich bdist bnapus gmax hvulg mpoly mtrunc osat_jap osat_zs97 "
            "ppatens sbicol slyc smoell stub taes zmays".split())
EXTERNAL = {"tcacao", "musa", "vvin"}
NATIVE = ROOT / "results/validation_labels"
csv.field_size_limit(8 * 1024 * 1024)


def check(condition, message):
    if not condition:
        raise ValueError(message)


def rows(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            check(None not in row and None not in row.values(), f"{path}:{reader.line_num}")
            yield row


def index(path, key):
    out = {}
    for row in rows(path):
        check(row[key] and row[key] not in out, f"Invalid {key} in {path}: {row[key]}")
        out[row[key]] = row
    return out


def check_links():
    for path in ROOT.rglob("README.md"):
        for link in re.findall(r"\]\(([^)]+)\)", path.read_text(encoding="utf-8")):
            if link.startswith("https://"):
                continue
            name, _, fragment = link.partition("#")
            dest = (path.parent / name).resolve() if name else path
            check(dest.is_relative_to(ROOT) and dest.exists(), f"{path}: {link}")
            if fragment:
                headings = re.findall(r"^#+ (.+)$", dest.read_text(encoding="utf-8"), re.M)
                anchors = {re.sub(r"[^\w -]", "", h.lower()).replace(" ", "-") for h in headings}
                check(fragment in anchors, f"{path}: {link}")


def check_files():
    sources = index(DATA / "provenance.tsv", "repository_file")
    interfaces = {
        "code/restore_inputs.py": "working directory reconstruction",
        "code/05_k_selection/select_final_k.py": "candidate completeness check",
        "code/07_functional_enrichment/summarize_stage7_gate_sweep.py": "candidate completeness check",
        "code/07_functional_enrichment/summarize_enrichment_filters.py": "method excerpt + file interface",
        "code/07_functional_enrichment/summarize_go_coverage.py": "method excerpt + file interface",
        "code/08_pifc_discovery/detect_communities.py": "path prefixes + refresh clade metadata",
    }
    check(interfaces.keys() <= sources.keys(), "Missing workflow scripts")
    actual = {p.relative_to(ROOT).as_posix() for root in (ROOT / "code", DATA, ROOT / "results")
              for p in root.rglob("*") if p.is_file() and p.name != "README.md"
              and "__pycache__" not in p.parts and not p.name.startswith(".")}
    expected = set(sources) | {"data/provenance.tsv"}
    check(actual == expected, f"Inventory mismatch: {actual ^ expected}")
    manifest = {}
    for name, record in sources.items():
        path = ROOT / name
        relative = Path(record["work_path"])
        check(not relative.is_absolute() and ".." not in relative.parts and relative.parts, relative)
        check(relative.as_posix() not in manifest, relative)
        manifest[relative.as_posix()] = record
        check(record["stage"] in {f"{i:02d}" for i in range(11)}, name)
        check(record["scope"] in PANEL | EXTERNAL | {"plant17", "study", "validation",
              "musa,vvin", "functional", "pifc_pairs"}, name)
        check(path.stat().st_size <= 100 * 1024 ** 2, name)
        raw = path.read_bytes()
        digest = hashlib.sha256(raw).hexdigest()
        check(digest == record["repository_sha256"] and len(raw) == int(record["repository_bytes"]), name)
        if record["operation"] == "verbatim":
            check(digest == record["source_sha256"] and len(raw) == int(record["source_bytes"]), name)
        if record["operation"] == "gzip":
            h = hashlib.sha256()
            length = 0
            with gzip.open(path, "rb") as f:
                while block := f.read(1024 * 1024):
                    h.update(block)
                    length += len(block)
            check(h.hexdigest() == record["source_sha256"] and length == int(record["source_bytes"]), name)
        if path.suffix == ".xlsx":
            with ZipFile(path) as book:
                check(book.testzip() is None and not any("externalLinks/" in x for x in book.namelist()), name)
        if record["additional_sources"]:
            extra = json.loads(record["additional_sources"])
            check(all(not Path(k).is_absolute() and ".." not in Path(k).parts and
                      re.fullmatch(r"[a-f0-9]{64}", v) for k, v in extra.items()), name)
        if name.startswith(("code/09_prediction/", "code/10_validation/")):
            check(record["operation"] in {"method excerpt", "method excerpt + file interface",
                  "file interface", "command interface", "plot + file interface"}, name)
        elif name in interfaces:
            check(record["operation"] == interfaces[name], name)
        elif name.startswith("code/"):
            check(record["operation"] in {"verbatim", "path prefixes"}, name)
        if path.suffix == ".py":
            compile(raw, name, "exec")
        if path.suffix == ".tsv":
            for _ in rows(path):
                pass
    check_links()
    print(f"{len(sources)} files verified against the index.")
    return manifest


def check_inputs(manifest):
    versions = index(REF / "software_versions.tsv", "software")
    check(all(list(r) == ["software", "version"] and r["version"] for r in versions.values())
          and versions["pIFCmap"]["version"] == "1.2.2", "Software versions")
    catalog = index(DATA / "species/proteomes.tsv", "panel_id")
    check(set(catalog) == PANEL | EXTERNAL, "Proteome catalog")
    check({p.name for p in SPECIES.iterdir() if p.is_dir()} == PANEL, "Reference folders")
    check({p.name for p in NATIVE.iterdir() if p.is_dir()} == EXTERNAL, "Validation folders")
    grouped = [row for group in (DATA / "species/manifests").glob("group*_species.tsv") for row in rows(group)]
    check(Counter(r["panel_id"] for r in grouped) == Counter(PANEL), "Reference batches")
    for name, key, suffix in [("species_manifest", "main_fasta_path", ".pep.all.fa.gz"),
                              ("raw_idr_inputs", "stage2_input_path", "/raw_idrs_main.tsv"),
                              ("feature_inputs", "stage2_input_path", "/clean_main_idrs.tsv")]:
        inputs = index(DATA / "species/manifests" / (name + ".tsv"), "panel_id")
        check(set(inputs) == PANEL, name)
        for species, entry in inputs.items():
            path = entry[key].removeprefix("./")
            check(path.endswith(suffix) and manifest[path]["scope"] == species, path)
    for sp, entry in catalog.items():
        role = "reference" if sp in PANEL else "validation"
        path = ROOT / entry["repository_file"]
        check(entry["role"] == role and path.parent == DATA / "proteomes" / role, sp)
        source = manifest["input/fasta_rel62/" + path.name]
        check(source["repository_sha256"] == entry["sha256"] and source["scope"] == sp, sp)
        with gzip.open(path, "rb") as f:
            check(sum(line.startswith(b">") for line in f) == int(entry["seq_count"]), path)
        folder = (SPECIES if sp in PANEL else NATIVE) / sp
        run = next(rows(folder / "run_metadata.tsv"))
        check(manifest[run["assignment_path"].removeprefix("./")]["repository_file"] ==
              (folder / "all_idr_cluster_assignment.tsv.gz").relative_to(ROOT).as_posix(), sp)
        for branch in ["go", "kegg"]:
            prefix = run[branch + "_dir"].removeprefix("./") + "/"
            for term in (["goslim_plant_bp", "goslim_plant_mf", "goslim_plant_cc"]
                         if branch == "go" else ["kegg"]):
                for suffix in ("term2gene", "term2name"):
                    check(manifest[f"{prefix}{term}_{suffix}.tsv"]["scope"] == sp, sp)
        if run["kegg_id_map_path"]:
            check(manifest[run["kegg_id_map_path"].removeprefix("./")]["scope"] == sp, sp)
    print("20 proteomes and their enrichment inputs verified.")


def check_models(folder, sp, final_k, candidates, features):
    check(len(candidates) == 3 and str(final_k) in candidates, sp)
    check(next(rows(folder / "elbow_detection.tsv"), None) is not None, sp)
    alternate = {f"K{k}" for k in candidates if int(k) != final_k}
    check({p.name for p in (folder / "candidates").iterdir()} == alternate, sp)
    valid = set()
    failed = set()
    with gzip.open(folder / "all_idrs_w_zscores.tsv.gz", "rt") as f:
        reader = csv.reader(f, delimiter="\t")
        header = next(reader)
        check(header[-90:] == features, sp)
        pos, status = header.index("idr_id"), header.index("status")
        for row in reader:
            check(len(row) == len(header) and row[0] == sp, sp)
            key = row[pos]
            check(key not in valid and key not in failed, key)
            (valid if row[status] == "ok" else failed).add(key)
    for k in candidates:
        model = folder if int(k) == final_k else folder / "candidates" / f"K{k}"
        qc = next(rows(model / "mapping_qc_summary.tsv"))
        check(int(qc["row_count"]) == len(valid) and int(qc["cluster_count"]) == int(k), model)
        centers = index(model / "centroids.tsv", "cluster")
        check(set(centers) == set(map(str, range(int(k)))), model)
        check(list(centers["0"]) == ["cluster", *features], model)
        missing = valid.copy()
        with gzip.open(model / "all_idr_cluster_assignment.tsv.gz", "rt") as f:
            reader = csv.reader(f, delimiter="\t")
            header = next(reader)
            pos, label = header.index("idr_id"), header.index("assigned_cluster")
            for row in reader:
                check(row[0] == sp and row[label] in centers and row[pos] in missing, model)
                missing.remove(row[pos])
        check(not missing, model)
        check_enrichment(model, sp, k)
    qc = {r["metric"]: int(r["value"]) for r in rows(folder / "zsv_qc_summary.tsv")}
    check(len(valid) + len(failed) == qc["row_count"] and len(failed) == qc["failed_patterning_rows"], sp)
    return len(valid), len(failed)


def check_sweeps():
    for root, batches, species in [(SPECIES, ("batch1", "batch2"), PANEL),
                                   (NATIVE, ("cacao", "banana_grapevine"), EXTERNAL)]:
        seen = set()
        for batch in batches:
            final = index(root / f"{batch}_final_k.tsv", "species")
            decisions = index(root / f"{batch}_model_selection.tsv", "species")
            check(not seen.intersection(final) and decisions.keys() == final.keys(), batch)
            seen.update(final)
            candidates = {(sp, k) for sp in final
                          for k in index(root / sp / "candidate_k_list.tsv", "candidate_k")}
            joint = rows(root / f"{batch}_candidate_comparison.tsv")
            check(Counter((r["species"], r["k"]) for r in joint) == Counter(candidates), batch)
            gates = index(root / f"{batch}_gate_comparison.tsv", "branch_label")
            check(set(gates) == {f"{sp}/relaxed_70_300_k{k}" for sp, k in candidates}, batch)
            for sp, record in final.items():
                k = record["final_k_relaxed_70_300"]
                check(record["decision_rule"] == "stage7_cluster_first_all_candidates" and
                      decisions[sp]["final_k_after_stage6_stage7_rule"] == k and (sp, k) in candidates, sp)
        check(seen == species, "Incomplete sweep")
    print("60 candidates across four batches verified.")


def check_enrichment(folder, sp, k):
    background = index(folder / "source_universe_summary.tsv", "source")
    for source in ("GO_BP", "GO_MF", "GO_CC", "KEGG"):
        path = folder / (source.lower() + "_enrichment_all_clusters.tsv")
        check(background[source]["branch_label"] == f"{sp}/relaxed_70_300_k{k}", path)
        check(sum(1 for _ in rows(path)) == int(background[source]["significant_row_n"]), path)


def check_reference(manifest):
    training = index(REF / "training_manifest.tsv", "species")
    check(set(training) == PANEL == set(index(DATA / "species/manifests/download_sources.tsv", "panel_id")), "Panel")
    decisions = [r for path in SPECIES.glob("batch*_final_k.tsv") for r in rows(path)]
    check(len(decisions) == 17 and {r["species"] for r in decisions} == PANEL, "K decisions")
    features = list(index(REF / "feature_manifest.tsv", "feature"))
    check(len(features) == 90, "90D feature list")
    clusters = set()
    mapped = failures = 0
    for record in decisions:
        sp = record["species"]
        entry = training[sp]
        k = int(entry["final_k"])
        check(record["decision_rule"] == "stage7_cluster_first_all_candidates" and
              k == int(record["final_k_relaxed_70_300"]), sp)
        folder = SPECIES / sp
        candidates = index(folder / "candidate_k_list.tsv", "candidate_k")
        clusters.update((sp, f"Cluster_{n:02d}") for n in range(k))
        n, failed = check_models(folder, sp, k, candidates, features)
        reps = list(rows(folder / "representative_idrs_per_cluster.tsv"))
        check(all(r["panel_id"] == sp for r in reps) and
              Counter(int(r["assigned_cluster"]) for r in reps) == dict.fromkeys(range(k), 10), sp)
        mapped += n
        failures += failed
        for field in ("centroid_path", "prior_path", "stage6_assignment_path",
                      "stage6_mapping_qc_path", "stage6_cluster_summary_path"):
            item = manifest[entry[field].removeprefix("./")]
            check(item["selection"] == "final" and item["scope"] == sp, f"{sp}: {field}")
    check((mapped, failures) == (740337, 2), "Feature and assignment counts")
    print(f"{mapped + failures:,} feature rows; {mapped:,} successful assignments per K sweep.")
    nodes = index(PIFC / "panel17_nodes.tsv", "node_id")
    groups = index(PIFC / "panel17_final_communities.tsv", "community_id")
    members = [x for r in groups.values() for x in r["member_ids"].split(",")]
    check(len(groups) == 107 and len(members) == len(nodes) == len(clusters) == 477, "Graph counts")
    check(set(members) == set(nodes) == {s + "|" + c for s, c in clusters}, "Node identities")
    promoted = index(PIFC / "promoted_pifc_id_mapping.tsv", "pifc_id")
    check(set(promoted) == {f"pIFC-{i:03d}" for i in range(1, 6)}, "Class names")
    check({r["community_id"] for r in promoted.values()} ==
          {r["community_id"] for r in rows(PIFC / "c_to_pifc_promotion_assessment.tsv")
           if r["direct_pifc_promoted"] == "True"}, "Promoted communities")
    membership = {(p, *member.split("|")) for p, r in promoted.items()
                  for member in groups[r["community_id"]]["member_ids"].split(",")}
    reps = defaultdict(set)
    for r in rows(PIFC / "pifc_representative_idrs_top10.tsv"):
        key = (r["pifc_id"], r["species"], r["cluster_label"])
        reps[key].add(r["dedup_key"])
    check(set(reps) == membership and len(membership) == 75 and
          all(len(ids) == 10 for ids in reps.values()), "Representatives")
    print("17 references, 477 clusters, 107 communities, 5 pIFCs, 750 representatives.")
    return clusters


def panel(name, counts):
    base = DATA / "validation"
    truth = index(base / (name + "_truth.tsv"), "query_id")
    check(Counter(r["species"] for r in truth.values()) == counts, name)
    fasta = (base / (name + ".fasta")).read_text(encoding="ascii")
    entries = fasta.split(">")[1:]
    check(len(entries) == len(truth), name)
    seen = set()
    for entry in entries:
        query, *lines = entry.splitlines()
        seq = "".join(lines)
        check(query not in seen and seq == truth[query]["sequence"], query)
        check(hashlib.sha256(seq.encode()).hexdigest() == truth[query]["sequence_sha256"], query)
        seen.add(query)
    return truth


def check_native_labels(manifest):
    # Use the study's own ontology parsing and KEGG normalization.
    build = runpy.run_path(str(ROOT / "code/09_prediction/methods/native.py"))
    source = index(DATA / "validation/native_sources.tsv", "species")
    check(set(source) == EXTERNAL, "Native label sources")
    classes = set(index(PIFC / "promoted_pifc_id_mapping.tsv", "pifc_id"))
    for file in ("pifc_family_centroids.tsv", "pifc_family_calibration.tsv"):
        check(set(index(REF / file, "pifc_id")) == classes, file)
    exclusions = rows(DATA / "validation/sampling_exclusions.tsv.gz")
    check(Counter(r["species"] for r in exclusions) == {"tcacao": 39, "musa": 9050, "vvin": 7840},
          "Sampling exclusions")
    requested = defaultdict(list)
    for path in (DATA / "validation").glob("*_truth.tsv"):
        for query in rows(path):
            requested[query["species"], query["source_idr_id"]].append(query)
    verified = 0
    for sp, k in {"tcacao": 28, "musa": 24, "vvin": 30}.items():
        folder = NATIVE / sp
        evidence = source[sp]
        projection = manifest[evidence["stage8_projection_table"].removeprefix("./")]
        projection = ROOT / projection["repository_file"]
        projected = build["load_projected_pifcs"](projection, sp)
        all_labels = [r["cluster_label"] for r in rows(projection) if r["species"] == sp]
        check(sorted(all_labels) == [f"Cluster_{i:02d}" for i in range(k)], sp)
        candidates = index(folder / "candidate_k_list.tsv", "candidate_k")
        check_models(folder, sp, k, candidates, list(index(REF / "feature_manifest.tsv", "feature")))
        terms = build["load_cluster_terms"](folder)
        for field, file in [("clean_main_idrs", "clean_main_idrs.tsv.gz"),
                            ("stage6_assignment", "all_idr_cluster_assignment.tsv.gz")]:
            record = manifest[evidence[field].removeprefix("./")]
            check(ROOT / record["repository_file"] == folder / file, field)
        clean = {r["idr_id"]: r["sequence"] for r in rows(folder / "clean_main_idrs.tsv.gz")}
        for r in rows(folder / "all_idr_cluster_assignment.tsv.gz"):
            key = sp, r["idr_id"]
            check(r["panel_id"] == sp and clean.get(r["idr_id"]) == r["sequence"], key)
            if key not in requested:
                continue
            label = build["cluster_label"](r["assigned_cluster"])
            for query in requested.pop(key):
                q = query["query_id"]
                check(all(query[field] == r[field] for field in ("protein_id", "gene_id", "sequence")), q)
                check(query["native_species_cluster_label"] == label and
                      math.isclose(float(query["native_d_min"]), float(r["d_min"])), q)
                check(query["expected_pifc_id"] == projected.get(label, ""), f"{q}: projected pIFC")
                for ns, field in [("GO_BP", "truth_go_bp_ids"), ("GO_MF", "truth_go_mf_ids"),
                                  ("GO_CC", "truth_go_cc_ids"), ("KEGG", "truth_kegg_bases")]:
                    expected = "|".join(sorted(terms.get(label, {}).get(ns, set())))
                    check(query[field] == expected, f"{q}: {ns}")
                verified += 1
    check(not requested and verified == 8000, "Incomplete native label audit")
    print(f"{verified:,} query records traced to native IDRs, GINs, terms and pIFC projections.")


def check_function(clusters):
    truth = panel("cross_species_annotated", dict.fromkeys(EXTERNAL, 2000))
    base = DATA / "validation"
    for row in rows(base / "reserved_queries.tsv"):
        query = truth[row["query_id"]]
        check(row["species"] == query["species"] and row["sequence_sha256"] == query["sequence_sha256"],
              row["query_id"])
    rng = json.loads((base / "functional_bootstrap.json").read_text())
    checksum = hashlib.sha256((base / "cross_species_annotated_truth.tsv").read_bytes()).hexdigest()
    check(rng["truth_sha256"] == checksum and set(rng["states"]) == EXTERNAL | {"all"}
          and (rng["seed"], rng["replicates"]) == (20260907, 2000), "Bootstrap records")
    predictions = defaultdict(dict)
    for r in rows(FUNC / "pifcmap_cluster_predictions.tsv"):
        q, rank = r["query_id"], int(r["prediction_rank"])
        label = (r["species"], r["nearest_cluster_label"])
        check(q in truth and rank not in predictions[q] and label in clusters, q)
        predictions[q][rank] = ":".join(label)
    check(set(predictions) == set(truth) and all(set(v) == {1, 2, 3} for v in predictions.values()), "Ranks")
    hits = Counter()
    for filename in ("cluster_function_query_level.tsv.gz", "uniform_all_cluster_random_query_level.tsv.gz"):
        seen = set()
        probabilities = []
        for r in rows(FUNC / filename):
            q, k, ns = r["query_id"], int(r["topk"]), r["namespace"]
            key = (q, k, ns)
            check(r["mode"] == "cross_global" and truth[q]["species"] == r["species"], key)
            check(k in (1, 3) and ns in {"combined", "GO_BP", "GO_MF", "GO_CC", "KEGG"}
                  and key not in seen, key)
            seen.add(key)
            if ns != "combined":
                continue
            check(r["evaluable"] == "True", key)
            check(r["emitted_clusters"] == "|".join(predictions[q][i] for i in range(1, k+1)), key)
            if "uniform_reference_cluster_n" in r:
                check(r["uniform_reference_cluster_n"] == "477", key)
                if k == 3:
                    probabilities.append(float(r["uniform_all_cluster_random_probability"]))
            else:
                hits[k] += r["hit"] == "True"
        check(len(seen) == len(truth) * 10, filename)
    pooled = next(rows(FUNC / "functional_transfer_pooled.tsv"))
    check(hits == {1: 3767, 3: 4763} and hits[3] == int(pooled["hit_n"]), hits)
    check(math.isclose(sum(probabilities)/len(truth),
                       float(pooled["uniform_all_cluster_random_expected_concordance"])), "Random baseline")
    print("Function: 3,767 / 6,000 Top1; 4,763 / 6,000 Top3.")
    return {r["sequence_sha256"] for r in truth.values()}


def check_pairs(function_hashes):
    truth = panel("pifc_binary_balanced", {"tcacao": 1818, "musa": 52, "vvin": 130})
    calls = index(PAIR / "pifcmap_pifc_calls.tsv", "query_id")
    scores = index(PAIR / "pifc_balanced_query_level.tsv", "query_id")
    summary = index(PAIR / "pifcmap_summary.tsv", "query_id")
    check(set(calls) <= set(truth) == set(scores) == set(summary), "pIFC query coverage")
    check(all(float(r["pifc_acceptance_threshold"]) == 0.85 and
              r["pifc_acceptance_decision_mode"] == "top1_only" for r in calls.values()), "Call policy")
    pairs = defaultdict(list)
    outcomes = Counter()
    for q, r in truth.items():
        expected = r["expected_pifc_id"]
        called = calls.get(q, {}).get("pifc_id", "")
        check(expected == scores[q]["expected_pifc_id"] and
              called == scores[q]["called_pifc_id"] == summary[q]["pifc_call"], q)
        pairs[r["matched_pair_id"]].append((r["species"], bool(expected)))
        outcomes[bool(expected), bool(called), expected == called] += 1
    check(len(pairs) == 1000 and all(len(p) == 2 and p[0][0] == p[1][0]
                                    and p[0][1] != p[1][1] for p in pairs.values()), "Matched pairs")
    check(outcomes == {(True, True, True): 668, (True, True, False): 9, (True, False, False): 323,
                       (False, True, False): 57, (False, False, True): 943}, outcomes)
    overlap = function_hashes & {r["sequence_sha256"] for r in truth.values()}
    check(len(overlap) == 143, "Panel overlap")
    print("pIFC: 668 expected positives + 943 correct negatives; 143 shared sequences.")


if __name__ == "__main__":
    files = check_files()
    check_inputs(files)
    check_sweeps()
    check_native_labels(files)
    check_pairs(check_function(check_reference(files)))
