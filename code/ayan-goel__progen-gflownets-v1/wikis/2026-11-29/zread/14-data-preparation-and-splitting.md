

Every generative result in this repository rests on a frozen data foundation: a pinned Zenodo release, a sequential audit contract, replicate-aware collapsing, and deterministic partitions that are sealed on disk before any model work begins. This page explains how raw assay measurements from the Tsuboyama et al. Mega-scale dataset become the immutable `local-v1`, `multiprotein-v1`, and `coverage-v1` tasks, how the 70/15/15 partitions are constructed, and how the resplit studies re-partition the same identities for robustness analysis. The central design theme is **leakage prevention by construction**: labels never influence split decisions, replicates are averaged before splitting, test labels live in separate files from test identities, and every artifact is hash-frozen in a manifest.

Sources: [data.py](/src/stability_gfn/data.py#L1-L203), [docs/data.md](/docs/data.md#L1-L114)

## From Raw Release to Immutable Task: The Pipeline at a Glance

The preparation system is a strict left-to-right pipeline: a single compressed CSV member is fetched and byte-verified, streamed through a sequential filter, collapsed within each parent to unique sequences with averaged replicate labels, then partitioned by a seeded shuffle. Each preparation stage refuses to overwrite existing outputs, so a task directory, once written, is an immutable contract that downstream training and evaluation code can verify by hash.

```mermaid
flowchart TD
    A["Zenodo record 7992926<br/>(1 GB archive)"] -->|"ranged fetch + CRC32"| B["Raw CSV<br/>(697,658,024 bytes, SHA-256 pinned)"]
    B --> C["audit_table<br/>sequential row filtering"]
    C --> D["collapse_parent<br/>replicate mean, Hamming ≤ 1"]
    D --> E{Preparation variant}
    E -->|"single parent"| F["prepare_local_task<br/>→ local-v1"]
    E -->|"grouped panel"| G["prepare_multiprotein<br/>→ multiprotein-v1"]
    E -->|"training extension"| H["prepare_coverage<br/>→ coverage-v1"]
    F --> I["train.json / validation.json<br/>candidates.json / test_labels.json<br/>manifest.json"]
    G --> I
    H --> J["additional_train.json<br/>training_sets.json<br/>manifest.json"]
```

The three preparation variants share the first two stages and diverge at selection and splitting: `prepare_local_task` picks one protein parent and splits its variant sequences, `prepare_multiprotein` selects a panel of parents grouped by identity and splits at the *group* level, and `prepare_coverage` extends only the training set of an already-frozen panel. The resplit machinery in `split_study.py` re-partitions previously prepared identities without touching the raw release at all.

Sources: [data.py](/src/stability_gfn/data.py#L119-L203), [multiprotein_data.py](/src/stability_gfn/multiprotein_data.py#L122-L259), [coverage_data.py](/src/stability_gfn/coverage_data.py#L93-L211), [docs/data.md](/docs/data.md#L6-L16)

## Source Acquisition with Byte-Level Verification

The raw input is a single member of a ~1 GB Zenodo archive: `Processed_K50_dG_datasets/Tsuboyama2023_Dataset2_Dataset3_20230416.csv` from [record 7992926](https://zenodo.org/records/7992926). Rather than downloading the whole archive, `fetch_megascale.py` reads the ZIP **central directory** from the final 64 KiB of the archive on every invocation, verifies the pinned member's header offset, compressed size, uncompressed size, and CRC32 (`9ac87977`) against hardcoded constants, and then fetches only the ~210 MB compressed member using resumable HTTP byte ranges. The download decompresses incrementally while accumulating SHA-256 and CRC32 checksums, verifies length and CRC before use, publishes the CSV atomically via a `.part` rename, and records the full provenance in `data/raw/download_manifest.json`. Two safety behaviors matter: existing data is never overwritten (`FileExistsError`), and any mismatch between pinned constants and the live archive aborts with "Release changed; review the data contract before downloading."

Sources: [fetch_megascale.py](/scripts/fetch_megascale.py#L14-L34), [fetch_megascale.py](/scripts/fetch_megascale.py#L36-L113), [docs/data.md](/docs/data.md#L6-L16)

## The Audit Contract: Sequential Row Filtering

`audit_table` streams the 776,298-row CSV once, enforcing a fixed sequence of exclusions in which each dropped row is counted and never reintroduced. The checks are: the release must contain all required columns (`name`, `aa_seq`, `WT_name`, `WT_cluster`, `mut_type`, `dG_ML`, `ddG_ML`); the label must parse as a finite float of `dG_ML`; the sequence must use only canonical residues and be 40–72 residues long; and the parent identity (`WT_name`) must be nonempty. Critically, `finite_number` treats missing, censored, and non-finite labels as **absent — never zero**, so unusable measurements cannot masquerade as perfectly stable variants. The relative `ddG_ML` column is retained separately as `reported_ddg` and is never silently substituted for the absolute-stability target; predicted improvement is computed later via the project's own reference subtraction.

| Audit stage | Count removed | Remaining |
|---|---:|---:|
| Input rows | — | 776,298 |
| Missing / censored / non-finite `dG_ML` | 100,831 | 675,467 |
| Length outside 40–72 | 21,638 | 653,829 |
| Retained canonical ML rows | — | **653,829** |
| Eligible parents (≥ 300 valid single substitutions) | — | **413** |

The audit also carries each row's quality metadata (`deltaG_95CI`, `Stabilizing_mut`) and source cluster (`WT_cluster`) forward, because later stages — the multi-protein confidence-interval gate and the grouping edges — depend on them. An optional `parent_names` argument lets coverage studies skip rows of other parents *before* their labels are parsed, enforcing the "select identities first, process measurements only for chosen parents" rule.

Sources: [data.py](/src/stability_gfn/data.py#L13-L30), [data.py](/src/stability_gfn/data.py#L33-L81), [docs/data.md](/docs/data.md#L18-L51)

## Collapse Before Split: Replicate Averaging and Reference Uniqueness

`collapse_parent` transforms a parent's raw rows into its task form under three rules. First, the parent must contain **exactly one** valid wild-type sequence (`mut_type == "wt"`); an ambiguous reference mapping disqualifies the parent entirely (`return None`). Second, only same-length sequences within Hamming distance ≤ 1 of the reference are kept — the `hamming` helper refuses unequal-length comparisons rather than silently counting indels, and multi-mutants are excluded at the source. Third, replicate measurements of the *same* sequence are averaged into a single label **before any splitting occurs**, preserving `replicate_count`, `replicate_label_range`, source names, per-replicate quality fields, and the one-based mutation positions relative to the reference.

> [!TIP]
> The ordering "collapse, then split" is not an implementation detail — it is the leakage rule. Averaging replicates before the partition guarantees that two rows measuring the same sequence can never land on opposite sides of the train/test boundary, and the documented 64 extra replicate observations in the 950-row training/validation splits are a declared policy, not hidden noise.

Sources: [data.py](/src/stability_gfn/data.py#L84-L116), [environment.py](/src/stability_gfn/environment.py#L12-L16), [docs/data.md](/docs/data.md#L23-L24), [docs/data.md](/docs/data.md#L66-L68)

## The Local Task Split (local-v1)

`prepare_local_task` turns the audit into the single-parent benchmark. Eligibility requires at least 300 valid unique single substitutions per parent (`min_variants=300`); among eligible parents, selection uses **coverage first, parent name as tie-break** — explicitly not stability magnitude, so the task choice cannot be steered by label values. The chosen parent is **1O6X.pdb**: 72 residues, cluster `129`, reference stability 4.17963218 kcal/mol, with 1,357 valid substitutions out of 1,368 possible (99.196% coverage).

The split itself is deliberately minimal: unique variants are shuffled with NumPy's default generator (`np.random.default_rng(split_seed)`, seed 42), cut at `int(0.70 · n)` and `int(0.85 · n)`, and the reference sequence is appended to training:

| Split | Sequences | Role |
|---|---:|---|
| Training | 950 | Scorer fitting, scaling; includes the reference |
| Validation | 204 | Scorer selection and validation gate |
| Test identities (`candidates.json`) | 204 | Legal generation support — sequence strings only |
| Test labels (`test_labels.json`) | 204 | Read by evaluation only after model fitting |

The on-disk contract enforces the identity/label separation physically: `candidates.json` contains sorted test sequences for the generation pipeline, while `test_labels.json` is a separate file whose values the training pipeline hashes for provenance but never parses. The directory is created once and then frozen — any second invocation raises `FileExistsError`. The emitted `manifest.json` records the source SHA-256, split seed and fractions, split counts, the full audit counter dict, the replicate policy, and SHA-256 hashes of all four partition files, making every downstream run verifiable against its data.

> [!TIP]
> The initial generation support contains exactly one mutation per candidate *by construction* — every test identity is a measured single substitution — even though the environment's general rule permits at-most-one mutations. Coverage and "distance one from reference" are therefore descriptive properties of the support, not evidence of open-ended novelty; the manifest says so explicitly in its `generalization_claim` field.

Sources: [data.py](/src/stability_gfn/data.py#L119-L158), [data.py](/src/stability_gfn/data.py#L159-L203), [docs/data.md](/docs/data.md#L53-L78)

## Multi-Protein Panel: Grouping, Exposure Exclusion, and Hash-Based Selection

`multiprotein-v1` scales the task from one parent to 64 while keeping evaluation groups untouched by prior project exposure. Preparation adds a quality gate on top of the shared audit: rows are kept only when `deltaG_95CI` is finite, nonnegative, and within `maximum_ci_width` (1.0 kcal/mol), so poorly measured observations cannot enter the panel.

**Grouping** (`group_parents`) builds connected components over all eligible parents using union-find with three edge types: a shared `WT_cluster` identifier, any shared sequence between two parents, and reference-sequence identity ≥ `identity_threshold` (0.4) under a global BLOSUM62 alignment with explicit gap scores (−10/−0.5) and a pinned Biopython version — the pinned scorer and sorted parent order make alignment ties reproducible. Any parent in a group where *any* member appears in the frozen prior-exposure inventory (by parent name or sequence SHA-256) is excluded wholesale, and the exclusions are recorded in `excluded_exposure.json`.

**Selection and splitting** (`choose_panel`) is outcome-independent by construction: within each unexposed component, the representative parent is the one minimizing `sha256(f"{selection_seed}:{name}")`; groups are ordered the same way; and the first `parent_count` (64) groups are assigned train/validation/test roles by a seeded permutation at the **group level** (70/15/15 → 44/10/10 parents). Each selected parent contributes its reference plus 64 hash-ordered variants. Two guards close the panel: duplicate sequences across the panel abort preparation, and any cross-partition reference-identity pair ≥ threshold raises an error.

| Config key (`configs/multiprotein-data.json`) | Value | Purpose |
|---|---:|---|
| `identity_threshold` | 0.4 | Minimum reference identity forcing same-group union |
| `maximum_ci_width` | 1.0 | Quality gate on `deltaG_95CI` (kcal/mol) |
| `parent_count` / `variants_per_parent` | 64 / 64 | Panel size and per-parent variant budget |
| `selection_seed` / `split_seed` | 20261110 / 42 | Deterministic, label-free ordering and role assignment |

Output artifacts mirror the local-v1 philosophy with group awareness: `train.json`, `validation.json`, identity-only `test_identities.json`, sealed `test_labels.json`, plus `groups.json`, `parent_inventory.json`, `excluded_exposure.json`, `cross_parent_identity.json`, and a manifest that records the maximum cross-partition identity, Biopython version, and every file hash. The exposure inventory itself is built once by `inventory_prior_exposure.py` from identity-only manifests of prior runs and is refuse-to-overwrite frozen; the script documents that its original archive sources were deleted, so the preserved snapshot is authoritative.

Sources: [multiprotein_data.py](/src/stability_gfn/multiprotein_data.py#L17-L71), [multiprotein_data.py](/src/stability_gfn/multiprotein_data.py#L74-L124), [multiprotein_data.py](/src/stability_gfn/multiprotein_data.py#L122-L259), [configs/multiprotein-data.json](/configs/multiprotein-data.json#L1-L13), [inventory_prior_exposure.py](/scripts/inventory_prior_exposure.py#L14-L64), [docs/data.md](/docs/data.md#L81-L85)

## Training-Only Coverage Expansion

`coverage-v1` answers a targeted question — does more training diversity help, with evaluation held perfectly fixed? — by extending **only** the training set of the frozen multiprotein panel. `read_source` first verifies, by SHA-256, the original run's config, data manifest, feature cache, and every prepared data file; nothing proceeds if any hash drifts. New components are chosen by the same identity-hash scheme (`addition_order`), restricted to components absent from both the original roles and the recorded exposure exclusions.

The pipeline then selects identities before measurements: `audit_table` is invoked with `parent_names` so labels of unused parents are never parsed, and each newly selected parent is re-collapsed and checked against the frozen `parent_inventory.json` (same reference, same valid-sequence count) before contributing its reference + 64 variants. `validate_training_sets` enforces the structural invariants of the expansion: no sequence or group may overlap the validation/test identities, each parent belongs to exactly one component with exactly `variants_per_parent + 1` rows, and the staged training sets (44/64/86 parents) must be **strictly nested**, extending the unchanged baseline. The result is 42 additional components supplying 2,730 added training rows while validation and test remain byte-identical to `multiprotein-v1` — the manifest asserts `validation_and_test_unchanged: true`.

Sources: [coverage_data.py](/src/stability_gfn/coverage_data.py#L11-L48), [coverage_data.py](/src/stability_gfn/coverage_data.py#L51-L90), [coverage_data.py](/src/stability_gfn/coverage_data.py#L93-L211), [docs/data.md](/docs/data.md#L87-L94)

## Resplit Studies: Sequence and Mutation-Position Holdouts

The split-robustness machinery asks a different question: was the original 70/15/15 cut lucky? `split_study.py` re-partitions the *same* prepared identities under new seeds (43, 44, 45 — the original seed 42 is explicitly rejected in `prepare_split_inputs`) and, optionally, under a different **split unit**. `split_indices` reproduces the canonical rule — sort mutant identities, shuffle with the given seed, floor-cut at 70/85%, reference always in training, with sorted test indices to align with the prefix tree's canonical ordering. `position_split_indices` instead shuffles the *set of observed mutation positions* and keeps every variant of a position together, producing a mutation-position holdout where evaluation occurs at residues unseen in training; it rejects indels and multi-mutants rather than assigning them to arbitrary groups.

Verification precedes any partitioning. `prepare_split_inputs` hash-checks the pilot run's config and manifest, the pooled feature cache against its provenance record, the ProGen checkpoint files, and the tokenizer; it then **reconstructs the original split from cached identities alone** and requires exact agreement with the manifest's partition memberships and sizes — proving the cached data is the original task before new partitions are derived. Each new partition's overlap with the original test set is computed and disclosed in `readiness.json`, because these resplits are overlapping views of previously inspected variants — a development check, not independent confirmation.

The study's execution discipline mirrors preparation: every partition is written to disk *before* predictor fitting ("labels are inherited, never used to choose splits"), each split gets a freshly fitted predictor with training-only label normalization, no GFlowNet is trained, and `summarize_split_results` compares each target against the prior for its *own* support rather than a global baseline — with an explicit caution that one fixed MLP seed per split does not characterize optimization variability.

Sources: [split_study.py](/src/stability_gfn/split_study.py#L20-L83), [split_study.py](/src/stability_gfn/split_study.py#L86-L197), [split_study.py](/src/stability_gfn/split_study.py#L199-L319), [split_study.py](/src/stability_gfn/split_study.py#L321-L498), [configs/split-robustness.json](/configs/split-robustness.json#L1-L18), [docs/data.md](/docs/data.md#L33-L40)

## Cross-Cutting Design Invariants

Across all five preparation paths, the same invariants recur, implemented at different enforcement points:

| Invariant | Mechanism | Enforcement point |
|---|---|---|
| Labels never influence selection or splits | Coverage/name ranking; SHA-256 identity hashes; identity-first audit | [data.py](/src/stability_gfn/data.py#L141-L143), [multiprotein_data.py](/src/stability_gfn/multiprotein_data.py#L93-L104), [coverage_data.py](/src/stability_gfn/coverage_data.py#L36-L48) |
| Replicates averaged before splitting | `collapse_parent` mean per identical sequence | [data.py](/src/stability_gfn/data.py#L84-L116) |
| Evaluation identities ≠ evaluation labels | `candidates.json` / `test_identities.json` vs. `test_labels.json` on disk | [data.py](/src/stability_gfn/data.py#L162-L167), [multiprotein_data.py](/src/stability_gfn/multiprotein_data.py#L200-L206) |
| Immutability once written | `FileExistsError` refusals; frozen exposure inventory; file SHA-256 manifests | [data.py](/src/stability_gfn/data.py#L130-L132), [inventory_prior_exposure.py](/scripts/inventory_prior_exposure.py#L14-L17), [multiprotein_data.py](/src/stability_gfn/multiprotein_data.py#L122-L124) |
| Determinism | Pinned NumPy PCG64 seeds; hash ordering; pinned Biopython + explicit alignment scores | [data.py](/src/stability_gfn/data.py#L149), [multiprotein_data.py](/src/stability_gfn/multiprotein_data.py#L54-L59) |
| Honest generalization claims | `generalization_claim` / `scope` fields in manifests | [data.py](/src/stability_gfn/data.py#L190), [multiprotein_data.py](/src/stability_gfn/multiprotein_data.py#L230-L231) |

> [!TIP]
> When you add a new preparation variant, resist reusing one JSON file for both identities and labels. The physical file separation is what allows training and generation code to prove — via hashing in the manifest — that evaluation outcomes were never read during fitting; merging the files would make that proof impossible even if the code never parsed the labels.

Sources: [data.py](/src/stability_gfn/data.py#L168-L203), [multiprotein_data.py](/src/stability_gfn/multiprotein_data.py#L219-L259), [coverage_data.py](/src/stability_gfn/coverage_data.py#L51-L90), [docs/data.md](/docs/data.md#L53-L70)

## Where to Go Next

The prepared splits feed directly into the reward and evaluation stack: the training/validation labels drive scorer fitting as described in [Stability Scorer Pipeline](12-stability-scorer-pipeline), while the reward arithmetic over these measured labels is covered in [Prior-Times-Property Reward Formulation](11-prior-times-property-reward-formulation) and its IDR-specific evolution in [IDR Reward Contract Evolution](13-idr-reward-contract-evolution). To see how these partitions were stress-tested experimentally, continue to [Reward Noise and Split Robustness Studies](18-reward-noise-and-split-robustness-studies); for how the manifests and hashes described here are consumed at run time, see [Artifacts and Provenance Management](19-artifacts-and-provenance-management) and [Testing Strategy](22-testing-strategy).