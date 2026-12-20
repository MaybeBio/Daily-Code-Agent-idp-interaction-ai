# Do graph-based amino-acid encodings improve conformational-property prediction for intrinsically disordered proteins across natural and synthetic sequences? — code availability section

Source-only repository prepared for the revised Scientific Reports manuscript, from the existing WP12 release candidate, its original scientific modules, and the later executed notebooks retrieved from the project. The manuscript title is undecided. This is an upload staging package, not a published release.

## Contents
- `src/`, `tests/`, `configs/`: original encoders, graph construction, models, objectives, training and evaluation, frozen configurations and method constants. All 28 scientific source modules independently recovered during Stage1A are byte-identical to the WP12 candidate.
- `notebooks/`: original Phases 0–7, Phase-8 context-learning lineage, Phase-9 IDRome and Phase-10 Objective A, four-case graph example, and corrective evidence/replay/training/final A05 notebooks. All execution outputs cleared. The notebook code-cell text is preserved; notebook file hashes change when outputs/metadata are stripped. `NOTEBOOK_SOURCE_MANIFEST.csv` records both.
- `manuscript_generators/`: figure/table generator source from the submitted v3 LaTeX projects. These are the historical v3 generators; they do not incorporate the requested v3.1 writing/display edits.
- `environment/`: recorded environments and a convenience dependency list.
- `DATA_SOURCES.md`, `REPRODUCTION.md`: source links, hashes, execution order, limits.

## Start here
Read `DATA_SOURCES.md` and `REPRODUCTION.md`. Original Colab notebooks expect `/content/drive/MyDrive/Research_Objectives/ResObj2` and the separate revision sibling. These are project-relative conventions, not credentials or public Drive access. Use a fresh working copy and configure paths before executing. Do not run all historical audits blindly: some intentionally reproduce discrepancies, perform costly training, or require historical receipts. Do not tune against previously inspected TEST.

The companion aggregate Supplementary Data archive is separate (Zenodo or journal supplementary files); no source datasets are included. After publication, replace draft links in the paper with the actual GitHub version/commit and aggregate archive DOI. Read `LICENSE_DECISION_REQUIRED.md` before applying a code license.

## Scope and limitations
This package supports inspection of the original methods and corrective implementation and independent recomputation after acquiring the required source data and reconstructing dependencies. It is not an assertion of fresh end-to-end reproduction, exact historical checkpoint replication, or universal graph superiority. Historical manifests referencing original byte-identical executed notebooks cannot be validated using the output-stripped copies alone. Some historical checkpoints, binding receipts and row-level outputs are required for direct replay and must be retained privately or regenerated; they are intentionally excluded. Recreating original runs can be computationally expensive. See the validation report for checks performed on this package.

## Quick integrity checks
`python reproduction/verify_source_inputs.py --idp /path/to/Rg_data.npy --idrome /path/to/IDRome_DB.csv` verifies source hashes. `python reproduction/verify_aggregate_archive.py /path/to/extracted/ResObj2_Zenodo_Aggregate_Data` verifies the aggregate archive. See `VALIDATION_REPORT.md` for the actual test scope.
