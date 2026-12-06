# AFflecto Nextflow updates

## Unreleased

- Enable explicit FReSa sidechain placement with `--place_sidechains true`. The default is `false`.

## v0.2.0

Changes since v0.1.3 for local Linux workstation users:

- Resume tracks input additions, removals and TSV edits. Unaffected proteins can reuse cached ensembles.
- External input, output and launch directories support spaces. Site-specific binds are optional, and the preprocessing image cache is configurable.
- Structure and TSV checks identify invalid inputs before generation. Batch summaries give per-accession rejection reasons and let independent valid proteins finish.
- FReSa reports validated conformer counts and execution outcomes separately. Every generated candidate is retained, including partial ensembles and extra conformers. Use the per-protein inventory to select valid PDBs.
- Installation instructions and bundled examples cover both classification modes. Scientific defaults and SRS/TRS sampling semantics are preserved. The existing ORAS images retain their v0.1.0 image tags.

All four standard/TSV and TRS combinations passed genuine Ubuntu workstation tests, including a two-protein batch and unchanged resume. All 30 published conformers passed basic structural and rigid-region checks. Other Linux distributions, HPC execution and recovery from a hard mid-task interruption remain unverified.
