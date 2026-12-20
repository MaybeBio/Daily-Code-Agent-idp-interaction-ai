# Packaging validation (not a new experiment)

- Original scientific source modules: 28/28 matched the independently retrieved Stage1A source bytes.
- Notebook format: 28/28 validated with nbformat; code-cell content unchanged from the source used to prepare the package; outputs and attachments stripped. Private document links in markdown were removed.
- All standalone Python files passed syntax compilation before packaging. Colab notebook cells contain magics and shell commands, and were not all executed.
- Frozen encoder lookup tables: 8/8 registered encoder-table hash references match (OHE and ordinal share one file). Both original and corrective HPS-KR formats match their recorded hashes.
- Selected CPU unit tests for one-hot, count, composition and ordinal encoders: 33 passed; one data-dependent patterning-pair test deselected on rerun because the dataset-derived `data/processed/patterning_pairs.csv` is deliberately excluded. An initial run gave 33 passed and that one FileNotFoundError. The full encoder test suite did not finish within the available test window.
- No fresh training, inference, graph materialization, GPU execution, or full end-to-end reconstruction. No new scientific claims from package checks.
- Common credential-pattern scan found no matches. This is not a formal secret/security audit. A documented generic Colab root convention and source-data retrieval references remain.
- The original third-party datasets, benchmark sequence tables, assignments, row-level predictions, graph shards, pretrained weights, and checkpoints are excluded. The fixed residue lookup parameters are method constants with their source provenance. The exact upstream CALVADOS snapshot is retrieved separately.
- Author/institution software license and release authorization remain required; actual GitHub commit and Zenodo DOI do not yet exist.
