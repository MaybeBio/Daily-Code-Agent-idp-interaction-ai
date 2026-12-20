# Analysis methods

[Repository](https://github.com/exbiming/IGBCP/blob/HEAD/README.md) | [Input data](https://github.com/exbiming/IGBCP/blob/HEAD/data/README.md) | [Result tables](https://github.com/exbiming/IGBCP/blob/HEAD/results/README.md)

## Workflow

| Stage | Scripts | Method |
| --- | --- | --- |
| 00 | [Software](https://github.com/exbiming/IGBCP/blob/HEAD/code/00_environment) | Check the requirements for the analysis of interest. |
| 01 | [Proteome sources](https://github.com/exbiming/IGBCP/blob/HEAD/code/01_proteome_sources) | Verify complete release 62 peptide FASTAs, including isoforms. |
| 02 | [IDR identification](https://github.com/exbiming/IGBCP/blob/HEAD/code/02_idr_prediction) | Run MobiDB-lite in InterPro extra mode, parse the main feature (`-`) and exclude IDRs containing disallowed residues. |
| 03 | [NARDINI+ features](https://github.com/exbiming/IGBCP/blob/HEAD/code/03_nardini_features/run_stage3_from_manifest.py) | Estimate a composition prior per proteome. Compute 54 composition and 36 patterning features with 100,000 scrambles for patterning. Preserve IDR identifiers because they affect random seeds. |
| 04 | [Clustering](https://github.com/exbiming/IGBCP/blob/HEAD/code/04_clustering/run_branch_kmeans_profiles.py) | Fit K-means models to IDRs of 70-300 residues with feature values clipped at 3. |
| 05 | [Candidate K](https://github.com/exbiming/IGBCP/blob/HEAD/code/05_k_selection/select_candidate_k.py) and [final K](https://github.com/exbiming/IGBCP/blob/HEAD/code/05_k_selection/select_final_k.py) | Propose three values per proteome. Compare them after mapping and enrichment. |
| 06 | [IDR assignment](https://github.com/exbiming/IGBCP/blob/HEAD/code/06_idrome_mapping/run_full_idrome_mapping.py) | For each K, assign IDRs with `status=ok` to the nearest centroid. `d_min` is the second-smallest squared distance minus the smallest. |
| 07 | [Enrichment](https://github.com/exbiming/IGBCP/blob/HEAD/code/07_functional_enrichment/run_stage7_enricher_from_stage6.R) | Require `d_min >= 1.5` and at least 35 residues for non-linkers or 45 for linkers. Use a gene background specific to each annotation source. |
| 08 | [Community detection](https://github.com/exbiming/IGBCP/blob/HEAD/code/08_pifc_discovery/detect_communities.py) | Construct a graph from the selected clusters of all 17 reference proteomes. Use the [clade map](https://github.com/exbiming/IGBCP/blob/HEAD/data/reference/clades.tsv) with `--clade-map`. |
| 09 | [Prediction](https://github.com/exbiming/IGBCP/blob/HEAD/code/09_prediction) | Prepare native labels and query sequences. Run pIFCmap on each FASTA separately. |
| 10 | [Evaluation](https://github.com/exbiming/IGBCP/blob/HEAD/code/10_validation) | Evaluate functional transfer and class assignments from the saved predictions. |

For the clustering and candidate K scripts, specify `--length-min 70`,
`--length-max 300`, `--clip-cutoff 3` and `--result-scope formal`.
The length limits apply to model fitting, not to the full IDR assignment.

The final K ranking uses the number of significant cluster-source combinations,
then the number of significant enrichment rows, median prediction strength, median
bootstrap ARI and finally the smaller K. Only the selected model enters the graph.

For community analysis, [prepare the inputs](https://github.com/exbiming/IGBCP/blob/HEAD/code/08_pifc_discovery/prepare_merge_inputs.py)
and [test merges](https://github.com/exbiming/IGBCP/blob/HEAD/code/08_pifc_discovery/test_community_merges.py) with
[branch_support.R](https://github.com/exbiming/IGBCP/blob/HEAD/code/08_pifc_discovery/branch_support.R) as `--pvclust-r`.
After classification, summarize [functions](https://github.com/exbiming/IGBCP/blob/HEAD/code/08_pifc_discovery/summarize_functions.py)
and [representative IDRs](https://github.com/exbiming/IGBCP/blob/HEAD/code/08_pifc_discovery/select_representative_idrs.py).

## Reproduce the class assignments

Run from the repository root with pandas and NumPy. The comparison prints
nothing if the pIFC identifiers, evidence and membership counts agree.

```bash
work=$(mktemp -d)
python3 code/08_pifc_discovery/classify_communities.py \
  --communities-tsv results/pifc/panel17_final_communities.tsv \
  --output-dir "$work"
python3 code/08_pifc_discovery/summarize_evidence.py \
  --communities-tsv results/pifc/panel17_final_communities.tsv \
  --promotion-tsv "$work/c_to_pifc_promotion_assessment.tsv" \
  --output-dir "$work"
diff -u results/pifc/promoted_pifc_id_mapping.tsv "$work/promoted_pifc_id_mapping.tsv"
```

Use `community_id` to join the tables. The initial rank of a community is
not its final pIFC identifier. To check the prediction analyses without
rerunning pIFCmap, follow the [evaluation commands](https://github.com/exbiming/IGBCP/blob/HEAD/code/10_validation).

## Working directories

For Stages 02-08, restore the paths in the [file index](https://github.com/exbiming/IGBCP/blob/HEAD/data/provenance.tsv)
to a new directory. Run from the repository root with Python 3.9 or later
and about 4 GB of free space. Stages 09 and 10 use the repository directly.

```bash
repo=$PWD
work=$(python3 code/restore_inputs.py "$(mktemp -d)/study")
cd "$work"
```

[Restoration](https://github.com/exbiming/IGBCP/blob/HEAD/code/restore_inputs.py) unpacks only files marked `gzip`, places
the shared feature dictionary beside each 90D matrix and copies the final
enrichment results into each three-model comparison. The original files
in the repository stay unchanged. Run scripts that read relative paths
in the [training manifest](https://github.com/exbiming/IGBCP/blob/HEAD/data/reference/training_manifest.tsv) here.

For example, reproduce the [first batch](https://github.com/exbiming/IGBCP/blob/HEAD/results/species/batch1_final_k.tsv)
of K decisions using its saved enrichment comparison:

```bash
python3 "$repo/code/05_k_selection/select_final_k.py" \
  --stage5-root result/species/stage5_k/group1 \
  --stage6-root result/species/stage6_map/group1 \
  --stage7-comparison "$repo/results/species/batch1_gate_comparison.tsv" \
  --outdir "$work/decisions" --prefix batch1
diff -u "$repo/results/species/batch1_final_k.tsv" "$work/decisions/batch1_relaxed_70_300_final_k.tsv"
cd "$repo"
```

Use `remaining15` and `batch2` for the second batch. The historical directory
name is unchanged; the batch contains 12 reference proteomes.
