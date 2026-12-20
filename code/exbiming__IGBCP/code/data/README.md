# Source data

[Repository](https://github.com/exbiming/IGBCP/blob/HEAD/README.md) | [Analysis methods](https://github.com/exbiming/IGBCP/blob/HEAD/code/README.md) | [Result tables](https://github.com/exbiming/IGBCP/blob/HEAD/results/README.md)

## Proteomes

The [source workbook](https://github.com/exbiming/IGBCP/blob/HEAD/data/species/pep_reference_sources.xlsx) and
[TSV index](https://github.com/exbiming/IGBCP/blob/HEAD/data/species/proteomes.tsv) distinguish the 17 [reference proteomes](https://github.com/exbiming/IGBCP/blob/HEAD/data/proteomes/reference)
used to construct the model from the three [validation proteomes](https://github.com/exbiming/IGBCP/blob/HEAD/data/proteomes/validation).
All FASTAs contain Ensembl Plants release 62 peptides, including isoforms.
See [Stage 01](https://github.com/exbiming/IGBCP/blob/HEAD/code/01_proteome_sources) for the verification procedure.

Use `role` in the TSV index to select a set. The index includes SHA256
checksums and protein counts. Blank dates are unconfirmed. The
[processing manifests](https://github.com/exbiming/IGBCP/blob/HEAD/data/species/manifests) record the reference batches.
Use the [species manifest](https://github.com/exbiming/IGBCP/blob/HEAD/data/species/manifests/species_manifest.tsv) for the
length analysis. The [residue audit](https://github.com/exbiming/IGBCP/blob/HEAD/data/species/manifests/raw_idr_inputs.tsv)
starts from raw IDRs; the [90D calculation](https://github.com/exbiming/IGBCP/blob/HEAD/data/species/manifests/feature_inputs.tsv)
starts from the cleaned IDRs.

## Functional annotations

| Material | Files |
| --- | --- |
| Gene Ontology and plant subset | [go-basic](https://github.com/exbiming/IGBCP/blob/HEAD/data/annotations/ontology/go-basic.obo.gz), [plant GO slim](https://github.com/exbiming/IGBCP/blob/HEAD/data/annotations/ontology/goslim_plant.obo) |
| Reference proteomes | [Source mapping](https://github.com/exbiming/IGBCP/blob/HEAD/data/annotations/reference_sources.tsv), [BioMart fields and KEGG identifiers](https://github.com/exbiming/IGBCP/blob/HEAD/data/annotations/annotation_identifiers.tsv) |
| Validation proteomes | [Cacao](https://github.com/exbiming/IGBCP/blob/HEAD/data/annotations/cacao_sources.tsv), [banana and grapevine](https://github.com/exbiming/IGBCP/blob/HEAD/data/annotations/banana_grapevine_sources.tsv) |
| Scripts | [Annotation retrieval, gene mapping and enrichment](https://github.com/exbiming/IGBCP/blob/HEAD/code/07_functional_enrichment) |

Each [annotation directory](https://github.com/exbiming/IGBCP/blob/HEAD/data/annotations) uses the proteome identifier.
`go_fetch/` holds BioMart rows; `go_slim/` contains the gene associations,
ontology-specific term tables and mapping summaries. `kegg/` contains
the pathway-to-gene and pathway-to-name tables used by the analysis.
Where required, `kegg_id_map.tsv` bridges study gene identifiers to KEGG keys.
Large tables may have a `.gz` suffix. The corresponding `run_metadata.tsv`
beside each final enrichment result records its input paths.

Reference, banana and grapevine inputs use the April 2026 snapshots.
Cacao uses the October 2026 snapshot: release 62 peptides with release 63
BioMart annotations. The [release comparison](https://github.com/exbiming/IGBCP/blob/HEAD/data/annotations/tcacao/release_comparison.json)
and [per-protein checks](https://github.com/exbiming/IGBCP/blob/HEAD/data/annotations/tcacao/per_protein_equivalence.tsv.gz)
compare identifiers, sequences and gene mappings, not GO annotations.
Use the recorded snapshots to reproduce the enrichment analyses.

For `mpoly`, `osat_zs97` and `musa`, no direct KEGG reference was used.
In `smoell` the filtered KEGG background was empty despite an available
reference. See the [enrichment tables](https://github.com/exbiming/IGBCP/blob/HEAD/results/README.md#functional-enrichment)
for the distinction between unavailable tests and nonsignificant results.

## Reference model

- [Training manifest](https://github.com/exbiming/IGBCP/blob/HEAD/data/reference/training_manifest.tsv): selected K and file paths for each proteome. The 17 proteomes form a single discovery panel. The indica representative is ZS97.
- [Feature dictionary](https://github.com/exbiming/IGBCP/blob/HEAD/data/reference/feature_manifest.tsv): ordered composition and patterning features. The composition prior is specific to each proteome.
- [Tree](https://github.com/exbiming/IGBCP/blob/HEAD/data/reference/plant_tree.nwk) and [clade labels](https://github.com/exbiming/IGBCP/blob/HEAD/data/reference/clades.tsv): groupings used to assess support.
- [Cluster universe](https://github.com/exbiming/IGBCP/blob/HEAD/data/reference/reference_cluster_universe.tsv) and [functional lookup](https://github.com/exbiming/IGBCP/blob/HEAD/data/reference/reference_cluster_function_lookup.tsv): join using both `species` and `cluster_label`. Keep clusters with no enriched terms when reconstructing the complete universe.
- [Class centroids](https://github.com/exbiming/IGBCP/blob/HEAD/data/reference/pifc_family_centroids.tsv) and [projection limits](https://github.com/exbiming/IGBCP/blob/HEAD/data/reference/pifc_family_calibration.tsv): reference values for assigning native validation clusters to pIFCs.

## Evaluation inputs

| Analysis | FASTA | Native labels | Prediction tables |
| --- | --- | --- | --- |
| Functional transfer | [IDRs](https://github.com/exbiming/IGBCP/blob/HEAD/data/validation/cross_species_annotated.fasta) | [Cluster annotations](https://github.com/exbiming/IGBCP/blob/HEAD/data/validation/cross_species_annotated_truth.tsv) | [Ranked clusters](https://github.com/exbiming/IGBCP/blob/HEAD/results/functional_validation) |
| Matched pIFC evaluation | [IDRs](https://github.com/exbiming/IGBCP/blob/HEAD/data/validation/pifc_binary_balanced.fasta) | [Paired labels](https://github.com/exbiming/IGBCP/blob/HEAD/data/validation/pifc_binary_balanced_truth.tsv) | [Class calls](https://github.com/exbiming/IGBCP/blob/HEAD/results/pifc_validation) |

The predictor receives the FASTA sequences, not the native labels. The
[native sources](https://github.com/exbiming/IGBCP/blob/HEAD/data/validation/native_sources.tsv) link each species to its
[IDRs, assignments, annotations and projections](https://github.com/exbiming/IGBCP/blob/HEAD/results/validation_labels).
The [input reconstruction](https://github.com/exbiming/IGBCP/blob/HEAD/code/09_prediction) uses these tables and
the sampling records. Preserve the query identifiers. The sets share 143
exact sequences and address different questions; do not pool them.

| Key | Interpretation |
| --- | --- |
| `query_id` | FASTA header and primary key within an evaluation set |
| `species` | Source proteome in a label table; reference proteome in a ranked prediction |
| `source_idr_id` | `idr_id` in the source proteome's assignment table |
| `native_species_cluster_label` | Native cluster, not the predicted reference cluster |
| `truth_go_*_ids`, `truth_kegg_bases` | Native GO identifiers and normalized pathway names, separated by pipes |
| `expected_pifc_id` | Projected class; empty for unassigned queries |
| `matched_pair_id` | Pair identifier in the matched set |
| `sequence_sha256` | Exact sequence identifier across sets |

## File index

[provenance.tsv](https://github.com/exbiming/IGBCP/blob/HEAD/data/provenance.tsv) records one row per distributed analysis
file. Use `stage`, `scope` and `selection` to locate a table. The
`repository_file` column points into this repository. `work_path` resolves
paths such as `./result/` in study manifests. See the
[restoration example](https://github.com/exbiming/IGBCP/blob/HEAD/code/README.md#working-directories).

The two SHA256 fields identify the source and the distributed file.
`verbatim` includes renamed files; `gzip` alone means decompression restores
the source bytes. Other operations identify subsets, path substitutions
or adaptations of the study scripts. Where several records contribute to
a file, `additional_sources` lists their paths and checksums.

## Attribution

- [Ensembl Plants](https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-62/fasta/) provides the release-specific proteomes. BioMart supplied gene identifiers and annotations. See [Ensembl terms](https://www.ensembl.org/info/about/legal/disclaimer.html).
- [Gene Ontology Consortium](https://geneontology.org/) ontology and plant slim, [2026-01-23 release](https://release.geneontology.org/2026-01-23/), are provided under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The study mapped annotations to the plant subset. See [GO attribution](https://geneontology.org/docs/go-citation-policy/).
- [KEGG](https://www.kegg.jp/) pathway data are copyright Kanehisa Laboratories. The files here are the study-specific input tables and analysis outputs. Refer to [KEGG terms](https://www.kegg.jp/kegg/legal.html) for reuse.

The [project data license](https://github.com/exbiming/IGBCP/blob/HEAD/LICENSE-DATA) applies to the authors' contributions.
