# FXR1 Opisthokonta Orthologs: Conservation & Amyloidogenicity Pipeline

A modular Snakemake pipeline for systematic analysis of amyloidogenic
conservation in FXR1 protein orthologs across Opisthokonta.

## Scientific Rationale

FXR1 (Fragile X-Related protein 1) is an RNA-binding protein essential for
synaptic plasticity, memory consolidation, and translational regulation.
As a member of the FMR1/FXR1/FXR2 family, it contains KH domains and an RGG
box — structural elements involved in RNA binding and, critically, in
liquid-liquid phase separation (LLPS). This positions FXR1 at the boundary
between functional condensation and pathological aggregation: a boundary
this pipeline is designed to probe.

By mapping amyloidogenic potential across FXR1 orthologs spanning
>600 million years of Opisthokonta evolution (fungi → invertebrates →
vertebrates → mammals), we can distinguish between:
- **Conserved APRs under purifying selection** → likely functional
  (structural cores, phase separation mediators)
- **APRs under relaxed constraint** → tolerated but not selected
- **APRs under positive selection** → adaptive changes in aggregation propensity
- **Lineage-specific APRs** → recently acquired aggregation potential

## Pipeline Architecture

```
Block 0: QC & Ortholog Validation
    ├── Length/ambiguity filtering
    ├── Reciprocal best-hit BLAST (paralog exclusion)
    ├── HMM validation (FXR1 family profile)
    └── CD-HIT redundancy reduction

Block 1: Multiple Sequence Alignment
    ├── MAFFT (L-INS-i) / MUSCLE / ClustalO in parallel
    ├── T-Coffee TCS quality evaluation
    ├── Composite rank selection of best alignment
    └── trimAl trimming (-automated1)

Block 2: Amyloidogenicity & Disorder Prediction
    ├── 10 amyloidogenicity tools (local + remote)
    ├── 2 disorder predictors (IUPred3, flDPnn)
    ├── Z-score normalization (cross-species comparability)
    ├── Weighted consensus scoring + sliding-window smoothing
    └── APR boundary calling

Block 3: Conservation of Amyloidogenic Regions
    ├── Per-column conservation (Shannon entropy / JSD)
    ├── Henikoff phylogenetic weighting
    ├── Composite amyloid conservation scores
    ├── Rate4Site evolutionary rate estimation
    └── PAML dN/dS selection analysis on APRs

Block 4: Functional & Structural Annotation
    ├── InterProScan domain annotation
    ├── UniProt, MobiDB, DisProt feature retrieval
    ├── AlphaFold2 pLDDT structural confidence
    ├── Gatekeeper residue analysis (R/K/D/E/P at APR boundaries)
    └── Region classification hierarchy

Block 5: Phylogenetic Analysis
    ├── IQ-TREE2 ML tree (ModelFinder + ultrafast bootstrap)
    ├── Midpoint / outgroup rooting
    ├── Ancestral sequence reconstruction (ASR)
    └── Score mapping onto phylogeny (iTOL / ggtree)

Block 6: Statistics & Reporting
    ├── Feature matrix assembly
    ├── Spearman correlations + FDR correction
    ├── Phylogenetic Independent Contrasts (PIC)
    ├── Permutation tests (APR enrichment + gatekeeper enrichment)
    ├── Taxonomic group comparisons (Mann-Whitney U)
    └── Comprehensive final report
```

## Requirements

- **Snakemake** ≥ 7.0 with `--use-conda`
- **Conda** / **Mamba** for environment management
- ~16 GB RAM for PAML and IQ-TREE2 on large datasets
- Internet access for remote prediction tools (WALTZ, PASTA2, etc.)

### External tools requiring manual installation

Some tools are not available via conda and must be installed separately:
- **FoldAmyloid**, **ArchCandy**, **CrossBeta-Predictor**, **PATH** — standalone tools
- **IUPred3** — requires academic license from https://iupred3.elte.hu/
- **InterProScan** — requires Java; install from https://interproscan-docs.readthedocs.io/
- **Rate4Site** — https://www.tau.ac.il/~itMDre4site/

Update paths in `config.yaml` or ensure tools are on `$PATH`.

## Quick Start

```bash
# 1. Clone and enter the pipeline directory
cd fxr1_pipeline/

# 2. Place your input files
#    - resources/fxr1_opisthokonta_orthologs.fasta  (EggNOG orthologs)
#    - resources/reference_fxr1.fasta                (curated reference FXR1)
#    - resources/FXR1_family.hmm                     (optional HMM profile)
#    - resources/fxr1_cds.fasta                      (CDS for dN/dS, optional)

# 3. Edit config.yaml as needed (tool paths, thresholds, etc.)

# 4. Dry run
snakemake --use-conda --cores 8 -n

# 5. Execute
snakemake --use-conda --cores 8 --configfile config.yaml

# 6. Visualize the DAG
snakemake --dag | dot -Tpdf > pipeline_dag.pdf
```

## Input Format

The primary input is a multi-FASTA of FXR1 orthologs from EggNOG
(Opisthokonta level). Headers should ideally contain species identifiers
in one of these formats:
- `>ENSP00000001234.Homo_sapiens ...`
- `>sp|Q92841|FXR1_HUMAN Fragile X ...`
- `>tr|A0A1234|A0A1234_DANRE ...`
- `>SEQID [Genus species]`

## Configuration

All parameters are in `config.yaml`. Key tunables:

| Parameter | Section | Default | Description |
|-----------|---------|---------|-------------|
| `min_length` | qc | 200 | Minimum sequence length (aa) |
| `exclude_patterns` | qc | FMR1, FXR2, FMRP | Paralog header patterns |
| `cdhit_identity` | qc | 0.98 | Redundancy threshold |
| `mafft.strategy` | msa | L-INS-i | MAFFT alignment strategy |
| `trimming.strategy` | msa | -automated1 | trimAl mode |
| `min_tools_agree` | prediction | 3 | Consensus APR calling threshold |
| `normalize_zscore` | prediction | true | Cross-species normalization |
| `method` | conservation | jsd | JSD or Shannon entropy |
| `phylo_weighting` | conservation | true | Henikoff sequence weights |
| `run_paml` | conservation.selection | true | dN/dS analysis |
| `n_permutations` | statistics | 10000 | Permutation test iterations |

## Output Structure

```
results/
├── qc/
│   ├── orthologs_validated.fasta      # Final clean ortholog set
│   └── qc_report.html                 # QC summary with filtering stats
├── msa/
│   ├── raw/                           # Per-tool alignments + quality scores
│   ├── best_alignment.fasta           # Selected best raw alignment
│   ├── best_alignment_trimmed.fasta   # Trimmed alignment (main downstream input)
│   └── msa_quality_report.html
├── prediction/
│   ├── raw/                           # Per-tool score files
│   ├── consensus_scores.tsv           # Per-residue consensus across tools
│   ├── apr_regions.tsv                # Called APR boundaries
│   ├── disorder_scores.tsv            # IUPred3/flDPnn scores
│   └── prediction_report.html
├── conservation/
│   ├── positional_conservation.tsv    # Per-column conservation + amyloid fraction
│   ├── apr_conservation_scores.tsv    # Conservation mapped onto APRs
│   ├── rate4site_rates.tsv            # Evolutionary rates
│   ├── selection_results.tsv          # PAML dN/dS results
│   └── conservation_report.html
├── annotation/
│   ├── raw/                           # InterPro, UniProt, pLDDT, disorder DBs
│   ├── annotated_regions.tsv          # Classified APRs
│   ├── gatekeeper_analysis.tsv        # Gatekeeper residue analysis
│   └── annotation_report.html
├── phylogeny/
│   ├── fxr1.treefile                  # ML tree (IQ-TREE2)
│   ├── fxr1_rooted.treefile           # Rooted tree
│   ├── asr_results.tsv                # Ancestral sequence reconstruction
│   ├── tree_with_scores.pdf           # Annotated tree visualization
│   └── itol_datasets/                 # iTOL annotation files
├── statistics/
│   ├── feature_matrix.tsv             # Per-sequence features
│   ├── correlation_matrix.tsv         # Pairwise feature correlations
│   ├── pic_results.tsv                # Phylogenetic independent contrasts
│   ├── permutation_enrichment.tsv     # APR conservation permutation test
│   ├── gatekeeper_enrichment.tsv      # Gatekeeper boundary enrichment
│   ├── group_comparisons.tsv          # Vertebrate vs invertebrate etc.
│   └── final_report.html              # Comprehensive integrated report
└── logs/                              # Per-rule log files
```

## Extending the Pipeline

### Adding a new prediction tool
1. Add the tool name to `config.yaml` → `prediction.tools.local` or `.remote`
2. Write a wrapper in `scripts/pred_run_local.py` or `scripts/pred_run_remote.py`
3. Add a binarization threshold to `TOOL_THRESHOLDS` in `scripts/pred_consensus.py`

### Integration with AmyloidBench
The consensus scoring framework in Block 2 is designed for compatibility
with the AmyloidBench metapredictor infrastructure. The XGBoost stacking
architecture can replace the weighted voting consensus if trained models
are available — update `scripts/pred_consensus.py` to load the stacker.

## Citation

If you use this pipeline, please cite the underlying tools:
- MAFFT: Katoh & Standley, 2013
- IQ-TREE2: Minh et al., 2020
- trimAl: Capella-Gutiérrez et al., 2009
- PAML/codeml: Yang, 2007
- Rate4Site: Pupko et al., 2002
- Individual prediction tools as per their publications

## License

MIT License — see LICENSE file.
