# PhaSeAgent Official Environment Pools

This directory defines the 10 official standard environment pools for PhaSeAgent:

| Pool | Tier | Runtime | Purpose |
| --- | --- | --- | --- |
| `llps-cpu` | `llps` | Python 3.12 | LocalCIDER, MobiDB-lite IDR, PhaSePred/catGRANULE, FINCHES |
| `llps-motif` | `llps` | Python 3.8 | Isolated PhaSeMotif classification and motif attribution |
| `llps-gpu` | `llps-gpu` | Python 3.10 | CoDropleT (JAX/AF2) and OpenMM + CALVADOS 2/3 + OpenABC (HPS-Urry/KR, Mpipi, MOFF) coarse-grained MD |
| `bio-core` | `core` | Python 3.11 | Public biomedical APIs, datalake DuckDB/Parquet queries, image/FRAP quantification, ML/survival, plotting |
| `bio-scrna` | `omics` | Python 3.11 | Scanpy, AnnData, Harmony, Scrublet, PyDESeq2, GSEApy, Scirpy, CellTypist, CASSIA, decoupler, LIANA |
| `bio-bulk-r` | `omics` | R 4.4 / Bioconductor | DESeq2, edgeR, limma, Seurat, clusterProfiler, WGCNA, fgsea, GSVA, sva, flowCore, ComplexHeatmap, GEOquery, metafor, coloc, susieR |
| `bio-gwas-seq` | `omics` | CLI / Python 3.11 | samtools, bcftools, bedtools, plink/plink2, regenie, gatk4, snpEff 5.1, MAGeCK, pysam, cooler, bioframe |
| `bio-chem` | `chem` | Python 3.11 | RDKit, OpenBabel, Vina, Meeko, Biotite, Gemmi, MDAnalysis, COBRApy, primer3-py, pydna |
| `bio-spatial` | `omics` | Python 3.11 | Squidpy, SpatialData, scVelo, CellRank, Palantir, Muon, MOFA+ |
| `bio-phylo-micro` | `omics` | Python 3.11 | scikit-bio, BIOM, sourmash, VSEARCH, IQ-TREE, FastTree, ClipKIT, snp-dists, Kraken2, SPAdes, Infernal, tRNAscan-SE |

## 3-Tier Hierarchy & Isolation

All runtime environments live under `$PHASEAGENT_HOME` (default `~/.local/share/phaseagent`):

- `$PHASEAGENT_HOME/miniforge`: Dedicated Miniforge installation (`base` stays clean; never runs `conda init` or touches `~/.bashrc` / `~/.condarc`).
- `$PHASEAGENT_HOME/envs/`: Global tier (10 official pools + promoted user-global environments).
- `$PHASEAGENT_HOME/project-envs/<project_id>/`: Project tier (Python `venv --system-site-packages` overlays with `constraints.txt`, `R_LIBS_USER` overlays, or project-scoped Conda prefixes).
- `$PHASEAGENT_HOME/scratch-envs/`: Temporary tier (session sandboxes, removable with `phaseagent env gc` or promotable with `phaseagent env promote`).
- `$PHASEAGENT_HOME/cache/`: Persistent Numba JIT and Matplotlib font cache mounted into `/tmp/phaseagent-cache` inside `bwrap` runs.

## Tier Presets

```bash
phaseagent env status
phaseagent env install core       # bio-core
phaseagent env install llps       # llps-cpu, llps-motif
phaseagent env install llps-gpu   # llps-gpu
phaseagent env install chem       # bio-chem
phaseagent env install omics      # bio-scrna, bio-bulk-r, bio-gwas-seq, bio-spatial, bio-phylo-micro
phaseagent env install all        # all 10 official pools
```

> Note: Host personal Conda directories (e.g., `~/conda/envs/`) are never copied or symlinked; recipes and probes are rebuilt cleanly under `$PHASEAGENT_HOME`.

## PhaSePred External Vendor Data (`$PHASEAGENT_HOME/resources/phasepred/`)

`PhaSePred` (`llps-cpu`) includes components that cannot be redistributed via PyPI/conda (`espritz.zip`, `Phosphorylation_site_dataset.gz`, and the static `elife-31486-code2-v2.tgz` PScore archive). On a fresh machine, stage/unpack them into `$PHASEAGENT_HOME/resources/phasepred/` (`pscore/`, `espritz/` with `run`, and `phosphositeplus/Phosphorylation_site_dataset.gz`) and verify with `phasepred check-tools --strict`. Runtime commands set `XDG_DATA_HOME=$PHASEAGENT_HOME/resources` (without setting `PHASEPRED_DATA_ROOT`) so `PhaSePred` resolves external vendor tools under `$XDG_DATA_HOME/phasepred` while using its wheel-bundled ensemble models.
