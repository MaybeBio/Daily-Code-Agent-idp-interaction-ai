# PhaSeAgent

<p align="center">
  <strong>Multi-Agent Scientific Research System for Protein Liquid–Liquid Phase Separation (LLPS) &amp; Biomedical Discovery</strong>
</p>

<p align="center">
  <a href="#installation">Installation</a> •
  <a href="#quick-start">Quick Start</a> •
  <a href="#architecture--faculties">Faculties</a> •
  <a href="#isolated-3-tier-environments">Environments</a> •
  <a href="#cli-reference">CLI Reference</a> •
  <a href="https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/README_zh.md">简体中文</a>
</p>

---

**PhaSeAgent** is a terminal-native multi-agent scientific research system tailored for biomolecular condensates, protein liquid–liquid phase separation (LLPS), and multi-omics discovery. Powered by an in-process embedded CLI/TUI runtime (`polymath/`), PhaSeAgent coordinates **1 Research Coordinator** and **15 specialized domain Faculties** across **590+ scientific skills** and **10 isolated scientific computing environment pools**.

## Key Features

- **16 Declarative Scientific Faculties**: One `research-coordinator` orchestrating 15 domain specialists (`condensate-research`, `protein-research`, `molecular-design`, `clinical-research`, `single-cell`, `transcriptomics`, `genomics`, `genetic-analysis`, `epigenomics`, `multi-omics`, `immunology`, `microbial-ecology`, `data-analysis`, `data-query`, and `deep-research`).
- **Interactive Clarification First**: Surfaces critical biological assumptions and study branch points (disease subtypes, de novo discovery vs. known-target characterization, evidence thresholds, species scope, and compute budgets) before dispatching heavy analyses.
- **Full-Stack LLPS & Biomedical Skills**: Built-in deterministic workflows for sequence grammar (`LocalCIDER`), disorder (`MobiDB-lite`, `metapredict`), phase separation propensity (`PhaSePred`, `catGRANULE`), driving motifs (`PhaSeMotif`), inter-IDR energetics (`FINCHES`), co-condensation (`CoDropleT`), coarse-grained molecular dynamics (`OpenMM` + `CALVADOS` / `OpenABC`), biomedical databases (`UniProt`, `ClinVar`, `GWAS Catalog`, `HPA`, `DepMap`, `TCGA`, `OMIM`, `CD-CODE`), and the complete `bioSkills` bioinformatics reference collection.
- **Zero-Host-Pollution 3-Tier Environments (`$PHASEAGENT_HOME`)**: Manages an isolated Miniforge installation (`register_envs: false`) with Global, Project, and Temporary tiers—never runs `conda init` and never touches `~/.bashrc` or `~/.condarc`.
- **In-Process Embedded Runtime & Auditable Traces**: Zero background daemon or local TCP socket drift; per-project SQLite session isolation, `bubblewrap` workspace sandboxing across 5 permission modes, and one-command chain-of-thought offline HTML export (`phaseagent trace export`) for manuscript peer review.

---

## Installation

### Prerequisites

- **Python** `>= 3.10`
- **Linux** (`x64` / `arm64`, `bubblewrap` recommended for OS-level workspace sandboxing) or **macOS** (`Apple Silicon arm64` / `Intel x64`)

### Option 1: npm (Recommended)

Installs the `phaseagent` CLI together with prebuilt native TUI/runtime binaries for your platform (no Bun installation required):

```bash
npm install -g phaseagent
```

### Option 2: GitHub Release Archive

Download the prebuilt platform bundle from [GitHub Releases](https://github.com/notwhiteblank/PhaSeAgent/releases), extract it, and run `./install.sh`:

```bash
tar -xzf phaseagent-v0.1.0-linux-x64.tar.gz
cd phaseagent
./install.sh
```

### Option 3: From Source (Development)

Requires [Bun](https://bun.sh) `>= 1.3.14` and Python `>= 3.10`:

```bash
git clone https://github.com/notwhiteblank/PhaSeAgent.git
cd PhaSeAgent
cd polymath && bun install && cd ..
./install.sh --dev
```

---

## Quick Start

### 1. Configure Model Credentials

Export one or more provider API keys in your shell (or place them in `$PHASEAGENT_HOME/.env` / project `.env`; see [`.env.example`](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/.env.example)):

```bash
export OPENAI_API_KEY="sk-..."
# Also supports ANTHROPIC_API_KEY, GEMINI_API_KEY, DEEPSEEK_API_KEY, DASHSCOPE_API_KEY
```

### 2. Verify Readiness & Install Scientific Environment Pools

```bash
phaseagent doctor

# Install environment tiers on demand into $PHASEAGENT_HOME (default: ~/.local/share/phaseagent)
phaseagent env install core       # bio-core (biomedical APIs, statistics, survival, plotting)
phaseagent env install llps       # llps-cpu + llps-motif (LocalCIDER, PhaSePred, FINCHES, PhaSeMotif)
phaseagent env status
```

### 3. Initialize a Study Project & Launch TUI

```bash
mkdir my-llps-study && cd my-llps-study
phaseagent init
phaseagent
```

Launching `phaseagent` inside any subdirectory of an initialized project automatically resolves the enclosing `.phaseagent/` project root, sharing project environments, custom skills, and session history.

---

## CLI Reference

```bash
phaseagent                                 # Launch interactive TUI in current project
phaseagent --faculty <name>                # Connect directly to a specific specialist Faculty
phaseagent --scratch                       # Launch in an ephemeral scratch workspace
phaseagent --new-round <tag>               # Create an isolated experimental round from inputs/
phaseagent --auto | --full-auto            # Enable guided or unattended sandbox auto-review
phaseagent init [path] [--name <label>]    # Initialize directory as a PhaSeAgent project root
phaseagent doctor [--json] [--live]        # Check runtime, API keys, MCP configs, and environments
phaseagent run "<prompt>" [options]        # Execute a deterministic non-interactive task
phaseagent env status|install|promote|gc   # Manage Global / Project / Temporary Conda environments
phaseagent datalake status|download        # Manage local Parquet/DuckDB biomedical reference tables
phaseagent service status|start|stop       # Manage optional local embedding / MinerU / RAG daemons
phaseagent validate                        # Validate custom Faculties, Skills, and project.json
phaseagent trace list|view|export|compare  # Inspect runs or export redacted offline HTML trace bundles
phaseagent forge                           # Build and dual-gate verify new domain Skills
phaseagent --version                       # Print version
```

---

## Architecture & Faculties

| Faculty | Domain Responsibility | Default Environment Pools |
| --- | --- | --- |
| `research-coordinator` | Problem clarification, hypothesis decomposition, delegation & synthesis | — |
| `condensate-research` | LLPS propensity, driving IDR/motifs, FINCHES, CoDropleT, CG-MD, condensate partners | `llps-cpu`, `llps-motif`, `llps-gpu`, `bio-core` |
| `protein-research` | Sequence architecture, isoforms, structural features, PTM & domain analysis | `bio-core`, `bio-chem`, `llps-cpu` |
| `molecular-design` | Mutagenesis planning, small-molecule/peptide design, docking & MD protocols | `bio-chem`, `llps-cpu`, `llps-gpu` |
| `clinical-research` | Disease cohorts, survival modeling, clinical genetics & translational biomarkers | `bio-core`, `bio-bulk-r` |
| `single-cell` | scRNA-seq QC, clustering, cell-type annotation, trajectory & cell–cell communication | `bio-scrna`, `bio-spatial`, `bio-core` |
| `transcriptomics` | Bulk RNA-seq differential expression, pathway enrichment, WGCNA & splicing | `bio-bulk-r`, `bio-core` |
| `genomics` | Variant calling, structural variants, copy-number & genome architecture | `bio-gwas-seq`, `bio-core` |
| `genetic-analysis` | GWAS summary statistics, fine-mapping (`susieR`), colocalization & Mendelian randomization | `bio-gwas-seq`, `bio-bulk-r`, `bio-core` |
| `epigenomics` | ATAC-seq, ChIP-seq, Hi-C/chromatin conformation & regulatory element analysis | `bio-gwas-seq`, `bio-bulk-r`, `bio-core` |
| `multi-omics` | Cross-modality factor integration (`MOFA+`, `Muon`), network & pathway fusion | `bio-spatial`, `bio-scrna`, `bio-bulk-r`, `bio-core` |
| `immunology` | TCR/BCR repertoire (`scirpy`), immune infiltration & cytokine signaling | `bio-scrna`, `bio-bulk-r`, `bio-core` |
| `microbial-ecology` | Amplicon/metagenomic profiling, phylogenetics & metabolic reconstruction | `bio-phylo-micro`, `bio-core` |
| `data-analysis` | Statistical modeling, machine learning, figure generation & reproducibility checks | `bio-core`, `bio-bulk-r` |
| `data-query` | Structured retrieval across UniProt, ClinVar, GWAS, HPA, DepMap, TCGA, OMIM & PDB | `bio-core` |
| `deep-research` | Multi-source literature retrieval (`scholar-rag-mcp`, PubMed, arXiv) & citation verification | `bio-core` |

### Customizing Faculties & Skills

PhaSeAgent resolves configurations across four layers (`Temporary > Project > User Global > Built-in`):
- Keep `SKILL.md` files pure and portable (never hardcode faculty names inside `SKILL.md`).
- Bind project-specific or user-global skills incrementally in `.phaseagent/project.json` or `$PHASEAGENT_HOME/config.json` via `add_skills` / `add_environments`, then run `phaseagent validate`.

---

## Isolated 3-Tier Environments

All scientific runtimes reside under `$PHASEAGENT_HOME` (default `~/.local/share/phaseagent`):

| Pool | Preset Tier | Runtime | Core Packages |
| --- | --- | --- | --- |
| `llps-cpu` | `llps` | Python 3.12 | `localcider`, `mobidb-lite`, `metapredict`, `phasepred`, `catgranule`, `finches` |
| `llps-motif` | `llps` | Python 3.8 | `PhaseMotif` (isolated legacy PyTorch/motif attribution runtime) |
| `llps-gpu` | `llps-gpu` | Python 3.10 | `CoDropleT` (JAX/AF2), `OpenMM`, `CALVADOS`, `OpenABC` |
| `bio-core` | `core` | Python 3.11 | Biomedical REST clients, `duckdb`, `statsmodels`, `lifelines`, `scikit-survival`, `scikit-image`, plotting |
| `bio-scrna` | `omics` | Python 3.11 | `scanpy`, `anndata`, `harmonypy`, `pydeseq2`, `gseapy`, `scirpy`, `celltypist`, `decoupler`, `liana` |
| `bio-bulk-r` | `omics` | R 4.4 | `DESeq2`, `edgeR`, `limma`, `Seurat`, `clusterProfiler`, `WGCNA`, `ComplexHeatmap`, `coloc`, `susieR` |
| `bio-gwas-seq` | `omics` | CLI / Py 3.11 | `samtools`, `bcftools`, `bedtools`, `plink2`, `regenie`, `gatk4`, `snpEff`, `MAGeCK`, `cooler`, `bioframe` |
| `bio-chem` | `chem` | Python 3.11 | `rdkit`, `openbabel`, `vina`, `meeko`, `biotite`, `gemmi`, `MDAnalysis`, `cobra` |
| `bio-spatial` | `omics` | Python 3.11 | `squidpy`, `spatialdata`, `scvelo`, `cellrank`, `palantir`, `muon`, `mofapy2` |
| `bio-phylo-micro` | `omics` | Python 3.11 | `scikit-bio`, `biom-format`, `sourmash`, `vsearch`, `iqtree`, `fasttree`, `kraken2`, `spades` |

### Optional Literature & Structure MCP Servers

`phaseagent/phaseagent.jsonc` integrates four MCP endpoints out of the box:
- **RCSB PDB** (`remote`): Enabled automatically over HTTPS (`https://mcp-beta.rcsb.org/mcp`).
- **PubMed** (`npx @cyanheads/pubmed-mcp-server`): Set `NCBI_API_KEY` for higher E-utilities throughput.
- **arXiv** (`uvx arxiv-mcp-server`): Stores downloaded preprints under `$PHASEAGENT_HOME/arxiv-papers`.
- **Scholar-RAG** ([`scholar-rag-mcp`](https://github.com/notwhiteblank/scholar-rag-mcp), `pip install scholar-rag-mcp`): Local full-text biomedical corpus search backed by Qdrant.

---

## Repository Structure

```text
PhaSeAgent/
├── bin/                   # CLI entrypoints (phaseagent bash & Node shim)
├── phaseagent/            # Declarative configuration, 16 faculties, 10 environment recipes/probes, Python CLI & forge
├── skills/                # Curated LLPS/biomedical skills + bioSkills reference catalog
├── polymath/              # Embedded TUI/CLI runtime engine (Bun / TypeScript / Effect)
├── services/              # Optional local embedding (rag-local) & full-text inspection (research-tools) services
├── docs/                  # Architecture specifications & ADRs (see docs/INDEX.md)
├── tests/                 # Unit tests, environment probes, and skill regression suites
└── install.sh             # Local / source entrypoint installer
```

## License

Released under the [MIT License](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/LICENSE).
