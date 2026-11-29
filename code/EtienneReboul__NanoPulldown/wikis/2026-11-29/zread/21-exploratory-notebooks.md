

The `notebooks/` directory is where NanoPulldown's hypotheses are tested after — and sometimes against — the pipeline's own outputs. These seven files (five Jupyter notebooks plus two Python worker modules) live entirely outside the Snakemake DAG: they never run as pipeline rules, they consume the pipeline's parquet outputs and raw structure files, and they write their conclusions to `reports_<run>/` directories or back into `config.local.yaml`. This page documents the inventory, the worker/notebook architecture that keeps heavy compute reproducible, the two dedicated conda environments, and a walkthrough of each notebook's analysis. It assumes you have already run the pipeline once and have `results_<run>/` populated — see [Quick Start](2-quick-start) if not.

Sources: [trp_pockets.py](notebooks/trp_pockets.py#L1-L11), [ago1_aim_atg8.py](notebooks/ago1_aim_atg8.py#L1-L10)

## The Notebook Inventory

Each notebook answers one concrete biological or operational question. The two `.py` files are not notebooks themselves but deterministic "workers" that the notebooks either invoke from the shell or read cached output from — a split this page details in the next sections.

| File | Question it answers | Reads | Writes | Environment |
|---|---|---|---|---|
| `top_interactors.ipynb` | Which preys rank highest by interface metric? | `results/<bait>__<prey>/interface_metrics.parquet`, `data/pxd013906_uniprot_mapping.csv` | ranked tables + plots | `nanopulldown-esmfold2-notebook` |
| `fbw2_ago1_trp_pockets.ipynb` | Do FBW2's five tryptophans sit inside AGO1 cavities? Which mutations to test? | ColabFold samples (CIF + pLDDT), `plip_contacts.parquet`, `cdd_sites.parquet` | `reports_ago1_autophagy_colabfold/fbw2_trp_pockets` | `nanopulldown-cavity-notebook` |
| `fbw2_ago1_trp_pockets_abcfold.ipynb` | Same question over a 600-model, 6-engine ABCfold ensemble | `kvfinder_*.parquet` cache, `all_selected_summary.csv`, CDD annotation | ensemble agreement tables | `nanopulldown-cavity-notebook` |
| `trp_pockets.py` (worker) | — runs pyKVFinder over all ABCfold models in parallel | `selected_models.csv`, minimized PDBs, CIF-derived pLDDT | `kvfinder_trp.parquet`, `kvfinder_residues.parquet` | cavity env, from the shell |
| `ago1_aim_atg8.py` (worker) | Which AGO1 `[WFY]xx[LIV]` windows contact ATG8 peptide-binding sites? | `plip_contacts.parquet` × 9 ATG8 pairs, `cdd_sites.parquet`, FASTAs | `atg8_sites.parquet`, `aim_contacts_per_sample.parquet`, `aim_summary.*` | analysis env, from the shell |
| `ago1_atg8_aim_pocket_heatmap.ipynb` | Heatmap view of AIM × ATG8 contact support | worker's parquet outputs | rendered heatmap figures | analysis env |
| `esmfold2_memory_model.ipynb` | What is the safe `esmfold2.max_tokens` on this Mac? | `config.yaml` + `config.local.yaml`, `configs/pairs.parquet` | `results/esmfold2_memory_probe/*`, `recommendation.json` | `nanopulldown-esmfold2-notebook` |

Sources: [top_interactors.ipynb](notebooks/top_interactors.ipynb#L3-L18), [fbw2_ago1_trp_pockets.ipynb](notebooks/fbw2_ago1_trp_pockets.ipynb#L3-L96), [fbw2_ago1_trp_pockets_abcfold.ipynb](notebooks/fbw2_ago1_trp_pockets_abcfold.ipynb#L3-L42), [ago1_atg8_aim_pocket_heatmap.ipynb](notebooks/ago1_atg8_aim_pocket_heatmap.ipynb#L3-L14), [esmfold2_memory_model.ipynb](notebooks/esmfold2_memory_model.ipynb#L3-L60)

## Architecture: Notebooks Outside the DAG

To read the diagram below: solid boxes are directories or files the pipeline already produces, rounded boxes are notebooks, and the two hexagons are the Python workers. The key architectural point is that **notebooks are pure consumers of pipeline artifacts** — the only arrow that flows back into the pipeline is the memory notebook's recommendation, which you paste into `config.local.yaml` as `esmfold2.max_tokens`, closing the loop with `inputs expand` (which skips pairs over that limit).

```mermaid
flowchart LR
    subgraph DAG["Snakemake pipeline artifacts"]
        RES["results_&lt;run&gt;/&lt;bait&gt;__&lt;prey&gt;/<br/>plip_contacts.parquet<br/>interface_metrics.parquet"]
        ANN["data/annotation_*/<br/>cdd_sites.parquet"]
        PAIRS["configs/pairs.parquet<br/>(n_tokens column)"]
    end
    subgraph WORKERS["notebooks/*.py workers"]
        AIMW["ago1_aim_atg8.py"]
        TPW["trp_pockets.py"]
    end
    subgraph NOTEBOOKS["notebooks/*.ipynb"]
        AIMNB["ago1_atg8_aim_pocket_<br/>heatmap.ipynb"]
        FBWNB["fbw2_ago1_trp_pockets.ipynb"]
        ABCNB["fbw2_ago1_trp_pockets_<br/>abcfold.ipynb"]
        MEMNB["esmfold2_memory_model.ipynb"]
        TINB["top_interactors.ipynb"]
    end
    RES --> AIMW
    ANN --> AIMW
    AIMW --> CACHE1["reports_*/aim_atg8/*.parquet"] --> AIMNB
    RES --> FBWNB
    TPW --> CACHE2["reports_*/trp_pockets/<br/>kvfinder_*.parquet"] --> ABCNB
    RES --> TINB
    PAIRS --> MEMNB
    MEMNB -.->|"esmfold2.max_tokens"| PAIRS
```

Every notebook pins its data contracts to the same parquet schemas the pipeline writes — `plip_contacts.parquet` (per-sample residue-residue contacts), `interface_metrics.parquet` (per-sample ipSAE/iLIS/Pinc rows), and the annotation layer's `cdd_sites.parquet`. Because the notebooks read these rather than the intermediate CIF files wherever possible, they remain fast and restartable. Note also the `ROOT` auto-detection idiom — `Path("..") if Path("../Snakefile").exists() else Path(".")` — which lets every notebook run identically from `notebooks/` or the repository root.

Sources: [fbw2_ago1_trp_pockets.ipynb](notebooks/fbw2_ago1_trp_pockets.ipynb#L48-L96), [ago1_aim_atg8.py](notebooks/ago1_aim_atg8.py#L12-L27), [top_interactors.ipynb](notebooks/top_interactors.ipynb#L8-L18), [esmfold2_memory_model.ipynb](notebooks/esmfold2_memory_model.ipynb#L391-L404)

## The Worker/Notebook Split

The Trp-pocket and AIM analyses each follow the same two-tier pattern: a plain Python module owns the **deterministic heavy compute** (cavity detection, alignment-transfer of annotations), while the notebook owns **aggregation, statistics, and visualization**. The ABCfold dataset makes the motivation concrete — 600 models × 6 engines take roughly 35 minutes on 12 cores, far too long for a notebook cell to hold open. `trp_pockets.py` therefore distributes models across a `ProcessPoolExecutor`, flushes accumulated results to parquet every 25 completions, and skips model IDs already present in the cache on re-run, so interrupted passes resume where they left off and failed models are retried next invocation.

| Concern | `.py` worker | `.ipynb` notebook |
|---|---|---|
| Role | deterministic heavy compute | interactive aggregation, statistics, plots |
| Concurrency | `ProcessPoolExecutor`, `--workers N` | single kernel |
| Resumability | parquet cache; `done = set(...)` skip; per-model retry | reads cache only; asserts completeness |
| Cost | ~35 min (ABCfold pass, 12 workers) | seconds per cell |
| Examples | `trp_pockets.py`, `ago1_aim_atg8.py` | both `fbw2_*` notebooks, heatmap notebook |

The contract is enforced at load time: `fbw2_ago1_trp_pockets_abcfold.ipynb` asserts `set(trp.model_id) == set(models.model_id)` and aborts with "cache incomplete … run trp_pockets.py" rather than silently analyzing a stale subset. The ColabFold sibling notebook, whose dataset is only five models, keeps its pyKVFinder pass inline but caches identically behind a `FORCE = False` flag — the worker split is a scale decision, not a dogma.

Sources: [trp_pockets.py](notebooks/trp_pockets.py#L137-L170), [fbw2_ago1_trp_pockets_abcfold.ipynb](notebooks/fbw2_ago1_trp_pockets_abcfold.ipynb#L50-L95), [fbw2_ago1_trp_pockets.ipynb](notebooks/fbw2_ago1_trp_pockets.ipynb#L59-L96)

## Two Dedicated Conda Environments

Notebook dependencies are deliberately isolated from the pipeline's rule environments in two `envs/*_notebook.yaml` files, each of which becomes a named Jupyter kernel you register once. The cavity environment bundles pyKVFinder, gemmi, and py3Dmol for structure work; the ESMFold2 notebook environment is a superset of the pipeline's own `esmfold2.yaml` (adding `esm` + `mlx-lm`) plus Jupyter and matplotlib — which allows the memory notebook to discover a probe interpreter that can import the model stack.

| | `nanopulldown-cavity-notebook` | `nanopulldown-esmfold2-notebook` |
|---|---|---|
| Env file | `envs/cavity_notebook.yaml` | `envs/esmfold2_notebook.yaml` |
| Serves | both FBW2 Trp-pocket notebooks | memory-model notebook + `top_interactors.ipynb` |
| Scientific deps | pyKVFinder ≥ 0.7, gemmi, py3Dmol | `esm`, `mlx` ≥ 0.30, `mlx-lm` (manual `--no-deps` install) |
| Data/plot deps | pandas, pyarrow, matplotlib | pandas, pyarrow, matplotlib |
| Extra step after `conda env create` | `ipykernel install --user --name nanopulldown-cavity-notebook` | pip install `mlx-lm` with `--no-deps`, then register kernel |

Both files pin OpenBLAS to its **pthreads build** (`libopenblas=*=*pthreads*`). Setup is exactly two commands per environment, taken from the header comments:

```bash
conda env create -f envs/cavity_notebook.yaml
conda run -n nanopulldown-cavity-notebook python -m ipykernel install --user \
    --name nanopulldown-cavity-notebook
```

> [!TIP]
> The pthreads pin is not cosmetic: the pyKVFinder and torch wheels each bundle their own libomp, so conda's default OpenMP-linked OpenBLAS would load a second libomp copy and abort with `OMP: Error #15: libomp already initialized` on `import torch`. Any new notebook environment you add must carry this pin — the same pitfall is documented for the CUDA rule environments.

Sources: [envs/cavity_notebook.yaml](envs/cavity_notebook.yaml#L1-L28), [envs/esmfold2_notebook.yaml](envs/esmfold2_notebook.yaml#L1-L35)

## Case Study 1: Trp Pockets → Mutation Candidates

The flagship notebooks answer a wet-lab question: in the AGO1 (O04379) × FBW2 (Q9ZPE4) models, do FBW2's tryptophans W225, W258, W275, W295, and W313 insert into AGO1 cavities, and which residues would a mutation assay target? The method is cavity detection on **apo AGO1** — FBW2 is removed and low-confidence AGO1 residues are trimmed first, so any space the Trp indole occupied re-emerges as cavity if AGO1 wraps around it. A global pass assigns each Trp to an AGO1 cavity; a second **ligand-mode** pass (the Trp side chain declared as the "ligand", restricted to 5 Å around it) measures each sub-pocket's volume, area, depth, hydropathy, and lining residues. PLIP interactions and CDD sites are cross-referenced for interaction types and functional-site bonus evidence, and residues are scored across samples to propose mutations.

The numeric protocol is identical in notebook and worker — only the pLDDT scale differs (ColabFold pLDDT is rescaled to 0–1, so the notebook trims at `0.5`, while the ABCfold CIF's `b_iso`-derived pLDDT trims at `50.0`):

| Parameter | Value | Meaning |
|---|---|---|
| `STEP / PROBE_IN / PROBE_OUT` | 0.6 / 1.4 / 8.0 Å | grid resolution and probe radii; 8 Å catches shallow grooves that a 4 Å probe misses |
| `LIGAND_CUTOFF` | 5.0 Å | radius defining the "Trp sub-pocket" in ligand mode |
| `CONTACT` | 4.5 Å | AGO1 heavy-atom-to-indole contact threshold |
| `PLDDT_TRIM` | 0.5 or 50.0 | drop floppy AGO1 residues (N-term creates fake cavities) |
| `CHANNEL_MIN_VOL` | 5000 Å³ | any global cavity this large is the central nucleic-acid channel |
| `TRP` | [225, 258, 275, 295, 313] | FBW2 tryptophans under test |

To run the pair of notebooks end to end:

```mermaid
flowchart TD
    A["conda env create -f envs/cavity_notebook.yaml"] --> B["register kernel<br/>nanopulldown-cavity-notebook"]
    B --> C["pipeline outputs ready:<br/>ColabFold samples for O04379__Q9ZPE4<br/>(fold + PLIP + annotation)"]
    C --> D{"Which dataset?"}
    D -->|"ColabFold, 5 models"| E["fbw2_ago1_trp_pockets.ipynb<br/>pyKVFinder inline, cached unless FORCE=True"]
    D -->|"ABCfold, 600 models"| F["python notebooks/trp_pockets.py abcfold --workers 12<br/>resumable, ~35 min"]
    F --> G["fbw2_ago1_trp_pockets_abcfold.ipynb<br/>reads cache only"]
    E --> H["per-residue mutation score tables<br/>+ pocket_W&lt;n&gt;.pdb grid exports"]
    G --> H
```

The ABCfold variant adds ensemble-specific reasoning you will not find in the ColabFold one: an IR insertion makes the modelled AGO1 1,050 aa versus UniProt's 1,048, so `trp_pockets.model_to_uniprot` renumbers residues (model = UniProt + 2 from position 332 on) and every table carries both column names; PAE is unused because the six engines (AlphaFold3, Boltz, Chai-1, OpenFold3, Protenix, RoseTTAFold3) share no PAE format, so support comes from ipTM, pose clusters, and engine agreement instead; and RoseTTAFold3's inflated pLDDT is flagged as a caveat that only affects global cavity volumes, not local sub-pockets.

Sources: [fbw2_ago1_trp_pockets.ipynb](notebooks/fbw2_ago1_trp_pockets.ipynb#L3-L38), [fbw2_ago1_trp_pockets.ipynb](notebooks/fbw2_ago1_trp_pockets.ipynb#L48-L96), [trp_pockets.py](notebooks/trp_pockets.py#L18-L43), [fbw2_ago1_trp_pockets_abcfold.ipynb](notebooks/fbw2_ago1_trp_pockets_abcfold.ipynb#L3-L42), [trp_pockets.py](notebooks/trp_pockets.py#L31-L33)

## Case Study 2: AIM Windows vs ATG8 Peptide-Binding Sites

`ago1_aim_atg8.py` implements a stricter version of motif detection than sequence scanning alone. It enumerates every canonical AIM window (`[WFY]xx[LIV]`: aromatic at *i*, aliphatic at *i+3*) in AGO1, then declares a window **supported** in a given ColabFold sample only when *both* the aromatic and the aliphatic residue make a PLIP contact with an ATG8 residue annotated in a CDD "peptide binding site 1 or 2" of that isoform. The structural nuance is ATG8H (Q8S925): CDD finds no domain in it, so its sites are **synthetic** — transferred from the other ATG8s through BLOSUM62 pairwise alignments and kept only where at least half of the donor isoforms agree, with a `synthetic=True` flag carried through every output row. ATG8I, whose CDD entry has no peptide sites at all, simply has empty columns.

Running `python notebooks/ago1_aim_atg8.py` writes five artifacts to `reports_ago1_autophagy_colabfold/aim_atg8/`: the transferred site table, per-sample contact rows, an aggregated summary (CSV + parquet), and a pivot matrix of supported-sample counts for every window × isoform combination. The heatmap notebook is then a thin presentation layer: rows are AIM windows (labeled like `Y126-YQAV-V129`), columns are ATG8 isoform × pocket, and each cell counts the ColabFold samples (0–5) in which the contact holds — the notebook's header explicitly documents the synthetic-site caveat so a reader of the rendered heatmap inherits the interpretation, not just the picture. This worker-first pattern mirrors how the pipeline itself treats motif evidence; for the in-DAG counterpart of motif/partner matching, see [ELM Motif Partner Matching](18-elm-motif-partner-matching), and for the PLIP mechanics the workers consume, see [PLIP Contact Analysis](10-plip-contact-analysis).

Sources: [ago1_aim_atg8.py](notebooks/ago1_aim_atg8.py#L1-L10), [ago1_aim_atg8.py](notebooks/ago1_aim_atg8.py#L29-L54), [ago1_aim_atg8.py](notebooks/ago1_aim_atg8.py#L57-L110), [ago1_atg8_aim_pocket_heatmap.ipynb](notebooks/ago1_atg8_aim_pocket_heatmap.ipynb#L3-L14)

## Case Study 3: ESMFold2 Memory Model → `esmfold2.max_tokens`

This notebook is operational rather than biological: it determines the pair-length ceiling above which ESMFold2-Fast dies on Apple Silicon with `[metal::malloc] Attempting to allocate N bytes which is greater than the maximum allowed buffer size`. Memory grows with token count roughly **super-quadratically (n^2.2 measured on an M4 Max)** because pair representations dominate, so the ceiling depends on your machine's RAM, Metal's single-buffer cap, and `esmfold2.num_diffusion_samples`. To read the sequence diagram: the notebook acts only as a driver, spawning the actual folding in a child process and harvesting one JSON line per probe length; the child is *expected* to die violently at the ceiling, and the driver recovers the crash parameters by regex over its log.

```mermaid
sequenceDiagram
    participant NB as notebook (driver)
    participant W as probe_worker.py (subprocess)
    participant MLX as MLX/Metal runtime
    NB->>W: launch ramp of lengths + pipeline loop/step settings
    W->>MLX: load ESMFold2 weights (~25 GiB resident)
    W-->>NB: {"event": "loaded", "base_bytes": ...}
    loop each probe length n
        W->>MLX: fold synthetic 2-chain complex (random seq, n tokens)
        W-->>NB: {"event": "ok", "n": ..., "peak_bytes": ...}
    end
    MLX--xW: abort at ceiling (buffer > max_buffer_length)
    NB->>NB: parse crash log → alloc bytes, buffer cap
    NB->>NB: fit extra(n)=A·n^p; k = alloc / n_f² / samples
    NB->>NB: recommend max_tokens = ceiling × (1 − 10% margin)
```

> [!TIP]
> The probe **deliberately crashes the worker** — that is the design, not a failure mode. Because the Metal abort kills the process (exit 134) and cannot be caught in-process, the notebook writes the worker to disk at runtime (`PROBE_DIR/probe_worker.py`), streams its JSONL progress with a 3-second drain loop, and parses the fatal allocation from the log afterwards. Never inline these folds in notebook cells; one oversized length would kill your kernel and lose the whole ramp.

The knob cell makes the measurement match your pipeline exactly, which matters because probe settings under-read peak memory:

| Knob | Default | Why it matters |
|---|---|---|
| `N_SAMPLES` | from config (`num_diffusion_samples`) | largest buffer scales with samples — must equal the pipeline's |
| `PROBE_LOOPS / PROBE_STEPS` | from config | peak is flat in loops/steps after warm-up, but low settings under-read by ~15% |
| `PROBE_LENGTHS` | 100 → 2000 | ramp grid ending past the ceiling |
| `BAIT_FRACTION` | 0.5 | two synthetic chains, mimicking bait+prey |
| `SAFETY_MARGIN` | 0.10 | recommended limit = predicted ceiling × 0.9 |
| `PRIOR_BUFFER_POINTS` | one historical crash (1535 tokens, 28.95 GB) | fallback calibration if the probe never reaches its own crash |

Sections 5–9 then produce the deliverable: a power-law fit with R², a per-sample buffer coefficient (the prior crash yields exactly 12,288 B/token² = 3 samples × 4096 B — a clean integer that validates the model), ceiling predictions under both the buffer cap and the working-set budget, an optional validation fold at the recommended length, and a histogram of `configs/pairs.parquet`'s `n_tokens` column showing how many real pairs the limit would exclude. Section 9 closes the loop by printing the exact `config.local.yaml` snippet and writing `recommendation.json` — the same `max_tokens` that `nanopulldown inputs expand` uses to skip oversized pairs, as covered in [GPU Resource Guarding](24-gpu-resource-guarding) and [Configuration Reference](22-configuration-reference).

Sources: [esmfold2_memory_model.ipynb](notebooks/esmfold2_memory_model.ipynb#L3-L60), [esmfold2_memory_model.ipynb](notebooks/esmfold2_memory_model.ipynb#L120-L230), [esmfold2_memory_model.ipynb](notebooks/esmfold2_memory_model.ipynb#L231-L319), [esmfold2_memory_model.ipynb](notebooks/esmfold2_memory_model.ipynb#L320-L404)

## Case Study 4: `top_interactors.ipynb`

The lightest notebook in the set is a pure ranking view over the pipeline's scoring output. It globs every `results/<bait>__<prey>/interface_metrics.parquet`, concatenates one row per folded sample (in one executed run: 1,243 pairs), and ranks preys by a single switchable metric — `RANK_METRIC = "ipsae"`, with `ilis`, `pinc`, `pdockq2`, and `pair_iptm` listed as alternatives — then merges UniProt names from `data/pxd013906_uniprot_mapping.csv` for the top `TOP_N = 15`. Because it depends only on pandas and pyarrow (no MLX, no pyKVFinder), it is the notebook to reach for first when a run finishes, and the interactive counterpart to the static ranked tables the [Datavzrd Report Bundle](19-datavzrd-report-bundle) renders. Switching `RANK_METRIC` and re-running the two cells is the intended way to ask "does the ranking hold under a different scoring assumption?" — the metrics themselves are dissected in [min-iPAE SLiM Detection](16-min-ipae-slim-detection) and [Conformal Decoy Calibration](15-conformal-decoy-calibration).

Sources: [top_interactors.ipynb](notebooks/top_interactors.ipynb#L3-L18), [top_interactors.ipynb](notebooks/top_interactors.ipynb#L40-L58)

## Conventions for Adding Your Own Notebook

The existing seven files establish a contract worth following when you add analyses. **Pick the worker split at scale**: once your compute exceeds a few minutes or benefits from process parallelism, move it into a `notebooks/<topic>.py` worker with a parquet cache keyed by a stable `model_id`-style identifier, and have the notebook assert cache completeness before aggregating — this is exactly how `trp_pockets.py` and its consumer pair up. **Detect `ROOT` relative to the Snakefile**, not the working directory, so the notebook runs from either `notebooks/` or the repo root. **State your data contracts in the header cell**: every notebook's first markdown cell names the run directory, the parquet inputs, the synthetic-data caveats, and the owning environment, which is what makes them readable months later. **Write conclusions to `reports_<run>/<topic>/`**, never into `results_<run>/` — that directory remains exclusively the pipeline's. And when a notebook tunes a pipeline parameter, emit the artifact (like `recommendation.json`) that makes the change auditable rather than editing configs silently.

Sources: [trp_pockets.py](notebooks/trp_pockets.py#L137-L181), [fbw2_ago1_trp_pockets.ipynb](notebooks/fbw2_ago1_trp_pockets.ipynb#L48-L60), [ago1_atg8_aim_pocket_heatmap.ipynb](notebooks/ago1_atg8_aim_pocket_heatmap.ipynb#L3-L14), [esmfold2_memory_model.ipynb](notebooks/esmfold2_memory_model.ipynb#L391-L404)

## Where to Go Next

These notebooks sit at the end of the analysis chain, so the natural preceding pages are [Domain Confidence Heatmaps](20-domain-confidence-heatmaps) — the per-sample PAE heatmaps the pipeline itself renders, which several notebooks here cross-reference — and the [Datavzrd Report Bundle](19-datavzrd-report-bundle), the static twin of `top_interactors.ipynb`. If the memory notebook's ceiling surprised you, continue to [GPU Resource Guarding](24-gpu-resource-guarding) for how `max_tokens` and the `gpu=1` resource interact, or [Configuration Reference](22-configuration-reference) for the full `esmfold2:` block. To understand the ColabFold samples and ABCfold-style ensembles the Trp-pocket notebooks consume, read [ColabFold Alternative Engine](8-colabfold-alternative-engine); for the PLIP contacts and CDD annotation feeding the AIM analysis, see [PLIP Contact Analysis](10-plip-contact-analysis) and [Sequence Annotation Preprocessing](6-sequence-annotation-preprocessing).
