

Raw diffusion samples from ESMFold2 or ColabFold are not physical structures: raw models routinely start near 10¹² kJ/mol (median, up to 10¹⁹), and their confidence scores describe geometry that no force field would accept. This page documents how NanoPulldown closes that gap in two stages: **Stage 2c** rescores the raw samples' PAE-derived interface confidence (`compute_metrics`), and **Stage 2d** relaxes every sample with OpenMM (`minimize_cif`) and re-scores the relaxed bait–prey interfaces with pyDock (`pydock_energy`). Everything here sits between the folding engine and the downstream contact analysis, and everything runs as a `nanopulldown` CLI command wrapped by a Snakemake rule.

## Pipeline Position: from Raw Folds to Physics

The stage chain below shows the two rescoring layers branching off the common `raw/sample_<i>.cif.gz` artifacts, and how their outputs re-converge in the results table.

```mermaid
flowchart TD
    A["raw/sample_i.cif.gz<br/>fold.parquet (raw diffusion samples)"] --> B["compute_metrics — Stage 2c<br/>interface_metrics.parquet<br/>(lis / clis / ilis, pinc, ipsae, pdockq, pdockq2, pair_iptm)"]
    A --> C["minimize_cif — Stage 2d<br/>OpenMM L-BFGS on amber14 + GBSA"]
    C -->|"first energy = inf/NaN"| D["cg2all rebuild<br/>CA trace → all-atom, CA fixed"]
    D --> C2["re-minimize rebuilt model"]
    C -->|"probe passes"| E["minimized/sample_i.pdb.gz<br/>+ sample_i_energy.parquet"]
    C2 --> E
    E --> F["pydock_energy — Stage 2d<br/>pydock_energy.parquet"]
    E --> G["run_plip — next stage<br/>(contact analysis)"]
    B --> H["table results<br/>z-score combination<br/>(Rodriguez-Lumbreras 2026, Eq. 1)"]
    F --> H
```

The `run_esmfold2` / ColabFold chunk rules declare *all* N samples as outputs precisely so that `minimize_cif`'s per-sample input can wire back to them, with `fold.parquet` written last as the completion marker ([Snakefile](Snakefile#L754-L757)). Both engines converge on the same gzipped CIF format, so minimization and rescoring are engine-agnostic ([Snakefile](Snakefile#L60-L67)). The per-pair post-folding work is grouped in `pair_post` so related jobs schedule together ([Snakefile](Snakefile#L1053-L1054)).

Sources: [Snakefile](Snakefile#L54-L67), [Snakefile](Snakefile#L754-L757), [src/nanopulldown/structure/minimize.py](src/nanopulldown/structure/minimize.py#L216-L220)

## Stage 2c — Confidence-Based Interface Rescoring (`compute_metrics`)

Before any physics, every raw sample is scored with PAE-based interface metrics in `nanopulldown.structure.metrics` (explicitly labelled Stage 2c). The module computes the **Local Interaction Score** family — `lis`, `clis`, and their geometric mean `ilis` — directly from ESMFold2/ColabFold's PAE plus Cβ contacts, the **Pinc** probabilistic contact score, and **ipSAE v4 / pDockQ / pDockQ2** via a vendored reference `ipsae.py` invoked as an unmodified subprocess. It also carries `pair_iptm`, the fold engine's own per-chain-pair ipTM read straight from `fold.parquet`, AlphaPulldown-style ([metrics.py](src/nanopulldown/structure/metrics.py#L1-L31)).

The rule consumes only `raw/fold.parquet` (no GPU), selects the enabled metric set from the run config's `metrics:` block (enabled list, PAE cutoff, Cβ contact cutoff, chain-pair scope), and emits one row per (sample, chain_i, chain_j) into `interface_metrics.parquet` ([Snakefile](Snakefile#L1053-L1078)). Each score column's parquet metadata cites its publication through `nanopulldown.core.metric_refs` ([metrics.py](src/nanopulldown/structure/metrics.py#L32-L53)). If the vendored `ipsae.py` call fails for a sample, those columns are left NaN with a diagnostic `note` rather than crashing the stage ([metrics.py](src/nanopulldown/structure/metrics.py#L116-L160)).

| Column | Meaning | Source path |
|---|---|---|
| `lis` / `clis` / `ilis` | Local Interaction Score family; `ilis = sqrt(lis·clis)`, 0–1 | Pure-Python PAE + Cβ contacts |
| `pinc` | Mean PAE-derived contact probability within 12 Å, 0–1 | Vendored Pinc port |
| `ipsae` / `pdockq` / `pdockq2` | ipSAE v4 + pDockQ(+2), 0–1 | Vendored `ipsae.py` (subprocess, AF3 mode) |
| `pair_iptm` | Fold engine's per-chain-pair ipTM, 0–1 | `fold.parquet` |

Sources: [src/nanopulldown/structure/metrics.py](src/nanopulldown/structure/metrics.py#L1-L53), [Snakefile](Snakefile#L1053-L1078)

## Stage 2d — The OpenMM Minimization Engine

`nanopulldown.structure.minimize` replaces the legacy ChimeraX `minimize_cif.py` with a plain OpenMM script: no ChimeraX, no antechamber/GAFF — protein–protein complexes need only a standard protein force field. The assembly pipeline is **PDBFixer** (load the gzipped CIF, add missing residues/atoms, protonate at pH 7) → **ForceField** from `minimize.forcefield` (default stack: amber14-all + implicit-solvent GBSA) → a short **probe minimization** to screen for divergence → a longer minimization to convergence → outputs ([minimize.py](src/nanopulldown/structure/minimize.py#L1-L24)).

Each sample produces two artifacts: `minimized/sample_<i>.pdb.gz` (written by `PDBFile.writeFile` into a gzip stream) and `sample_<i>_energy.parquet`, an energy trace with one point per `minimize.trace_interval` iterations — cumulative L-BFGS steps in `step`, full implicit-solvent potential energy in `energy_kJ_mol` — carrying self-describing metadata for the report plots ([minimize.py](src/nanopulldown/structure/minimize.py#L28-L46), [minimize.py](src/nanopulldown/structure/minimize.py#L300-L317)). The driver is idempotent: an existing output short-circuits the rule ([minimize.py](src/nanopulldown/structure/minimize.py#L178-L180)).

Every knob the engine reads comes from the run config's `minimize:` block:

| Config key | Role in code |
|---|---|
| `forcefield` | ForceField XML list for the full GBSA system |
| `platform_preference` | Ordered OpenMM platform list; first that *starts* wins |
| `trace_interval` | L-BFGS chunk size and trace granularity (default 50) |
| `max_steps` | Hard iteration cap for the main minimization |
| `probe_steps` | Iteration at which the divergence probe is evaluated |
| `max_abs_energy` | Per-chunk guard: NaN or \|E\| above this aborts |
| `divergence_factor` | Probe guard: E must not blow up relative to \|E₀\| |
| `convergence_delta` | Early stop when a chunk moves the energy less than this |
| `max_minutes` | Wall-clock budget (pre-relaxation included) |
| `pre_relax` | Vacuum/cutoff pre-pass: `{enabled, forcefield, cutoff_nm, max_steps}` |
| `cg2all_fallback` | NaN-start rescue: `{enabled, model, device, timeout_s}` |

Sources: [src/nanopulldown/structure/minimize.py](src/nanopulldown/structure/minimize.py#L1-L46), [src/nanopulldown/structure/minimize.py](src/nanopulldown/structure/minimize.py#L200-L215)

## Divergence Guards, Budgets, and the Pre-Relaxation Trick

Minimization is wrapped in **three layered guards**, mirroring the legacy ChimeraX probe-then-continue design: a per-chunk check (NaN or |E| > `max_abs_energy`), a one-shot **probe** at `probe_steps` (energy exploding past `divergence_factor` × |E₀| from a negative start), and a wall-clock budget — after which the sane, already-relaxed structure is saved and explicitly marked *not converged* rather than discarded ([minimize.py](src/nanopulldown/structure/minimize.py#L267-L299), [minimize.py](src/nanopulldown/structure/minimize.py#L209-L214)). A genuinely diverged model raises and refuses to save a garbage structure ([minimize.py](src/nanopulldown/structure/minimize.py#L285-L289)).

The performance-critical insight is the **pre-relaxation pass** (`minimize.pre_relax.enabled`). Raw models start at ~10¹² kJ/mol; with forces that large OpenMM evaluates them in double precision on a single CPU thread, and with the full GB system's `NoCutoff` nonbonded term that is O(N²) per evaluation — hours for a 45k-atom complex. The pre-pass instead builds a vacuum system with a 1 nm cutoff (cheap on any platform) and pulls the overlaps apart before the full system ever runs ([minimize.py](src/nanopulldown/structure/minimize.py#L216-L228)). During the pre-pass, all particle **charges are zeroed**: vacuum Coulomb on overlapping atoms would let opposite charges collapse onto each other (~−3×10⁷ kJ/mol, then NaN in the GB pass); Lennard-Jones and bonded terms alone push overlaps apart safely ([minimize.py](src/nanopulldown/structure/minimize.py#L229-L241)).

> [!TIP]
> The minimizer runs in `trace_interval`-sized chunks with a fresh energy read after each — L-BFGS restarts per call, which the code notes is harmless here — because chunking is what makes the per-chunk divergence guard, convergence detection (|ΔE| < `convergence_delta`), and time-budget checkpoints possible at all ([minimize.py](src/nanopulldown/structure/minimize.py#L267-L298)).

Sources: [src/nanopulldown/structure/minimize.py](src/nanopulldown/structure/minimize.py#L209-L299)

## GPU Platform Selection Without a CPU Safety Net

Platform selection is deliberately strict: `_make_simulation` walks `minimize.platform_preference` and takes the **first platform that both exists and starts** — a platform can be listed yet fail on its first Context (e.g. OpenMM's CUDA kernels built for a newer driver: `CUDA_ERROR_UNSUPPORTED_PTX_VERSION` on IFB). There is **no implicit CPU/Reference fallback**: a CPU minimization of a clashed 45k-atom complex runs for hours with no convergence guarantee, so no GPU platform means the job fails loudly ([minimize.py](src/nanopulldown/structure/minimize.py#L81-L104), [minimize.py](src/nanopulldown/structure/minimize.py#L26-L30)).

For OpenCL the code goes further: `_opencl_gpu_platform` probes indices 0–8 on a one-particle system and only accepts a platform whose name contains NVIDIA, AMD, or Apple — CAIUS nodes also register Intel's *CPU* OpenCL, which OpenMM otherwise silently picks, crawling on 2 cores past the job's walltime. A fresh integrator is created per attempt (an integrator belongs to exactly one Context), and the chosen device name is logged ([minimize.py](src/nanopulldown/structure/minimize.py#L61-L78)). The conda environment pins `openmm>=8.1` and `pdbfixer>=1.9`, with the conda-forge OpenCL build noted as CPU-safe fallback-wise in the env definition ([envs/minimize.yaml](envs/minimize.yaml#L1-L18)).

> [!TIP]
> The Docker-style resource trick matters here: `minimize_cif` claims `docker_heavy=1` from the same pool as `run_esmfold2` and `run_plip`, so a GPU-bound minimization never overlaps a model load or PLIP container on the same host ([Snakefile](Snakefile#L1144-L1162)).

Sources: [src/nanopulldown/structure/minimize.py](src/nanopulldown/structure/minimize.py#L26-L104), [envs/minimize.yaml](envs/minimize.yaml#L1-L18)

## The cg2all Rebuild Fallback

One pathological failure mode gets a dedicated rescue: a model so clashed (atoms ~0.01 Å apart) that OpenMM's *very first* energy/force evaluation is infinite or NaN. `minimize_one` retries **only** that condition — the string "NaN" in the error, and only when `minimize.cg2all_fallback.enabled` — and nothing else ([minimize.py](src/nanopulldown/structure/minimize.py#L320-L341)).

The rescue rebuilds the model through **cg2all** (Heo & Feig): all-atom → Cα trace → all-atom with `--fix` (Cα coordinates kept) and `--standard-name` (IUPAC atom names), then drops hydrogens again so PDBFixer re-adds its own pH 7 protonation. The rebuild runs in a temp dir with a configurable timeout, and the resulting energy trace's parquet metadata carries a note that step 0 is the *rebuilt* model's energy, not the raw model's ([minimize.py](src/nanopulldown/structure/minimize.py#L140-L170), [minimize.py](src/nanopulldown/structure/minimize.py#L332-L341)). Because cg2all needs dgl ≤ 1.0 (hence torch 1.13, Python ≤ 3.10, numpy < 2), the Snakemake rule swaps in a dedicated environment *only* when the fallback is enabled — `envs/minimize.yaml`'s hash stays untouched, so runs without the fallback never re-solve their env ([Snakefile](Snakefile#L1152-L1154), [envs/minimize_cg2all.yaml](envs/minimize_cg2all.yaml#L1-L11)). The cg2all checkpoint is fetched from Zenodo into the env by `scripts/fetch_cg2all_checkpoint.sh` on a node with internet (CAIUS compute nodes have none) ([envs/minimize_cg2all.yaml](envs/minimize_cg2all.yaml#L20-L22)).

| Aspect | Plain route | cg2all fallback route |
|---|---|---|
| Trigger | Every model | First energy eval = inf/NaN only |
| Conda env | `envs/minimize.yaml` | `envs/minimize_cg2all.yaml` (rule-selected) |
| Provenance in trace | Raw model at step 0 | Rebuilt model at step 0 (noted in parquet) |
| Failure semantics | Divergence raises | Rebuild failure raises; NaN string gates the retry |

Sources: [src/nanopulldown/structure/minimize.py](src/nanopulldown/structure/minimize.py#L128-L170), [src/nanopulldown/structure/minimize.py](src/nanopulldown/structure/minimize.py#L320-L341), [envs/minimize_cg2all.yaml](envs/minimize_cg2all.yaml#L1-L44)

## pyDock Energy Rescoring of Minimized Samples

`nanopulldown.structure.pydock` is the physics layer of interface rescoring: the **pyDock binding energy** (Cheng, Blundell & Fernandez-Recio 2007) between bait chains and prey chains of *every minimized sample* of a pair, feeding the combined AF-confidence/pyDock score of Rodriguez-Lumbreras et al 2026 (Proteins 94:1827, Eq. 1). The energy terms come from **LightDock's C port** of the pyDock scoring function (`lightdock.scoring.cpydock` — AMBER94 charges/vdW, ASA-based desolvation via freesasa), called directly rather than through LightDock's model adapter. Energies are kcal/mol, **lower = more favourable**; output is one row per sample in `pydock_energy.parquet` ([pydock.py](src/nanopulldown/structure/pydock.py#L1-L34)).

| Column | Definition |
|---|---|
| `pydock_elec` | Coulomb electrostatics, distance-dependent dielectric 4r, per atom pair capped ±1 kcal/mol |
| `pydock_vdw` | Lennard-Jones vdW, per atom pair capped +1 kcal/mol (the rigid-body clash guard) |
| `pydock_desolv` | ASA-based desolvation |
| `pydock` | Default docking-weighted energy: elec + desolv + 0.1·vdw |
| `pydock_1vdw` | pyDock-1VDW: elec + desolv + 1.0·vdw — the paper's term for AF models, whose interfaces have few clashes |
| `n_interface_atoms` | Bait–prey atom pairs within 3.9 Å (LightDock's interface cutoff) |

The input *must* be the minimized PDBs, not the raw CIFs: the AMBER charges need hydrogens, which only OpenMM/PDBFixer's protonation step provides. `side_model` builds cpydock's per-molecule arrays (charges, vdW parameters, per-atom SASA from freesasa), and the hydrogen mask is passed as a **uint32 "1 = hydrogen"** array — correcting LightDock's adapter, whose int64 "1 = heavy atom" array shifts the heavy-atom contacts behind desolvation (~2% on LightDock's own 1AY7 test case) ([pydock.py](src/nanopulldown/structure/pydock.py#L85-L153)). Two further deliberate deviations: HIS protonation follows the hydrogens OpenMM placed (HID/HIE/HIP) rather than a blanket HID, Cys without HG becomes CYX (disulfide), and the AMBER94 table's missing terminal types are handled by dropping N-terminal H2/H3 and mapping OXT onto its residue's O parameters ([pydock.py](src/nanopulldown/structure/pydock.py#L30-L34), [pydock.py](src/nanopulldown/structure/pydock.py#L67-L82)).

Failure handling is per-sample: an exception records NaNs plus a `note` explaining why the energy is missing, and all columns are documented with publication references via `column_references` ([pydock.py](src/nanopulldown/structure/pydock.py#L156-L192)). pyDock lives in its own conda env because LightDock is source-only on PyPI (a C extension needs a compiler), and touching `analysis.yaml` would rebuild that env and rerun every rule using it ([envs/pydock.yaml](envs/pydock.yaml#L1-L11)).

Sources: [src/nanopulldown/structure/pydock.py](src/nanopulldown/structure/pydock.py#L1-L53), [src/nanopulldown/structure/pydock.py](src/nanopulldown/structure/pydock.py#L85-L153), [envs/pydock.yaml](envs/pydock.yaml#L1-L25)

## Snakemake Wiring and Downstream Consumers

The stage's orchestration is four rules, all thin shells around `python -m nanopulldown` commands:

| Rule | Conda env | Inputs → Outputs | Purpose |
|---|---|---|---|
| `compute_metrics` | `analysis.yaml` | `raw/fold.parquet` → `interface_metrics.parquet` | PAE-based Stage 2c rescoring |
| `minimize_cif` | `minimize[_cg2all].yaml` | `raw/sample_{sample}.cif.gz` → `minimized/sample_{sample}.pdb.gz` + `_energy.parquet` | OpenMM Stage 2d relaxation |
| `run_plip` | (docker/apptainer) | `minimized/sample_{sample}.pdb.gz` → PLIP report | Contact identification on relaxed structures |
| `pydock_energy` | (documented in header) | `minimized/sample_<i>.pdb.gz` → `pydock_energy.parquet` | pyDock bait–prey energies |

The `rule all` target makes the stage's products first-class deliverables: per-pair `interface_metrics.parquet` and `minimize_energy.svg`, run-wide `clash_test_stats.csv` / `clash_counts.csv`, `results_table.csv`, and a `minimize_failure_rate.csv` tracking how many samples the guards rejected ([Snakefile](Snakefile#L381-L404)). PLIP consumes the minimized PDBs directly and needs no re-protonation — `nanopulldown minimize`'s PDBFixer step already added missing atoms and hydrogens, unlike the legacy ChimeraX path — though the `.pdb.gz` must be decompressed first because PLIP opens files in binary mode ([Snakefile](Snakefile#L1180-L1191)).

Sources: [Snakefile](Snakefile#L78-L86), [Snakefile](Snakefile#L1144-L1162), [Snakefile](Snakefile#L1180-L1191), [Snakefile](Snakefile#L381-L404)

## Score Combination: Where the Numbers Land

The two rescoring layers merge in the results table: `pydock_energy.parquet`'s AF-confidence/pyDock energies are combined with the fold engine's confidence — **0.8·ipTM + 0.2·pTM** — into run-wide z-scores following Rodriguez-Lumbreras et al 2026, Eq. 1 ([Snakefile](Snakefile#L78-L81)). The pyDock module itself stays pure physics: it emits the four energy terms per sample and leaves all z-score normalization to `table results` (`nanopulldown.report.tables`), so the ranking layer can take z-scores across the whole run rather than per pair ([pydock.py](src/nanopulldown/structure/pydock.py#L7-L12)). Per-sample energy traces additionally feed the `minimize_energy.svg` report figure, giving a visual convergence audit per sample ([minimize.py](src/nanopulldown/structure/minimize.py#L28-L33), [Snakefile](Snakefile#L386-L388)).

**Where to go next**: the relaxed structures continue into contact-level analysis in [PLIP Contact Analysis](10-plip-contact-analysis); the confidence metrics on raw folds connect to SLiM detection in [min-iPAE SLiM Detection](16-min-ipae-slim-detection); every `minimize.*` and `metrics.*` config key is catalogued in [Configuration Reference](22-configuration-reference); the GPU/platform contention model behind `docker_heavy` is detailed in [GPU Resource Guarding](24-gpu-resource-guarding); and cluster-level platform quirks (IFB's CUDA/PTX mismatch, CAIUS's CPU OpenCL) are covered in [HPC Cluster Profiles](25-hpc-cluster-profiles).
