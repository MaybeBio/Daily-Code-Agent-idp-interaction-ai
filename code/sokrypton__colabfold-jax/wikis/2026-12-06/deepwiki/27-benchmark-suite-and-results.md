# Benchmark Suite and Results

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [dev/bench/grad_esm.sh](dev/bench/grad_esm.sh)
- [dev/bench/grad_sweep.sh](dev/bench/grad_sweep.sh)
- [dev/bench/results/a100_pallas.ipynb](dev/bench/results/a100_pallas.ipynb)
- [dev/bench/results/e2e.ipynb](dev/bench/results/e2e.ipynb)
- [dev/bench/results/e2e_output.ipynb](dev/bench/results/e2e_output.ipynb)
- [dev/bench/results/make_e2e.py](dev/bench/results/make_e2e.py)
- [dev/bench/results/native_sweep_2026-09-17.tsv](dev/bench/results/native_sweep_2026-09-17.tsv)
- [dev/bench/results/ours_vs_native.png](dev/bench/results/ours_vs_native.png)
- [dev/bench/results/plot_vs_native.py](dev/bench/results/plot_vs_native.py)
- [dev/bench/results/run_native_sweep.sh](dev/bench/results/run_native_sweep.sh)
- [dev/bench/results/t4_volta_ops.ipynb](dev/bench/results/t4_volta_ops.ipynb)
- [dev/bench/results/t4_volta_ops_output.ipynb](dev/bench/results/t4_volta_ops_output.ipynb)
- [dev/bench/sweep22.sh](dev/bench/sweep22.sh)
- [dev/live/live_frames.py](dev/live/live_frames.py)
- [dev/live/live_frames_test.py](dev/live/live_frames_test.py)
- [dev/live/live_test.py](dev/live/live_test.py)
- [dev/live/steer_test.py](dev/live/steer_test.py)
- [dev/oracles/esmfold2_native_variants.py](dev/oracles/esmfold2_native_variants.py)
- [docs/benchmarks/boltz2_vs_native.png](docs/benchmarks/boltz2_vs_native.png)
- [docs/benchmarks/nb_final.tsv](docs/benchmarks/nb_final.tsv)
- [docs/benchmarks/nr_final.tsv](docs/benchmarks/nr_final.tsv)
- [docs/benchmarks/nr_split.tsv](docs/benchmarks/nr_split.tsv)
- [docs/benchmarks/ours_vs_native_64.png](docs/benchmarks/ours_vs_native_64.png)
- [docs/benchmarks/protenix2_vs_native.png](docs/benchmarks/protenix2_vs_native.png)
- [docs/benchmarks/rf3_vs_native.png](docs/benchmarks/rf3_vs_native.png)
- [docs/benchmarks/runtime_all_A10.png](docs/benchmarks/runtime_all_A10.png)
- [docs/benchmarks/runtime_per_model.png](docs/benchmarks/runtime_per_model.png)
- [docs/benchmarks/sweep_a10.tsv](docs/benchmarks/sweep_a10.tsv)

</details>



The benchmark suite and results module (`dev/bench/`) provides the development harnesses, native sweep scripts, plot generators, end-to-end notebook conversion pipelines, and live-frame inspection frameworks used to evaluate runtime, memory consumption, and vendor parity across the 19+ structure prediction models supported in `colabfold-jax`.

---

## 1. Development and Benchmark Harness Architecture

The benchmarking infrastructure decouples test orchestration, execution, and plotting. It relies on shell scripts for environment control, Python scripts for test harness generation, and matplotlib pipelines for comparative visualization against native PyTorch/JAX upstream implementations.

The orchestration workflow is governed by `dev/bench/results/run_native_sweep.sh`, which enforces strict machine quiescence and execution locking before launching length sweeps across vendor runtimes [dev/bench/results/run_native_sweep.sh:31-63](). Concurrency protection is achieved using `flock` on an inode lock file to prevent overlapping benchmark processes from contaminating memory and execution metrics [dev/bench/results/run_native_sweep.sh:40-41]().

```mermaid
graph TD
    A["run_native_sweep.sh"] --> B["flock Lock Check"]
    B --> C["quiesce Function"]
    C --> D["Check active nvidia-smi / bench processes"]
    D --> E["Run Vendor Benchmarks (boltz2, rf3, openfold3, etc.)"]
    E --> F["Write Raw TSV Results"]
    F --> G["plot_vs_native.py"]
    G --> H["ours_vs_native.png"]

    subgraph "Sources"
        style A fill:#f9f,stroke:#333,stroke-width:2px
        style C fill:#f9f,stroke:#333,stroke-width:2px
        style E fill:#f9f,stroke:#333,stroke-width:2px
        style G fill:#f9f,stroke:#333,stroke-width:2px
    end
```
Sources: [dev/bench/results/run_native_sweep.sh:31-107](), [dev/bench/results/plot_vs_native.py:1-107]()

The `quiesce()` function inside `run_native_sweep.sh` monitors GPU activity and process counts, waiting up to 600 seconds for idle conditions before executing each sequence length step [dev/bench/results/run_native_sweep.sh:43-63](). 

Benchmark plots are compiled by `dev/bench/results/plot_vs_native.py`, which parses TSV output files, filters out failed runs or out-of-memory (OOM) exceptions, and plots steady-state runtime curves comparing JAX execution times against upstream native baselines [dev/bench/results/plot_vs_native.py:44-99]().

Sources: [dev/bench/results/run_native_sweep.sh:31-63](), [dev/bench/results/plot_vs_native.py:44-99]()

---

## 2. Native Baseline Sweeps and Comparison Framework

To establish accurate runtime comparisons, the benchmarking framework isolates forward-only execution from preprocessing overhead (such as data pipeline featurisation). Because different vendor frameworks (e.g., RosettaFold3 vs Boltz-2) bundle feature construction into their timing loops, `plot_vs_native.py` and native harnesses use explicit separation tags like `steady-minus-featurise` [dev/bench/results/plot_vs_native.py:1-16]().

Length sweeps measure performance at discrete token thresholds (e.g., 64, 128, 192, 256, 384, 512, 768 tokens) [dev/bench/results/run_native_sweep.sh:88-106](). Results are aggregated into tabular logs such as `dev/bench/results/native_sweep_2026-09-17.tsv`, recording per-model token scaling, failure modes, and kernel optimization flags [dev/bench/results/native_sweep_2026-09-17.tsv:1-48]().

```mermaid
graph LR
    subgraph "Native Harnesses"
        NB["bench_boltz.py"]
        NR["bench_rf3_native.py"]
        NO["bench_of3_native.py"]
        NC["bench_chai_native.py"]
    end
    NB --> TSV["native_sweep.tsv"]
    NR --> TSV
    NO --> TSV
    NC --> TSV
    TSV --> PLT["plot_vs_native.py"]
    PLT --> PNG["Runtime Plots"]

    subgraph "Sources"
        style NB fill:#f9f,stroke:#333,stroke-width:2px
        style NR fill:#f9f,stroke:#333,stroke-width:2px
        style NO fill:#f9f,stroke:#333,stroke-width:2px
        style NC fill:#f9f,stroke:#333,stroke-width:2px
        style PLT fill:#f9f,stroke:#333,stroke-width:2px
    end
```
Sources: [dev/bench/results/run_native_sweep.sh:88-106](), [dev/bench/results/native_sweep_2026-09-17.tsv:1-48]()

Sources: [dev/bench/results/run_native_sweep.sh:88-106](), [dev/bench/results/native_sweep_2026-09-17.tsv:1-48]()

---

## 3. End-to-End Notebook Validation (`e2e.ipynb`)

End-to-end correctness and installation procedures are continuously verified via auto-generated notebooks [dev/bench/results/make_e2e.py:1-17](). The generator script `dev/bench/results/make_e2e.py` reads the upstream user notebook (`ColabFold2_preview.ipynb`), injects headless execution parameters, and appends validation assertions [dev/bench/results/make_e2e.py:25-54]().

Execution parameters are passed via the `AF3_NB_OVERRIDES` environment variable, which serializes dictionary overrides for model selection, protein sequence input, MSA modes, diffusion sample counts, and ligand Chemical Component Dictionary (CCD) codes [dev/bench/results/e2e.ipynb:7-10]().

```mermaid
graph TD
    A["make_e2e.py"] --> B["Fetch ColabFold2_preview.ipynb"]
    B --> C["Inject OVERRIDES Dictionary"]
    C --> D["Append Validation Assertions"]
    D --> E["Write dev/bench/results/e2e.ipynb"]
    E --> F["Execute Headless via colab-cli"]
    F --> G["Verify mmCIF Output, ATOM/HETATM Counts, PTM/PLDDT"]

    subgraph "Sources"
        style A fill:#f9f,stroke:#333,stroke-width:2px
        style C fill:#f9f,stroke:#333,stroke-width:2px
        style E fill:#f9f,stroke:#333,stroke-width:2px
    end
```
Sources: [dev/bench/results/make_e2e.py:25-78](), [dev/bench/results/e2e.ipynb:7-54]()

The embedded validation block in `e2e.ipynb` verifies output structural files, checks atom counts (`ATOM` and `HETATM`), confirms ligand inclusion, and parses summary confidence JSON files for `ptm`, `iptm`, and disorder metrics [dev/bench/results/e2e.ipynb:39-53]().

Sources: [dev/bench/results/make_e2e.py:25-78](), [dev/bench/results/e2e.ipynb:39-53]()

---

## 4. Live Frameworks and Animation Callbacks

To monitor model internals during inference without slowing down the primary execution path, `colabfold-jax` includes live inspection utilities under `dev/live/` [dev/live/live_frames.py:1-9]() and `dev/live/live_test.py` [dev/live/live_test.py:1-12]().

The `dev/live/live_frames.py` module processes intermediate states returned by `ModelRunner.live_model()` callbacks, converting raw token coordinate tensors into displayable mmCIF strings, contact probability heatmaps, and recycle distance metrics [dev/live/live_frames.py:14-95]().

```mermaid
graph TD
    A["ModelRunner.live_model()"] --> B["on_frame callback hook"]
    B -->|kind == recycle| C["contact_map() & recycle_distance()"]
    B -->|kind == diffusion| D["_to_residue_layout()"]
    D --> E["frame_cif() / frame_positions()"]
    E --> F["py2Dmol / Notebook Viewer"]

    subgraph "Sources"
        style A fill:#f9f,stroke:#333,stroke-width:2px
        style B fill:#f9f,stroke:#333,stroke-width:2px
        style D fill:#f9f,stroke:#333,stroke-width:2px
    end
```
Sources: [dev/live/live_frames.py:14-140](), [dev/live/live_test.py:54-75]()

Key data conversion functions in `dev/live/live_frames.py`:
* `as_batch(batch_dict)`: Reconstructs a `Batch` structure from data dictionaries while preserving structural token gather indices for architectures like OpenDDE [dev/live/live_frames.py:14-37]().
* `frame_cif(positions, batch)`: Converts individual diffusion step coordinate tensors into valid mmCIF string representations sharing upstream atom naming conventions [dev/live/live_frames.py:63-73]().
* `recycle_distance(prev, cur)`: Computes mean absolute differences between sequential contact maps to quantify trunk convergence [dev/live/live_frames.py:85-95]().

Sources: [dev/live/live_frames.py:14-95](), [dev/live/live_test.py:54-75]()

---