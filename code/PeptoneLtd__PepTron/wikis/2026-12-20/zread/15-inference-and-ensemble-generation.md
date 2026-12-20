

PepTron's inference pipeline transforms a trained flow-matching model into a **structural ensemble generator** — producing multiple plausible 3D conformations for a given protein sequence through iterative denoising from a harmonic prior. The pipeline encompasses distributed model loading, chunked OOM-safe sampling, streaming PDB output, and post-hoc trajectory compression with physical plausibility filtering. This page dissects the three stages: **inference orchestration**, **flow-matching sampling**, and **ensemble compression**.

Sources: [infer.py](/peptron/infer.py#L1-L341), [run_peptron_infer.sh](/run_peptron_infer.sh#L1-L82)

## Inference Pipeline Overview

The end-to-end inference pipeline proceeds through three distinct stages, orchestrated by the shell launcher and the Python inference module:

```mermaid
flowchart TD
    A["CSV Input<br/>(sequences)"] --> B["infer_model()<br/>Distributed Trainer Setup"]
    B --> C["peptron_predict_step()<br/>Chunked Sampling Loop"]
    C --> D["FlowSteps.linear_interpolation()<br/>Iterative Denoising"]
    D --> E["StreamingPredictionWriter<br/>PDB Output per Sample"]
    E --> F["compress_ensemble.py<br/>PDB → XTC + Topology"]
    F --> G["filter_unphysical_traj()<br/>Physical Plausibility Check"]
    G --> H["Final Ensemble<br/>topology.pdb + trajectory.xtc"]

    style A fill:#e8f4e8,stroke:#2d7d2d
    style D fill:#ffe8e8,stroke:#c44040
    style H fill:#e8e8ff,stroke:#4040c4
```

The shell script `run_peptron_infer.sh` encodes this full lifecycle: it first invokes `python -m peptron.infer` with configurable parameters, then iterates over each result subdirectory to call `python -m peptron.compress_ensemble --filter-unphysical`, converting per-sample PDB files into a compressed XTC trajectory while discarding unphysical frames.

Sources: [run_peptron_infer.sh](/run_peptron_infer.sh#L64-L81)

## Inference Orchestration

### Entry Point and Configuration

The inference entry point is `peptron.infer:main`, which loads the `peptron_o_inference` config preset and overrides several runtime settings to prepare the model for prediction mode. Critically, inference disables recycling (`max_recycling_iters = 0`), templates (`use_templates = False`), and configures gradient checkpointing and chunking for memory efficiency:

| Override | Value | Rationale |
|---|---|---|
| `config.mode` | `"predict"` | Switches to prediction pathway |
| `max_recycling_iters` | `0` | No iterative refinement during inference |
| `use_templates` | `False` | Templates not used in flow-matching inference |
| `blocks_per_ckpt` | `1` | Aggressive gradient checkpointing for memory |
| `chunk_size` | `None` | No attention chunking at inference |
| `offload_inference` | `False` | Keep activations on GPU |

The `main()` function also serializes the full inference configuration to `params.json` in the results directory, ensuring reproducibility of every ensemble run.

Sources: [infer.py](/peptron/infer.py#L288-L338), [config.py](/peptron/model/config.py#L228-L232)

### Distributed Inference Setup

The `infer_model()` function constructs a PyTorch Lightning inference environment using NVIDIA's Megatron strategy. The global batch size is inferred from the parallelism configuration via `infer_global_batch_size()`, which computes `micro_batch_size × num_nodes × devices`. The strategy object uses Megatron's custom DDP implementation with `find_unused_parameters=True` to accommodate the flow-matching model's conditional computation paths:

```python
strategy = nl.MegatronStrategy(
    tensor_model_parallel_size=tensor_model_parallel_size,
    pipeline_model_parallel_size=pipeline_model_parallel_size,
    ddp="megatron",
    find_unused_parameters=True,
)
```

Precision defaults to **bf16-mixed** via `MegatronMixedPrecision`, enabling TF32 matmul and cuDNN for throughput while maintaining numerical stability in the flow ODE integration.

Sources: [infer.py](/peptron/infer.py#L72-L157)

### Model and Data Initialization

The model is constructed through `get_esmfoldconfig()`, which loads the checkpoint and configures the ESMFold architecture. The flow-matching engine is initialized as a singleton via `flow.init_flow_steps(cfg=esmfold_config, generator_seed=137)`, and the forward step is bound to `flow.peptron_forward_step`. The predict dataset is a `CSVDataset` loaded from the input CSV, wrapped in an `ESMFoldDataModule` with configurable `micro_batch_size` and `num_workers`.

A critical step is the **runtime monkey-patching** of the Lightning module's `predict_step` method. The default predict step is replaced with a custom `peptron_predict_step` that implements chunked, memory-safe ensemble generation:

```python
module.predict_step = MethodType(peptron_predict_step, module)
module._predict_cfg = { **predict_cfg, "samples": samples }
```

Sources: [infer.py](/peptron/infer.py#L159-L285)

## Flow-Matching Sampling

### Inference Schedule Construction

The inference time schedule is constructed from two user-facing parameters: **`steps`** (number of ODE integration steps) and **`tmax`** (the starting time of integration). When `tmax = 1.0`, the schedule spans the full range from pure noise to clean structure using `np.linspace(1.0, 0, steps + 1)`. When `0 < tmax < 1.0`, a partial denoising is performed — the schedule begins at `t=1.0` (the data distribution), then jumps to `tmax` and linearly decrements to zero. This allows **warm-starting** from a partially noisy state:

| `tmax` Value | Schedule Behavior |
|---|---|
| `1.0` | Full denoising: `linspace(1.0, 0, steps+1)` |
| `0 < tmax < 1.0` | Partial: `[1.0] + linspace(tmax, 0, steps+1)` |
| `≤ 0` | **Error** — invalid |

Sources: [infer.py](/peptron/infer.py#L190-L196)

### Chunked Ensemble Generation

The `peptron_predict_step` method generates `samples` conformations in **memory-safe chunks** to prevent OOM on long sequences. Each chunk repeats the input batch `n` times via `_repeat_item()` (which interleaves tensors along dimension 0), then invokes `flow._FLOW_STEPS.linear_interpolation()` to produce `n` independent structure samples:

```mermaid
flowchart LR
    B["Input Batch"] --> R["_repeat_item(batch, n)"]
    R --> L["linear_interpolation()&lt;br/&gt;n independent samples"]
    C["tensor_tree_map -> CPU"] --> S["torch.save() to temp file"]
    S --> E["torch.cuda.empty_cache()"]

    style L fill:#ffe8e8,stroke:#c44040
    style E fill:#e8f4e8,stroke:#2d7d2d
```

Each chunk is immediately offloaded to a temporary `.pt` file tagged with the **global rank** and a **unique UUID** per prediction call, then GPU cache is explicitly freed. The method returns a dictionary of `{temp_files, prediction_uuid}` that the `StreamingPredictionWriter` callback uses to merge chunks into final PDB output.

Sources: [infer.py](/peptron/infer.py#L209-L264)

### Linear Interpolation (ODE Solver)

The core sampling algorithm is `FlowSteps.linear_interpolation()`, which implements the **Euler integration** of the flow-matching ODE from `t=1` (harmonic prior) to `t=0` (data distribution). The algorithm proceeds as follows:

1. **Prior sampling**: A `HarmonicPrior` is instantiated for the sequence length `N`, and `batch_size` noise samples are drawn from the Gaussian harmonic distribution
2. **Schedule iteration**: For each consecutive pair `(t, s)` in the schedule, the model predicts structure given the current noised state
3. **Self-conditioning**: If `self_cond=True`, the output from the previous step is fed as `prev_outputs` to the model, enabling the structure prediction to refine based on its own prior estimate
4. **Noise update**: After each step, the noised coordinates are updated via the linear interpolation formula: `noisy = (s/t) * noisy + (1 - s/t) * pseudo_beta`, effectively transporting the noise along the flow path
5. **Distance features**: Pairwise distances of the updated noisy coordinates are recomputed and injected into the batch as `noised_pseudo_beta_dists` for the next model forward pass

The `no_diffusion` flag bypasses the entire ODE integration and performs a single model forward pass — useful for **deterministic single-structure prediction**. The `noisy_first` flag initializes the batch with prior noise distances at `t=1` before the first model call.

Sources: [flow.py](/peptron/model/flow.py#L206-L265)

### Harmonic Prior Sampling at Inference

The `HarmonicPrior` class precomputes the eigendecomposition of the chain's stiffness matrix **J** (a tridiagonal Laplacian with spring constant `a = 3/3.8²`), yielding eigenvalues **D** and eigenvectors **P**. Sampling draws Gaussian noise `z ~ N(0, I)` in the eigenbasis, scales by `√(D⁻¹)` (filtering out the zero-mode corresponding to translation), and rotates back via `P @ z`. This produces samples from the **harmonic distribution** — a Gaussian over backbone coordinates that respects chain connectivity:

```python
class HarmonicPrior:
    def __init__(self, N=256, a=3/(3.8**2)):
        J = torch.zeros(N, N)
        for i, j in zip(np.arange(N-1), np.arange(1, N)):
            J[i,i] += a; J[j,j] += a; J[i,j] = J[j,i] = -a
        D, P = torch.linalg.eigh(J)
        D_inv = 1/D; D_inv[0] = 0  # remove translation mode
        self.P, self.D_inv = P, D_inv
```

The prior is aligned to the data via `rmsdalign()` before ODE integration begins, ensuring the noise sample is rotationally consistent with the target structure.

Sources: [flow.py](/peptron/model/flow.py#L42-L69), [flow.py](/peptron/model/flow.py#L220-L224)

## Streaming Output and Ensemble Writing

### StreamingPredictionWriter

The `StreamingPredictionWriter` callback (extending Lightning's `BasePredictionWriter`) processes the chunked prediction results at `write_interval="batch"`. On `write_on_batch_end`, it:

1. **Identifies chunks** by matching the `prediction_uuid` and global rank against temporary file patterns: `_tmp_rank{rank}_predictid_{uuid}_part*.pt`
2. **Streams PDB output**: For each chunk, the `interpolations` key is expanded via `expand_tensors_in_list()` into individual per-sample dictionaries, each converted to PDB format via `protein.get_prot_pdb()` and `protein.prots_to_pdb()`
3. **Organizes by sequence**: Each sample is written to a subdirectory named after the protein, with filenames encoding rank, batch index, and sample index: `predictions_rank_{rank}_batch_{batch_idx}_{sample_idx}.pdb`
4. **Cleans up**: Temporary `.pt` files are deleted after processing, preventing disk accumulation

This streaming approach ensures that **no more than one chunk's worth of structures resides in memory at any time**, regardless of the total number of samples requested.

Sources: [callbacks.py](/peptron/utils/callbacks.py#L13-L77)

## Ensemble Compression and Physical Filtering

### PDB-to-XTC Conversion

After inference produces a directory of individual PDB files per sequence, `compress_ensemble.py` converts them into the standard molecular dynamics trajectory format (XTC + topology PDB). The `pdb_dir_to_xtc()` function:

1. Creates a `MDAnalysis.Universe` from the first PDB to extract topology
2. Writes `topology.pdb` containing the atomic structure template
3. Streams each PDB frame into a single `trajectory.xtc` file using `MDAnalysis.Writer`, optionally filtering unphysical frames
4. Removes individual PDB files after successful inclusion in the trajectory

This compression typically reduces disk usage by **10–50×** compared to individual PDB files, while producing a format compatible with standard MD analysis tools (MDTraj, MDAnalysis, PyEMMA, VMD).

Sources: [compress_ensemble.py](/peptron/compress_ensemble.py#L12-L50)

### Physical Plausibility Filtering

The `filter_unphysical_traj()` function applies three geometric sanity checks to each sampled conformation, discarding structures that violate basic physical constraints:

| Criterion | Threshold | Rationale |
|---|---|---|
| **CA–CA sequential distance** | < 4.5 Å | Adjacent Cα atoms must be within peptide bond geometry |
| **C–N sequential distance** | < 2.0 Å | Peptide bond length between consecutive residues |
| **Inter-residue atomic clash** | > 1.0 Å | No two atoms from different residues should overlap |

Each check produces a boolean mask over trajectory frames; the final mask is the logical AND of all three. When `strict=True`, an assertion ensures at least one frame survives filtering. The function operates on `mdtraj.Trajectory` objects and returns a sliced trajectory containing only physical frames.

Sources: [filter_unphysical_traj.py](/peptron/utils/filter_unphysical_traj.py#L82-L106)

## Inference Configuration Reference

All inference parameters are nested under `config.inference` in the configuration dictionary. The following table summarizes each parameter with its default value and effect:

| Parameter | Default | Description |
|---|---|---|
| `chains_path` | `"/data/input"` | Path to input CSV with sequences |
| `checkpoint_path` | `""` | Path to trained PepTron checkpoint |
| `results_path` | `""` | Output directory for PDB ensembles |
| `msa_dir` | `""` | Directory containing MSA alignments |
| `as_protein` | `False` | Return `Protein` objects instead of dicts |
| `no_diffusion` | `False` | Skip ODE integration (single forward pass) |
| `self_cond` | `False` | Enable self-conditioning across ODE steps |
| `noisy_first` | `False` | Initialize with prior noise at t=1 |
| `samples` | `100` | Number of ensemble conformations to generate |
| `tmax` | `1.0` | Starting time for ODE integration |
| `steps` | `10` | Number of Euler integration steps |
| `precision` | `"bf16-mixed"` | Numerical precision mode |
| `num_gpus` | `1` | Number of GPUs per node |
| `num_nodes` | `1` | Number of distributed nodes |
| `micro_batch_size` | `2` | Per-device batch size |
| `max_batch_size` | `10` | Maximum samples per chunk (OOM control) |
| `num_workers` | `16` | DataLoader worker processes |
| `tensor_model_parallel_size` | `1` | Megatron tensor parallelism degree |
| `pipeline_model_parallel_size` | `1` | Megatron pipeline parallelism degree |
| `prediction_interval` | `"epoch"` | Writer callback interval (`"epoch"` or `"batch"`) |
| `use_cuequivariance` | `True` | Enable cuEquivariance for attention/multiply ops |

> [!TIP]
> The `max_batch_size` parameter is the primary control for GPU memory consumption during ensemble generation. It determines how many samples are generated simultaneously in each chunk. For long sequences (>300 residues), reduce `max_batch_size` to 1–2 and increase `steps` for higher-quality samples at the cost of wall time.

Sources: [config.py](/peptron/model/config.py#L822-L847)

## Running Inference

The shell launcher `run_peptron_infer.sh` provides a self-contained interface to the full inference + compression pipeline. It accepts three required/optional flags:

```bash
./run_pepton_infer.sh \
    --input sequences.csv \
    --checkpoint /path/to/peptron-checkpoint \
    --results results/ \
    --filter-unphysical
```

The script sets several environment variables for NCCL stability (`NCCL_TIMEOUT=3600`, `TORCH_NCCL_ENABLE_MONITORING=0`) and passes inference parameters through absl config flags. The default configuration generates **10 samples** with **10 ODE steps** at `tmax=1.0` on a single GPU. After inference completes, the script iterates over all protein subdirectories and compresses each ensemble into XTC format with physical filtering enabled.

> [!TIP]
> When scaling to multi-GPU inference, ensure `micro_batch_size` divides evenly into `num_gpus`, and set `max_batch_size` as a multiple of `num_gpus`. The launcher script's header comment documents this constraint: `max_batch_size = k × num_gpus` where `k` is a positive integer ≤ N (dataset size).

Sources: [run_peptron_infer.sh](/run_peptron_infer.sh#L1-L82)

## Architecture of the Predict Step

The predict step architecture illustrates how PepTron replaces the standard Lightning predict loop with a flow-matching-aware sampling loop:

```mermaid
sequenceDiagram
    participant Trainer
    participant PredictStep
    participant FlowSteps
    participant Model
    participant Writer

    Trainer->>PredictStep: batch (single sequence)
    PredictStep->>PredictStep: _repeat_item(batch, n) per chunk
    loop Each chunk
        PredictStep->>FlowSteps: linear_interpolation(repeated_batch)
        FlowSteps->>FlowSteps: HarmonicPrior.sample()
        loop Each (t, s) in schedule
            FlowSteps->>Model: forward(batch, prev_outputs)
            Model-->>FlowSteps: structure_output
            FlowSteps->>FlowSteps: "Update noisy coords: (s/t)·noisy + (1-s/t)·pred"
            FlowSteps->>FlowSteps: Compute pairwise distances
        end
        FlowSteps-->>PredictStep: "{interpolations: final_output}"
        PredictStep->>PredictStep: Offload to CPU, save temp .pt
        PredictStep->>PredictStep: torch.cuda.empty_cache()
    end
    PredictStep-->>Trainer: "{temp_files, prediction_uuid}"
    Trainer->>Writer: write_on_batch_end(prediction)
    loop Each temp file
        Writer->>Writer: Expand tensors → PDB per sample
        Writer->>Writer: Write PDB, delete temp file
    end
```

Sources: [infer.py](/peptron/infer.py#L209-L264), [flow.py](/peptron/model/flow.py#L206-L265), [callbacks.py](/peptron/utils/callbacks.py#L31-L77)

## Next Steps

- For the mathematical foundations of the flow-matching ODE solved during inference, see [Continuous Flow Matching](5-continuous-flow-matching)
- For details on the harmonic prior distribution that seeds the sampling process, see [Harmonic Prior Sampling](6-harmonic-prior-sampling)
- For the self-conditioning mechanism that refines samples across ODE steps, see [Self-Conditioning and Inference Schedule](7-self-conditioning-and-inference-schedule)
- For the full configuration schema including all inference parameters, see [Configuration Reference](16-configuration-reference)