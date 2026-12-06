# Performance, Kernels and Benchmarks

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [dev/bench/glu_grad.py](dev/bench/glu_grad.py)
- [dev/bench/results/l4_pallas_gate_output.ipynb](dev/bench/results/l4_pallas_gate_output.ipynb)
- [dev/oracles/pallas_bwd_check.py](dev/oracles/pallas_bwd_check.py)
- [dev/oracles/stage_budget.py](dev/oracles/stage_budget.py)
- [dev/oracles/trimul_grad_check.py](dev/oracles/trimul_grad_check.py)
- [dev/oracles/volta_bwd_check.py](dev/oracles/volta_bwd_check.py)
- [docs/benchmarks/README.md](docs/benchmarks/README.md)
- [docs/benchmarks/mem_a10.tsv](docs/benchmarks/mem_a10.tsv)
- [docs/benchmarks/memory_all_A10.png](docs/benchmarks/memory_all_A10.png)
- [docs/benchmarks/memory_vs_runtime.png](docs/benchmarks/memory_vs_runtime.png)
- [docs/benchmarks/plot_memory.py](docs/benchmarks/plot_memory.py)
- [src/alphafold3/model/components/attention.py](src/alphafold3/model/components/attention.py)
- [src/alphafold3/model/components/pallas_attn.py](src/alphafold3/model/components/pallas_attn.py)
- [src/alphafold3/model/components/platform.py](src/alphafold3/model/components/platform.py)
- [src/alphafold3/model/components/platform_cache_test.py](src/alphafold3/model/components/platform_cache_test.py)
- [src/alphafold3/model/components/volta_attn.py](src/alphafold3/model/components/volta_attn.py)

</details>



This page provides a high-level overview of the platform kernel dispatch infrastructure, hardware portability matrices, runtime profiling tools, and benchmarking suites used across the model variants in `colabfold-jax`. For low-level implementation details, custom backward passes, and detailed sweep metrics, refer to the child pages:
- [Attention Kernels and Platform Layer](#6.1)
- [Benchmark Suite and Results](#6.2)

---

## Hardware Portability and Kernel Dispatch

The execution engine adapts dynamically to the underlying accelerator by inspecting hardware capabilities (such as CUDA compute capability via `nvidia-smi` or JAX backend introspection) and selecting the optimal fused attention, LayerNorm, and gated dual projection kernels. As documented in `src/alphafold3/model/components/platform.py`, different GPU architectures require distinct kernel strategies due to shared memory constraints, FFI availability, and XLA fusion compiler rules [src/alphafold3/model/components/platform.py:1-30]().

```mermaid
graph TD
    sub5[""Code Entity Space: Platform and Kernels""]
    A[""detect_device()""] --> B[""attention_config()""]
    B --> C[""src/alphafold3/model/components/platform.py""]
    C --> D[""dot_product_attention()""]
    D --> E[""src/alphafold3/model/components/attention.py""]
    E --> F[""pallas_attn.attention()""]
    E --> G[""volta_attn.attention()""]
    F --> H[""src/alphafold3/model/components/pallas_attn.py""]
    G --> I[""src/alphafold3/model/components/volta_attn.py""]

    Sources: src/alphafold3/model/components/platform.py:51-116, src/alphafold3/model/components/attention.py:68-115, src/alphafold3/model/components/volta_attn.py:135-164, src/alphafold3/model/components/pallas_attn.py:100-130
```

For instance, datacenter GPUs like A100 and H100 employ Triton kernels, whereas Ada Lovelace and consumer Ampere cards leverage cuDNN fused attention or custom Pallas routines to work around shared memory limits [src/alphafold3/model/components/platform.py:14-29](). Pre-Ampere architectures (V100, T4) fall back to optimized legacy Volta FFI libraries (`colabfold-legacy-kernels`) [src/alphafold3/model/components/volta_attn.py:1-42]().

For details on platform routing, dispatch logic, custom VJPs, and kernel gates, see [Attention Kernels and Platform Layer](#6.1).

Sources: `src/alphafold3/model/components/platform.py:1-30`, `src/alphafold3/model/components/platform.py:51-116`, `src/alphafold3/model/components/attention.py:68-115`, `src/alphafold3/model/components/volta_attn.py:1-42`, `src/alphafold3/model/components/pallas_attn.py:100-130`

---

## Benchmarking Infrastructure and Stage Profiling

Evaluating runtime efficiency and memory footprints across multiple model architectures (such as AlphaFold 3, Boltz-2, Protenix-2, and RoseTTAFold3) is handled by the benchmarking suite in `docs/benchmarks/` and stage-budget oracles under `dev/oracles/` [docs/benchmarks/README.md:1-15](). 

```mermaid
graph TD
    sub6[""Code Entity Space: Benchmarking & Profiling""]
    J[""make_plots.py & plot_memory.py""] --> K[""docs/benchmarks/sweep_a10.tsv""]
    K --> L[""docs/benchmarks/README.md""]
    M[""stage_budget.py""] --> N[""af3_model.Model""]
    N --> O[""dev/oracles/fold_check.py""]
    P[""glu_grad.py""] --> Q[""modules.TriangleMultiplication""]

    Sources: docs/benchmarks/README.md:1-51, dev/oracles/stage_budget.py:38-79, dev/bench/glu_grad.py:63-83
```

Stage-by-stage profiling (`dev/oracles/stage_budget.py`) isolates embedding, trunk recycles, diffusion conditioning, denoising steps, and scoring heads to ensure performance bottlenecks are accurately identified rather than masked by aggregate execution times [dev/oracles/stage_budget.py:1-27](). Furthermore, kernel comparisons (`dev/bench/glu_grad.py`) evaluate trade-offs between Pallas, tokamax, and plain XLA implementations for operations like gated linear units (GLUs) under forward and backward passes [dev/bench/glu_grad.py:1-35]().

For comprehensive runtime sweeps, memory vs. runtime trade-offs, peak device memory statistics, and reproduction instructions, see [Benchmark Suite and Results](#6.2).

Sources: `docs/benchmarks/README.md:1-51`, `dev/oracles/stage_budget.py:1-27`, `dev/bench/glu_grad.py:1-35`

---