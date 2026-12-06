# Attention Kernels and Platform Layer

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [dev/bench/glu_grad.py](dev/bench/glu_grad.py)
- [dev/bench/results/l4_pallas_gate_output.ipynb](dev/bench/results/l4_pallas_gate_output.ipynb)
- [dev/oracles/kernel_sites.py](dev/oracles/kernel_sites.py)
- [dev/oracles/pallas_bwd_check.py](dev/oracles/pallas_bwd_check.py)
- [dev/oracles/stage_budget.py](dev/oracles/stage_budget.py)
- [dev/oracles/trimul_grad_check.py](dev/oracles/trimul_grad_check.py)
- [dev/oracles/volta_bwd_check.py](dev/oracles/volta_bwd_check.py)
- [dev/oracles/volta_ops_check.py](dev/oracles/volta_ops_check.py)
- [src/alphafold3/model/components/attention.py](src/alphafold3/model/components/attention.py)
- [src/alphafold3/model/components/haiku_modules.py](src/alphafold3/model/components/haiku_modules.py)
- [src/alphafold3/model/components/mapping.py](src/alphafold3/model/components/mapping.py)
- [src/alphafold3/model/components/pallas_attn.py](src/alphafold3/model/components/pallas_attn.py)
- [src/alphafold3/model/components/platform.py](src/alphafold3/model/components/platform.py)
- [src/alphafold3/model/components/platform_cache_test.py](src/alphafold3/model/components/platform_cache_test.py)
- [src/alphafold3/model/components/utils.py](src/alphafold3/model/components/utils.py)
- [src/alphafold3/model/components/volta_attn.py](src/alphafold3/model/components/volta_attn.py)

</details>



## Purpose and Scope

The platform layer (`platform.py`) and attention component architecture manage hardware abstraction, device capability detection, dynamic kernel dispatch, and precision policies for `colabfold-jax`. Because AlphaFold 3-style graphs execute across diverse hardware accelerators—ranging from consumer-grade Ada/Ampere GPUs to datacenter H100s, TPUs, and CPUs—this subsystem ensures vendor parity, optimal throughput, and numerical stability [src/alphafold3/model/components/platform.py:1-30]().

This page details:
* Device detection and hardware capability grading (`detect_device`, `is_datacenter_gpu`) [src/alphafold3/model/components/platform.py:51-104]().
* Attention backend selection matrices (Triton, Pallas, Volta, cuDNN, and XLA) [src/alphafold3/model/components/platform.py:105-151](), [src/alphafold3/model/components/attention.py:1-19](), [src/alphafold3/model/components/pallas_attn.py:1-33](), [src/alphafold3/model/components/volta_attn.py:1-42]().
* Extended Haiku modules (`haiku_modules.py`), precision management, and custom LayerNorm implementations [src/alphafold3/model/components/haiku_modules.py:50-142]().
* Sharded mapping and chunking utilities (`mapping.py`) balancing memory constraints against vmap throughput [src/alphafold3/model/components/mapping.py:64-133]().
* Gradient gating, custom VJPs, and kernel verification oracles [dev/oracles/trimul_grad_check.py:1-21](), [dev/bench/glu_grad.py:1-41]().

---

## Platform Detection and Kernel Dispatch Policy

The platform layer automatically inspects the execution environment to establish the optimal attention backend and compile-time XLA flags [src/alphafold3/model/components/platform.py:1-50](). 

### Hardware Portability Matrix

The runtime configuration resolves hardware capabilities (`compute_capability`) to pick specialized kernels:

| Device | Compute Capability | Default Attention Kernel | Extra XLA Flags / Policies |
| :--- | :--- | :--- | :--- |
| **CPU** | `-` | `xla` | Prefer `nojit` to skip compilation [src/alphafold3/model/components/platform.py:16]() |
| **V100, T4** (Pre-Ampere) | `< 8.0` | `volta` (or `xla` if forward-only/no backward) | Disable custom kernel fusion rewriter [src/alphafold3/model/components/platform.py:17]() |
| **A100** (Datacenter) | `== 8.0` | `triton` | Disable Triton GEMM [src/alphafold3/model/components/platform.py:18]() |
| **L4, RTX 30/40** (Ada / Consumer Ampere) | `8.6`, `8.9` | `cudnn` (or `pallas`) | Disable Triton GEMM [src/alphafold3/model/components/platform.py:19]() |
| **H100+** (Datacenter) | `>= 9.0` | `triton` | Disable Triton GEMM [src/alphafold3/model/components/platform.py:20]() |
| **TPU** (v5e/v6e) | `-` | `xla` | Keep JIT enabled (eager mode is ~14.3x slower) [src/alphafold3/model/components/platform.py:67-132]() |

### Key Functions and Control Flow

* `detect_device() -> tuple[str, float | None]`: Queries JAX's active backend first. If unavailable, falls back to `nvidia-smi` query or checks environment markers (`COLAB_TPU_ADDR`, `/dev/accel*`) to distinguish TPUs from CPUs [src/alphafold3/model/components/platform.py:51-91]().
* `is_datacenter_gpu(cap: float | None) -> bool`: Identifies A100 (`8.0`) and H100+ (`>= 9.0`), explicitly excluding consumer Ada/Ampere cards (`8.6`, `8.9`) due to strict shared memory limitations that cause Triton kernel launches to fail [src/alphafold3/model/components/platform.py:94-104]().
* `attention_config(device, cap, differentiable) -> dict`: Returns the selected attention backend string (`'xla'`, `'triton'`, `'cudnn'`, `'pallas'`, `'volta'`), required `xla_flags`, and execution toggles (`nojit`) [src/alphafold3/model/components/platform.py:105-151]().

```mermaid
graph TD
    A[Start detect_device] --> B{JAX Imported?}
    B -- Yes --> C[Check jax.default_backend]
    C -->|tpu| D[Return tpu, None]
    C -->|gpu| E[Extract min compute_capability]
    B -- No --> F[Run nvidia-smi query-gpu]
    F -->|Success| E
    F -- Failure --> G{Check /dev/accel or TPU env}
    G -- Yes --> D
    G -- No --> H[Return cpu, None]
    E --> I[attention_config dispatch]
    I --> J{Device Type}
    J -->|tpu| K[Return XLA + jit=True]
    J -->|cpu| L[Return XLA + nojit=True]
    J -->|gpu| M{Compute Capability}
    M -->|< 8.0| N[Select Volta / XLA]
    M -->|== 8.0 or >= 9.0| O[Select Triton]
    M -->|8.6, 8.9 Ada| P[Select cuDNN / Pallas]
```
Sources: [src/alphafold3/model/components/platform.py:51-151]()

---

## Attention Kernels: Triton, Pallas, Volta, and cuDNN Backends

The model routes attention operations through `dot_product_attention` in `attention.py`, dispatching to specialized kernel implementations depending on the active backend [src/alphafold3/model/components/attention.py:68-115]().

### Backend Implementation Modules

1. **CuDNN FlashAttention & Odd-Length Guard (`attention.py`)**
   * cuDNN FlashAttention with additive bias rejects odd query/key sequence lengths under backprop, raising `vjp not implemented` errors [src/alphafold3/model/components/attention.py:1-9]().
   * The wrapper dynamically pads odd sequence axes to even dimensions, applies a large negative bias (`_NEG = 1e8`) to masked key columns, runs the kernel, and slices the output back [src/alphafold3/model/components/attention.py:10-18, 131-147]().
   * Dynamically patches `tokamax` to support Ada / consumer Ampere GPUs (`_enable_tokamax_on_ada`) when requested [src/alphafold3/model/components/attention.py:31-66]().

2. **Pallas Kernels (`pallas_attn.py`)**
   * Integrates Milot Mirdita's `colabfold-kernels` package, providing Pallas/Triton flash attention with non-batched bias and custom VJPs (`tri_flash_bwd`) [src/alphafold3/model/components/pallas_attn.py:1-33]().
   * Implements shared memory validation (`_gdp_fits`) for gated dual-projection GLU layers to prevent `RESOURCE_EXHAUSTED` crashes on resource-constrained GPUs [src/alphafold3/model/components/pallas_attn.py:135-156]().

3. **Volta / Turing Fused Kernels (`volta_attn.py`)**
   * Interfaces with `colabfold-legacy-kernels` to supply sm_70 and sm_75 fused attention (`VoltaMma`, `VoltaWmma`) and backward passes (`VoltaMmaBwd`, `VoltaWmmaBwd`) [src/alphafold3/model/components/volta_attn.py:1-42]().
   * Enables gradient backpropagation through attention biases (`dBias`) on older architectures like T4 and V100 GPUs [src/alphafold3/model/components/volta_attn.py:24-39]().

```mermaid
graph TD
    A[dot_product_attention q, k, v] --> B{implementation argument}
    B -->|triton| C[tokamax.dot_product_attention]
    B -->|pallas| D[pallas_attn.attention]
    B -->|volta| E[volta_attn.attention]
    B -->|cudnn| F{Check dtype & odd length}
    F -->|fp32 or odd len| G[Pad to even + large neg bias]
    G --> H[Run cuDNN FlashAttention]
    F -->|Even fp16/bf16| H
    C --> I[Return Output Tensor]
    D --> I
    E --> I
    H --> I
```
Sources: [src/alphafold3/model/components/attention.py:68-147](), [src/alphafold3/model/components/pallas_attn.py:1-130](), [src/alphafold3/model/components/volta_attn.py:1-164]()

---

## Haiku Modules and Precision Management

Extensions to Haiku modules in `haiku_modules.py` and numerical utilities in `utils.py` support mixed-precision training and inference [src/alphafold3/model/components/haiku_modules.py:20-60](), [src/alphafold3/model/components/utils.py:20-56]().

### Key Classes and Functions

* `LayerNorm (hk.LayerNorm)`: Extends Haiku's LayerNorm with an `upcast` option that casts 16-bit (`bfloat16`/`float16`) inputs to `float32` during normalization for numerical stability, casting outputs back afterward [src/alphafold3/model/components/haiku_modules.py:50-60, 99-141](). When `kernel='volta'` is specified and shapes align, it dispatches directly to Milot Mirdita's fused Volta LayerNorm [src/alphafold3/model/components/haiku_modules.py:124-135]().
* `utils.compute_dtype(global_config, sampler)`: Determines computation precision (`jnp.float32`, `jnp.bfloat16`, or `jnp.float16`) based on `global_config.bfloat16` and `half_dtype` settings [src/alphafold3/model/components/utils.py:46-56]().
* `utils.bfloat16_context()`: A context manager utilizing `hk.custom_getter` to ensure half-precision parameters are cast correctly [src/alphafold3/model/components/utils.py:58-70]().
* `utils.mask_mean` and `utils.mask_bias`: Compute masked reductions and safely handle floating-point limits under half-precision arithmetic [src/alphafold3/model/components/utils.py:72-117]().

```mermaid
graph TD
    A[Input Tensor x dtype=bf16/f16] --> B{LayerNorm.upcast enabled?}
    B -- Yes --> C[Cast x to float32]
    B -- No --> D[Keep x dtype]
    C --> E{kernel == volta and shape matches?}
    D --> E
    E -- Yes --> F[Invoke volta_attn.layer_norm]
    E -- No --> G[Invoke hk.LayerNorm base implementation]
    F --> H{Upcast enabled?}
    G --> H
    H -- Yes --> I[Cast output back to input dtype]
    H -- No --> J[Return output]
    I --> J
```
Sources: [src/alphafold3/model/components/haiku_modules.py:50-141](), [src/alphafold3/model/components/utils.py:46-70]()

---

## Mapping and Chunking Utilities

To process large sequence dimensions and MSA depths without exceeding accelerator memory, `mapping.py` implements sharded mapping utilities [src/alphafold3/model/components/mapping.py:20-94]().

### Sharded Execution Architecture

* `sharded_map`: Acts as a sharded equivalent to `hk.vmap`. During model parameter initialization (`hk.running_init()`), it delegates to standard `hk.vmap` to ensure independence from shard sizing [src/alphafold3/model/components/mapping.py:64-90](). During execution, it routes through `sharded_apply` [src/alphafold3/model/components/mapping.py:91-94]().
* `sharded_apply(fun, shard_size, in_axes, out_axes)`: Evaluates `fun` across sliced input batches of fixed `shard_size`, dynamically allocating and updating output slices via `jax.lax.dynamic_update_slice_in_dim` [src/alphafold3/model/components/mapping.py:106-197](). This provides a smooth trade-off between memory footprint (plain map) and parallel throughput (vmap) [src/alphafold3/model/components/mapping.py:113-118]().

```mermaid
graph TD
    A[sharded_apply call with args] --> B[Expand in_axes using _expand_axes]
    B --> C[Determine total axis size in_size]
    C --> D[Calculate num_extra_shards & last_shard_size]
    D --> E[Evaluate output shape via hk.eval_shape]
    E --> F[Loop over shards of shard_size]
    F --> G[Extract slice via jax.lax.dynamic_slice_in_dim]
    G --> H[Apply fun to input slice]
    H --> I[Assemble full output tensor via dynamic_update_slice_in_dim]
    I --> J[Return assembled pytree]
```
Sources: [src/alphafold3/model/components/mapping.py:106-197]()

---

## Kernel Gates, VJPs, and Oracles

Because fused operations (`ffi_call` and `pallas_call`) are not automatically differentiable by JAX, custom vector-Jacobian products (`custom_vjp`) wrap Pallas and Volta kernels [src/alphafold3/model/components/pallas_attn.py:27-33](), [dev/oracles/trimul_grad_check.py:1-14]().

### Verification and Benchmark Harnesses

* **Gradient and VJP Checkers (`trimul_grad_check.py`, `volta_bwd_check.py`)**: Verify that fused LayerNorm, gated dual projection (GDP), and attention backward passes (`dQ`, `dK`, `dV`, `dBias`) match float32 XLA reference computations within strict tolerances (`TOL = 2e-2` or `5e-3`) [dev/oracles/trimul_grad_check.py:42-49](), [dev/oracles/volta_bwd_check.py:44-46]().
* **GLU Gradient Benchmark (`glu_grad.py`)**: Profiles execution time and memory tradeoffs between `tokamax`, `pallas`, and pure XLA implementations for TriangleMultiplication GLU layers [dev/bench/glu_grad.py:1-41]().
* **Stage Budget Profiler (`stage_budget.py`)**: Isolates wall-clock time across execution phases (embedding, trunk passes, diffusion conditioning, denoise steps, and confidence scoring) to diagnose performance bottlenecks [dev/oracles/stage_budget.py:1-27]().

Sources: [dev/oracles/trimul_grad_check.py:1-158](), [dev/bench/glu_grad.py:1-41](), [dev/oracles/stage_budget.py:1-139]()

---