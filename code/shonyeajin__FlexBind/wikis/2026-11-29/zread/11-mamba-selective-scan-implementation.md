

This page documents the selective state-space (Mamba) machinery inside FlexBind — `selective_scan_reference`, `MambaMixer`, and `MambaBlock` — which constitutes the temporal backbone of every task branch. It covers the SSM recurrence and its discretization, the exact data flow through the mixer's projections, the dual execution path (fused CUDA kernel vs. pure-PyTorch fallback), the chunked gradient-checkpointing strategy that bounds memory, and the padding-aware state masking that makes variable-length protein sequences safe for a causal scan. All content is scoped to the scan itself; the surrounding branch pipeline is treated in [Task Branch Design](13-task-branch-design) and the masking conventions shared across the whole model in [Padding-Aware Masking Strategy](12-padding-aware-masking-strategy).

Sources: [layers.py](models/layers.py#L1-L15), [layers.py](models/layers.py#L220-L329)

## Placement in the FlexBind Pipeline

Each of the four task branches (IDR / protein / RNA / DNA) instantiates its own **independently parameterized stack of `M = n_mamba = 3` `MambaBlock`s**, applied to the fused residue embedding `E` rather than the compressed wavelet representation. This is a deliberate dimensionality choice: the dual-stream integration projects back to the full ProtT5 width (`d1 = d_plm = 1024`), and the Mamba blocks operate at that width along the sequence (residue) axis. The stack is the only component in the branch that models long-range sequential dependencies with linear complexity — everything upstream ([Residue-Wise Scale Attention](9-residue-wise-scale-attention), [Complex Axis Alignment & Fusion](10-complex-axis-alignment-and-fusion)) is position-local or per-residue.

Sources: [layers.py](models/layers.py#L335-L349), [flexbind.py](models/flexbind.py#L46-L51), [layers.py](models/layers.py#L358-L364)

```mermaid
flowchart TB
    H["ProtT5 embedding H — (B, L, 1024), frozen"] --> RWSA["ResidueWiseScaleAttention"]
    CWT[("CWT Re/Im streams — (B, 128, S, L)")] --> RWSA
    RWSA --> CAA["ComplexAxisAlignment"]
    CAA --> DSI["DualStreamIntegration — E0 = H + W_O * C_bar, (B, L, 1024)"]
    DSI --> M1["MambaBlock 1 — pre-norm residual, padding-aware scan"]
    M1 --> M2["MambaBlock 2"]
    M2 --> M3["MambaBlock 3"]
    M3 --> HEAD["LayerNorm → MLP head → per-residue logit"]
```

Sources: [layers.py](models/layers.py#L358-L367), [flexbind.py](models/flexbind.py#L14-L18)

## The Selective Scan Recurrence

FlexBind adopts the discrete-time selective SSM from Gu & Dao (2024). For each residue position `t`, channel `d`, and state dimension `n ∈ {1..N}`, the hidden state evolves as:

```
h_t = exp(Δ_t · A) ⊙ h_{t-1}  +  Δ_t · B_t ⊗ u_t
y_t = C_t · h_t  +  D ⊙ u_t
```

The `_selective_scan_chunk` function is the verbatim sequential reference of this recurrence. With `u, delta ∈ (B, T, D)`, `A ∈ (D, N)`, `Bm, Cm ∈ (B, T, N)`, and incoming state `h ∈ (B, D, N)`, each step computes `dt = delta[:, t].unsqueeze(-1)`, updates `h = exp(dt * A) * h + dt * Bm[:, t].unsqueeze(1) * u[:, t].unsqueeze(-1)`, and emits the readout `einsum("bdn,bn->bd", h, Cm[:, t])`. The final `+ u * D` skip connection appears outside the chunk loop in `selective_scan_reference`, applied once over the full sequence.

The word *selective* refers to `Δ_t, B_t, C_t` being **functions of the input** (produced by the `x_proj`/`dt_proj` projections below), which lets the model gate information flow per residue — crucial for proteins, where a state must persist across unrelated domains but reset at boundaries.

Sources: [layers.py](models/layers.py#L223-L231), [layers.py](models/layers.py#L234-L248)

## Anatomy of `MambaMixer`

`MambaMixer` implements the canonical Mamba block parameterization. The input `x ∈ (B, L, d_model)` flows through six learned operators before the scan, in this exact order:

1. **`in_proj`** — a bias-free `Linear(d_model, 2·d_inner)` whose output is split into the scan input `u` and the output gate `z`, each `(B, L, d_inner)`. Padded positions of `u` are zeroed (`u = u * m`) *before* the convolution so no padding content can leak in.
2. **`conv1d`** — a depthwise causal convolution (`groups = d_inner`, `kernel_size = d_conv = 4`, `padding = d_conv - 1`) whose symmetric padding output is trimmed with `[..., :L]`, leaving only left context; followed by SiLU and re-masking (`u = F.silu(u) * m`).
3. **`x_proj`** — a bias-free `Linear(d_inner, dt_rank + 2·d_state)` producing the low-rank Δ seed (rank `R = ceil(d_model/16)` = 64 at `d_model = 1024`), plus `Bm` and `Cm`, each `(B, L, 16)`.
4. **`dt_proj`** — `Linear(dt_rank, d_inner)`, softplus-activated, then multiplied by the mask so `Δ = 0` at padded positions.
5. **Scan** — either the fused kernel or the reference implementation (next sections), with `A = -exp(A_log)` cast to `float32`.
6. **Gate & project** — `y = y · SiLU(z)`, then `out_proj: Linear(d_inner, d_model)` and a final `· m` that zeroes outputs at padded positions.

Sources: [layers.py](models/layers.py#L291-L316), [layers.py](models/layers.py#L263-L289)

```mermaid
flowchart TB
    X["x (B, L, d_model=1024)"] --> INP["in_proj → split → u, z each (B, L, 2048)"]
    INP -->|"u · m (zero at padding)"| CONV["causal depthwise Conv1d k=4 → trim [:, :L] → SiLU · m"]
    CONV --> XPROJ["x_proj → dt-rank 64, Bm, Cm (B, L, 16)"]
    XPROJ --> DTP["dt_proj → softplus → Δ · m (Δ = 0 at padding)"]
    CONV --> SCAN{"use_fused_kernel ∧ HAS_MAMBA_SSM ∧ x.is_cuda"}
    XPROJ --> SCAN
    SCAN -->|"true"| FUSED["fused selective_scan_fn (CUDA)"]
    SCAN -->|"false"| REF["selective_scan_reference (chunked, checkpointed)"]
    FUSED --> GATE["y · SiLU(z)"]
    REF --> GATE
    GATE --> OUT["out_proj (2048 → 1024) · m"]
```

For the default configuration (`d_model=1024, expand=2, d_state=16, dt_rank=64`), the per-mixer parameter budget is dominated by the two expansion projections:

| Operator | Shape mapping | Parameters (default config) | Role |
|---|---|---|---|
| `in_proj` | 1024 → 4096 (bias-free) | 4.19 M | produce scan input `u` and gate `z` |
| `conv1d` (depthwise) | 2048 ch, k=4 | 10.2 K | local causal context mixing |
| `x_proj` | 2048 → 96 (bias-free) | 0.20 M | low-rank Δ seed + `B` + `C` |
| `dt_proj` | 64 → 2048 (bias) | 0.13 M | per-channel step size Δ |
| `A_log` | (2048, 16) | 32.8 K | log-magnitude of decay matrix A |
| `D` | (2048,) | 2.0 K | skip/residual inside the scan |
| `out_proj` | 2048 → 1024 (bias-free) | 2.10 M | output projection |

Sources: [layers.py](models/layers.py#L263-L289), [configs/default_config.yaml](configs/default_config.yaml#L13-L19)

## Dual Execution Paths: Fused Kernel vs. Pure-PyTorch Reference

The scan has two interchangeable implementations, selected at runtime by the guard `if self.use_fused_kernel and HAS_MAMBA_SSM and x.is_cuda`. All three conditions matter: the config flag, the import success flag, and the tensor device. The fused path calls `selective_scan_fn` from the official `mamba_ssm` package — imported inside a `try/except` at module load, so a missing installation degrades silently to the reference path (`HAS_MAMBA_SSM = False`) rather than crashing.

A critical design invariant: **the two paths share an identical parameterization**. The wrapper applies softplus to Δ itself and performs the `SiLU(z)` gating itself, so the fused call passes `z=None, delta_bias=None, delta_softplus=False` — the kernel receives already-discretized Δ and returns a raw scan output. Consequently, **checkpoints trained under one path load and evaluate correctly under the other**, which the class docstring states explicitly and the training script makes observable via the `fused Mamba kernel: …` log line at startup.

> [!TIP]
> Because softplus is applied in `MambaMixer.forward` rather than inside the fused kernel (note `delta_softplus=False` in the kernel call), Δ passes through the mask multiplication *before* any nonlinearity mismatch could occur. This is the single decision that makes the fused and reference paths bit-compatible at the parameterization level.

| Aspect | Fused path | Reference path |
|---|---|---|
| Entry point | `mamba_ssm...selective_scan_fn` | `selective_scan_reference` (pure PyTorch) |
| Activation condition | flag ∧ `HAS_MAMBA_SSM` ∧ CUDA tensor | always available fallback |
| Dependency | optional `mamba-ssm==2.2.4` (commented, "recommended for speed" in environment) | none |
| Memory | kernel-internal recomputation | activations checkpointed every 64 steps |
| Δ handling | receives post-softplus Δ (`delta_softplus=False`) | receives post-softplus Δ directly |
| Checkpoint compatibility | identical | identical |
| Observability | `fused Mamba kernel: True/False` logged per seed | same log line shows `False` |

Sources: [layers.py](models/layers.py#L24-L29), [layers.py](models/layers.py#L251-L261), [layers.py](models/layers.py#L306-L313), [environment.yaml](environment.yaml#L161-L163), [scripts/train.py](scripts/train.py#L102-L104)

## Memory-Bounded Reference Scan via Chunked Gradient Checkpointing

A naive sequential scan in PyTorch stores every intermediate `h ∈ (B, D, N)` across `L` steps, producing `O(B·L·D·N)` activation memory — prohibitive for full-length proteins at `D = 2048`. `selective_scan_reference` avoids this by processing the sequence in **chunks of `chunk_size = 64` positions** and wrapping each chunk in `torch.utils.checkpoint(..., use_reentrant=False)` whenever gradients are enabled and input requires grad. Only the chunk inputs `(u, Δ, B, C, h_in)` are retained; the per-step states are recomputed on the backward pass. The carried state `h ∈ (B, D, N)` crosses chunk boundaries as a checkpoint input, preserving exact recurrence semantics. Under inference (`torch.no_grad()`) or frozen inputs, the same function runs without checkpointing overhead.

Sources: [layers.py](models/layers.py#L234-L248)

```mermaid
flowchart LR
    S0["h_0 = zeros(B, D, N)"] --> C1["chunk 1: steps 1–64\ncheckpoint (store inputs, recompute states on backward)"]
    C1 -->|"h carried forward"| C2["chunk 2: steps 65–128\ncheckpoint boundary"]
    C2 -->|"h carried forward"| C3["…repeat every 64 steps…"]
    C3 --> SKIP["y = concat(chunks) + u · D"]
```

Sources: [layers.py](models/layers.py#L234-L248), [layers.py](models/layers.py#L223-L231)

## Padding-Aware State Masking: The Δ = 0 Trick

Recurrent scans cannot simply ignore padded positions the way attention can with additive masks — a padded token would corrupt the state for every subsequent valid residue. `MambaMixer` solves this at three points, as its docstring enumerates: inputs at padded positions are **zeroed before the causal convolution**; the step size is **forced to Δ = 0 at padded positions** (`delta = F.softplus(self.dt_proj(dt)) * m`); and **outputs at padded positions are zeroed** (`self.out_proj(y) * m`).

The Δ = 0 choice is mathematically exact rather than approximate. Substituting into the recurrence: `exp(0·A) = 1` and `Δ·B·u = 0`, so `h_t = h_{t-1}` — the state is *frozen*, not decayed or reset. This matters because the other inputs are already inert at padded steps: `u` is zeroed pre-conv and post-SiLU, and since `x_proj` is bias-free, `Bm = Cm = 0` there automatically. Δ is the one path that would otherwise carry garbage — `softplus(dt_proj(0) + bias)` is strictly positive because the bias is initialized to the inverse-softplus of a nonzero target. The multiplicative mask on Δ closes that leak, and the same masked Δ is passed to both execution paths, so masking behavior is kernel-independent.

> [!TIP]
> Notice why an additive `-inf` mask (the attention-style approach) would fail here: there is no softmax over time in an SSM. The Δ-multiplication exploits the discretized dynamics themselves — the state transition `exp(Δ·A)` becomes the identity at exactly Δ = 0, making padded steps no-ops within the standard recurrence.

Sources: [layers.py](models/layers.py#L251-L261), [layers.py](models/layers.py#L291-L316), [layers.py](models/layers.py#L303)

## Initialization: Official-Mamba Semantics Preserved

`MambaMixer.__init__` reproduces the standard Mamba initialization exactly, which keeps the block compatible with pretrained-mamba intuition and stable from step zero:

- **Δ seed projection** (`dt_proj.weight`): uniform in `±dt_rank^{-1/2}`.
- **Δ bias**: a target step size is sampled log-uniformly in `[dt_min, dt_max] = [1e-3, 1e-1]`, clamped at `dt_init_floor = 1e-4`, and the bias is set to the **inverse softplus** `dt + log(-expm1(-dt))`. After the forward softplus, the effective Δ therefore starts in the intended range — this is what guarantees Δ > 0 pre-mask (see previous section).
- **A**: stored as `A_log` with `A = -arange(1, d_state+1)` tiled over all `d_inner` channels; the runtime `A = -exp(A_log)` keeps A negative (contracting dynamics, i.e., guaranteed decay). Diagonal structure: `A ∈ (D, N)` with identical rows.
- **D**: initialized to ones (full skip connection at start).

Sources: [layers.py](models/layers.py#L280-L289), [layers.py](models/layers.py#L263-L271)

## `MambaBlock`: Pre-Norm Residual Wrapper

`MambaBlock` wraps the mixer in the standard pre-norm residual pattern: `out = x + Mixer(LayerNorm(x), mask)`, followed by a final multiplicative re-application of the mask (`out * _mask_like(mask, x).unsqueeze(-1)`). The re-masking at the block boundary is defensive: even if numerical drift or the scan's readout (`C_t·h` with nonzero state and `C = 0`-adjacent values) produces tiny nonzeros at padded positions, they are clipped to exactly zero before entering the next block or the head. The `**mixer_kwargs` pass-through lets `TaskBranch` configure the scan (`d_state`, `d_conv`, `expand`, `use_fused_kernel`) without the wrapper knowing about them.

Sources: [layers.py](models/layers.py#L319-L329), [layers.py](models/layers.py#L345-L349)

## Configuration Reference

All scan hyperparameters flow from `configs/default_config.yaml` → `FlexBind.__init__` → `TaskBranch` → `MambaBlock` → `MambaMixer`, so every branch in the model shares one scan configuration:

| Config key | Constructor argument | Default | Effect on the scan |
|---|---|---|---|
| `n_mamba` | `n_mamba` | 3 | number of stacked `MambaBlock`s per task branch |
| `d_state` | `d_state` | 16 | SSM state size N (per-channel hidden state width) |
| `d_conv` | `d_conv` | 4 | causal depthwise conv width preceding the scan |
| `expand` | `expand` | 2 | `d_inner = expand × d_model` (2048 at default) |
| `use_fused_kernel` | `use_fused_kernel` | `true` | request fused CUDA scan when importable + on GPU |
| — (derived) | `dt_rank` | `ceil(d_model/16)` = 64 | rank of the Δ seed projection |
| — (derived) | `dt_min` / `dt_max` / `dt_init_floor` | 1e-3 / 1e-1 / 1e-4 | initialization range of the effective step size |

The full model context (four branches × three blocks each, instantiated with these values) is documented in [Configuration Reference](7-configuration-reference); how `FlexBind(**cfg["model"])` consumes this dict during training is shown in the [Training Pipeline & Early Stopping](16-training-pipeline-and-early-stopping) page.

Sources: [configs/default_config.yaml](configs/default_config.yaml#L7-L19), [flexbind.py](models/flexbind.py#L21-L51), [layers.py](models/layers.py#L338-L349), [scripts/train.py](scripts/train.py#L94)

## Summary of Design Guarantees

Three invariants define this implementation and are worth verifying in any downstream modification. **First**, padding never perturbs valid states: zeroed inputs + Δ = 0 + zeroed outputs make padded steps exact identity operations in the recurrence, independent of sequence length or batch composition. **Second**, execution path transparency: fused and reference scans accept and produce identical tensors under identical parameters, so `use_fused_kernel` is a pure performance switch — safe to flip between training and inference. **Third**, bounded memory without semantic change: the 64-step checkpointing granularity in the reference scan trades recomputation for memory while preserving the exact recurrence, since the carried state `h` crosses every checkpoint boundary as data.

Sources: [layers.py](models/layers.py#L251-L261), [layers.py](models/layers.py#L234-L248)

## Where to Go Next

The scan sits between the complex-fusion stage and the prediction head; to see how its outputs are consumed, continue to [Task Branch Design](13-task-branch-design), and for the masking conventions it relies on (shared with the wavelet and attention stages), read [Padding-Aware Masking Strategy](12-padding-aware-masking-strategy). For the upstream components that produce the input `E₀`, see [Residue-Wise Scale Attention](9-residue-wise-scale-attention) and [Complex Axis Alignment & Fusion](10-complex-axis-alignment-and-fusion); for the whole-model framing, return to [Architecture Overview](5-architecture-overview).