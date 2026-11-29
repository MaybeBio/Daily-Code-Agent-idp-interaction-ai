

FlexBind solves four residue-level problems simultaneously — intrinsically disordered region (IDR) identification and protein-, RNA-, and DNA-binding residue prediction — with a single model. This page explains how that multi-task capability is structured: what the four task branches share, what they own independently, how they are composed internally, and the exact output contract that training and inference code relies on. The shared wavelet encoder itself is covered in [Architecture Overview](5-architecture-overview) and [Complex Morlet Wavelet Transform](8-complex-morlet-wavelet-transform); here we focus on everything downstream of it.

Sources: [flexbind.py](models/flexbind.py#L8-L18)

## Multi-Task Topology: One Shared Encoder, Four Independent Decoders

FlexBind declares its task inventory as a module-level constant, `TASKS = ("disorder", "protein", "rna", "dna")`, and materializes one `TaskBranch` per task inside an `nn.ModuleDict` ([flexbind.py](models/flexbind.py#L44-L51)). The sharing boundary is deliberate and narrow: only the `MultiScaleComplexRepresentation` — the parameter-free complex-Morlet CWT plus two learnable 1×1 channel projections (d1→d2) — is common to all tasks. Each forward pass computes `(H_real, H_imag)` **once** and broadcasts these wavelet coefficient tensors to all four branches, so the expensive multi-scale transform is amortized while every learnable decision downstream is task-owned.

The branch list is not hardcoded into the architecture: because branches live in an `nn.ModuleDict` keyed by task name and `forward` iterates `self.tasks`, the set of active tasks is fully controlled by the `tasks` constructor argument (defaulting to all four). The class also preserves a backward-compatible alias `IDRModel = FlexBind` for checkpoints produced by earlier versions of the repository.

```mermaid
flowchart TB
    E["Frozen ProtT5 embeddings H (B, L, 1024)<br/>+ padding mask (B, L)"]
    SH["SHARED · MultiScaleComplexRepresentation<br/>complex-Morlet CWT → learnable 1x1 convs (1024 → 128)"]
    CO["H_real, H_imag — each (B, 128, S, L)"]
    B1["TaskBranch · disorder"]
    B2["TaskBranch · protein"]
    B3["TaskBranch · rna"]
    B4["TaskBranch · dna"]
    O1["logits (B, L)"]
    O2["logits (B, L)"]
    O3["logits (B, L)"]
    O4["logits (B, L)"]
    E --> SH
    E -.->|"raw H, per branch"| B1 & B2 & B3 & B4
    SH --> CO
    CO --> B1 & B2 & B3 & B4
    B1 --> O1
    B2 --> O2
    B3 --> O3
    B4 --> O4
```

Sources: [flexbind.py](models/flexbind.py#L8-L8), [flexbind.py](models/flexbind.py#L44-L62), [layers.py](models/layers.py#L1-L15), [flexbind.py](models/flexbind.py#L69-L71)

## Anatomy of a TaskBranch: Five Stages

Each `TaskBranch` is a five-stage pipeline, documented verbatim in the module header: **RWSA → CAA → dual-stream integration → M Mamba blocks → MLP head** ([layers.py](models/layers.py#L335-L356)). The stage order is a data-flow discipline: the first three stages distill the multi-scale complex coefficients into a single fused vector per residue at the full PLM width, and the Mamba stack then models sequential context over those fused residues before the head commits to a per-residue logit.

| # | Stage | Module | Input → Output | Task-owned parameters |
|---|-------|--------|----------------|----------------------|
| 1 | Scale attention | `ResidueWiseScaleAttention` | (B,L,1024) + coefficient streams → `c_real`, `c_imag` (B,L,128) | `W_Q` (1024×128) + per-stream `W_K`/`W_V` (4 × 128×128) |
| 2 | Complex rotation | `ComplexAxisAlignment` | (B,L,128) ×2 → `axis1`, `axis2` (B,L,128) | `a`, `b` ∈ ℝ¹²⁸ (identity-initialized) |
| 3 | Fusion | `DualStreamIntegration` | H + W_F[axis1‖axis2] → `E₀` (B,L,1024) | `W_F` (256→128), `W_O` (128→1024) |
| 4 | Sequence modeling | `MambaBlock` × `n_mamba`=3 | E₀ → E (B,L,1024), pre-norm residual | ~6.7M per block — dominates the branch budget |
| 5 | Prediction head | `LayerNorm` + MLP | E → logits (B,L) | Linear(1024→256), GELU, Dropout, Linear(256→1) |

Two structural facts deserve emphasis. First, the attention stage compresses to d2=128 only transiently: the query is projected from the **raw** ProtT5 embedding `H`, not from any intermediate, so the branch always retains a direct view of the original language-model representation. Second, stages 3–5 all operate at d1=1024 — the fused stream that the Mamba blocks consume is at full PLM width, with the residual `H + W_O(C̄)` ([layers.py](models/layers.py#L206-L217)) guaranteeing the branch degrades gracefully to the raw embedding pathway early in training. The internals of stages 1, 2, and 4 are treated in depth in [Residue-Wise Scale Attention](9-residue-wise-scale-attention), [Complex Axis Alignment & Fusion](10-complex-axis-alignment-and-fusion), and [Mamba Selective Scan Implementation](11-mamba-selective-scan-implementation).

```mermaid
flowchart LR
    H["H (B,L,1024)"] --> RWSA["1 · RWSA<br/>Q from raw H<br/>K/V from wavelet streams"]
    CO["H_real, H_imag<br/>(B,128,S,L)"] --> RWSA
    RWSA -->|"c_real, c_imag (B,L,128)"| CAA["2 · CAA<br/>multiply by (aₖ + i·bₖ)"]
    CAA -->|"axis1, axis2 (B,L,128)"| DSI["3 · DualStreamIntegration<br/>W_F[axis1 ‖ axis2] → W_O"]
    H -.->|"residual add"| DSI
    DSI -->|"E₀ (B,L,1024)"| MB["4 · MambaBlock ×3<br/>E_m = E_m₋₁ + Mixer(LN(E_m₋₁))"]
    MB -->|"E (B,L,1024)"| HEAD["5 · LayerNorm → MLP<br/>1024 → 256 → 1"]
    HEAD --> OUT["logits (B, L)"]
```

Sources: [layers.py](models/layers.py#L335-L356), [layers.py](models/layers.py#L358-L367), [layers.py](models/layers.py#L142-L179), [layers.py](models/layers.py#L319-L329)

## The Output Contract: Dict-of-Logits and the Sigmoid Boundary

`FlexBind.forward` returns `Dict[str, torch.Tensor]` mapping each task name to per-residue logits of shape `(B, L)` — **not** probabilities. The sigmoid boundary is placed outside the model by design: the docstring states probabilities are `Sigmoid(logits)`, computed by the separate `@torch.no_grad() predict_proba` method ([flexbind.py](models/flexbind.py#L18-L66)), while the `TaskBranch` head comment notes "sigmoid applied outside" right where logits are produced ([layers.py](models/layers.py#L358-L367)). Training code exploits this consistently — the asymmetric focal loss is computed from logits via `logsigmoid` for numerical stability, never from pre-squashed probabilities.

The same forward also exposes an analysis hook: `return_attention=True` makes every branch return its RWSA scale-attention maps alongside logits, yielding parallel dicts `out` and `att`. Under the hood, the training loop stacks the four label channels as `(B, L, 4)` and, per task, builds `valid = M & (Y[:, :, j] > -50)` — a sentinel value of −50 marks residues with no ground-truth label for that task — so a branch only receives gradient from residues that are padded-out and genuinely labelled ([train.py](scripts/train.py#L68-L73)).

> [!TIP]
> The sharing boundary sits exactly at the wavelet coefficients: the CWT has zero learnable parameters and runs once per batch for all tasks, while every learnable consumer of those coefficients — including the attention K/V projections — is duplicated per task. Editing the `tasks` tuple therefore removes a branch without disturbing the shared encoder or the other three branches.

Sources: [flexbind.py](models/flexbind.py#L53-L66), [layers.py](models/layers.py#L358-L367), [losses.py](models/losses.py#L10-L24), [train.py](scripts/train.py#L68-L73)

## Configuration Surface

Branch geometry is entirely driven by the `model:` section of the YAML config, which is passed verbatim to `FlexBind(**cfg["model"])` ([train.py](scripts/train.py#L94-L95)). The complete knob set relevant to task branches:

| Parameter | Default | Effect on each task branch |
|-----------|---------|---------------------------|
| `d_plm` | 1024 | Width of the fused sequence stream, Mamba blocks, and head input (must match the ProtT5 embedding dimension) |
| `d2` | 128 | Width of the transient wavelet-attention context |
| `n_mamba` | 3 | Number of residual Mamba blocks in stage 4 |
| `d_state` / `d_conv` / `expand` | 16 / 4 / 2 | Mamba mixer internals — **each branch holds its own independent copy** of these projections |
| `head_hidden` | 256 | Hidden width of the two-layer MLP head |
| `dropout` | 0.1 | Dropout between the head's hidden layer and its output projection |
| `tasks` | all four | Number of parallel `nn.ModuleDict` entries |
| `use_fused_kernel` | `true` | CUDA selective-scan kernel vs. pure-PyTorch reference — parameterization is identical either way, so checkpoints are interchangeable ([layers.py](models/layers.py#L259-L260)) |

Note that the loss-side per-task settings (`gamma_pos`/`gamma_neg` keyed by task name in the `loss:` section) are consumed by the training script, not the branch modules themselves — the branches remain loss-agnostic and emit raw logits only.

Sources: [default_config.yaml](configs/default_config.yaml#L7-L23), [train.py](scripts/train.py#L94-L100), [flexbind.py](models/flexbind.py#L21-L43)

## Design Rationale: Why Independent Parameterization?

The central design decision is **hard sharing of the encoder with fully independent decoders**, rather than a shared decoder conditioned on task embeddings. The codebase's own header comment makes the intent explicit: "TaskBranch ×4 … independently parameterised" ([layers.py](models/layers.py#L1-L15)). The practical consequences:

| Concern | Independent branches (chosen) | Shared decoder + task tokens (alternative) |
|---------|-------------------------------|-------------------------------------------|
| Gradient interference | Each task's loss updates only its own branch — no cross-task coupling through decoder weights | All tasks write into shared weights each step |
| Decoder capacity | ~4× decoder parameters, each specialized to one label type | 1× shared capacity |
| Per-task label availability | Sentinel-masked valid set handles datasets that annotate only some tasks, with no architectural change | Same masking needed, plus shared weights see uneven task gradients |
| Wavelet cost amortization | Yes — CWT computed once, shared | Yes |
| Task addition/removal | Edit `tasks` tuple; encoder untouched | Requires retraining the shared decoder |

This isolation also synergizes with the uncertainty-based weighting of the four per-task losses: each branch contributes an independent scalar loss that the learned precision weights combine ([losses.py](models/losses.py#L27-L47)), and because branches share no decoder weights, a task with weaker labels cannot drag the others' decoders toward its noise. The model additionally snapshots its full configuration dict into every checkpoint (`model_config: model.config`, [flexbind.py](models/flexbind.py#L38-L43), [train.py](scripts/train.py#L119-L123)), so branch geometry is recoverable at inference time without re-deriving it from the config file.

> [!TIP]
> The per-task gradient isolation is what makes the −50 sentinel trick robust: with independent branches, "this dataset has no DNA labels" degrades to "the dna branch receives no gradient," while the disorder/protein/rna branches train normally in the same run — one architecture serves datasets with heterogeneous task coverage.

Sources: [layers.py](models/layers.py#L1-L15), [layers.py](models/layers.py#L44-L51), [losses.py](models/losses.py#L27-L47), [flexbind.py](models/flexbind.py#L38-L43), [train.py](scripts/train.py#L68-L73), [train.py](scripts/train.py#L119-L123)

## Where to Go Next

The branch pipeline hands off to the training objective and the remaining building blocks: how the four per-task losses are shaped by [Asymmetric Focal Loss](14-asymmetric-focal-loss) and combined by [Uncertainty-Based Task Weighting](15-uncertainty-based-task-weighting); the padding guarantees the branches inherit end-to-end are formalized in [Padding-Aware Masking Strategy](12-padding-aware-masking-strategy); and stage-level mechanics are elaborated in [Residue-Wise Scale Attention](9-residue-wise-scale-attention), [Complex Axis Alignment & Fusion](10-complex-axis-alignment-and-fusion), and [Mamba Selective Scan Implementation](11-mamba-selective-scan-implementation). For the top-level data flow through the shared encoder, return to [Architecture Overview](5-architecture-overview).