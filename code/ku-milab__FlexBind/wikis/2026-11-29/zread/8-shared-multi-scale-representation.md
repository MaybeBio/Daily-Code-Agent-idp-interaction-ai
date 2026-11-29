

This page documents the **shared stage** of FlexBind — the `MultiScaleComplexRepresentation` module that converts frozen ProtT5 residue embeddings into a multi-scale complex tensor consumed jointly by all four task branches. It sits immediately downstream of the complex Morlet wavelet transform (covered in detail in [Complex Morlet Wavelet Transform](7-complex-morlet-wavelet-transform)) and immediately upstream of the per-task branches (starting with [Residue-Wise Scale Attention](9-residue-wise-scale-attention)). The emphasis here is on the *multi-scale tensor construction* and the *sharing semantics* that let one parameterized stage serve the IDR, protein-, RNA-, and DNA-binding tasks simultaneously.

Sources: [layers.py](models/layers.py#L1-L15), [flexbind.py](models/flexbind.py#L11-L19)

## Position in the Architecture

FlexBind follows a strict **shared-vs-task-specific decomposition**. The module docstring states the contract explicitly: a single `MultiScaleComplexRepresentation` instance ("shared across tasks") performs the complex-Morlet CWT, splits the result into Re/Im streams, and projects them with learnable 1×1 convolutions from `d1` to `d2` — while the four `TaskBranch` modules are *independently parameterised*. In `FlexBind.__init__`, this is realized as exactly one `self.shared` object and a `nn.ModuleDict` of four branches keyed by task name:

```mermaid
flowchart TB
    H["Frozen ProtT5 embeddings<br/>H: (B, L, d1=1024) + mask (B, L)"]

    subgraph SHARED["MultiScaleComplexRepresentation — one instance, shared by ALL tasks"]
        direction LR
        CWT["MorletCWT (fixed, non-learnable)<br/>scales s in {1,3,4,5,8,16,32}"]
        CR["conv_real<br/>1x1 Conv1d d1 to d2"]
        CI["conv_imag<br/>1x1 Conv1d d1 to d2"]
        CWT -->|Re coefficients| CR
        CWT -->|Im coefficients| CI
    end

    HR["H_real: (B, d2, S, L)"]
    HI["H_imag: (B, d2, S, L)"]
    H --> CWT
    CR --> HR
    CI --> HI

    HR --> B1
    HI --> B1
    HR --> B2
    HI --> B2
    HR --> B3
    HI --> B3
    HR --> B4
    HI --> B4

    B1["TaskBranch: disorder<br/>(own parameters)"]
    B2["TaskBranch: protein<br/>(own parameters)"]
    B3["TaskBranch: rna<br/>(own parameters)"]
    B4["TaskBranch: dna<br/>(own parameters)"]
```

The forward pass makes the sharing unambiguous: `H_real, H_imag = self.shared(emb, mask)` executes **once** per batch, and the resulting pair is then handed to every branch in a loop. Consequences worth internalizing: (1) the wavelet analysis and the `d1→d2` projection cost is paid once per forward, not four times; (2) gradients from all four task losses flow back through this single stage, so the shared projection learns a representation that is simultaneously useful for disorder and for all three binding tasks; (3) checkpoint compatibility depends on the shared stage's configuration being identical between training and inference.

Sources: [layers.py](models/layers.py#L1-L15), [flexbind.py](models/flexbind.py#L45-L51), [flexbind.py](models/flexbind.py#L53-L62)

At the class level, the interaction is a fan-out: `FlexBind` owns the shared stage and the branch dictionary; each `TaskBranch` consumes the raw embeddings `H` (as the attention query source) plus the shared wavelet tensors.

```mermaid
classDiagram
    class FlexBind {
        -MultiScaleComplexRepresentation shared
        -ModuleDict branches
        +forward(emb, mask) Dict
    }
    class MultiScaleComplexRepresentation {
        -MorletCWT cwt
        -Conv1d conv_real
        -Conv1d conv_imag
        +forward(H, mask) Tuple
    }
    class MorletCWT {
        -List scales
        -kernel_size = 5
        -omega0 = 6.0
        +forward_scale(x, i) Tuple
    }
    class TaskBranch {
        -ResidueWiseScaleAttention rwsa
        -ComplexAxisAlignment caa
        -DualStreamIntegration integration
        -List mamba
        +forward(H, H_real, H_imag, mask)
    }
    FlexBind *-- "1" MultiScaleComplexRepresentation : shared
    FlexBind *-- "4" TaskBranch : disorder/protein/rna/dna
    MultiScaleComplexRepresentation *-- MorletCWT : fixed kernels
    TaskBranch ..> MultiScaleComplexRepresentation : consumes H_real, H_imag
```

Sources: [flexbind.py](models/flexbind.py#L45-L51), [layers.py](models/layers.py#L107-L138), [layers.py](models/layers.py#L335-L367)

## Data Flow Through the Shared Stage

The `forward` method of `MultiScaleComplexRepresentation` executes a precise five-step pipeline on an input batch `H` of shape `(B, L, d1)`:

1. **Transpose** `H` to `(B, d1, L)` so the sequence axis is last, matching `Conv1d` conventions.
2. **Input masking**: multiply by the (B, L) mask cast to `(B, 1, L)`, zeroing padded residues before any convolution.
3. **Per-scale wavelet analysis**: for each scale index `i`, call `self.cwt.forward_scale(x, i)`, which runs a depthwise (grouped) cross-correlation against the conjugated complex Morlet daughter wavelet and returns Re/Im coefficient maps of shape `(B, d1, L)` each.
4. **Learnable projection**: pass the Re map through `conv_real` and the Im map through `conv_imag` — two independent 1×1 `Conv1d` layers mapping `d1 → d2` — then re-apply the mask to zero coefficients at padded positions.
5. **Stack over the scale axis**: concatenate the per-scale results along a new axis 2, producing `H_real` and `H_imag`, each `(B, d2, S, L)` where `S = len(scales)`.

| Step | Operation | Tensor shape |
|---|---|---|
| Input | ProtT5 embeddings `H` | `(B, L, d1)` |
| Transpose | `H.transpose(1, 2)` | `(B, d1, L)` |
| Wavelet (per scale) | `cwt.forward_scale` → Re, Im | `(B, d1, L)` each |
| Projection (per scale) | `conv_real`, `conv_imag` | `(B, d2, L)` each |
| Output | stack over scale axis | `(B, d2, S, L)` each |

Note the mask is applied three times — on the raw input, and again on each scale's Re/Im output. The pre-transform zeroing guarantees padded residues contribute nothing to wavelet coefficients at valid positions (the correlation sum only sees real residue values); the post-transform zeroing guarantees no coefficient leakage *into* padded positions. The full masking philosophy is covered in [Padding and Masking Strategy](14-padding-and-masking-strategy).

Sources: [layers.py](models/layers.py#L124-L138), [layers.py](models/layers.py#L82-L104)

> [!TIP]
> **Memory-optimal projection**: the 1×1 convolution is applied *scale-by-scale inside the loop* rather than once on the full tensor. The docstring notes this is "identical to a Conv2d with a 1x1 kernel over the (S, L) plane" but avoids ever materializing the full `(B, d1, S, L)` complex intermediate — for d1=1024, 7 scales, and long sequences this is a substantial activation-memory saving with zero mathematical difference.

Sources: [layers.py](models/layers.py#L107-L118)

## Fixed Wavelets, Learnable Projection

The shared stage contains exactly two kinds of parameters, and distinguishing them is essential for checkpoint handling:

| Component | Learnable? | Stored in checkpoints? | Role |
|---|---|---|---|
| 7 Morlet kernels (2×K·s each) | No — `register_buffer(..., persistent=False)` | No — deterministically recomputed at construction | Frequency-selective analysis at each scale |
| `conv_real`, `conv_imag` (1×1 Conv1d, d1→d2) | Yes | Yes | Only trainable parameters of the shared stage |

The docstring for `MorletCWT` is explicit that the transform is "Fixed (non-learnable)": the daughter wavelets are sampled analytically from the complex Morlet mother with center frequency `omega0 = 6.0`, registered as non-persistent buffers, and cast to the input dtype at forward time. This design means the checkpoint for the shared stage is tiny (two `d1×d2` matrices plus biases) and fully reproducible — reloading a checkpoint on any machine reconstructs identical wavelet kernels without stored state. The interaction between `model_config` saved in checkpoints (which includes `scales`, `kernel_size`, `omega0`) and state-dict loading is examined further in [Checkpoint Anatomy and Cross-Set Evaluation](21-checkpoint-anatomy-and-cross-set-evaluation).

Sources: [layers.py](models/layers.py#L43-L67), [flexbind.py](models/flexbind.py#L38-L43)

> [!TIP]
> **Checkpoint nuance**: because kernels use `persistent=False`, `torch.save(model.state_dict())` contains *only* the learnable 1×1 conv weights from this stage. If you ever change `scales`, `kernel_size`, or `omega0` between training and inference, nothing in the state dict will warn you — the wavelet filters silently change shape/behavior. Always carry the stored `model_config` alongside the state dict, as `scripts/train.py` does.

Sources: [layers.py](models/layers.py#L59-L67), [train.py](scripts/train.py#L121-L123)

## The Scale Ladder and Its Physical Meaning

The default configuration uses `scales: [1, 3, 4, 5, 8, 16, 32]` — seven analysis resolutions. Each daughter wavelet at scale `s` is sampled on the integer grid with support ≈ `kernel_size × s` residues (`K = 5`), so the ladder spans local-to-domain context in a geometric progression:

| Scale `s` | Wavelet support (~K·s residues) | Residue context captured |
|---|---|---|
| 1 | ~5 | Near-pointwise / adjacent-residue patterns |
| 3 | ~15 | Short motifs |
| 4 | ~20 | Short motifs (dense low-scale sampling) |
| 5 | ~25 | Local segments |
| 8 | ~40 | Local segments |
| 16 | ~80 | Domain-level windows |
| 32 | ~160 | Domain-level, long-range structure |

Two design choices in this ladder deserve attention. First, the small scales are sampled densely (1, 3, 4, 5) while large scales grow geometrically (8, 16, 32) — reflecting that local sequence patterns are diverse and fine-grained, while long-range regularities benefit from octave-like spacing. Second, the effective receptive field of the wavelet *grows with the scale* because the kernel length is `K·s`: scale 32 convolves over ~161 taps. The downstream [Residue-Wise Scale Attention](9-residue-wise-scale-attention) lets each residue dynamically weight these seven resolutions, so the shared stage's job is purely to *offer* the multi-resolution view — not to commit to one.

Sources: [layers.py](models/layers.py#L48-L50), [layers.py](models/layers.py#L69-L80), [default_config.yaml](configs/default_config.yaml#L10-L12)

## Configuration Surface

All knobs of the shared stage are exposed through the `model` section of the config and flow directly into `FlexBind(**cfg["model"])` during training:

| Option | Default | Effect on the shared stage |
|---|---|---|
| `d_plm` | 1024 | Input embedding dimension `d1`; must match the frozen PLM (`conv_real`/`conv_imag` input width) |
| `d2` | 128 | Output channel width per stream; sets the scale-axis tensor density for all branches |
| `scales` | `[1, 3, 4, 5, 8, 16, 32]` | Number of scales `S` and their analysis resolutions |
| `kernel_size` | 5 | Wavelet taps per unit scale `K`; support ≈ `K·s` residues |
| `omega0` | 6.0 | Morlet center frequency; higher → more oscillations per window |

Changing `d_plm` or `d2` alters learnable parameter shapes (breaking checkpoint compatibility); changing `scales`, `kernel_size`, or `omega0` alters only the recomputed fixed buffers — invisible to the state dict but visible in the stored `model_config`. A complete reference to all config keys lives in [Configuration Reference](15-configuration-reference).

Sources: [default_config.yaml](configs/default_config.yaml#L7-L19), [flexbind.py](models/flexbind.py#L21-L43), [train.py](scripts/train.py#L94-L104)

## Why "Shared": Costs, Benefits, and Training Dynamics

The single-instance design has three verifiable consequences for developers. **Compute**: the CWT and projections run once per `forward()` call regardless of how many tasks are active — `flexbind.py` computes `(H_real, H_imag)` before the branch loop, so a 4-task joint model pays the wavelet cost of a single-task one. **Optimization**: `model.parameters()` (which includes the shared convolutions) is passed to a single AdamW parameter group, and each batch step accumulates gradients from the uncertainty-weighted sum of all four task losses through the same stage — the shared projection is jointly regularized by every objective. **Evaluation**: because the stage is deterministic given its config, `predict_proba` and attention-returning forwards see identical wavelet features across all tasks.

| Aspect | Shared stage (this page) | Task branches (pages 9–11) |
|---|---|---|
| Instances | 1 | 4 (disorder, protein, rna, dna) |
| Parameters | `conv_real`, `conv_imag` only | RWSA, CAA, dual-stream fusion, Mamba stack, MLP head |
| Wavelet kernels | Fixed, recomputed | N/A (consume coefficients) |
| Gradient sources | All 4 task losses | Its own task loss only |
| Cost per forward | Once | Once per task |

Sources: [flexbind.py](models/flexbind.py#L45-L62), [train.py](scripts/train.py#L94-L104), [layers.py](models/layers.py#L107-L138)

## Interface with the Task Branches

The shared stage defines a strict output contract consumed by every `TaskBranch.forward(H, H_real, H_imag, mask)`: two real-valued tensors of shape `(B, d2, S, L)` carrying the real and imaginary wavelet coefficient streams at projected width `d2`. Inside each branch, `ResidueWiseScaleAttention` uses the *raw* embeddings projected by a shared-across-streams `W_Q` as queries and stream-specific `W_K`/`W_V` projections of `H_real`/`H_imag` as keys/values, with softmax over the scale axis `S`. The design keeps the raw PLM features and the wavelet features as parallel information channels — the branch attends *across scales* but never replaces the original embeddings, which are re-injected later during dual-stream fusion. The full attention mechanics are the subject of [Residue-Wise Scale Attention](9-residue-wise-scale-attention).

Sources: [layers.py](models/layers.py#L144-L179), [layers.py](models/layers.py#L335-L367), [flexbind.py](models/flexbind.py#L53-L62)

## Where to Go Next

This page completes the *Complex Wavelet Feature Extraction* pair. Recommended progression from the catalog:

- **Before this page**: [Complex Morlet Wavelet Transform](7-complex-morlet-wavelet-transform) — the mathematical form of the mother wavelet, admissibility correction, and conjugation convention assumed here.
- **After this page**: [Residue-Wise Scale Attention](9-residue-wise-scale-attention) — how each residue dynamically weighs the `S` scales produced by this shared stage.
- **Related**: [Architecture Overview](6-architecture-overview) for the end-to-end picture; [Padding and Masking Strategy](14-padding-and-masking-strategy) for why masking appears at every stage boundary; [Configuration Reference](15-configuration-reference) for the full `model` section schema; [Checkpoint Anatomy and Cross-Set Evaluation](21-checkpoint-anatomy-and-cross-set-evaluation) for how `model_config` and non-persistent buffers interact when loading weights across datasets.
