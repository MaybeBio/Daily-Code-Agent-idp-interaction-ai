

Protein sequences vary in length from dozens to thousands of residues, yet batched GPUs need rectangular tensors. FlexBind's answer is **dynamic padding plus an explicitly threaded binary mask** — the mask is not a preprocessing afterthought but a first-class input that reaches every computational stage of the network. This page explains why naive zero-padding is insufficient for FlexBind's specific operator set (global wavelet convolutions and a recurrent selective SSM), documents the three distinct masking techniques used, and traces the mask's full lifecycle from the data loader to the loss and inference output. This complements the operator-level pages [Complex Morlet Wavelet Transform](8-complex-morlet-wavelet-transform), [Residue-Wise Scale Attention](9-residue-wise-scale-attention), and [Mamba Selective Scan Implementation](11-mamba-selective-scan-implementation) by explaining the cross-cutting masking concern they all share.

Sources: [dataset.py](scripts/dataset.py#L7-L8), [flexbind.py](models/flexbind.py#L13-L19)

## Why Padding Masking Is Non-Negotiable Here

Two properties of FlexBind's architecture make padding leaks catastrophic rather than cosmetic. First, the complex-Morlet CWT is implemented as a depth-wise cross-correlation whose kernel at scale *s* spans roughly `K·s` residues (with `kernel_size=5` and scales up to 32, that is ~160 residues) — a single `F.conv1d` mixes information across a wide temporal receptive field, so energy sitting in padded positions would smear backward into valid residues even if padded rows themselves never produced output. Second, the selective SSM is a *recurrent* computation: its hidden state `h` accumulates across positions, meaning garbage injected at padded positions would corrupt every subsequent valid residue in the sequence. Zero-filling the embedding tensor handles neither channel on its own, because the padded rows still participate in convolutions and state updates.

Sources: [layers.py](models/layers.py#L48-L57), [layers.py](models/layers.py#L234-L248)

## Mask Lifecycle: Producer to Consumer

The mask has exactly one producer and three consumer families. `collate_pad` dynamically pads each mini-batch to its longest sequence (`Lmax`), fills a boolean tensor, and simultaneously pads labels with a `-100` sentinel. The mask then rides through the entire forward pass as an optional argument, and is consumed twice downstream: intersected with the label sentinel to form the training-validity mask, and used at inference time to know how many output positions actually belong to each protein.

```mermaid
flowchart TD
    A["collate_pad<br/>mask = zeros(B, Lmax) · bool<br/>mask[i, :L] = True"] --> B["Batch<br/>emb (B, Lmax, 1024)<br/>label (B, Lmax, 4) pad=-100<br/>mask (B, Lmax) bool"]
    B --> C["FlexBind.forward(emb, mask)"]
    C --> D["Shared CWT stage<br/>pre-conv ⊙ m · post-conv ⊙ m"]
    C --> E["TaskBranch ×4<br/>RWSA → CAA → Fusion → Mamba×M"]
    D --> E
    E --> F["Training path<br/>valid = mask ∧ (label > -50)<br/>focal loss on valid rows only"]
    E --> G["Inference path<br/>emit rows only for pos &lt; L_k"]
    F --> H["Micro-averaged metrics"]
    G --> H
```

| Stage | Producer / Consumer | Tensor contract | Key detail |
|---|---|---|---|
| Generation | `collate_pad` | `mask: (B, Lmax)` boolean | Labels padded with `-100`, embeddings padded with literal zeros |
| Model entry | `FlexBind.forward` | forwarded verbatim to shared stage + all 4 branches | One mask, shared across tasks |
| Training consumption | `train_one_epoch` | `valid = M & (Y > -50)` per task | Excludes padded *and* unlabelled residues |
| Inference consumption | `predict.py` | same batched padding; output loop bounded by `Ls[k]` | Padded rows never surface in the TSV |

Sources: [dataset.py](scripts/dataset.py#L114-L128), [flexbind.py](models/flexbind.py#L53-L62), [train.py](scripts/train.py#L64-L72), [predict.py](scripts/predict.py#L58-L74)

## Mask Propagation Through the Model

Inside the model, the mask follows the computation graph op by op. Note the asymmetry in the diagram below: **ComplexAxisAlignment (CAA) applies no masking at all** because it is a pure pointwise rotation of already-masked context vectors — masking is only needed where an operator can *transport* values across positions or where an affine bias can resurrect values at zeroed positions.

```mermaid
flowchart LR
    H["H (B, L, d1)"] --> S["MultiScaleComplexRepresentation<br/>x ⊙ m pre-conv · coeff ⊙ m post-conv"]
    S --> HR["H_real (B, d2, S, L)"]
    S --> HI["H_imag (B, d2, S, L)"]
    HR --> R["RWSA<br/>α ← α ⊙ m after softmax"]
    HI --> R
    H --> R
    R --> C["CAA<br/>(no mask: pointwise on masked ctx)"]
    C --> F["DualStreamIntegration<br/>H_fused ⊙ m"]
    H --> F
    F --> M1["MambaBlock 1<br/>u ⊙ m → Δ ⊙ m → scan → out ⊙ m"]
    M1 --> MN["MambaBlock M<br/>(identical guards)"]
    MN --> MLP["LayerNorm + MLP head"]
    MLP --> L["logits (B, L)"]
```

Sources: [flexbind.py](models/flexbind.py#L53-L62), [layers.py](models/layers.py#L358-L363)

## Technique 1: Boundary Re-Zeroing for Translational Operators

The CWT stages apply the mask **twice**: once before the convolution and once after each scale's coefficients are produced. Pre-zeroing (`x = x * m`) ensures padded residues contribute nothing as *inputs* to the kernel; post-zeroing (`r, j = r * m, j * m`) ensures padded positions carry no *outputs* into the next stage. Both directions are required because the Morlet convolution is centered (`padding=K // 2`, no causal cropping): a valid residue near a sequence boundary would otherwise read kernel taps reaching into padded territory. The same pre/post discipline is repeated in `MultiScaleComplexRepresentation.forward`, which applies the 1×1 channel projections scale-by-scale and re-masks after each projection.

Sources: [layers.py](models/layers.py#L92-L104), [layers.py](models/layers.py#L124-L138)

## Technique 2: Multiplicative Post-Softmax Gating (RWSA)

`ResidueWiseScaleAttention` runs a softmax **over the scale axis S, per residue** — the residue is not the softmax dimension. Consequently the residue mask cannot be folded into the logits the way a causal mask is folded into token attention: applying it additively would drive an entire residue's score row to `-inf`, and `softmax(-inf, …, -inf)` yields `NaN`. The implementation therefore multiplies *after* the softmax: `alpha = alpha * m.unsqueeze(-1)`, which zeroes the attention weight (and hence the context vector `ctx`) at padded residues while leaving valid residues' scale distributions untouched. The source comment explicitly warns about this NaN trap.

> [!TIP]
> The axis matters: masking must match the softmax dimension. For softmax-over-scales, the residue mask is *post*-multiplicative; had attention run over residues instead, the same mask would need to be *pre*-additive (`scores - inf`). Copying transformer-style additive masking into RWSA would silently produce NaN gradients on every padded row.

Sources: [layers.py](models/layers.py#L161-L179)

## Technique 3: Δ-Gating in the Selective Scan (MambaMixer)

The Mamba mixer solves a harder problem: how do you make a *sequential* state machine skip tokens that are physically present in the tensor? Rather than removing padded tokens (which would force variable-length scans and break the fused CUDA kernel), the implementation renders the state transition **an identity** at padded positions. With the discretized recurrence `h_t = exp(Δ·A)·h_{t-1} + Δ·B_t·u_t`, forcing `Δ = 0` gives `exp(0) = 1` and `Δ·B·u = 0`, so `h_t = h_{t-1}` — the state passes through the padded region untouched, and the (meaningless) output there is zeroed afterward. This is implemented as `delta = F.softplus(self.dt_proj(dt)) * m`, applied *before* the scan is dispatched, which is why it works identically whether the fused `mamba_ssm` CUDA kernel or the pure-PyTorch reference scan runs — checkpoints are interchangeable between the two paths. The input path is equally guarded: `u` is masked before the causal depth-wise convolution, the `silu` activation output is re-masked, and the final `out_proj` result is re-masked.

> [!TIP]
> Because Δ is masked *upstream* of the scan dispatch, the fused kernel needs no modifications whatsoever — padding-awareness is encoded entirely in the input tensors. This is the key design decision that lets FlexBind keep the official Mamba kernel (and its speed) without a variable-length (varlen/cu_seqlens) API.

Sources: [layers.py](models/layers.py#L291-L316), [layers.py](models/layers.py#L251-L261)

## Defense in Depth: Why Every Op Re-Applies the Mask

A recurring subtlety is that **zero-padded embeddings do not stay zero through affine layers**, because PyTorch's default layers carry bias terms. A zero vector pushed through `Conv1d(bias=True)`, `Linear` with bias, or `LayerNorm`'s elementwise affine produces a nonzero constant at padded positions. Each masking site in the code neutralizes one specific leak vector:

| Guard site | Leak vector neutralized |
|---|---|
| `u = u * m` before `conv1d` | Zeroes kernel *inputs*; even so, `Conv1d(bias=True)` still fires on zeros |
| `u = F.silu(u) * m` after `conv1d` | Kills the conv-bias constant before `x_proj` reads it |
| `delta = softplus(...) * m` | `dt_proj` bias makes raw Δ nonzero → softplus(bias) ≠ 0; must be forced to exactly 0 |
| `out_proj(y) * m` | `z` is unmasked, so the `silu(z)` gate is nonzero at padded rows |
| `H_fused * mask` (`DualStreamIntegration`) | `W_F` and `W_O` both carry bias → nonzero output from zero input |
| `out * mask` (`MambaBlock`) | `LayerNorm`'s affine bias is nonzero on an all-zero vector, injecting drift into the residual stream |

This pattern means each `* m` in the code is load-bearing, not defensive decoration: deleting any single one re-introduces a concrete numeric leak. The residual structure compounds this need — `MambaBlock` computes `x + mixer(LayerNorm(x))`, so even with a perfectly masked mixer, LayerNorm's bias alone would poison padded rows of the residual stream, hence the terminal re-mask after every block.

Sources: [layers.py](models/layers.py#L206-L217), [layers.py](models/layers.py#L319-L329), [layers.py](models/layers.py#L273-L278)

## Downstream Consumption: Losses and Inference

The mask's final training job is scope reduction for the loss. `train_one_epoch` computes `valid = M & (Y[:, :, j] > -50)` per task — intersecting the padding mask with the label sentinel so both padded positions and unlabelled residues are excluded — and `asymmetric_focal_loss` indexes `logits[valid]` before any sigmoid is computed, so invalid positions contribute exactly zero gradient. On the inference side, `predict.py` reproduces the same batched padding, calls `predict_proba`, and then only iterates `for pos in range(Ls[k])` when writing the output TSV, so masked rows are computed but never emitted. A final ergonomic touch: every consumer normalizes the mask through `_mask_like`, which converts the boolean mask to the activation dtype and — when the mask is `None`, as in single-protein usage — substitutes an all-ones tensor, making the whole pipeline single-path with no inference special-casing.

Sources: [train.py](scripts/train.py#L71-L72), [losses.py](models/losses.py#L10-L24), [predict.py](scripts/predict.py#L58-L74), [layers.py](models/layers.py#L32-L36)

## Design Trade-Offs

Zero-padding with an explicit mask competes with two alternatives — sequence packing and truncation — and FlexBind's choice follows directly from its constraints: sequences must be processed at full length (truncation is explicitly prohibited in the data pipeline), and the stock fused Mamba kernel must remain usable.

| Strategy | Length flexibility | Kernel compatibility | Cost |
|---|---|---|---|
| **Zero-pad + explicit mask** (chosen) | Arbitrary per batch | Fused kernel unchanged — Δ masked upstream | Mask plumbing at every op; `O(Lmax)` wasted compute on padded rows |
| Packing (`cu_seqlens` / varlen) | Arbitrary | Requires varlen kernel variants; reference scan would need segment boundaries | Batch flattening; mask logic moves into the kernel |
| Truncate to fixed length | Limited | Simple | Information loss — ruled out by the dataset contract |

The practical payoff of the masking approach shows up at deployment: since every op defaults to an all-ones mask when none is supplied, serving a single protein (no batching, no padding) uses the exact same code path as batched training, with zero behavioral divergence.

| Aspect | Strength | Weakness |
|---|---|---|
| Correctness | Bit-exact state isolation via Δ-gating; no leak survives any single op | Requires discipline — every new op must be audited for bias leakage |
| Performance | Keeps the fastest fused kernel; batch-size scaling is trivial | Computes (and discards) padded positions; batches with one long sequence inflate `Lmax` |
| Simplicity | `mask=None` fallback gives a unified train/inference path | Mask is an implicit API contract across 6+ modules |

Sources: [dataset.py](scripts/dataset.py#L7-L8), [layers.py](models/layers.py#L259-L260), [layers.py](models/layers.py#L306-L313)

## Related Pages

- How the masked scan itself works internally: [Mamba Selective Scan Implementation](11-mamba-selective-scan-implementation)
- The masked softmax that Technique 2 protects: [Residue-Wise Scale Attention](9-residue-wise-scale-attention)
- The convolutions that Technique 1 guards: [Complex Morlet Wavelet Transform](8-complex-morlet-wavelet-transform)
- Where these blocks are assembled: [Task Branch Design](13-task-branch-design)
- How `valid` interacts with the training objective: [Asymmetric Focal Loss](14-asymmetric-focal-loss)
- How mask-filtered predictions become metrics: [Micro-Averaged Metrics](19-micro-averaged-metrics)