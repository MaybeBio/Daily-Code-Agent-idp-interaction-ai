

Protein sequences vary in length from dozens to thousands of residues, yet tensors require rectangular batches. FlexBind resolves this tension with a deliberately asymmetric strategy: **padding is created in exactly one place** (batch collation) and **masked at every stage that could propagate it**, while no sequence is ever truncated or chunked. This page documents the complete mask lifecycle — from the collation contract, through the wavelet transform and Mamba scans, to the training objective and evaluation loop — so you can extend the model without breaking its numerical guarantees.

## Design Constraints and the Full-Length Contract

Three constraints shape the entire strategy. First, sequences are always processed at **full length** — the data pipeline explicitly forbids truncation or chunking, so the model must tolerate arbitrary batch compositions of mixed-length inputs. Second, the mask follows a **prefix convention**: valid residues occupy positions `[0, L)` and padding occupies `[L, Lmax)`, meaning padding is always a right-side suffix. Third, the mask is **optional at the model boundary** — `_mask_like` substitutes an all-ones mask when none is given, so single-sequence full-length inference needs no mask at all.

Sources: [dataset.py](scripts/dataset.py#L6-L9), [layers.py](models/layers.py#L32-L36), [flexbind.py](models/flexbind.py#L14), [flexbind.py](models/flexbind.py#L53-L62)

## Batch Construction: Dynamic Padding and the Label Sentinel

The `collate_pad` function is the sole origin of padding. Each mini-batch is padded to the longest sequence it contains (`Lmax = max(...)`) — never to a global maximum — and four aligned fields are produced. Note that the label tensor is filled with the sentinel `-100.0` (PyTorch's conventional ignore-index value) rather than zeros, and the mask is a `bool` tensor at the boundary, converted to floating-point only inside the network by `_mask_like`.

| Field | Shape | Fill beyond `L` | Downstream consumer |
|---|---|---|---|
| `emb` | `(B, Lmax, d_plm)` | zeros | Shared CWT + branch residual stream `H` |
| `label` | `(B, Lmax, 4)` | `-100.0` sentinel | `valid = M & (Y > -50)`; pooled filtering `y >= 0` |
| `mask` | `(B, Lmax)` `bool` | `False` | Every masking stage in the network |
| `ids` | `list[str]` | — | Prediction output keying |

The prefix-mask consistency of `emb` and `label` is guaranteed upstream: the dataset constructor drops any sequence whose label length mismatches its embedding length at load time, so the mask slice `[:L]` is always valid for all four fields simultaneously. The loader wires `collate_pad` in as the `DataLoader` collate function for train/validation/test splits alike.

Sources: [dataset.py](scripts/dataset.py#L114-L128), [dataset.py](scripts/dataset.py#L55-L77), [dataset.py](scripts/dataset.py#L131-L141)

## Mask Lifecycle Across the Network

The mask enters `FlexBind.forward` as `mask: (B, L)` and is threaded through every stage — the shared representation, each task branch, and finally back out to the loss and metrics. The recurring pattern is **zero-before, zero-after**: padded positions are zeroed on entry to a transformation (so they cannot contaminate receptive fields), and outputs are re-zeroed on exit (so numerical drift cannot resurrect them).

```mermaid
flowchart TD
    subgraph S1["1 · Collation — collate_pad"]
        A["Variable-length samples<br/>(L_i embeddings + labels)"] --> B["emb (B, Lmax, d) · zero-padded"]
        A --> C["label (B, Lmax, 4) · -100 sentinel"]
        A --> D["mask (B, Lmax) bool · prefix-True"]
    end
    D --> E["MultiScaleComplexRepresentation<br/>x ← x·m → depthwise CWT → coeffs ← ·m"]
    D --> F["ResidueWiseScaleAttention<br/>α ← softmax_over_scales(scores) · m"]
    D --> G["DualStreamIntegration<br/>E₀ ← (H + W_O·C̄) · m"]
    D --> H["MambaBlock × M<br/>u·m → causal conv → silu·m → Δ·m → scan → out·m"]
    B --> E
    B --> J["Residual stream H<br/>(zero beyond L by construction)"]
    J --> G
    E --> F --> G --> H
    H --> I["MLP head (dense)<br/>logits (B, L)"]
    C --> K["valid = M ∧ (label > -50)"]
    D --> K
    I --> K
    K --> L["asymmetric focal loss<br/>boolean-indexed · NaN-guarded"]
    D --> N["lengths = M.sum(1)"]
    I --> N
    N --> O["per-protein slicing → label ≥ 0 pooling → metrics"]
```

Sources: [flexbind.py](models/flexbind.py#L53-L62), [layers.py](models/layers.py#L124-L138), [layers.py](models/layers.py#L358-L364), [train.py](scripts/train.py#L63-L73)

## Module-Level Mask Policy

Because each module has different mathematical structure, the mask interacts with each differently. The table below is the authoritative map of where masking happens and why — CAA is the only transform that needs none, because it is a bias-free pointwise linear map that preserves exact zeros.

| Stage | Module | Mask application | Rationale |
|---|---|---|---|
| Shared CWT | `MultiScaleComplexRepresentation` | Pre-zero input `x·m`; post-zero Re/Im per scale | Padded taps contribute nothing to convolution; coefficients exact zero |
| Scale attention | `ResidueWiseScaleAttention` | Post-softmax multiply `α·m` | Zeros context vector at padded residues without NaN risk |
| Axis alignment | `ComplexAxisAlignment` | None | Bias-free pointwise complex rotation maps zeros to zeros |
| Stream fusion | `DualStreamIntegration` | Final multiply `(H + W_O·C̄)·m` | Defensive: guarantees `E₀` exactly zero despite residual add |
| SSM scan | `MambaMixer` | Three-point: `u·m` pre-conv, `Δ·m` pre-scan, `out·m` post | State-neutral padding; see dedicated section |
| SSM block | `MambaBlock` | Output multiply after residual add | Exact-zero invariant on the branch residual stream |
| MLP head | `TaskBranch.head` | None (dense) | Padded logits computed but discarded at consumption points |

Sources: [layers.py](models/layers.py#L92-L104), [layers.py](models/layers.py#L124-L138), [layers.py](models/layers.py#L161-L172), [layers.py](models/layers.py#L185-L200), [layers.py](models/layers.py#L214-L217), [layers.py](models/layers.py#L291-L329)

## Boundary Correctness in the Wavelet Transform

The CWT is implemented as a depth-wise cross-correlation with symmetric zero-padding of `K//2` (`F.conv1d(..., padding=K//2)`), meaning each output position has a receptive field extending roughly half a kernel width in both directions. In a mixed-length batch, a valid residue near position `L` of a shorter sequence would otherwise read whatever sits beyond the sequence end. The pre-zeroing step (`x = x * m` before the conv) makes those out-of-sequence taps contribute exactly zero — so the batched computation is numerically identical to running each sequence independently with zero-padded convolution boundaries. The post-zeroing of coefficients at padded positions then restores the exact-zero invariant that downstream stages rely on. The same pre/post discipline appears in the standalone `MorletCWT.forward`, which applies both steps symmetrically.

Sources: [layers.py](models/layers.py#L82-L90), [layers.py](models/layers.py#L92-L104), [layers.py](models/layers.py#L124-L138)

## Scale Attention: Multiplicative Masking Instead of −inf

`ResidueWiseScaleAttention` runs its softmax **over the scale axis** (dimension `S`), not over residues — each residue distributes attention across the seven wavelet scales. The residue mask therefore cannot use the standard additive-attention trick; instead the weights are multiplied by the mask *after* the softmax: `α ← α · m`, which forces the context vector at every padded residue to be an exact-weighted-sum-of-zero.

The code documents why the alternative fails, and this is worth internalizing for any extension of this module:

> [!TIP]
> An additive `−inf` mask applied per-residue would push **every** scale score of a masked residue to `−inf`, making the entire softmax row `inf − inf = NaN` during normalization. Multiplicative post-softmax masking achieves the same exact-zero context with zero NaN risk — the masking axis (residues) is orthogonal to the softmax axis (scales), so the mask must be applied outside the normalization.

| Property | Additive `−inf` (rejected) | Multiplicative post-softmax (chosen) |
|---|---|---|
| Mechanism | `scores + (−inf)·(1−m)` pre-softmax | `α ← softmax_s(scores) · m` post-softmax |
| All-masked row | NaN (`−inf` normalization) | Exact zeros on every scale |
| Context at padded residue | NaN | Exact zero vector |
| Gradient behavior | NaN propagates through loss | Clean zero gradient path |

Sources: [layers.py](models/layers.py#L161-L172), [layers.py](models/layers.py#L144-L150)

## Mamba: State-Neutral Padding via Δ = 0

The Mamba mixer is the most intricate masking site, because a selective state-space scan is **recurrent**: any non-neutral update at a padded position would persist in the hidden state and leak into all subsequent computation. The implementation neutralizes padding at three points, as stated in the module docstring: (1) inputs are zeroed before the causal depth-wise convolution (`u = u * m`); (2) the step size is forced to zero at padded positions (`delta = softplus(...) * m`), which makes `exp(Δ·A) = 1` and `Δ·B·u = 0` — the hidden state update becomes an exact identity; (3) outputs are zeroed (`out_proj(y) * m`). A defensive re-mask after `silu` covers the convolution output as well. The reference scan makes the identity explicit: with `dt = 0`, the recurrence `h ← exp(dt·A)·h + dt·B·u` leaves `h` untouched.

Both execution paths honor this contract identically: the fused CUDA kernel receives the already-masked `delta` with `delta_softplus=False` (softplus was applied inside the model, before masking), and the pure-PyTorch reference scan consumes the same tensors — which is why the docstring can guarantee checkpoint interchangeability between the two paths.

> [!TIP]
> The Δ=0 mechanism gives the scan **sequence-packing semantics**: since padded tokens perform exact identity updates on the hidden state, the terminal state `h` after a batch equals the terminal state of per-sequence processing. Combined with prefix masks and pre-zeroed convolution inputs, the entire batched forward pass — CWT, attention, and SSM alike — is numerically equivalent to processing each protein alone. This is the property that makes dynamic batching a pure memory optimization rather than an approximation.

Sources: [layers.py](models/layers.py#L251-L316), [layers.py](models/layers.py#L223-L231), [layers.py](models/layers.py#L234-L248), [layers.py](models/layers.py#L319-L329)

## Enforcing the Mask at the Objective

Masking is enforced a final time at the point of consumption, using a conjunction of the two sentinel systems: `valid = M & (Y[:, :, j] > -50)` combines the positional mask with the label sentinel. The asymmetric focal loss then consumes this via **boolean indexing** (`logits[valid]`) rather than per-residue weighting, so padded and unlabelled residues contribute structurally zero terms to the mean — not approximately zero ones. A guard returns a differentiable zero (`logits.sum() * 0.0`) when a batch has no valid residues for a task, preventing both NaN and a broken autograd graph.

| Mechanism | Where | What it excludes | Failure mode prevented |
|---|---|---|---|
| `valid = M & (Y > -50)` | Training + validation loss | Padded residues **and** missing labels | Gradient contamination from padding |
| Boolean indexing in loss | `asymmetric_focal_loss` | All invalid residues | Approximate-zero weighting errors |
| `valid.sum() == 0` guard | `asymmetric_focal_loss` | Degenerate all-masked batches | NaN loss / disconnected graph |
| `lengths = M.sum(1)` slicing | `collect_predictions` | Padded columns per protein | Metrics computed over padding |
| `keep = y >= 0` pooling | `pooled()` | Any residual sentinel-labelled position | Sentinel leakage into metrics |

Sources: [train.py](scripts/train.py#L63-L73), [losses.py](models/losses.py#L10-L24), [evaluate.py](scripts/evaluate.py#L92-L111), [evaluate.py](scripts/evaluate.py#L114-L127)

## The Dense Head and Consumption-Point Filtering

One deliberate boundary decision: the final LayerNorm and MLP head run **densely across all positions**, including padded ones. Since `E` is guaranteed exactly zero at padded positions (by the `MambaBlock` output re-mask), the head emits only a constant, label-independent logit there — but it is still computed. This is safe because the mask is enforced at every consumption point: the training loss filters via `valid`, and evaluation slices each protein to its true length using `M.sum(1)` before writing predictions, with the `y >= 0` pooling filter as a final defense. If you extend the architecture with a head that has cross-residue interactions, you would need to move masking into the head itself.

Sources: [layers.py](models/layers.py#L358-L364), [evaluate.py](scripts/evaluate.py#L105-L108), [evaluate.py](scripts/evaluate.py#L122)

## Inference Symmetry

The inference path mirrors training exactly. `predict.py` re-implements the collation contract inline — zero-padded embedding tensor, boolean prefix mask — for each chunk of proteins, and passes both to `predict_proba`, which applies the sigmoid to dense logits. The output writer iterates only over `range(Ls[k])`, so padded positions never reach the TSV even though they exist in the tensor. When loading checkpoints for cross-set evaluation, the same mask semantics apply unchanged, because masking behavior is architectural — not stored in state — and identical across fused/reference kernel variants.

Sources: [predict.py](scripts/predict.py#L58-L74), [flexbind.py](models/flexbind.py#L64-L66), [layers.py](models/layers.py#L259-L261)

## Invariants to Preserve When Extending FlexBind

The strategy reduces to four invariants that any new module must respect. **One origin**: padding exists only in `collate_pad`; never pad inside a module. **Prefix masks**: valid residues occupy `[0, L)` — right-side padding only, which is what makes the causal-conv equivalence argument hold. **Zero-before, zero-after**: zero inputs entering any transformation with a receptive field, and re-zero outputs on exit to defend against drift. **Filter at consumption**: training and metrics decide what counts, not the forward pass — which is why the head can safely run densely. Modules violating these (e.g., a head with cross-residue mixing, or a bidirectional scan without state-neutral padding) will silently leak padding into predictions.

For the loss functions that consume `valid`, continue to [Asymmetric Focal Loss](12-asymmetric-focal-loss) and [Uncertainty-Based Task Weighting](13-uncertainty-based-task-weighting); for the internal mathematics of the scan itself, see [Mamba Selective State-Space Blocks](11-mamba-selective-state-space-blocks) and [Residue-Wise Scale Attention](9-residue-wise-scale-attention). To tune batch-size-related settings that interact with padding memory cost, consult the [Configuration Reference](15-configuration-reference).