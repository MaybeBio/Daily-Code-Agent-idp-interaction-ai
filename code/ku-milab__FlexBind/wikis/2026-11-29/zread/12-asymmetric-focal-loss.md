

This page documents the **asymmetric focal loss (ASL)** — the per-residue, per-task classification objective at the heart of FlexBind's training. Because binding sites and disordered regions are rare relative to the sea of non-binding residues, a plain binary cross-entropy would let easy negatives dominate every gradient update. FlexBind instead applies a focal-style modulation with *separate* focusing rates for positives and negatives, configured independently for each of the four tasks. This page covers the mathematical formulation, the reference implementation, the per-task γ configuration, and the exact integration points in the training and evaluation loops. The multi-task aggregation of the four per-task losses is delegated to the companion page [Uncertainty-Based Task Weighting](13-uncertainty-based-task-weighting).

Sources: [losses.py](models/losses.py#L1-L2), [default_config.yaml](configs/default_config.yaml#L21-L24)

## Why Asymmetry: The Class Imbalance Problem

FlexBind predicts four binary residue-wise labels — disorder, protein-binding, RNA-binding, and DNA-binding — from a single shared representation with independent task branches. The model emits a dictionary mapping each task to per-residue logits of shape `(B, L)`, and probabilities are obtained by a plain sigmoid (`predict_proba`). This per-task logit contract is precisely what the loss consumes: one binary classification problem per task, evaluated residue by residue.

Sources: [flexbind.py](models/flexbind.py#L8-L19), [flexbind.py](models/flexbind.py#L53-L66)

Binding-type labels are extremely sparse: a small fraction of residues are annotated positives, while the overwhelming majority are negatives. Under unweighted binary cross-entropy, the loss sums over all residues equally, so thousands of trivially-easy negatives contribute gradient mass that drowns out the informative positives. Focal loss addresses this by multiplying each residue's cross-entropy term with a **modulating factor** that decays as the model becomes confident — and the *asymmetric* variant goes one step further by using **different rates for the two classes**: `γ⁻` aggressively suppresses easy negatives, while `γ⁺` is set to 0 so that every positive, however easy, keeps contributing.

Sources: [losses.py](models/losses.py#L10-L24), [default_config.yaml](configs/default_config.yaml#L21-L24)

The following diagram places the loss in its architectural context — from model output, through per-task slicing and masking, into the loss function and onward to multi-task weighting:

```mermaid
flowchart TD
    A["FlexBind.forward<br/>dict: task → logits (B, L)"] --> B["Per-task slicing<br/>logits&#91;t&#93;, Y&#91;:,:,j&#93;"]
    V["valid = mask M &amp; (label &gt; −50)<br/>padded / unlabelled excluded"] --> C
    B --> C["asymmetric_focal_loss<br/>γ⁺, γ⁻ from config per task"]
    C --> D["Four per-task losses:<br/>L_disorder, L_protein, L_rna, L_dna"]
    D --> E["UncertaintyWeightedLoss criterion<br/→ see next page"]
    E --> F["Total loss → backward → optimizer step"]
```

Sources: [train.py](scripts/train.py#L57-L73), [flexbind.py](models/flexbind.py#L53-L62)

## Mathematical Formulation

The docstring in the implementation states the formula exactly. For task `t`, over the set of **valid** residues:

$$L_t = -\underset{\text{valid residues}}{\text{mean}}\left[\; y\,(1-p)^{\gamma_+}\log p \;+\; (1-y)\,p^{\gamma_-}\log(1-p) \;\right]$$

where `p = sigmoid(x)` is the predicted positive-class probability, `y ∈ {0, 1}` the label, and `γ⁺`, `γ⁻` the asymmetric focusing rates. Each term is an ordinary cross-entropy multiplied by a modulating power of the *correct-class* probability: a confident easy negative (`p ≈ 0`) contributes almost nothing once raised to `p^{γ⁻}`, whereas a confident positive (`p ≈ 1`) with `γ⁺ = 0` still carries its full cross-entropy weight.

Sources: [losses.py](models/losses.py#L10-L16)

The interaction of the two focusing rates defines the loss's behaviour, summarised against its two canonical relatives:

| Property | Binary cross-entropy | Symmetric focal loss | ASL (FlexBind) |
|---|---|---|---|
| Positive modulation | none | `(1−p)^γ` | `(1−p)^{γ⁺}` |
| Negative modulation | none | `p^γ` | `p^{γ⁻}` |
| Focusing rate per class | — | single shared `γ` | independent `γ⁺`, `γ⁻` |
| Easy-positive contribution | full | decayed by `(1−p)^γ` | **retained in full (`γ⁺ = 0`)** |
| Easy-negative contribution | full | decayed | decayed harder (`γ⁻ = 2–3`) |
| Per-task tuning | — | one knob | separate `γ⁺`/`γ⁻` per task |

Sources: [losses.py](models/losses.py#L10-L24), [default_config.yaml](configs/default_config.yaml#L21-L24)

> [!TIP]
> The negative term uses `F.logsigmoid(−x)` rather than `log(1−p)`. Since `logsigmoid(−x) = log(1 − sigmoid(x))` exactly, this is mathematically identical but numerically stable: for large positive `x`, `p` saturates to 1 and a naive `torch.log(1 − p)` would produce `-inf`, whereas `logsigmoid` computes `−softplus(−x)` without ever forming `1 − p` explicitly.

## Reference Implementation Walkthrough

The entire loss is a single pure function in `models/losses.py`. It takes task logits, labels, and a boolean validity mask, and returns a scalar:

```python
def asymmetric_focal_loss(logits, targets, valid, gamma_pos=0.0, gamma_neg=2.0):
    if valid.sum() == 0:
        return logits.sum() * 0.0
    x = logits[valid].float()
    y = targets[valid].float()
    p = torch.sigmoid(x)
    loss_pos = y * (1.0 - p).pow(gamma_pos) * F.logsigmoid(x)
    loss_neg = (1.0 - y) * p.pow(gamma_neg) * F.logsigmoid(-x)
    return -(loss_pos + loss_neg).mean()
```

Four implementation decisions deserve attention:

1. **Valid-residue filtering first.** `logits[valid]` flattens to a 1-D tensor of only labelled, non-padded residues before any computation, so the `.mean()` at the end averages strictly over residues that have supervision — padded positions never leak into the gradient.
2. **Explicit `float()` cast.** Logits and labels are cast to `float32` (`x = logits[valid].float()`), keeping the loss computation in full precision regardless of the model's parameter dtype.
3. **Log-sigmoid stability.** Both terms route through `F.logsigmoid` — `logsigmoid(x)` for the positive term and `logsigmoid(−x)` for the negative — never materialising `log(p)` or `log(1−p)` directly.
4. **Empty-mask guard.** If a batch contains no valid residues for a task at all, the function returns `logits.sum() * 0.0`: a scalar zero that is still connected to the autograd graph, so `loss.backward()` remains well-defined without special-casing in the training loop.

Sources: [losses.py](models/losses.py#L10-L24)

The internal computation flows linearly, with the two class terms meeting only at the final reduction:

```mermaid
flowchart LR
    X["logits x, labels y<br/>filtered by valid mask → fp32"] --> S["p = sigmoid(x)"]
    S --> P["positive term<br/>y · (1−p)^{γ⁺} · logsigmoid(x)"]
    S --> N["negative term<br/>(1−y) · p^{γ⁻} · logsigmoid(−x)"]
    P --> T["L = −mean(positive + negative)"]
    N --> T
```

Sources: [losses.py](models/losses.py#L19-L24)

## Per-Task Configuration

The focusing rates are **not** hard-coded into the model — they live entirely in the `loss:` block of the YAML config and are read at every training step. The shipped defaults are:

| Task | `gamma_pos` (γ⁺) | `gamma_neg` (γ⁻) | Interpretation |
|---|---|---|---|
| `disorder` | 0 | 2 | easy negatives down-weighted quadratically |
| `protein` | 0 | 2 | same policy as disorder |
| `rna` | 0 | 3 | harder suppression of easy negatives |
| `dna` | 0 | 3 | harder suppression of easy negatives |

Two patterns are visible in these defaults. First, **`γ⁺` is 0 for every task**: positives are the scarce, informative signal, so no easy positive is ever discounted. Second, **the nucleic-acid binding tasks (`rna`, `dna`) use a higher `γ⁻` of 3** versus 2 for disorder and protein-binding, applying stronger negative suppression to those objectives. Because the keys are plain YAML mappings, per-task experimentation only requires editing `gamma_pos` / `gamma_neg` — no code changes.

Sources: [default_config.yaml](configs/default_config.yaml#L21-L24)

| Config key | Type | Default | Effect |
|---|---|---|---|
| `loss.gamma_pos.<task>` | float per task | `0` | focusing exponent on positives; `0` disables positive down-weighting |
| `loss.gamma_neg.<task>` | float per task | `2` / `3` | focusing exponent on negatives; higher ⇒ stronger easy-negative suppression |
| `loss.init_sigma` | float | `1.0` | initial uncertainty weight per task (covered in [Uncertainty-Based Task Weighting](13-uncertainty-based-task-weighting)) |

Sources: [default_config.yaml](configs/default_config.yaml#L21-L24)

## Integration in the Training Loop

In `train_one_epoch`, the γ values are read once per epoch from the config (`gp, gn = cfg["loss"]["gamma_pos"], cfg["loss"]["gamma_neg"]`) and then applied task by task. For each task index `j`, the code builds the validity mask and immediately calls the loss:

```python
gp, gn = cfg["loss"]["gamma_pos"], cfg["loss"]["gamma_neg"]
...
logits = model(H, M)                      # dict task → (B, L) logits
task_losses = {}
for j, t in enumerate(TASKS):
    valid = M & (Y[:, :, j] > -50)        # padded / unlabelled residues excluded
    task_losses[t] = asymmetric_focal_loss(logits[t], Y[:, :, j], valid, gp[t], gn[t])
loss = criterion(task_losses)
```

The validity predicate combines two conditions with a logical AND: the padding mask `M` (true only for real residues) and a label sentinel check `Y[:, :, j] > -50`, which filters residues whose annotation for task `j` is missing. This design means a residue can be valid for one task but invalid for another — supervision is handled strictly per task. The four resulting per-task ASL scalars are then handed to the `UncertaintyWeightedLoss` criterion, which combines them into the single scalar that drives the backward pass; the mechanics of that weighting are the subject of the next page.

Sources: [train.py](scripts/train.py#L57-L73)

> [!TIP]
> Because `asymmetric_focal_loss` is a pure function rather than an `nn.Module`, the training loop computes it inline per task and only the aggregation criterion carries learnable state (`log_sigma`). Note that gradient clipping in `run_seed` is applied to both `model.parameters()` and `criterion.parameters()` — the loss module's uncertainty parameters participate in the same clipped update as the network.

Sources: [train.py](scripts/train.py#L77-L80), [losses.py](models/losses.py#L27-L44)

## Validation Loss Reuse

The same function is reused — unchanged — for monitoring during training. `collect_predictions` in `scripts/evaluate.py` accepts an optional `gammas` argument; when the training loop passes `gammas=cfg["loss"]`, it recomputes `asymmetric_focal_loss` for every batch with identical per-task γ values, accumulating per-task sums that are divided by the number of batches into mean per-task validation losses. The train loop calls it with the gammas on every validation epoch and records `val_task_loss` (alongside the learning-trajectory `sigma` values) in the per-run `history`, so validation ASL is directly comparable to training ASL. When `gammas` is omitted — for example at test time — prediction collection skips loss computation entirely and returns only probabilities and labels.

Sources: [evaluate.py](scripts/evaluate.py#L82-L111), [train.py](scripts/train.py#L112-L115)

## Key Properties and Practical Notes

The implementation has several properties worth internalising before you modify it:

- **No class-weight terms.** Unlike weighted BCE, ASL here contains no explicit `α_pos`/`α_neg` multipliers — imbalance is handled purely through the modulating powers of the correct-class probability. The only levers are the two γ exponents per task.
- **`γ⁺ = 0` ⇒ positive term is exact BCE.** With `gamma_pos = 0`, `(1−p)^0 = 1`, so the positive branch reduces to `-y · log p` — the default config thus leaves positive gradients untouched and achieves its entire focusing effect on the negative side.
- **Consistency across phases.** Training, validation monitoring, and any downstream loss reporting all route through the same function with the same config-sourced γ values, eliminating train/eval objective drift.
- **Mean over valid residues, not over batch elements.** The reduction is a flat `.mean()` over the valid-residue dimension, so proteins of different lengths contribute proportionally to their labelled residue count.
- **Padding and sentinel handling is enforced at the loss boundary.** The loss itself never inspects padding; correctness depends entirely on the `valid` mask constructed by the caller. The construction of `M` and the `-50` sentinel semantics are detailed in [Padding and Masking Strategy](14-padding-and-masking-strategy).

Sources: [losses.py](models/losses.py#L10-L24), [train.py](scripts/train.py#L70-L72), [default_config.yaml](configs/default_config.yaml#L21-L24)

## Where to Go Next

The per-task ASL scalars produced here are only half of the training objective. The other half — how the four scalars are balanced into one optimisable total via learned `sigma_t` parameters — is covered in [Uncertainty-Based Task Weighting](13-uncertainty-based-task-weighting). To understand how the `valid` mask is built and why unlabelled residues carry a `-50` sentinel, continue to [Padding and Masking Strategy](14-padding-and-masking-strategy). For how the model's probability outputs are ultimately scored (AUPR, F1max and the F1-maximising threshold selection), see [Metrics and Threshold Selection](16-metrics-and-threshold-selection), and for the concrete knobs that shape a training run, consult [Configuration Reference](15-configuration-reference).