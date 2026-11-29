

This page documents the **task-specific training objective** of FlexBind: the asymmetric focal loss (ASL) implemented in `models/losses.py`. It covers the mathematical definition, the numerical-stability and edge-case engineering behind it, the validity-masking contract that excludes padded and unlabelled residues, the exact integration points in the training and validation loops, and the configuration surface. The ASL produces one scalar loss per task; how these four scalars are combined into a single optimization target is the subject of [Uncertainty-Based Task Weighting](15-uncertainty-based-task-weighting) and is treated here only at the interface level.

Sources: [losses.py](models/losses.py#L1-L2), [README.md](README.md#L33-L34)

## Why Asymmetry: The Imbalance Structure of Residue-Level Prediction

FlexBind formulates four binary per-residue classification tasks — disorder, protein-binding, RNA-binding, DNA-binding — each supervised by its own independently parameterized branch that emits raw logits of shape `(B, L)` ([flexbind.py](models/flexbind.py#L53-L62)). At residue granularity, the positive class is inherently rare: binding sites and annotated disordered regions occupy a small fraction of sequence positions, so a plain binary cross-entropy lets the abundant, easily-classified negatives dominate the gradient signal. The repository's stated remedy is a **task-specific asymmetric focal loss** with γ⁺ = 0 for positives and γ⁻ = 2 for IDR/protein versus γ⁻ = 3 for RNA/DNA, combined with uncertainty-based task weighting ([README.md](README.md#L33-L34)).

The asymmetry is a deliberate split of responsibilities. The **positive branch keeps γ⁺ = 0**, which reduces the focusing factor `(1-p)^0 = 1` and leaves positives with the unmodified cross-entropy term — rare positives are never down-weighted, so the minority-class signal is preserved at full strength. The **negative branch carries the entire focal mechanism** (γ⁻ > 0): the factor `p^{γ⁻}` shrinks the contribution of negatives the model already classifies confidently (p → 0), concentrating gradient on hard negatives that still score high. The larger γ⁻ = 3 for the two nucleic-acid-binding tasks is a stronger suppression exponent, exposing task-level tuning of the negative-focusing strength directly in the configuration.

Sources: [README.md](README.md#L1-L11), [README.md](README.md#L33-L34), [default_config.yaml](configs/default_config.yaml#L21-L24), [flexbind.py](models/flexbind.py#L53-L62)

## Definition and Mathematics

The canonical form, stated in the docstring and implemented line-for-line, is:

```
L_t = -mean_over_valid_residues [ y·(1-p)^{γ⁺}·log p  +  (1-y)·p^{γ⁻}·log(1-p) ]
```

where `x` are raw logits, `p = σ(x)`, `y ∈ {0,1}` are labels, and the mean runs only over residues passing the validity mask (covered in the next section). The implementation decomposes this into two branch terms computed from logits ([losses.py](models/losses.py#L10-L24)):

```python
p        = torch.sigmoid(x)                                   # modulation only
loss_pos = y * (1.0 - p).pow(gamma_pos) * F.logsigmoid(x)     # positive branch
loss_neg = (1.0 - y) * p.pow(gamma_neg) * F.logsigmoid(-x)    # negative branch
return -(loss_pos + loss_neg).mean()                          # one scalar per task
```

Three structural properties deserve attention. First, the reduction is a **flat mean over all valid residues in the batch** (after boolean indexing flattens `(B, L)` to `(N_valid,)`), not a per-protein mean — long proteins contribute proportionally more terms. Second, `p` enters **only in the modulation factors**; the log terms come from `F.logsigmoid(±x)` applied to raw logits, so the loss never calls `log(p)` on a probability (stability analysis below). Third, the function defaults (`gamma_pos=0.0, gamma_neg=2.0`, [losses.py](models/losses.py#L10-L11)) exist for standalone use but are never relied upon at runtime: both call sites pass explicit per-task values from the config ([train.py](scripts/train.py#L72), [evaluate.py](scripts/evaluate.py#L100-L101)).

The following comparison situates this variant among related loss families:

| Property | Plain BCE (γ⁺=γ⁻=0) | Symmetric focal (γ⁺=γ⁻=γ) | FlexBind ASL (this repo) |
|---|---|---|---|
| Positive term | `−log p` | `(1−p)^γ · log p` | `−log p` (γ⁺=0, unmodified) |
| Negative term | `−log(1−p)` | `p^γ · log(1−p)` | `p^{γ⁻} · log(1−p)`, γ⁻ ∈ {2, 3} per task |
| Easy-negative suppression | none | yes | yes, task-tuned exponent |
| Minority-class down-weighting | none | yes (risks starving positives) | none — positives at full weight |
| Probability-margin shift (original ASL paper) | — | — | **absent** — no `m` term anywhere |

Note the last row: unlike the canonical Asymmetric Focal Loss formulation, which additionally shifts negative probabilities by a margin before thresholding, this implementation applies only the two focal exponents — verifiable from the absence of any margin operation in [losses.py](models/losses.py#L10-L24).

The focusing factor `p^{γ⁻}` acts as a soft gate on negative examples. Its magnitude across regimes, for both configured exponents:

| Negative example | p | weight, γ⁻ = 2 (disorder/protein) | weight, γ⁻ = 3 (RNA/DNA) |
|---|---|---|---|
| Easy (well-classified) | 0.01 | 10⁻⁴ | 10⁻⁶ |
| Uncertain | 0.5 | 0.25 | 0.125 |
| Hard (false positive) | 0.9 | 0.81 | 0.729 |

A useful consequence of focal weighting **without renormalization**: as training converges, the growing mass of easy negatives contributes vanishingly small terms, so the raw loss magnitude itself decays over training — the loss value is not comparable across training stages in the way BCE is. The recorded `train_loss` curve therefore mixes genuine fit improvement with this structural shrinkage.

Sources: [losses.py](models/losses.py#L10-L24), [losses.py](models/losses.py#L10-L11), [train.py](scripts/train.py#L72), [evaluate.py](scripts/evaluate.py#L100-L101)

## Numerical Stability and Edge-Case Design

The stability strategy is to keep every logarithm in logit space. `F.logsigmoid(x)` = log σ(x) and `F.logsigmoid(-x)` = log(1−σ(x)) are computed as stable equivalents of the ideal log terms, so even extreme logits (|x| → 30+) produce finite loss values without the `−inf` that a naive `log(p)` after sigmoid would risk. The modulation factors, which involve `p` and `1−p` directly, are bounded in [0, 1] by construction and pose no such hazard. An explicit `.float()` cast on both the indexed logits and targets ([losses.py](models/losses.py#L19-L20)) guarantees the reduction runs in float32 independent of any upstream dtype the model may emit.

Two edge-case mechanisms round out the implementation. The **empty-validity guard** ([losses.py](models/losses.py#L17-L18)) returns `logits.sum() * 0.0` — not `torch.tensor(0.0)` — when no residue passes the mask, producing a zero scalar that remains connected to the autograd graph.

> [!TIP]
> The guard `logits.sum() * 0.0` is a subtle but load-bearing detail: a detached `torch.tensor(0.0)` would break `loss.backward()` whenever a batch happens to contain no valid residues for some task. Multiplying by zero preserves gradient flow (all gradients are zero) while keeping the computational graph alive — the standard idiom for optional-term losses in multi-task settings.

The summary of these implementation decisions:

| Design decision | Code location | Rationale |
|---|---|---|
| Log terms from `logσ(x)` / `logσ(−x)` | [losses.py](models/losses.py#L22-L23) | finite loss for arbitrarily extreme logits |
| Explicit `.float()` cast before reduction | [losses.py](models/losses.py#L19-L20) | dtype-stable float32 accumulation |
| Flat mean over all valid residues | [losses.py](models/losses.py#L24) | one scalar per task per batch |
| Graph-connected zero for empty masks | [losses.py](models/losses.py#L17-L18) | `backward()` never fails on degenerate batches |
| Modulation via sigmoid, logs via logits | [losses.py](models/losses.py#L21-L23) | stable logs, bounded focal factors |

Sources: [losses.py](models/losses.py#L17-L24)

## The Validity Contract: Excluding Padded and Unlabelled Residues

The loss only ever sees residues that pass a two-clause boolean gate: `valid = M & (Y[:, :, j] > -50)`, evaluated identically in the training loop ([train.py](scripts/train.py#L71)) and the evaluation utility ([evaluate.py](scripts/evaluate.py#L99)). The first clause, `M`, is the padding mask produced by the collate function as a boolean `(B, L)` tensor. The second clause is a **sentinel-value check against the label tensor**: `collate_pad` initializes the padded `(B, L, 4)` label tensor to `−100.0`, so any padded slot fails `> −50` ([dataset.py](scripts/dataset.py#L114-L128)).

> [!TIP]
> The `-50` threshold is a *contract*, not a value comparison: any missing-label sentinel of −50 or below is rejected, while real labels (0/1) pass. The current pipeline pads with −100, giving 50 units of headroom. If you plug in third-party datasets, encode absent labels as anything ≤ −50 and the loss gate handles them automatically — but note that a conventional −1 sentinel would silently pass the gate.

In the shipped data pipeline the sentinel gate is technically redundant-but-defensive: labels are parsed strictly as `0/1` strings ([dataset.py](scripts/dataset.py#L80-L84)), and sequences with missing or length-mismatched labels for any task are dropped entirely at dataset construction ([dataset.py](scripts/dataset.py#L55-L77)) — so within a masked-in position, labels are always 0 or 1. The gate's value is robustness: it makes the loss self-sufficient against relaxed labeling conventions without relying on the dataset loader to sanitize inputs. Be aware that the sibling metric path uses a slightly different keep-condition (`y >= 0` in `pooled()`, [evaluate.py](scripts/evaluate.py#L121-L124)) — both reject the −100 sentinel, but they are distinct code paths with distinct thresholds.

The complete data flow from model output to per-task loss scalar:

```mermaid
flowchart TB
    subgraph MODEL["FlexBind.forward(H, M)"]
        direction LR
        BR["4 independent TaskBranches"] --> OUT["dict: task name → logits (B, L)"]
    end
    subgraph GATE["Per-task validity gate"]
        direction LR
        M["M: padding mask, bool (B, L)"] --> V["valid = M AND (Y minus 50 check)"]
        Y["Y[:, :, j]: float labels<br/>padded slots carry the -100 sentinel"] --> V
    end
    OUT -->|"logits[t]"| ASL["asymmetric_focal_loss<br/>L_t = -mean_valid( y(1-p)^gp logsig x<br/>+ (1-y) p^gn logsig -x )"]
    V -->|"boolean indexing: x[valid], y[valid]"| ASL
    ASL --> SUM["4 scalars: L_disorder, L_protein, L_rna, L_dna"]
    SUM --> UW["UncertaintyWeightedLoss<br/>dict of task losses → one scalar"]
    UW --> BP["loss.backward()"]
```

Model-side padding handling (wavelet transform, attention, Mamba state updates) follows a separate masking strategy documented in [Padding-Aware Masking Strategy](12-padding-aware-masking-strategy); the gate above is the loss-side complement of that design.

Sources: [train.py](scripts/train.py#L69-L72), [evaluate.py](scripts/evaluate.py#L97-L101), [dataset.py](scripts/dataset.py#L114-L128), [dataset.py](scripts/dataset.py#L80-L84), [dataset.py](scripts/dataset.py#L55-L77), [evaluate.py](scripts/evaluate.py#L121-L124)

## Integration in the Training Loop

Each training batch runs the model once, then iterates over the four tasks in fixed order (`TASKS = ["disorder", "protein", "rna", "dna"]`, [dataset.py](scripts/dataset.py#L17)), computing one ASL scalar per task with that task's γ pair read once per epoch from the config ([train.py](scripts/train.py#L57-L72)). The resulting `Dict[str, Tensor]` is handed to `criterion(task_losses)` — the `UncertaintyWeightedLoss` module ([train.py](scripts/train.py#L73)) — which collapses the four scalars into a single differentiable total (interface only here; mechanics in [Uncertainty-Based Task Weighting](15-uncertainty-based-task-weighting)).

Two optimizer-level details touch the loss module directly. Gradient clipping is applied over the **union of model and criterion parameters** ([train.py](scripts/train.py#L77-L79)), because the criterion owns learnable `log_sigma` parameters that receive gradients through the weighting step. Conversely, the criterion's parameters are placed in their own AdamW group with `weight_decay=0.0` ([train.py](scripts/train.py#L96-L100)) — decaying them would bias σ_t toward its initialization regardless of task losses, corrupting the learned balance.

Operationally, note that the γ exponents are **config-file-only**: the CLI override mechanism in `main()` covers `lr`, `weight_decay`, `batch_size`, `max_epochs`, and `patience` exclusively ([train.py](scripts/train.py#L200-L204)) — tuning γ⁻ requires editing the YAML (or supplying an alternative `--config`). The resolved configuration is persisted as `config_used.yaml` alongside checkpoints for provenance ([train.py](scripts/train.py#L210-L211)).

Sources: [train.py](scripts/train.py#L57-L79), [train.py](scripts/train.py#L96-L100), [train.py](scripts/train.py#L200-L211), [dataset.py](scripts/dataset.py#L17)

## Loss Reuse in Validation Monitoring

The same ASL implementation is invoked a second time in the validation pass: `collect_predictions(model, val_loader, device, gammas=cfg["loss"])` threads the whole `loss` config section through, recomputing the per-task ASL for every validation batch under identical γ values ([train.py](scripts/train.py#L112), [evaluate.py](scripts/evaluate.py#L97-L102)). These values land in the per-epoch `history` record as `val_task_loss`, alongside the σ trajectory — a loss-side observability channel for diagnosing per-task fit ([train.py](scripts/train.py#L114-L117)).

One precision detail for advanced users: the reported validation losses are averaged **per batch, not per residue** — `losses = {t: v / max(n_batches, 1) ...}` ([evaluate.py](scripts/evaluate.py#L110)) — so the mean validation loss is a batch-unweighted average of per-batch residue-means, and is sensitive to batch composition (variable protein lengths). It is a monitoring signal, not a comparable metric. Conversely, the test-time pass calls `collect_predictions` **without** `gammas`, so the ASL is never computed at test time; evaluation proceeds purely on pooled sigmoid probabilities and metrics ([train.py](scripts/train.py#L131-L140), [evaluate.py](scripts/evaluate.py#L82-L111)). The probability that inference consumes — `sigmoid(logits)` ([flexbind.py](models/flexbind.py#L64-L66)) — is exactly the `p` the loss modulates, keeping the training objective and the deployed decision function consistent.

Sources: [train.py](scripts/train.py#L112-L117), [evaluate.py](scripts/evaluate.py#L97-L111), [train.py](scripts/train.py#L131-L140), [flexbind.py](models/flexbind.py#L64-L66)

## Configuration Reference

The complete ASL surface in `configs/default_config.yaml`:

| Key | Type | Default | Effect | CLI override |
|---|---|---|---|---|
| `loss.gamma_pos` | `{task: float}` | `disorder: 0, protein: 0, rna: 0, dna: 0` | Positive-branch focusing exponent γ⁺; 0 disables positive down-weighting | none — YAML only |
| `loss.gamma_neg` | `{task: float}` | `disorder: 2, protein: 2, rna: 3, dna: 3` | Negative-branch focusing exponent γ⁻; larger values suppress easy negatives more aggressively | none — YAML only |
| `loss.init_sigma` | `float` | `1.0` | Initial σ_t for the weighting stage — owned by [Uncertainty-Based Task Weighting](15-uncertainty-based-task-weighting), carried in the same section | none — YAML only |

Both dictionaries must define all four tasks, since the training loop indexes `gp[t]` / `gn[t]` per task and the validation pass consumes the `loss` section as a whole dict ([train.py](scripts/train.py#L60), [evaluate.py](scripts/evaluate.py#L100-L101)). The function-level defaults (`gamma_pos=0.0, gamma_neg=2.0`) serve only direct/programmatic callers of `asymmetric_focal_loss`.

Sources: [default_config.yaml](configs/default_config.yaml#L21-L24), [train.py](scripts/train.py#L60), [evaluate.py](scripts/evaluate.py#L100-L101)

## Summary and Reading Path

The ASL is a compact but carefully hardened component: asymmetric focusing concentrates gradients on hard negatives while preserving full weight on rare positives, logit-space logs and dtype casts guarantee numerical robustness, the sentinel-gated validity mask makes the loss self-sufficient against padding and missing labels, and the per-task γ configuration encodes the domain insight that nucleic-acid binding warrants stronger negative suppression. The lifecycle diagram below consolidates where the loss is and is not computed:

```mermaid
flowchart LR
    A["train_one_epoch<br/>ASL per task → criterion → backward"] -->|"train_loss"| H["history, per epoch"]
    B["validation pass<br/>collect_predictions with gammas"] -->|"val_task_loss, batch mean"| H
    B -->|"sigmoid probabilities"| S["mean AUPR → checkpoint selection"]
    T["test pass<br/>collect_predictions without gammas"] -->|"probabilities only"| M["micro-averaged metrics<br/>ASL not computed at test time"]
```

To continue through the training-objective cluster: [Uncertainty-Based Task Weighting](15-uncertainty-based-task-weighting) explains how the four `L_t` scalars are combined and how σ_t is learned; [Task Branch Design](13-task-branch-design) covers the per-task heads that produce the logits this loss consumes; [Training Pipeline & Early Stopping](16-training-pipeline-and-early-stopping) places the loss within the full optimization and checkpoint-selection loop; and [Configuration Reference](7-configuration-reference) maps the complete `default_config.yaml` schema.
