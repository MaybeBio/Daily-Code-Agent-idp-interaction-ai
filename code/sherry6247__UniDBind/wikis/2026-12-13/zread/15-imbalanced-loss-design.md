

DNA-binding residues are a small minority of any protein sequence — typically a low single-digit percentage — so a naive per-residue binary cross-entropy is dominated by easy negatives and collapses into predicting "non-binding everywhere." This page explains how UniDBind's `MultiViewMoEModel` attacks that imbalance through a **three-mechanism composite residue loss**: asymmetric focal re-weighting, region-overlap (Dice) optimization, and online hard example mining (OHEM). We also document which imbalance knobs in the codebase are actually wired into training and which are dormant, since that distinction determines what you can safely tune.

All loss computation lives in `mv_dbrpred/model.py`; the training script only consumes the returned loss dictionary. That architectural choice — losses computed *inside* the model's forward pass rather than in the training loop — means the exact imbalance strategy is inseparable from the model definition.

Sources: [model.py](mv_dbrpred/model.py#L414-L418), [train.py](mv_dbrpred/train.py#L184-L186)

## Why Plain BCE Fails, and the Three-Pronged Answer

At the residue level, the positive class (binding residues) can be outnumbered 100:1 or worse. Standard BCE with a masked mean treats every non-binding residue as an equally valuable training signal, so the optimizer maximizes accuracy by pushing all probabilities toward zero — AUROC degrades silently while accuracy looks healthy. UniDBind counters this with three complementary mechanisms, each attacking imbalance from a different angle:

```mermaid
flowchart TD
    P["Imbalance problem:<br/>binding residues ≪ non-binding residues"] --> A["Asymmetric Focal Loss<br/>(example re-weighting)"]
    P --> B["Dice Loss<br/>(region overlap objective)"]
    P --> C["OHEM<br/>(hard-negative sample selection)"]
    A --> D["loss_res = focal + 0.5·dice + 0.3·ohem"]
    B --> D
    C --> D
    D --> T["Total loss<br/>(× 1.0 weight)"]
    T --> U["Protein BCE × 0.5"]
    T --> V["Distillation × 0.3"]
    T --> W["Routing reg × 0.1"]
    T --> X["Hierarchical consistency × 0.2"]
```

The three components are not redundant: focal loss reshapes the *per-example gradient magnitude*, Dice optimizes an *aggregate set-overlap* that is mathematically insensitive to the number of true negatives, and OHEM *discards* the easiest negatives entirely by selecting only the top-k hardest ones. Together they form the `loss_res` term, which carries the full 1.0 weight in the total loss — the largest of any single component.

Sources: [model.py](mv_dbrpred/model.py#L618-L622), [model.py](mv_dbrpred/model.py#L700-L704)

## Asymmetric Focal Loss: Unequal Focusing per Class

The `AsymmetricFocalLoss` class applies **asymmetric focusing** — different γ exponents for positives and negatives — plus a **probability clipping** trick on the negative side:

```python
class AsymmetricFocalLoss(nn.Module):
    def __init__(self, gamma_pos=2.0, gamma_neg=4.0, clip=0.05):
        ...

    def forward(self, logits, targets, mask):
        probs = torch.sigmoid(logits)
        pos_part = targets * (1 - probs) ** self.gamma_pos * F.logsigmoid(logits)
        neg_probs = (probs + self.clip).clamp(max=1.0)
        neg_part = (1 - targets) * neg_probs ** self.gamma_neg * F.logsigmoid(-logits)
        loss = -(pos_part + neg_part)
        loss = (loss * mask.float()).sum() / mask.float().sum().clamp(min=1.0)
        return loss
```

Conceptually, each term multiplies the standard BCE by a modulation factor that decays as the model becomes confident: positives are down-weighted by `(1−p)^2` once predicted well, and negatives by `(p+0.05)^4` once pushed toward zero. Two design choices matter for an advanced reader. First, `gamma_neg = 4.0` is *double* `gamma_pos = 2.0` — the loss suppresses negative examples far more aggressively than positive ones, which is the correct direction when positives are the scarce class you cannot afford to ignore. Second, the `clip = 0.05` shifting means a highly-confident negative (p ≈ 0) has its modulation factor floored at `0.05^4 = 6.25×10⁻⁶`, effectively zeroing its gradient contribution rather than merely shrinking it — a stronger suppression than plain focal loss provides. The final masked-mean normalization over valid positions ensures padded regions contribute nothing.

| Parameter | Default | Role | Imbalance effect |
|---|---|---|---|
| `gamma_pos` | 2.0 | Focusing exponent on positives | Mildly down-weights well-classified binding residues |
| `gamma_neg` | 4.0 | Focusing exponent on negatives | Strongly down-weights well-classified non-binding residues |
| `clip` | 0.05 | Probability shift before negative focusing | Hard-floors easy-negative gradient contribution near zero |
| Normalization | masked mean | Divides by count of valid positions | Padded positions excluded from both numerator and denominator |

Sources: [model.py](mv_dbrpred/model.py#L203-L230)

## Dice Loss: Optimizing Overlap Instead of Per-Position Error

The `DiceLoss` complements focal loss by changing the *objective geometry*: instead of summing per-position errors, it maximizes the overlap between the predicted positive set and the ground-truth positive set:

```python
def forward(self, logits, targets, mask):
    probs = torch.sigmoid(logits) * mask.float()
    targets = targets.float() * mask.float()
    intersection = (probs * targets).sum()
    if self.square_denominator:
        denominator = (probs ** 2).sum() + (targets ** 2).sum()
    else:
        denominator = probs.sum() + targets.sum()
    dice = (2 * intersection + self.smooth) / (denominator + self.smooth)
    return 1 - dice
```

The critical property is that the denominator's true-positive term (`targets²`) is fixed per batch — only predicted mass appears in the numerator and the `probs²` term. Consequently, a model that predicts nothing scores Dice = 0 loss = 1 (maximally penalized), while the vast population of true negatives influences the loss *only* through predicted probability mass leaking onto them. This makes Dice inherently **imbalance-immune**: it behaves like a soft F1-score on the positive class. The `square_denominator=True` configuration is the squared variant (Milletari et al. style), which produces smoother gradients for small overlap regions, and `smooth=1.0` guards against division instability on batches with few positives. Note that sums are computed over the *entire batch* — Dice is a batch-level, not per-sample, objective.

Sources: [model.py](mv_dbrpred/model.py#L232-L250)

## Online Hard Example Mining: Budgeted Negative Selection

The `ohem_loss` function is the most surgical of the three mechanisms — it does not re-weight, it *removes*. All positive examples survive; negatives are ranked by their individual BCE value and only the top 30% hardest are kept:

```python
def ohem_loss(logits, targets, mask, top_k_ratio=0.3):
    bce = F.binary_cross_entropy_with_logits(logits, targets.float(), reduction='none')
    bce = bce * mask.float()
    pos_mask = (targets == 1) & mask
    pos_loss = (bce * pos_mask.float()).sum()
    neg_mask = (targets == 0) & mask
    neg_losses = bce[neg_mask]
    k = max(int(neg_losses.numel() * top_k_ratio), pos_mask.sum().item())
    hard_neg_loss, _ = neg_losses.topk(min(k, neg_losses.numel()))
    total = pos_loss + hard_neg_loss.sum()
    count = pos_mask.sum() + hard_neg_loss.numel()
    return total / count.clamp(min=1.0)
```

The subtle design element is the **hard-negative budget floor**: `k = max(0.3 × N_neg, N_pos)` guarantees the mined negative set is never smaller than the positive set. Without this floor, a batch with very few negatives (e.g., a protein that is almost entirely binding residues) could yield `k < N_pos`, flipping the effective class ratio in the *wrong* direction. The normalization by `N_pos + k` (rather than all valid positions) means the retained examples each carry roughly the gradient weight they would have in a balanced mini-problem — easy negatives are not just silenced, they no longer dilute the mean.

> [!TIP]
> The OHEM `k` floor (`max(top_k_ratio·N_neg, N_pos)`) is an easy-to-miss invariant: it enforces a minimum 1:1 negative-to-positive ratio *after* mining, so the mechanism can never accidentally over-correct imbalance into positive dominance. If you retune `top_k_ratio`, keep this floor in mind — lowering it below `N_pos` is silently prevented by the `max()`.

Sources: [model.py](mv_dbrpred/model.py#L389-L408)

## The Composite Residue Loss and Total Loss Composition

The three mechanisms are instantiated once in the model constructor and combined linearly in the forward pass:

```python
self.asym_focal = AsymmetricFocalLoss()
self.dice_loss = DiceLoss()
...
loss_focal = self.asym_focal(res_logits, batch.y_res, mask)
loss_dice = self.dice_loss(res_logits, batch.y_res, mask)
loss_ohem = ohem_loss(res_logits, batch.y_res, mask, top_k_ratio=0.3)
loss_res = loss_focal + 0.5 * loss_dice + 0.3 * loss_ohem
```

The 1.0 / 0.5 / 0.3 weighting makes focal loss the primary gradient driver, with Dice and OHEM acting as corrective signals. An important implementation detail: these three lines execute **unconditionally** — the `if self.training:` guard appears only later around the distillation block (its earlier placement is commented out). This means validation loss uses the identical composite formula, so train/val `loss_res` values are directly comparable in logs. The total loss weights each component as follows:

| Component | Weight | Conditional on training? |
|---|---|---|
| `loss_res` (focal + 0.5·dice + 0.3·ohem) | 1.0 | No — always computed |
| `loss_prot` (plain BCE) | 0.5 | No — always computed |
| `loss_distill` (rep + logit + 0.1·contrastive) | 0.3 | Yes — `self.training` |
| `loss_route` (routing regularization) | `route_loss_weight` = 0.1 | No |
| `loss_hier` (hierarchical consistency) | 0.2 | No |

The per-part decomposition is exposed as a dictionary of named scalars (`loss`, `loss_res`, `loss_prot`, ...) so the training loop can log and backpropagate `losses['loss']` directly under mixed-precision autocast, with gradient clipping at norm 1.0 stabilizing the spiky gradients that focal/OHEM selection can produce.

Sources: [model.py](mv_dbrpred/model.py#L487-L489), [model.py](mv_dbrpred/model.py#L614-L633), [model.py](mv_dbrpred/model.py#L696-L723), [train.py](mv_dbrpred/train.py#L183-L195)

## Protein-Level Loss: Where Imbalance Is *Not* Explicitly Handled

Instructive asymmetry in the design: the protein-level head uses plain `F.binary_cross_entropy_with_logits(prot_logits, batch.y_prot.float())` with no positive weighting at all — even though dataset-level protein imbalance exists (non-binding proteins outnumber binding ones in typical DBR corpora). Instead, the protein head receives its balancing signal *indirectly* through `loss_hier`, an L1 consistency term pulling `sigmoid(prot_logits)` toward the maximum masked residue probability, which propagates the carefully-balanced residue-level signal upward into the protein decision. The full mechanics of that coupling belong to [Hierarchical Consistency Loss](16-hierarchical-consistency-loss); for this page the takeaway is that UniDBind deliberately concentrates explicit imbalance correction at the residue level and lets structural coupling handle the protein level, rather than duplicating re-weighting logic in two places.

Sources: [model.py](mv_dbrpred/model.py#L624-L633)

## Dormant Knobs and Inference-Side Compensation

A precision-oriented reading of the repository reveals imbalance-related controls that are **present but not wired**. The CLI parses `--struct_pos_boost`, `--res_pos_weight`, and `--prot_pos_weight` ("Global positive-class weight for residue/protein BCEWithLogits"), but the `MultiViewMoEModel` constructor call never forwards them, and no code path reads them afterward. Similarly, the model defines a `_compute_pos_weight` helper — a per-batch dynamic weight of `n_neg/n_pos` clamped at 50.0 to prevent gradient explosion — but it is never invoked anywhere in the forward pass. Neither `scripts/run_train.sh` nor `evaluate_hybrid.py` references any of these flags.

| Knob | Declared at | Status | Actual imbalance role |
|---|---|---|---|
| `AsymmetricFocalLoss(gamma_pos=2, gamma_neg=4, clip=0.05)` | model.py L207 | **Active** (weight 1.0) | Primary per-example re-weighting |
| `DiceLoss(square_denominator=True)` | model.py L234 | **Active** (weight 0.5) | Region-overlap objective |
| `ohem_loss(top_k_ratio=0.3)` | model.py L621 | **Active** (weight 0.3) | Hard-negative selection |
| `--res_pos_weight`, `--prot_pos_weight` | train.py L87–L90 | **Dormant** — parsed, never forwarded | None |
| `--struct_pos_boost` | train.py L86 | **Dormant** — parsed, never forwarded | None |
| `_compute_pos_weight` (dynamic weight, clamp 50) | model.py L545–L552 | **Dormant** — defined, never called | None |
| `_best_threshold` MCC sweep (`--auto_thr_on_val`) | evaluate_hybrid.py L168–L180 | **Active at eval** | Post-hoc decision threshold tuning |

> [!TIP]
> If you need weighted BCE (e.g., to make protein-level training sensitive to protein-class imbalance), the infrastructure is half-built: wire `_compute_pos_weight` into the protein BCE's `pos_weight=` argument and forward the CLI flags through the constructor. As shipped, the only *inference-time* imbalance compensation is the threshold sweep in `evaluate_hybrid.py`, which scans 99 thresholds on the validation split and picks the MCC-optimal one — compensating for skewed predicted probabilities after training rather than during it.

Sources: [train.py](mv_dbrpred/train.py#L86-L90), [train.py](mv_dbrpred/train.py#L147-L160), [model.py](mv_dbrpred/model.py#L544-L552), [scripts/run_train.sh](scripts/run_train.sh#L4-L17), [evaluate_hybrid.py](mv_dbrpred/evaluate_hybrid.py#L168-L180), [evaluate_hybrid.py](mv_dbrpred/evaluate_hybrid.py#L281-L296), [test.py](mv_dbrpred/test.py#L88)

## Summary: The Loss Design in One View

The imbalance strategy follows a clear architectural philosophy: **fix the objective, not the sampling**. There is no oversampling, no class-balanced sampler, and no weighted BCE in the active path — all correction happens inside the loss functions themselves, where focal re-weighting handles gradient dominance, Dice handles set-level overlap, and OHEM handles curriculum-free hard mining. This keeps the data pipeline untouched and makes the residue-level behavior reproducible from three numbers (`gamma_neg=4.0`, `clip=0.05`, `top_k_ratio=0.3`) plus two mixture weights. When you tune this system, remember that the three mechanisms interact multiplicatively in gradient space: aggressive focal clipping already silences easy negatives, so raising OHEM's aggressiveness yields diminishing returns, while *lowering* the Dice weight is often the safer experiment since Dice's batch-level normalization can conflict with OHEM's per-batch variable normalization.

Sources: [model.py](mv_dbrpred/model.py#L618-L622), [model.py](mv_dbrpred/model.py#L700-L704)

## Where to Go Next

To understand how the protein head receives its balanced signal from the residue head, continue with [Hierarchical Consistency Loss](16-hierarchical-consistency-loss). For how the privileged branches (SS/SASA and disorder) contribute the distillation term summarized in the weight table above, see [Privileged Information Distillation](14-privileged-information-distillation). For the training loop mechanics — AMP scaling, gradient clipping, early stopping — that wrap these losses, see [Training Loop And Optimization](17-training-loop-and-optimization). Finally, to see how the imbalance-aware training translates into evaluation behavior (threshold selection, AUROC/AUPRC trade-offs), continue to [Residue And Protein Metrics](18-residue-and-protein-metrics) and [Stratified Cross-Track Evaluation](19-stratified-cross-track-evaluation).