
The **Dual Prediction Heads** are the terminal stage of UniDBind's `MultiViewMoEModel`: two parallel classification branches that convert the shared, context-refined trunk representation into predictions at two biologically distinct granularities — **residue-level binding-site logits** (which amino acids contact DNA) and **protein-level binding logits** (whether the protein binds DNA at all). This page explains the anatomy of both heads, the masked attention pooling that bridges them, how each head is wired to its own objective, and how their outputs are consumed by training and evaluation code. For the upstream machinery that produces the trunk representation, see [Local And Global Context Encoders](12-local-and-global-context-encoders).

Sources: [model.py](mv_dbrpred/model.py#L414-L478), [model.py](mv_dbrpred/model.py#L594-L603)

## Why Two Heads: The Dual-Granularity Problem
The dataset provides supervision at two levels simultaneously: each batch carries `y_res` (per-residue binary labels, shape `(B, L)`) and `y_prot` (per-protein binary labels, shape `(B,)`) inside the `Batch` dataclass. A single output tensor cannot serve both tasks — residue annotation requires a score at every position, while protein classification requires one score per sequence. The architecture resolves this with a **shared-trunk, dual-head** design: both heads read the same contextual representation `Z_ctx`, but they diverge in how that representation is summarized before the final linear projection.

Sources: [model.py](mv_dbrpred/model.py#L15-L30), [model.py](mv_dbrpred/model.py#L414-L419)

This design mirrors the dataset structure itself — UniDBind unifies *structured* and *disordered* DNA-binding proteins, and evaluation stratifies metrics by both prediction level and data track. The dual heads are therefore not an add-on but the structural expression of the unified prediction goal (protein-level and residue-level metrics are tracked separately throughout training and evaluation).

Sources: [metrics.py](mv_dbrpred/metrics.py#L75-L114), [evaluate_hybrid.py](mv_dbrpred/evaluate_hybrid.py#L29-L34)

## Architectural Anatomy of the Two Heads
Both heads are instantiated in `MultiViewMoEModel.__init__` under the "Prediction heads" section. The **residue head** (`self.res_head`) is applied independently at every sequence position, producing one logit per residue. The **protein head** (`self.prot_head`) is architecturally identical — a compact two-layer MLP — but it operates on a single pooled vector per protein rather than a per-position tensor. Between them sits `MaskedAttentionPooling`, a learned, mask-aware summarizer that compresses `(B, L, d)` into `(B, d)`.

Sources: [model.py](mv_dbrpred/model.py#L465-L478), [model.py](mv_dbrpred/model.py#L142-L160)

```mermaid
flowchart TB
    Z["Z_ctx — context-refined trunk<br/>(B, L, d)<br/>MoE ⊕ local CNN ⊕ transformer residuals"]
    Z --> RH["res_head<br/>Linear d→d/2 → GELU → Dropout → Linear d/2→1"]
    Z --> P["MaskedAttentionPooling<br/>learned attn scores, mask −inf, softmax"]
    P --> PV["pooled vector (B, d)"]
    PV --> PH["prot_head<br/>Linear d→d/2 → GELU → Dropout → Linear d/2→1"]
    RH --> RL["res_logits (B, L)<br/>per-residue binding logit"]
    PH --> PL["prot_logits (B,)<br/>per-protein binding logit"]
    RL -.->|"σ"| HR["Hierarchical consistency:<br/>|σ(prot) − max σ(res)|"]
    PL -.-> HR
```
The diagram above shows the dual-head topology: one trunk, two readers, and the consistency coupling that ties their outputs together during optimization.

Sources: [model.py](mv_dbrpred/model.py#L465-L478), [model.py](mv_dbrpred/model.py#L629-L633)

### Head Comparison

| Property | Residue head (`res_head`) | Protein head (`prot_head`) |
|---|---|---|
| Input | `Z_ctx` at every position `(B, L, d)` | Pooled vector `(B, d)` |
| Architecture | `Linear(d→d/2)` → GELU → Dropout → `Linear(d/2→1)` | `Linear(d→d/2)` → GELU → Dropout → `Linear(d/2→1)` |
| Output | `res_logits (B, L)` after `squeeze(-1)` | `prot_logits (B,)` after `squeeze(-1)` |
| Granularity | Per-residue (position-wise) | Per-protein (sequence-wise) |
| Target | `batch.y_res (B, L)` | `batch.y_prot (B,)` |
| Objective | Asymmetric Focal + 0.5·Dice + 0.3·OHEM | `BCEWithLogits` |

Sources: [model.py](mv_dbrpred/model.py#L465-L478), [model.py](mv_dbrpred/model.py#L618-L627)

> [!TIP]
> Both heads are deliberately *small* (two linear layers each) relative to the trunk. The architectural bet is that representation learning — fusion, expert routing, and context encoding — should happen upstream; the heads only need to read out a decision boundary from an already-refined representation.

## The Residue Head: Per-Position Binding Scoring
The residue head treats binding-site prediction as dense binary classification. Because `Z_ctx` already encodes local motif patterns (multi-scale CNN) and global dependencies (transformer), the head performs no additional context mixing — it applies the same MLP weights to every position independently. The wiring in `forward` is:

```python
res_logits = self.res_head(Z_ctx).squeeze(-1)    # (B, L)
```

Sources: [model.py](mv_dbrpred/model.py#L594-L595)

A critical subtlety is **padding masking**. Sequences in a batch are padded to a common length, so `res_logits` contains logits for invalid positions too. The head itself is mask-agnostic; masking is applied downstream — by the loss functions (focal, dice, and OHEM all receive the `mask` tensor and normalize over valid positions only) and by the metric accumulators (which index predictions with the boolean mask before aggregating).

Sources: [model.py](mv_dbrpred/model.py#L213-L230), [model.py](mv_dbrpred/model.py#L389-L408), [metrics.py](mv_dbrpred/metrics.py#L92-L98)

## The Protein Head: Masked Attention Pooling as the Bridge
The protein head cannot consume `(B, L, d)` directly — it needs one fixed-size summary per sequence. UniDBind uses **learned attention pooling** rather than mean or max pooling: a single linear layer scores each position, invalid positions are pushed to `-inf` before the softmax (so padding contributes exactly zero weight), and the pooled representation is the attention-weighted sum of position vectors.

Sources: [model.py](mv_dbrpred/model.py#L142-L160)

```python
scores = self.attn(Z).squeeze(-1)                     # (B, L)
scores = scores.masked_fill(~mask, float("-inf"))
weights = F.softmax(scores, dim=-1).unsqueeze(-1)     # (B, L, 1)
pooled = (Z * weights).sum(dim=1)                     # (B, d)
prot_logits = self.prot_head(pooled).squeeze(-1)      # (B,)
```

Sources: [model.py](mv_dbrpred/model.py#L596-L597)

This design has a precise information-flow consequence: the protein head sees the sequence only through the pooling distribution, so it must learn to concentrate attention on the most binding-indicative residues. In effect, the pooling weights act as a soft, differentiable detector of the binding region — the protein-level decision is derived from where the model "looks," not from an average over the whole sequence.

> [!TIP]
> Because `prot_logits` depends on the pooled vector, the two heads are coupled both by the shared trunk and by the pooling bottleneck. If you observe protein-level AUROC degrading while residue metrics stay healthy, inspect the attention scores (`self.pool.attn`) for entropy collapse — a flat or degenerate pooling distribution starves the protein head of signal.

## Shared Trunk, Separate Objectives
Each head is trained against its own loss, computed inside `MultiViewMoEModel.forward` and returned in the losses dictionary. The **residue objective** is a three-part composite — asymmetric focal loss, soft Dice loss, and online hard-example mining — combined as `loss_focal + 0.5·loss_dice + 0.3·loss_ohem`. The **protein objective** is plain binary cross-entropy with logits on `y_prot`. The design rationale for the imbalanced-residue weighting (binding residues are rare) is covered in [Imbalanced Loss Design](15-imbalanced-loss-design).

Sources: [model.py](mv_dbrpred/model.py#L618-L627)

Beyond independent objectives, the heads are explicitly **coupled** by a hierarchical consistency term: the sigmoid of the protein logit is penalized for deviating from the maximum valid sigmoid of the residue logits. This enforces the logical constraint that "a protein with a confident binding site should be a binding protein":

```python
res_probs = torch.sigmoid(res_logits)
max_res_prob, _ = (res_probs * mask.float()).max(dim=1)
prot_prob = torch.sigmoid(prot_logits)
loss_hier = (prot_prob - max_res_prob).abs().mean()
```

Sources: [model.py](mv_dbrpred/model.py#L629-L633)

The full coupling contract is summarized below:

| Loss term | Reads from | Applies to | Weight (train) | Notes |
|---|---|---|---|---|
| `loss_res` | `res_logits`, `y_res`, `mask` | Residue head | 1.0 | Focal + Dice + OHEM composite |
| `loss_prot` | `prot_logits`, `y_prot` | Protein head | 0.5 | Standard BCE-with-logits |
| `loss_hier` | both heads' sigmoids | Coupling | 0.2 | Max-residue vs protein probability |
| `loss_distill` | privileged branch logits → `res_logits` | Residue head (student) | 0.3 | Training only; see [Privileged Information Distillation](14-privileged-information-distillation) |
| `loss_route` | `alpha` | Trunk (regularizer) | `route_loss_weight` (0.1) | Not a head loss; see [Mixture-of-Experts Routing](11-mixture-of-experts-routing) |

Sources: [model.py](mv_dbrpred/model.py#L696-L704)

One implementation detail worth noting: the residue, protein, and hierarchical losses are computed **unconditionally** — the original `if self.training:` guard at the top of the loss block is commented out — so they are also computed in eval mode for monitoring, while the privileged distillation block remains gated behind `self.training`. Consequently the eval-mode total simplifies to `loss_res + loss_prot + w_route·loss_route + loss_hier` (no distillation term, no 0.5/0.2 re-weighting). The training-loop scripts simply average whichever loss keys the model returns.

Sources: [model.py](mv_dbrpred/model.py#L614-L617), [model.py](mv_dbrpred/model.py#L636), [model.py](mv_dbrpred/model.py#L714-L723), [train.py](mv_dbrpred/train.py#L29-L36)

## Output Contract and Downstream Consumption
The `forward` method returns two objects: an `outputs` dict (always available, used at inference) and a `losses` dict (used for optimization and monitoring). The prediction contract is:

| Key | Shape | Producer | Consumer |
|---|---|---|---|
| `res_logits` | `(B, L)` | Residue head on `Z_ctx` | Residue loss, residue metrics |
| `prot_logits` | `(B,)` | Protein head on pooled vector | Protein loss, protein metrics |
| `alpha` | `(B, L, K)` | MoE router (not a head) | Routing regularization, interpretability |

Sources: [model.py](mv_dbrpred/model.py#L557-L603)

During validation inside the training loop, both head outputs are passed through sigmoid and routed into separate `Accumulator` methods: `add_protein` extends flat lists of protein labels/probabilities, while `add_residue` filters each sample by the mask before appending valid positions. Both funnel into the same `_bin_metrics` function (AUROC, AUPRC, MCC, balanced accuracy, etc.) at threshold 0.5, but on disjoint prediction sets — this separation is what enables the residue-vs-protein and structure-vs-disorder stratified reporting described in [Residue And Protein Metrics](18-residue-and-protein-metrics).

Sources: [train.py](mv_dbrpred/train.py#L38-L45), [metrics.py](mv_dbrpred/metrics.py#L85-L114)

The standalone hybrid evaluation script preserves this contract and additionally exports per-protein artifacts: it collects `prot_prob`/`res_prob` per batch, records pid/subset per sample, and writes residue probability arrays and CSVs into `predictions/{structure|disorder}/{split}/` — the layout used for stratified cross-track analysis in [Stratified Cross-Track Evaluation](19-stratified-cross-track-evaluation).

Sources: [evaluate_hybrid.py](mv_dbrpred/evaluate_hybrid.py#L48-L89), [evaluate_hybrid.py](mv_dbrpred/evaluate_hybrid.py#L93-L107)

```mermaid
sequenceDiagram
    participant M as MultiViewMoEModel.forward
    participant T as train.py _evaluate / evaluate_hybrid
    participant A as Accumulator (metrics.py)
    M->>M: res_head(Z_ctx) → res_logits (B,L)
    M->>M: pool(Z_ctx, mask) → prot_head → prot_logits (B,)
    M->>T: outputs = {res_logits, prot_logits, alpha}
    T->>T: σ(res_logits), σ(prot_logits)
    T->>A: add_protein(y_prot, prot_prob, subset)
    T->>A: add_residue(y_res, res_prob, mask)
    A->>A: protein_metrics() / residue_metrics() / stratified_metrics()
```
This sequence traces one evaluation step: heads produce logits inside the model, the caller applies sigmoid, and the accumulator maintains the two granularities in separate channels before metric computation.

Sources: [evaluate_hybrid.py](mv_dbrpred/evaluate_hybrid.py#L48-L75), [metrics.py](mv_dbrpred/metrics.py#L75-L114)

## Alternative Head Variant (Defined, Not Wired)
The repository also contains `EnhancedResidueHead`, a deeper three-layer variant (`d → d → d/2 → d/4 → 1`) with LayerNorm at each stage and a skip projection from the input into the second layer. However, a code-archaeology check confirms the production `MultiViewMoEModel` instantiates the compact `nn.Sequential` head shown above; the enhanced variant is currently dead code with no instantiation anywhere in `model.py`. Treat it as an experimental scaffold for future ablations rather than part of the active architecture.

Sources: [model.py](mv_dbrpred/model.py#L282-L313), [model.py](mv_dbrpred/model.py#L465-L471)

A similar distinction applies to the auxiliary one-logit heads inside `PrivilegedBranch` (and its unused `EnhancedPrivilegedBranch` upgrade): those are *teacher* heads used only for logit distillation during training and are discarded at inference, whereas the dual heads documented here are the only predictors that persist to deployment.

Sources: [model.py](mv_dbrpred/model.py#L315-L359), [model.py](mv_dbrpred/model.py#L480-L485)

## Where to Go Next
- The distillation pathway that shapes the residue head during training (teacher–student coupling with the structure/disorder branches): [Privileged Information Distillation](14-privileged-information-distillation)
- The mathematical rationale behind the asymmetric focal, Dice, and OHEM terms attached to the residue head: [Imbalanced Loss Design](15-imbalanced-loss-design)
- A dedicated treatment of the head-coupling term introduced above: [Hierarchical Consistency Loss](16-hierarchical-consistency-loss)
- How the two heads' predictions translate into the reported metric suite: [Residue And Protein Metrics](18-residue-and-protein-metrics)
