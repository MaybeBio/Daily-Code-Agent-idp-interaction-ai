

UniDBind predicts DNA-binding at two granularities simultaneously: per-residue probabilities and per-protein probabilities. The **Hierarchical Consistency Loss** (`loss_hier`) is a label-free regularizer that binds these two prediction levels into a coherent hierarchy, enforcing that a protein-level prediction never drifts away from the strongest residue-level evidence within that protein. This page explains the loss's rationale, exact formulation, implementation anatomy, and its role in the total training objective. Related but separate mechanisms — labeled per-level losses ([Imbalanced Loss Design](15-imbalanced-loss-design)), privileged-branch distillation ([Privileged Information Distillation](14-privileged-information-distillation)), and routing regularization ([Mixture-of-Experts Routing](11-mixture-of-experts-routing)) — are covered on their own pages.

Sources: [model.py](mv_dbrpred/model.py#L557-L633), [model.py](mv_dbrpred/model.py#L414-L418)

## The Two-Head Hierarchy and Its Consistency Contract

The model produces both predictions from the same context-encoded representation `Z_ctx`, but through two independent heads. The **residue head** maps `Z_ctx` directly to per-position logits, while the **protein head** first collapses the sequence via `MaskedAttentionPooling` into a single vector before emitting one logit. Biologically, these levels obey an "OR" contract: a protein is a DNA-binding protein if and only if it contains at least one DNA-binding residue, so the natural aggregation from residue evidence to protein evidence is a **max** over residue probabilities. The hierarchical consistency loss operationalizes this contract: it penalizes any gap between the protein-level probability and the maximum masked residue probability.

```mermaid
flowchart TB
    Z["Z_ctx — (B, L, d)<br/>shared context-encoded representation"]
    Z --> RH["res_head"]
    Z --> Pool["MaskedAttentionPooling<br/>(attention over valid positions)"]
    RH --> RL["res_logits — (B, L)"]
    Pool --> PH["prot_head"]
    RL --> RP["sigmoid → res_probs — (B, L)"]
    PH --> PL["prot_logits — (B,)"]
    RP --> MMAX["masked max over L<br/>max_res_prob — (B,)"]
    PL --> PP["sigmoid → prot_prob — (B,)"]
    MMAX --> L1["| prot_prob − max_res_prob |<br/>L1 distance per protein"]
    PP --> L1
    L1 --> MEAN["batch mean → loss_hier"]
```

Sources: [model.py](mv_dbrpred/model.py#L594-L597), [model.py](mv_dbrpred/model.py#L466-L478), [model.py](mv_dbrpred/model.py#L142-L160)

## Mathematical Formulation

For a batch of `B` proteins with sequence length `L` and validity mask `mask`, the loss is:

$$\mathcal{L}_{\text{hier}} = \frac{1}{B}\sum_{i=1}^{B} \Big| \sigma(z^{(i)}_{\text{prot}}) - \max_{j \in \text{valid}(i)} \sigma(z^{(i,j)}_{\text{res}}) \Big|$$

Two details in this formulation are deliberate. First, `res_probs` is element-wise multiplied by `mask.float()` **before** the max, which zeroes every padded position so padding can never win the max — critical because batches are collated to `max_len` and most sequences are shorter. Second, the deviation is measured with an **L1 (absolute) distance** rather than L2: the gradient magnitude is constant regardless of how large the gap is, making the regularizer robust to outlier proteins with extreme head disagreement, and it penalizes over-confidence and under-confidence symmetrically (the protein head claiming binding with no residue support, or a confidently-binding residue being contradicted by a low protein probability).

Sources: [model.py](mv_dbrpred/model.py#L629-L633), [model.py](mv_dbrpred/model.py#L576)

## Implementation Anatomy

The loss lives inside `MultiViewMoEModel.forward`, just four lines after the two heads fire. The pipeline is compact and every intermediate tensor has a clear role, summarized below. Because the whole computation is built from `sigmoid`, `mul`, `max`, `abs`, and `mean`, it is fully differentiable and participates in backpropagation like any other loss term.

| Step | Operation | Tensor | Shape | Code location |
|---|---|---|---|---|
| 1 | Residue logits from head | `res_logits` | `(B, L)` | [model.py](mv_dbrpred/model.py#L595) |
| 2 | Protein logits from pooled vector | `prot_logits` | `(B,)` | [model.py](mv_dbrpred/model.py#L596-L597) |
| 3 | Sigmoid on residue logits | `res_probs` | `(B, L)` | [model.py](mv_dbrpred/model.py#L630) |
| 4 | Mask + max over sequence axis | `max_res_prob` | `(B,)` | [model.py](mv_dbrpred/model.py#L631) |
| 5 | Sigmoid on protein logits | `prot_prob` | `(B,)` | [model.py](mv_dbrpred/model.py#L632) |
| 6 | L1 distance, batch mean | `loss_hier` | scalar | [model.py](mv_dbrpred/model.py#L633) |

The module-interaction view below shows where the term sits relative to the rest of the forward pass — notably, it depends on **neither the ground-truth labels** (`y_res`, `y_prot`) **nor the privileged branches** nor the routing weights, making it the only purely cross-head coupling in the objective.

```mermaid
flowchart LR
    subgraph Forward["MultiViewMoEModel.forward"]
        V["View projection +<br/>GatedFusion + MoE +<br/>context encoders"] --> Z[Z_ctx]
        Z --> RH[res_head] --> RL[res_logits]
        Z --> P[MaskedAttentionPooling + prot_head] --> PL[prot_logits]
        RL & PL --> HIER["loss_hier<br/>(always computed)"]
    end
    subgraph Objective["Total loss"]
        HIER -->|"× 0.2 (train) / × 1.0 (eval report)"| TOTAL["loss"]
    end
```

> [!TIP]
> The `max` in step 4 has a sparse subgradient: gradient flows only to the single argmax residue of each protein. `loss_hier` therefore acts as a per-protein "top-residue calibrator" — it adjusts the one most-confident residue position and the protein logit, leaving all other residue predictions untouched by this term.

Sources: [model.py](mv_dbrpred/model.py#L629-L633), [model.py](mv_dbrpred/model.py#L594-L597), [model.py](mv_dbrpred/model.py#L599-L612)

## Position in the Total Training Objective

`loss_hier` enters the aggregate objective with a **hard-coded weight of 0.2** during training, alongside the residue loss (weight 1.0), protein BCE (0.5), privileged distillation (0.3), and routing regularization (`--route_loss_weight`, default 0.1). There is no CLI flag to tune the hierarchy weight — unlike distillation temperature and routing weights, which are exposed in the argument parser — so adjusting it requires editing `model.py` directly. The table below compares the term against its siblings to clarify its unique role: it is the only loss that couples the two prediction granularities, and the only one besides distillation that carries no direct label supervision.

| Loss term | What it couples | Supervision source | Train weight | Computed when |
|---|---|---|---|---|
| `loss_res` (focal + dice + OHEM) | residues ↔ residue labels | `y_res` | 1.0 | always |
| `loss_prot` (BCE) | protein ↔ protein label | `y_prot` | 0.5 | always |
| `loss_distill` (rep + logit + contrast) | main trunk ↔ privileged branches | SS/SASA/disorder features | 0.3 | training only |
| `loss_route` | expert usage statistics ↔ entropy/load targets | self-regularization | `--route_loss_weight` (0.1) | always |
| **`loss_hier`** | **protein head ↔ residue head** | **self-consistency (label-free)** | **0.2** | **always** |

Sources: [model.py](mv_dbrpred/model.py#L696-L713), [model.py](mv_dbrpred/model.py#L691-L694), [train.py](mv_dbrpred/train.py#L99-L104)

A subtle asymmetry exists between training and evaluation aggregation. Because `loss_hier` is computed **outside** the `if self.training:` guard (unlike the privileged distillation losses, which are zeroed and gated behind it), it is always present in the returned `losses` dictionary. During training it contributes at weight 0.2 to the total; in eval mode, the reported total applies it at **full weight 1.0** alongside the unweighted per-level losses. This affects only monitored loss curves — evaluation runs under `torch.no_grad()`, so no gradient is produced.

> [!TIP]
> When comparing `train` vs `val` **total** loss values in logs, remember the hierarchy term is weighted 0.2 on the training side but 1.0 on the validation side — part of any systematic train/val total-loss gap comes from this asymmetry, not from overfitting. The per-term `loss_hier` entries themselves are always the raw, unweighted values, so compare those directly instead.

Sources: [model.py](mv_dbrpred/model.py#L629-L633), [model.py](mv_dbrpred/model.py#L636), [model.py](mv_dbrpred/model.py#L714-L723), [train.py](mv_dbrpred/train.py#L29)

## Behavioral Properties and Trade-offs

Understanding what the loss does in the extremes helps predict training behavior. For a **confidently negative protein** (no true binding residues), consistency pushes the maximum residue probability toward the protein probability — effectively suppressing spurious high-confidence residue calls once the protein head has committed to "non-binding." For a **positive protein**, it forces the protein head to respect the strongest residue evidence, preventing the pooled global view from diluting a single strong binding site. The term is **track-agnostic**: it applies identically to structure-annotated and disorder-annotated subsets, which matters because disordered binders lack the structural cues available to the privileged distillation path.

| Property | Benefit | Caveat |
|---|---|---|
| Label-free self-consistency | adds regularization "for free", uniform across both dataset tracks | cannot distinguish *correct* agreement from *jointly wrong* agreement |
| L1 distance | constant gradient, outlier-robust | near-zero gaps give gradient magnitude independent of error size (no annealing effect) |
| Differentiable max | directly targets the decisive residue | gradient is sparse — slow to fix a protein whose top-2 residues disagree |
| Mask-aware max | immune to padding artifacts | an all-masked (degenerate) sample would target `prot_prob → 0` |
| Hard-coded 0.2 weight | stable, predictable influence | not tunable from `run_train.sh`; requires code change |

Sources: [model.py](mv_dbrpred/model.py#L629-L633), [model.py](mv_dbrpred/model.py#L645-L684), [scripts/run_train.sh](scripts/run_train.sh#L4-L17)

## Monitoring the Term in Practice

Both the training loop and the validation evaluator accumulate every key of the `losses` dictionary — including `loss_hier` — per step and average them per epoch, so the term's trajectory is observable without any extra instrumentation. In the training loop this happens via the generic per-key accumulation after each backward pass; during validation, `_evaluate` collects the same dictionary under `torch.no_grad()` and averages over batches. Watching `loss_hier` specifically is diagnostic: a persistently high value indicates the two heads have divergent calibration (often a symptom of the attention pooling under-weighting the true binding region), whereas a value collapsing to near zero early in training may indicate the heads are co-adapting too tightly and the consistency constraint has stopped providing signal. The ultimate quality of the two levels should still be judged by the dedicated metrics ([Residue And Protein Metrics](18-residue-and-protein-metrics)), which are computed independently of this loss.

Sources: [train.py](mv_dbrpred/train.py#L197-L199), [train.py](mv_dbrpred/train.py#L26-L36), [train.py](mv_dbrpred/train.py#L47)

## Summary and Where to Go Next

The hierarchical consistency loss is a four-line but architecturally significant component: it is the only mechanism that directly ties the protein-level and residue-level prediction hierarchies together, using masked max-pooling semantics that mirror the biological "any binding residue ⇒ binding protein" rule, an outlier-robust L1 distance, and a fixed 0.2 training weight. It complements — rather than replaces — the labeled per-level losses and the label-driven privileged distillation.

To continue the Deep Dive in a logical order:

- Understand the two heads this loss connects: [Dual Prediction Heads](13-dual-prediction-heads)
- See the sibling loss terms with full label treatment: [Imbalanced Loss Design](15-imbalanced-loss-design)
- Follow how all terms flow through one optimization step: [Training Loop And Optimization](17-training-loop-and-optimization)
- Review how the two levels are scored at test time: [Residue And Protein Metrics](18-residue-and-protein-metrics)