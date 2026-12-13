

The Mixture-of-Experts (MoE) layer is the **core specialization mechanism** in UniDBind: after the three input views are fused into a shared representation, a bank of parallel feed-forward experts processes each residue position, and a learned router decides — per token — how much each expert contributes to the final representation. This page documents the `MoELayer` and `Expert` classes, the routing mathematics, the regularization that keeps routing healthy, and the hyperparameters that govern all of it. It assumes the reader is familiar with the fusion step described in [Gated Multi-View Fusion](10-gated-multi-view-fusion).

Sources: [model.py](mv_dbrpred/model.py#L1), [model.py](mv_dbrpred/model.py#L86-L114)

## Position in the Forward Pipeline

The MoE sits at the **center of the sequence pathway**, between view fusion and the context encoders. The fused representation `H` enters the MoE, and two artifacts leave it: the mixed expert output `Z`, which flows onward to the local/global context encoders and prediction heads, and the routing weight tensor `alpha`, which never touches the prediction heads — it is consumed exclusively by the routing regularizer and exposed for interpretability.

```mermaid
flowchart LR
    subgraph V["Three Input Views"]
        V1["ESM-2"] --> P1["proj_esm"]
        V2["PSSM"] --> P2["proj_pssm"]
        V3["Physchem"] --> P3["proj_phys"]
    end
    P1 --> F["GatedFusion"]
    P2 --> F
    P3 --> F
    F -- "H (B,L,d)" --> MOE["MoELayer"]
    MOE -- "Z (B,L,d)" --> LC["LocalContextEncoder"]
    MOE -. "alpha (B,L,K)" .-> REG["_routing_regularization"]
    LC -- "residual add" --> CE["SequenceContextEncoder"]
    CE -- "Z_ctx" --> HEADS["Prediction Heads"]
    REG -- "loss_route" --> TOTAL["Total Loss"]
```

Reading the diagram: solid arrows carry activations into the prediction path; the dashed arrow shows that `alpha` branches off into the auxiliary routing loss rather than the output heads. The exact forward sequence is `Z, alpha = self.moe(H)` at step 3 of `MultiViewMoEModel.forward`, immediately followed by residual local and transformer encoding (steps 3.5).

Sources: [model.py](mv_dbrpred/model.py#L444-L453), [model.py](mv_dbrpred/model.py#L583-L592)

## Expert Architecture

Each expert is a **position-wise feed-forward network with a 2× expansion bottleneck** and a terminal `LayerNorm`. The architecture is intentionally compact and identical across all experts — differentiation is not imposed architecturally; it emerges from training under the routing regularizer described below.

| Component | Specification | Purpose |
|---|---|---|
| Up-projection | `Linear(d → 2d)` | Expand into intermediate space |
| Activation | `GELU` | Smooth non-linearity |
| Regularization | `Dropout(p)` | Overfitting control (p=0.1 by default) |
| Down-projection | `Linear(2d → d)` | Project back to hidden space |
| Normalization | `LayerNorm(d)` | Stabilize expert output scale |

Parameter cost per expert is approximately `4d²` (ignoring LayerNorm), so a K-expert bank stores `4Kd²` parameters. With the production setting (`hidden_dim=256`, `K=3`), the expert bank holds roughly 786K parameters and each token incurs `≈4Kd²` multiply-accumulates.

Sources: [model.py](mv_dbrpred/model.py#L71-L84), [scripts/run_train.sh](scripts/run_train.sh#L14)

## The Sequence-Conditioned Router

The router is a **two-layer MLP with a GELU non-linearity** that maps a single token's fused vector directly to K logits, normalized by softmax into a probability distribution `alpha`. Two properties are architecturally deliberate and worth internalizing:

1. **Token-level granularity.** Routing decisions are made independently per residue position — the shape of `alpha` is `(B, L, K)`. There is no protein-level or window-level routing decision; each amino acid selects its own expert mixture.
2. **Sequence-only conditioning.** The router input is the fused sequence representation alone. The source comment is explicit: *"Routing network: sequence-conditioned (no privileged info)"*. Secondary-structure, SASA, and disorder annotations are deliberately excluded from routing so that inference never requires them; privileged data influences the model only through the distillation pathway described in [Privileged Information Distillation](14-privileged-information-distillation).

The full mixing operation is dense: all K expert outputs are stacked into `(B, L, d, K)` and combined as a weighted sum against `alpha.unsqueeze(-2)`:

```python
alpha = F.softmax(self.router(H), dim=-1)          # (B, L, K)
expert_outs = torch.stack([expert(H) for expert in self.experts], dim=-1)  # (B, L, d, K)
Z = (expert_outs * alpha.unsqueeze(-2)).sum(dim=-1)  # (B, L, d)
```

The module returns both `Z` and `alpha`, making the routing decision a first-class output of the model rather than an internal implementation detail.

Sources: [model.py](mv_dbrpred/model.py#L94-L114), [model.py](mv_dbrpred/model.py#L414-L418)

## Dense Soft Routing vs. Sparse Top-k

UniDBind implements **dense soft routing**: every expert evaluates every token, and contributions are weighted rather than selected. This contrasts with the sparse top-k paradigm common in large-scale MoE systems. The design trade-off is well matched to this problem's scale:

| Aspect | UniDBind (dense soft) | Sparse top-k MoE |
|---|---|---|
| Expert execution | All K experts per token | Only k selected experts per token |
| Compute per token | O(K · d²) | O(k · d²) |
| Gradient flow | Every expert receives gradients every step | Only selected experts update (needs straight-through or auxiliary tricks) |
| Routing collapse risk | Mitigated by load-balance loss (see below) | A primary failure mode requiring careful aux losses |
| Output continuity | Smooth, differentiable mixture | Discontinuous when expert selection flips |

> [!TIP]
> The `--topk` CLI argument (default `0`, meaning "all") is parsed in `train.py` but is **not wired into the `MultiViewMoEModel` constructor** — the model call site passes only the routing-loss hyperparameters. The shipped `MoELayer` contains no top-k selection code path at all, so routing is always dense regardless of this flag. Treat `topk` in older checkpoints or scripts as vestigial.

Sources: [model.py](mv_dbrpred/model.py#L109-L113), [train.py](mv_dbrpred/train.py#L78-L79), [train.py](mv_dbrpred/train.py#L147-L160)

## Routing Regularization: Balance and Entropy Control

Unregularized soft routers on imbalanced biological data tend toward two pathologies: **routing collapse** (one expert absorbs everything, degenerating the MoE into a single FFN) and **routing saturation** (uniform or extreme distributions that carry no mechanism-specific signal). The `_routing_regularization` method targets both simultaneously, computed only over mask-valid residue positions:

```mermaid
flowchart TB
    A["alpha (B, L, K)"] --> M["mask-valid positions"]
    M --> BAL["Load-Balance Term<br/>KL(mean expert usage ‖ uniform 1/K)"]
    M --> ENT["Entropy Term<br/>mean token entropy / log(K) → ratio ∈ [0,1]"]
    BAL --> SUM["loss_route = balance + 0.1 × |ratio − target|"]
    ENT --> SUM
    SUM -- "× route_loss_weight" --> TOT["Added to total training loss"]
```

The **load-balance term** computes the average routing distribution across all valid tokens, `mean_prob = (alpha * valid).sum(dim=(0,1)) / n_valid`, then penalizes its KL divergence from the uniform distribution `1/K`. This applies global pressure for experts to be used comparably. The **entropy term** is subtler: it measures the average per-token entropy of `alpha`, normalizes it by the maximum possible entropy `log(K)` to produce a ratio in `[0,1]`, and penalizes the absolute deviation from a configurable target — the code comment specifies *"neither too flat nor too sharp"*. A ratio near 1.0 means every token uses all experts equally (no specialization); near 0.0 means near-hard assignment (fragile routing). The default target of 0.6 sits in the middle, encouraging partial specialization.

> [!TIP]
> Watch the **effective weights** of the two regularization sub-terms. Internally, `loss_route = loss_balance + 0.1 × loss_entropy` (model.py L542), and `loss_route` itself is then scaled by `route_loss_weight` (default 0.1) in the total loss. With defaults, load balancing contributes with weight 0.1 while entropy targeting contributes only 0.01 — the entropy term is a gentle constraint, and if you observe near-uniform routing in `alpha` diagnostics, the first knob to examine is `route_entropy_target` and its internal 0.1 factor.

Note that the routing loss is computed in both training and evaluation modes — in eval it serves as a monitoring signal inside the returned losses dictionary, while gradients flow only during training.

Sources: [model.py](mv_dbrpred/model.py#L519-L542), [model.py](mv_dbrpred/model.py#L693-L716)

## Hyperparameter Reference

All MoE behavior is governed by four constructor arguments, exposed as CLI flags in `train.py`. Note the discrepancy between class-level defaults and CLI defaults — the CLI values are what govern actual training runs, including the reference configuration in `run_train.sh` (which sets `hidden_dim=256` and leaves expert count at the CLI default):

| Flag / Arg | CLI Default | Class Default | Effect |
|---|---|---|---|
| `--num_experts` | `3` | `4` (`MultiViewMoEModel.__init__`, `MoELayer`) | Number of parallel experts K |
| `--route_loss_weight` | `0.1` | `0.1` | Global scale of `loss_route` in the total loss |
| `--route_entropy_target` | `0.6` | `0.6` | Target normalized routing entropy ratio in [0,1] |
| `--topk` | `0` | — | Parsed but unused; dense routing is the only path |
| `--hidden_dim` (context) | `256` | `512` | Expert width d; expert params ≈ 4Kd² |
| `--dropout` (context) | `0.1` | `0.1` | Dropout inside each expert's FFN |

The `MultiViewMoEModel` wires these in at construction: the MoE is instantiated as `MoELayer(hidden_dim, num_experts, dropout)` between the fusion module and the context encoders, and the two routing-loss hyperparameters are stored as instance state consumed by `_routing_regularization`.

Sources: [train.py](mv_dbrpred/train.py#L77-L104), [model.py](mv_dbrpred/model.py#L420-L453), [scripts/run_train.sh](scripts/run_train.sh#L11-L17)

## Observing Routing Behavior

Because `alpha` is returned in the model's output dictionary alongside the logits, routing behavior is directly observable. The single-sequence inference path in `test.py` surfaces it explicitly: `predict_single` returns a dictionary containing `"alpha": pred["alpha"][0]` — the per-residue `(L, K)` routing matrix — together with residue and protein probabilities. This makes it straightforward to inspect whether specific residue contexts (e.g., charged clusters versus flexible loop regions) recruit different expert mixtures, which is the empirical basis for the *"Mechanism-aware"* framing in the module docstrings. No expert is assigned a fixed semantic label in code; any mechanistic interpretation must be derived from these routing diagnostics.

```mermaid
classDiagram
    class Expert {
        +Sequential net
        +forward(x) Tensor
    }
    class MoELayer {
        +ModuleList experts
        +Sequential router
        +forward(H) (Z, alpha)
    }
    class MultiViewMoEModel {
        +MoELayer moe
        +_routing_regularization(alpha, mask) Tensor
        +forward(batch) (outputs, losses)
    }
    MoELayer "1" o-- "K" Expert : owns
    MultiViewMoEModel *-- MoELayer : composes
    MultiViewMoEModel ..> MoELayer : reads alpha → loss_route
```

Sources: [model.py](mv_dbrpred/model.py#L599-L603), [test.py](mv_dbrpred/test.py#L74-L78), [model.py](mv_dbrpred/model.py#L1)

## Design Rationale Summary

The routing design encodes three deliberate constraints. First, **soft and dense over sparse and hard**: at this model's scale (≤ a few thousand proteins, `d=256`), the compute savings of top-k routing are irrelevant while its gradient-path and collapse problems are acute, so dense soft mixing is the robust choice — the `--topk 0` value in the production script confirms this operating point. Second, **sequence-only routing**: the router's isolation from privileged annotations keeps the deployed model fully sequence-computable, consistent with the inference contract documented in [Quick Start](2-quick-start), while privileged signals shape the representation through distillation instead. Third, **balanced-but-specialized routing**: the load-balance KL prevents collapse while the entropy-ratio target prevents the degenerate uniform solution, together steering experts toward distinct, partially-specialized functional niches.

For the downstream consumers of the MoE output, see [Local And Global Context Encoders](12-local-and-global-context-encoders); for how the routing loss combines with the other objective terms in the total loss, see [Training Loop And Optimization](17-training-loop-and-optimization); for a complete flag inventory of training scripts, see [Configuration And Scripts Reference](21-configuration-and-scripts-reference).
