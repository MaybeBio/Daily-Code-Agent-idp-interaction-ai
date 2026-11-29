

FlexBind trains **four prediction tasks simultaneously** — intrinsically disordered region (IDR) identification plus protein-, RNA-, and DNA-binding residue prediction — from a single shared trunk with independently parameterized task branches. Each task produces its own loss, and those losses differ systematically in scale (label imbalance, per-task focal-loss hyperparameters, and valid-residue counts all differ). This page explains how FlexBind balances them not with hand-tuned static weights, but with **learned homoscedastic uncertainty** (Kendall et al., 2018): a tiny learnable parameter per task that continuously re-scales its loss during optimization. You will learn the mathematical formulation, the implementation (`UncertaintyWeightedLoss`), the training-loop integration (including the subtle zero-weight-decay rule), and how σ values are monitored and persisted.

## Why Four Losses Need an Arbiter

The four tasks are structurally symmetric — each owns a full `TaskBranch` (RWSA → CAA → dual-stream fusion → Mamba blocks → MLP) — but their *optimization signals are not*. RNA- and DNA-binding use a stronger negative-focus exponent (`gamma_neg = 3`) than disorder and protein binding (`gamma_neg = 2`), and the per-task valid-residue counts differ because every protein is not annotated for every task. A naïve sum of the four focal losses would let whichever task happens to have the largest raw loss magnitude dominate gradients early in training, potentially starving the others.

| Task | Output semantics | `gamma_neg` (default config) | Notes for weighting |
|---|---|---|---|
| `disorder` | Per-residue IDR probability | 2 | Typically dense labels across all residues |
| `protein` | Protein-binding residue probability | 2 | |
| `rna` | RNA-binding residue probability | 3 | Larger negative-focus → different loss scale |
| `dna` | DNA-binding residue probability | 3 | Larger negative-focus → different loss scale |

The focal-loss terms themselves are covered in [Asymmetric Focal Loss](12-asymmetric-focal-loss); here we treat each $L_t$ as an opaque per-task scalar and focus entirely on how the four scalars are combined. The task constants are defined centrally in the model module, and the `TaskBranch` dictionary is built per task from the same config values:

```python
TASKS = ("disorder", "protein", "rna", "dna")   # IDR identification + protein/RNA/DNA binding
...
self.branches = nn.ModuleDict({
    t: TaskBranch(d_plm, d2, n_mamba=n_mamba, d_state=d_state, d_conv=d_conv,
                  expand=expand, head_hidden=head_hidden, dropout=dropout,
                  use_fused_kernel=use_fused_kernel)
    for t in self.tasks
})
```

Sources: [losses.py](/models/losses.py#L1-L2), [flexbind.py](/models/flexbind.py#L9), [flexbind.py](/models/flexbind.py#L36-L41), [default_config.yaml](/configs/default_config.yaml#L24-L25)

The following concept diagram shows the complete weighting data path: each branch emits logits, each logit tensor is scored by its own asymmetric focal loss, and the four scalars enter `UncertaintyWeightedLoss`, which owns the learnable `log_sigma` vector and collapses everything into a single scalar that drives backpropagation.

```mermaid
graph TB
    subgraph Shared["Shared trunk"]
        SH["MultiScaleComplexRepresentation<br/>(complex Morlet CWT + 1x1 convs)"]
    end
    SH --> B1 & B2 & B3 & B4
    subgraph Branches["Independent task branches"]
        B1["disorder branch"] --> L1["logits_disorder"]
        B2["protein branch"] --> L2["logits_protein"]
        B3["rna branch"] --> L3["logits_rna"]
        B4["dna branch"] --> L4["logits_dna"]
    end
    L1 --> F1["asymmetric_focal_loss<br/>L_disorder"]
    L2 --> F2["asymmetric_focal_loss<br/>L_protein"]
    L3 --> F3["asymmetric_focal_loss<br/>L_rna"]
    L4 --> F4["asymmetric_focal_loss<br/>L_dna"]
    F1 & F2 & F3 & F4 --> UW
    subgraph UW["UncertaintyWeightedLoss (nn.Module)"]
        LS["log_sigma (nn.Parameter, shape 4)<br/>init_sigma = 1.0"]
        SUM["L_total = Σ_t  0.5·e^(−2s_t)·L_t + s_t"]
        LS --> SUM
    end
    SUM --> BP["scalar total loss → loss.backward()"]
```

Sources: [flexbind.py](/models/flexbind.py#L11-L41), [losses.py](/models/losses.py#L27-L48)

## The Kendall Formulation: Learned Homoscedastic Uncertainty

FlexBind adopts the multi-task likelihood decomposition of Kendall et al. (2018). Under a Gaussian likelihood assumption per task, maximizing the joint log-likelihood of four regression heads yields a total loss of the form:

```
L_total = Σ_t  ( L_t / (2·σ_t²) + log σ_t )
```

where $σ_t$ is a **learned, task-dependent (homoscedastic) uncertainty**. Two forces are at work, and their tension is what makes the scheme self-balancing. The inverse-variance factor $1/(2σ_t^2)$ scales task $t$'s loss — a *larger* σ means the model is more uncertain about that task, so its loss contributes *less* to the total. The `log σ_t` term is a regularizer that prevents the degenerate solution σ → ∞ (which would drive the weighted loss to zero and stop all learning). Because σ is optimized jointly with the network, the balance between tasks is discovered from data rather than hand-tuned.

Sources: [losses.py](/models/losses.py#L27-L32)

For numerical and optimization stability, σₜ is parameterized through its logarithm: the module stores a single `nn.Parameter` vector `log_sigma` of shape `(4,)`, and positivity of σₜ = exp(log σₜ) is guaranteed by construction — no clamping or projection is ever needed. This mirrors the docstring's guarantee that σ is "optimised jointly with the network" starting from `init_sigma` (1.0 by default, matching the paper).

```python
class UncertaintyWeightedLoss(nn.Module):
    def __init__(self, tasks: Sequence[str], init_sigma: float = 1.0):
        super().__init__()
        self.tasks = list(tasks)
        self.log_sigma = nn.Parameter(torch.full((len(self.tasks),), float(init_sigma)).log())

    def forward(self, task_losses: Dict[str, torch.Tensor]) -> torch.Tensor:
        total = 0.0
        for i, t in enumerate(self.tasks):
            s = self.log_sigma[i]
            total = total + 0.5 * torch.exp(-2.0 * s) * task_losses[t] + s
        return total
```

Sources: [losses.py](/models/losses.py#L34-L45)

> [!TIP]
> **Self-balancing gradients.** Differentiating `0.5·exp(−2s)·Lₜ + s` with respect to s gives `1 − exp(−2s)·Lₜ`. When a task's weighted loss exceeds 1, the gradient pushes s *up* (σ grows, that task is down-weighted); when it falls below 1, s is pushed *down* and the task regains influence. The equilibrium sits near `exp(−2sₜ)·Lₜ ≈ 1` for every task — the scheme automatically equalizes *weighted* loss contributions, which is why no manual loss balancing is needed despite the four tasks' very different label densities and focal-loss scales.

## Implementation Anatomy

`UncertaintyWeightedLoss` is deliberately minimal — a stateful wrapper rather than a framework. It holds only the task name list and the `log_sigma` parameter, so it adds essentially zero memory overhead and its state is fully captured by four floats. The API surface is three members:

| Member | Signature | Purpose |
|---|---|---|
| `__init__` | `(tasks: Sequence[str], init_sigma: float = 1.0)` | Registers `log_sigma` as an `nn.Parameter`, initialized to `log(init_sigma)` (i.e., σ starts at 1.0 and the `log σ_t` regularizer starts at exactly 0) |
| `forward` | `(task_losses: Dict[str, torch.Tensor]) → Tensor` | Aggregates the per-task scalar losses into one weighted total using `0.5·exp(−2sₜ)·Lₜ + sₜ` |
| `sigmas` | `() → Dict[str, float]` | Returns the current per-task σ values (Python floats) for logging and analysis |

Sources: [losses.py](/models/losses.py#L34-L48)

The dictionary-keyed interface (`Dict[str, Tensor]` keyed by task name, resolved in the canonical `TASKS` order) keeps the wiring explicit at the call site: the training loop builds the per-task loss dictionary and hands it over wholesale. This makes the class reusable with any loss family, not just the focal loss — only the aggregation policy lives here.

```mermaid
classDiagram
    class FlexBind {
        +dict config
        +MultiScaleComplexRepresentation shared
        +ModuleDict branches
        +forward(emb, mask) Dict[str, Tensor]
    }
    class UncertaintyWeightedLoss {
        +list tasks
        +Parameter log_sigma
        +forward(task_losses) Tensor
        +sigmas() Dict[str, float]
    }
    class asymmetric_focal_loss {
        <<function>>
        +logits, targets, valid
        +gamma_pos, gamma_neg
    }
    class TrainScript["scripts/train.py"] {
        +train_one_epoch()
        +run_seed()
    }
    TrainScript --> FlexBind : instantiates
    TrainScript --> UncertaintyWeightedLoss : instantiates with init_sigma from config
    TrainScript --> asymmetric_focal_loss : per-task, masked
    TrainScript --> UncertaintyWeightedLoss : criterion(task_losses) → scalar
    UncertaintyWeightedLoss --> FlexBind : gradients flow to branches + shared trunk
```

Sources: [losses.py](/models/losses.py#L27-L48), [train.py](/scripts/train.py#L89-L96)

## Integration in the Training Loop

Each training step follows a strict sequence: forward the batch through the model once, compute four masked focal losses, aggregate via the criterion, then update both the network and the uncertainty parameters in a single `optimizer.step()`. Padded and unlabelled residues are excluded per task through a validity mask (`M & (Y[:, :, j] > -50)`), so a task's loss is computed only over residues where its labels exist — details of the mask semantics belong to [Padding and Masking Strategy](14-padding-and-masking-strategy).

```mermaid
flowchart TD
    A["Batch: emb H, labels Y, mask M"] --> B["logits = model(H, M)<br/>(4 logit tensors)"]
    B --> C["for j, t in TASKS:<br/>valid = M & (Y[:,:,j] > -50)<br/>L_t = asymmetric_focal_loss(logits[t], Y[:,:,j], valid, gp[t], gn[t])"]
    C --> D["loss = criterion(task_losses)<br/>Σ 0.5·e^(−2s_t)·L_t + s_t"]
    D --> E["optimizer.zero_grad(set_to_none=True)"]
    E --> F["loss.backward()<br/>(gradients reach both model params and log_sigma)"]
    F --> G["clip_grad_norm_(model params + criterion params, grad_clip=1.0)"]
    G --> H["optimizer.step()<br/>AdamW: model group wd=0.01, criterion group wd=0.0"]
```

Sources: [train.py](/scripts/train.py#L55-L78)

> [!TIP]
> **The zero-weight-decay rule.** The optimizer is constructed with *two* parameter groups: model parameters receive the global `weight_decay: 0.01`, while `criterion.parameters()` (i.e., `log_sigma`) receives `weight_decay: 0.0`. This is not boilerplate — with AdamW's decoupled decay, shrinking `log_sigma` toward 0 pushes σ toward exactly 1, effectively re-imposing the initialization and silently disabling the learned task balance. The source comments this explicitly: *"Uncertainty parameters are excluded from weight decay (decay would bias sigma_t toward 1)."*

Sources: [train.py](/scripts/train.py#L92-L96)

One more integration subtlety: gradient clipping is applied to the *concatenation* of model and criterion parameters, so extreme focal-loss values on rare tasks cannot produce runaway updates to `log_sigma` either. Because the uncertainty parameters are part of the optimization from step one, they participate in every backward pass without any special-casing in the loss graph.

Sources: [train.py](/scripts/train.py#L75-L77)

## Monitoring σ During Training

Because the evolution of σₜ over epochs is itself diagnostic (a rising σ for `rna`, say, signals that the model finds RNA-binding intrinsically harder or noisier), FlexBind surfaces it in three places. Per epoch, the training log prints `sigma {criterion.sigmas()}` alongside train loss and validation mean AUPR; the same values are appended to the per-seed `history` list in `results.json`; and the criterion's state is serialized into the best checkpoint as `loss_state`.

| Artifact | Location | σ-related content |
|---|---|---|
| Console log | per epoch, in `run_seed` | `sigma {disorder: ..., protein: ..., rna: ..., dna: ...}` |
| `results.json` | `history` array entries | `"sigma": criterion.sigmas()` alongside `val_task_loss` and `val_mean_aupr` |
| `best.pt` checkpoint | saved on validation-AUPR improvement | `"loss_state": criterion.state_dict()` (the four `log_sigma` values) |
| Validation monitoring | `collect_predictions(..., gammas=cfg["loss"])` | per-task *unweighted* mean focal loss (`val_task_loss`) for difficulty comparison |

Sources: [train.py](/scripts/train.py#L107-L110), [train.py](/scripts/train.py#L112-L124), [evaluate.py](/scripts/evaluate.py#L83-L112)

Note the deliberate asymmetry between the two monitoring signals: the *training* total loss is uncertainty-weighted, while the *validation* `val_task_loss` returned by `collect_predictions` is the plain mean focal loss per task. This gives you raw, comparable per-task difficulty curves in `history` (useful for diagnosing imbalance), while the weighted scalar remains purely a training-time device. Model selection itself is driven by validation **mean AUPR** with a patience of 10 — not by any loss value — so σ dynamics influence learning but never the selection criterion (see [Metrics and Threshold Selection](16-metrics-threshold-selection) for why AUPR anchors the protocol).

Sources: [train.py](/scripts/train.py#L107-L110), [train.py](/scripts/train.py#L126-L131), [evaluate.py](/scripts/evaluate.py#L98-L103)

## Configuration and Tuning

The mechanism exposes exactly one configuration knob: `loss.init_sigma`, which sets the starting point of all four σₜ values. With the default `init_sigma: 1.0`, every task begins at σ = 1, i.e., a uniform weight of 0.5 per task and a zero regularizer term — a neutral starting state from which optimization immediately begins differentiating the tasks. The `gamma_pos`/`gamma_neg` entries in the same `loss:` block configure the focal losses that feed the weighting (details in [Asymmetric Focal Loss](12-asymmetric-focal-loss)); the AdamW settings in `optim:` apply only to the model parameter group.

| Config key | Default | Effect on uncertainty weighting |
|---|---|---|
| `loss.init_sigma` | `1.0` | Initial σₜ for all tasks; lower values start with stronger per-task weights and larger `log σ_t` penalties |
| `optim.lr` | `1e-4` | Also controls how fast `log_sigma` adapts (same optimizer, decay-free group) |
| `optim.weight_decay` | `0.01` | Model group only — *never* applied to `log_sigma` (hard-coded `0.0`) |
| `optim.grad_clip` | `1.0` | Bounds gradients of both model and criterion parameters |

Sources: [default_config.yaml](/configs/default_config.yaml#L23-L31), [train.py](/scripts/train.py#L91-L96)

For orientation, here is how learned uncertainty weighting compares with the alternatives one might otherwise reach for:

| Strategy | Pros | Cons |
|---|---|---|
| Uniform sum (all weights = 1) | Zero extra code | Dominance by large-loss tasks; no adaptation |
| Static hand-tuned weights (e.g., `{disorder: 1, rna: 2, ...}`) | Simple, deterministic | Requires grid search per dataset; frozen under distribution shift |
| Uncertainty weighting (FlexBind) | 4 extra parameters; data-driven balancing; σ trajectory is interpretable; no per-dataset tuning | Adds one optimizer quirk (decay-free group); σ can oscillate early if `init_sigma` is far from equilibrium |

Sources: [losses.py](/models/losses.py#L27-L32), [train.py](/scripts/train.py#L92-L96)

## What Happens at Inference

Uncertainty weighting is strictly a **training-time device**: once gradients stop flowing, σ has no effect on predictions, since it only rescales loss terms used for backpropagation. Accordingly, the inference-side checkpoint loader `load_flexbind` restores only `model_state`, `model_config`, and `thresholds` from `best.pt` — it never needs `loss_state`. The uncertainty state is persisted anyway so that a checkpoint could resume training (or let you analyze the final learned σₜ values as a summary of relative task difficulty), but cross-set evaluation pipelines can ignore it entirely.

Sources: [evaluate.py](/scripts/evaluate.py#L193-L200), [train.py](/scripts/train.py#L119-L124)

## Where to Go Next

The pieces adjacent to this page complete the training-objective picture. For the loss family being weighted, read [Asymmetric Focal Loss](12-asymmetric-focal-loss); for how valid masks decide which residues contribute to each $L_t$, see [Padding and Masking Strategy](14-padding-and-masking-strategy). To reproduce a full run and watch σ evolve across epochs, follow [Training Your First Model](5-training-your-first-model), then consult [Configuration Reference](15-configuration-reference) for every key touched above. Finally, the σ-trajectory analysis in `results.json` pairs naturally with the reproducibility tooling described in [Multi-Seed Experiment Protocol](17-multi-seed-experiment-protocol).
