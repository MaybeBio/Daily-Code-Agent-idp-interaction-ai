

FlexBind trains one shared trunk and four independent task branches simultaneously, producing four per-residue losses that must be collapsed into a single scalar before backpropagation. Rather than hand-tuning static task weights, FlexBind adopts **uncertainty-based task weighting** (Kendall et al., 2018): each task's loss is scaled by a learned homoscedastic uncertainty term σₜ, optimized jointly with the network. This page explains the mathematical formulation, the concrete implementation in `UncertaintyWeightedLoss`, its integration into the training loop — including a critical optimizer detail that protects the learned σₜ from degradation — and the exact scope where σₜ matters (training only, not inference).

Sources: [losses.py](models/losses.py#L1-L2), [flexbind.py](models/flexbind.py#L8-L17)

## The Multi-Task Balancing Problem

FlexBind's architecture produces **four independent task branches** (`disorder`, `protein`, `rna`, `dna`) sharing a frozen ProtT5 embedding trunk and a multi-scale complex representation. Each branch emits its own residue-level logits, so a single training step yields four separate asymmetric focal losses — one per task. These losses differ intrinsically in scale and difficulty: binding-site tasks (`protein`, `rna`, `dna`) use harsher negative focusing (`gamma_neg` of 2–3) than the disorder task (`gamma_neg` of 2), and positive/negative class ratios differ substantially per task, so raw losses are not directly comparable.

The naive alternative — a manually weighted sum `λ₁L₁ + λ₂L₂ + ...` — forces engineers to grid-search λ values per dataset, and optimal weights shift as training progresses. FlexBind instead learns the balance. The complete data flow at each training step is:

```mermaid
flowchart TB
    subgraph FB["FlexBind.forward() → dict of logits"]
        A1["disorder logits (B, L)"]
        A2["protein logits (B, L)"]
        A3["rna logits (B, L)"]
        A4["dna logits (B, L)"]
    end
    subgraph PL["train_one_epoch(): per-task loss"]
        B1["ASL disorder"]
        B2["ASL protein"]
        B3["ASL rna"]
        B4["ASL dna"]
    end
    subgraph UW["UncertaintyWeightedLoss (learnable)"]
        S[("log_sigma : nn.Parameter, shape (4,)")]
        W["Σ 0.5·e^(-2·sₜ)·Lₜ + sₜ"]
    end
    A1 --> B1
    A2 --> B2
    A3 --> B3
    A4 --> B4
    B1 --> W
    B2 --> W
    B3 --> W
    B4 --> W
    S --> W
    W --> L["scalar total loss"]
    L -. "backward: gradients reach model AND log_sigma" .-> FB
    L -. "backward" .-> S
```

Sources: [flexbind.py](models/flexbind.py#L46-L62), [train.py](scripts/train.py#L69-L73), [dataset.py](scripts/dataset.py#L17), [default_config.yaml](configs/default_config.yaml#L21-L23)

## Mathematical Foundation: The Kendall Formulation

The implementation realizes the **homoscedastic-uncertainty** derivation from Kendall et al. (2018), *"Multi-Task Learning Using Uncertainty to Weigh Losses for Scene Geometry and Segmentation."* Modeling each task's residual as Gaussian observation noise with task-dependent variance σₜ², maximizing the joint likelihood produces the multi-task objective:

**L = Σₜ ( Lₜ / (2σₜ²) + log σₜ )**

The two terms play opposing roles. The first term, `Lₜ / (2σₜ²)`, down-weights tasks with large uncertainty — noisy or hard tasks contribute less gradient. The second term, `log σₜ`, is a **regularizer that prevents collapse**: without it, the optimizer could trivially minimize the loss by driving σₜ → ∞ (zeroing every task). The `log σₜ` penalty grows unboundedly and forces a principled trade-off.

The code implements the formula in **log-space** — parameterizing `sₜ = log σₜ` instead of σₜ directly — so positivity of σₜ is guaranteed by construction and no softplus/clamping is needed. This table maps every mathematical element to its exact code counterpart:

| Mathematical term | Meaning | Code element |
|---|---|---|
| `Lₜ` | Per-task asymmetric focal loss | `task_losses[t]` dict entry (from `train_one_epoch`) |
| `σₜ` | Learned task uncertainty | `exp(log_sigma[i])`, computed on the fly |
| `sₜ = log σₜ` | Log-space parameter | `self.log_sigma`, an `nn.Parameter` of shape `(4,)` |
| `Lₜ / (2σₜ²)` | Uncertainty-scaled loss | `0.5 * torch.exp(-2.0 * s) * task_losses[t]` |
| `log σₜ` | Regularizer against σ → ∞ | `+ s` |
| Initialization σₜ = 1 | Paper default | `torch.full((n,), init_sigma).log()` with `init_sigma: 1.0` |

Sources: [losses.py](models/losses.py#L27-L32), [train.py](scripts/train.py#L5)

## Implementation Anatomy: `UncertaintyWeightedLoss`

The entire mechanism is a 22-line `nn.Module` in `models/losses.py`. Its constructor registers one trainable scalar per task:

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

Three implementation decisions are worth noting. First, `log_sigma` is a genuine `nn.Parameter`, so PyTorch's autograd propagates gradients into it automatically — the uncertainties are trained **end-to-end in the same backward pass** as the network, with no alternating optimization schedule. Second, the fill-then-log initialization (`torch.full(..., init_sigma).log()`) means the config value `init_sigma` is interpreted as the *initial σ value*, not the initial log value; the default `init_sigma: 1.0` places `log_sigma` at exactly 0, making the untrained aggregator equivalent to a half-weighted sum `0.5·Σ Lₜ + 4·0`... wait — precisely `Σ (0.5·Lₜ)`, i.e., all tasks start on equal footing. Third, because σₜ is a single scalar per task, the uncertainty is **task-level (homoscedastic)** — one variance shared across all residues of a task, not per-residue (heteroscedastic).

The class also exposes `sigmas()`, a read-only convenience returning `{task: σ}` as plain floats for logging and experiment tracking. Instantiation happens once per seed in the training driver: `criterion = UncertaintyWeightedLoss(TASKS, init_sigma=cfg["loss"]["init_sigma"])`.

Sources: [losses.py](models/losses.py#L34-L47), [train.py](scripts/train.py#L95)

## Self-Balancing Gradient Dynamics

The elegance of this formulation is that the weights **self-calibrate during training** with no hyperparameter. Differentiating the total loss with respect to a log-sigma entry gives:

**∂L/∂sₜ = 1 − Lₜ/σₜ²**

This single expression defines a negative-feedback loop. When task *t*'s uncertainty-scaled contribution `Lₜ/σₜ²` exceeds 1 (the loss is large relative to the current weight), the gradient is negative, so gradient descent *increases* `sₜ` — σₜ grows and the task is down-weighted. When the contribution falls below 1, `sₜ` decreases and the task regains influence. The system settles at the equilibrium **σₜ² ≈ Lₜ**, where each task contributes roughly 0.5 plus its `log σₜ` overhead. Intuitively, σₜ converges to the square root of the typical loss magnitude of task *t*, automatically equalizing tasks whose raw losses differ by orders of magnitude:

```mermaid
flowchart LR
    A["Task loss Lₜ is large<br/>(relative to σₜ²)"] -->|"∂L/∂sₜ = 1 − Lₜ/σₜ² < 0"| B["sₜ = log σₜ rises"]
    B --> C["Weight 1/(2σₜ²) shrinks"]
    C --> D["Task's contribution to total loss ↓"]
    D --> E["Approaches equilibrium: Lₜ ≈ σₜ²"]
    E -->|"∂L/∂sₜ ≈ 0"| F["Stable — the '+ sₜ' term<br/>blocks σₜ → ∞ collapse"]
    F -. "if Lₜ drops during training,<br/>gradient flips sign" .-> A
```

This dynamic also explains why the mechanism is robust to loss-scale changes *during* training: as the focal losses shrink across epochs, σₜ follows them downward, keeping each task's relative influence approximately constant.

Sources: [losses.py](models/losses.py#L39-L44)

## Integration in the Training Loop: Two Critical Details

Inside `train_one_epoch`, the per-task losses are assembled into a dict — padded and unlabelled residues are first excluded via the validity mask `M & (Y > -50)` — and passed to the aggregator as a single call: `loss = criterion(task_losses)`. The scalar returned by `forward` is then backpropagated, and gradient clipping is applied to **both** parameter sets explicitly: `clip_grad_norm_(list(model.parameters()) + list(criterion.parameters()), ...)`.

The optimizer setup contains the single most important practical decision in this page — the four `log_sigma` values are placed in a **separate AdamW parameter group with `weight_decay = 0.0`**, while the network keeps the config's 0.01:

```python
# Uncertainty parameters are excluded from weight decay (decay would bias sigma_t toward 1).
optimizer = torch.optim.AdamW([
    {"params": model.parameters(), "weight_decay": cfg["optim"]["weight_decay"]},
    {"params": criterion.parameters(), "weight_decay": 0.0},
], lr=cfg["optim"]["lr"])
```

This matters because decoupled weight decay pulls every parameter toward zero — and for `log_sigma`, zero means σₜ = 1. Left uncorrected, decay would continuously fight the learned uncertainties and drag them back to the initialization value, silently converting your learned weighting back into fixed weighting.

> [!TIP]
> If you reuse this class in your own project, remember the decoupled parameter group. A single-group optimizer with default weight decay makes `log_sigma` an unintentionally regularized parameter, and the symptom is subtle: sigmas hover near 1.0 no matter how imbalanced your tasks are.

Training observability is built around the aggregator: every epoch, the driver logs `criterion.sigmas()` alongside train loss and validation mean AUPR, and appends both the sigma values and per-task validation losses to the run history (`history.append({"sigma": criterion.sigmas(), ...})`). The best checkpoint therefore persists the learned uncertainties too — `torch.save({... "loss_state": criterion.state_dict(), ...})` — enabling exact resume and post-hoc analysis of how σₜ evolved.

Sources: [train.py](scripts/train.py#L69-L73), [train.py](scripts/train.py#L77-L79), [train.py](scripts/train.py#L96-L100), [train.py](scripts/train.py#L112-L123)

## Scope of σ: A Training-Only Knob

A common misconception is that the learned uncertainties influence inference. They do not. Once training ends, the checkpoint is consumed through `load_flexbind`, which restores **model weights and validation-selected thresholds only** — no loss module, no σₜ. Prediction probabilities are pure `Sigmoid(logits)`. Likewise, the validation loop computes per-task asymmetric focal losses in unweighted form (raw per-batch means, for history logging), while model selection itself is driven by **validation mean AUPR across the four tasks**, never by the uncertainty-weighted loss. In other words, σₜ shapes *which network weights are learned*, then exits the picture entirely.

> [!TIP]
> The per-epoch `sigma` entries in each seed's `results.json` history double as a diagnostic: a task whose σₜ grows markedly above the others signals persistently noisy or hard supervision for that task — useful when debugging label quality before blaming the architecture.

Sources: [predict.py](scripts/predict.py#L52-L53), [evaluate.py](scripts/evaluate.py#L97-L110), [train.py](scripts/train.py#L112-L113)

## Configuration Reference

The weighting mechanism exposes exactly one config option; everything else is fixed by the implementation. The per-task γ values shown here belong to the focal loss itself (see [Asymmetric Focal Loss](14-asymmetric-focal-loss)) but are listed for context since they shape the `Lₜ` magnitudes that σₜ must calibrate against:

| Option | Location | Default | Effect |
|---|---|---|---|
| `loss.init_sigma` | `configs/default_config.yaml` | `1.0` | Initial value of every σₜ; internally stored as `log(1.0) = 0`. With equal task losses, all tasks start equally weighted |
| `loss.gamma_pos` | `configs/default_config.yaml` | `0` for all tasks | Positive-class focusing of each per-task `Lₜ` |
| `loss.gamma_neg` | `configs/default_config.yaml` | `2 / 2 / 3 / 3` | Negative-class focusing — drives inter-task loss-scale differences that σₜ absorbs |
| weight decay on σₜ | hardcoded in `train.py` | `0.0` | Non-configurable by design; decay would bias σₜ toward 1 |
| σₜ optimization | automatic | joint with network | No schedule, no alternating steps; gradients flow via standard backward |

Sources: [default_config.yaml](configs/default_config.yaml#L21-L24), [losses.py](models/losses.py#L34-L37), [train.py](scripts/train.py#L96-L100)

## Summary and Further Reading

Uncertainty-based task weighting replaces fragile manual loss balancing with four self-calibrating scalars. The implementation is faithful to the Kendall et al. formulation, executed in log-space for positivity, trained jointly with the network, protected from weight decay via a dedicated optimizer group, monitored per epoch, and checkpointed for reproducibility — yet completely absent from inference. Understanding where σₜ lives in the lifecycle (training only) is the key to correctly extending this code: adding a fifth task requires only extending the `TASKS` tuple, and the aggregator adapts automatically since `log_sigma` is sized from the task list.

To continue through the Training Objective section, revisit how each `Lₜ` is constructed in [Asymmetric Focal Loss](14-asymmetric-focal-loss), then see how the weighted scalar drives optimization, checkpoint selection, and early stopping in [Training Pipeline & Early Stopping](16-training-pipeline-and-early-stopping). For how the four losses come to exist in the first place, the branch-level plumbing is covered in [Task Branch Design](13-task-branch-design) and [Architecture Overview](5-architecture-overview).
