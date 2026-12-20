

PepTron's inference pipeline traverses a continuous flow from harmonic prior noise to structured atomic coordinates through a discretized time schedule, while **self-conditioning** feeds each step's structural prediction back as auxiliary input to the next—creating an iterative refinement loop that significantly stabilizes trajectory quality. This page dissects both mechanisms: the stochastic self-conditioning protocol used during training and the deterministic iterative schedule that governs sampling at inference time.

## Self-Conditioning: Training Protocol

During training, self-conditioning is applied **probabilistically**—with probability `self_cond_prob`, the model executes a preliminary no-gradient forward pass to produce `prev_outputs`, which are then injected into the main (gradient-tracking) forward pass. This teaches the model to leverage its own prior predictions as conditioning signal, mirroring the iterative refinement it will perform at inference time. The mechanism is governed by three configuration parameters under `model.flow_matching`:

| Parameter | Default | Role |
|-----------|---------|------|
| `noise_prob` | `0.5` | Probability of injecting flow-matching noise (vs. clean data at `t=1`) |
| `self_cond_prob` | `0.5` | Probability of performing the self-conditioning pre-pass |
| `extra_input_prob` | `0.5` | Probability of retaining the extra all-atom positions input |

The training forward step in `peptron_forward_step` implements this as a three-stage pipeline: (1) noise injection conditional on `noise_prob`, (2) optional extra-input dropout, and (3) self-conditioning pre-pass conditional on `self_cond_prob`. When self-conditioning fires, a `torch.no_grad()` forward pass produces `prev`, which is passed as `prev_outputs` to the main model call. When it does not fire, `prev=None` and the model operates without recycled structure signal.

Sources: [flowmoco.py](peptron/model/flowmoco.py#L376-L395), [config.py](peptron/model/config.py#L691-L696)

## Self-Conditioning: Inference Refinement Loop

At inference time, self-conditioning is **deterministic**—every schedule step feeds the previous step's output forward. The `linear_interpolation` method initializes `prev_outputs = None` and, after each ODE step, conditionally updates it:

```python
prev_outputs = None
for t0, t1 in zip(schedule[:-1], schedule[1:]):
    output = self.model(batch, prev_outputs=prev_outputs)
    ...
    if self_cond:
        prev_outputs = output
```

When `self_cond=True` (the typical setting), the model receives progressively more refined structural context at each step. When `self_cond=False`, the model receives no recycled information and each step's prediction is independent of prior outputs—useful for ablation or when the model was trained without self-conditioning (e.g., `peptron_o_pdb_idrome` preset sets `self_cond_prob=0.0`).

The `ESMFoldSeqModel.forward` passes `prev_outputs` directly to `StructureHead`, where it is consumed by the recycling embedder to produce pair and single representations that augment the model's input embeddings. This architectural pathway is identical to AlphaFold2's recycling mechanism but repurposed for flow-matching step-to-step conditioning.

Sources: [flowmoco.py](peptron/model/flowmoco.py#L302-L326), [model.py](peptron/model/model.py#L145-L149)

## Inference Schedule Construction

The inference schedule defines the discrete time points at which the ODE is evaluated, traversing from `t=1` (pure noise) to `t=0` (clean structure). Two construction modes exist depending on the `tmax` parameter:

**Full schedule** (`tmax = 1.0`): A uniform linear partition from 1.0 down to 0.0 with `steps + 1` points:
```
schedule = np.linspace(1.0, 0, steps + 1)  # e.g. [1.0, 0.9, 0.8, ..., 0.0]
```

**Truncated schedule** (`0 < tmax < 1.0`): A two-phase schedule that begins at `t=1.0` with the initial noise, then jumps to `tmax` for the ODE integration, creating a coarse-to-fine partition:
```
schedule = [1.0] + list(np.linspace(tmax, 0, steps + 1))
```

The truncated schedule is significant because it allows the first step to operate at pure noise (`t=1.0`) for initial structure hallucination, then skip to a later time point where the structure is already partially resolved—trading granularity for computational efficiency. The default inference configuration uses `tmax=1.0` and `steps=10`, yielding 11 equally-spaced evaluation points.

Sources: [infer.py](peptron/infer.py#L190-L196), [config.py](peptron/model/config.py#L822-L847)

## ODE Integration Step

Each schedule interval `[t0, t1]` executes a full model forward pass followed by a flow-matching coordinate update. The implementation in `flowmoco.py` uses BioNeMo's `ContinuousFlowMatcher.step()` method, which requires careful **time convention handling**—MoCo internally uses `t_moco = 1 - t` where `t_moco=0` corresponds to noise and `t_moco=1` corresponds to data. The conversion and step logic proceeds as:

1. **Model prediction**: Run `self.model(batch, prev_outputs=prev_outputs)` to obtain current structure output and extract pseudo-beta coordinates
2. **RMSD alignment**: Re-align the noise sample to the predicted coordinates via `rmsdalign(pseudo_beta, noisy)` for rotational invariance
3. **Time conversion**: Compute `moco_t0 = 1 - t0`, `moco_t1 = 1 - t1`, `dt = moco_t1 - moco_t0`
4. **Flow update**: `noisy = self.cfm.step(pseudo_beta, noisy, dt, moco_t0)` advances the noise state along the predicted velocity field
5. **Batch update**: Compute new pairwise distances from updated `noisy` and set `batch['t'] = t1` for the next model call

The alternative implementation in `flow.py` uses an explicit analytical step: `noisy = (s/t) * noisy + (1 - s/t) * pseudo_beta`, which follows directly from the linear interpolation path `x(t) = (1-t) * x_1 + t * x_0` and its derivative.

Sources: [flowmoco.py](peptron/model/flowmoco.py#L304-L323), [flow.py](peptron/model/flow.py#L246-L256)

## Complete Inference Loop Diagram

The following diagram illustrates the full inference loop integrating self-conditioning with the ODE schedule:

```mermaid
flowchart TD
    A["Sample x₀ ~ HarmonicPrior<br/>(t = 1.0)"] --> B{"noisy_first?"}
    B -- Yes --> C["Set batch distances from x₀<br/>batch.t = 1.0"]
    B -- No --> D["Initialize prev_outputs = None"]
    C --> D
    D --> E["Schedule Loop:<br/>for t₀, t₁ in zip(schedule)"]
    E --> F["Model forward:<br/>output = model(batch, prev_outputs)"]
    F --> G["Extract pseudo-beta<br/>from predicted atoms"]
    G --> H["RMSD-align noise to prediction"]
    H --> I["Flow update:<br/>noisy = cfm.step(pred, noisy, dt, t₀)"]
    I --> J["Update batch:<br/>distances from noisy,<br/>batch.t = t₁"]
    J --> K{"self_cond?"}
    K -- Yes --> L["prev_outputs = output"]
    K -- No --> M["prev_outputs = None"]
    L --> N{"More steps?"}
    M --> N
    N -- Yes --> F
    N -- No --> O["Return final structure"]
```

Sources: [flowmoco.py](peptron/model/flowmoco.py#L265-L336), [infer.py](peptron/infer.py#L209-L264)

## Configuration Presets and Their Self-Conditioning Strategy

Different training presets employ distinct self-conditioning strategies reflecting the trade-off between training stability and inference-time refinement capability:

| Preset | `noise_prob` | `self_cond_prob` | `extra_input_prob` | Rationale |
|--------|-------------|-----------------|-------------------|-----------|
| `peptron_o_mixed` | 0.5 | 0.5 | 0.5 | Balanced: equal chance of noise/clean and self-cond/no-self-cond |
| `peptron_o_pdb_idrome` | 0.9 | 0.0 | 0.5 | High noise, no self-cond: prioritizes diverse IDP conformation sampling |
| `peptron_o_pdb_idrome_violation` | 0.9 | 0.0 | 0.5 | Same as above with violation loss enabled |
| `peptron_o_idp` | 0.9 | 0.0 | — | IDP-only training, no self-conditioning |

The `peptron_o_pdb_idrome` presets disable self-conditioning entirely (`self_cond_prob=0.0`) because intrinsically disordered proteins require the model to explore a broad conformational ensemble rather than converge to a single refined structure. Self-conditioning's refinement bias would artificially collapse this diversity. Conversely, `peptron_o_mixed` enables it at 50% probability to maintain compatibility with both ordered (PDB) and disordered (IDRome) domains.

Sources: [config.py](peptron/model/config.py#L125-L149), [config.py](peptron/model/config.py#L214-L219)

## Inference CLI Parameters

The inference shell script and `infer_model` function expose the following self-conditioning and schedule parameters:

| Parameter | CLI Flag | Default | Description |
|-----------|----------|---------|-------------|
| `self_cond` | `--config.inference.self_cond` | `False` | Enable step-to-step self-conditioning at inference |
| `noisy_first` | `--config.inference.noisy_first` | `False` | Initialize batch with noise distances before first model call |
| `no_diffusion` | `--config.inference.no_diffusion` | `False` | Skip flow entirely—single-shot prediction at `t=1` |
| `steps` | `--config.inference.steps` | `10` | Number of ODE integration steps |
| `tmax` | `--config.inference.tmax` | `1.0` | Maximum time for schedule (truncated if < 1.0) |
| `samples` | `--config.inference.samples` | `100` | Number of independent conformation samples |

> [!TIP]
> When sampling intrinsically disordered proteins, set `self_cond=False` and increase `samples` to capture conformational heterogeneity. For ordered proteins, enable `self_cond=True` with `steps=10` for refined single-structure predictions.

> [!TIP]
> The `noisy_first=True` option seeds the initial batch with noise-derived distances at `t=1.0`, which can improve the first model call's calibration when the model expects noised input features. Without it, the first step operates on uninitialized noised distances.

Sources: [infer.py](peptron/infer.py#L72-L118), [run_peptron_infer.sh](run_peptron_infer.sh#L64-L77), [config.py](peptron/model/config.py#L822-L847)

## The Predictor Function Interface

Beyond the standard `linear_interpolation` loop, `flowmoco.py` exposes a `predictor_fn` that decouples the model evaluation from the schedule loop. This function accepts arbitrary time `t` and coordinate state `x`, computes pairwise distances from `x`, injects them into the batch, runs a single model forward pass, and returns pseudo-beta coordinates:

```python
def predictor_fn(self, batch, t, x):
    b['t'] = t
    b['noised_pseudo_beta_dists'] = self._pairwise_dists(x)
    out = self.model(b)["structure_output"]
    pred_pbeta = pseudo_beta_fn(b['aatype'], out['final_atom_positions'], None)
    return pred_pbeta
```

This interface enables integration with advanced ODE solvers (e.g., adaptive step-size Runge-Kutta) or entropic time schedulers that require a callable velocity field. The companion `x_0_sampler_fn` and `x_1_sampler_fn` provide the noise prior and data target samplers respectively, completing the interface needed by BioNeMo's `EntropicTimeScheduler`.
