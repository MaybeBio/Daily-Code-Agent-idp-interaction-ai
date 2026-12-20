

PepTron replaces AlphaFold2's iterative recycling with a **continuous flow matching** engine that transforms a structure-agnostic prior into a grounded protein conformation. Rather than denoising from Gaussian noise — which bears no physical relationship to polymer chains — the model flows from a **harmonic chain prior** that encodes covalent backbone connectivity, through an **OT-inspired linear interpolant**, toward the true atomic coordinates. Time enters the model as a **random Fourier feature embedding** injected into the pairwise representation, making the FoldingTrunk simultaneously a structure predictor and a velocity field.

## Mathematical Foundation

Continuous flow matching defines a time-dependent probability path $p_t(x)$ connecting a prior distribution $p_0$ (noise) to the data distribution $p_1$ (ground-truth structures). PepTron adopts the **optimal transport (OT) linear interpolant**:

$$x_t = (1 - t)\, x_1 + t\, x_0, \quad t \in [0, 1]$$

where $x_1$ is the ground-truth pseudo-beta coordinate tensor and $x_0$ is drawn from the harmonic chain prior. The model is trained to predict $x_1$ directly (prediction type `data`), and the corresponding velocity field is:

$$v_t(x_t) = x_1 - x_0$$

This is a constant velocity field — a direct consequence of the linear interpolation schedule — which yields straight-line trajectories in coordinate space. The training objective reduces to minimizing $\|v_\theta(x_t, t) - (x_1 - x_0)\|^2$, or equivalently $\|x_\theta(x_t, t) - x_1\|^2$ under data prediction, where $x_\theta$ is the neural network output.

Sources: [flow.py](peptron/model/flow.py#L126-L132), [flowmoco.py](peptron/model/flowmoco.py#L72-L82)

## Harmonic Chain Prior

The prior $p_0$ is not isotropic Gaussian. Instead, PepTron samples from a **discrete harmonic chain model** that captures the Gaussian-distributed fluctuations of a freely-jointed polymer. The stiffness matrix $J$ is constructed with spring constant $a = 3 / 3.8^2$ (where 3.8 Å is the typical Cα–Cα bond length):

$$J_{ij} = \begin{cases} 2a & \text{if } i = j \text{ (bulk)} \\ a & \text{if } i = j \text{ (boundary)} \\ -a & \text{if } |i - j| = 1 \\ 0 & \text{otherwise} \end{cases}$$

Sampling proceeds via eigendecomposition $J = P D P^\top$. Since $J$ is positive semi-definite with a single zero eigenvalue (translational invariance), the inverse is regularized: $D^{-1}_{00} = 0$. A sample is drawn as $x_0 = P \cdot (\sqrt{D^{-1}} \odot z)$ where $z \sim \mathcal{N}(0, I_{N \times 3})$, producing coordinates with the correct covariance structure for an idealized backbone.

The `flowmoco.py` variant delegates to BioNeMo's `LinearHarmonicPrior`, which implements the same physics but is integrated with the MoCo (Molecular Coarse-graining) library's `ContinuousFlowMatcher`.

Sources: [flow.py](peptron/model/flow.py#L42-L69), [flowmoco.py](peptron/model/flowmoco.py#L22-L23), [flowmoco.py](peptron/model/flowmoco.py#L72-L82)

## RMSD Alignment of Prior Samples

Before interpolation, each prior sample is **rigid-body aligned** to the ground-truth structure via SVD-based RMSD minimization. This is critical: the harmonic prior is translationally and rotationally invariant, so without alignment the interpolant would waste capacity learning trivial rigid-body motions. The `rmsdalign` function computes the optimal rotation $R^*$ and translation $t^*$ such that $\|R^* x_0 + t^* - x_1\|_{\text{RMSD}}$ is minimized, then applies the transform to $x_0$. If the SVD fails to converge, the batch time is set to $t=1$ (pure noise), effectively skipping the sample.

Sources: [flow.py](peptron/model/flow.py#L118-L123), [flowmoco.py](peptron/model/flowmoco.py#L100-L106)

## Training: Noise Injection and the Forward Step

The training forward step is orchestrated by `peptron_forward_step`, which applies three stochastic controls before the model forward pass:

| Stage | Control | Probability | Effect |
|-------|---------|-------------|--------|
| Noise injection | `noise_prob` | Default 0.5 | Sample $t \sim \text{Uniform}(0,1)$, interpolate $x_t$, inject pairwise distances + time into batch |
| Self-conditioning | `self_cond_prob` | Default 0.5 | Run model once with `torch.no_grad()`, feed output as `prev_outputs` on second pass |
| Extra input dropout | `extra_input_prob` | Default 0.5 | Remove `extra_all_atom_positions` from batch with probability $1 - p$ |

When noise injection is skipped (probability $1 - \text{noise\_prob}$), the batch receives no `noised_pseudo_beta_dists` or `t` keys, and the model falls back to its zero-initialized path (equivalent to $t=0$, i.e. pure data prediction). This creates a **mixed training objective** that interleaves flow-matched denoising with standard structure prediction, stabilizing learning.

The noise injection procedure `_add_noise`:
1. Samples $x_0 \sim \text{HarmonicPrior}$
2. Aligns $x_0$ to $x_1$ via RMSD
3. Draws $t \sim \text{Uniform}(0, 1)$
4. Computes $x_t = (1-t)\,x_1 + t\,x_0$
5. Writes pairwise distances $\|x_t^{(i)} - x_t^{(j)}\|$ and time $t$ into the batch

Sources: [flow.py](peptron/model/flow.py#L106-L132), [flowmoco.py](peptron/model/flowmoco.py#L84-L117), [flow.py](peptron/model/flow.py#L280-L336)

## Time Conditioning: From Scalar to Pairwise Representation

The scalar time $t$ is embedded into the model's pairwise state $z$ through a two-stage pipeline:

1. **Gaussian Fourier Projection**: $t \mapsto [\sin(2\pi W t),\, \cos(2\pi W t)]$ where $W \in \mathbb{R}^{128}$ is a frozen random frequency matrix (default `embedding_size=256`). This maps the scalar $t$ into a 256-dimensional space that captures multi-scale temporal structure.

2. **Linear projection + broadcast**: The Fourier embedding is projected to $c_z = 128$ dimensions via `input_time_embedding`, then **broadcast-added** across all $(i, j)$ residue pairs: `inp_z += time_emb[:, None, None, :]`. This ensures every pair token receives the same time signal, which the downstream `InputPairStack` and `FoldingTrunk` can route into head-dependent modulation.

When no noise is present in the batch (training without noise injection, or inference at $t=0$), the model still runs the time embedding path with zero inputs to maintain DDP compatibility — all ranks must execute identical operations.

Sources: [layers.py](peptron/model/layers.py#L14-L28), [model.py](peptron/model/model.py#L199-L206), [model.py](peptron/model/model.py#L366-L381)

## Inference: Linear Interpolation with Euler Steps

At inference, the flow is integrated numerically via the `linear_interpolation` method, which discretizes the ODE $dx/dt = v_t(x)$ using an **Euler-like schedule**. The default schedule is `[1.0, 0.75, 0.5, 0.25, 0.1, 0]`, producing 5 integration steps from pure noise to data.

At each step $(t_k, t_{k+1})$:

```mermaid
flowchart TD
    A["Current state x at time t_k"] --> B["Model forward pass"]
    B --> C["Extract pseudo-beta from atom positions"]
    C --> D["RMSD-align prior to model prediction"]
    D --> E{"Using MoCo?"}
    E -->|Yes| F["cfm.step() — MoCo ODE integrator"]
    E -->|No| G["Manual: x_new = (t_{k+1}/t_k) * x_prior + (1 - t_{k+1}/t_k) * x_pred"]
    F --> H["Compute pairwise distances from new x"]
    G --> H
    H --> I["Set batch t = t_{k+1}"]
    I --> J{"Self-conditioning?"}
    J -->|Yes| K["Store output as prev_outputs for next step"]
    J -->|No| L["Continue without conditioning"]
    K --> M["Next schedule step"]
    L --> M
```

The `flowmoco.py` variant uses `ContinuousFlowMatcher.step()` which computes the exact analytical step for the linear interpolant, while `flow.py` implements the equivalent formula manually: $x_\text{new} = (s/t)\,x_\text{prior} + (1 - s/t)\,x_\text{pred}$. Both converge to the same trajectory — the linear ODE admits an exact discretization.

Self-conditioning feeds the output from step $k$ as `prev_outputs` to step $k+1$, allowing the model to refine its predictions iteratively. The inference schedule can also be customized via the `tmax` parameter: when `tmax < 1.0`, a partial denoising trajectory is prepended with an initial $t=1$ step, enabling **warm-started inference** from a partially noised structure.

Sources: [flow.py](peptron/model/flow.py#L206-L265), [flowmoco.py](peptron/model/flowmoco.py#L265-L336), [infer.py](peptron/infer.py#L190-L206)

## Two Implementation Variants

PepTron ships two interchangeable `FlowSteps` implementations:

| Aspect | `flow.py` (Standalone) | `flowmoco.py` (BioNeMo MoCo) |
|--------|------------------------|-------------------------------|
| Prior | Custom `HarmonicPrior` class | `LinearHarmonicPrior` from bionemo.moco |
| Interpolant | Manual formula `(1-t)*x1 + t*x0` | `ContinuousFlowMatcher.interpolate()` |
| Inference step | Manual `(s/t)*noisy + (1-s/t)*pred` | `ContinuousFlowMatcher.step()` |
| Time sampling | `torch.rand()` | `torch.rand()` (MoCo's `sample_time` overridden) |
| Dependencies | None beyond PyTorch | Requires bionemo.moco |
| ODE integration | Euler with analytical linear step | MoCo's built-in integrator |

The `flowmoco.py` variant additionally provides `predictor_fn`, `x_0_sampler_fn`, and `x_1_sampler_fn` callbacks designed for integration with MoCo's `EntropicTimeScheduler`, which adapts step sizes based on the entropy of the intermediate distribution. The current inference entry point (`infer.py`) imports from `flowmoco`.

> [!TIP]
> The `t` convention differs between the two files: `flow.py` uses $t=0$ for data and $t=1$ for noise, while MoCo uses the opposite convention ($t=0$ for noise, $t=1$ for data). The `flowmoco.py` implementation applies `t_moco = 1 - t` to bridge this gap — a common source of subtle bugs when switching between implementations.

Sources: [flow.py](peptron/model/flow.py#L42-L69), [flowmoco.py](peptron/model/flowmoco.py#L22-L82), [flowmoco.py](peptron/model/flowmoco.py#L126-L191), [infer.py](peptron/infer.py#L32)

## Configuration Presets

The flow matching behavior is controlled by the `model.flow_matching` config block and overridden per training preset:

| Preset | `noise_prob` | `self_cond_prob` | `extra_input_prob` | Use Case |
|--------|-------------|-----------------|-------------------|----------|
| `peptron_o_mixed` | 0.5 | 0.5 | 0.5 | Balanced PDB + IDRome training |
| `peptron_o_pdb_idrome` | 0.9 | 0.0 | 0.5 | Flow-heavy mixed training |
| `peptron_o_pdb_idrome_violation` | 0.9 | 0.0 | 0.5 | Same + violation loss enabled |
| `peptron_o_idp` | 0.9 | 0.0 | — | IDP-specialized training |
| `peptron_o_pdb` | 0.5 (default) | 0.5 (default) | 0.5 (default) | PDB-only training |
| Default | 0.5 | 0.5 | 0.5 | Baseline |

Higher `noise_prob` values (0.9) indicate a training strategy that emphasizes the flow matching pathway — the model sees noisy intermediates 90% of the time, with only 10% of steps operating in pure structure prediction mode. Disabling `self_cond_prob` for IDRome presets reflects the fact that intrinsically disordered proteins lack a single well-defined structure for self-conditioning to anchor against.

> [!TIP]
> The `noise_prob` parameter effectively controls the mixing ratio between two training regimes: flow matching (with noise) and direct prediction (without noise). Setting `noise_prob = 0.0` reduces PepTron to a standard structure predictor, while `noise_prob = 1.0` makes it a pure flow model. The 0.5 default balances both, enabling the model to learn denoising while maintaining direct prediction capability.

Sources: [config.py](peptron/model/config.py#L691-L696), [config.py](peptron/model/config.py#L125-L148), [config.py](peptron/model/config.py#L210-L219)

## Architecture Integration

The flow matching engine integrates with the broader model through two injection points in the `StructureHead.forward()` method:

```mermaid
flowchart LR
    subgraph Input
        A["aatype, seq_mask"]
        B["noised_pseudo_beta_dists, t"]
        C["extra_all_atom_positions"]
    end
    subgraph StructureHead
        D["ESM2 Encoder → s_s_0"]
        E["Input Pair Embedding\n(distogram of x_t)"]
        F["Time Projection\n(GaussianFourier)"]
        G["Time Linear → c_z"]
        H["Broadcast add to z"]
        I["Extra Input Stack\n(optional)"]
        J["FoldingTrunk"]
        K["Structure Module"]
    end
    subgraph Output
        L["final_atom_positions"]
    end
    A --> D
    B --> E
    B --> F
    F --> G
    G --> H
    E --> H
    H --> J
    C --> I
    I --> J
    D --> J
    J --> K
    K --> L
```

The **noised pairwise distances** enter through the same `input_pair_embedding` pathway that standard ESMFold uses for its distogram input, but now the distances reflect the interpolated structure $x_t$ rather than a template. The **time embedding** is injected additively after the pair stack, providing global temporal context that modulates how the trunk processes the noised pairwise signal. This design ensures the FoldingTrunk can seamlessly operate across the entire $t \in [0, 1]$ spectrum — at $t=0$ it recovers standard structure prediction, and at $t=1$ it denoises from the harmonic prior.

Sources: [model.py](peptron/model/model.py#L366-L399), [model.py](peptron/model/model.py#L199-L209)

## Next Steps

The flow matching engine relies on several supporting systems that are documented separately:

- **[Harmonic Prior Sampling](6-harmonic-prior-sampling)** — Detailed derivation of the stiffness matrix, eigendecomposition, and sampling procedure
- **[Self-Conditioning and Inference Schedule](7-self-conditioning-and-inference-schedule)** — How self-conditioning refines iterative predictions and how the inference schedule is constructed
- **[Structure Head and FoldingTrunk](9-structure-head-and-foldingtrunk)** — How the time-conditioned pairwise state flows through the trunk
- **[Loss Functions and Validation Metrics](13-loss-functions-and-validation-metrics)** — How the flow matching training loss interacts with the FAPE/distogram/violation losses