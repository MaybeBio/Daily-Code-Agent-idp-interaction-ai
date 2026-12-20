

PepTron replaces the isotropic Gaussian noise commonly used in flow matching with a **harmonic prior** — a distribution derived from the equilibrium statistics of a Gaussian chain model. This choice is not cosmetic: it injects physical chain connectivity directly into the prior, ensuring that sampled noise configurations already obey realistic residue-to-residue spacing (≈3.8 Å) before the learned velocity field ever acts. The result is faster convergence during inference, more stable training, and generated structures that respect polymer physics from the very first denoising step.

Sources: [flow.py](/peptron/model/flow.py#L42-L69), [flowmoco.py](/peptron/model/flowmoco.py#L72-L82)

## The Gaussian Chain Model

The harmonic prior is grounded in a classic result from polymer physics. Consider a chain of *N* residues where each consecutive pair is connected by a harmonic spring with stiffness *a*. The energy of a configuration **x** = (x₁, …, xₙ) ∈ ℝ^(N×3) is:

$$E(\mathbf{x}) = \frac{a}{2} \sum_{i=1}^{N-1} \|\mathbf{x}_{i+1} - \mathbf{x}_i\|^2 = \frac{1}{2} \mathbf{x}^\top (\mathbf{J} \otimes \mathbf{I}_3) \mathbf{x}$$

where **J** ∈ ℝ^(N×N) is the **chain connectivity matrix** — a symmetric positive-semidefinite tridiagonal matrix. PepTron constructs this matrix by iterating over all adjacent residue pairs, accumulating the stiffness *a* on the diagonal at positions *(i, i)* and *(j, j)*, and placing −*a* on the off-diagonal at *(i, j)* and *(j, i)*. The stiffness constant is set to **a = 3 / 3.8²**, where 3.8 Å is the characteristic Cα–Cα bond length in proteins. The factor of 3 arises from the three spatial dimensions, yielding a per-dimension variance that reproduces the expected inter-residue distance.

Sources: [flow.py](/peptron/model/flow.py#L43-L52)

## Eigendecomposition and Sampling

Under the Gaussian energy, the equilibrium distribution is **N(0, J⁺ ⊗ I₃)** where **J⁺** is the Moore–Penrose pseudoinverse of **J**. Direct computation of **J⁺** is unstable for long chains, so PepTron performs an eigendecomposition **J = P D Pᵀ** and constructs the inverse spectrum **D_inv = 1/D**, explicitly zeroing the first mode (**D_inv[0] = 0**) to annihilate the zero eigenvalue corresponding to rigid-body translation. Sampling then proceeds in three algebraic steps:

```mermaid
flowchart LR
    A["z ~ N(0, I)<br/>shape: (B, N, 3)"] --> B["Scale by √D_inv<br/>per-mode variance"]
    B --> C["Rotate by P<br/>P @ (z · √D_inv)"]
    C --> D["RMSD-align<br/>to target x₁"]
    D --> E["Harmonic prior<br/>sample x₀"]
```

1. **Draw white noise**: z ~ N(0, I) with shape (B, N, 3), independent across batch, residue, and spatial dimensions.
2. **Per-mode scaling**: Multiply each mode by √D_inv, applying the inverse spectrum as a per-eigenvalue standard deviation. The broadcasting pattern `[None, :, None]` scales identically across batch and spatial axes.
3. **Eigenvector rotation**: Compute **P** @ z_scaled via batched matrix multiplication, transforming from the eigenbasis back to residue coordinates.

This produces samples that are **translation-invariant by construction** (the zero mode carries no variance) and whose inter-residue distances follow the Rouse-chain distribution — a physically meaningful prior for protein backbone geometry.

Sources: [flow.py](/peptron/model/flow.py#L49-L69)

## RMSD Alignment and Gauge Fixing

The harmonic prior is defined only up to a global SO(3) rotation. To remove this ambiguity, every sampled noise configuration is **RMSD-aligned** to the ground-truth data coordinates **x₁** before interpolation. The `rmsdalign` function implements the Kabsch algorithm: it centers both point clouds by their weighted means, computes the cross-covariance matrix, performs SVD, and applies the resulting optimal rotation. If SVD fails to converge (a rare edge case), the training step degrades gracefully by setting *t = 1* (pure noise), effectively skipping that sample.

Sources: [flow.py](/peptron/model/flow.py#L118-L123), [util.py](/peptron/utils/util.py#L41-L64)

## Two Implementation Variants

PepTron ships with two interchangeable implementations of the harmonic prior, selected by importing either `flow.py` or `flowmoco.py`:

| Aspect | `HarmonicPrior` (flow.py) | `LinearHarmonicPrior` (flowmoco.py) |
|---|---|---|
| **Source** | Custom implementation | BioNeMo MoCo framework |
| **Instantiation** | `HarmonicPrior(N=256, a=3/3.8²)` | `LinearHarmonicPrior(length=512, device, rng_generator)` |
| **Sample signature** | `.sample(batch_dims=(B,))` | `.sample(shape=(B, N, 3), device, rng_generator)` |
| **Eigendecomposition** | Explicit `torch.linalg.eigh` | Internal to BioNeMo |
| **Time sampling** | `torch.rand` | `UniformTimeDistribution` from MoCo |
| **Interpolation** | Manual `(1-t)·x₁ + t·x₀` | `ContinuousFlowMatcher.interpolate` |
| **Inference step** | Manual `(s/t)·x₀ + (1−s/t)·x₁` | `ContinuousFlowMatcher.step` |

The custom `HarmonicPrior` keeps the mathematical operations transparent and self-contained. The MoCo variant delegates to BioNeMo's validated `ContinuousFlowMatcher` pipeline, which handles time-direction conventions internally — requiring a `t_moco = 1 − t` flip to reconcile PepTron's convention (t=0 is data, t=1 is noise) with MoCo's opposite convention. Both variants produce identical distributions; the choice is purely architectural.

Sources: [flow.py](/peptron/model/flow.py#L42-L69), [flowmoco.py](/peptron/model/flowmoco.py#L22-L82), [flowmoco.py](/peptron/model/flowmoco.py#L108-L117)

## Role in Training: Noise Injection

During training, the `_add_noise` method orchestrates the full corruption pipeline. It instantiates the harmonic prior for a maximum length of 512 residues, draws a noise sample, RMSD-aligns it to the data, samples a random time *t* ∈ [0, 1], and constructs the linear interpolation **x_t = (1−t)·x₁ + t·x₀**. The resulting noised pairwise distances are stored as `noised_pseudo_beta_dists` and injected into the batch alongside *t*. This corruption is applied stochastically — controlled by `noise_prob` — so the model sees a mixture of clean and noised examples, which improves robustness.

```mermaid
sequenceDiagram
    participant B as Training Batch
    participant HP as HarmonicPrior
    participant RA as rmsdalign
    participant M as Model

    B->>HP: sample(batch_size)
    HP-->>B: "x₀ (raw noise)"
    B->>RA: "rmsdalign(x₁, x₀, mask)"
    RA-->>B: "x₀ (aligned)"
    B->>B: "t ~ Uniform(0,1)"
    B->>B: "x_t = (1-t)·x₁ + t·x₀"
    B->>B: compute pairwise distances
    B->>M: "forward(batch with x_t, t)"
```

Sources: [flow.py](/peptron/model/flow.py#L101-L133), [flowmoco.py](/peptron/model/flowmoco.py#L84-L117)

## Role in Inference: Linear Interpolation Schedule

At inference time, `linear_interpolation` drives the generative process. It begins by sampling a fresh harmonic prior configuration and then iterates over a decreasing time schedule (default: [1.0, 0.75, 0.5, 0.25, 0.1, 0]). At each step, the model predicts pseudo-beta coordinates from the current noised state; the predicted structure is then used to update the noise via a flow-matching step that shifts the configuration toward the data manifold. Self-conditioning feeds the previous prediction back as `prev_outputs`, allowing the model to refine its own intermediate estimates. The schedule can be customized through the `tmax` and `steps` parameters — when `tmax < 1.0`, a warm-start step at *t = 1.0* is prepended before the linear descent from `tmax` to 0.

Sources: [flow.py](/peptron/model/flow.py#L206-L265), [flowmoco.py](/peptron/model/flowmoco.py#L265-L336), [infer.py](/peptron/infer.py#L190-L196)

## Configuration Reference

The harmonic prior is governed by parameters under `model.flow_matching` in the config:

| Parameter | Default | Description |
|---|---|---|
| `noise_prob` | 0.5 | Probability of injecting harmonic noise during training |
| `self_cond_prob` | 0.5 | Probability of self-conditioning pass during training |
| `extra_input` | False | Whether extra structural input is available |
| `extra_input_prob` | 0.5 | Probability of retaining extra input when enabled |

Training presets adjust these probabilities to match the data regime. The `peptron_o_mixed` preset (mixed PDB + IDRome) uses balanced defaults (0.5/0.5/0.5), while `peptron_o_pdb_idrome` shifts to `noise_prob = 0.9` and `self_cond_prob = 0.0` to maximize noise exposure on disordered chains where structural templates are unavailable. The harmonic prior length is currently hardcoded to 512 residues in both `flow.py` and `flowmoco.py` (marked as a TODO for config-driven selection).

Sources: [config.py](/peptron/model/config.py#L691-L696), [config.py](/peptron/model/config.py#L125-L148), [flow.py](/peptron/model/flow.py#L103)

> [!TIP]
> The stiffness constant a = 3/3.8² is not arbitrary — it is the unique value that makes the equilibrium Cα–Cα distance in the harmonic chain match the empirical 3.8 Å bond length in real proteins. Changing this value would shift the entire noise distribution away from physically realistic chain statistics, degrading both training stability and inference convergence.

> [!TIP]
> When switching between `flow.py` and `flowmoco.py`, remember the time-direction convention flip: PepTron uses t=0→data, t=1→noise, while BioNeMo MoCo uses the opposite. The `t_moco = 1 − t` conversion in `flowmoco.py` is essential — omitting it will train the model on reversed interpolation and produce degenerate samples.

## Mathematical Summary

The complete harmonic prior sampling procedure can be stated compactly. Given chain length *N* and stiffness *a = 3/3.8²*:

1. Construct **J** ∈ ℝ^(N×N): tridiagonal with 2·a on diagonal (except boundaries) and −a on sub/super-diagonal
2. Eigendecompose: **J** = **P** **D** **P**ᵀ
3. Form **D⁺** = diag(1/d₁, …, 1/d_{N−1}, 0) — pseudoinverse spectrum with zero mode removed
4. Sample: **x₀** = **P** · diag(√**D⁺**) · **z**, where **z** ~ N(0, I_{N×3})
5. Align: **x₀** ← Kabsch(**x₁**, **x₀**, **mask**)

This yields **x₀** ~ N(0, **J⁺** ⊗ **I₃**) projected onto the rotation-aligned gauge, providing a prior that respects chain connectivity, translational symmetry, and rotational equivalence — all before any learned parameters enter the picture.

Sources: [flow.py](/peptron/model/flow.py#L42-L69)

---

**Next**: Understand how self-conditioning and the inference schedule work with the harmonic prior to produce final structures → [Self-Conditioning and Inference Schedule](7-self-conditioning-and-inference-schedule)