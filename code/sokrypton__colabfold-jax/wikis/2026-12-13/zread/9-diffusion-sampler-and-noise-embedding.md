

This page explains how this repository turns a cloud of Gaussian noise into an atomic structure: the **EDM-style diffusion sampler** that walks a noise schedule downward, and the **Fourier noise-level embedding** that tells the network "how noisy" the coordinates it is looking at actually are. The diffusion head is the second half of the network graph — it consumes the pair/single embeddings produced by the trunk documented in [Pairformer Trunk & Evoformer](8-pairformer-trunk-and-evoformer) and hands its final sample to the confidence heads in [Confidence Heads & pLDDT/PAE](10-confidence-heads-and-plddt-pae). Everything here lives in two modules: `src/alphafold3/model/network/diffusion_head.py` (denoiser, conditioning, and the fused sampler) and `src/alphafold3/model/network/noise_level_embeddings.py` (the σ→vector embedding).

Sources: [diffusion_head.py](src/alphafold3/model/network/diffusion_head.py#L20-L42), [noise_level_embeddings.py](src/alphafold3/model/network/noise_level_embeddings.py#L20-L32)

## Architectural Layout: Denoiser vs. Sampler

The module cleanly separates two concerns that are often conflated in diffusion literature. The **denoiser** (`DiffusionHead.__call__`) is a stateless function: noisy positions plus a noise level in, predicted clean positions out. The **sampler** (`sample` plus `make_denoising_body`) is the outer loop that schedules noise levels, injects fresh noise, applies rigid augmentation, and integrates the denoiser's output across ~200 steps. The single conditioning track — which is where the noise embedding enters — is the only noise-dependent part of the conditioning; the pair conditioning is rebuilt once per fold, outside the step loop.

```mermaid
flowchart TB
    subgraph SCHED["Noise schedule — host-side, numpy"]
        SIGMA["σ levels: 16·(σmax^(1/ρ) + t·(σmin^(1/ρ) − σmax^(1/ρ)))^ρ<br/>σmin=4e-4, σmax=160, ρ=7"]
    end
    SIGMA -->|"t_hat = σ_prev·(1+γ)"| DENOISE
    SIGMA -->|"σ / 16"| FOURIER["Fourier embedding<br/>cos(2π·(¼·ln σ·w + b))"]
    FOURIER -->|"LayerNorm → Linear"| SINGLE["single conditioning (noise-dependent)"]
    TRUNK["Trunk embeddings {'single','pair'}<br/>(Pairformer — see page 8)"] -->|"LN → proj → 2 transitions"| PAIR["pair conditioning (noise-independent, built once)"]
    XN["noisy positions ÷ √(σ² + 16²)"] --> ENC["Atom cross-attention encoder"]
    PAIR --> ENC
    SINGLE -->|"AdaLN scale/bias/gates"| TFMR["Diffusion transformer (~24 token blocks)"]
    ENC --> TFMR
    TFMR -->|"output LayerNorm"| DEC["Atom cross-attention decoder"]
    DEC --> PRECOND["EDM preconditioning:<br/>16²/(σ²+16²)·x_noisy + σ·16/√(σ²+16²)·u"]
    PRECOND --> X0["denoised prediction x₀"]
    X0 --> INTEG["sampler integration<br/>(Euler step_scale=1.5 / chai second-order)"]
```

Sources: [diffusion_head.py](src/alphafold3/model/network/diffusion_head.py#L509-L658), [diffusion_head.py](src/alphafold3/model/network/diffusion_head.py#L731-L864)

## The Noise Schedule: EDM in σ_data Units

The schedule is the classic Karras-style EDM polynomial, expressed in physical Ångström units around a single constant: `SIGMA_DATA = 16.0`, described in the code as "carefully measured by averaging multimer training set". `noise_schedule(t)` maps times in [0, 1] to sigmas via `SIGMA_DATA · (σmax^(1/ρ) + t·(σmin^(1/ρ) − σmax^(1/ρ)))^ρ`, so sampling starts at 16·160 = 2560 Å of noise and ends near 16·4e-4 = 0.0064 Å. Crucially, the schedule's *shape parameters* were promoted from hardcoded values into `SampleConfig` fields (`sigma_min`, `sigma_max`, `rho`) because stock AF3 silently applied its own constants to every ported model family; each model now carries the constants it was trained with via `model_registry._SAMPLER_CONSTANTS`.

Sources: [diffusion_head.py](src/alphafold3/model/network/diffusion_head.py#L41-L46), [diffusion_head.py](src/alphafold3/model/network/diffusion_head.py#L142-L146), [diffusion_head.py](src/alphafold3/model/network/diffusion_head.py#L155-L190)

The `SampleConfig` block below is the complete sampler control surface. Beyond the schedule shape it also fixes how the schedule *terminates* (`schedule_tail`) and whether it is clipped (`max_sigma`) — details that differ per vendor and materially change the trajectory.

| Field | Default | Meaning (verified in source) |
|---|---|---|
| `steps` | 200 (eval) | Number of denoising steps |
| `gamma_0` / `gamma_min` | 0.8 / 1.0 | AF3-style churn amplitude and the σ threshold that turns it on |
| `noise_scale` | 1.003 | Multiplier on injected noise magnitude |
| `step_scale` | 1.5 | Euler integration step size (chai ignores it, uses 1.0) |
| `num_samples` | 1 / 5 (eval) | Samples generated per fold, vmapped in parallel |
| `return_trajectory` / `stepwise` | False / False | Keep every step's frame; or hand loop control to the caller (live animation) |
| `sigma_min` / `sigma_max` / `rho` | 4e-4 / 160 / 7 | EDM schedule shape, per-model |
| `schedule_tail` | `''` | How the schedule ends: `append`, `replace`, or `extend` |
| `max_sigma` | 0 (off) | ESMFold2 clip: drop σ above this value before sampling |

Sources: [diffusion_head.py](src/alphafold3/model/network/diffusion_head.py#L155-L190), [diffusion_head.py](src/alphafold3/model/network/diffusion_head.py#L196-L213)

**Schedule tails.** AF3's schedule is the N+1 endpoints of `linspace(0, 1, N+1)`, ending *at* σ_min rather than 0 — the last σ is still nonzero, and the vendors disagree about what to do about that final step, which "is the one that lands the structure":

| `schedule_tail` | Vendors | Mechanics |
|---|---|---|
| `append` | boltz (AtomDiffusion), ESMFold2 | N points from σ_max down to σ_min, then a 0 appended → N steps, every intermediate σ moved |
| `replace` | protenix, OpenDDE | AF3's N+1 points with the last overwritten by 0 |
| `extend` | IntelliFold | AF3's N+1 points *plus* an appended 0 → N+1 steps (one extra denoiser call) |

chai deviates in a different dimension: it evaluates the schedule at **midpoints** — `linspace(0, 1, 2N+1)[1::2]` — so it never samples σ=0 exactly and every σ sits half a step inside AF3's positions. Separately, ESMFold2 *clips* the schedule at `max_sigma` (256), a tenfold cut from the 2560 Å opening noise.

Sources: [diffusion_head.py](src/alphafold3/model/network/diffusion_head.py#L175-L190), [diffusion_head.py](src/alphafold3/model/network/diffusion_head.py#L867-L902)

`noise_schedule_for` builds these levels **host-side in numpy with explicit `float32`**. The comment is explicit about why the dtype matters: numpy would otherwise default to float64 and hand every model a schedule differing in the last bits from the traced one, "which silently changes the sampling trajectory of thirteen models". It is also deliberately shared with `sample_init` so that a Python-driven loop (the `stepwise` live-animation path) starts from the same noise draw and the same sigmas as the scanned path rather than reconstructing them.

Sources: [diffusion_head.py](src/alphafold3/model/network/diffusion_head.py#L867-L902), [diffusion_head.py](src/alphafold3/model/network/diffusion_head.py#L905-L920)

## Noise Level Embedding: The Fourier Channel

The scalar σ becomes a 256-dimensional vector in `noise_embeddings`. The transform is: take `(1/4)·log(σ)`, then compute `cos(2π·(t·weight + bias))` with 256 fixed random frequencies and offsets. The weights and biases are **frozen as literal constants in the source**, originally drawn with `jax.random.PRNGKey(42)`; the docstring explains this was done "to future proof against changes in jax rng generation" — a lesson in reproducibility engineering: the numbers were once generated, now they are data.

```python
transformed_noise_level = (1 / 4) * jnp.log(sigma_scaled_noise_level)
embeddings = transformed_noise_level[..., None] * weight + bias
return jnp.cos(2 * jnp.pi * embeddings)
```

Sources: [noise_level_embeddings.py](src/alphafold3/model/network/noise_level_embeddings.py#L144-L163), [noise_level_embeddings.py](src/alphafold3/model/network/noise_level_embeddings.py#L39-L94)

Two vendors break the hardcoded-constants pattern. **OpenFold3 and IntelliFold-v2 have independently trained Fourier embeddings**: when `global_config.trained_fourier` is set, the diffusion head reads `fourier_embedding_weight/bias` as real Haiku parameters so they travel in the checkpoint file — "the same mechanism, gated by trained_fourier ... rather than a per-model runtime monkey-patch". **chai1** has no separate weights at all: since chai feeds an unscaled noise level, the difference is a constant shift of `0.25·log(16)` inside the log, and its converter folds `w·0.25·log(16)` into the bias, making "the two ... the same function to float round-off".

Sources: [diffusion_head.py](src/alphafold3/model/network/diffusion_head.py#L442-L475)

The embedding enters the network through the **single conditioning track only**. After `LayerNorm` and a linear projection (`noise_embedding_initial_projection`), the 256-dim cosine vector is *added* to the projected single features, which then pass through two transition blocks. The resulting `single_cond` is what feeds the AdaLN scale/bias and adaptive-zero gate projections of all ~24 diffusion transformer blocks — so the noise level modulates every block's normalization, not a single input slot. The pair conditioning never sees σ.

Sources: [diffusion_head.py](src/alphafold3/model/network/diffusion_head.py#L467-L496), [diffusion_head.py](src/alphafold3/model/network/diffusion_head.py#L744-L754)

## Conditioning the Denoiser: Two Tracks, Different Lifetimes

`_conditioning` builds both conditioning tracks from trunk embeddings, with a `parts` selector because the halves have different lifetimes. The **pair half** depends only on trunk embeddings and the batch — nothing noise- or sample-dependent reaches it. Because the denoiser is vmapped over samples and scanned over steps, building it inside the denoiser meant a default fold rebuilt a LayerNorm, a projection, two transition blocks, and the (L, L, 139) relative encoding roughly 1000 times. `sample` now builds it once and passes it in. It is kept as one method with a selector rather than split in two because it is `@hk.transparent`: calling the same method twice keeps every Haiku parameter name exactly where it was, which is what keeps converted weights loading.

Sources: [diffusion_head.py](src/alphafold3/model/network/diffusion_head.py#L225-L247)

For very large systems the pair conditioning is computed in **row slabs** to bound memory: above `PAIR_COND_SPLIT = 2²²` pairs, `_pair_slab` picks the largest divisor of the token count that keeps a slab within `PAIR_COND_SLAB = 2¹⁸` pairs (the comment notes 151 GB unsplit at 6000 tokens), computed via `hk.map` over contiguous row ranges and stored in the sampler's compute dtype.

Sources: [diffusion_head.py](src/alphafold3/model/network/diffusion_head.py#L44-L53), [diffusion_head.py](src/alphafold3/model/network/diffusion_head.py#L345-L354)

The **single half** concatenates the (possibly gated-off) trunk single embedding with `target_feat`, then normalizes and projects to `seq_channel` 384 before the noise embedding addition described above. Several vendor-specific input-layout quirks are handled here, each with a measured cost documented in comments — for example, OpenFold3-family and protenix/rosettafold3 models carry 32-class restype/profile blocks vs AF3's 31, and because a LayerNorm maps zero inputs to −mean/std, those two columns cannot simply be dropped from the weights; the code re-inserts zero columns to normalize over the same channel count (833 vs 831). ESMFold2's widening is noted as "a PERMUTATION, not a shift" — its gap class sits *below* the residues where AF3's sits at 21.

Sources: [diffusion_head.py](src/alphafold3/model/network/diffusion_head.py#L358-L440)

Per-model pair-input composition is the deepest porting divergence in the file:

| Model family | Pair-conditioning input to the projection | Note |
|---|---|---|
| AF3 (default) | `[gated pair_embedding, RAW rel_features (139)]` → 267 | Joint LayerNorm over the concat |
| OpenDDE | Trunk pair and rel-pos compressed **separately**, concatenated (2·pc), then LN+project | Distinct forward path, new params |
| boltz2 / protenix | `[RAW z_trunk, PROJECTED relpos]` → 256 (protenix: own relpe weight, c_z 256 → 512) | `DIFFUSION_PROJECTED_RELPOS` gate; boltz2's single projection additionally carries a bias |
| chai1 | `[z_trunk, z_init]` — the token embedder's pair output, *no relative encoding at all* | Single track concatenates the other way round, hence a converter weight-half swap |
| ESMFold2 | Pair as usual; **no single track** — conditions on `s_inputs` alone (451 channels) | `PAIR_ONLY_TRUNK` |

Sources: [diffusion_head.py](src/alphafold3/model/network/diffusion_head.py#L253-L343), [diffusion_head.py](src/alphafold3/model/network/diffusion_head.py#L361-L367)

> [!TIP]
> The file documents a real parity bug class found here: the relative-encoding "chain bucket" flag must agree between the trunk and this call site. ESMFold2 keys the relative-chain bucket on same-CHAIN while AF3 keys it on same-ENTITY; fixing the trunk but missing this site left the diffusion conditioning reading AF3's convention while the trunk read ESMFold2's — measured as pair-conditioning correlation 0.9989 with the diffusion step at 1.36 Å/atom against an exact trunk. Both flags are named identically in both places so a grep finds them together.

Sources: [diffusion_head.py](src/alphafold3/model/network/diffusion_head.py#L257-L283)

## The Denoiser Forward Pass: EDM Preconditioning

`DiffusionHead.__call__` implements the EDM parameterization. Noisy coordinates are masked and scaled by `1/√(σ² + σ_data²)`, encoded by the atom cross-attention encoder (which can reuse the hoisted pair conditioning and cached atom conditioning), processed by the diffusion transformer with `single_cond` driving AdaLN, then decoded back to an atom-level update. The output blends the input with the network prediction using two σ-dependent scalars — this is the textbook EDM preconditioning that makes a single trained network behave like a well-conditioned denoiser across all noise levels:

```python
skip_scaling = SIGMA_DATA**2 / (noise_level**2 + SIGMA_DATA**2)
out_scaling = noise_level * SIGMA_DATA / jnp.sqrt(noise_level**2 + SIGMA_DATA**2)
return (skip_scaling * positions_noisy + out_scaling * position_update) * atom_mask[..., None]
```

Note the precision choreography: the whole body runs under `utils.bfloat16_context()`, but projections that feed conditioning are pinned to `precision='highest'`, and the transformer operands/residual stream are cast to the sampler dtype chosen by `utils.compute_dtype(..., sampler=True)` — LayerNorm statistics stay f32 regardless.

Sources: [diffusion_head.py](src/alphafold3/model/network/diffusion_head.py#L509-L658), [diffusion_head.py](src/alphafold3/model/network/diffusion_head.py#L607-L617)

## One Sampler Step, Exactly

`make_denoising_body` is the per-step function shared by the scanned path and the Python-driven `stepwise` path — lifted out of `sample` deliberately, because "reimplementing it would be a second EDM sampler to keep in agreement with this one, and the churn, the −0.0 guard and chai's non-textbook Heun step are exactly the details that would drift".

```mermaid
flowchart TD
    C["carry: (key, x, [companion])"] --> AUG["random rigid augmentation:<br/>Gram-Schmidt rotation + N(0,1) translation,<br/>centred on masked mean"]
    AUG --> CH{"churn γ"}
    CH -->|"chai: min(80/N, √2−1)<br/>iff 4e-4 ≤ σ_prev ≤ 80"| T1["t_hat = σ_prev·(1+γ)"]
    CH -->|"AF3: γ = 0.8 while σ > 1.0<br/>(helixfold3: ×0 above 1400 tokens)"| T1
    T1 --> NZ["x' = x + 1.003·√(max(floor, t_hat²−σ²))·ε<br/>floor = 1e-6 (chai) guards −0.0 → NaN"]
    NZ --> DN["denoising_step(x', t_hat) → x₀"]
    DN --> HK["DENOISED_HOOK (optional, per step)"]
    HK --> AL{"REALIGN_SAMPLER?<br/>(ESMFold2)"}
    AL -->|yes| KB["Kabsch-align x' onto x₀<br/>(Horn quaternion path on ROCm)"]
    AL -->|no| G
    KB --> G["grad = (x' − x₀)/t_hat;  dt = σ − t_hat"]
    G --> S2{"chai?"}
    S2 -->|yes| HN["x_out = x' + dt·grad + dt·(grad+grad')/2<br/>(denoiser called a 2nd time)"]
    S2 -->|no| EU["x_out = x' + 1.5·dt·grad (Euler)"]
    HN --> OUT["(x_out, x₀) → scan output"]
    EU --> OUT
```

Sources: [diffusion_head.py](src/alphafold3/model/network/diffusion_head.py#L731-L864)

**Churn, two ways.** chai uses EDM's own parameterization — a constant `min(S_churn/N, √2−1)` applied wherever `S_tmin ≤ σ ≤ S_tmax`, keyed on the *current* σ. AF3 instead switches a fixed `gamma_0 = 0.8` on above `gamma_min = 1.0`. The chai thresholds are documented with unusual care: chai's own loop compares sigmas *scaled by σ_data* (so they run 1262 → 0.007) against *raw* config thresholds — a mixed-units slip in chai, but "the weights were sampled with it, so it is the specification": churn is OFF above σ=80, i.e. 121 of 200 steps, not all 200. Scaling the thresholds by σ_data would inject 81–1236 Å of extra noise across the first 79 steps, leaving samples as partially-denoised blobs (N-CA 0.70 Å against an ideal 1.46).

Sources: [diffusion_head.py](src/alphafold3/model/network/diffusion_head.py#L127-L139), [diffusion_head.py](src/alphafold3/model/network/diffusion_head.py#L795-L803)

> [!TIP]
> The `−0.0` guard is the subtlest correctness detail in the loop: when γ=0, `t_hat² − noise_level_prev²` evaluates to IEEE negative zero, and XLA's `sqrt(−0.0)` returns NaN — not an error, a silent NaN trajectory. The fix clamps with `jnp.maximum(floor, ...)` where `floor = 1e-6` for chai (which also means chai's no-churn steps still add 1e-3 Å of noise — matched exactly) and 0.0 for AF3. If you port this sampler, this is the line that decides whether it works at all.

Sources: [diffusion_head.py](src/alphafold3/model/network/diffusion_head.py#L805-L817)

**Integration order.** The gradient is `(positions_noisy − positions_denoised)/t_hat` — but for ESMFold2 the noisy coordinates are first Kabsch-aligned onto the denoised prediction, because that model augments the state every step while its denoiser is *not* equivariant (it reads a fixed reference conformer through rotary position embeddings), so "differencing across the two frames makes `grad` a rotation as much as a gradient". The Kabsch routine itself has a platform split: standard SVD with determinant correction, or Horn's quaternion method via cyclic Jacobi sweeps on ROCm, where the local jaxlib "carries no hipSOLVER handlers" and SVD/eigh/QR/inverse fail to launch. chai's second-order step is copied verbatim rather than tidied: it *adds* the averaged correction to the already-Euler-updated position — total move `dt·grad + dt·(grad+grad')/2` — "NOT textbook Heun ... the deviation is the specification".

Sources: [diffusion_head.py](src/alphafold3/model/network/diffusion_head.py#L825-L853), [diffusion_head.py](src/alphafold3/model/network/diffusion_head.py#L661-L714)

## Orchestrating the Loop: `sample()`

`sample` fuses everything into one traced loop. Per step it vmapps over samples (`hk.vmap`, split RNG) and scans over the schedule (`hk.scan`). Two compile-time decisions are worth internalizing. First, the step index/noise-level pairs travel as **scan inputs, not in the vmapped carry**: a carry value is per-sample, so keeping the schedule there caused `t_hat` and everything derived from it (noise embedding, single conditioning, all AdaLN projections) to be traced at `num_samples × num_tokens` instead of `num_tokens`; as unbatched inputs, that work is traced once per step and broadcast. Second, **`unroll=1`, not AF3's 4**: the measured compile matrix shows unroll=4 costing 50.3 s vs 41.9 s at unroll=1 with identical runtime (0.30 s vs 0.31 s per call), because XLA compiles `unroll + (steps % unroll)` copies of the denoiser body.

Sources: [diffusion_head.py](src/alphafold3/model/network/diffusion_head.py#L743-L754), [diffusion_head.py](src/alphafold3/model/network/diffusion_head.py#L973-L992)

The initial carry comes from `sample_init`: a `num_samples`-shaped standard-normal draw scaled by `noise_levels[0]`, plus per-sample key splits — shared with the scanned path so externally driven loops reproduce the same draw. The scan's outputs carry *both* the noisy state and the denoiser's clean prediction per step (`positions_out, positions_denoised`), with the comment noting that for display you want the second: at step 0 the state is a cloud with radius of gyration 830 Å, while the prediction is already a compact structure. A `companion` frame (BioEmu2's conditioning frame) can ride in the carry and takes the *same* rotation/translation each step so the two stay in one frame. Finally, `gamma_scale_for` lets a model retire churn at scale: helixfold3 forces γ to 0 above 1400 real tokens via `model_config.SAMPLER_GAMMA_TOKEN_CUTOFF`.

Sources: [diffusion_head.py](src/alphafold3/model/network/diffusion_head.py#L905-L920), [diffusion_head.py](src/alphafold3/model/network/diffusion_head.py#L763-L789), [diffusion_head.py](src/alphafold3/model/network/diffusion_head.py#L855-L862), [diffusion_head.py](src/alphafold3/model/network/diffusion_head.py#L717-L728)

## Hooks for Parity and Guidance

Three module-level seams let external code redirect the sampler without editing it — all defaulting to `None` in real runs:

| Hook | Type | Purpose (verified from source) |
|---|---|---|
| `TRAJ_INJECT` | dict of arrays: `x0`, `rot (steps,3,3)`, `trans (steps,3)`, `eps (steps,...,3)` | Parity harness injected draws: replaces the sampler's random draws *by meaning*, so a vendor sampler and ours walk the same trajectory however each generates them |
| `DENOISED_HOOK` | `hook(positions_denoised, sigma, step) -> positions_denoised` | Applied to every denoised prediction inside the traced step (after the first denoiser call and, for chai, after the second) — the anchor point of Restraint-Guided Inference (`colabfold.rgi`), which "used to reach it by patching this module's source, which tied it to one release" |
| `SAMPLER_OVERRIDE` | `f(model, sample_config) -> None` to decline, or a replacement `g(params, batch, ...)` | Lets a caller substitute an entirely different sampler per model |

Read timing matters: `DENOISED_HOOK` is read when the model is traced, so it must be set before the first call — "a jit cache keyed without it will not see a change".

Sources: [diffusion_head.py](src/alphafold3/model/network/diffusion_head.py#L67-L85), [diffusion_head.py](src/alphafold3/model/network/diffusion_head.py#L923-L924)

## Cross-Model Sampler Matrix

Everything above composes into per-model sampler identities. This is the comparison table to reach for when a ported model misbehaves at sampling time:

| Aspect | AF3 | chai1 | boltz2 / protenix / OpenDDE | ESMFold2 | IntelliFold | helixfold3 |
|---|---|---|---|---|---|---|
| Churn law | γ=0.8 above σ>1.0 | min(80/N, √2−1) in [4e-4, 80] | AF3-style | AF3-style | AF3-style | AF3-style, ×0 above 1400 tokens |
| Schedule tail | end at σ_min | midpoints, 2N+1 | `append` / `replace` | `append` + clip at σ=256 | `extend` (N+1 steps) | AF3 |
| Step order | Euler ×1.5 | second-order averaged (×1.0) | Euler ×1.5 | Euler ×1.5 after Kabsch realign | Euler ×1.5 | Euler ×1.5 |
| Noise embedding | hardcoded constants | constants (converter folds ¼ln16 shift into bias) | constants | constants | **trained** (in checkpoint) | constants |
| Conditioning quirk | 31-class restype | affine LayerNorms, `[z_trunk, z_init]` pair input, no rel-encoding | projected-relpos concat; boltz2 biased single projection | no single track; s_inputs permutation-widened | trained Fourier | target_feat carries its own pad columns |

Sources: [diffusion_head.py](src/alphafold3/model/network/diffusion_head.py#L127-L190), [diffusion_head.py](src/alphafold3/model/network/diffusion_head.py#L253-L343), [diffusion_head.py](src/alphafold3/model/network/diffusion_head.py#L795-L853)

## Suggested Reading

For the machinery feeding this page's conditioning tracks, continue with [Pairformer Trunk & Evoformer](8-pairformer-trunk-and-evoformer); for how the sampled structure is scored, see [Confidence Heads & pLDDT/PAE](10-confidence-heads-and-plddt-pae); for why the per-model branches above exist and how their weights are transformed rather than branched, see [Porting Notes: Branches vs Weight Transforms](15-porting-notes-branches-vs-weight-transforms) and [Parity Testing Against Vendor Code](14-parity-testing-against-vendor-code); and for the companion-frame consumer, [BioEmu2 Trunk & Steering Modes](19-bioemu2-trunk-and-steering-modes).