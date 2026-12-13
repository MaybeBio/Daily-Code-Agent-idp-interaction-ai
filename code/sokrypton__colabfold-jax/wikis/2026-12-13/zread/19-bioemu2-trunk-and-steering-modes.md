

BioEmu2 (microsoft/bioemu2, checkpoint `bioemu2-preview`) is the ensemble/dynamics generator in this repository, and it is architecturally a *sibling*, not a child, of the AlphaFold 3 graph: it shares neither of AF3's two big stages. Its **trunk** is a PairMixer — Boltz's MSA module with triangle attention removed, followed by 48 blocks of triangle multiplication and a transition — and its **denoiser** is a 16-layer dual-stream (atom + token) DiT. Wrapped around the denoiser sit three **steered samplers** (`edm_gd`, `edm_fk`, `edm_fkc`) driven by ten physicality potentials. This page explains how those pieces are built, how the weights enter them, and how the steering machinery evaluates and applies potential energies during sampling.

Sources: [bioemu2.py](src/alphafold3/model/network/bioemu2.py#L1-L19), [bioemu2_steering.py](src/alphafold3/model/network/bioemu2_steering.py#L1-L16)

## Architectural Position: A Module of Its Own

BioEmu2 is deliberately isolated from the shared AF3 network graph. Everything lives in a single Haiku module, `BioEmu2`, under one scope `diffuser/~/bioemu2`, whose parameter names are the vendor's own PyTorch state-dict keys with `.` → `/` (Linear weights stay `(out, in)` layout). The only shared code paths are low-level primitives: the fused triangle-multiplication and SwiGLU transition kernels from `modules.py`, which the trunk opportunistically reuses in bfloat16.

The graph reads BioEmu2's *own* feature dict — the vendor's batch keys (`atom_pad_mask`, `token_idx_at_atom`, `contact_conditioning`, `is_dynamics_conditioned`, …), no batch axis — so featurisation is graded separately from the network.

```mermaid
flowchart TB
    subgraph FEAT["BioEmu2 feature dict (vendor keys)"]
        F1[tokens T / atoms N pad-32 / MSA rows S]
    end
    subgraph TRUNK["Trunk: sequence_embedder (recycled)"]
        IE[input_embedder<br/>→ s_inputs T×455] --> TI[trunk_init<br/>s_init, z_init]
        TI --> TP["trunk_pass ×recycle<br/>MSA module ×4 → PairMixer ×48"]
        TP -. s_prev / z_prev .-> TP
    end
    TRUNK --> DG[distogram head<br/>linear z + zᵀ]
    TRUNK --> SC[static_context<br/>pair biases, once per fold]
    subgraph DENOISE["Denoiser: structure_module"]
        SC --> DL["dual-stream layers ×16<br/>atom stream ⊕ token stream"]
        DL --> RO[readout + EDM c_skip/c_out]
    end
    subgraph STEER["Steering wrappers"]
        P1[edm_gd] --> DL
        P2[edm_fk] --> DL
        P3[edm_fkc] --> DL
    end
    F1 --> IE
```

Sources: [bioemu2.py](src/alphafold3/model/network/bioemu2.py#L1-L19), [bioemu2.py](src/alphafold3/model/network/bioemu2.py#L388-L391), [converters/bioemu2.py](converters/bioemu2.py#L23-L26)

## The PairMixer Trunk: Recycle, Not Depth

The trunk's defining property: **the single representation is never updated inside a pass — only re-projected from the previous pass by the recycle**. `trunk_init` builds static anchors once: `s_init` from a linear on `s_inputs`, `z_init` as a symmetric sum of two projections of `s_inputs`, then adds method conditioning (single embedding + outer sum of pair embeddings), the fused relative-position encoder (`_relpos`, covering residue/token offsets, chain breaks, symmetry copies), a linear over `token_bonds`, and `_contact_conditioning` (contact features with a 4–20 Å normalized threshold plus a frozen Fourier projection, routed through `encoding_unspecified` / `encoding_unselected` learnables).

Each recycle pass then injects the previous pass through layer norms and linear projections (`s_recycle`, `z_recycle`) and runs two scanned stacks:

| Stack | Layers | Per-layer update | Representation touched |
|---|---|---|---|
| MSA module | 4 | pair-weighted averaging (8 heads, c=32) → MSA transition → outer-product mean (mean over *valid* MSA rows) → tri_mul_out → tri_mul_in → pair transition | updates both `m` and `z` |
| PairMixer | 48 | tri_mul_out → tri_mul_in → transition_z | updates `z` only |

Triangle multiplication here is Boltz-2's `TriangleMultiplicationFull` (gated in/out projections, outgoing `ikd,jkd→ijd` / incoming `kid,kjd→ijd` contractions) — the **triangle attention of the Evoformer family is absent**. When the AF3 graph's fused kernels are installed, `_trimul` and `_pair_transition` transparently reroute through `modules.TRIMUL_KERNELS` / `modules.GLU_TRANSITION` in bfloat16 while `z` stays float32. A small distogram head projects `z + zᵀ` through one linear.

Sources: [bioemu2.py](src/alphafold3/model/network/bioemu2.py#L416-L434), [bioemu2.py](src/alphafold3/model/network/bioemu2.py#L436-L473), [bioemu2.py](src/alphafold3/model/network/bioemu2.py#L194-L222), [bioemu2.py](src/alphafold3/model/network/bioemu2.py#L268-L310)

This contrasts sharply with the AF3 trunk described in [Pairformer Trunk & Evoformer](8-pairformer-trunk-and-evoformer): there the pair representation is iteratively refined by Pairformer blocks; here refinement happens across *recycles* rather than within a pass.

## The Dual-Stream Denoiser: DiT adaLN-Zero, Two Streams, One Coupling

The denoiser (`structure_module`) implements EDM preconditioning exactly as `BioMoaCModel.denoise` does. Inputs are noisy coordinates in angstrom at noise level σ; conditioning uses `c_in = 1/√(σ² + σ_data²)` with `SIGMA_DATA = 16.0`, the time input `t = 0.25·ln(σ/σ_data)` fed through a frozen Fourier embedding, and output recombination `c_skip·coords + c_out·out`. Dynamics-conditioned generation (time-lag `dt`) enters through a **DampedHarmonicTimeEmbedding** — the checkpoint's own `taus` and quality-factor buffers, transposed to timescale-major order to match the vendor's — gated by `is_dynamics_conditioned`; a `coords_cond` input is similarly gated by a decay `exp(−dt/taus)·softplus(dt_gate_log_w)`.

Each of the 16 layers runs **two transformer blocks side by side** on the two streams, then couples them:

- **Atom stream** (`q`): a *windowed* AttentionPairBias with query window `W_Q = 32` and key window `W_K = 128` — keys centred on queries via a pad-then-unfold (`±48` context atoms each side), with windowed pair-bias attention.
- **Token stream** (`a`): a full AttentionPairBias over all tokens, 16 heads.
- **Coupling**: both adaLN conditions are derived from the *other* stream's broadcast (`c_to_q` gathers conditioning onto atoms; `cond` is the token-level conditioning). Mixing is symmetric: `s_to_q` concatenates `broadcast_tokens_to_atoms(a)` with `q`, `q_to_s` concatenates `gather_center_atoms(q)` with `a`, each passing through a gated SwiGLU mixer.

Conditioning follows DiT's adaLN-Zero pattern: a single 6-way split produces `(alpha, beta, gamma)` pairs for the attention and the SwiGLU transition, with the residual scaled by `gamma`.

```mermaid
flowchart LR
    subgraph L["one dual-stream layer ×16"]
        Q0[atom stream q] --> AQ["windowed pair-bias attention<br/>W_Q=32, W_K=128, 4 heads"]
        A0[token stream a] --> TA["full pair-bias attention<br/>16 heads"]
        AQ --> C1[coupling: s_to_q mixer]
        TA --> C2[coupling: q_to_s mixer]
        C1 --> Q1[q′]
        C2 --> A1[a′]
    end
    COND[conditioning s] -. adaLN-Zero α,β,γ .-> AQ
    COND -. adaLN-Zero α,β,γ .-> TA
    COND -. coupling conds .-> C1
    COND -. coupling conds .-> C2
```

> [!TIP]
> The per-layer attention pair biases depend only on trunk outputs and reference geometry — never on coordinates. `static_context` therefore computes all 16 layers' atom-window and token pair biases **once per fold** with a single `lax.map`, not once per denoising step. When the fused bfloat16 kernels are available, the layer matrices are also cast to bfloat16 once (`ctx['layers16']`), excluding the `norm_z`/`proj_z` projections that must stay precise.

Sources: [bioemu2.py](src/alphafold3/model/network/bioemu2.py#L481-L518), [bioemu2.py](src/alphafold3/model/network/bioemu2.py#L520-L576), [bioemu2.py](src/alphafold3/model/network/bioemu2.py#L176-L190), [bioemu2.py](src/alphafold3/model/network/bioemu2.py#L154-L174)

## Weight Provenance: A Rename, Not a Remap

Because the port transcribes the vendor's forward pass verbatim, the converter does no tensor surgery at all. `converters/bioemu2.py` loads the EMA state dict (`model_ema`), strips the `module.` prefix, maps `.` → `/`, and stacks the three layer stacks on a leading axis for `lax.scan`: `sequence_embedder.msa_module.layers` (4), `sequence_embedder.pairmixer_module.layers` (48), and `structure_module.layers` (16). Every other numbered component (`nn.Sequential`, short `ModuleList`s) becomes `name_<i>`, e.g. `cond.2.weight` → `cond_2/weight`.

Only two checkpoint tensors are dropped, each with a recorded reason: `n_averaged` (AveragedModel bookkeeping) and `token_bonds.weight` — the vendor's `BioMoaCModel` builds a second token-bond projection that the serial forward never calls (the trunk reads `sequence_embedder.token_bonds`); only a context-parallel wrapper would use it. Conversion is guarded two ways: an element-count check (`n_in == n_out`) and the written shape table `network/bioemu2_params.json`, which the graph itself reads at import (`_load_shapes`) to construct every parameter — so the graph and the weights cannot drift apart. The deeper converter machinery is covered in [Converter Registry & Weight Remapping](11-converter-registry-and-weight-remapping).

Sources: [converters/bioemu2.py](converters/bioemu2.py#L1-L19), [converters/bioemu2.py](converters/bioemu2.py#L27-L44), [bioemu2.py](src/alphafold3/model/network/bioemu2.py#L570-L581)

## Steering Modes: Potentials, Schedules, Samplers

Steering is sampled-particle physics: **every sample is a particle, and resampling couples them**, so the samplers step all particles together in one `hk.scan` rather than `vmap`-ing one particle. Steering quantities that vary per step — the sigma schedule, each potential's resolved parameters at that step's normalized time, whether the step resamples — are computed **on the host** and scanned over as constants.

### The Ten Default Potentials

`DEFAULT` transcribes BioEmu2's `get_default_potentials` as `(type, parameters, constructor-args)` specs. Parameters may be scalars or schedules; the three schedule families are `exponential(start, end, alpha)`, `piecewise(thresholds, values)`, and `linear(start_t, end_t, start_val, end_val)`, parsed back out of YAML `_target_` classes (`ExponentialInterpolation`, `PiecewiseStepFunction`, `LinearInterpolation`). Each potential also carries a `guidance_interval` (apply its gradient every *k*-th inner GD step) and `guidance_weight` / `resampling_weight` (defaults: 0 and 1 respectively).

| Potential | Purpose | Notable parameters |
|---|---|---|
| `SymmetricChainCOMPotential` | keeps symmetric chains' centres-of-mass apart | buffer: exponential 1.0→5.0 (α=−2); interval 4, weights 0.5 |
| `InterChainVDWOverlapPotential` | cross-chain steric clash, dense masked sums within 10 Å | piecewise weights: 0.125 before t=0.4 then 0; buffer 0.225 |
| `IntraChainVDWOverlapPotential` | same, within chains, minus bonded-pair exclusions | identical piecewise schedule |
| `PoseBustersPotential` | RDKit bond/angle/clash bounds for ligands | bond/angle/clash buffers 0.20/0.20/0.15 |
| `ChiralAtomPotential` | flat-bottom dihedral keeps chirality | buffer 0.5236 rad (≈30°) |
| `StereoBondPotential` | preserves double-bond E/Z stereochemistry | buffer 0.5236 rad around π |
| `PlanarBondPotential` | planarity via improper dihedrals | buffer 0.2618 rad |
| `PolymerLocalClashPotential` | local backbone clash | minimum_distance 2.0 |
| `BondLengthPotential` | bond lengths vs stereo-chemistry reference | `sigma_tolerance=10.0` |
| `BondAnglePotential` | bond angles vs reference | `sigma_tolerance=10.0` |

Custom potential sets come from a BioEmu2 `--potentials` YAML via the `BIOEMU2_POTENTIALS` environment variable; only BioEmu2's own potential and schedule classes can be named, since your own potential would be Python this port cannot run.

> [!TIP]
> An empty `potentials:` list in the YAML is **refused** with an error pointing you at the plain `edm` sampler — the vendor silently runs it unsteered (with a warning), but this port refuses to sample without the steering you explicitly asked for.

Sources: [bioemu2_steering.py](src/alphafold3/model/network/bioemu2_steering.py#L18-L77), [bioemu2_steering.py](src/alphafold3/model/network/bioemu2_steering.py#L87-L122), [bioemu2_steering.py](src/alphafold3/model/network/bioemu2_steering.py#L312-L331)

### The Three Steered Samplers (Plus Plain `edm`)

All samplers share the Karras sigma schedule — `num_steps` levels from `SIGMA_MAX=160` down to `SIGMA_MIN=0.0004` with `RHO=7`, scaled by `SIGMA_DATA` — and per-step **augmentation**: each particle is randomly rotated and translated (normalised-Gaussian-quaternion rotations, masked-mean centring), which the noise and energies are invariant to by construction. Energies are per-particle `(n_specs, P)` tensors; flat-bottom potentials use a zero-subgradient norm mirroring `torch.linalg.norm`.

| Mode | Preset | Mechanism | Key hyperparameters |
|---|---|---|---|
| Unsteered | `edm` | plain EDM sampling | — |
| Gradient guidance | `edm_gd` | `resampling_interval=None`; up to `num_gd_steps=20` gradient-descent updates applied to the denoised estimate `x0`, each active spec's gradient scaled by its time-resolved `guidance_weight` and gated by its `guidance_interval` | `step_scale`, `noise_scale`, `gamma_0=0.8`, `gamma_min=1.0` |
| + Feynman-Kac resampling | `edm_fk` | same guidance **plus** systematic resampling every `resampling_interval=3` steps within groups; particle weights combine the energy log-ratio `e_prev − energy` (scaled by `fk_lambda=4.0`) with a Gaussian log-likelihood correction | `resampling_group_size` (default = P) |
| Feynman-Kac corrector | `edm_fkc` | weights updated by differentiating the potential **through the denoiser** (`hk.value_and_grad` w.r.t. x and σ); optionally nudges the trajectory itself (`−0.5·var·β_hat·∂U/∂x`) | `weight_update='smc'\|'guidance'`, `reheat='sigma'\|'gamma'`, `beta_power=4.0`, ESS threshold 0.9 or fixed interval |

`edm_fk`'s resampling uses `systematic_resample` with one uniform per group and resets accumulated energies when weights fire. `edm_fkc` is the mathematically heaviest: under `weight_update='guidance'` each step computes `∂U(D(x,σ̂))/∂x` and `/∂σ̂`, folds the σ-space integral correction (`align` term) and the `(β_n·e_n − β_c·e_c)` boundary terms into the log-weights, and resamples when the group's effective sample size drops below the threshold. Because a `lax.scan` cannot raise, the first non-finite energy or log-weight is carried out in a `bad` step index for the caller to raise on.

```mermaid
flowchart TD
    S[schedule: Karras sigmas ×16 Å] --> AUG[augment: random rigid per particle]
    AUG --> N[noise x + σ̂·eps]
    N --> D[denoise → x0]
    D --> G{mode?}
    G -- edm --> U[Euler update after Kabsch align]
    G -- edm_gd / edm_fk --> GD[inner GD on Σ w_i·U_i, interval-gated]
    GD --> RW{resampling_interval set?}
    RW -- no --> U
    RW -- yes, edm_fk --> FK[grouped softmax of λ·log-g + LL] --> SR[systematic resample] --> U
    G -- edm_fkc --> VJ[value_and_grad of U∘D w.r.t. x, σ] --> LW[β-weighted logw update] --> ESS{ESS < 0.9?} --> SR2[systematic resample] --> U2[corrected Euler step]
```

Sources: [bioemu2_steering.py](src/alphafold3/model/network/bioemu2_steering.py#L335-L362), [bioemu2_steering.py](src/alphafold3/model/network/bioemu2_steering.py#L431-L601), [bioemu2_steering.py](src/alphafold3/model/network/bioemu2_steering.py#L603-L703)

### Topology Tables and Host Precompute

The potentials never see coordinates in isolation — they read **tables** built on the host by `pipeline/bioemu2_steering.py`, a numpy transcription of the vendor's `feats/geometry_topology/rdkit_constraints` and the `prepare()` half of `potentials.py`. The bond graph is the vendor's `topology_from_structure`: MDTraj's standard residue bonds (verified to be each residue's own CCD heavy-atom bonds), O3′–P links between adjacent nucleotides, C–N links between adjacent protein residues, and explicit template/declared bonds. `host_tables` then derives, per run: planar-improper index pairs from the 6-tuple planar-bond index, the symmetric-chain-pair filter (only chains with more than one residue), and per-spec bond/angle bounds resolved at each spec's own `sigma_tolerance`.

Two inputs are fetched and cached on first use rather than redistributed: the bond-length/angle reference tables (`stereo_chemistry.yaml`, CCP4 MON_LIB via OpenStructure with geostd link data) pulled from `microsoft/bioemu2` at the pinned commit `7846769`, and Boltz-1's CCD pickle (RDKit molecules) from Hugging Face. The cache location honours `BIOEMU2_STEERING_CACHE` (default `~/.cache/alphafold3/bioemu2`). Ligand-dependent tables (PoseBusters, chirality, stereo-bond, planarity) read the CCD; D-amino acids are mapped to their L forms and a 118-entry VDW radius table is compiled in.

Sources: [pipeline/bioemu2_steering.py](src/alphafold3/model/pipeline/bioemu2_steering.py#L1-L60), [bioemu2_steering.py](src/alphafold3/model/network/bioemu2_steering.py#L127-L152)

## Determinism and the Parity Harness

Every random draw in the steered samplers can be **injected**: the initial positions (`x0`), each step's rotation, translation and noise (`rot`, `trans`, `eps`), and each resampling's uniform. Injection flows through `_per_step_injection` into the scan payloads, which is how the parity harness replays stock BioEmu2's exact trajectories — the discipline behind [Parity Testing Against Vendor Code](14-parity-testing-against-vendor-code). A module-level `TRACE` list additionally collects each step's `(k, resampled?, FK weights, indices, energies)` via `jax.debug.callback` for development forensics. Because both steered files are position-for-position transcriptions of the vendor at commit `7846769`, any divergence is expected to be JAX/PyTorch numerics, not logic.

Sources: [bioemu2_steering.py](src/alphafold3/model/network/bioemu2_steering.py#L10-L26), [bioemu2_steering.py](src/alphafold3/model/network/bioemu2_steering.py#L365-L429)

## Where to Go Next

- How this module is registered and selected at inference: [Model Registry & Per-Model Config](7-model-registry-and-per-model-config)
- The AF3 diffusion machinery BioEmu2 deliberately *doesn't* reuse: [Diffusion Sampler & Noise Embedding](9-diffusion-sampler-and-noise-embedding)
- Building the BioEmu2 feature dict from inputs: [Templates & Featurisation](21-templates-and-featurisation)
- Auditing the rename-conversion against the checkpoint: [Coverage Audit for Unmapped Tensors](13-coverage-audit-for-unmapped-tensors)
- Porting philosophy for vendor-transcribed graphs: [Porting Notes: Branches vs Weight Transforms](15-porting-notes-branches-vs-weight-transforms)