

This page dissects the exact incremental engine that makes ThermoIDP practical at deep-mutational-scan (DMS) scale. Instead of re-scoring every mutant sequence from scratch, the engine performs a one-time **O(L) wild-type precomputation**, then evaluates each variant as an **O(m·k + m²) delta patch** (m = number of substitutions, k = window length), with a documented **< 1e-12 numerical parity guarantee** against full-sequence evaluation. We cover the cached wild-type scaffold, the single- and multi-substitution patch pipelines, the assembly of channel deltas into mode scores, and the backend dispatch that selects Rust, NumPy, or pure Python execution.

Sources: [core.py](src/thermoidp/core.py#L1-L17), [scorer.rs](rust/src/scorer.rs#L1-L7)

## The Computational Problem: Why Incremental?

The naive approach — applying each mutation, rebuilding all sliding-window energies, and re-summing softplus terms over the whole sequence — costs O(L²) per variant under the full-sequence evaluation model stated in the module contract. An exhaustive single-mutation scan generates **19 × L** variants, so brute-force rescaling scales as O(L³) in sequence length. The incremental algorithm amortizes this: the wild-type state is built once per reference sequence in O(L), and each variant touches only the windows and residues whose energies can actually change — at most `k_b` windows and `2k_b − 1` residues for a single substitution.

The speedup is architectural, not approximate: the docstring for `ThermoIDPPredictor` explicitly guarantees that incremental updates agree with brute-force sequence scoring to better than 1e-12. The complexity contract is identical across the Python engine and the Rust accelerator (`scorer.rs` module header).

| Strategy | Per-variant cost | Full DMS scan (19·L variants) | Fidelity |
|---|---|---|---|
| Full-sequence re-evaluation | O(L²) | O(L³) | Reference |
| Incremental patch | O(m·k + m²) | O(L·k) | < 1e-12 parity (documented contract) |

Sources: [core.py](src/thermoidp/core.py#L437-L444), [scorer.rs](rust/src/scorer.rs#L1-L7)

The full pipeline has two phases — a per-wild-type scaffold build and a per-variant patch loop — that share one cached state object:

```mermaid
flowchart LR
    subgraph Phase1["Phase 1 - O(L), once per wild type"]
        A["WT sequence"] --> B["Prefix sums<br/>charges + per-channel"]
        A --> C["Exponential sweeps<br/>Q_scr, C_vec, L2_vec, R2_vec"]
        B --> D["Window arrays<br/>wqb, w_h, w_hx, w_hy, w_a"]
        D --> E["Per-residue caches<br/>gd, gi, gm, ga, sp caches, p_core"]
        E --> F["WT macrostates<br/>phi_dry, phi_int, phi_mix, phi_amph, neg_g_celec"]
    end
    subgraph Phase2["Phase 2 - O(m·k + m²), per variant"]
        G["mutation list<br/>(pos, aa)"] --> H["scale-table deltas<br/>dq, daq, dg per channel"]
        H --> I["window patch<br/>quadratic charge penalty"]
        I --> J["residue patch<br/>softplus + sigmoid deltas"]
        J --> K["Green's electrostatics<br/>O(1) or O(m²)"]
        K --> L["delta vector<br/>5 channels"]
    end
    F -.->|"cached state dict"| H
    L --> M["macrostate assembly<br/>lse2 / lse3 vs WT"]
    M --> N["MutationScore"]
```

Sources: [core.py](src/thermoidp/core.py#L516-L684), [core.py](src/thermoidp/core.py#L686-L1006)

## Phase 1: The O(L) Wild-Type Scaffold

`_prepare_wt_state_pure` builds every quantity that a mutation could perturb, once. The construction leans on three algorithmic primitives:

**Prefix sums.** Cumulative charge arrays (`cs_q`, `cs_aq`) and per-channel cumulative energies are built in one pass, so any sliding-window sum — a β-sheet window's mean transfer energy, a helix window's net charge — is a two-point subtraction `cs[w+k] − cs[w]` in O(1).

Sources: [core.py](src/thermoidp/core.py#L543-L561), [core.py](src/thermoidp/core.py#L563-L577)

**Exponential decay sweeps.** The screened charge field `Q_scr` is computed by forward/backward sweeps with decay `a = e^(−1/l_s)`, giving each residue a screened version of its charge including neighbors within screening length `l_s`. The same sweep machinery later produces `C_vec`, `L2_vec`, and `R2_vec`, which decompose pairwise electrostatic interactions so that mutation cross-terms become O(1) lookups.

Sources: [core.py](src/thermoidp/core.py#L540-L556), [core.py](src/thermoidp/core.py#L629-L639)

**Softplus sparsification caches.** For each β channel (dry, interface, mix), the closure `_wt_beta` computes per-residue window-mean free energies `g_res`, their softplus activations `sp = softplus(−b·g_res)`, and the macrostate potential `φ = Σsp / b`. The helix channel repeats this with an amphipathic dipole term (`hypot` of per-residue `cos/sin` moment components). Finally, core-burial probabilities `p_core[i] = 1/(1+exp(b_b·min(g_dry, g_int)))` (clamped to ±40) and the scalar aggregates `A_wt`, `B_wt`, `g_celec_wt` close out the state.

Sources: [core.py](src/thermoidp/core.py#L563-L581), [core.py](src/thermoidp/core.py#L597-L613), [core.py](src/thermoidp/core.py#L615-L627)

Every cached asset exists because a specific patch consumes it. This is the dependency map — if you are modifying the engine, this table is the contract for what a mutation is allowed to invalidate:

| Scaffold asset | Role | Consumed by patch stage |
|---|---|---|
| `wqb` (window net charge), `q_pen_b` | β-window charge-stack penalty | Quadratic window patch |
| `gd`, `gi`, `gm` + `sp_d/i/m` | Per-residue β-channel energies and softplus caches | Softplus delta accumulation |
| `w_h`, `w_hx`, `w_hy`, `w_qa`, `w_a` | Helix window energy decomposition (linear + dipole + anionic terms) | Helix window patch |
| `ga`, `sp_a` | Helix per-residue energies and softplus cache | Helix residue update |
| `p_core`, `cs_p` | Burial probabilities + their prefix sums | Sigmoid updates, electrostatic cross-terms |
| `Q_scr`, `C_vec`, `L2_vec`, `R2_vec`, `a_pow` | Screened-charge field and its Green's-function decomposition | Core electrostatics delta |
| `A_wt`, `B_wt`, `wt_v` | WT electrostatic aggregates and macrostate vector | Final delta subtraction |

Sources: [core.py](src/thermoidp/core.py#L641-L684)

> [!TIP]
> The softplus caches (`sp_d`, `sp_i`, `sp_m`, `sp_a`) are what make the delta trick exact rather than approximate: the patch computes `softplus(−b·g_new) − sp_wt` per touched residue and sums only these deltas, sidestepping any resummation over untouched residues. Numerical identity is preserved because the untouched terms cancel algebraically, not statistically.

## Phase 2a: Single-Substitution Patch — O(k)

`_eval_single_pure(st, p, ma)` is the workhorse for the dominant DMS case (one substitution). It begins with an identity short-circuit — substituting a residue with itself returns five zeros — then assembles seven scalar deltas purely from 20-entry scale-table lookups: `Δq`, `Δ|q|`, and per-channel `Δg_dry`, `Δg_int`, `Δg_mix`, `Δg_hel`, `Δhv` (dipole value). These tables derive from the published chemistry scales; their composition into channels is covered in [Chemistry Scales Reference](7-chemistry-scales-reference) and [Additive Energy Channels](8-additive-energy-channels).

Sources: [core.py](src/thermoidp/core.py#L686-L703)

**The β-channel window patch.** A substitution at position `p` can only alter β windows whose span covers `p` — indices `wb0 = max(0, p−k_b+1)` through `wb1 = min(n_wb−1, p)`, at most `k_b` of them. The engine's key algebraic move is expanding the window charge-stack penalty quadratically around the wild-type value:

```
Δq_pen = ½·U_stack·(2·wqb[w]·Δq + Δq² + Δ|q|)
```

This is exact because `(wq + Δq)² − wq² = 2·wqb·Δq + Δq²`, and the absolute-charge term contributes linearly. Each affected window's total delta is `Δg_channel + Δq_pen`, and a tiny local prefix sum over just those windows yields the patched per-residue means.

Sources: [core.py](src/thermoidp/core.py#L705-L722)

**The residue patch.** Only residues `r ∈ [wb0, wb1 + k_b − 1]` (at most `2k_b − 1`) see changed window means. For each, the engine patches `g_new = g + Σpatch·inv_cnt`, accumulates softplus deltas for all three β channels, and recomputes the burial sigmoid — including a screened-charge correction `q_loc = Q_scr[r] + Δq·a^|r−p|` that is exact for the exponential decay kernel. Channel potentials finalize as `Δφ = ΣΔsp / b`.

Sources: [core.py](src/thermoidp/core.py#L724-L773)

**The helix patch** mirrors this structure with one twist: the amphipathic term is nonlinear in the dipole vector, so the patch recomputes `hypot(w_hx + Δhx, w_hy + Δhy)` per affected window — still only `k_a` windows — rather than expanding it.

Sources: [core.py](src/thermoidp/core.py#L775-L812)

**Core electrostatics in O(1).** The wild-type scaffold precomputed `C_vec` (linear response of Σp·Q_scr² to a charge change at each site) and `L2_vec`/`R2_vec` (self-interaction halves). The mutation updates collapse to:

```
A_mut = A_wt + 2·Δq·C_vec[p] + Δq²·(L2_vec[p] + R2_vec[p] − p_core[p]) + Σ_r Δp_r·q_loc_r²
B_mut = B_wt + Σ_r Δp_r
Δ(−g_celec) = −A_mut/(B_mut + 1)·RT_KCAL − wt_v[4]
```

A single substitution therefore costs O(k_b + k_a) total — three window loops, three residue loops, and one constant-time Green's update:

```mermaid
flowchart TB
    P["(p, ma)"] --> D1["delta tables<br/>dq, daq, dg_dry, dg_int, dg_mix, dg_hel, dhv"]
    D1 --> B1["beta windows: at most k_b<br/>dq_pen quadratic expansion"]
    B1 --> B2["residues: at most 2k_b-1<br/>softplus deltas + sigmoid dp"]
    B2 --> E1["dphi_dry, dphi_int, dphi_mix"]
    D1 --> H1["helix windows: at most k_a<br/>dipole patch via hypot"]
    H1 --> H2["residues: at most 2k_a-1<br/>softplus delta"]
    H2 --> E2["dphi_amph"]
    B2 --> E3["A_mut, B_mut<br/>O(1) Green's update"]
    E1 --> OUT["5-channel delta vector"]
    E2 --> OUT
    E3 --> OUT
```

Sources: [core.py](src/thermoidp/core.py#L814-L819)

## Phase 2b: Multi-Substitution Sparse Accumulation — O(m·k + m²)

`_eval_multi_pure` generalizes the patch to m substitutions without ever materializing the mutant sequence. Instead of arrays indexed by position, it uses **sparse dictionaries as accumulators**: `wb_set` merges per-window channel deltas from all mutations (skipping synonymous substitutions), then `rb_acc` fans each patched window delta out to its covered residues. The quadratic penalty now uses the *aggregate* `Δq` per window — correct because the penalty depends on the window's net charge, and charge deltas within a window superpose before squaring.

Sources: [core.py](src/thermoidp/core.py#L821-L890), [core.py](src/thermoidp/core.py#L861-L874)

A subtle dispatch: if exactly one position survives the synonymous filter, the multi evaluator delegates to `_eval_single_pure` (L851–852), keeping the single-mutation fast path reachable even from mixed input lists.

**Pairwise electrostatics.** The genuinely new cost lives in the charged cross-terms. For every pair of charge-changing mutations `(p_i, Δq_i), (p_j, Δq_j)`, the interaction delta uses the precomputed decomposition:

```
D_ij = a^|p_i − p_j| · (L2_vec[lo] + (cs_p[hi] − cs_p[lo+1]) + R2_vec[hi])
A_mut += 2·Δq_i·Δq_j·D_ij
```

where `cs_p` is the prefix sum of `p_core` between the two sites. Each pair is O(1), so m mutations contribute O(m²) — the second term of the complexity contract. The burial-driven term `ΣΔp·q_loc²` then accumulates every mutation's charge contribution at each residue whose burial probability moved.

Sources: [core.py](src/thermoidp/core.py#L972-L1006)

> [!TIP]
> Multi-mutant scores are order-invariant by construction: deltas are accumulated into dictionaries keyed by window/residue, and the quadratic penalty aggregates charge deltas per window before squaring — so `E22G:D23N` and `D23N:E22G` produce bit-identical results. This is precisely what the cross-language parity suite exercises with arbitrary-order multi-mutants (see [Cross-Language Parity Testing](20-cross-language-parity-testing)).

## From Channel Deltas to Mode Scores

The patch produces a 5-vector `(Δφ_dry, Δφ_int, Δφ_mix, Δφ_amph, Δ(−g_celec))`. `score_variants_raw` then combines these with the wild-type macrostate vector under three tiers, each with a distinct equilibrium treatment:

| Mode | `score_key` | Combination rule |
|---|---|---|
| `zs_additive` | `pred_additive` | `Δφ_mix + Δφ_amph + Δ(−g_celec)` — no state re-weighting, robust to domain cropping |
| `zs_2macro` | `pred_2macro` | `[lse2(φ_mix+Δ, φ_amph+Δ) − lse2_wt] + Δ(−g_celec)` |
| `zs_3macro` | `pred_3macro_seq` | `[lse3(φ_dry+Δ, φ_int+Δ, φ_amph+Δ) − lse3_wt] + Δ(−g_celec)` |
| `zs_3macro_cg` | `pred_3macro_cg` | `zs_3macro` + `P_beta_wt · (−ΔF_mono/4.184)` coarse-grained term |

Sources: [core.py](src/thermoidp/core.py#L1130-L1162), [core.py](src/thermoidp/core.py#L1164-L1174)

Two details matter for advanced users. First, the 3-macrostate log-sum-exp runs over the ordered states `(dry, int, amph)` — the *mix* channel enters only the additive and 2-macro tiers; the Boltzmann weights themselves (`P_dry_wt`, `P_beta_wt`, …) are derived in [Macrostate Potentials and Boltzmann Weights](9-macrostate-potentials-and-boltzmann-weights). Second, the coarse-grained term is gated by the wild-type β probability (`cg_gate = p_beta_wt` when `gate_cg=True`), coupling the assembly-likelihood prior to the CALVADOS-2 free-energy perturbation — the simulation side is documented in [Zwanzig Free-Energy Perturbation](16-zwanzig-free-energy-perturbation).

Sources: [core.py](src/thermoidp/core.py#L1130-L1136), [core.py](src/thermoidp/core.py#L1164-L1170)

Alongside the macrostate deltas, `_compute_local_scale_deltas` decomposes each variant into raw published-scale contributions (hydropathy, octanol/interface transfer, β/helix propensities, proline penalty, charge stacking, Δcharge/Δaromatic counts). The `BiophysicalBreakdown` docstring states the exact identities these must satisfy — e.g. `0.5·(Δkd + Δoct) + Δβ + Δpro + Δstack == Σ Δg_mix_b` — making the breakdown an auditable ledger rather than an approximation.

Sources: [core.py](src/thermoidp/core.py#L1008-L1040), [core.py](src/thermoidp/core.py#L186-L193)

## Backend Dispatch and Parity Guarantees

`score_variants_raw` selects an execution engine with a strict precedence chain:

```mermaid
flowchart TD
    S["score_variants_raw"] --> R{"backend in auto/rust<br/>AND default physics<br/>AND thermoidp_rs importable?"}
    R -->|yes| RS["Rust score_deltas_idx<br/>rayon-parallel batch"]
    R -->|no| N{"NumPy available AND<br/>n variants >= 64?"}
    N -->|yes| NP["NumpyEngine.score_deltas"]
    N -->|no| PU["Pure Python loop<br/>_eval_single_pure / _eval_multi_pure"]
    RS --> ASM["macrostate assembly"]
    NP --> ASM
    PU --> ASM
```

Sources: [core.py](src/thermoidp/core.py#L1065-L1128)

> [!TIP]
> The Rust path is gated on `_is_default_physics` — a bitwise-exact check that every hyperparameter (`k_b=13, k_a=11, hb_offset=RT_KCAL, l_s=15, T_macro=RT_KCAL, stack_mult=1.5, beta_mode='sqrt_k'`) matches the calibrated default. Custom physics silently falls back to Python/NumPy rather than producing divergent numbers, trading peak speed for a single source of numerical truth.

The Rust engine is a structural mirror, not a port-in-spirit: `ScorerConfig` reproduces the identical defaults, `WtState` reproduces the identical cache fields (`c_vec`, `l2_vec`, `r2_vec`, `cs_p`, …), and its `wt_beta` closure performs the same prefix-sum/softplus construction — all under `#![forbid(unsafe_code)]`, with optional `rayon` data parallelism. Backend mechanics, PyO3 transfer, and the parity test methodology are treated in [Safe Rust Performance Design](13-safe-rust-performance-design), [PyO3 Zero-Copy Bindings](14-pyo3-zero-copy-bindings), and [Optional NumPy Backend](21-optional-numpy-backend).

Sources: [scorer.rs](rust/src/scorer.rs#L70-L92), [scorer.rs](rust/src/scorer.rs#L280-L300), [scorer.rs](rust/src/scorer.rs#L333-L347), [scorer.rs](rust/src/scorer.rs#L419-L447)

## Public API Surface for Mutation Scoring

Three entry points expose the incremental engine, each targeting a different workload shape:

| API | Signature focus | Workload |
|---|---|---|
| `thermoidp.score_mutations` (module-level) | `(wt_seq, mutations, mode="zs_additive", backend="auto")` → `List[MutationScore]` | Ad-hoc variant lists, `E22G:D23N` strings or 0-based pairs |
| `ThermoIDPPredictor.score_mutations` | Reuses one predictor (and its backend wiring) across calls | Repeated scoring against one WT under several modes |
| `scan_single_mutants` | Generates all `19 × L` non-synonymous substitutions internally | Exhaustive saturation scans |
| `score_dms_csv` | Streams a DMS CSV (incl. `.gz`), optional zero-shot fusion columns | Full deep-mutational-scan files |

Sources: [core.py](src/thermoidp/core.py#L1311-L1345), [core.py](src/thermoidp/core.py#L1202-L1308), [core.py](src/thermoidp/core.py#L1348-L1365), [core.py](src/thermoidp/core.py#L1368-L1399)

`scan_single_mutants` is the clearest demonstration of why the algorithm exists: it materializes every `f"{wt_aa}{pos}{aa}"` token (skipping synonymous substitutions unless requested), then hands the whole list to `score_mutations` with `validate_wt=False` — one O(L) scaffold, 19·L O(k) patches. Every `MutationScore` returned carries the full `BiophysicalBreakdown`, so downstream analysis can attribute any score change to specific physical channels without re-running the engine.

Sources: [core.py](src/thermoidp/core.py#L1348-L1365), [core.py](src/thermoidp/core.py#L1292-L1307)

## Where to Go Next

The incremental algorithm consumes the physical constants assembled in [Chemistry Scales Reference](7-chemistry-scales-reference) and the channel composition defined in [Additive Energy Channels](8-additive-energy-channels); the equilibrium semantics of `lse2`/`lse3` assembly belong to [Macrostate Potentials and Boltzmann Weights](9-macrostate-potentials-and-boltzmann-weights). To understand why the Rust dispatch is safe and fast, continue with [Safe Rust Performance Design](13-safe-rust-performance-design) and [PyO3 Zero-Copy Bindings](14-pyo3-zero-copy-bindings); to see how parity is proven rather than assumed, read [Cross-Language Parity Testing](20-cross-language-parity-testing), and for how these scores are validated end-to-end, [ProteinGym Benchmark Methodology](22-proteingym-benchmark-methodology).