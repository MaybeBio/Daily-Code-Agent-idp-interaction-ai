

ThermoIDP's central statistical-mechanical claim is that a sequence alone determines the equilibrium populations of a small set of assembly macrostates — dry β-sheet aggregation, membrane-interface β-aggregation, and amphipathic α-helical nucleation. This page explains exactly how the engine converts published physicochemical scales into four **macrostate potentials** (φ), how those potentials become **Boltzmann weights** (P) through a 298 K softmax, and how mutation scores are expressed as exact free-energy differences between macrostate partition functions. Everything here is verifiable in `src/thermoidp/core.py` and its bit-exact Rust mirror `rust/src/scorer.rs`; for the chemistry scales that feed the per-residue tables, see [Chemistry Scales Reference](7-chemistry-scales-reference), and for the fully additive (macrostate-free) channel, see [Additive Energy Channels](8-additive-energy-channels).

## The Four Assembly Macrostates

The engine maintains four grand-canonical potentials per sequence: `phi_dry_beta`, `phi_int_beta`, `phi_mix_beta`, and `phi_amph_alpha`, plus a core-electrostatic term `neg_g_core_elec` that is *not* part of the macrostate partition but is added to every score. Each potential aggregates a different physical hypothesis about how an intrinsically disordered region nucleates ordered assembly, and each is built from a distinct per-residue free-energy table defined once in the predictor constructor. The `WTMacrostateSummary` dataclass packages the potentials and their Boltzmann populations as the public wild-type report, with dictionary keys like `P_dry_wt` and `P_beta_wt` for downstream consumers.

Sources: [core.py](src/thermoidp/core.py#L80-L105), [core.py](src/thermoidp/core.py#L488-L501)

| Potential | Assembly hypothesis | Per-residue energy table | Sliding window | Local inverse temperature |
|---|---|---|---|---|
| `phi_dry_beta` | Dry β-sheet burial | `g_dry_b = −½·KD + ΔG_β/α + 1.5·u_stack·Q²` | `k_b = 13` | `b_b = √13/RT` |
| `phi_int_beta` | Interfacial β-aggregation | `g_int_b = (ΔG_woct − RT) + ΔG_β + stack` | `k_b = 13` | `b_b = √13/RT` |
| `phi_mix_beta` | Mixed/hybrid β channel | `g_mix_b = ½(KD_kcal + ΔG_wif,sc) + ΔG_β + stack` | `k_b = 13` | `b_b = √13/RT` |
| `phi_amph_alpha` | Amphipathic α-helix at anionic membrane | `g_hel_a = ΔG_wif + ΔG_helix_abs` (window adds moment + charge terms) | `k_a = 11` | `b_a = √11/RT` |

Sources: [core.py](src/thermoidp/core.py#L488-L501), [core.py](src/thermoidp/core.py#L533-L538)

The composition of each table is deliberately traceable to primary literature: `TUP_DG_BA = −RT·ln(P_β/P_α) + 3.16·isPro` converts Chou–Fasman conformational parameters into a β-vs-α free-energy bias; `TUP_DG_BETA = −RT·ln(P_β) + 3.16·isPro` converts β-propensity into an absolute pseudo-free energy; and the Pace & Scholtz helix scale is anchored by subtracting 0.40 so that the α channel is comparable in magnitude to the β channels. Every table entry is a published number — zero fitted parameters.

Sources: [scales.py](src/thermoidp/scales.py#L144-L152), [scales.py](src/thermoidp/scales.py#L1-L24)

## The Softplus Mean-Field Potential: A Local Two-State Partition Function

Each β-macrostate potential is computed by the `_wt_beta` closure, which performs the same three-step reduction for any per-residue table: prefix-sum window free energies, average them into per-residue local free energies `g_res`, then apply `softplus(−β·g_res)` and divide the sum by β. The result is exactly φ = (1/β) · Σᵢ ln(1 + e^(−β·gᵢ)) — the log of a product of independent per-residue two-state partition functions where state 0 is "unbound/loop" and state gᵢ is "buried/aggregated". In the large-β limit each term collapses to min(0, gᵢ), so only residues whose window-averaged energy is *favorable* contribute to the potential; large positive penalties are silently absorbed.

Sources: [core.py](src/thermoidp/core.py#L563-L577), [core.py](src/thermoidp/core.py#L579-L581)

The window geometry and temperature scaling are the model's only structural choices. Window bounds `lo_b[i]..hi_b[i]` enumerate every length-13 window containing residue i, and `inv_cnt_kb[i]` normalizes by the number of such windows times k_b, so `g_res` is a true local mean. The inverse temperature defaults to `b_b = √k_b/RT ≈ 6.09 (kcal/mol)⁻¹` under `beta_mode="sqrt_k"` (alternatives: `"k"` and `"1"`), which sharpens the local partition well below thermal noise — effectively a confidence weighting that a 13-residue consensus is more reliable than a single-residue measurement.

Sources: [core.py](src/thermoidp/core.py#L521-L527), [core.py](src/thermoidp/core.py#L533-L541)

> [!TIP]
> The softplus potential is a *soft-min*, not a sum of energies: as β grows, φ → Σ min(0, gᵢ). This is why ThermoIDP tolerates aggressive scale choices (e.g., charged residues with strongly positive transfer free energies) without destabilizing scores — unfavorable residues saturate at zero contribution instead of poisoning the potential.

The amphipathic α potential follows the same pattern but replaces the plain window sum with an amphipathicity-functional: `w_a = w_h − ½·|hydrophobic moment| + G_mem·ΣQ`, where the moment vector `(w_hx, w_hy)` sums `δhv·(cos 100°·i, sin 100°·i)` over the 11-residue α-window — a discrete 100°-per-residue helix wheel. `δhv = −ΔG_wif,sc` makes the moment a hydrophobic moment proper (hydrophobic sidechains point one way), `G_MEM_ANIONIC_KCAL = −0.58` adds Gouy–Chapman stabilization per unit positive window charge, and the −½·|moment| term rewards segregation of hydrophobic and polar faces. The resulting per-residue averages pass through the identical softplus at `b_a = √k_a/RT` to yield `phi_amph`.

Sources: [core.py](src/thermoidp/core.py#L583-L613), [scales.py](src/thermoidp/scales.py#L119-L120)

## Charge Stacking and Debye Screening Inside Windows

Two electrostatic ingredients modify every β-window free energy before averaging. First, `q_pen_b = ½·u_stack·(ΣQ)² + ½·u_stack·|ΣQ|` penalizes net charge inside a stacking window using the Debye–Hückel in-register cross-β stacking unit `u_stack = 2·0.7155·RT/0.48·e^(−1.274·0.48)` computed at 298 K and 0.15 M NaCl — like charges in register physically destabilize a β-sheet stack. Second, the per-residue screened charge `Q_scr` is computed by a forward/backward exponential sweep with decay `e^(−1/l_s)`, `l_s = 15`, giving each residue a Debye-screened view of its neighborhood's net charge; `Q_scr` is reused later by the core-electrostatics channel.

Sources: [core.py](src/thermoidp/core.py#L540-L556), [core.py](src/thermoidp/core.py#L558-L561), [scales.py](src/thermoidp/scales.py#L115-L117)

## Core Electrostatics: p_core and the Screened Green's Function

The engine also computes a burial-weighted electrostatic term outside the macrostate partition. Per residue, `p_core[i] = σ(−β_b·min(g_dry[i], g_int[i]))` — a logistic probability that residue i sits in a hydrophobic core under whichever β channel is more favorable — with the sigmoid argument clamped to [−40, 40] for overflow safety. The wild-type term is then `g_celec = RT · Σᵢ p_core·Q_scr² / (Σᵢ p_core + 1)`, i.e., the burial-averaged screened self-energy with a Laplace-style +1 regularizer; the stored wild-type value is `neg_g_core_elec = −g_celec`, and every scoring mode adds its mutation shift `d_neg_core_elec` on top. Auxiliary sweeps (`C_vec`, `L2_vec`, `R2_vec` over `p_core` and `p_core·Q_scr`) precompute exactly the convolutions needed to update A and B under any mutation in closed form.

Sources: [core.py](src/thermoidp/core.py#L615-L634), [core.py](src/thermoidp/core.py#L972-L1005)

## The Three-State Boltzmann Partition

`evaluate_wt` converts potentials into populations with a textbook max-shifted softmax at `T_macro = RT_KCAL = 0.5921868 kcal/mol` (298 K): `P_s = e^(φ_s/T) / (e^(φ_dry/T) + e^(φ_int/T) + e^(φ_amph/T))`. Note carefully which states participate: only `{φ_dry_beta, φ_int_beta, φ_amph_alpha}` form the partition — `φ_mix_beta` is deliberately excluded, because the three-membered partition enumerates the three mutually exclusive assembly hypotheses, while the mixed channel belongs to the additive/2-macro scores. The composite population `P_beta_wt = P_dry + P_int` summarizes total β-aggregation propensity and doubles, later, as the gate for the coarse-grained correction. The identical computation exists in Rust as `wt_macrostates()`, down to the max-subtraction ordering.

Sources: [core.py](src/thermoidp/core.py#L1042-L1063), [scorer.rs](rust/src/scorer.rs#L585-L600)

To read the pipeline below: the O(L) precomputation builds per-residue tables and local potentials, `wt_v` packages `[φ_dry, φ_int, φ_mix, φ_amph, −g_celec]`, and the softmax plus log-sum-exp differences produce both the wild-type report and the mutation score vectors.

```mermaid
flowchart TB
    subgraph PRE["O(L) wild-type precomputation"]
        SEQ["wt sequence (20-AA indices)"] --> TAB["g_dry_b / g_int_b / g_mix_b / g_hel_a<br/>published-scale per-residue tables"]
        TAB --> WSB["_wt_beta: window prefix sums →<br/>g_res → softplus(−β·g) → φ_dry, φ_int, φ_mix"]
        TAB --> WSA["helix wheel windows →<br/>w_h − ½·moment + G_mem·ΣQ → φ_amph"]
        TAB --> QP["q_pen charge stacking + Q_scr Debye sweep"]
        TAB --> PC["p_core = σ(−β·min(g_dry, g_int))<br/>→ g_celec = RT·Σp·Q_scr²/(Σp+1)"]
    end
    WSB --> WTV["wt_v = [φ_dry, φ_int, φ_mix, φ_amph, −g_celec]"]
    WSA --> WTV
    PC --> WTV
    WTV --> SM["softmax at T = RT (298 K)<br/>over {φ_dry, φ_int, φ_amph}"]
    SM --> POP["P_dry, P_int, P_amph<br/>P_beta = P_dry + P_int"]
    WTV --> LSE["mutation scores:<br/>Δlse2 (mix vs amph) / Δlse3 (3-state)"]
    LSE --> SC["pred_2macro / pred_3macro<br/>+ Δ(−g_celec)"]
```

Sources: [core.py](src/thermoidp/core.py#L641-L648), [core.py](src/thermoidp/core.py#L1130-L1136)

> [!TIP]
> `P_beta_wt` is not just a diagnostic — it is the *gate coefficient* for the CALVADOS-2 coarse-grained free-energy perturbation: `cg_dF_kcal = P_beta_wt · (−ΔF_mono/4.184)` when `gate_cg=True`. A variant that leaves the wild-type in an α-dominated regime has its CG correction suppressed proportionally, coupling the mesoscopic simulation to the sequence-level partition. Details in [CALVADOS-2 Langevin Dynamics](15-calvados-2-langevin-dynamics) and [Zwanzig Free-Energy Perturbation](16-zwanzig-free-energy-perturbation).

## Scoring Modes as Exact Free-Energy Differences

Mutation scores are defined as exact free-energy differences of macrostate partition functions, never as raw potential sums — except in the deliberately switching-free additive tier. The numerically stable `lse2`/`lse3` helpers implement `T·ln Σ e^(φ/T)` with max-shift; subtracting the wild-type value yields ΔF = −T·ln(Z_mut/Z_wt), the canonical partition-function ratio. The four tiers exposed through `mode=` (with aliases like `"2macro"`, `"3macro_seq"`) compose these differences as follows in `score_variants_raw`:

Sources: [core.py](src/thermoidp/core.py#L201-L220), [core.py](src/thermoidp/core.py#L64-L75)

| Mode | Score formula | Partition states | Character |
|---|---|---|---|
| `zs_additive` | `Δφ_mix + Δφ_amph + Δ(−g_celec)` | none | Linearized; robust to domain cropping; default |
| `zs_2macro` | `[lse2(φ_mix+Δ, φ_amph+Δ) − lse2(φ_mix, φ_amph)] + Δ(−g_celec)` | mix β vs amph α | Allows competition between two hypotheses |
| `zs_3macro` | `[lse3(φ_dry+Δ, φ_int+Δ, φ_amph+Δ) − lse3(φ_dry, φ_int, φ_amph)] + Δ(−g_celec)` | dry β, interface β, amph α | Same state space as the Boltzmann weights; exposes `d_f_3macro` |
| `zs_3macro_cg` | `zs_3macro + P_beta·(−ΔF_mono/4.184)` (gated) | 3-state + CG FEP | Couples to CALVADOS-2 monomer simulation |

Sources: [core.py](src/thermoidp/core.py#L1130-L1162), [core.py](src/thermoidp/core.py#L1164-L1174)

The full channel deltas (`d_phi_dry_beta`, `d_phi_int_beta`, `d_phi_mix_beta`, `d_phi_amph_alpha`, `d_neg_core_elec`, `d_f_3macro`) are retained on every `MutationScore` and in the `BiophysicalBreakdown`, so any score can be audited down to published scales — the additive-mode identity `score = d_phi_mix_beta + d_phi_amph_alpha + d_neg_core_elec` is documented as an invariant on the breakdown dataclass itself.

Sources: [core.py](src/thermoidp/core.py#L108-L122), [core.py](src/thermoidp/core.py#L1176-L1200)

## Incremental Exactness: Why Deltas Are Not Approximations

Recomputing full-sequence potentials per variant would cost O(L²) per batch; instead the O(L) wild-type state stores every intermediate (`gd/gi/gm`, `sp_d/sp_i/sp_m`, `w_a`, `ga`, `p_core`, `A_wt`, `B_wt`, the sweeps), and a mutation at position p patches only the ≤ k_b affected β-windows and ≤ k_a affected α-windows via local prefix-sum differences, yielding O(m·k + m²) for m-point mutants. Because each residue's softplus contribution is re-evaluated only where `g_res` actually changed, `Δφ = (1/β)·Σᵢ Δsoftplusᵢ` is *algebraically identical* to the brute-force difference — the module docstrings on both Python and Rust engines warrant < 1e-12 parity against full O(L²) evaluation. The multi-mutant path additionally merges window clusters separated by less than the window length so residue spans stay disjoint.

Sources: [core.py](src/thermoidp/core.py#L1-L10), [core.py](src/thermoidp/core.py#L705-L773), [scorer.rs](rust/src/scorer.rs#L750-L777)

The core-electrostatic shift is updated in O(1)-per-mutation closed form rather than by re-sweeping: `A_mut = A_wt + 2·Δq·C_vec[p] + Δq²·(L2[p]+R2[p]−p_core[p]) + Σᵣ Δp_core·q_loc²` and `B_mut = B_wt + Σ Δp_core`, then `Δ(−g_celec) = −(A_mut/(B_mut+1))·RT − wt_v[4]`. The `C_vec`, `L2_vec`, `R2_vec` sweeps are precisely the Green's-function-style precomputations that make the quadratic-in-distance charge interaction expressible with local terms only. The full patch algebra belongs to [Incremental Mutation Scoring Algorithm](10-incremental-mutation-scoring-algorithm); here we only note that the Boltzmann layer is never violated by it.

Sources: [scorer.rs](rust/src/scorer.rs#L741-L745), [core.py](src/thermoidp/core.py#L996-L1005)

## Numerical Stability Contract

Because the Boltzmann layer computes exponentials of free energies at physiological temperature while the local layer uses β ≈ 6 (kcal/mol)⁻¹, the engine enforces explicit guards at each exponential boundary, mirrored identically in Python and Rust:

| Guard | Python anchor | Rust anchor | Protects |
|---|---|---|---|
| `softplus` branch (>30 → x; <−50 → log1p(e⁻⁵⁰)) | core.py#L201-L206 | scorer.rs#L133-L142 | Per-residue potential sums |
| max-shift in `lse2`/`lse3` | core.py#L209-L220 | scorer.rs#L144-L154 | Macrostate partition differences |
| sigmoid argument clamp z ∈ [−40, 40] | core.py#L619-L623 | scorer.rs#L502 | `p_core` burial probabilities |
| max-subtracted softmax in `evaluate_wt` | core.py#L1048-L1052 | scorer.rs#L589-L593 | `P_dry/P_int/P_amph` weights |

Sources: [core.py](src/thermoidp/core.py#L201-L220), [scorer.rs](rust/src/scorer.rs#L133-L154)

## Cross-Language Parity at the Macrostate Layer

The Rust engine is not a reimplementation of the physics but a structural transplant of it: `ScorerConfig` defaults match the Python constructor field-for-field (`k_b=13, k_a=11, hb_offset=RT_KCAL, l_s=15.0, t_macro=RT_KCAL, stack_mult=1.5, beta_mode=SqrtK`), `WtState::new` reproduces `_prepare_wt_state_pure` closure-by-closure, and `eval_single_delta` returns the same `[dphi_dry, dphi_int, dphi_mix, dphi_amph, dneg_celec]` tuple the Python patch computes. The Python dispatcher selects Rust only when physics parameters are exactly the audited defaults (`_is_default_physics`), guaranteeing that any custom hyperparameter silently falls back to the reference implementation rather than risking drift.

Sources: [scorer.rs](rust/src/scorer.rs#L68-L92), [core.py](src/thermoidp/core.py#L478-L486), [core.py](src/thermoidp/core.py#L1065-L1071)

| Concept | Python (`core.py`) | Rust (`scorer.rs`) |
|---|---|---|
| Wild-type state container | dict from `_prepare_wt_state_pure` (#L641-L684) | `WtState` struct (#L239-L300) |
| Softplus potential closure | `_wt_beta` (#L563-L577) | `wt_beta` closure (#L419-L443) |
| Boltzmann report type | `WTMacrostateSummary` dataclass (#L80-L105) | `WtMacrostates` struct (#L94-L106) |
| Wild-type report API | `evaluate_wt` (#L1042-L1063) | `wt_macrostates()` (#L585-L600) |
| Single-variant patch | `_eval_single_pure` (#L686) | `eval_single_delta` (#L641) |
| Partition precomputation | `_lse2/_lse3` at batch entry (#L1138-L1139) | `wt_lse2/wt_lse3` in `WtState::new` (#L522-L523) |

Sources: [core.py](src/thermoidp/core.py#L477-L486), [scorer.rs](rust/src/scorer.rs#L521-L523)

This structural mirroring is what makes the < 1e-12 cross-language parity claim auditable term-by-term rather than statistically — the test strategy is covered in [Cross-Language Parity Testing](20-cross-language-parity-testing), the memory-layout rationale in [Safe Rust Performance Design](13-safe-rust-performance-design), and the browser-side re-derivation in [TypeScript Engine Parity](18-typescript-engine-parity).

Sources: [scorer.rs](rust/src/scorer.rs#L1-L7), [core.py](src/thermoidp/core.py#L1092-L1113)

## Where to Go Next

You now have the complete static picture: published scales → per-residue tables → softplus mean-field potentials → three-state Boltzmann partition → free-energy-difference scores. The natural continuations are the dynamic counterparts: [Incremental Mutation Scoring Algorithm](10-incremental-mutation-scoring-algorithm) derives the patch algebra that keeps all of this O(m·k + m²), [Additive Energy Channels](8-additive-energy-channels) isolates the switching-free tier for readers who want the most crop-robust scores, and [Chemistry Scales Reference](7-chemistry-scales-reference) documents the provenance of every number entering the tables above.
