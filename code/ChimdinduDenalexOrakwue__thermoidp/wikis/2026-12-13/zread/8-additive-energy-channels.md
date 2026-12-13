

This page documents the heart of ThermoIDP's physics scoring engine: the **additive energy channels** — a small set of per-residue free-energy tables derived exclusively from pre-DMS published scales, which are window-averaged, softplus-transformed into macrostate potentials, and combined into the default `zs_additive` score as an exact sum of three channel deltas. The scope here covers channel construction, the exact composition formulas, the delta identities that make the `BiophysicalBreakdown` audit-proof, and the sign conventions for interpretation. Boltzmann weighting of the potentials is deferred to [Macrostate Potentials and Boltzmann Weights](9-macrostate-potentials-and-boltzmann-weights); the raw scale values themselves are cataloged in [Chemistry Scales Reference](7-chemistry-scales-reference).

Sources: [core.py](src/thermoidp/core.py#L1-L10), [scales.py](src/thermoidp/scales.py#L1-L24)

## From Published Scales to Per-Residue Channels

Every channel is a deterministic recipe over seven primary published scales — no fitted parameters, no DMS labels. The predictor's constructor builds four per-residue tables once (`g_dry_b`, `g_int_b`, `g_mix_b`, `g_hel_a`) by linearly combining scale tuples with a CALVADOS-2 Debye-Hückel charge-stacking term, `stack_mult * U_STACK_KCAL * Q²`, where `U_STACK_KCAL = 2·l_B·RT/d_β·exp(−κ·d_β)` encodes in-register parallel cross-β electrostatic repulsion (l_B = 0.7155 nm, d_β = 0.48 nm, κ = 1.274 nm⁻¹ at 298 K, 0.15 M NaCl). Default physics constants are `stack_mult=1.5`, `k_b=13`, `k_a=11`, `hb_offset=RT`, `l_s=15.0`, `T_macro=RT`, `beta_mode="sqrt_k"`.

Sources: [core.py](src/thermoidp/core.py#L446-L501), [scales.py](src/thermoidp/scales.py#L115-L117), [scales.py](src/thermoidp/scales.py#L122-L152)

| Channel | Composition (per residue, kcal/mol) | Physical meaning |
|---|---|---|
| `g_dry_b` | `TUP_KD_KCAL + TUP_DG_BA + 1.5·U_STACK·Q²` | β-state core burial cost (dry, no interfacial water) |
| `g_int_b` | `(TUP_WW_OCT − hb_offset) + TUP_DG_BETA + 1.5·U_STACK·Q²` | β-state interface cost (octanol transfer anchors) |
| `g_mix_b` | `0.5·(TUP_KD_KCAL + TUP_WW_SC) + TUP_DG_BETA + 1.5·U_STACK·Q²` | β-state mixed cost — the channel that enters `zs_additive` |
| `g_hel_a` | `TUP_WW_IF + TUP_DG_HELIX_ABS` | amphipathic α-helix interfacial cost |

The derived tuples hide two deliberate conversions: hydropathy is folded into kcal/mol via `TUP_KD_KCAL = −0.5·KD`, and Chou-Fasman populations become free energies via `−RT·ln(P_β)` and `−RT·ln(P_β/P_α)`, with a flat +3.16 kcal/mol proline penalty added (`TUP_DG_BETA`, `TUP_DG_BA`). The helix scale is zero-anchored relative to alanine via `TUP_DG_HELIX_ABS = PACE − 0.40`.

Sources: [core.py](src/thermoidp/core.py#L488-L501), [scales.py](src/thermoidp/scales.py#L127-L152)

```mermaid
flowchart TB
    subgraph scales["Published scales — scales.py"]
        KD["Kyte-Doolittle<br/>TUP_KD_KCAL = −0.5·KD"]
        OCT["Wimley octanol<br/>WW_OCT / WW_SC"]
        WIF["Wimley POPC interface<br/>WW_IF"]
        CFB["Chou-Fasman β/α<br/>−RT·ln(Pβ), −RT·ln(Pβ/Pα)"]
        PACE["Pace-Scholtz helix<br/>PACE − 0.40"]
        CHG["CALVADOS-2 Q +<br/>Debye-Hückel U_STACK"]
    end
    subgraph channels["Per-residue additive channels — core.py"]
        GD["g_dry_b"]
        GI["g_int_b"]
        GM["g_mix_b"]
        GH["g_hel_a"]
    end
    KD --> GM
    OCT --> GM
    CFB --> GM
    CHG --> GM
    KD --> GD
    CFB --> GD
    CHG --> GD
    OCT --> GI
    CFB --> GI
    CHG --> GI
    WIF --> GH
    PACE --> GH
```

Sources: [core.py](src/thermoidp/core.py#L488-L501), [scales.py](src/thermoidp/scales.py#L37-L113)

## Channel Composition: Window Averaging, Softplus, and Screened Electrostatics

Each β channel is flattened by assigning residue *i* the mean of its channel energy over every k_b-window containing it (computed in O(L) via prefix sums, with edge windows counted once), then passed through a smooth threshold: `φ = Σ softplus(−b·g_i)/b` with `b = √k_b/RT` under `beta_mode="sqrt_k"`. This construction counts, per residue, a softened measure of how much the local window *favors* burial rather than penalizing any single worst residue. The helix channel adds three geometric terms per window before the same softplus: a hydrophobic-moment penalty `−0.5·hypot(w_hx, w_hy)` from sine/cosine projection of `−WW_SC` at 100°/residue, and an anionic-membrane credit `G_MEM_ANIONIC_KCAL · W_q = −0.58·W_q`.

Sources: [core.py](src/thermoidp/core.py#L516-L582), [core.py](src/thermoidp/core.py#L583-L613)

The electrostatic channel is not a per-residue table but a core-coupled collective term: `p_core[i] = σ(−b·min(g_dry, g_int))` gates each residue by burial propensity, charges are exponentially screened into `Q_scr` (decay length `l_s = 15`), and `g_celec = (Σ p_core·Q_scr²)/(Σ p_core + 1) · RT`. A window-level charge penalty `0.5·U_STACK·(W_q² + W_|q|)`, added inside every β window, is the fourth "channel ingredient" — it couples mutation charge changes to neighboring-window composition even in the additive tier.

Sources: [core.py](src/thermoidp/core.py#L561-L561), [core.py](src/thermoidp/core.py#L615-L631)

```mermaid
flowchart TB
    subgraph wt["Wild-type precomputation — O(L)"]
        W["Prefix sums over windows<br/>k_b = 13, k_a = 11"] --> G["Per-residue window-mean<br/>energy g_i"]
        G --> SP["β potentials:<br/>φ = Σ softplus(−b·g_i)/b"]
        G --> HA["Helix window:<br/>W_h − ½·hypot(W_hx,W_hy) + G_MEM·W_q"]
        G --> CE["p_core = σ(−b·min(g_d,g_i)),<br/>Q_scr screening, G_elec"]
    end
    subgraph mut["Exact per-variant deltas"]
        D1["Δφ_mix_beta"]
        D2["Δφ_amph_alpha"]
        D3["Δneg_core_elec"]
    end
    SP --> D1
    HA --> D2
    CE --> D3
    D1 --> S["zs_additive score =<br/>Δφ_mix + Δφ_amph + Δneg_celec"]
    D2 --> S
    D3 --> S
```

Sources: [core.py](src/thermoidp/core.py#L516-L648)

## The Five Exact Channel Deltas and the Additive Score

For any variant, `_eval_single_pure` (single substitution, O(k_b + k_a) window patching) and `_eval_multi_pure` (multi-point, O(m·k + m²)) return five exact channel deltas — `(Δφ_dry, Δφ_int, Δφ_mix, Δφ_amph, Δneg_celec)` — guaranteed to agree with full-sequence O(L²) re-evaluation to < 1e-12. The additive score is assembled without any free-energy mixing over states: `pred_additive = Δφ_mix_beta + Δφ_amph_alpha + Δneg_core_elec` (core.py L1158). This is why the tier is documented as *switching-free and robust to domain cropping* — no softmax competition between macrostates can shift weight when a construct is truncated.

Sources: [core.py](src/thermoidp/core.py#L686-L819), [core.py](src/thermoidp/core.py#L1141-L1162), [core.py](src/thermoidp/core.py#L1321-L1332)

Channel usage differs per scoring tier, and this is the cleanest way to see which channels are "additive" in the strict sense:

| Channel delta | Enters `zs_additive` | Enters `zs_2macro` | Enters `zs_3macro(_cg)` | Reported in breakdown |
|---|---|---|---|---|
| `d_phi_mix_beta` | ✅ (summand) | ✅ | ✅ | ✅ |
| `d_phi_amph_alpha` | ✅ (summand) | ✅ | ✅ | ✅ |
| `d_neg_core_elec` | ✅ (summand, added last) | ✅ | ✅ | ✅ |
| `d_phi_dry_beta` | ❌ | ❌ | ✅ | ✅ |
| `d_phi_int_beta` | ❌ | ✅ | ✅ | ✅ |

The 2- and 3-macro tiers replace the plain sum with log-sum-exp shifts of wild-type potentials (`_lse2`/`_lse3`) — that reweighting machinery belongs to [Macrostate Potentials and Boltzmann Weights](9-macrostate-potentials-and-boltzmann-weights). Note that the electrostatic delta is *always* added linearly, even in macro tiers, acting as a correction term rather than a competing state.

Sources: [core.py](src/thermoidp/core.py#L1152-L1174), [core.py](src/thermoidp/core.py#L1235-L1241)

> [!TIP]
> The `hb_offset` (default `RT ≈ 0.592 kcal/mol`) subtracted in `g_int_b`, and the glycine anchor `WW_OCT["G"]` inside `TUP_WW_SC`, are both *constants* — they vanish under mutation deltas. This is why the same recipe produces exact identities at the delta level without bookkeeping offsets.

## Exact Identities: The BiophysicalBreakdown Contract

Every `MutationScore` carries a `BiophysicalBreakdown` with seven local scale channels computed by `_compute_local_scale_deltas` as plain sums over substituted sites: hydropathy (ΔKD·−0.5), octanol transfer, interface transfer, β propensity (`−RT·ln(P_β)`, no proline), helix propensity (Pace), proline penalty (3.16·ΔisPro), charge stacking (1.5·U_STACK·ΔQ²), plus three integer counters (Δcharge, Δaromatic, ΔPro/Gly). The docstring pins two identities that make the decomposition exactly reconcilable with the engine's channel tables:

Sources: [core.py](src/thermoidp/core.py#L108-L122), [core.py](src/thermoidp/core.py#L1008-L1040), [core.py](src/thermoidp/core.py#L1266-L1283)

| Identity | Equation | Interpretation |
|---|---|---|
| Mix-channel reconciliation | `0.5·(hydropathy_kd + octanol_transfer) + beta_propensity + proline_penalty + charge_stack == Σ Δg_mix_b` | The nonlinear `Δφ_mix` is a softplus of exactly this linear per-site energy sum |
| Helix-channel reconciliation | `interface_transfer + helix_propensity == Σ Δg_hel_a` | The `Δφ_amph` softplus input, before hydrophobic-moment/membrane geometry |
| Additive score | `score == d_phi_mix_beta + d_phi_amph_alpha + d_neg_core_elec` | Three-channel exact sum, no learned weights |

The subtle point in the first identity: the breakdown's `octanol_transfer_kcal` is the raw `ΔWW_OCT`, while `g_mix_b` uses the glycine-anchored `WW_SC` — the anchor cancels per substitution, so the equality is exact, not approximate.

Sources: [core.py](src/thermoidp/core.py#L1029-L1040), [scales.py](src/thermoidp/scales.py#L128-L131), [scales.py](src/thermoidp/scales.py#L144-L151)

## Sign Conventions and Interpretation

Sign semantics are fixed contractually in the breakdown docstring and must be read consistently: **negative kcal/mol favors burial or secondary-structure stability; positive `d_phi_*` favors assembly.** A mutation that stabilizes the collapsed β state (e.g., hydrophobic or β-promoting substitution) yields negative scale deltas, which shrink the softplus sum, producing negative `Δφ_mix` — read as *less drive toward assembly*. Conversely, a charged or helix-breaking substitution produces positive `Δφ_*` contributions (assembly-favoring) and typically a negative `Δneg_core_elec` if net core charge decreases.

Sources: [core.py](src/thermoidp/core.py#L108-L122)

| Field | Scale provenance | Negative means | Positive means |
|---|---|---|---|
| `hydropathy_kd_kcal` | Kyte-Doolittle · −0.5 | More hydrophobic (burial-favoring) | More hydrophilic |
| `octanol_transfer_kcal` | Wimley-White ΔG_oct | Burial-favoring | Transfer-unfavorable |
| `interface_transfer_kcal` | Wimley-White ΔG_wif | Interfacial-partitioning favorable | Interfacial-partitioning costly |
| `beta_propensity_kcal` + `proline_penalty_kcal` | Chou-Fasman −RT·ln(P_β); Pro +3.16 | β-stabilizing | β-destabilizing (Pro/Gly) |
| `helix_propensity_kcal` | Pace-Scholtz (Ala = 0) | Helix-stabilizing | Helix-destabilizing |
| `charge_stack_kcal` | 1.5·U_STACK·ΔQ² | Reduced cross-β charge repulsion | Increased charge repulsion |
| `delta_charge` / `delta_aromatic` / `delta_proline_glycine` | CALVADOS-2 Q; FWY set; PG set | Net charge/aromatics/PG lost | Net charge/aromatics/PG gained |

For wild-type baselines, `evaluate_wt` exposes the corresponding equilibrium potentials (`phi_dry_beta`, `phi_int_beta`, `phi_mix_beta`, `phi_amph_alpha`, `neg_g_core_elec`), letting you judge a mutation's deltas against the protein's own channel magnitudes.

Sources: [core.py](src/thermoidp/core.py#L1042-L1063), [core.py](src/thermoidp/core.py#L80-L105)

> [!TIP]
> Because the additive tier never applies Boltzmann switching, its channel deltas are directly interpretable in kcal/mol — but the per-residue potentials they derive from are softplus-transformed window means, *not* raw sums. Never reconstruct `Δφ_mix` by summing breakdown scale values; only the identity `Σ Δg_mix_b` holds linearly.

## Parity and Execution Paths for Channel Evaluation

The identical channel tables and delta algorithms exist across backends, selected at scoring time: the Rust accelerator is used when default physics constants are untouched (`_can_use_rust` → `score_deltas_idx` or `score_mutations(mode="zs_additive")`); NumPy engages for batches ≥ 64 or on request; otherwise the pure-Python path runs. All paths must satisfy the < 1e-12 parity guarantee enforced by the test suite, and the browser TypeScript engine mirrors the same composition for the [TypeScript Engine Parity](18-typescript-engine-parity) contract.

Sources: [core.py](src/thermoidp/core.py#L1065-L1128), [core.py](src/thermoidp/core.py#L478-L486)

The internal call structure that produces a breakdown end-to-end:

| Component | Role | Complexity per variant |
|---|---|---|
| `ThermoIDPPredictor.__init__` | Builds the four channel tables | O(1) |
| `_prepare_wt_state_pure` | O(L) prefix sums, potentials, `p_core`, `Q_scr` | O(L) |
| `_eval_single_pure` / `_eval_multi_pure` | Window-patched exact deltas | O(k) / O(m·k + m²) |
| `_compute_local_scale_deltas` | Per-site scale-sum breakdown | O(m) |
| `score_mutations` | Assembles `MutationScore` + breakdown | O(1) glue |

Sources: [core.py](src/thermoidp/core.py#L446-L514), [core.py](src/thermoidp/core.py#L1202-L1308)

## Where the Channels Go Next

The additive channels are the substrate for everything downstream: [Macrostate Potentials and Boltzmann Weights](9-macrostate-potentials-and-boltzmann-weights) shows how the dry/int/mix/amph potentials are combined under Boltzmann competition; [Incremental Mutation Scoring Algorithm](10-incremental-mutation-scoring-algorithm) details the window-patching machinery behind the exact deltas; and the Rust formulations of the same channels appear in [Safe Rust Performance Design](13-safe-rust-performance-design). For empirical validation of how these channels perform against DMS data, see [ProteinGym Benchmark Methodology](22-proteingym-benchmark-methodology).
