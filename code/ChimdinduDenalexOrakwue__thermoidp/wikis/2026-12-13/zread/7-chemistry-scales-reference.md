

This page documents the numerical heart of ThermoIDP's physics scoring engine: the **chemistry scales** — twenty-value tables of published physical-chemistry measurements for the standard amino acids, together with the derived free-energy transforms built on top of them. These tables are the only "physics" inputs to every scoring mode (`ZS_Additive`, `ZS_2Macro`, `ZS_3Macro`, `ZS_3Macro_CG`); there are no fitted weights, no learned embeddings, and no training labels anywhere in the additive pipeline. The page covers the provenance discipline, the canonical indexing convention, each raw literature table, the first-principles physical constants, the derived `TUP_*` computational layer, and how a predictor composes scales into residue-level energy tables. Cross-language (Python/Rust) parity mechanics are summarized here and expanded in [Cross-Language Parity Testing](20-cross-language-parity-testing).

```mermaid
flowchart LR
    L["Primary literature<br/>1978–1999 + CALVADOS-2 (2023)<br/>+ TOP-IDP (2008)"] -->|"digitized exact values"| R["Raw scale tables<br/>Python dicts / Rust const arrays"]
    R -->|"AA20-index projection"| D["Derived TUP_* tuples<br/>free-energy transforms & indicator flags"]
    D -->|"linear combination<br/>(core.py:488-501)"| G["Residue tables<br/>g_dry_b · g_int_b · g_mix_b · g_hel_a"]
    G --> C["Macrostate potentials<br/>4 conformational channels"]
    C --> S["Mutation scores<br/>ZS_Additive / ZS_2Macro / ZS_3Macro"]
```

## Provenance Discipline: Strictly Pre-DMS Sources

Every table in the scales modules is drawn exclusively from **primary experimental and statistical-mechanics literature dated 1978–1999**, plus two modern IDP-specific sources: CALVADOS-2 monomeric force-field parameters (Tesei & Lindorff-Larsen, 2023) and TOP-IDP disorder propensities (Campen et al., 2008). The module docstrings state the constraint explicitly: *"Zero DMS training labels or amyloid-fitted empirical parameters are used"* — meaning the scoring engine never touches the deep-mutational-scanning datasets it is later benchmarked against. This is what makes the scores genuinely **zero-shot**, and it is enforced structurally: the scales modules contain only tables that can be traced to a numbered citation, each carrying journal, volume, and page.
Sources: [scales.py](src/thermoidp/scales.py#L1-L24), [scales.rs](rust/src/scales.rs#L1-L6)

Seven citation groups anchor the module header, each mapped to one or two tables: Wimley/White (1996, *Nat. Struct. Biol.*) for bilayer-interface transfer, Wimley/Creamer/White (1996, *Biochemistry*) for octanol transfer, Kyte & Doolittle (1982) for hydropathy, Chou & Fasman (1978) for conformational parameters, Pace & Scholtz (1998) for helix propensity, Tesei & Lindorff-Larsen (2023) for CALVADOS-2 λ and charge, and Campen et al. (2008) for disorder propensity.
Sources: [scales.py](src/thermoidp/scales.py#L8-L24)

## The Canonical Alphabet and Indexing Convention

All scale lookups are normalized to a single canonical ordering: `AA20 = "ACDEFGHIKLMNPQRSTVWY"`, the twenty standard residues in **alphabetical one-letter order**. Python exposes this as a string plus a `AA_TO_IDX` dict (`"A" → 0` … `"Y" → 19`), alongside two convenience sets used to build indicator scales: `AROMATIC_SET = frozenset("FWY")` and `PRO_GLY_SET = frozenset("PG")`.
Sources: [scales.py](src/thermoidp/scales.py#L31-L35)

The Rust module mirrors this with a byte-literal `pub const AA20: [u8; 20] = *b"ACDEFGHIKLMNPQRSTVWY"`, and its raw tables are `[f64; 20]` arrays stored **directly in this alphabetical index order** — which is why the Rust table literals carry per-row comments naming the residue. Lookup is provided by `aa_to_idx(c: u8) -> Option<usize>` (case-insensitive ASCII match) and `seq_to_idx(&str)`, which strips FASTA headers, upper-cases, and rejects any non-canonical symbol with an explicit error. Any sequence entering the engine, in any language, therefore becomes a `Vec<usize>` indexing the same tables.
Sources: [scales.rs](rust/src/scales.rs#L14-L15), [scales.rs](rust/src/scales.rs#L393-L457), [core.py](src/thermoidp/core.py#L238-L256)

## Raw Literature Tables

The nine primary tables form the vocabulary of the engine. All are keyed by one-letter residue code in Python and indexed `0..19` in Rust; transfer free energies are in **kcal/mol at pH 7.4**, conformational parameters are dimensionless, and disorder propensity is a dimensionless z-score-like scale.

| Scale | Python constant | Rust constant | Primary source | Units / semantics |
|---|---|---|---|---|
| Water → n-octanol transfer | `WW_OCT` | `WW_OCT` | Wimley, Creamer & White 1996 | ΔG_transfer, kcal/mol; negative = lipid-favoring |
| Water → POPC bilayer interface | `WW_IF` | `WW_IF` | Wimley & White 1996 | ΔG_transfer, kcal/mol; membrane-interface partitioning |
| Hydropathy index | `KD_HYDRO` | `KD_HYDRO` | Kyte & Doolittle 1982 | dimensionless; +4.5 (I) … −4.5 (R) |
| β-sheet propensity | `CF_BETA` | `CF_BETA` | Chou & Fasman 1978 | P_β conformational parameter |
| α-helix propensity | `CF_ALPHA` | `CF_ALPHA` | Chou & Fasman 1978 | P_α conformational parameter |
| Helix propensity (experimental) | `PACE_HELIX` | `PACE_HELIX` | Pace & Scholtz 1998 | kcal/mol, Ala = 0.00, Pro = 3.16 |
| CALVADOS-2 stickiness | `CALVADOS_LAM` | `CALVADOS_LAM` | Tesei & Lindorff-Larsen 2023 | λ attraction parameter, 0..1 |
| CALVADOS-2 charge | `CALVADOS_Q` | `CALVADOS_Q_BASE` + `his_charge()` | Tesei & Lindorff-Larsen 2023 | formal charge at pH 7.4 |
| Disorder propensity | `TOP_IDP` | `TOP_IDP` | Campen et al. 2008 | dimensionless; P = +0.987, W = −0.884 |

Sources: [scales.py](src/thermoidp/scales.py#L37-L113), [scales.rs](rust/src/scales.rs#L17-L185), [scales.rs](rust/src/scales.rs#L259-L282)

The chemistry is readable directly off the transfer tables: the aromatics F/W/Y and aliphatics I/L/V carry strongly negative (favorable) octanol values (F = −1.71, W = −2.09), while charged residues pay steep costs (D = +3.64, E = +3.63, K = +2.80, R = +1.81). The interface scale `WW_IF` compresses the same ordering to roughly one-third the range (W = −1.85 vs −2.09; D = +1.23 vs +3.64), reflecting the amphipathic, partially hydrated character of a bilayer surface versus bulk octanol.
Sources: [scales.py](src/thermoidp/scales.py#L37-L53)

**Charge is the one table that is not purely tabulated.** `CALVADOS_Q` initializes all twenty residues to 0.0, then assigns R and K = +1.0, D and E = −1.0, and computes histidine via **Henderson–Hasselbalch protonation with pKa 6.0**: `H = 1/(1 + 10^(7.4 − 6.0))` ≈ 0.04 at physiological pH. Terminal charges (+1 N-term, −1 C-term) are deliberately *excluded* from the scale — the Rust `CALVADOS_Q_BASE` doc comment states this, and `core.py` adds them per-sequence at scoring time.

> [!TIP]
> His charge is parameterized, not fixed: `core.py` recomputes `q_his = 1/(1 + 10^(pH − 6.0))` at whatever pH the caller supplies when building polymer descriptors, so the pH 7.4 entry in `CALVADOS_Q` is just one specialization of a temperature/pH-independent functional form.

Sources: [scales.py](src/thermoidp/scales.py#L98-L105), [scales.rs](rust/src/scales.rs#L235-L257), [scales.rs](rust/src/scales.rs#L307-L319), [core.py](src/thermoidp/core.py#L400-L406)

## Physical Constants Derived from First Principles

Beyond residue tables, the module defines three derived physical constants that appear in the channel energy sums. `RT_KCAL = 0.5921868` is the thermal energy R·T at 298 K expressed in kcal/mol (`8.3145 × 298 / 4184`) and serves as both the Boltzmann temperature of macrostate weighting and the default `hb_offset`/`T_macro` of the predictor.
Sources: [scales.py](src/thermoidp/scales.py#L31), [core.py](src/thermoidp/core.py#L448-L456)

`U_STACK_KCAL` is the exact **Debye–Hückel repulsion between like charges in an in-register parallel cross-β stack**: `2 · l_B · RT / d_β · exp(−κ · d_β)` evaluated at `d_β = 0.48 nm` (β-strand rise), `l_B = 0.7155 nm` (Bjerrum length in water), and `κ = 1.274 nm⁻¹` (screening at 298 K, 0.15 M NaCl) — numerically ≈ **0.9578 kcal/mol**. It is multiplied by `Q(i)²` per residue, so only charged residues pay the stacking penalty; this is the physical mechanism by which a E22G (removing −1) *accelerates* amyloid nucleation.
Sources: [scales.py](src/thermoidp/scales.py#L115-L117), [scales.rs](rust/src/scales.rs#L300-L305)

`G_MEM_ANIONIC_KCAL = -0.58` is the **Gouy–Chapman electrostatic stabilization per +1 charge** at an anionic membrane surface held at −25 mV, entering the amphipathic-helix channel's electrostatics. Both constants are compile-time identical in Rust (`pub const`), and the Rust unit test pins `u_stack_kcal()` to `0.957_805_568_088_89` within 1e-12 while the Python test pins it within 1e-15 of the closed-form expression.
Sources: [scales.py](src/thermoidp/scales.py#L119-L120), [scales.rs](rust/src/scales.rs#L8-L12), [scales.rs](rust/src/scales.rs#L542), [test_scales.py](tests/test_scales.py#L59-L63)

## Derived Scale Tuples: The Computational Layer

Raw literature values are not used directly by the engine. Instead, `scales.py` precomputes a layer of **`TUP_*` tuples** — 20-element index-ordered tuples built by projecting each dict through `AA20` — plus algebraic combinations that convert propensities into free energies. The conversion pattern is statistical mechanics, not curve fitting: a conformational parameter *P* becomes `ΔG = −RT·ln(P)`, so Chou–Fasman P_β > 1 (β-favoring) maps to negative free energy.
Sources: [scales.py](src/thermoidp/scales.py#L122-L144)

| Derived tuple | Formula | Interpretation |
|---|---|---|
| `TUP_WW_SC` | `WW_OCT − WW_OCT["G"]` | Side-chain-only octanol ΔG, referenced to glycine backbone |
| `TUP_KD_KCAL` | `−0.5 · KD_HYDRO` | Dry-core hydropathy in kcal/mol |
| `TUP_KD_NORM` | `(KD + 4.5) / 9.0` | Hydropathy normalized to [0, 1] |
| `TUP_IS_PRO`, `TUP_IS_AROM`, `TUP_IS_PRO_GLY` | indicator flags | 1.0 for P / F,W,Y / G,P respectively |
| `TUP_Q`, `TUP_ABS_Q` | `CALVADOS_Q`, `abs(Q)` | Charge and absolute charge at pH 7.4 |
| `TUP_DG_BETA_CF` | `−RT·ln(CF_BETA)` | Pure Chou–Fasman β free energy |
| `TUP_DG_BETA` | `−RT·ln(CF_BETA) + 3.16·IS_PRO` | β free energy + explicit proline penalty |
| `TUP_DG_BA` | `−RT·ln(CF_BETA/CF_ALPHA) + 3.16·IS_PRO` | β-vs-α conformational bias + proline penalty |
| `TUP_DG_HELIX_ABS` | `PACE_HELIX − 0.40` | Helix propensity referenced to poly-Ala baseline (Zimm–Bragg convention) |

Sources: [scales.py](src/thermoidp/scales.py#L127-L153)

The proline handling is worth noting: rather than trusting CF_BETA's tabulated P = 0.55, the engine adds the **experimental Pace & Scholtz proline helix penalty of 3.16 kcal/mol** as an explicit additive term wherever a β free energy is formed. Rust mirrors every derived tuple as an `#[inline] fn` (`ww_sc()`, `kd_kcal()`, `dg_beta()`, `dg_ba()`, `dg_helix_abs()`, …) computing identical expressions on demand instead of at import time.
Sources: [scales.py](src/thermoidp/scales.py#L145-L153), [scales.rs](rust/src/scales.rs#L332-L391)

## From Scales to Energy Channels: Residue Table Composition

`ThermoIDPPredictor.__init__` is where scales become physics. Four residue tables — one per **macrostate** (dry β-core, interfacial β, mixed β, amphipathic α-helix) — are built as deterministic linear combinations of the derived tuples. Every term in these expressions traces to a published table or a first-principles constant; `stack_mult` (default 1.5) is the single dimensionless setting, applied uniformly to the charge-stacking term.
Sources: [core.py](src/thermoidp/core.py#L488-L501)

| Residue table | Macrostate | Composition (per residue *i*) |
|---|---|---|
| `g_dry_b` | dry β-core | `KD_KCAL + DG_BA + stack_mult · U_STACK · Q²` |
| `g_int_b` | interfacial β | `(WW_OCT − hb_offset) + DG_BETA + stack_mult · U_STACK · Q²` |
| `g_mix_b` | mixed/buried β | `0.5·(KD_KCAL + WW_SC) + DG_BETA + stack_mult · U_STACK · Q²` |
| `g_hel_a` | amphipathic α-helix | `WW_IF + DG_HELIX_ABS` |

Sources: [core.py](src/thermoidp/core.py#L488-L501)

Each table carries a clear physical story: the **dry core** rewards hydrophobicity and β-over-α bias but punishes uncompensated charge via Debye–Hückel stacking; the **interface** charges the full octanol cost minus a backbone hydrogen-bond offset (`hb_offset`, default = RT) and pays β-propensity; the **mixed** state averages the two hydrophobic measures; and the **amphipathic helix** combines membrane-interface partitioning with experimentally measured helix propensity. A fifth derived table, `_dhv_tbl = −TUP_WW_SC`, stores the negated side-chain octanol scale for dehydration-related channel terms downstream.
Sources: [core.py](src/thermoidp/core.py#L488-L501), [scales.py](src/thermoidp/scales.py#L127-L128)

The same tables also feed **sequence-level disorder descriptors**: `TUP_Q`/`TUP_ABS_Q`/`TUP_LAM` drive SCD (sequence charge decoration), SHD (sequence hydropathy decoration), FCR, NCPR, and mean-λ via the Das–Pappu style O(L²) pair sums with His re-protonation and terminal charges added per sequence.
Sources: [core.py](src/thermoidp/core.py#L400-L426)

> [!TIP]
> Because the four residue tables are fixed 20-vectors computed once per predictor configuration, incremental mutation scoring never re-evaluates the literature tables — a variant only swaps residue entries in/out of running sums, which is the O(m·k) trick detailed in [Incremental Mutation Scoring Algorithm](10-incremental-mutation-scoring-algorithm).

## Python/Rust Implementation Duality

The two implementations are a deliberate study in language-fit: same numbers, different storage and evaluation strategies, converging bit-for-bit. Rust's module opens with `#![forbid(unsafe_code)]` — the accelerator is safe Rust end to end.
Sources: [scales.rs](rust/src/scales.rs#L1-L2)

| Aspect | Python `scales.py` | Rust `scales.rs` |
|---|---|---|
| Raw tables | `Dict[str, float]` keyed by letter | `pub const [f64; 20]` in AA20 index order |
| Derived scales | precomputed `TUP_*` tuples at import | `#[inline]` functions computed at call time |
| His charge | fixed pH 7.4 entry + per-pH recompute in `core.py` | parameterized `his_charge(ph: f64)` |
| Sequence intake | `clean_sequence`/`seq_to_idx` in `core.py` | `clean_sequence`/`seq_to_idx` in module, `Result`-based |
| Rust-only extras | — | `CALVADOS_SIG` (bead diameters nm), `CALVADOS_MW` (Da), `CALVADOS_Q_BASE` |
| Provenance guard | docstring citation block | per-constant doc comments + exact-value unit tests |

Sources: [scales.py](src/thermoidp/scales.py#L26-L153), [scales.rs](rust/src/scales.rs#L1-L15), [scales.rs](rust/src/scales.rs#L163-L233), [scales.rs](rust/src/scales.rs#L300-L457)

The Rust-only tables exist because the same crate also hosts the CALVADOS-2 Langevin dynamics simulator, which needs bead diameters σ and molecular weights that the pure scoring path never touches — those are covered in [CALVADOS-2 Langevin Dynamics](15-calvados-2-langevin-dynamics).
Sources: [scales.rs](rust/src/scales.rs#L187-L233)

## Public API Surface and Verification Invariants

The raw scales are part of the package's public contract: `thermoidp` re-exports `AA20`, `AA_TO_IDX`, `RT_KCAL`, `U_STACK_KCAL`, `G_MEM_ANIONIC_KCAL`, `WW_OCT`, `WW_IF`, `KD_HYDRO`, `CF_BETA`, `CF_ALPHA`, `PACE_HELIX`, `CALVADOS_LAM`, `CALVADOS_Q`, and `TOP_IDP` in `__all__`. (The `TUP_*` layer stays internal — it is an implementation detail of `core.py`, importable but not promised stable.) Sources: [__init__.py](src/thermoidp/__init__.py#L32-L47), [__init__.py](src/thermoidp/__init__.py#L51-L92)

Verification is layered three deep in `tests/test_scales.py`. First, **table integrity**: every exported table must have exactly 20 keys matching `AA20`, and spot values must match the White Lab primaries to the digit (F/W/Y/G/D/E for both octanol and interface; `RT_KCAL` within 1e-12; `U_STACK_KCAL` within 1e-15 of the closed form).
Sources: [test_scales.py](tests/test_scales.py#L27-L63)

Second, **biophysical sign invariants** — the scales must reproduce canonical disease biology with no fitting: for amyloid-β 42, the familial-AD mutations E22G/E22Q/D23N must score positive while WT scores exactly 0 and core-disruptors I31D/I32P score below −0.5; TDP-43's A321V must accelerate (positive) while helix-breaker I318P and Q331K disrupt (negative); α-synuclein's V70P/V71D must disrupt the amphipathic helix. These assertions encode the pathogenicity signs from three independent DMS datasets — the same datasets the model never trained on.
Sources: [test_scales.py](tests/test_scales.py#L66-L94)

Third, **algebraic identities**: every `zs_additive` score must satisfy `score = d_phi_mix_beta + d_phi_amph_alpha + d_neg_core_elec` within 1e-14, and the local breakdown fields must reconstruct the residue-table deltas exactly: `0.5·(hydropathy_kd_kcal + octanol_transfer_kcal) + beta_propensity_kcal + proline_penalty_kcal + charge_stack_kcal ≡ Σ Δg_mix_b`. This is the auditable contract that the `BiophysicalBreakdown` channel names are not decorative labels but literal decompositions of the scale algebra.
Sources: [core.py](src/thermoidp/core.py#L108-L124), [test_scales.py](tests/test_scales.py#L96-L124), [test_scales.py](tests/test_scales.py#L127-L136)

## Reading a Scale in Practice

Using the public API, a scale is a plain dict you can inspect or reuse in your own analysis — for example, ranking residues by membrane-interface preference or computing a Uversky plot coordinate from `CALVADOS_Q` and `KD_HYDRO` exactly as `compute_disorder_descriptors` does. Because every table is exported, external code shares the same single source of truth as the engine rather than re-typing constants.
Sources: [__init__.py](src/thermoidp/__init__.py#L32-L47), [test_scales.py](tests/test_scales.py#L127-L136)

```python
from thermoidp import WW_IF, KD_HYDRO, CALVADOS_Q, U_STACK_KCAL

# Most interface-favoring residues (negative = partitions into membrane)
print(sorted(WW_IF.items(), key=lambda kv: kv[1])[:3])
# [('W', -1.85), ('F', -1.13), ('Y', -0.94)]

# Net charge of a sequence at pH 7.4 using the exported scale
seq = "DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA"
net_q = sum(CALVADOS_Q[aa] for aa in seq) + 1.0 - 1.0  # + terminal pair
print(net_q, U_STACK_KCAL)  # -3.038..., ~0.9578 kcal/mol
```

Sources: [__init__.py](src/thermoidp/__init__.py#L32-L47), [scales.py](src/thermoidp/scales.py#L98-L120)

## Where to Go Next

The scales documented here are inputs, not outputs — the next questions are how they combine. Follow the energy arithmetic in [Additive Energy Channels](8-additive-energy-channels), then see how the four residue tables become Boltzmann-weighted macrostates in [Macrostate Potentials and Boltzmann Weights](9-macrostate-potentials-and-boltzmann-weights). For the CALVADOS-2 tables used by the coarse-grained `ZS_3Macro_CG` mode and the dynamics simulator, see [CALVADOS-2 Langevin Dynamics](15-calvados-2-langevin-dynamics); for how the Rust mirror above is proven equivalent to Python, see [Cross-Language Parity Testing](20-cross-language-parity-testing); and for hands-on scoring with these tables against the bundled amyloid/IDP benchmarks, start at [Preset Proteins and Scoring Modes](4-preset-proteins-and-scoring-modes).