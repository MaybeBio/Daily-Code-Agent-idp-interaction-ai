

This page dissects the **per-variant confidence gate** that decides where ThermoIDP's zero-parameter physics is allowed to modify a base protein-language-model (pLM) score. It covers the exact gating mathematics (`AF2Mut_corr`), the two gate modes, the bitwise "folded no-op" safety invariant, the three parallel implementations (Python reference, Rust accelerator, TypeScript browser engine), the CLI surface, and the ProteinGym v1.3 evidence that motivated the design. This is the gated companion to the ungated rules documented in [pLM Score Blending Rules](11-plm-score-blending-rules).

## Motivation: Physics Where Structure Models Are Blind

The core architectural insight is that pLM and MSA models derive their strength from evolutionary conservation of stable folds, while ThermoIDP derives its signal from raw amino-acid chemistry. These information sources are complementary **only at low structural confidence**: AlphaFold2 assigns low pLDDT (< 70) to intrinsically disordered regions precisely because no single fold exists there to conserve, so an AI model's per-variant prediction is least reliable exactly where biophysical clumping physics is most informative. Conversely, injecting chemistry into a confidently folded enzyme core would *degrade* a signal that the pLM already nails.

The design consequence is asymmetric fusion: **ThermoIDP never replaces AI on structured proteins — it is injected only where AlphaFold2 confidence is low (`pLDDT < 75`), and at high confidence each variant keeps its standardized AI score completely untouched (0% chemistry weight)**.

Sources: [README.md](README.md#L24-L28), [README.md](README.md#L38)

## The Gating Rule: `w_dis` and `AF2Mut_corr`

The reference implementation `fuse_af2_gated` in `fusion.py` formalizes the gate as a clipped linear ramp of the AlphaFold2 confidence, followed by an additive perturbation of the standardized base score:

```text
w_dis(v)   = clip((plddt_cutoff − pLDDT(v)) / plddt_scale, 0, 1)     # gate, per variant
s_fused(v) = z(plm)(v) + alpha · sign_factor · w_dis(v) · z(thermo)(v)  # fused score
```

With defaults `alpha=0.70`, `plddt_cutoff=75.0`, `plddt_scale=25.0`, this reproduces the exact `AF2Mut_corr` fusion benchmarked across all 217 ProteinGym v1.3 assays. The `sign_factor` is **not a hyperparameter** under the default `sign_mode="unsupervised_corr"` — it is set to `r_bt = Spearman(plm, thermo)`, computed from unlabeled model outputs only (zero DMS labels), which automatically aligns polarity even for cases like TDP-43 where raw clumping scores correlate negatively with the observed selection phenotype.

Gate response across the pLDDT domain:

| Variant pLDDT | `w_dis = clip((75−pLDDT)/25, 0, 1)` | Physics contribution | Behavior |
|---|---:|---|---|
| ≥ 75 (folded core) | 0.0 | none | output is **bitwise identical** to `z(plm)` |
| 60 (twilight) | 0.6 | partial | 60% of the gated physics term |
| ≤ 50 (disordered) | 1.0 | full | full `0.70 · r_bt` weighted chemistry |
| `None` / `NaN` / missing | defaults to 85.0 → 0.0 | none | conservative folded no-op |

The per-variant pipeline, from raw inputs to fused output:

```mermaid
flowchart TD
    A["Inputs: plm_scores, thermo_scores, plddt_scores"] --> B["Median-fill non-finite pLM/thermo values"]
    B --> C["z-score both channels (population, ddof=0)"]
    B --> D["r_bt = Spearman(plm, thermo) on unlabeled outputs"]
    D --> E["sign_factor = r_bt (unsupervised_corr default)"]
    A --> F["pLDDT cleaning: None / NaN → 85.0"]
    F --> G["w_dis = clip((75 − p)/25, 0, 1)"]
    G --> H{"w_dis == 0.0?"}
    H -- "yes: pLDDT ≥ 75" --> I["emit z(plm) bitwise untouched"]
    H -- "no" --> J["emit z(plm) + 0.70 · r_bt · w_dis · z(thermo)"]
```

The conceptual dependency graph makes the zero-label property explicit — every arrow into the fused score originates from either model outputs or the AF2 structure prediction, never from assay labels:

```mermaid
flowchart TD
    AF2["AlphaFold2 pLDDT per mutated position"] -- "disorder proxy" --> GATE["w_dis confidence gate"]
    PLM["pLM score → z(plm)"] --> OUT["s_fused per variant"]
    TH["ThermoIDP physics → z(thermo)"] -- "scaled by alpha · r_bt · w_dis" --> OUT
    GATE --> OUT
    RBT["r_bt = Spearman(plm, thermo)"] -- "polarity alignment, no labels" --> OUT
    GATE -- "hard 0 at pLDDT ≥ 75" --> NOOP["folded no-op guarantee"]
```

Sources: [fusion.py](src/thermoidp/fusion.py#L218-L246), [fusion.py](src/thermoidp/fusion.py#L239-L240), [fusion.py](src/thermoidp/fusion.py#L299-L346), [fusion.rs](rust/src/fusion.rs#L157-L256)

## Gate Modes: `per_mutant` vs `assay`

Two gating granularities are implemented, selectable via `gate_mode`. The default **`per_mutant`** mode applies the clipped ramp independently to each variant using its own mutated-position pLDDT — this is the exact `AF2Mut_corr` rule. The alternative **`assay`** mode collapses the gate to a single assay-level scalar: the fraction of *valid* pLDDT values below `assay_plddt_cutoff` (default 70.0), applied uniformly to every variant in the input.

| Property | `per_mutant` (default) | `assay` |
|---|---|---|
| Gate granularity | per variant | one scalar for all variants |
| Formula | `clip((cutoff − p)/scale, 0, 1)` per position | `count(valid pLDDT < 70) / count(valid)` |
| Benchmark identity | `AF2Mut_corr_0.7` (primary result) | secondary comparison arm (`AF2Assay_*`) |
| Missing pLDDT handling | excluded from valid count in assay mode; filled with 85.0 in the gate loop | excluded from valid count only |
| CLI exposure | `--gate-mode per_mutant` | `--gate-mode assay` |

Note that in `assay` mode a missing/NaN pLDDT is counted neither in the numerator nor denominator — only explicitly finite values participate. A Python test pins this behavior: with 3 of 6 valid pLDDTs below 70, `mean_gate` must equal exactly 0.5.

Sources: [fusion.py](src/thermoidp/fusion.py#L227-L259), [fusion.py](src/thermoidp/fusion.py#L316-L340), [fusion.rs](rust/src/fusion.rs#L209-L248), [test_fusion.py](tests/test_fusion.py#L106-L123)

## Safety Invariants: The Folded No-Op Guarantee

The most consequential implementation detail is that high-confidence variants are not *approximately* preserved — they are preserved **bitwise**. The fused-score expression short-circuits on an exact zero gate (`b if g == 0.0 else b + coeff * g * t`), so a variant with `pLDDT >= 75` (including filled `None`/`NaN` values that become 85.0) returns the standardized pLM score with floating-point identity, not merely to within a tolerance. This is enforced by three layered tests:

- **Rust unit test** (`test_af2_gated_folded_noop_guarantee`): asserts `fused[i] == zb[i]` (exact `assert_eq!`) for pLDDT values of 75.0, 85.0, `None`, and `NaN`, and `assert_ne!` for genuinely disordered sites at 40.0 and 62.5.
- **Python parity test**: for every variant with effective pLDDT ≥ 75, asserts `gate_weights[i] == 0.0` and `scores[i] == zb[i]` exactly, and additionally verifies that an **all-folded assay** (all pLDDT ≥ 85) yields `scores == zb`, `n_gated_variants == 0`, and Spearman correlation 1.0 against the raw pLM scores — meaning zero perturbation propagates to the assay-level metric.
- **Empirical confirmation**: across the 161 ProteinGym studies with mean pLDDT ≥ 85, gated fusion changed `|ρ|` by only −0.0003 (from minor sub-75 loops or chain ends).

The constant-input guard also matters for degenerate assays: `zscore` returns all zeros when `std <= 1e-12`, so an invariant score column produces a zero physics channel rather than a division blow-up.

> [!TIP]
> The bitwise no-op is the load-bearing guarantee of the entire fusion design: because gate-zero variants reuse the identical `f64` bit pattern of `z(plm)`, the gate can never silently distort a confidently folded protein's ranking — a property verified with exact equality assertions (`assert_eq!`/`==`), not tolerance comparisons, in both Rust and Python test suites.

Sources: [fusion.py](src/thermoidp/fusion.py#L342-L346), [fusion.py](src/thermoidp/fusion.py#L58-L70), [fusion.rs](rust/src/fusion.rs#L250-L256), [fusion.rs](rust/src/fusion.rs#L279-L313), [test_fusion.py](tests/test_fusion.py#L84-L103), [README.md](README.md#L73)

## Cross-Language Architecture: One Rule, Three Engines

The gated rule is implemented three times with a strict reference/follower relationship. The **pure-Python stdlib implementation** in `fusion.py` is the normative reference. The **Rust implementation** in `fusion.rs` (built with `#![forbid(unsafe_code)]`) is an exact `f64` port using `Option<f64>` for missing pLDDT and `total_cmp` for deterministic rank sorting. The **TypeScript engine** mirrors the identical `FusionResult` shape for the browser demo, where the whole gate runs client-side. Parity across the three is held to `< 1e-12` floating-point agreement (Python↔Rust measured at `1.42e-14` max on amyloid variants; Python↔TypeScript at `3.55e-15`), as detailed in [Cross-Language Parity Testing](20-cross-language-parity-testing).

A key dispatch detail: the Python function *transparently delegates* to the Rust implementation through PyO3 bindings (see [PyO3 Zero-Copy Bindings](14-pyo3-zero-copy-bindings)) only when three conditions hold simultaneously — `return_details=False`, `gate_mode="per_mutant"`, and `missing_plddt_default` is 85.0 within `1e-12` — and only if `thermoidp_rs` is importable and exposes `fuse_af2_gated`. Any deviation (e.g., requesting `FusionResult` details or an assay gate) silently falls back to the pure-Python path, guaranteeing identical semantics.

```mermaid
flowchart LR
    subgraph Ref["Reference semantics"]
        PY["fusion.py::fuse_af2_gated<br/>(pure stdlib)"]
    end
    subgraph Accel["Accelerators"]
        RS["fusion.rs::fuse_af2_gated<br/>#![forbid(unsafe_code)]"]
        TS["engine/thermoidp.ts<br/>browser FusionResult"]
    end
    CLI["thermoidp fuse (CLI)"] --> PY
    PY -- "PyO3 fast path:<br/>per_mutant + default 85.0 + no details" --> RS
    BENCH["compute_gated_fusion_cis.py<br/>AF2Mut_corr CI protocol"] --> PY
    TEST["test_fusion.py · rust #[cfg(test)] · web test_parity.ts"] -. "parity ≤ 1e-12" .-> PY
    TEST -.-> RS
    TEST -.-> TS
```

Sources: [fusion.py](src/thermoidp/fusion.py#L278-L297), [fusion.py](src/thermoidp/fusion.py#L27-L30), [fusion.rs](rust/src/fusion.rs#L1-L7), [thermoidp.ts](web/src/engine/thermoidp.ts#L197-L205), [README.md](README.md#L46)

## API and CLI Surface

The full parameter surface, cross-mapped between the Python API and the `thermoidp fuse` subcommand:

| Python kwarg | Default | CLI flag | Role |
|---|---|---|---|
| `plm_scores` | required | `--plm-col` (required) | base model scores, one per variant |
| `thermo_scores` | required | precomputed `--thermo-col`, or computed on the fly from `--seq/--fasta/--preset` + `--mutant-col` | ThermoIDP physics channel |
| `plddt_scores` | required | `--plddt-col` | per-variant mean WT AF2 pLDDT (0–100); empty cells become `None` |
| `alpha` | `0.70` | `--alpha` | disorder-gated coupling strength |
| `plddt_cutoff` | `75.0` | `--plddt-cutoff` | gate is identically 0 at or above this |
| `plddt_scale` | `25.0` | `--plddt-scale` | ramp width (full weight at pLDDT ≤ 50); must be > 0 |
| `sign_mode` | `"unsupervised_corr"` | `--sign-mode` | `unsupervised_corr` / `unsupervised_sign` / `fixed_pos` |
| `gate_mode` | `"per_mutant"` | `--gate-mode` | `per_mutant` or `assay` |
| `assay_plddt_cutoff` | `70.0` | *(not CLI-exposed)* | threshold for assay-mode fraction |
| `missing_plddt_default` | `85.0` | *(not CLI-exposed)* | conservative fallback (folded no-op) |
| `return_details` | `False` | *(CLI always uses `True` internally)* | return `FusionResult` dataclass |

Both `plddt_scale <= 0.0` and any length mismatch across the three input sequences raise immediately (`ValueError` in Python, `Err(String)` in Rust) before any computation.

The `FusionResult` dataclass exposes full gate diagnostics:

| Field | Meaning |
|---|---|
| `scores` | fused scores |
| `r_bt` | Spearman correlation between cleaned pLM and ThermoIDP channels |
| `sign_factor` | polarity multiplier actually applied (`r_bt` under `unsupervised_corr`) |
| `gate_weights` | per-variant `w_dis` values |
| `mean_gate` | average gate over the assay |
| `n_gated_variants` / `n_untouched_variants` | counts of gate > 0 vs exactly 0 |

The CLI echoes these diagnostics on completion — `r_bt`, `mean_gate`, and the untouched count — so an operator can immediately see how much of an assay actually received physics. When `--plddt-col` is omitted, the command falls back to the ungated `fuse_plm_scores` rule from [pLM Score Blending Rules](11-plm-score-blending-rules), with the default sign mode coerced to `fixed_pos` in that branch.

Sources: [fusion.py](src/thermoidp/fusion.py#L218-L231), [fusion.py](src/thermoidp/fusion.py#L36-L46), [fusion.py](src/thermoidp/fusion.py#L271-L272), [fusion.rs](rust/src/fusion.rs#L171-L184), [cli.py](src/thermoidp/cli.py#L175-L201), [cli.py](src/thermoidp/cli.py#L303-L329), [cli.py](src/thermoidp/cli.py#L224-L227)

## Empirical Evidence: `AF2Mut_corr` on ProteinGym v1.3

The gate's benchmark identity, `AF2Mut_corr_0.7`, was evaluated against six diverse base models spanning MSA-free pLMs, MSA/structure hybrids, and mutational-signature models: VenusREM, ProSST-2048, VespaG, GEMME, ESM2-650M, and ESMC-600M. Uncertainty is quantified by a fully deterministic grouped-bootstrap protocol: 5,000 draws from `numpy.random.default_rng(seed=42)`, resampling within `(UniProt_ID, Selection Type)` groups and averaging equally across the five selection types (hierarchical two-level aggregation), with 95% CIs from the 2.5th/97.5th percentiles. The script additionally tracks `wins_dis75` — per-assay wins restricted to the assays where mutated-site mean pLDDT < 75 — isolating the regime where the gate is actually active.

| Base model | All-217 Δρ | Grouped 95% CI (seed=42) | P(>0) | Verdict |
|---|---:|---|---:|---|
| ESMC-600M | +0.00085 | [+0.000275, +0.001623] | 1.0000 | CI strictly > 0 |
| GEMME | +0.00069 | [+0.000055, +0.001527] | 0.9852 | CI strictly > 0 |
| ESM2-650M | +0.00066 | [+0.000002, +0.001413] | 0.9758 | CI strictly > 0 |
| VenusREM | 0.5182 → 0.5189 | [−0.000211, +0.001847] | — | crosses zero |
| ProSST-2048 | 0.5069 → 0.5075 | [−0.000313, +0.001687] | — | crosses zero |
| VespaG | 0.4579 → 0.4586 | [−0.000534, +0.002270] | — | crosses zero |

The honest reading — reinforced in [Results Interpretation and Honest Limits](23-results-interpretation-and-honest-limits) — is that **all 6 of 6 point estimates are positive**, but only 3 of 6 grouped 95% CIs exclude zero. The cause is structural, not statistical noise: only 15 of the 217 ProteinGym assays have mutated-site mean pLDDT < 75, so the gate is inert on ~93% of the benchmark and the all-217 effect is diluted by construction. Where the gate fires, the effect concentrates: the three disordered amyloid benchmarks show substantive gains (VenusREM 0.509 → 0.551; ProSST-2048 0.525 → 0.563). The benchmark methodology itself is covered in [ProteinGym Benchmark Methodology](22-proteingym-benchmark-methodology).

Sources: [compute_gated_fusion_cis.py](scripts/compute_gated_fusion_cis.py#L6-L22), [compute_gated_fusion_cis.py](scripts/compute_gated_fusion_cis.py#L42-L58), [compute_gated_fusion_cis.py](scripts/compute_gated_fusion_cis.py#L96-L119), [README.md](README.md#L58), [README.md](README.md#L70-L73), [README.md](README.md#L85)

## Worked Example

A minimal end-to-end invocation, matching the repository quickstart pattern:

```python
from thermoidp import fuse_af2_gated

fused = fuse_af2_gated(ai_scores, thermo_scores, af2_plddt)          # AF2Mut_corr defaults
res = fuse_af2_gated(ai_scores, thermo_scores, af2_plddt,
                     return_details=True)                             # gate diagnostics
print(res.mean_gate, res.n_gated_variants, res.n_untouched_variants)
```

```bash
# Gate an existing CSV of pLM scores; ThermoIDP computed on the fly from a preset
thermoidp fuse dms_scores.csv \
    --plm-col esm2_score --plddt-col mean_plddt --preset A4_HUMAN \
    --alpha 0.70 --plddt-cutoff 75.0 --plddt-scale 25.0 \
    --sign-mode unsupervised_corr --gate-mode per_mutant \
    --output-col thermoidp_fused_score -o fused.csv
```

The CLI reads pLDDT per row (empty cells become `None`, then the conservative 85.0 fallback), calls `fuse_af2_gated` with `return_details=True` internally, and appends the fused column while preserving all input columns.

Sources: [README.md](README.md#L108-L117), [cli.py](src/thermoidp/cli.py#L175-L192), [cli.py](src/thermoidp/cli.py#L317-L327)

## Where to Go Next

- [pLM Score Blending Rules](11-plm-score-blending-rules) — the ungated `z(plm) + 0.20·z(thermo)` rule and its sign modes, the gating rule's direct predecessor.
- [Safe Rust Performance Design](13-safe-rust-performance-design) and [PyO3 Zero-Copy Bindings](14-pyo3-zero-copy-bindings) — how the delegated Rust fast path achieves 78.8×–94.2× speedups with `#![forbid(unsafe_code)]`.
- [TypeScript Engine Parity](18-typescript-engine-parity) — the browser-side reimplementation of the same gate.
- [Cross-Language Parity Testing](20-cross-language-parity-testing) — the exact-equality test strategy behind the bitwise no-op guarantee.
- [ProteinGym Benchmark Methodology](22-proteingym-benchmark-methodology) and [Results Interpretation and Honest Limits](23-results-interpretation-and-honest-limits) — the grouped-bootstrap protocol and why 15/59 low-pLDDT assays bound the all-217 confidence intervals.