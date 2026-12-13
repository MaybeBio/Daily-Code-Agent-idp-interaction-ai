

This page documents the exact evaluation protocol behind ThermoIDP's published ProteinGym v1.3 numbers: what is scored, how scores are fused, which metric is computed, how the two-level hierarchical aggregation works, and how the bootstrap confidence intervals are generated deterministically. Every claim here traces to a file in the repository, and the statistical artifacts can be regenerated bit-for-bit from the shipped script and release data.

## Benchmark Scope: 217 Assays, 2.47M Mutations, Zero Training

The evaluation covers **all 217 ProteinGym v1.3 deep-mutational-scanning (DMS) substitution assays — 2,465,767 mutations** — with zero training on lab mutation labels. The zero-shot claim is structural, not rhetorical: the chemistry scales (Wimley–White 1996/1999, Kyte–Doolittle 1982, Chou–Fasman 1978, Pace–Scholtz 1998) were fixed before benchmarking and contain **zero parameters fit to mutation assays**. The ThermoIDP side of the benchmark is produced by the pure-Python incremental scorer (`zs_additive`, `zs_2macro`, `zs_3macro`, and the optional CALVADOS-2 `zs_3macro_cg` modes), which guarantees `< 1e-12` numerical parity with full-sequence evaluation so that scoring cost never changes benchmark results.

Sources: [README.md](README.md#L52-L56), [README.md](README.md#L43-L46), [src/thermoidp/core.py](src/thermoidp/core.py#L1-L10)

```mermaid
flowchart TD
    PG["ProteinGym v1.3<br/>217 DMS assays · 2,465,767 variants"]
    PG --> SEQ["ThermoIDP variant scores<br/>O(L) + O(mk + m²) incremental scorer"]
    PG --> BASE["6 baseline model score columns<br/>ESM2-650M · ESMC-600M · GEMME ·<br/>ProSST-2048 · VenusREM · VespaG"]
    AF2["AlphaFold2 per-mutant mean pLDDT"] --> FUSE
    SEQ --> FUSE["Fusion rules<br/>fuse_plm_scores · fuse_af2_gated"]
    BASE --> FUSE
    FUSE --> SP["Per-assay Spearman ρ<br/>(exact average-rank implementation)"]
    SP --> AGG["Grouped aggregation<br/>(UniProt_ID, Selection Type)"]
    AGG --> BOOT["Paired grouped bootstrap<br/>n_boot=5000 · seed=42"]
    BOOT --> OUT["Δρ · SE · 95% CI · P(>0) · wins/217"]
```

Sources: [scripts/compute_gated_fusion_cis.py](scripts/compute_gated_fusion_cis.py#L1-L30), [src/thermoidp/core.py](src/thermoidp/core.py#L64-L75)

## Scoring Metric: Exact Spearman Correlation per Assay

The benchmark's core metric is the **Spearman rank correlation ρ between predicted and experimental variant scores within each DMS assay**. Rather than depending on SciPy, the repository ships an exact pure-Python implementation using 1-based average ranks with tie averaging, mathematically identical to `scipy.stats.rankdata` and validated against `scipy.stats.spearmanr` to within `1e-12` when SciPy is installed. Variant-level inputs are standardized with a population z-score (`ddof=0`) that includes a constant-array guard (`std ≤ 1e-12 → zeros`) and NaN-median filling, so a single degenerate column cannot silently corrupt an assay's correlation.

Sources: [src/thermoidp/fusion.py](src/thermoidp/fusion.py#L58-L116), [tests/test_fusion.py](tests/test_fusion.py#L27-L42)

Results are reported under three metric conventions depending on the subset, and the distinction matters for interpretation:

| Subset | Assays | Metric convention | ThermoIDP reference result |
|---|---|---|---|
| 3 disordered amyloid studies (`A4`, `TADBP`, `SYUA`) | 3 (18,504 variants) | Mean `\|ρ\|` — sign-agnostic, because TDP-43 yeast toxicity inverts the sign | **0.5382** sequence, **0.5706** with 3D scorer |
| Membrane helices | n = 6 | Signed mean `ρ` | **+0.340** |
| All 217 studies | 217 | Official signed `ρ` average | +0.1254 (vs. ESMC-600M +0.4052, ProSST-2048 +0.5069) |

Sources: [README.md](README.md#L56-L65), [README.md](README.md#L82-L88)

## Fusion Variants Under Test

The benchmark evaluates three label-free fusion regimes, each implemented in `src/thermoidp/fusion.py` and exercised by the CI script as explicit `(base, fused)` score-column pairs:

| Regime | Fused score formula | Label usage | Script column tag |
|---|---|---|---|
| Ungated sequence-only | `z(plm) + 0.20·z(thermo)` | None | `+Th_ungated_pos_0.2` |
| Per-mutant pLDDT gate (`AF2Mut_corr`, default) | `z(plm) + 0.70·r_bt·clip((75 − pLDDT)/25, 0, 1)·z(thermo)` | None | `+Th_AF2Mut_corr_0.7` |
| Assay-level pLDDT gate | scalar gate = fraction of variants with pLDDT < 70 | None | `+Th_AF2Assay_sgn_0.5`, `+Th_AF2Assay_corr_0.7` |

Sources: [scripts/compute_gated_fusion_cis.py](scripts/compute_gated_fusion_cis.py#L42-L60), [src/thermoidp/fusion.py](src/thermoidp/fusion.py#L129-L157), [src/thermoidp/fusion.py](src/thermoidp/fusion.py#L218-L265)

The gate mechanics encode the central benchmark hypothesis — *chemistry should only intervene where AlphaFold2 is uncertain*. Per-mutant weights are `w(v) = clip((75 − pLDDT(v))/25, 0, 1)`, giving full weight at `pLDDT ≤ 50` and **identically zero at `pLDDT ≥ 75`**, where the fused score equals the standardized base score bit-for-bit. Missing or NaN pLDDT defaults conservatively to `85.0`, i.e., a no-op. The assay-level mode replaces per-variant gates with one scalar (the fraction of variants below `pLDDT = 70`), trading locality for robustness.

Sources: [src/thermoidp/fusion.py](src/thermoidp/fusion.py#L299-L346), [src/thermoidp/fusion.py](src/thermoidp/fusion.py#L316-L340)

> [!TIP]
> The polarity sign factor is `r_bt = Spearman(plm, thermo)` — computed **only from the two models' unlabeled outputs**. No DMS measurement ever touches sign alignment or weighting, which is what makes the `AF2Mut_corr` regime legitimately zero-shot rather than quietly label-tuned.

The no-op guarantee is enforced by test, not by convention: `tests/test_fusion.py` asserts bitwise identity `fused[i] == z(plm)[i]` for every variant with `pLDDT ≥ 75`, and that an all-folded assay reproduces `Spearman(fused, plm) = 1.000000` exactly. This is also the property the benchmark's high-pLDDT safety check exploits — across the 161 studies with mean `pLDDT ≥ 85`, gated fusion moves `|ρ|` by only `−0.0003`.

Sources: [tests/test_fusion.py](tests/test_fusion.py#L61-L103), [README.md](README.md#L73-L73)

## Two-Level Hierarchical Aggregation

Per-assay Spearman values are never averaged naively. Following ProteinGym v1.3's official aggregation, the protocol first groups the 217 assays into **200 groups keyed by `(UniProt_ID, Selection Type)`**, sorted lexicographically. Within each group, per-assay Spearman values are averaged into a single group score; deltas for a (base, fused) pair are computed at this group level (`mean ρ_fused − mean ρ_base`). The five selection types — `Activity`, `Binding`, `Expression`, `OrganismalFitness`, `Stability` — then receive **equal weight** at the top level, preventing assay-count-rich families from dominating the headline number.

Sources: [scripts/compute_gated_fusion_cis.py](scripts/compute_gated_fusion_cis.py#L1-L15), [scripts/compute_gated_fusion_cis.py](scripts/compute_gated_fusion_cis.py#L63-L91)

```mermaid
flowchart LR
    A217["217 per-assay Spearman values"] --> G["200 groups<br/>(UniProt_ID, Selection Type)"]
    G --> D["Δ_u = mean ρ_fused − mean ρ_base<br/>per group"]
    D --> T["Level 2: five selection types<br/>Activity · Binding · Expression ·<br/>OrganismalFitness · Stability"]
    T --> P["Point estimate =<br/>unweighted mean of 5 type means"]
    P --> B["Bootstrap: resample n_s group Δs<br/>within each type independently"]
    B --> O["SE · 2.5/97.5 percentiles · P(>0)"]
```

Sources: [scripts/compute_gated_fusion_cis.py](scripts/compute_gated_fusion_cis.py#L88-L101)

## Deterministic Grouped Bootstrap Confidence Intervals

Uncertainty quantification is a **paired grouped bootstrap over groups, not assays**, matching the aggregation hierarchy. The full protocol, as executed by `scripts/compute_gated_fusion_cis.py`:

| Parameter | Value | Role |
|---|---|---|
| Group key | `(UniProt_ID, Selection Type)`, lexicographically sorted | 200 groups; iteration order fixed |
| Resampling unit | Group deltas within each selection type | respects hierarchy |
| Draws | `n_boot = 5000` | bootstrap distribution |
| RNG | `numpy.random.default_rng(seed=42)` | full determinism |
| Standard error | SD across draws, `ddof=1` | uncertainty of Δρ |
| 95% CI | 2.5th / 97.5th percentiles, linear method | grouped interval |
| P(>0) | Fraction of draws strictly > 0 | one-sided evidence |

Sources: [scripts/compute_gated_fusion_cis.py](scripts/compute_gated_fusion_cis.py#L93-L106), [scripts/compute_gated_fusion_cis.py](scripts/compute_gated_fusion_cis.py#L172-L191)

Each comparison record also reports **per-assay diagnostics** that the CI alone does not capture: win counts over all 217 assays, tie counts (`|Δρ| < 1e-9`), wins restricted to the disordered regime (`mut_mean_plddt < 75`, reported as `wins_dis75`), and per-selection-type deltas. This is how claims like *"ESMC-600M blend won 161/217"* or *"15 of 217 studies have mutated-site mean pLDDT < 75"* are produced rather than asserted. The 12 evaluated pairs comprise the 6 pLDDT-gated baselines (VenusREM, ProSST-2048, VespaG, GEMME, ESM2-650M, ESMC-600M under `AF2Mut_corr_0.7`) plus 6 additional ungated and assay-gated comparisons, with headline outcomes: all 6 gated point estimates positive, 3/6 grouped 95% CIs strictly above zero (ESMC-600M `+0.00085` `[+0.000275, +0.001623]`, `P=1.0000`), and 3/6 crossing zero.

Sources: [scripts/compute_gated_fusion_cis.py](scripts/compute_gated_fusion_cis.py#L108-L146), [README.md](README.md#L57-L58), [README.md](README.md#L70-L72)

> [!TIP]
> Because the bootstrap is seeded and the group iteration order is fixed, the script's `--verify` mode recomputes all 12 records and requires **exact JSON equality** with the stored `grouped_bootstrap_cis` block — any code or data drift fails loudly. The statistical results are versioned artifacts, not narrative numbers.

Sources: [scripts/compute_gated_fusion_cis.py](scripts/compute_gated_fusion_cis.py#L249-L257)

## Reproducibility and Verification Stack

The benchmark's credibility rests on layered, independently checkable guarantees rather than a single test. Full per-variant scores, summaries, baselines, and a `SHA256SUMS.txt` checksum manifest are published in Release `v0.1.0-eval-artifacts`, so any number on this page can be re-derived end-to-end:

| Verification layer | What it proves | Tolerance |
|---|---|---|
| Pure-Python Spearman/z-score vs. SciPy | metric correctness incl. ties | < 1e-12 |
| Fusion formula parity tests | exact `AF2Mut_corr` math; no-op at `pLDDT ≥ 75` | < 1e-14; bitwise above cutoff |
| Rust vs. pure-Python scoring | engine swap never changes benchmark scores, across all 18,504 amyloid DMS variants (`A4_HUMAN` 14,811, `TADBP_HUMAN` 1,196, `SYUA_HUMAN` 2,497) | max 1.42e-14 |
| Rust fusion parity | accelerated fusion identical to Python path | max 1.11e-16 |
| `--verify` CI regeneration | bootstrap outputs reproducible bit-for-bit | exact (zero drift) |

Sources: [rust/README.md](rust/README.md#L56-L62), [tests/test_fusion.py](tests/test_fusion.py#L27-L42), [scripts/compute_gated_fusion_cis.py](scripts/compute_gated_fusion_cis.py#L249-L257), [README.md](README.md#L134-L139)

The Amyloid-β42 familial-Alzheimer's evaluation additionally uses a **classification metric** (AUROC `0.7193` at `n = 796` from the 3D coarse-grained scorer, placing Arctic `E22G` in the top 4.9%), demonstrating that the methodology extends beyond rank correlation when a binary clinical phenotype is the target.

Sources: [README.md](README.md#L75-L75)

## Scope Discipline and Where to Go Next

The methodology is deliberately narrow about what it claims: `#1 of 97` applies strictly to the 3 disordered amyloid benchmarks; the all-217 signed average (`+0.1254`) is reported honestly as a limitation, not buried; and the 3D macrostate scorer's `0.5706` carries an explicit caveat about state-switch instability on strongly positive proteins, with the default sequence scorer (`0.5382`) recommended for general use. Reading the underlying fusion mechanics next is the natural continuation:

- [pLM Score Blending Rules](11-plm-score-blending-rules) — the exact `fuse_plm_scores` math benchmarked above
- [AlphaFold2 pLDDT Confidence Gating](12-alphafold2-plddt-confidence-gating) — gate construction and the no-op boundary
- [Results Interpretation and Honest Limits](23-results-interpretation-and-honest-limits) — how to read the numbers, including the TDP-43 sign flip and small gated CIs
- [Cross-Language Parity Testing](20-cross-language-parity-testing) — the parity infrastructure behind the verification table
