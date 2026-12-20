

This page documents how the HSV-CNS-Interactome pipeline converts three biological claims into falsifiable statistical tests. The repository evaluates **H1** (neurovirulence proteins show broader CNS targeting), **H2** (neurovirulence proteins carry more competitive switches), and **H3** (their switches preferentially engage CNS-enriched pathways) using a deliberately conservative toolkit: one-sided, nonparametric tests sized for a 3-target vs 8-control design, each paired with an effect size and a runtime power check. All verdicts converge in a single integration file that feeds the manuscript.

## The Three-Hypothesis Testing Architecture

The statistical layer is distributed across three phases and unified in a fourth. Phase 3 builds the base interactome and runs the core H1 test; Phase 4 rebuilds H1 on an expanded network and triangulates with three test statistics; Phase 5 tests H2 and H3 against the switch candidate set produced by the decision tree (see [Competitive Switch Decision Tree](18-competitive-switch-decision-tree)); Phase 6 consolidates every result into `hypothesis_summary.json`. Each test also imports the shared `utils/power_analysis.py` module at runtime, so no verdict is ever reported without an accompanying achieved-power figure — the mechanics of that module are covered in [Post-Hoc Power Simulation](21-post-hoc-power-simulation).

```mermaid
flowchart TD
    subgraph P3["Phase 3 - Base Interactome"]
        A["11 viral proteins<br/>3 targets / 8 controls"] --> B["Composite H1 score per protein"]
        B --> C["H1: Mann-Whitney U, one-sided"]
    end
    subgraph P4["Phase 4 - Expanded Interactome"]
        D["Expanded network + centrality metrics"] --> E["Composite H1 score v2"]
        E --> F["H1 battery: Mann-Whitney U<br/>+ Welch t + Permutation"]
    end
    subgraph P5["Phase 5 - Switch Statistics"]
        G["Competitive switch candidates"] --> H["H2: Mann-Whitney U on switch density"]
        G --> I["H3: Fisher exact on 2x2 CNS table"]
    end
    C --> J["phase6 hypothesis_summary.json<br/>unified verdicts"]
    F --> J
    H --> J
    I --> J
    H -.->|"full_power_report"| K["utils/power_analysis.py"]
    I -.->|"fisher_power"| K
    F -.->|"embedded power block"| K
```

The H1 test is declared in the module docstring of the interactome builder ("Core hypothesis test: Mann-Whitney U comparing CNS-targeting scores"), visualized as a dedicated three-panel publication figure, and persisted to `hypothesis_test_h1.json`.

Sources: [interactome_builder.py](phase3/interactome_builder.py#L1-L15), [phase5_switches.py](phase5/phase5_switches.py#L259-L264), [hypothesis_summary.json](phase6/results/hypothesis_summary.json#L1-L38)

## Composite H1 Score: From Network Topology to a Test Statistic

Before any test can run, each protein must be reduced to a single comparable quantity. The **composite H1 score** blends three normalized network descriptors with fixed weights of 0.4, 0.3, and 0.3:

| Component | Weight | Normalizer | Biological meaning |
|---|---|---|---|
| `cns_weighted_degree` | 0.4 | ÷ 10 | Interaction count weighted by host CNS expression |
| `cns_targeting_score` | 0.3 | ÷ 20 | SLiM density × fraction of interactions with CNS-expressed hosts |
| `pathway_diversity` | 0.3 | ÷ 15 | Number of distinct host pathways engaged |

Two upstream quantities feed this score and are themselves verifiable from the results file: SLiM density is computed as `100 × n_SLiM_hits / IDR_residues` (ICP34.5: 38 hits over 161 IDR residues → 23.6), and the CNS-targeting score is `slim_density × cns_interaction_frac` (23.6 × 0.46 = 10.857). A worked example confirms the full chain for ICP34.5: `0.4 × (6.594/10) + 0.3 × (10.857/20) + 0.3 × (12/15) = 0.2638 + 0.1629 + 0.2400 = 0.6666`, exactly matching the published `composite_h1_score`. The same arithmetic reproduces ICP22_US1's score of 1.0555 — note the score is intentionally *not* capped at 1.0, so control proteins can exceed the theoretical maximum.

> [!TIP]
> The score weights (0.4/0.3/0.3) and normalizers (10/20/15) are recoverable from the score-decomposition panel of the plotting function, which reuses identical divisors. If you refactor the scoring code, re-derive the published per-protein scores first — the formula must reproduce `hypothesis_test_h1.json` digit-for-digit.

Sources: [hypothesis_test_h1.json](phase3/results/hypothesis_test_h1.json#L2-L34), [interactome_builder.py](phase3/interactome_builder.py#L757-L777)

## H1: CNS-Targeting Enrichment Test

The base H1 test compares composite scores between 3 neurovirulence targets (ICP34.5, US3, pUL37) and 8 controls with a **one-sided Mann-Whitney U test** (`alternative='greater'`), as specified in the methods protocol, which also prescribes the rank-biserial correlation `r = 2 × U/(n₁n₂) − 1` as the nonparametric effect-size companion. The observed result runs *opposite* to the hypothesis: targets average 0.4535 against controls' 0.6473, yielding U = 7.0, p = 0.8606, and Cohen's d = −0.709.

The Phase 4 expanded network re-runs H1 with a **triangulated battery** — the same Mann-Whitney U plus a Welch t-test and a permutation test — and appends a full power block to the output. All three statistics agree on the null outcome, and the expanded connectivity shifts the effect size to d = −0.41:

| Aspect | Phase 3 (base interactome) | Phase 4 (expanded interactome) |
|---|---|---|
| Group sizes | 3 targets vs 8 controls | 3 targets vs 8 controls |
| Primary test | Mann-Whitney U (one-sided) | Mann-Whitney U (one-sided) |
| U statistic | 7.0 | 7.0 |
| MWU p-value | 0.8606 | 0.8606 |
| Effect size | Cohen's d = −0.709 | Cohen's d = −0.41 |
| Robustness tests | — | Welch t p = 0.7045; permutation p = 0.7397 |
| Power block | — | achieved power 0.116; MDE d = 2.25 |

The large one-sided p-values are a direct arithmetic consequence of the reversed direction: when targets rank *below* controls, the probability of observing "targets ≥ controls" under exchangeability exceeds 0.5, which is exactly what p = 0.86 and p = 0.91 reflect.

Sources: [methods-protocol.md](methods-protocol.md#L338-L357), [hypothesis_test_h1.json](phase3/results/hypothesis_test_h1.json#L134-L145), [hypothesis_test_h1_expanded.json](phase4/results/hypothesis_test_h1_expanded.json#L160-L201)

## H2: Switch-Density Enrichment Test

H2 asks whether targets pack more competitive-binding switches per SLiM than controls. The implementation (`hypothesis_test_h2` in `phase5_switches.py`) aggregates switch candidates per protein, normalizes by that protein's high-confidence SLiM count to produce a **switch density**, then applies the same one-sided Mann-Whitney U machinery against targets vs controls. The function hard-guards against degenerate inputs (it emits `NaN` statistics if either group falls below two proteins) and immediately invokes `full_power_report` from `utils/power_analysis.py` via a `sys.path` insertion, printing achieved power at runtime.

The result mirrors H1's shape: control switch densities (mean 5.888, led by ICP22_US1 at 7.969) exceed target densities (mean 3.625, led by US3 at 4.525), giving U = 5.0, p = 0.9083, with an observed effect of d = −0.85 and achieved power of only 23%.

| Group | Mean switch density | Top protein |
|---|---|---|
| Targets (n=3) | 3.625 | US3 (4.525) |
| Controls (n=7–8) | 5.888 | ICP22_US1 (7.969) |

Sources: [phase5_switches.py](phase5/phase5_switches.py#L259-L324), [hypothesis_h2_switches.json](phase5/results/hypothesis_h2_switches.json#L193-L202)

## H3: CNS Pathway Preference Test

H3 is the only test built on **count data rather than rank data**, so it uses **Fisher's exact test** (one-sided, `alternative='greater'`) on a 2×2 contingency table. The function tallies, separately for targets and controls, how many switches involve at least one of five CNS pathway classes (`synaptic_adhesion`, `calcium_signaling`, `axonal_transport`, `neuronal_signaling`, `synaptic_transmission`) versus the remainder, then calls `fisher_power` for its power estimate:

| | CNS pathway switch | Non-CNS switch |
|---|---|---|
| **Targets** | 100 | 491 |
| **Controls** | 442 | 2662 |

The odds ratio of 1.23 (targets: 16.9% CNS fraction vs controls: 14.2%) produces p = 0.0537 — a hair above the conventional 0.05 threshold. Critically, the embedded power analysis reports **100% power to detect a 10-percentage-point difference** at these sample sizes (591 vs 3104 switches), making H3 the only hypothesis whose non-significant result is a genuine, well-powered null-adjacent finding rather than an underpowered "absence of evidence."

Sources: [phase5_switches.py](phase5/phase5_switches.py#L327-L380), [hypothesis_h3_cns_switches.json](phase5/results/hypothesis_h3_cns_switches.json#L1-L16)

## Test Selection Rationale and the n=3 Constraint

Every design choice in this layer flows from one hard constraint: the target group has **n = 3**. The selection pattern is consistent and deliberate:

| Decision | Rationale |
|---|---|
| Nonparametric (Mann-Whitney U, Fisher exact) | n = 3 makes normality assumptions untestable; rank-based exact tests are assumption-light |
| One-sided (`alternative='greater'`) | Hypotheses are directional a priori (targets > controls); the protocol encodes this in the reference implementation |
| Multiple corroborating statistics for H1-expanded | Welch t and permutation tests guard against a single statistic being misleading at tiny n |
| Effect size with every p-value | With significance nearly unreachable, d, rank-biserial r, and odds ratio carry the evidential weight |
| Power block in every output | Prevents misreading "not significant" as "no effect" |

A precise mathematical floor governs the primary test: for an exact one-sided Mann-Whitney U with n₁=3, n₂=8, the smallest attainable p-value is 1/C(11,3) ≈ **0.0061**, requiring near-perfect rank separation to reach α = 0.05. Combined with the achieved-power figures (11.6% for H1-expanded, 23% for H2, minimum detectable effect d = 2.25 in both), the repository's framing is consistent: every non-significant result is labeled *inconclusive*, never *negative*.

> [!TIP]
> Because these are exact tests, p-values are discrete — there is no "just barely significant" territory below U ≈ 21 of 24 possible target-wins. Any future design change should therefore target the group-size ratio, not the test choice.

Sources: [methods-protocol.md](methods-protocol.md#L338-L357), [hypothesis_test_h1_expanded.json](phase4/results/hypothesis_test_h1_expanded.json#L171-L178)

## Integrated Verdicts in Phase 6

Phase 6's integration script collapses all three tests into `hypothesis_summary.json`, pairing each verdict with its statistic, effect size, achieved power, and a plain-language interpretation. The unified table:

| Hypothesis | Test | Statistic | p | Effect size | Power | Result |
|---|---|---|---|---|---|---|
| H1 | Mann-Whitney U (one-sided) | U = 7.0 | 0.8606 | d = −0.41 | 0.116 | Not significant (inconclusive) |
| H2 | Mann-Whitney U (one-sided) | U = 5.0 | 0.9083 | density 3.63 vs 5.89 | 0.23 | Not significant (inconclusive) |
| H3 | Fisher's exact (one-sided) | OR = 1.23 | 0.0537 | 16.9% vs 14.2% CNS frac | 1.0 | Not significant (well-powered) |

The recorded interpretations are notably nuanced: H1's verdict notes that control proteins also interact extensively with CNS pathways, suggesting neurovirulence may be *pathway-specific* rather than a matter of broader CNS targeting; H2's notes targets may use *qualitatively different* switches (immune evasion, autophagy) rather than more switches overall. These verdicts are visualized for publication via `plot_hypothesis_test`, which renders the composite-score boxplot, per-component score decomposition, and pathway-diversity comparison into `hypothesis_test_h1.png`.

Sources: [hypothesis_summary.json](phase6/results/hypothesis_summary.json#L1-L38), [interactome_builder.py](phase3/interactome_builder.py#L727-L800)

## Where to Go Next

The power figures quoted throughout this page (11.6%, 23%, 100%) are produced by the shared simulation module — its design, power curves, and minimum-detectable-effect calculations are documented in the next page, [Post-Hoc Power Simulation](21-post-hoc-power-simulation). To see how these verdicts merge with switch classifications and structural evidence into the final manuscript tables, continue to [Cross-Phase Integration and Reporting](22-cross-phase-integration-and-reporting). For the upstream machinery that generates the inputs these tests consume, see [CNS-Weighted Bipartite Interactome](14-cns-weighted-bipartite-interactome) and [Competitive Switch Decision Tree](18-competitive-switch-decision-tree).