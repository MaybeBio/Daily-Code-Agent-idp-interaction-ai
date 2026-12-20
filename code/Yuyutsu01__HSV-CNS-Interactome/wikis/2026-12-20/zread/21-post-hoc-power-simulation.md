

This page documents the repository's simulation-based statistical power machinery — the `utils/power_analysis.py` module and its three invocation sites in the Phase 4 and Phase 5 hypothesis tests. With a study design of 3 neurovirulence target proteins versus 8 controls, the pipeline's Mann-Whitney U and Fisher's exact tests operate in a regime where conventional asymptotic power formulas are unreliable. Rather than silently publishing non-significant results, the repository computes *honest, reproducible* power estimates via Monte Carlo simulation and embeds them — alongside auto-generated interpretations — directly into every hypothesis-test JSON artifact.

Sources: [power_analysis.py](/utils/power_analysis.py#L1-L8)

## Why Simulation-Based Power: The n=3 vs n=8 Constraint

The module's design problem is stated in its docstring: with n=3 targets vs n=8 controls, the Mann-Whitney U test has very limited statistical power, so the paper must "transparently report what effect sizes the study design could realistically detect" ([power_analysis.py](/utils/power_analysis.py#L1-L8)). This is a deliberate scientific-integrity choice: when a one-sided test returns p=0.86 (as H1 does), the pipeline needs to distinguish between "no effect exists" and "the design cannot detect the effect." Power simulation answers the second question quantitatively. The key architectural decision is to use **Monte Carlo simulation instead of closed-form approximations** — at n=3, normal-approximation power formulas break down, but exact enumeration of the empirical rejection rate across 10,000 synthetic datasets remains valid.

Sources: [power_analysis.py](/utils/power_analysis.py#L1-L8), [hypothesis_test_h1_expanded.json](/phase4/results/hypothesis_test_h1_expanded.json#L160-L178)

## Monte Carlo Architecture

The module follows a uniform simulation pattern: for each of `n_sim` iterations, draw synthetic group data under a hypothesized effect size, run the actual scipy statistical test, and report the fraction of iterations where p < α. Both simulators share the same skeleton — seeded `RandomState`, per-iteration test invocation, and a `try/except` guard that converts degenerate draws into non-significant results rather than crashes. The module exposes four functions forming a layered API: two primitives (`mannwhitney_power`, `fisher_power`), one search utility (`minimum_detectable_effect`), and one composite reporter (`full_power_report`).

```mermaid
flowchart TD
    A[Phase 4: hypothesis_test_expanded<br/>H1 composite scores] -->|"full_power_report(n_targets, n_controls, observed_d)"| M[utils/power_analysis.py]
    B[Phase 5: hypothesis_test_h2<br/>switch density] -->|"full_power_report(n1, n2, observed_d)"| M
    C[Phase 5: hypothesis_test_h3<br/>CNS fraction] -->|"fisher_power(p1, p2+0.10, n1, n2)"| M

    M --> P1[mannwhitney_power<br/>Monte Carlo MWU]
    M --> P2[fisher_power<br/>Monte Carlo Fisher]
    P1 --> MDE[minimum_detectable_effect<br/>grid search d ∈ 0.5–5.0]
    P1 --> R[full_power_report<br/>achieved power + MDE + power curve + interpretation]

    R --> J1[hypothesis_test_h1_expanded.json]
    B --> J2[hypothesis_h2_switches.json]
    C --> J3[hypothesis_h3_cns_switches.json]
    J1 & J2 & J3 --> I[Phase 6: build_hypothesis_summary<br/>achieved_power + MDE columns]
```

Sources: [power_analysis.py](/utils/power_analysis.py#L14-L89), [phase4_complete.py](/phase4/phase4_complete.py#L449-L455), [phase5_switches.py](/phase5/phase5_switches.py#L306-L315), [phase6_integration.py](/phase6/phase6_integration.py#L153-L173)

## API Reference

The module's public surface is four functions with fixed, reproducible defaults. All functions accept `alpha=0.05`, `n_sim` repetitions, and `seed=42`; the search and report functions use a reduced `n_sim=5000` internally for the expensive curve computations.

| Function | Purpose | Core Parameters | Returns |
|---|---|---|---|
| `mannwhitney_power` | Empirical power of one-sided MWU at a given Cohen's d | `n1, n2, effect_size_d, alpha, n_sim=10000, seed` | Fraction of simulated tests with p < α |
| `fisher_power` | Empirical power of one-sided Fisher's exact test at proportions (p1, p2) | `p1, p2, n1, n2, alpha, n_sim=10000, seed` | Fraction of simulated tables with p < α |
| `minimum_detectable_effect` | Smallest Cohen's d reaching `target_power=0.80` | `n1, n2, alpha, target_power, d_range, n_sim=5000` | `(d, achieved_power)` tuple, rounded |
| `full_power_report` | Complete MWU power dossier | `n1, n2, observed_d, alpha, n_sim=10000` | Dict: achieved power, MDE, 19-point power curve, NL interpretation |

Sources: [power_analysis.py](/utils/power_analysis.py#L14-L89)

## Mann-Whitney U Power Simulation

`mannwhitney_power` models the alternative hypothesis as a pure location shift: group 2 (controls) is drawn from N(0, 1), and group 1 (targets) from N(d, 1), where `d` is Cohen's d ([power_analysis.py](/utils/power_analysis.py#L14-L31)). Each iteration runs the *same* test used on real data — `stats.mannwhitneyu(x, y, alternative="greater")` — preserving exact alignment between the simulation and the analysis (both are one-sided, directional toward targets > controls). The rejection count over `n_sim` iterations divided by `n_sim` is the empirical power. Two implementation details matter for correctness. First, the RNG is a seeded `np.random.RandomState(seed)` created once outside the loop, so the entire simulation is bit-for-bit reproducible. Second, the `try/except ValueError` around the scipy call silently counts degenerate draws (e.g., all-identical values, which cannot occur for continuous normals but guards against edge inputs) as non-significant, keeping the denominator at exactly `n_sim`.

> [!TIP]
> The simulation deliberately reuses `stats.mannwhitneyu` rather than an analytic U-distribution approximation — at n1=3, n2=8, scipy switches to exact permutation of the U statistic, so the simulated power reflects the true exact-test rejection rate, not a large-sample approximation.

Sources: [power_analysis.py](/utils/power_analysis.py#L14-L31), [phase4_complete.py](/phase4/phase4_complete.py#L427-L429)

## Fisher Exact Power Simulation

`fisher_power` serves hypothesis H3 and uses a different generative model: instead of continuous shifts, it draws successes as `rng.binomial(n1, p1)` and `rng.binomial(n2, p2)`, assembles the 2×2 contingency table, and evaluates `stats.fisher_exact(table, alternative="greater")` ([power_analysis.py](/utils/power_analysis.py#L34-L48)). The invocation in Phase 5 is architecturally interesting: rather than plugging in the *observed* proportions, `hypothesis_test_h3` probes a hypothetical 10 percentage-point effect via `fisher_power(max(p1, p2 + 0.1), p2, target_total, control_total)` ([phase5_switches.py](/phase5/phase5_switches.py#L352-L360)). This converts the power question from "was this specific observed effect detectable?" to "is the switch-count sample size (591 vs 3104) sufficient to detect a prespecified minimum meaningful difference?" The result is stored under a distinct key, `achieved_power_10pp_diff`, to make this semantic difference explicit in the JSON schema.

Sources: [power_analysis.py](/utils/power_analysis.py#L34-L48), [phase5_switches.py](/phase5/phase5_switches.py#L352-L380), [hypothesis_h3_cns_switches.json](/phase5/results/hypothesis_h3_cns_switches.json#L10-L15)

## Minimum Detectable Effect Estimation

`minimum_detectable_effect` performs a deterministic grid search over `d_range = np.arange(0.5, 5.1, 0.25)` — nineteen candidate effect sizes from medium (0.5) to extreme (5.0) — calling `mannwhitney_power` at each grid point and returning the first d whose simulated power reaches `target_power=0.80` ([power_analysis.py](/utils/power_analysis.py#L51-L64)). A guard clause handles the failure mode where even d=5.0 cannot reach 80% power: the function returns the last grid point together with its achieved power rather than signaling an error. Because the grid is coarse (0.25 steps) and each evaluation costs 5,000 simulations, the search is linear but bounded — at most 19 × 5,000 = 95,000 MWU evaluations per MDE estimate. The returned value is the study-design headline: for n=3 vs n=8, only effects of d ≥ 2.25 are reliably detectable.

Sources: [power_analysis.py](/utils/power_analysis.py#L51-L64)

## The Composite Report and Interpretation Tiers

`full_power_report` orchestrates three computations into a single nested dictionary: (1) achieved power at `abs(observed_d)`, (2) a full power curve keyed by each of the 19 grid values, and (3) the MDE at 80% power ([power_analysis.py](/utils/power_analysis.py#L67-L89)). Its companion `_interpret` function converts numbers into a tiered natural-language verdict, with thresholds defined as a strict ladder:

| Achieved Power | Qualifier |
|---|---|
| < 0.30 | severely underpowered |
| < 0.50 | underpowered |
| < 0.80 | moderately powered |
| ≥ 0.80 | adequately powered |

The generated sentence additionally annotates whether the MDE corresponds to a "very large effect" (d > 2.0 appends the qualifier), states whether the observed d falls below or exceeds the MDE threshold, and always terminates with the doctrinal caveat: *"Non-significant results should be interpreted as inconclusive, not as evidence of no difference"* ([power_analysis.py](/utils/power_analysis.py#L92-L111)). This string is not decorative — it is persisted verbatim into JSON artifacts and propagates through Phase 6 into the final hypothesis summary table.

> [!TIP]
> Note the asymmetry in `full_power_report`: achieved power is computed from `abs(observed_d)`, but the interpretation string references the signed `observed_d`. For H1 and H2 the observed d is *negative* (controls outscored targets), so the achieved power at |d| describes a hypothetical world where targets scored higher — the interpretation still correctly flags the observed direction as falling below the detectability threshold.

Sources: [power_analysis.py](/utils/power_analysis.py#L67-L111)

## Reported Results Across Hypotheses

The persisted results quantify just how constrained the design is. Both MWU-based tests (H1, H2) land in the "severely underpowered" tier with an identical MDE of d=2.25, while H3's Fisher test — powered by thousands of switch-level observations rather than 11 proteins — is fully powered for its probe effect. The power curves embedded in the H1 and H2 JSONs show the characteristic sigmoid of small-sample MWU: power remains below 0.33 even at d=1.0 (a "large" effect by Cohen's conventions) and only crosses 0.80 between d=2.0 and d=2.25.

| Hypothesis | Test | Observed d / OR | Achieved Power | MDE @ 80% | Verdict |
|---|---|---|---|---|---|
| H1 (CNS composite score) | MWU, n=3 vs n=8 | d = −0.41, p = 0.8606 | 0.116 | d = 2.25 | severely underpowered |
| H2 (switch density) | MWU, n=3 vs n=7 | d = −0.85, p = 0.9083 | 0.230 | d = 2.25 | severely underpowered |
| H3 (CNS pathway fraction) | Fisher, 591 vs 3104 switches | OR = 1.23, p = 0.0537 | 1.000 (for a 10pp difference) | n/a | adequately powered |

Selected H1 power-curve values: d=0.5 → 0.140, d=1.0 → 0.330, d=2.0 → 0.793, d=2.25 → 0.868, d=3.0 → 0.978 ([hypothesis_test_h1_expanded.json](/phase4/results/hypothesis_test_h1_expanded.json#L179-L199)). The H3 result is worth reading carefully: despite 100% power for a 10pp effect, the observed difference (16.9% vs 14.2%, a 2.7pp gap) produced p=0.0537 — a marginal, non-significant result that the embedded interpretation still labels "inconclusive" rather than "negative" ([hypothesis_h3_cns_switches.json](/phase5/results/hypothesis_h3_cns_switches.json#L1-L15)).

Sources: [hypothesis_test_h1_expanded.json](/phase4/results/hypothesis_test_h1_expanded.json#L160-L199), [hypothesis_h2_switches.json](/phase5/results/hypothesis_h2_switches.json#L168-L200), [hypothesis_h3_cns_switches.json](/phase5/results/hypothesis_h3_cns_switches.json#L1-L16)

## Invocation Sites and Data Flow

The module is consumed at exactly three sites, each following the same import pattern — a `sys.path.insert` to make the repo root importable, followed by a lazy `from utils.power_analysis import ...` inside the hypothesis function ([phase4_complete.py](/phase4/phase4_complete.py#L449-L451), [phase5_switches.py](/phase5/phase5_switches.py#L310-L311)). In Phase 4, the observed effect size is computed as the mean difference divided by the pooled standard deviation of the 11 composite H1 scores, then passed to `full_power_report`; the entire returned dict is attached to the H1 output under the `"power_analysis"` key ([phase4_complete.py](/phase4/phase4_complete.py#L431-L471)). In Phase 5, H2 recomputes pooled-d from switch densities, while H3 calls `fisher_power` directly. Phase 6's `build_hypothesis_summary` then reads `power_analysis.achieved_power` and `power_analysis.min_detectable_effect_d_at_80pct` from each hypothesis JSON to populate per-row reporting columns, and hard-codes the human-facing verdict ("Test severely underpowered (n=3 vs n=8); non-significant result is inconclusive") for both H1 and H2 ([phase6_integration.py](/phase6/phase6_integration.py#L153-L190)).

Sources: [phase4_complete.py](/phase4/phase4_complete.py#L431-L471), [phase5_switches.py](/phase5/phase5_switches.py#L306-L324), [phase6_integration.py](/phase6/phase6_integration.py#L153-L190)

## Determinism and Computational Characteristics

Every simulation in the module is deterministic: a single `seed=42` governs the draw sequence, and the same `seed` is threaded through MDE and curve computations, so re-running Phase 4 or Phase 5 regenerates byte-identical power figures. The cost profile is dominated by per-iteration scipy calls in a Python loop — 10,000 MWU evaluations for the headline power number, 19 × 5,000 for the curve, and up to another 19 × 5,000 for the MDE search. This is intentionally simple rather than vectorized: the exact-test statistics cannot be batch-evaluated through a vector API without reimplementing the U-distribution, and the runtime (seconds, not minutes) is negligible relative to the interactome construction that precedes it. The shared-seed design also means the power curve and the MDE estimate are internally consistent — both interrogate the same synthetic-data distribution.

Sources: [power_analysis.py](/utils/power_analysis.py#L14-L89)

## Position in the Statistical Rigor Stack

The power module is the third layer of the repository's small-sample statistics defense. The first layer is test triangulation — H1 reports MWU alongside Welch's t and a 10,000-permutation test so no single test's assumptions dominate the conclusion ([phase4_complete.py](/phase4/phase4_complete.py#L427-L447)). The second layer is effect-size reporting — Cohen's d computed with pooled standard deviation on every hypothesis output. The third layer, this module, converts effect sizes into detection-limit statements. Together they shift the manuscript's epistemic claims from "we found / did not find" to "we could / could not have detected," which is the appropriate claim set for an 11-protein comparative design.

Sources: [phase4_complete.py](/phase4/phase4_complete.py#L427-L455), [hypothesis_test_h1_expanded.json](/phase4/results/hypothesis_test_h1_expanded.json#L160-L171)

## Further Reading

This page focused on the power machinery itself. For how the tests feeding it are constructed, see [Statistical Hypothesis Testing](20-statistical-hypothesis-testing). For how the power fields surface in the final report tables, see [Cross-Phase Integration and Reporting](22-cross-phase-integration-and-reporting). For the seeded-RNG reproducibility conventions shared with the heat-diffusion and robustness simulations, see [Reproducibility Practices](24-reproducibility-practices).