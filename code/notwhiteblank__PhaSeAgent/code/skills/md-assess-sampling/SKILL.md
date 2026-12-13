---
name: md-assess-sampling
description: "Determines which production interval and uncertainty estimate a sampled trajectory can support, distinguishing local stationarity from equilibrium across metastable states and checking independent starts against shared ancestry. Use when choosing burn-in, estimating error bars from block or autocorrelation analysis, or judging whether repeated runs cover the relevant states."
---

# Which Production Interval and Uncertainty Do These Samples Support?

Define the observable before choosing a burn-in cutoff. Look for initial transients, assess whether the retained interval behaves consistently, and check whether it visits the states the conclusion depends on. A flat trace is compatible with both local stationarity and trapping in one basin.

The hierarchy is deliberate. Insufficient sampling is easier to diagnose than to demonstrate good sampling, so use the checks to rule out, not to certify. [sampling-f0044-2d32da4394c6cf67](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5067/913/2595) A converged-looking block SEM is conditional evidence; it is not a proof of ensemble coverage.

## Choose the Assessment Route

| Evidence found | Candidate interval | Uncertainty to attempt | Coverage claim |
| --- | --- | --- | --- |
| Observable drifts systematically on all inspected traces | Not yet; extend and relax | None | Report the gap; no number |
| Drift stops at time `t_b`; later data fluctuates about a local mean, but few or no transitions between expected states | Trim `t_b`; report the local mean as conditional | Block or autocorrelation SEM on the trimmed trace | State that unvisited states are unknown |
| Trace shows many transitions among apparent metastable regions and block autocorrelations agree | Trim `t_b`; analyze the whole remaining record | Block or autocorrelation SEM with stated block/lag sensitivity | Revisits are necessary but not sufficient |
| Multiple simulations disagree in occupancy or mean under the same setup | Do not pool silently | Within-run SEM plus a "dark" between-run component, or report disagreement | Conditional on observed states |
| Only wrapped or partial fields available | Establish coordinates first | Defer | Defer to the trajectory-identification skill |

The first row is the diagnostic that must precede any number. "If the system is still noticeably relaxing from its starting conformation, statistical sampling has not even begun." [sampling-f0053-7b40021eaab9f6ef](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5067/913/2595)

## Inspect the Time Series First

Apply the same checks uniformly to every simulation that will be compared; selective trimming biases the comparison. [sampling-f0044-2d32da4394c6cf67](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5067/913/2595)

| Check | Observable or field | Pass signature | Failure signal |
| --- | --- | --- | --- |
| Global equilibration | Potential energy, temperature (NVE), density or box size (NPT) | Trace reaches a plateau and then fluctuates about a constant mean | Monotone drift, or a slow trend hidden under noise |
| Equilibration of the target | The actual observable of interest, plus related ones | Same plateau behavior on all of them | One observable settles while another drifts |
| Local stationarity | Block-wise autocorrelation at several lags | Autocorrelation estimates independent of the block | Autocorrelation changes from block to block |
| State coverage | Discrete labels or configuration distances | Numerous transitions among expected metastable regions | Few transitions, or a single direction of change |
| Replicate agreement | Distribution and mean per run | Consistent means and distributions across runs | Means disagree beyond stated SEM |

Compare block-wise means, distributions and autocorrelation estimates. A change across blocks gives a reason to inspect possible drift or state changes. Agreement can occur even when the sampled interval misses another state.

Field names, per-engine commands, and the scripted comparison of block and autocorrelation estimates live in [references/evidence.md](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-assess-sampling/references/evidence.md).

### Locating Candidate Burn-in

Pick `t_b` from the observable or observables that show the slowest settling, not from the quickest one. Perturb it deliberately:

1. Move `t_b` earlier and later by a few settled percent of the record.
2. Recompute the block mean and SEM over the same physical interval width.
3. Accept an interval only if the reported mean is insensitive to the perturbation at the precision you will report.

If changing `t_b` materially shifts the result, inspect the time series by replicate. Short retained intervals, state imbalance, and unresolved equilibration can all cause cutoff sensitivity. Report the candidate intervals and what evidence would distinguish the causes.

## Estimate Uncertainty Conditionally

Block means and autocorrelation functions answer "how far would this estimate move with independent data?" The definition of the standard uncertainty does not specify the estimator: choose the one that matches the use, and declare it. [sampling-f0025-bdb3230d071e7c8a](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5067/913/2595) The `n−1` factor in the sample variance accounts for the loss of one degree of freedom; it is not a substitute for decorrelation. [sampling-f0025-bdb3230d071e7c8a](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5067/913/2595)

Two conditions matter at the point of use:

- **Time spacing.** Block width or lag must be in the physical time units recorded in the trajectory. Autocorrelation analyses rely on the steady-state property that correlations depend only on the lag between samples, not their absolute positions. [sampling-f0108-105857527e5ee701](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5067/913/2595) If the interval between stored frames is unknown or the record was subsampled, the lag has no fixed meaning and the estimate is conditional at best.
- **Estimator independence.** Linear uncorrelation does not imply independence; a zero linear correlation can hide a strong nonlinear dependence. [sampling-f0023-2a06c45e332a03e0](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5067/913/2595) Choose the estimator for the observable you actually report.

### Block Means

Partition the production record into contiguous blocks of width `w`, compute the block means, and report `SEM_block = s(block means)/√N_blocks` with `N_blocks = floor(N/w)`.

| Block width | Usual outcome | What it indicates |
| --- | --- | --- |
| Too short (≈ frame spacing) | Underestimates uncertainty; `N_blocks` large | Blocks are not independent; do not report this as the SEM |
| Increasing block width | A change in the conditional SEM can indicate correlations | Compare multiple widths and the remaining number of blocks. An apparent plateau with few blocks is weak evidence |
| Too long | Few blocks; SEM unstable and noisy | Fewer than about ten blocks is a weak estimate of the SEM itself |

Interior traces from continuous blocks use only complete blocks; the script's `block_summary` drops a trailing partial block. The "residual number of blocks" is exactly this: a large `N_blocks` looks reassuring even when the blocks are correlated, while a small `N_blocks` makes the SEM itself uncertain. Compare several widths and report the sensitivity, not just the single value at one width.

### Autocorrelation and Effective Sample Size

Compute `C_j` for the observable at the recorded spacing and estimate the number of independent samples `N_ind` that accounts for redundant information in correlated data. [sampling-f0108-105857527e5ee701](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5067/913/2595) BCOM, a block-bootstrap-plus-covariance-overlap estimator, captures the time required to sample a scattering of the relevant states, not merely a transition out of one. [sampling-f0091-21c9d8d0eec9c854](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5067/913/2595)

Long-memory observables (slow dihedral rotations, ion coordination, collective coordinates) need much longer blocks or lags than fast scalars; a block width that plateaus for potential energy can still underestimate the SEM for these. Report which observable drives the choice of `w`.

## Compare Runs Without Overcounting Independence

| Relationship | How to detect it | What it supports |
| --- | --- | --- |
| Documented distinct starting histories | Separately initialized and equilibrated records | Compare what each start sampled. Distinct starts can still miss the same states |
| Shared checkpoint branches | Common ancestor, propagated from one state | Repeated sub-sampling within one basin |
| Same simulation split | Two halves of one record | A test for trend, not independent coverage |

Two branches from the same checkpoint share the states present in that checkpoint. If they agree, they have shown agreement within the explored basin, not confirmation of the ensemble. A system with revisits to a state is a necessary but not sufficient condition for good statistics; states never visited are unknown. [sampling-f0058-f53b0512d4bd1766](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5067/913/2595) Off-diagonal blocks in an all-to-all configuration-distance plot show revisiting and are informative for that state only. [sampling-f0062-34218954ae16dd50](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5067/913/2595)

When several independent runs yield means whose error bars do not overlap, do not average them blindly. Postulate an unaccounted "dark" between-simulation variance and either report it or report the disagreement. [sampling-f0136-4a9aed8ca356826f](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5067/913/2595) This is the case for the worked example below.

The mechanical check for shared ancestry and occupancy belongs in [references/evidence.md](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-assess-sampling/references/evidence.md); the interpretation below decides the conclusion.

## Run the Case Diagnostic

From this Skill's directory run:

```bash
python3 scripts/check_case.py
```

The [script](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-assess-sampling/scripts/check_case.py) builds two synthetic records and prints conditional results exactly as shown. The output:

```text
Conditional SEM, block width 1: 0.1291 (16 blocks)
Conditional SEM, block width 4: 0.2887 (4 blocks)
A-only and B-only replicates disagree on state occupancy despite flat traces
Two checkpoint branches retain shared ancestry
```

### Reading the Output

- **Block-width sensitivity.** `block_summary` returns `mean[i:i+w]` blocks and `stdev(means)/sqrt(N_blocks)`. With `w=1`, the trace `[0,0,0,0,1,1,1,1,0,0,0,0,1,1,1,1]` yields 16 blocks of size 1, and the reported SEM is `0.1291`. With `w=4`, four blocks of alternating means give `0.2887`. The wider crossing blocks do not narrow the uncertainty; they reveal that a block width of 1 treated adjacent samples as independent when they are not. The conditional SEM depends on the block width and the residual block count, and that dependence is the result.
- **Occupancy disagreement despite flat traces.** Two synthetic replicates each contain only one state (`A` in the first, `B` in the second). Each trace's within-run spread is zero, so a naive flat-trace check would pass. The two replicates nonetheless disagree about what states are sampled. The flat trace is local; it does not establish equilibrium across metastable states. [sampling-f0058-f53b0512d4bd1766](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5067/913/2595)
- **Shared ancestry.** Two "branches" map to the same `checkpoint-A` ancestor; their agreement is evidence about one basin only, not about independent coverage. [sampling-f0044-2d32da4394c6cf67](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5067/913/2595)

### Reportable Conclusion

The synthetic case supports the following, and only the following:

1. For the alternating trace, the conditional SEM of the mean at block width 1 is 0.1291 with 16 residual blocks; at block width 4 it is 0.2887 with 4 residual blocks. Neither is a proof of independence, and the 4-block estimate is itself uncertain because few blocks remain.
2. The two A-only and B-only replicates disagree on state occupancy even though each trace is flat. Equilibrium across metastable states is not established; sampling is poor for the missing states. [sampling-f0058-f53b0512d4bd1766](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5067/913/2595)
3. The two checkpoint branches retain a shared ancestor and therefore do not count as independent replicates of coverage.

Because the branches share ancestry, a number produced from them would be reported as conditional on the states reachable from `checkpoint-A`, not as an ensemble estimate with a between-run error bar. To change that conclusion, an independent start initialized outside `checkpoint-A` (or a record with transitions among the missing states) would be needed; report the gap and the requested extension rather than an overconfident error bar.

### Limits of the Case

The case is a deliberately short, hand-built alternating trace and two one-state replicates. It tests the bookkeeping — block widths, residual block count, ancestry, occupancy — not the magnitude of real MD uncertainty. No claim about physical decorrelation times, equilibration frequencies, or actual sample sizes follows from these numbers. The `w=1` and `w=4` values are exact outputs of the script's estimator, not a calibration against known MD data.

## Stop or Report

Report a production interval and uncertainty only when:

- every inspected observable reaches a plateau, and the target observable is among them;
- moving the burn-in within the perturbed window does not shift the reported mean beyond the SEM;
- the block or autocorrelation estimate agrees across a range of block widths and lags at the recorded time spacing, with an adequate residual block count;
- the reported interval is stated as conditional on the states actually visited, with any unvisited or under-visited states named.

If any condition fails, stop at a gap report: state the observable, the interval examined, the failure signal, the conditional estimate (if any), and the specific extra sampling or independent start that would change the conclusion. Do not present repeated visits or agreement among branches of one checkpoint as proof of coverage; carry the matching check from [references/evidence.md](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-assess-sampling/references/evidence.md) before citing agreement as independent evidence.

Links to decisions owned elsewhere:

- Choosing a new simulation length or trajectory design: `md-design-dynamics`, `md-design-enhanced-sampling`.
- Input model and state definitions: `md-verify-model-inputs`.
- Continuity of records and restart history used here: `md-verify-run-continuity`.
- Downstream estimates that consume these error bars: `md-assess-alchemical-estimate`, `md-assess-biased-estimate`.
- Reporting the study as a whole: `md-audit-study`.
