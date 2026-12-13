# Evidence, Engine Fields, and Exact Diagnostics

This reference holds the exact data, formulas, field checks, and scripted procedures used by [md-assess-sampling](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-assess-sampling/SKILL.md). The scientific choice of interval and coverage stays in `SKILL.md`; this file supplies the mechanical details needed to apply it.

## Source Scope

The sampling guidance comes from the LiveCoMS best-practices article on trajectory sampling and uncertainty. It addresses statistical uncertainties for MD and single-chain MC, and it explicitly does not cover systematic errors from model or force-field inaccuracy. [sampling-f0004-93f97b6ad1211e31](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5067/913/2595) Use it for the conditional uncertainty questions, not for force-field correctness.

The general workflow context comes from the foundations article, which lists preparation, minimization/relaxation, equilibration, and production as the MD steps and notes that these can be hard to separate unambiguously. [foundations-f0071-d365c5cca01ac2ee](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5957/939/2729) The "equilibration" and "production" intervals in `SKILL.md` map onto those stages; the boundary is a modelling decision, not a fixed property of the file.

## Time-Series Fields to Record

For each replicate and each observable, record the following. Use values present in the supplied output; do not invent fields.

| Item | Why it matters | Failure signal |
| --- | --- | --- |
| Observable name and units | The SEM depends on the reported quantity | Unnamed column, mixed units |
| Frame or sample index and physical time | Lags and block widths need a time unit | Missing frame spacing |
| Replicate ancestor | Independent vs shared ancestry | No provenance; unknown restart history |
| States present or labels | Occupancy and coverage | Labels inferred from a single projection |
| Fast scalar controls (potential energy, temperature, density/box) | Global equilibration check | Monotone drift or hidden trend |

The recommended global check inspects potential energy, system size (and area if one dimension is distinct), temperature in NVE, and density in NPT. [sampling-f0053-7b40021eaab9f6ef](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5067/913/2595) Treat those as the first-pass traces, then repeat the plateau check on the target observable.

## Burn-in Perturbation Procedure

Use only if the fields above are available.

1. Identify the latest settling time across inspected observables; call it `t_b`.
2. Define a perturbation window of a few settled percent of the remaining record.
3. For each candidate `t_b' = t_b ± δ`, recompute the mean and SEM over complete contiguous blocks of the same physical width.
4. Accept if the reported mean at the chosen precision is insensitive to the perturbation; otherwise the transient is still inside.
5. Report the selected `t_b`, the perturbation window, and the mean shift relative to the SEM.

The principle behind uniform trimming is that metrics, when used, should be applied uniformly to all compared simulations to avoid bias. [sampling-f0044-2d32da4394c6cf67](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5067/913/2595)

## Block and Autocorrelation Formulas

These are the operational definitions used in the case script and the article.

- Block means: partition the production sample into contiguous blocks of width `w`; `N_blocks = floor(N / w)` when only complete blocks are used.
- `SEM_block = s(block means) / sqrt(N_blocks)`, where `s` is the sample standard deviation.
- Stationary autocorrelation of a steady-state observable:
  `C_j = C(x_k, x_{k+j}) = E[(x_k - x̄)(x_{k+j} - x̄)] / s(x)^2`, and `C_j` is independent of `k`. [sampling-f0073-d9131fa0d208d74f](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5067/913/2595)
- Effective independent samples `N_ind` is defined via the same stationary autocorrelation, integrating the lag structure. [sampling-f0108-105857527e5ee701](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5067/913/2595) Do not substitute `N` for `N_ind` when the samples are correlated.

The sample variance uses the `n−1` denominator so that `s^2` is unbiased on average; the `−1` reflects the one degree of freedom lost through `x̄`. [sampling-f0025-bdb3230d071e7c8a](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5067/913/2595) This is unrelated to decorrelation and should not be offered as an independence argument.

Linear uncorrelation is not independence. Two variables may show zero linear correlation while remaining dependent, e.g., when their scatter forms a circle. [sampling-f0023-2a06c45e332a03e0](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5067/913/2595) Pick the estimator to match the observable, and say which one you used.

## Comparison of Estimators

| Estimator | Inputs needed | What it conditions on | Failure signal |
| --- | --- | --- | --- |
| Block SEM at width `w` | Contiguous block means and complete-block count | Partition at width `w` and residual `N_blocks` | SEM swings across `w`; `N_blocks` too small |
| Autocorrelation `C_j` | Steady-state record and frames at known lag | Lag range and the spacing of frames | `C_j` differs between blocks |
| `N_ind` from `C_j` | Same plus choice of integration range | Assumed decay shape | Long-memory observable truncated too early |
| BCOM block-bootstrap | Subsets of trajectory, PCA modes, block size sweep | Number of substates sampled | Subset size insufficient to reveal plateau |

BCOM compares contiguous-block modes with bootstrap-subset modes; the ratio as a function of block size yields the degree of correlation and the relaxation times. [sampling-f0091-21c9d8d0eec9c854](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5067/913/2595) Its advantage is that the longest correlation time is set by the time to sample a scattering of relevant states, not a single transition. [sampling-f0091-21c9d8d0eec9c854](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5067/913/2595)

## Coverage and Ancestry Checks

The pair of checks below is what the case script exercises. Use the exact script rather than a paraphrased procedure.

- **Occupancy test.** Label each frame with the intended metastable state or, failing that, a configuration-space distance. If a replicate contains only one state and another replicate contains only a different state, the traces can both be flat while disagreeing on occupancy. [sampling-f0058-f53b0512d4bd1766](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5067/913/2595) A trace with many transitions among metastable regions is informative; one with few transitions is a poor-sampling signal even without a landscape. [sampling-f0058-f53b0512d4bd1766](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5067/913/2595)
- **Ancestry test.** Record, per replicate, the ancestor file or checkpoint. If two replicates map to the same ancestor, they share a basin and their agreement does not count as independent coverage. [sampling-f0044-2d32da4394c6cf67](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5067/913/2595)

Other coverage evidence, used only as a supporting check:

- All-to-all configuration-distance plots show revisiting as off-diagonal low-distance peaks; revisiting is necessary, not sufficient. [sampling-f0062-34218954ae16dd50](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5067/913/2595)
- RMSD against a single reference has a degeneracy — a new state equidistant from the reference can look unchanged. Prefer all-to-all or a well-chosen projected distance. [sampling-f0062-34218954ae16dd50](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5067/913/2595)
- A Voronoi-binned multinomial analysis tests whether increasing the waiting time between drawn configurations reaches the variance of independent samples, giving a decorrelation-time estimate. [sampling-f0090-67c3417b89ee9a98](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5067/913/2595)

## Between-Run Disagreement

If independent runs yield means whose error bars do not overlap, do not pool them without accounting for the extra variance. A "dark" between-simulation variance `y^2` is added to each run's within-simulation variance, and the weighted consensus weights runs by `1/(σ_i^2 + y^2)`. [sampling-f0136-4a9aed8ca356826f](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5067/913/2595) In `SKILL.md` this is offered as a branch; estimating `y^2` is a maximum-likelihood step not implemented here, so report either the disagreement or a stated dark component.

## Running the Case

From this skill directory:

```bash
python3 scripts/check_case.py
```

Output is deterministic. The script contains two pieces:

```python
def block_summary(values, width):
    means = [mean(values[i:i + width]) for i in range(0, len(values) - width + 1, width)]
    if len(means) < 2:
        raise ValueError("Need at least two complete blocks for this diagnostic")
    return len(means), stdev(means) / sqrt(len(means))
```

The trace is `[0.0]*4 + [1.0]*4 + [0.0]*4 + [1.0]*4`. At `w=1`, `N_blocks=16` and `err=0.1291`; at `w=4`, `N_blocks=4` and `err=0.2887`. These exact values are asserted in the script and are the ledger reported in `SKILL.md`. The second part builds two one-state replicates and a two-branch ancestry map and prints the occupancy and ancestry lines. The script itself carries no physical time axis, no observable units, and no real MD data; treat it as a bookkeeping test only.

## Stop Rules

Report the conditional interval only when the [response conditions in SKILL.md](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-assess-sampling/SKILL.md#stop-or-report) hold in full. Otherwise report the gap and the requested extension. Do not convert revisits, agreement among branches of one checkpoint, or a flat single-state trace into evidence of equilibrium across states.

## Source URLs

- Sampling and uncertainty: https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5067/913/2595
- General MD workflow: https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5957/939/2729
