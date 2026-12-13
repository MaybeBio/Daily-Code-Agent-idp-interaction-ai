# Evidence Reference: Engine Fields and Diagnostic Details

Local companion: the executable route selector is [scripts/check_case.py](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-design-enhanced-sampling/scripts/check_case.py); its output is interpreted in [the main skill](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-design-enhanced-sampling/SKILL.md). Scientific decisions are not made here.

## PLUMED Metadynamics: Fields and Version-Sensitive Behavior

All of the following is from [PLUMED metadynamics documentation, v2.10](https://www.plumed.org/doc-v2.10/user-doc/html/_m_e_t_a_d.html). Confirm the same fields exist in the installed version before using them. Nothing here is a recommended value for any system.

| Field / keyword | Meaning and documented behavior |
| --- | --- |
| `METAD` | The metadynamics action; adds intermittently-added Gaussians on top of the potential. Document ¶2 |
| `ARG` | The scalar output from one or more input actions, e.g. `d1,d2`. Document ¶23 |
| `SIGMA` | Widths of the Gaussian hills; marked "compulsory" in the documentation. Document ¶23 |
| `HEIGHT` | Heights of the Gaussian hills. Document ¶23 |
| `PACE` | Frequency for hill addition; marked "compulsory" in the documentation. Document ¶23 |
| `INTERVAL` | Sets the metadynamics force to zero outside a boundary while Gaussians continue to be added. Document ¶14 |
| `GRID_MIN`, `GRID_MAX`, `GRID_BIN`, `GRID_SPACING` | Grid storage of the bias; if neither `GRID_BIN` nor `GRID_SPACING` is given, spacing defaults to 1/5 of the Gaussian width when fixed, or 1/5 of the minimum Gaussian width when variable. Document ¶6 |
| `ADAPTIVE` | `GEOM` adapts the Gaussian to the extent of Cartesian space covered; `DIFF` adapts to the time covered. A matching integration technique for kernels should be used and `sum_hills` checked. Document ¶13 |

The bias formula recorded in the documentation is `V(s,t) = Σ_{kτ<t} W(kτ) exp(−Σ_i (s_i − s_i⁰(kτ))² / 2σ_i²)`. Document ¶3.

Example action chain in the same documentation: `d1: DISTANCE ... =3,5`, `d2: DISTANCE ... =2,4`, `restraint: METAD ARG=d1,d2 SIGMA=0.2,0.2 HEIGHT=0.3 PACE=500`, and `PRINT ARG=d1,d2,restraint.bias STRIDE=100 FILE=COLVAR`. Document ¶23. These values belong to that example only; treat them as illustrative and not as values to transfer into a system-specific design.

The `INTERVAL` description (Document ¶14) says that with it the bias force is zero outside the boundary, the history-dependent potential is still updated, and the resulting bias "fluctuates around a stable estimator, equal to the negative of the free energy far enough from the boundaries." That is a readout expectation for the history-dependent route, not a guarantee of convergence.

The adaptation-rate warning is from [enhanced sampling review, PDF page 20 ¶164](https://arxiv.org/pdf/2202.04164): too slow wastes learning efficiency, too fast harms convergence, and the optimal value is system-dependent. Do not convert this into a numeric rule.

## Umbrella Windows: Restraint and Estimator Vocabulary

For a static window, the equilibrium weight is proportional to `exp[−β(U_0(x) + U_i(s(x)))]`. The umbrella multiplies the unbiased CV density by `exp(−β U_i(s))` before window normalization. Check overlap before combining windows. [Enhanced sampling review, PDF page 20 ¶159](https://arxiv.org/pdf/2202.04164)

From the [PLUMED masterclass ¶66–¶67](https://www.plumed.org/doc-v2.9/user-doc/html/masterclass-21-3.html): multiple-windows umbrella sampling is the pragmatic route when a large barrier separates metastable states, and consecutive windows must be "sufficiently overlapping" and must span the relevant region for the full profile to be reconstructed.

## CV Validation Notes

The review's ensemble discussion ([PDF page 5 ¶28](https://arxiv.org/pdf/2202.04164)) notes that structure can be added to a system with level sets of a CV or with ensembles sharing the same configurations under different biases, and that usefulness requires an interconnected network of shared configurations. This is the background for why a single CV that separates basins in the mean is not by itself evidence of a correctly captured barrier. The warning that free-energy surfaces are not directly dynamic observables, and that maxima need not be kinetic barriers, is at [PDF page 10 ¶70](https://arxiv.org/pdf/2202.04164). The unbiased-trace caution is at [LiveCoMS sampling, PDF page 8 ¶57–¶58](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5067/913/2595). The kinetics limitation is introduced at [PDF page 4 ¶21](https://arxiv.org/pdf/2202.04164), and the review explicitly excludes methods mainly used to characterize kinetic rates at [PDF page 4 ¶24](https://arxiv.org/pdf/2202.04164). The out-of-equilibrium driven-method description and its quasistatic limit are at [PDF page 19 ¶154](https://arxiv.org/pdf/2202.04164); the adaptive-bias family is outlined at [PDF page 20 ¶164](https://arxiv.org/pdf/2202.04164) and in the table of contents at [PDF page 2 ¶12](https://arxiv.org/pdf/2202.04164); hybrid methods are in the table of contents at [PDF page 3 ¶14](https://arxiv.org/pdf/2202.04164). The review scope excludes CV extraction at [PDF page 5 ¶25](https://arxiv.org/pdf/2202.04164) and focuses on methods that recover equilibrium ensembles at [PDF page 4 ¶21](https://arxiv.org/pdf/2202.04164) and [PDF page 4 ¶24](https://arxiv.org/pdf/2202.04164).

## Executable Case: What It Checks and What It Cannot

`scripts/check_case.py` is a synthetic decision-table assertion. It uses four inputs (`goal`, `reversible_trials`, `orthogonal_agreement`, `window_path`) and asserts five expected route strings. Its purpose is to pin down the branch order that the main skill describes:

1. kinetics goal overrides all other flags;
2. observed reversible transitions route to unbiased assessment before CV validation;
3. an unvalidated CV blocks both bias routes;
4. umbrella windows are preferred to history-dependent exploration when both are available.

From this skill's directory, the expected output is:

```text
physical kinetics, reversible trials=False, orthogonal agreement=True, path=True -> require a kinetics-preserving protocol
equilibrium, reversible trials=True, orthogonal agreement=False, path=False -> assess unbiased sampling
equilibrium, reversible trials=False, orthogonal agreement=False, path=True -> revisit the candidate CV
equilibrium, reversible trials=False, orthogonal agreement=True, path=True -> pilot umbrella windows
equilibrium, reversible trials=False, orthogonal agreement=True, path=False -> pilot metadynamics exploration
```

These are assertions in the script, not empirical findings. The script does not compute a free-energy profile, estimate a bias, validate a CV, or test a window overlap. It cannot say whether a real system's asserted "orthogonal agreement" was measured properly, whether a window path is physically designable, or whether an adaptation rate is appropriate. Do not use its output as a substitute for the estimator and sampling assessments at `md-assess-biased-estimate` and `md-assess-sampling`, or as a substitute for the input and continuity checks at `md-verify-model-inputs` and `md-verify-run-continuity`.
