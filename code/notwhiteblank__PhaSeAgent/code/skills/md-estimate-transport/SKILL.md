---
name: md-estimate-transport
description: "Selects and diagnoses equilibrium self-diffusion or shear-viscosity estimators from available trajectories and discharge fields. Use when choosing between Einstein-MSD and VACF for self-diffusion, deciding on pressure-tensor autocorrelation for shear viscosity, or judging whether a transport estimate is converged."
---

# Which Transport Estimator Do These Trajectories Support?

Start with the property and the recorded fields. Use the Einstein mean-squared displacement (MSD) or velocity autocorrelation function (VACF) for equilibrium self-diffusion. For shear viscosity, use an off-diagonal pressure-tensor autocorrelation or the corresponding Einstein stress integral. Choose a route whose input series resolves the lag times that matter. [Maginn et al., §5](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e6324/937/2725) · [LAMMPS diffusion methods](https://docs.lammps.org/Howto_diffusion.html)

## Choose the Estimator

| Property | Preferred estimator | Why the discharge decides | Switch condition | Documentation cue |
| --- | --- | --- | --- | --- |
| Self-diffusion `D` | Einstein MSD slope | Requires identifiable continuous displacements and physical lag times | Withhold MSD when displacement is ambiguous. A usable velocity record may support VACF | `compute msd` in LAMMPS |
| Self-diffusion `D` | Velocity autocorrelation (Green–Kubo) integral | Requires velocity samples that resolve the VACF decay | Check cadence sensitivity before using a coarsely recorded series | `compute vacf` in LAMMPS |
| Shear viscosity `η` | Pressure-tensor autocorrelation integral (Green–Kubo) | Needs off-diagonal stress elements at fine cadence and long runs | Einstein-stress-integral route if the stress integral is better resolved than the autocorrelation tail | `compute pressure` off-diagonal + autocorrelation |
| Shear viscosity `η` | Einstein / stress-integral displacement | Uses integrated stress correlations; slower to converge but sometimes better behaved | Revert to autocorrelation if integration drift dominates | Derived from stress-tensor time series |

Choose the velocity save interval to resolve the actual short-time VACF. The 4–5 fs interval discussed in the cited examples is a starting point to test, not a universal acceptance cutoff. Compare the running integral at two cadences or decimate a finer record to see what is lost. [Maginn et al., §5](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e6324/937/2725)

For shear viscosity, averaging over molecules is not available because viscosity is a collective property of the whole pressure/stress tensor. That is why diffusivity is much easier to make precise than viscosity, and why replicate simulations are a standard tactic for `η`. [Maginn et al., ¶35](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e6324/937/2725)

For viscosity, obtain the engine's documented global off-diagonal pressure components. Verify which terms the engine includes, the units, the volume and temperature convention, and the physical sampling times. Average equivalent shear components only when the system symmetry supports it. [Maginn et al., §5](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e6324/937/2725)

## Atom versus Center-of-Mass Counting

The positional Einstein route requires continuous displacement or independently verified image reconstruction. The VACF route uses velocities and does not require unwrapped positions. For a molecular liquid, center-of-mass motion avoids short-time intramolecular vibrations. Identify the same molecules across samples, and count molecules when averaging center-of-mass values. [Maginn et al., §5](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e6324/937/2725)

For an isotropic system, divide the slope of the sum of squared displacements in `d` directions by `2d`. For an individual tensor component such as `D_xx`, use the x-only MSD slope divided by 2. Dividing the full three-dimensional MSD slope by 2 gives the sum of the three diagonal components, not the x component.

For MSD, establish coordinate continuity, particle identity and restart provenance before fitting. Use the periodic-trajectory Skill（见 `md-interpret-periodic-trajectory` Skill） to distinguish valid displacement from a wrapped coordinate difference.

## Inspect the Trajectory and Fit Window

| Check | Evidence to read | Failure signal | Next action |
| --- | --- | --- | --- |
| Lag sampling | Count time origins and inspect actual lag spacing | Sparse origins at long lags or inconsistent spacing | Use a lag-aware analysis and report origin counts and usable lags |
| Fit window | MSD on linear and log–log axes, with slopes from several windows | No stable diffusive interval or strong sensitivity to window | Withhold a stable estimate if no defensible interval is found |
| Local slopes | Compare shorter and longer fitting windows | Early ballistic or transient behavior, or long-lag noise | Exclude intervals only where the observable and its uncertainty support the decision |
| VACF / stress integral | Correlation trace and running integral | Long noisy tail dominates the integral; single apparent plateau | Report plateau sensitivity; do not accept one plateau |
| Replicates | Independent replicate estimates | Replicate spread comparable to quoted precision | Increase replicates; report bootstrap uncertainty |

Fit only a defensible diffusive interval. Early ballistic motion and long-lag noise are common reasons to exclude a region, but the windows depend on the trajectory. Compare local slopes, origin counts and independent replicas. An approximately unit log–log slope is a diagnostic, alongside the fit-window sensitivity. [Maginn et al., §5](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e6324/937/2725)

For the Green–Kubo route, the integral is only as good as its truncation point, and the tail can carry noise that a single visual plateau cannot rule out. Both practice styles involve judgement and can vary with the window: the slope location for Einstein and the integral cutoff for Green–Kubo. Justify the choice, report the variability it induces, and provide analysis scripts as supporting information. [Maginn et al., ¶39](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e6324/937/2725)

Do not let a short linear-looking MSD trace or one apparent integral plateau stand as evidence of convergence. The check is window sensitivity and replicate variability, not visual smoothness.

## Distinguish Sources of Variability

| Source | Sign in the data | Action |
| --- | --- | --- |
| Model / force field | Comparison to a reputable source differs beyond reported uncertainty | Validate against a reference before the estimate is used. This is handled by `md-verify-model-inputs` |
| State point | `T`, density, or phase differ from the target | Report the state point with the estimate; do not transfer values across states |
| Thermostat / barostat dynamics | Estimates change when production controls change | Compare the target observable with a matched reference protocol at the same state point |
| Finite-size effects | Results change with periodic box size | Report the finite box. Estimate an infinite-size value only with applicable correction or justified extrapolation |

To estimate an infinite-volume self-diffusivity, compare box sizes at matched state conditions or use a correction derived for the system geometry when its inputs are available.

`D∞ = D(L) + (k_B T ξ) / (6 π η L)`

Here `D∞` is the extrapolated value, `D(L)` is the measured value in a cubic periodic box of edge `L`, and `ξ` is the geometry factor. This hydrodynamic correction for suitable homogeneous fluids requires the corresponding shear viscosity and does not transfer automatically to an anisotropic box or an inhomogeneous fluid. [Maginn et al., §5](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e6324/937/2725)

**Track units.** In LAMMPS `units lj`, all quantities are unitless: mass, `σ`, `ε`, and `k_B = 1`, with the time unit fixed by `ε = m σ² / τ²`. Temperature is reduced, `T* = T k_B / ε`. Convert to physical units with the material's `m`, `σ`, `ε` before reporting `D` or `η`. [LAMMPS units ¶7, ¶11](https://docs.lammps.org/stable/units.html)

Field-level specifics — exact LAMMPS/GROMACS keywords, output cadences, box and unit headers — are in the [engine field reference](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-estimate-transport/references/evidence.md).

## Run the Diagnostic Case

From this skill's directory, run:

```bash
python3 scripts/check_case.py
```

The [script](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-estimate-transport/scripts/check_case.py) works on synthetic records and only demonstrates how the diagnostic responds to window choice; it makes no claim about a physical system. The synthetic series are labelled as such throughout.

**MSD endpoint-slope diagnostic (synthetic).** The script computes `D = (msd₁ − msd₀)/(t₁ − t₀)/(2·3)` on three windows of one fabricated MSD-like series:

- `(0, 0) → (1, 0.6)`: `early = 0.10`
- `(2, 2.4) → (4, 4.8)`: `middle = 0.20`
- `(4, 4.8) → (6, 7.2)`: `late = 0.20`

The early endpoint slope gives 0.10, half the value in the two other windows. The script constructs these values to show sensitivity to the fit range. Real early-time ballistic behavior requires evidence from the time dependence, and agreement of two windows alone does not establish convergence.

**VACF dot-product integral (synthetic).** The script trapezoid-integrates a fabricated VACF and divides by 3 for coordinate dimensionality:

- `(0, 3.0) → (1, 0.0)`: `early = 0.50`
- through the negative tail `(2, −0.6) → (3, −0.6)`: `later = 0.20`

Including the negative tail changes the integral from 0.50 to 0.20. In this case, stopping at the first zero crossing would omit a material contribution. The direction and size of tail effects depend on the actual correlation function.

**Limits of this case.** The records are synthetic, the MSD slope is an endpoint difference, and the VACF uses three trapezoid intervals. There are no physical units, independent replicate estimates, or box-size comparisons. The examples exercise window diagnostics.

## Report What the Data Support

Record the following.

- The observable, estimator, actual output interval, required fields, and their provenance.
- For diffusion, the counted entities and the normalization appropriate to the chosen dimensions.
- The selected fit or integration window, sensitivity to changing it, and statistical uncertainty.
- Replicate spread, or a clear statement when the data cannot establish it.
- Box size and, if extrapolating, the assumptions and inputs of the size treatment.
- Original units and any conversion from reduced units.

**Separate unsupported estimates from limited ones.**

- Withhold MSD when usable continuous displacement cannot be established.
- Describe a window-sensitive or under-sampled result as provisional only when the underlying estimator inputs are usable.
- Report a finite-box estimate when there is no justified size correction or extrapolation.
- Withhold a VACF integral if the time series cannot resolve the relevant correlation decay.
- Report the missing uncertainty evidence explicitly.

Use sampling assessment（见 `md-assess-sampling` Skill） for independent evidence and run continuity（见 `md-verify-run-continuity` Skill） for unresolved seams.
