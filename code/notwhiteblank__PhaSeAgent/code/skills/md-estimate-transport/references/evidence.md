# Engine Fields, Versions, and Diagnostic Detail

This file holds engine keywords, output cadences, unit conventions, and the detailed diagnostic procedure behind the transport decision. It is data for the estimator case, not a standalone method guide. All anchors below are the only source passages used for the claims in `SKILL.md`.

## Anchored estimator and field sources

| Topic | Source ID | Locator | URL |
| --- | --- | --- | --- |
| Unwrapped coordinates, atom vs COM, `N`, state the approach | transport-f0049 | PDF page 7 ¶49 | https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e6324/937/2725 |
| Pressure/stress tensor definition, symbols | transport-f0031 | PDF page 5 ¶31 | https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e6324/937/2725 |
| Both forms valid; recommend Einstein for `D`, Green–Kubo for `η` | transport-f0019 | PDF page 3 ¶19 | https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e6324/937/2725 |
| Window/slope judgement, justify and communicate, sensitivity, scripts | transport-f0039 | PDF page 6 ¶39 | https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e6324/937/2725 |
| Averaging over `N` molecules for `D`; not for `η`; diagonal average `D = ⅓(D_xx+D_yy+D_zz)` | transport-f0035 | PDF page 5 ¶35 | https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e6324/937/2725 |
| Velocity resolution for VACF and impact on file size | transport-f0058, transport-f0062 | PDF page 8 ¶58 and page 9 ¶62. Test whether the actual sample interval resolves the decay | https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e6324/937/2725 |
| Viscosity checklist (setup, origins, elements, replicates, uncertainty) | transport-f0027 | PDF page 4 ¶27 | https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e6324/937/2725 |
| Finite-size effect, `N^{-1/3}` extrapolation, Yeh–Hummer correction Eq. (3) | transport-f0050 | PDF page 7 ¶50 | https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e6324/937/2725 |
| Membrane-specific corrections; thermostat/barostat ensemble | transport-f0065 | PDF page 9 ¶65 | https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e6324/937/2725 |
| "Middle" of MSD fit; ballistic short time; log–log slope 1; Fig. 2 discussion | transport-f0057, transport-f0061 | PDF page 8 ¶57; page 9 ¶61 | https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e6324/937/2725 |
| LAMMPS MSD route: `compute msd`, `fix vector`, `variable slope` | lammps-diffusion-f0002 | 10.3.9 ¶2 | https://docs.lammps.org/Howto_diffusion.html |
| LAMMPS VACF route: `compute vacf`, `fix vector`, `variable trap` | lammps-diffusion-f0003 | 10.3.9 ¶3 | https://docs.lammps.org/Howto_diffusion.html |
| LAMMPS reduced units, `ε = m σ²/τ²` | lammps-units-f0007 | Description ¶7 | https://docs.lammps.org/stable/units.html |
| LAMMPS reduced temperature `T* = T k_B/ε` | lammps-units-f0011 | Description ¶11 | https://docs.lammps.org/stable/units.html |

The SHA-256 of each source download is recorded in the original evidence bundle; not reproduced here because the anchors above are sufficient to re-locate each passage.

## LAMMPS field guidance (anchored only)

The LAMMPS diffusion how-to names two routes and the analysis commands that implement them; it does not specify fit windows or cadences, so those remain decisions made upstream in `SKILL.md`.

- **MSD route.** Measure the mean-squared displacement via `compute msd`. The slope of the MSD versus time is proportional to the diffusion coefficient. Accumulate the instantaneous MSD in a vector with `fix vector`, and fit its slope with `variable slope` to extract `D`. The page does not fix the normalisation; the `2·d` denominator and averaging over `N` come from the transport reference (¶35, ¶49).
- **VACF route.** Measure the velocity autocorrelation via `compute vacf`. The time integral of the VACF is proportional to the diffusion coefficient. Accumulate the instantaneous VACF with `fix vector`, and integrate with `variable trap` to extract `D`.
- These `compute`/`fix`/`variable` names are documented at the how-to's version; confirm they exist in the installed LAMMPS before use. Do not substitute other command names from memory.

## Unit conventions

LAMMPS `units lj`: quantities are unitless; mass, `σ`, `ε`, and `k_B = 1` are fundamental; the time unit is fixed by `ε = m σ²/τ²`. Temperature is reduced: `T* = T k_B / ε`. Before reporting `D` or `η` in physical units, convert using the material's `m`, `σ`, `ε`. A unitless slope is not a physical diffusivity. Other `units` styles carry their own base quantities and are not anchored here; confirm the active style from the input script before converting.

## GROMACS

No GROMACS passage was supplied in the original evidence for this skill, so no GROMACS command, tool, or output field is asserted here. If a GROMACS discharge is in hand, the field names and cadence must be verified from the installed GROMACS documentation before the estimator is chosen; do not transfer LAMMPS command names.

## Diagnostic procedure behind `scripts/check_case.py`

The script computes two window-sensitivity diagnostics on fabricated series. Read it as a demonstration of the *diagnostic logic*, not as a transport calculation.

### Estimator normalisation used by the script

`diffusion_from_slope((t0, msd0), (t1, msd1), d) = (msd1 − msd0)/(t1 − t0)/(2d)`.

The `2d` denominator matches the transport reference's convention that the MSD is averaged over the chosen `N` entities and over `d` Cartesian components (here `d = 3` for a homogeneous 3-D system). The script sums isotropic 3-D components and divides by `2·3 = 6`.

`trapezoid_integral(points) = Σ (t_{k+1} − t_k)(c_k + c_{k+1})/2`.

The VACF integral divides the trapezoid sum by `d = 3` to match the components averaged.

### Synthetic MSD series

Points as used by the script's slope calls:

| Window | `t` range | `msd` range | Endpoint slope `(2·3)` denominator |
| --- | --- | --- | --- |
| early | 0 → 1 | 0 → 0.6 | 0.10 |
| middle | 2 → 4 | 2.4 → 4.8 | 0.20 |
| late | 4 → 6 | 4.8 → 7.2 | 0.20 |

Interpretation: the early window's slope is half the middle's because it sits in the ballistic/pre-diffusive regime. Middle and late happen to match, but this is built into the fabricated numbers; it is not a convergence proof. A real report needs regression, fit uncertainty, and window sensitivity (transport ¶57, ¶39).

### Synthetic VACF series

Points `(t, C(t))`: `(0, 3.0)`, `(1, 0.0)`, `(2, −0.6)`, `(3, −0.6)`.

| Integral over | Trapezoid sum / 3 |
| --- | --- |
| first two points | 0.50 |
| full series | 0.20 |

Interpretation: stopping before the negative lobe overestimates the integral. Continuing through the negative tail changes the answer by a factor of 2.5. The lesson is general (truncate too early → biased high), but the factor is specific to the synthetic series.

### Captured output (run under `python3` from this skill's directory)

```
3D MSD endpoint-slope diagnostic: early=0.10, middle=0.20, late=0.20
3D dot-product VACF integral: early=0.50, through negative tail=0.20
Both examples expose window sensitivity. These synthetic values are not converged transport estimates.
```

The `assert` statements in the script use the same normalisation, so a passing run confirms the script's own arithmetic, not the science. The `check_case.py` link in `SKILL.md` points at this same executable.

### Explicit limits

- Synthetic, `d = 3` fixed; no `d = 1` or `d = 2` cases.
- Endpoint slopes, not regressions; no fit uncertainty.
- Coarse trapezoid, no tail extrapolation.
- No replicates, no finite-size sweep, no unit system.
- The "not converged" line printed by the script is the intended conclusion, not a failure message.
- The script calls `scripts/check_case.py` from the skill directory; run `python3 scripts/check_case.py`, not from elsewhere.

## Handoff boundaries

The scientific decisions that this skill does not own:

| Decision | Owning sibling |
| --- | --- |
| Displacement identifiability, wrapped vs continuous | `md-interpret-periodic-trajectory` |
| Sufficient sampling and time origins | `md-assess-sampling` |
| Force-field / model validation | `md-verify-model-inputs` |
| Simulation stability, stress-tensor blow-ups | `md-diagnose-instability` |
| Run continuity, restart boundaries | `md-verify-run-continuity` |
| Study provenance and analysis-chain audit | `md-audit-study` |

This reference does not duplicate those passages. Use each sibling for its decision.
