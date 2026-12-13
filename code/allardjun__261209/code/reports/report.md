# An anchored disordered peptide near a charged cylinder

A minimal OpenMM + CALVADOS simulation, with validation.

## Summary

We simulate Histatin 5 (Hst5), a 24-residue disordered peptide, with one end tethered next to a long charged cylinder.
The peptide uses the CALVADOS 2 coarse-grained model [1, 2].
Each residue is one bead.
OpenMM runs the dynamics [3].

Every main piece is built twice: once with the package API and once from scratch.
What we found:

- The two builds give the same energies and forces, to rounding error.
- The free peptide has Rg = 1.32 nm in both pipelines.
  The measured value is 1.38 ± 0.05 nm [5].
- The anchor and the cylinder give the correct Boltzmann distributions for a single bead.
- The full anchored simulation gives the same results in both pipelines, within statistical error.
- As the cylinder charge grows, more of the peptide touches the surface.
  The peptide flattens onto the surface but keeps its overall size.

## The model

### The peptide

CALVADOS 2 is a one-bead-per-residue model for disordered proteins [1, 2].
It has three terms.

- **Bonds.** Neighbouring beads are joined by stiff harmonic springs (rest length 0.38 nm, spring constant 8033 kJ mol⁻¹ nm⁻²).
- **Short-range contacts.** Each pair of beads interacts through the Ashbaugh–Hatch potential [4].
  It is a Lennard-Jones potential whose attractive part is scaled by a "stickiness" λ.
  Each residue type has its own size σ and stickiness λ, fitted to experiments [1, 2].
  The energy scale is 0.2 kcal mol⁻¹ and the cutoff is 2 nm.
- **Charges.** Charged beads interact through a screened Coulomb (Debye–Hückel) potential, cut off at 4 nm.
  Lys and Arg carry +1, Asp and Glu carry −1.
  His carries a fractional charge set by the pH.
  The chain ends carry +1 (N-terminus) and −1 (C-terminus).

We use the conditions of the Hst5 X-ray scattering experiment [5]: 293 K, 150 mM salt, pH 7.5.
The Bjerrum length is then 0.71 nm and the Debye screening length is 0.79 nm.
Hst5 (`DSHAKRHHGYKRKFHEKHHSHRGY`) has net charge +5.2 at this pH.
Its seven Lys and Arg residues sit at positions 5, 6, 11, 12, 13, 17 and 22.
At pH 7.5 its seven His residues are almost neutral (+0.03 each).
The first bead is neutral overall, because the Asp charge cancels the N-terminal charge.

### The anchor

The N-terminal bead is tied to a fixed point by a harmonic spring, U = ½ k |r − r₀|².
We use k = 10⁴ kJ mol⁻¹ nm⁻², similar to the bond stiffness.
The bead then wanders only 0.027 nm (root-mean-square) from the anchor point.
The anchor point sits 1 nm above the cylinder surface.

### The cylinder

The cylinder is infinitely long, with radius R = 5 nm.
Its surface carries a uniform charge density σ, in units of e nm⁻².
Its default value is −0.2 e nm⁻², so it attracts the positively charged peptide.

The cylinder acts on each bead through two terms.

- **A wall.** A purely repulsive Weeks–Chandler–Andersen wall stops beads entering the cylinder.
  Its length scale is the bead radius, and its energy scale matches the peptide model.
- **Electrostatics.** A bead with charge q at distance ρ from the axis has energy U = q A K₀(κρ).
  Here K₀ is a modified Bessel function and κ is the inverse Debye length.

The amplitude A depends on whether salt can enter the cylinder.
CALVADOS treats every charge as sitting in salt water.
If we build the cylinder from CALVADOS-style point charges and add up their screened potentials, we get A = 4π ℓ_B k_BT σ R I₀(κR).
This is our default, because it matches the peptide model exactly.
A cylinder that keeps salt out gives instead A = 4π ℓ_B k_BT σ / (κ K₁(κR)), from the linearised Poisson–Boltzmann equation [6].
The two agree for thin cylinders.
For thick cylinders the default is half as strong, because the surface charge is screened from both sides.
The code switches between them with one flag (`CylinderParams.salt_inside`).

With the default, a +1 bead touching the surface feels −0.45 kT at σ = −0.2 e nm⁻².
The energy scales linearly with σ.

OpenMM's expression language has no Bessel functions.
So we tabulate the potential once and let OpenMM interpolate it with a cubic spline.

### Dynamics

We integrate Langevin dynamics with a 10 fs time step and a friction of 0.01 ps⁻¹, the CALVADOS defaults.
Each long run has 2 ns of equilibration and 200 ns of sampling, saved every 20 ps (10⁴ frames).
Error bars are standard errors from block averaging [7].
A 200 ns run takes about 25 minutes on one Apple M1 core.

## Two ways to build each piece

The project brief asks for both the package API and a from-scratch version wherever there is a choice.
The table lists each pair.

| Piece | Package API | From scratch |
|---|---|---|
| Peptide forces | `calvados.sim.Sim.build_system()` | Bonds, Ashbaugh–Hatch and Debye–Hückel written directly as OpenMM forces |
| Debye–Hückel constants | `calvados.interactions.genParamsDH` | CODATA constants from `scipy.constants` |
| Integrator | OpenMM `LangevinMiddleIntegrator` [8] | BAOAB Langevin splitting [9] as an OpenMM `CustomIntegrator` |
| Run loop | CALVADOS `Sim.simulate()` (writes DCD) | Our loop over an OpenMM `Context` (writes NumPy arrays) |
| Rg analysis | `calvados.analysis.calc_rg` via MDAnalysis | NumPy |
| Error bars | CALVADOS `BlockAnalysis` | Our block-doubling estimate |
| Cylinder field | Explicit point charges on the surface | Closed-form Bessel-function result |

We call the two complete routes the **CALVADOS pipeline** and the **ab initio pipeline**.
The anchor and cylinder forces are shared, since neither package provides them.

## Validation

Each check below is quick to rerun and has a clear pass condition.
`uv run pytest` covers the first two in about two seconds.
`scripts/validate.py` runs checks 1–4 in minutes.
Checks 5 and 6 use the long runs.
All numbers are in [`data/validation.json`](https://github.com/allardjun/261209/blob/HEAD/reports/data/validation.json) and [`data/results.json`](https://github.com/allardjun/261209/blob/HEAD/reports/data/results.json).

### 1. The two builds give the same forces

We took 100 conformations of the anchored peptide and evaluated each energy term with both builds.

| Term | Largest energy (kJ/mol) | Largest difference (kJ/mol) |
|---|---|---|
| Bonds | 61 | 0 |
| Ashbaugh–Hatch | 12 | 4 × 10⁻¹⁵ |
| Debye–Hückel | 3.6 | 9 × 10⁻⁶ |
| Anchor | 11 | 0 |
| Cylinder electrostatics | 0.92 | 0 |

The largest force difference is 7 × 10⁻⁶ kJ mol⁻¹ nm⁻¹, against forces up to 600 kJ mol⁻¹ nm⁻¹.
The small Debye–Hückel difference has a known cause.
CALVADOS rounds the physical constants, which shifts its Debye length by 2 parts per million.

### 2. The cylinder field is right

We checked the closed-form field in two ways (Figure 1).
First, we placed a single +1 bead at several heights and read the energy back from OpenMM.
The tabulated spline matches the formula to better than 10⁻¹³.
Second, we replaced the smooth cylinder by point charges on a square grid and summed their screened potentials directly.
The sum converges to the formula as the grid gets finer.
At 0.1 nm spacing the difference is below 10⁻⁷.

![Cylinder field](https://github.com/allardjun/261209/raw/HEAD/reports/figures/val_cylinder_field.png)

*Figure 1.
(a) Energy of a +1 charge versus height above the cylinder surface, for σ = −0.2 e nm⁻².
Lines: the two closed-form results.
Circles: OpenMM's tabulated field.
Crosses: a sum over point charges.
(b) Relative error of the point-charge sum versus grid spacing.*

### 3. The anchor obeys equipartition

A single bead on the anchor spring alone should satisfy ⟨|r − r₀|²⟩ = 3 k_BT / k exactly.
This holds for any mass, friction or time step that the integrator handles correctly.
We ran 2 × 10⁶ steps with each pipeline (friction 1 ps⁻¹ to decorrelate faster).

| Pipeline | ⟨\|r − r₀\|²⟩ / (3 k_BT / k) | Kinetic temperature / T |
|---|---|---|
| API build + `LangevinMiddleIntegrator` | 0.9995 ± 0.0065 | 0.9997 |
| Ab initio build + BAOAB | 1.0002 ± 0.0063 | 0.9980 |

### 4. A charged bead samples the right Boltzmann distribution

This test checks the cylinder wall, the cylinder field and the integrator together.
We put one +1 bead on a weak spring (k = 2 kJ mol⁻¹ nm⁻²) next to a strongly charged cylinder (σ = −0.5 e nm⁻²).
The exact height distribution follows from integrating the Boltzmann factor over the plane.
Both pipelines reproduce it (Figure 2).
The exact mean height is 1.31 nm.
The simulations give 1.34 ± 0.03 nm (API) and 1.26 ± 0.04 nm (ab initio).
An uncharged cylinder would give a clearly different curve.

![Single bead](https://github.com/allardjun/261209/raw/HEAD/reports/figures/val_boltzmann_single_bead.png)

*Figure 2.
Height distribution of a single +1 bead near a charged cylinder.
Black: exact.
Dashed: exact, if the cylinder were uncharged.
Dots: simulations.*

### 5. The free peptide has the measured size

We removed the anchor and the cylinder and simulated free Hst5 for 200 ns with each pipeline (Figure 3).

| Route | Rg (nm) |
|---|---|
| CALVADOS pipeline, analysed with CALVADOS tools | 1.318 ± 0.003 |
| Ab initio pipeline, analysed with NumPy | 1.322 ± 0.004 |
| Experiment (X-ray scattering) [5] | 1.38 ± 0.05 |

The two pipelines agree within their errors.
The two analysis routes, applied to the same trajectory, agree to 10⁻⁶ nm in every frame.
The simulated Rg is 4% below experiment, or 1.2 experimental standard errors.

This check reproduces the model's fit rather than testing it independently.
Hst5 was one of the proteins used to fit CALVADOS [1, 2].

![Free chain](https://github.com/allardjun/261209/raw/HEAD/reports/figures/val_free_chain_rg.png)

*Figure 3.
Distribution of the radius of gyration of free Hst5.
The grey band is the experimental value ± its error.*

### 6. The full anchored system agrees between pipelines

We ran the anchored peptide at the default charge (σ = −0.2 e nm⁻²) with both complete pipelines.
The height profiles and the bead distributions overlap (Figure 4).

| Quantity | CALVADOS pipeline | Ab initio pipeline | Difference / combined error |
|---|---|---|---|
| Rg (nm) | 1.323 ± 0.003 | 1.323 ± 0.004 | 0.0 |
| Fraction of residues touching | 0.0925 ± 0.0015 | 0.0925 ± 0.0014 | 0.0 |
| Mean height (nm) | 1.89 ± 0.01 | 1.90 ± 0.01 | 1.0 |
| Free-end height (nm) | 2.54 ± 0.02 | 2.57 ± 0.02 | 1.1 |
| Rg along the axis (nm) | 0.747 ± 0.005 | 0.734 ± 0.005 | 1.8 |
| Rg perpendicular to the surface (nm) | 0.693 ± 0.005 | 0.707 ± 0.005 | 1.9 |
| Rg around the cylinder (nm) | 0.720 ± 0.005 | 0.719 ± 0.005 | 0.2 |

All differences are within two combined standard errors.
The two largest have opposite signs and cancel in the total Rg, which is what noise would do.
Longer or repeated runs would tighten this comparison.

![Cross-check](https://github.com/allardjun/261209/raw/HEAD/reports/figures/val_anchored_crosscheck.png)

*Figure 4.
Anchored Hst5 at σ = −0.2 e nm⁻², simulated with the two pipelines.
(a) Mean height of each residue above the surface, with ±2 standard errors.
(b) Distribution of all bead heights.*

## Results: effect of the cylinder charge

We ran the anchored peptide at six surface charges, from 0 to −0.75 e nm⁻² (Figure 5).
These runs use the ab initio pipeline.
A residue counts as "touching" when its bead centre is within 0.8 nm of the surface.

| σ (e nm⁻²) | Contact energy of +1 (kT) | Fraction touching | Chance any residue touches | Mean height (nm) | Free-end height (nm) | Rg (nm) |
|---|---|---|---|---|---|---|
| 0 | 0 | 0.060 | 0.38 | 2.08 | 2.76 | 1.334 |
| −0.1 | −0.22 | 0.073 | 0.44 | 1.99 | 2.63 | 1.327 |
| −0.2 | −0.45 | 0.092 | 0.51 | 1.90 | 2.57 | 1.323 |
| −0.3 | −0.67 | 0.115 | 0.58 | 1.79 | 2.46 | 1.324 |
| −0.5 | −1.12 | 0.172 | 0.72 | 1.60 | 2.31 | 1.325 |
| −0.75 | −1.69 | 0.258 | 0.87 | 1.36 | 2.08 | 1.327 |

Standard errors are about 0.002 for the fractions, 0.01–0.02 nm for the heights and 0.004 nm for Rg.

What the sweep shows:

- **More charge, more contact.**
  The fraction of residues touching the surface rises four-fold, from 6% to 26%.
  Even an uncharged cylinder gets some contact, because the anchor is only 1 nm away.
- **The positive patch stays down.**
  With no charge, the peptide rises steadily away from the anchor (Figure 5a).
  At the highest charge, residues 2–12 instead stay level with the anchor, at mean heights of 0.9–1.1 nm.
  This stretch holds four of the seven positive charges (K5, R6, K11, R12), and K5 sits lowest.
- **The peptide flattens but keeps its size.**
  Rg stays between 1.32 and 1.33 nm.
  But its extent perpendicular to the surface shrinks by 21%.
  Its extent along and around the cylinder grows by about 8% and 10% (Figure 5d).

![Sweep](https://github.com/allardjun/261209/raw/HEAD/reports/figures/sweep_sigma.png)

*Figure 5.
Anchored Hst5 at different cylinder charges σ.
(a) Mean height of each residue.
(b) Distribution of all bead heights.
(c) Fraction of residues touching the surface.
(d) Rg split into parts along the cylinder axis, around it, and perpendicular to the surface.
Error bars are ±2 standard errors and are mostly smaller than the markers.*

### Snapshots

The simulation is fully 3D, with the cylinder axis along z.
Figure 6 shows the peptide at three moments, next to an uncharged and a strongly charged cylinder, from two directions.
The **end view** looks along the cylinder axis, so the cylinder appears as a disc.
The **side view** looks across the axis, so the cylinder appears as a band with its axis running left to right.
In both views the cylinder is at the bottom and height above the surface points up.
Beads are drawn to scale and coloured by charge.
Next to the charged cylinder, the positive beads (blue) stay close to the surface.
Next to the uncharged cylinder, the peptide drifts away from it more freely.

![Snapshots](https://github.com/allardjun/261209/raw/HEAD/reports/figures/snapshots.png)

*Figure 6.
Hst5 at 50, 100 and 150 ns, next to an uncharged cylinder (top two rows) and a cylinder with σ = −0.75 e nm⁻² (bottom two rows).
Each moment is shown in the end view and the side view.
The cross marks the anchor point.
Both views are flat projections.
In the side view, a bead beside the cylinder can appear to overlap the band, because the surface curves away from the viewer there.
Beads behind the cylinder are hidden by it.*

The animation below shows both runs in both views, one frame per nanosecond.
Consecutive frames are largely independent shapes, because the chain moves a lot in 1 ns at this low friction.
So the animation shows the range of shapes the peptide takes, not its real motion.
A smoother 40-second movie (one frame per 0.2 ns) is written to `$PROJECTDIR/anchored_idp_cylinder/movies/anchored_hst5.mp4` by `code/scripts/render.py`.
It is not stored in the repository.

![Animation](https://github.com/allardjun/261209/raw/HEAD/reports/figures/anchored_hst5.gif)

## Limitations

- **Linear screening.**
  Debye–Hückel theory assumes the electrostatic energy is small compared with k_BT.
  At σ = −0.75 e nm⁻² a +1 charge at contact feels −1.7 kT, so the linear theory is being stretched.
  Real highly charged surfaces also bind counter-ions, which this model leaves out.
- **Salt inside the cylinder.**
  The default lets the cylinder's charge be screened from inside as well as outside.
  A real filament excludes salt, which would nearly double the attraction for this radius (Figure 1a).
- **Truncation.**
  CALVADOS cuts the peptide's own Debye–Hückel term at 4 nm.
  The cylinder field is not cut off.
  The difference is small, because the field drops by e⁻⁵ over 4 nm.
- **Time scales.**
  The low friction speeds up sampling but makes the dynamics unphysical.
  Only equilibrium averages are meaningful.
- **One run per condition.**
  Error bars come from block averaging within a single 200 ns run.
- **Not an independent test.**
  Hst5 was part of the CALVADOS training set (check 5).

We also found a small bug in CALVADOS.
`calvados.analysis.yukawa_potential` fails to compile under Numba because it calls `typing.cast`.
Our tests call the underlying Python function instead.

## Possible next steps

- Switch `salt_inside` off, or add counter-ion condensation, for a more realistic filament.
- Graft the anchor onto the surface, or add several anchored chains.
- Replace the smooth cylinder by explicit beads, for example a coarse-grained microtubule.
  The point-charge check (Figure 1b) shows how fine the grid must be.
- Vary the salt concentration, which sets the screening length.
- Use other sequences, such as charge-scrambled variants of Hst5.

## Reproducing this report

See [`../code/README.md`](https://github.com/allardjun/261209/blob/HEAD/code/README.md).
In short, from `code/`:

```bash
uv sync
uv run pytest
uv run python scripts/validate.py
bash scripts/run_all.sh 7
uv run python scripts/analyze.py
uv run python scripts/render.py
```

Simulation output goes to `$PROJECTDIR/anchored_idp_cylinder/`.
Each run directory holds its parameters (`params.json`) and the git commit, package versions and machine (`provenance.json`).

## References

1. Tesei G, Schulze TK, Crehuet R, Lindorff-Larsen K. Accurate model of liquid–liquid phase behavior of intrinsically disordered proteins from optimization of single-chain properties. *Proc Natl Acad Sci USA* 118, e2111696118 (2021). [doi:10.1073/pnas.2111696118](https://doi.org/10.1073/pnas.2111696118)
2. Tesei G, Lindorff-Larsen K. Improved predictions of phase behaviour of intrinsically disordered proteins by tuning the interaction range. *Open Res Eur* 2, 94 (2022). [doi:10.12688/openreseurope.14967.2](https://doi.org/10.12688/openreseurope.14967.2)
3. Eastman P, et al. OpenMM 8: Molecular dynamics simulation with machine learning potentials. *J Phys Chem B* 128, 109–116 (2024). [doi:10.1021/acs.jpcb.3c06662](https://doi.org/10.1021/acs.jpcb.3c06662)
4. Ashbaugh HS, Hatch HW. Natively unfolded protein stability as a coil-to-globule transition in charge/hydropathy space. *J Am Chem Soc* 130, 9536–9542 (2008). [doi:10.1021/ja802124e](https://doi.org/10.1021/ja802124e)
5. Cragnell C, Durand D, Cabane B, Skepö M. Coarse-grained modeling of the intrinsically disordered protein Histatin 5 in solution: Monte Carlo simulations in combination with SAXS. *Proteins* 84, 777–791 (2016). [doi:10.1002/prot.25025](https://doi.org/10.1002/prot.25025)
6. Stigter D. Interactions of highly charged colloidal cylinders with applications to double-stranded DNA. *Biopolymers* 16, 1435–1448 (1977). [doi:10.1002/bip.1977.360160705](https://doi.org/10.1002/bip.1977.360160705)
7. Flyvbjerg H, Petersen HG. Error estimates on averages of correlated data. *J Chem Phys* 91, 461–466 (1989). [doi:10.1063/1.457480](https://doi.org/10.1063/1.457480)
8. Zhang Z, Liu X, Yan K, Tuckerman ME, Liu J. Unified efficient thermostat scheme for the canonical ensemble with holonomic or isokinetic constraints via molecular dynamics. *J Phys Chem A* 123, 6056–6079 (2019). [doi:10.1021/acs.jpca.9b02771](https://doi.org/10.1021/acs.jpca.9b02771)
9. Leimkuhler B, Matthews C. Rational construction of stochastic numerical methods for molecular sampling. *Appl Math Res Express* 2013, 34–56 (2013). [doi:10.1093/amrx/abs010](https://doi.org/10.1093/amrx/abs010)
