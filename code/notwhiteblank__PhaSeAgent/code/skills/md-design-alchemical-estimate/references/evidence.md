# Evidence for `md-design-alchemical-estimate`

This file holds engine-specific fields, version-dependent commands, exact schemas, and procedural detail that would otherwise load the decision logic in `SKILL.md`. Read it when you need to name a specific engine's output or decide whether a stored record is compatible.

The supplied archive contributes three sources. Use each only for what it supports here.

- **alchemical** — review article `https://arxiv.org/pdf/2008.03067` (SHA256 `e6f891fef38ea76654905dc8705e0c197d6e60be75218cf195f537c6092a5273`).
- **york** — FE-ToolKit paper `https://theory.rutgers.edu/resources/pdfs/giese-et-al-2025-fe-toolkit.pdf` (SHA256 `020b0caf9ed0ca1e35d61ee95aa20c616981e89769a6446048017a55d67bdcf2`).
- **alchemlyb** — tutorial `https://alchemlyb.readthedocs.io/en/latest/tutorial.html` (SHA256 `62c898417e87910a8fb112abce782f397695f450219cbf4d572077eb7c2cd084`).

None of these archive pages commits to field names for arbitrary engines. Where this file shows sample formats, they are the exact formats from the cited tutorial and should be treated as that tool's internal representation, not a required schema you must reproduce.

## Symbols and Definitions from the Archive

From alchemical, the list of symbols defines the fixed vocabulary [alchemical-f0016-9c07ccdd3a6faac6](https://arxiv.org/pdf/2008.03067):

- `U` — potential energy; `u` — reduced potential describing a thermodynamic state.
- `ΔG` in the isothermal-isobaric ensemble; `ΔA` in the canonical ensemble.
- `Δf` — reduced (dimensionless) free energy; `Δf̂` — an estimator value.
- `β ≡ (k_B T)^{-1}`; `k_B` Boltzmann.
- `λ` (written `~λ`) — alchemical progress parameter, which may be multidimensional.
- `g` — statistical inefficiency; `C_t` — discrete-time-normalized fluctuation autocorrelation; `τ_eq` — integrated autocorrelation time; `t_0` — equilibration time.
- `O` — overlap matrix.

Use these names in any report or data contract you construct; do not invent alternatives such as `sigma` for statistical inefficiency when the archive defines `g`.

## The Reduced Potential

The reduced potential accounts for changes in volume at constant pressure and particle number at constant chemical potential [alchemical-f0037-73731f81680250db](https://arxiv.org/pdf/2008.03067):

```
u(q; λ) = β ( U(q; λ) + p V(q) + Σ_i μ_i N_i(q) + … )
```

Consequences for the data contract:

- If your simulation is at constant pressure, the pV term must be part of every stored reduced potential used by MBAR or by BAR. A record of U alone is not sufficient; it omits the pV fluctuation.
- If solvent molecules can be added or removed (open ensemble), the μ_i N_i terms belong in the reduced potential too; a u built from U only is silently incomplete.
- For canonical simulations of a fixed-composition box, the pV and μ N terms are constants and drop out of differences; then U-based and u-based records agree, provided both are stored per sample.

## Endpoint Pathologies and Soft-Core, Conceptually

From alchemical, interpolating both electrostatics and Lennard-Jones linearly toward off while sites are being inserted or removed leaves "infinitely large attractive and repulsive electrostatic terms 'bare' at small ~λ, resulting in the simulation crashing" [alchemical-f0126-5fe04f475c16e946](https://arxiv.org/pdf/2008.03067). The review's recommended alternative:

- Soften the Lennard-Jones interaction so that "the Coulomb interaction is softened more rapidly than the Lennard-Jones interaction to avoid charge penetration issues" [alchemical-f0126-5fe04f475c16e946](https://arxiv.org/pdf/2008.03067).
- Or, for a safe but potentially more expensive path, perform off/on in sequence: electrostatics off, then insert/remove Lennard-Jones, then electrostatics on for sites that remain [alchemical-f0126-5fe04f475c16e946](https://arxiv.org/pdf/2008.03067).
- For single-topology morphing between A and B, soft-core is used to convert the atom type; for dual topology, soft-core governs the dummy-to-interacting transition [alchemical-f0092-db3cc6684b4b9cc3](https://arxiv.org/pdf/2008.03067).

The archive does not prescribe a particular soft-core functional form or parameter values. What you must record is the form used and the parameters passed to the engine; do not substitute the linear ζ interpolation from eq. 20 of the review for endpoint-insertion or deletion.

## Overlap Matrices

The overlap matrix `O` is `K × K`, where `K` is the number of simulated states, one row/column per λ [alchemical-f0198-3e72043d861e9c3a](https://arxiv.org/pdf/2008.03067):

- `O_{i,j}` is the average probability that a sample generated at λ_i is observed at λ_j, computed from samples from all states. Each row and each column sum to 1.
- For accurate calculations, the matrix should be at least tridiagonal: every state overlaps with nearest neighbors in both directions.
- Off-diagonal values are negatively correlated with the variance of the free energy difference between i and j.
- Overlap matrices are useful for BAR and MBAR; they "cannot help assess reliability of estimates when using TI" [alchemical-f0198-3e72043d861e9c3a](https://arxiv.org/pdf/2008.03067).

If you are reporting a calculation whose only stored output is dH/dλ samples, do not present an overlap matrix as if it validated the TI estimate.

## Sample Formats as Shown by `alchemlyb`

The alchemlyb tutorial shows one concrete representation of a reduced-potential record. This is the sample format used by that tool for GROMACS-derived data; it is not a required engine-agnostic schema.

- `extract_u_nk(xvg, T=300)` returns a table whose columns are the λ values and whose index includes physical time; each row is one configuration with u_k evaluated at every intermediate state [alchemlyb-f0003-7ccc3d354e19a99f](https://alchemlyb.readthedocs.io/en/latest/tutorial.html). The example has 4001 rows × 5 λ columns at 10 ps spacing.
- `decorrelate_u_nk(u_nk)` subsamples the table; the example drops to 2001 rows while preserving the λ columns and the time index [alchemlyb-f0005-77d30bdf943390a5](https://alchemlyb.readthedocs.io/en/latest/tutorial.html).
- The `ABFE` workflow parses `dhdl`, `u_nk` (implicitly, when needed), and supplies estimators `('MBAR', 'BAR', 'TI')` together with `overlap='O_MBAR.pdf'`, `breakdown=True`, and `forwrev=10` arguments [alchemlyb-f0015-8ddbd22a95101e03](https://alchemlyb.readthedocs.io/en/latest/tutorial.html). The workflow description also states that parsing, unequilibrated-frame removal, and decorrelation are performed before estimators are applied [alchemlyb-f0016-8c202a1f782888eb](https://alchemlyb.readthedocs.io/en/latest/tutorial.html).

For the data contract in `SKILL.md`, the following correspondences can be used:

| Skill term | alchemlyb sample column or field | Note |
| --- | --- | --- |
| `dH_dlambda` | `dhdl` XVG data column | Engine-specific; see the parsing tutorial |
| `cross_reduced_potentials` | `u_nk` table columns | One column per λ, one row per sample |
| `neighbor_cross_energies` | Subset of `u_nk` at adjacent λ only, or `dhdl` if the engine also stores cross-energies | BAR only needs adjacent-state pairs, but the estimator can accept the full `u_nk` and select |
| `state_labels` and `times` | `time` index and `fep-lambda` column | Present as index levels in the sample |
| `sample_counts` | Row counts per state after subsampling | Must be recorded before MBAR; the tutorial shows decorrelation is applied first |

The workflow bundle passed to `ABFE(..., estimators=('MBAR', 'BAR', 'TI'), overlap='O_MBAR.pdf', breakdown=True, forwrev=10)` is one validated way to run the three estimators on the same record [alchemlyb-f0015-8ddbd22a95101e03](https://alchemlyb.readthedocs.io/en/latest/tutorial.html). It is not a recommendation from this skill to use every argument; it illustrates that a single record can feed all three when cross-state information is present.

The alchemlyb tutorial does not document command-line tools or default values. Do not paste `ABFE(...)` as a general command without checking the installed alchemlyb version, the units convention of the input, and whether `prefix`/`suffix` match the actual engine output; those checks are the user's responsibility under `md-verify-model-inputs`.

## Network Analysis (Adjacent Problem)

FE-ToolKit describes networkwide analysis over an alchemical graph with cycle-closure conditions and optional experimental priors [york-f0004-4cf1662ccaa195a6](https://theory.rutgers.edu/resources/pdfs/giese-et-al-2025-fe-toolkit.pdf), and automatic detection of unequilibrated sampling, poor overlap, correlation, and outliers [york-f0006-b465938c26f80062](https://theory.rutgers.edu/resources/pdfs/giese-et-al-2025-fe-toolkit.pdf). For a single-edge design, these tools diagnose the leg you have; they do not supply the physical target that fixes the legs. Network construction begins only after individual edges have well-defined endpoints and data contracts.

The FE-ToolKit paper references the Amber free-energy toolkit [york-f0037-b2851dd2d42e3393](https://theory.rutgers.edu/resources/pdfs/giese-et-al-2025-fe-toolkit.pdf) and the pmemdGTI implementation [york-f0046-8caf950f6064370a](https://theory.rutgers.edu/resources/pdfs/giese-et-al-2025-fe-toolkit.pdf) as the tools used in that ecosystem; treat these as citations to another workflow, not as endorsements or as commands.

## Thermodynamic Cycle Reference

For model states A and B with the same decoupled reference R, define the decoupling cost as `C_X = G_R − G_X`. The signed difference `G_B − G_A = C_A − C_B`. If the reference states are different, add their free-energy difference explicitly. [Alchemical best practices, thermodynamic cycles](https://arxiv.org/pdf/2008.03067)

## Diagnostic Script and Its Limits

`scripts/check_case.py` (linked from `SKILL.md`) exercises:

1. Sign of a two-leg transfer with a shared reference. The transfer function is `decouple_a − decouple_b` with the same reference for both, so `transfer_from_decoupling(6, 2) = 4` and its reverse is `-4`.
2. Set-difference membership of output fields against a toy required-set per estimator.

It deliberately does not:

- parse any real engine file, XVG, or DCD/NCDF trajectory;
- measure overlap, curvature, or autocorrelation;
- validate the field names against any shipped schema;
- run any estimator.

Any decision that depends on those items must rest on real records and the checks described in `SKILL.md`, not on this script's success. Treat its printed conclusions as synthetic data, not as a certificate.
