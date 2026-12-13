# Evidence for Alchemical Estimator Assessment

This reference holds engine-level fields, version-dependent examples, exact schemas, and the detailed diagnostic procedures that the main [SKILL.md](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-assess-alchemical-estimate/SKILL.md) treats as decisions. Use each source only for the proposition it supports.

## Estimator theory and the reduced potential

The reduced potential that makes MBAR and BAR portable across ensembles is

```
u(q; λ) = β[ U(q; λ) + p V(q) + Σᵢ μᵢ Nᵢ(q) + ··· ]
```

This is Eq. 10 in [alchemical-f0037-73731f81680250db](https://arxiv.org/pdf/2008.03067) (`https://arxiv.org/pdf/2008.03067`, PDF page 6 ¶37). The `β ≡ (k_B T)⁻¹` and `Δf` symbol definitions are in the List of Symbols, [alchemical-f0016-9c07ccdd3a6faac6](https://arxiv.org/pdf/2008.03067). When `U` is the only stored term, MBAR is computing a reduced free energy that excludes any `pV` or `μN` variation between the named states; that exclusion is only acceptable if those terms do not differ across the states of the leg.

The early estimators (Zwanzig FEP and numerical-quadrature TI) are described as "simple but statistically suboptimal"; BAR and its multistate generalizations are described as more efficient and less biased. This supports the plain reading that BAR should be preferred over the raw Zwanzig relation and that MBAR is a multistate generalization of BAR, not a separate physical theory. [alchemical-f0008-1e1a2d143d40edb0](https://arxiv.org/pdf/2008.03067) [alchemical-f0009-d4c4400101d47f02](https://arxiv.org/pdf/2008.03067). The full names in the abbreviations list are TI = Thermodynamic Integration, BAR = Bennett Acceptance Ratio, MBAR = Multistate Bennett Acceptance Ratio, FEP = Free Energy Perturbation. [alchemical-f0014-ea4d06220528c8c6](https://arxiv.org/pdf/2008.03067)

MBAR consumes conformations from all alchemical states and returns pairwise Δf between any two states. [alchemical-f0040-274f5dd5f932e746](https://arxiv.org/pdf/2008.03067) "some estimators such as the Multistate Bennett acceptance ratio (MBAR) [26] can exploit similarities between states to improve the precision of the estimates. This is achieved by using the conformations sampled at all alchemical states {~λk} to compute the free energy difference ∆f(~λi, ~λj) between any pair of states i, j (see Sec. 8.3)."

## Overlap matrix

The alchemical best-practices guide uses overlap as a phase-space diagnostic for reweighting. Its statement about both rows and columns summing to one does not apply in general to the matrix returned by PyMBAR with unequal sample counts. For that matrix, use the implementation's definition. [Alchemical best practices, “Overlap matrix,” p. 31](https://arxiv.org/pdf/2008.03067#page=31) · [PyMBAR 4.0.3, compute_overlap](https://github.com/choderalab/pymbar/blob/4.0.3/pymbar/mbar.py#L507-L557)

PyMBAR multiplies each column of the Gram matrix of weights by the retained sample count for that state. Thus `O_ij = N_j Σ_n W_ni W_nj`. With MBAR weight normalization, `Σ_j N_j W_nj = 1` for each sample and `Σ_n W_ni = 1` for each state. The row sum is therefore `Σ_j O_ij = Σ_n W_ni = 1`. For two identical states with counts 1 and 3, all four samples have weights `(1/4, 1/4)`. Both rows of `O` are `(1/4, 3/4)`, so the column sums are `(1/2, 3/2)`. The executable case checks these values with exact fractions. [Runnable case](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-assess-alchemical-estimate/scripts/check_case.py)

Report connectivity and the strength of overlaps for the states used in the estimate. Check the state order, orientation, and sample counts before comparing reports from different implementations. The cited guidelines provide no universal numerical threshold.

A utility that produces the overlap matrix for MBAR output is `plot_mbar_overlap_matrix(mbar.overlap_matrix)` → `O_MBAR.pdf` [alchemlyb-f0010-ef71cca6d935030e](https://alchemlyb.readthedocs.io/en/latest/tutorial.html). The documentation explicitly names this as a diagnostic plot; the accompanying text is one sentence and does not define thresholds. [alchemlyb-f0009-ef8135b6cea98e6b](https://alchemlyb.readthedocs.io/en/latest/tutorial.html)

## Data fields: parsing, decorrelation, and what the tables contain

From the alchemlyb tutorial `Parsing the Free Energy Data` [alchemlyb-f0003-7ccc3d354e19a99f](https://alchemlyb.readthedocs.io/en/latest/tutorial.html). Example `extract_u_nk(xvg, T=300)` returns a table indexed by `time` and `fep-lambda` whose columns are the λ values `0.0, 0.25, 0.5, 0.75, 1.0`. Rows are 0, 10, 20, …, 40000; the table is `4001 rows × 5 columns`. This is the shape of an `u_nk` table: one row per sample, one column per evaluated state.

From `Decorrelating the Data` [alchemlyb-f0005-77d30bdf943390a5](https://alchemlyb.readthedocs.io/en/latest/tutorial.html). `decorrelate_u_nk(u_nk)` returns a table with the same columns but with the `time` index subsampled (the example goes from 4001 rows to 2001 rows while retaining columns for every λ). This is the support for saying "report the degrees of freedom after decorrelation, not the raw row count." The documentation does not specify a `g` threshold; treat the subsampled row count as the effective number of samples in the uncertainty.

The automated workflow example [alchemlyb-f0015-8ddbd22a95101e03]:

```
ABFE(units='kcal/mol', software='GROMACS', dir=dir,
     prefix='dhdl', suffix='xvg', T=298, outdirectory='./')
workflow.run(skiptime=10, uncorr='dhdl', threshold=50,
             estimators=('MBAR', 'BAR', 'TI'), overlap='O_MBAR.pdf',
             breakdown=True, forwrev=10)
```

and [alchemlyb-f0016-8c202a1f782888eb](https://alchemlyb.readthedocs.io/en/latest/tutorial.html) "The workflow uses parsing to parse the data from the energy files, remove the initial un-equilibrated frames and decorrelate the data with subsampling. The decorrelated datasets dHdl and u_nk are then passed to estimators for free energy estimation. The workflow will also perform a set of analysis that allows the user to examine the quality of the estimation."

These show that the estimators are selected by name in the workflow and that `dHdl` feeds TI while `u_nk` feeds BAR/MBAR. The exact argument names (`skiptime`, `uncorr`, `threshold`, `forwrev`) belong to this documented version of the alchemlyb workflow; do not infer them for other packages. Do not read this example as an endorsement of any particular `threshold` value as a convergence criterion.

## Equilibration and time series

From [alchemical-f0157-e6fa056c0e5d6a8c](https://arxiv.org/pdf/2008.03067) (`https://arxiv.org/pdf/2008.03067`, PDF page 26 ¶157): "where g[t0,T] is the statistical ineﬃciency of a timeseries at, described in more detail below. Conveniently, this procedure also produces the information necessary to decorrelate the simulation data for estimating the free energy differences … This approach is implemented within the MBAR [187] and alchemlyb [188] packages, and is highly recommended for standard practice."

Commissioning and integration of free energy surfaces similarly ingest equilibrated regions from many simulations; the automated-detection approach in FE-ToolKit is described at [york-f0006-b465938c26f80062](https://theory.rutgers.edu/resources/pdfs/giese-et-al-2025-fe-toolkit.pdf) and [york-f0011-6a3011291fe39fee](https://theory.rutgers.edu/resources/pdfs/giese-et-al-2025-fe-toolkit.pdf).

## Time-window, direction, and cycle closure

[alchemical-f0133-4cac0799929e4bce](https://arxiv.org/pdf/2008.03067) (`https://arxiv.org/pdf/2008.03067`, PDF page 21 ¶133): "One useful metric to use for termination is the expected or desired uncertainty … though care must be exercised should the uncertainty estimate prove unreliable. In particular, if the rate of change in the free energy estimate is signiﬁcant when this condition is met, the simulation may not be locally converged, and more sampling may be necessary to determine a stable free energy estimate which is no longer changing signiﬁcantly over time. However, this is not the only metric … For example, convergence of relative free energy calculations in predictive simulations where the entire phase space is not known in advance, requires sampling the diﬀerent kinetically stable states [75]."

Cycle closure from [alchemical-f0102-5f4ca756008151db](https://arxiv.org/pdf/2008.03067) (PDF page 16 ¶102): "Fully converged binding free energy calculations yield binding free energy changes which sum to zero around any closed cycle. However, in practice errors may not sum to zero around closed cycles, providing a way to look for potential sampling problems." The figure marks bad cycle closures with red and indicates that the "red arrow" corresponds to a "poorly converged simulation." The passage does not attribute a residual to a unique edge.

Network analysis to "enforce cycle closure conditions and (optionally) additional experimental constraints" is a documented capability of `edgembar` [york-f0004-4cf1662ccaa195a6](https://theory.rutgers.edu/resources/pdfs/giese-et-al-2025-fe-toolkit.pdf), and "Robust error analysis that considers correlation of time series data and independent trials, as well as cycle closure conditions" is listed in the FE-ToolKit feature summary [york-f0011-6a3011291fe39fee](https://theory.rutgers.edu/resources/pdfs/giese-et-al-2025-fe-toolkit.pdf). This supports the point that cycle-closure residual is interpreted against correlation and independent trials; without those inputs, the residual's uncertainty is unknown.

The perturbation map / network structure matters for whether cycles exist at all: "adding redundancy into the network means that a better error analysis can be carried out, by looking at cycle closure errors as discussed in sec. 8.5" [alchemical-f0098-6ef271e90428b764](https://arxiv.org/pdf/2008.03067).

## State mapping and restraints

From [alchemical-f0108-71893944ea3da0b5](https://arxiv.org/pdf/2008.03067) (PDF page 17 ¶108): a non-interacting ligand free to translate and rotate in the box uses `VL = Vbox` and `ξL = 8π²` with the rotational term zero; the formula requires thorough box exploration, "typically hard to achieve as the exploration process is governed by diﬀusion." The restraint is used to speed convergence and is typically necessary with Hamiltonian λ exchange. "When restraint are employed, the values of VL and ξL are restraint-dependent, but for commonly employed restraints, these can be usually easily computed analytically or numerically by solving the relevant integral." This is the support for applying the restraint correction once per reported leg, not per window.

The protocol should declare in advance how convergence will be judged; convergence judgment is not only the uncertainty threshold but also the drift, as described above.

## Synthetic case: schema and limits

The case file is [scripts/check_case.py](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-assess-alchemical-estimate/scripts/check_case.py). It has no external dependencies and prints exactly three lines. Internally it asserts:

- `bidirectional_neighbor_checks(partial, [0,1,2]) == [True, False]`: `right in sampled_evaluations[left]` and `left in sampled_evaluations[right]` for each neighbor pair. The partial table `{0:{0,1}, 1:{0,1,2}, 2:{2}}` gives `True` for `0↔1` (both directions present) and `False` for `1↔2` (only `1→2` has `2`, and only `2→2` at the other, so `1` is missing from `sampled_evaluations[2]`).
- `supports_table(partial, states) is False` and `supports_table(complete, states) is True`: for every state in `states`, every state must be evaluated. The complete table `{s: {0,1,2} for s in states}` satisfies this. This is an input-eligibility function; it is not the overlap matrix and can pass while overlap is still poor.
- Cycle residual: `sum((2.0, 3.0, -4.0)) == 1.0` and `sum((2.5, 2.5, -5.0)) == 0.0`. The second set of legs is a synthetic example of exact closure with nonzero per-edge bias; it is not a claim about any real dataset.

The script asserts; it does not estimate. No numeric free energy, uncertainty, `g`, or overlap value is computed. Do not cite these outputs as BAR or MBAR results. Do not extend the fixed state count, the fixed neighbor order, or the three-line cycle to other datasets without recomputing.

## Controlled claims from the case

Say: "the `1↔2` neighbor lacks reverse-direction data; BAR cannot consume this pair as a two-way estimate; add a bridge state or state the limitation." Do not say "BAR gives a wrong value" — no BAR output was produced.

Say: "the dense table passes the state-support input check; overlap must still be checked." Do not say "MBAR converged."

Say: "the residual `+1` flags inconsistency; the second synthetic set shows exact closure with offsetting biases." Do not say "the bad edge is `B→C`." The residual cannot uniquely identify that edge, and a zero residual does not validate.

## Cross-references

Sibling scientific decisions:

- `../md-assess-sampling/SKILL.md` for sampling adequacy in the states that feed the estimator.
- `../md-assess-biased-estimate/SKILL.md` for non-equilibrium and biased estimator interpretation.
- `../md-diagnose-instability/SKILL.md` when the underlying dynamics are unstable.
- `../md-design-alchemical-estimate/SKILL.md` for choosing the λ schedule and network in the first place (method choice upstream of this assessment).
- `../md-verify-model-inputs/SKILL.md` and `../md-verify-run-continuity/SKILL.md` for input and trace-level checks.
- `../md-audit-study/SKILL.md` for study-level claims that depend on these estimates.
- `../md-interpret-periodic-trajectory/SKILL.md` for trajectory-level geometry checks that feed equilibration or overlap evidence.
