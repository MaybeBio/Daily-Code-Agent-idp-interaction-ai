
Changelog
=========

2.2.3
------------------------------------------------------------

* Document the Linux collaborator installation, reproducible toy study and
  editable development workflow; exercise joint and SAXS-only tutorials in
  isolated Python environments on the Linux test runners.

* Prepare the stable release with a reproducible synthetic workflow, branch
  documentation, automated tests, and academic citation metadata. Correct the
  distribution metadata to reflect the existing Regents license.

* Build score and optimize help without importing scientific libraries.
  Load SPyCi-PDB calculators only for the requested live back-calculations.
* Add a JSON-configured workflow for an IDPConformerGenerator pool,
  independent SAXS backends, exact single-conformer scoring, ensemble-size
  searches, and score and structure summaries. Include an optional public
  LDRS CSSS integration against its original upstream revision.
* Install from pinned public IDPConformerGenerator and SPyCi-PDB revisions
  with ``python -m pip install .``. Run CRYSOL directly from X-EISD with the
  existing backend parameters and read the absolute-scale ``.abs`` curve.
  Load UCBShift only for live chemical-shift predictions.
* Load only the requested subcommand. Top-level help and version queries
  start without importing the numerical stack.
* Use dataset labels and a data-scaled uncertainty sweep in covariance
  diagnostics. Accept standard SAXS profile JSON and use ``-fc/--final-confs``
  for covariance optimization. Preserve the old covariance size option as
  an alias.
* Move study-specific preference analysis into the archive, separate
  SAXS extreme plotting from the score CLI, and declare the numeric
  dependencies in package metadata.
* Rename exhaustive single-conformer and equal-weight pair scoring to
  ``--grid-search-1`` and ``--grid-search-2``. Retain the old grid flags as
  compatibility aliases and preserve the default output paths.
* Archive the project-specific feature catalog, external reference CSV, and
  NPZ profile loader. Running both grids together supplies the matched
  monad reference directly.
* Extract ranked grid or optimizer results with ``xeisd subset``. Ranked
  extraction preserves member identities and saved weights in its manifest.
* Select joint driven-swap residual reports by the weighted total score and
  report weighted residuals for ``score --reweight``. Reject nonfinite CS inputs
  before ranking weighted candidates. Record joint and SAXS-only gains
  separately in the SAXS synergy log.
* Remove the standalone ``xeisd reweight`` saved-epoch replay and
  ``xeisd analyze`` conformer-dominance commands.
* Remove the pH4 Delta2D/DSSP consistency experiment and the
  ``--csss-cons`` flag family from ``score`` and ``optimize``.
* Remove the ``--rgdmax`` / ``--df2`` BioXTAS RAW diagnostics,
  the saved-table ``--plot-saxs-ls-extremes-from`` command, and
  the optimizer's ``--reweight-rank-tally`` and ``--reweight-rank-top-k``
  reports. Native SAXS plots, residual reports and per-epoch weights
  remain available.
* Support simple reweighting in ``xeisd score`` with the 0.33/0.67 defaults
  and the same native likelihood on the weighted profile. Preserve the uniform
  scores and report the weighted components, total, and effective size.
* Enable CS-only and joint SAXS/CS reweighting in ``xeisd optimize``
  with the existing candidate grids. Use ``--reweight --reweight-driven-swaps``
  to choose weights for each proposal before scoring swap acceptance. Joint
  weights maximize the sum of the two native scores with one shared vector.
  Each scan includes equal conformer weights. Joint results report the
  weighted SAXS score, weighted CS score, combined objective, and member weights.
  Version metadata moves to 2.2.3.


* Add post-search ensemble preference assessment with strict per-observable
  score targets, matched single-conformer complementarity, explicit shortfalls,
  and deterministic closest-miss ranking. Keep SAXS-only and joint SAXS/CS
  comparisons separate; do not change optimization acceptance or uncertainties.
* Support the fixed-amplitude, pointwise-correction-off SAXS control. Parse
  matched beamline q/r/s column headers without rewriting experimental files,
  and use round-trip numeric parsing for custom experimental CSV modules.

* Support optional, separately validated experimental covariance E in
  covariance score, optimize, and Gaussian diagnostic grids for SAXS and CS.
  Preserve declared marginal error bars, source hashes, observation order,
  legacy defaults, and exact historical comparators. Store E and K separately;
  reject or explicitly skip incompatible independent Student-t comparisons.
* Whiten Gaussian uncertainty sweeps with supplied E; retain Cholesky checks.
  Keep transformed residual coordinates separate from q-point plots and
  produce Unicode observation identifiers without pickle-dependent arrays.

* Add opt-in ``--residual-plots`` and ``--residual-label`` to ordinary and
  covariance score/optimize. Write final-ensemble q-sequence residuals,
  histograms, normal Q-Q and autocorrelation plots, discrepancy corrections,
  and full-precision NPZ arrays with verified experimental provenance.
* Keep optimization epochs separate and select best summaries using the
  actual search objective. Preserve uniform and saved-weight final states;
  retain the exact random selection made by ordinary score without another
  random draw. Verify plotted SAXS scores against reported scores.
* Distinguish experimental-only, total-error, after-correction and Gaussian
  covariance-whitened diagnostics. Preserve experimental q grids and numeric
  tokens; expose legacy gamma and numerical variance offsets without using
  them to silently renormalize the residuals. No noise model is automatically
  selected, no exchange plots are generated, and legacy defaults are unchanged.

* Evaluate Gaussian likelihoods directly in log space so calibrated small
  uncertainties do not underflow to a shared probability floor; representable
  legacy likelihoods remain algebraically unchanged
* Extend ``xeisd score --per-conformer`` and ``--per-conformer-pairs`` to
  accept condition-matched ``--modules saxs cs`` and the same fixed,
  LS-aligned, and pointwise-correction controls as ``xeisd optimize``
* Add sparse ``cs_rmse``, ``cs_score``, and additive ``total_score`` columns,
  deterministic top-total pair output, and a matched best-monad versus
  best-diad combined-likelihood synergy comparison; SAXS-only output remains
  unchanged
* Add opt-in ``--saxs-amplitude-mode ls-aligned`` optimization: merge each
  equal-weight or reweighted SAXS ensemble first, fit one uncertainty-weighted
  nonnegative global amplitude, and then apply the selected likelihood
* Add ``--saxs-pointwise-correction on|off`` for sequential LS-to-delta scoring
  or an experimental-error-only control; native fixed/on behavior remains the
  default and non-SAXS equations are unchanged
* Add full-precision LS scale/chi-squared result fields and an automatic hidden
  ``.saxs_synergy.log`` with an exact all-loaded-monad reference, matched score
  gains, likelihood ratios, identities, weights, and an effective-size guard
* Apply the same merge-before-fit amplitude treatment to every existing
  reweighting mode and retain unaligned merged profiles for incremental swaps
* Add ``--cs-ph`` and ``--cs-chain-mode`` to both ``score`` and ``optimize``;
  ``mean-equivalent`` averages predictions for repeated residue numbers in
  equivalent chains, while the default ``first`` mode preserves legacy output
* Fix live UCBShift nitrogen back-calculation to read ``N_UCBShift`` rather
  than ``CB_UCBShift`` and apply the same chain alignment to live and
  precomputed chemical-shift data
* Fix chemical-shift-only back-calculation initialization without changing
  the scoring equations or any non-CS module
* Fix Pepsi-SAXS hydration-shell contrast handling: CRYSOL ``--dro`` remains
  an absolute contrast in ``e/A^3`` and is no longer forwarded to Pepsi-SAXS,
  where ``--dro`` is interpreted as a percentage of bulk solvent
* Add Pepsi-specific ``--pepsi-dro-percent``, ``--pepsi-bulk-sld``,
  ``--pepsi-ncoeff``, and ``--pepsi-esmodel`` controls to ``score`` and
  ``optimize``; adaptive Pepsi expansion remains the default
* Add ``--saxs-qmax`` for absolute experimental q filtering before profile-grid
  generation and ``--saxs-dmax`` for a physical Dmax-based Shannon correction
* Preserve CRYSOL behavior and the legacy residue-count Shannon proxy when the
  new options are omitted; add command-construction, CLI, q-filter, and Dmax
  regression tests
* Add ``--reweight-simplex-sampled`` for deterministic, fixed-budget positive
  simplex searches at large ``fc``. Relative multipliers are converted to
  direct final weights around ``1/fc``; the uniform baseline is retained and
  legacy reweight modes are unchanged.

v2.2.2 (2026-04-24)
------------------------------------------------------------

* Add opt-in ``--reweight-rank-tally`` telemetry: compressed dense-rank
  counts for weight candidates plus epoch winner and weighted-core frequency
  tables; diagnostics preserve the exact scoring vectors and do not change
  optimization decisions
* Fix rejected-swap restoration so positional weights remain attached to the
  same conformer indices, and make one-conformer reweighting use only ``[1.0]``
* Fix explicit initial-index scoring, use overflow-safe log-space Metropolis
  acceptance, validate weighted SAXS vectors, and reset CLI seed work between
  repeated programmatic calls
* Harden ``xeisd analyze`` against mismatched or invalid weight rows and empty
  filtered results; fix whitespace SAXS parsing and custom-error state leakage
* Add ``--reweight-simplex`` for strictly positive discrete weight vectors
  that use the requested values directly and already sum to one; retain the
  equal-weight baseline and batch-score simplex candidates
* Replace the five rank-telemetry CSVs for future runs with a score-sorted,
  PDB-named ``reweight_summary.csv`` and hidden
  ``.reweight_diagnostics.log``; existing completed outputs are unchanged
* Add ``--per-conformer-pairs`` to ``xeisd score`` for exhaustive SAXS-only
  scoring of every unordered two-conformer TES pair; streams all rows to
  ``per_conformer_pairs.csv.gz`` and writes top-score, top-RMSE, and
  per-conformer comparison summaries
* Add ``--modules`` to ``xeisd score`` so users can restrict scoring to a
  chosen module such as ``saxs``
* Add ``--per-conformer`` to ``xeisd score`` for SAXS-only TES conformer
  scoring; writes one row per TES conformer to ``per_conformer_scores.csv``
* New per-conformer CSV columns include ``tes_index``, ``saxs_rmse``,
  ``saxs_score``, ``saxs_chi2``, and ``pdb_name`` when ``-pdbs`` is given
* Add top-hit extraction to ``xeisd score`` via ``--extract-top-score`` and
  ``--extract-top-rmse``; copies ranked TES PDBs into dedicated directories
  and writes matching manifest CSV files
* Preserve the existing ensemble-level JSON output from ``xeisd score``
  while adding the new per-conformer outputs
* Bump version to 2.2.2

v2.2.1 (2026-04-22)
------------------------------------------------------------

* Add new ``xeisd analyze`` subcommand for post-optimization conformer
  dominance analysis (X-EISDv2.2.1 addition by Kostantinos Vlasakakis)
* ``analyze`` cross-references ``indices.csv`` and ``results.csv`` to rank
  every TES conformer by its **total accumulated weight** across all epochs
* New ``--min-score FLOAT`` flag filters out epochs below a score threshold
  (uses ``saxs_rw_score`` when available, falls back to ``saxs_score``)
* Outputs ``conformer_dominance.csv`` with columns: ``tes_index``,
  ``appearance_count``, ``total_weight``, ``mean_weight``,
  ``dominant_count``, ``dominant_fraction``
* Optionally copies top-N dominant conformer PDB files to a ``top_N/``
  subfolder when ``-pdbs`` / ``--pdb-structures`` is provided
* New ``src/xeisd/libs/libanalyze.py`` pure-logic library
* Bump version to 2.2.1

v2.2.0 (2026-04-21)
------------------------------------------------------------

* Add ``--reweight`` flag to ``xeisd optimize`` for inter-swap conformer
  reweighting (X-EISDv2.2 addition by Kostantinos Vlasakakis)
* After each conformer exchange attempt, tests non-uniform per-conformer
  weights ``[0.33, 0.67]`` (``W_TESTS``) for every ensemble member and
  records the best-scoring weight vector found
* Reweighting is fully decoupled from swap acceptance: the swap decision
  always uses the flat uniform average; ``best_rw_state`` is output-only
* New output columns added to ``results.csv`` when ``--reweight`` is active:
  ``saxs_rw_rmse``, ``saxs_rw_score``, ``saxs_chi2``, ``saxs_neff``,
  and ``w_1`` ... ``w_N`` (one weight per final-confs conformer)
* New diagnostic metrics: reduced chi-squared (``saxs_chi2``) and effective
  ensemble size (``saxs_neff``) reported per epoch
* Add ``--sort-by`` argument to ``xeisd subset`` for flexible ranking of
  ``results.csv``; supports ``saxs_score`` (default) or ``saxs_rw_score``
  (and any other column present in ``results.csv``)
* Configure the ATSAS executable environment for the CRYSOL subprocess.
* Bump version to 2.2.0

v2.1.2 (2026-03-06)
------------------------------------------------------------

* Add tunable CRYSOL parameters to ``optimize`` and ``score``:
  ``--lm`` (spherical harmonics order), ``--ns`` (profile points),
  ``--smax`` (maximum scattering vector), ``--shell`` (solvent shell type),
  ``--dns`` (solvent density), ``--dro`` (contrast of hydration shell),
  ``--fb`` (Fibonacci grid order)
* Add Pepsi-SAXS as an alternative SAXS back-calculation backend via
  ``--saxs-backend pepsi`` (default remains ``crysol``)
* New ``pepsi_saxs_helper()`` function in SPyCi-PDB ``components/helpers.py``
* Update ``plot_saxs_overlay()`` styling: improved color scheme,
  higher conformer visibility, and legend entry for back-calculated profiles
* Fix missing ``exp_val`` import in ``cli_score.py`` that caused
  ``--plot`` to fail with ``NameError``
* Update README, usage docs, installation docs, and changelog

v2.1.1 (2026-03-05)
------------------------------------------------------------

* Add ``--plot`` flag to ``xeisd score`` for generating publication-quality
  SAXS overlay plots (PNG 300 dpi + PDF) showing experimental I(q), all
  back-calculated conformer profiles, and the average ensemble
* Add ``plot_saxs_overlay()`` helper function in ``components/helper.py``
* Bump version to 2.1.1

v2.1 (2026-03-04)
------------------------------------------------------------

* Add automatic SAXS q-grid interpolation in ``optimize`` and ``score`` for both precomputed and internally back-calculated SAXS data
* Add ``--saxs-scale-factor`` to ``optimize`` and ``score`` for post-interpolation SAXS intensity scaling
* Add optional SAXS qRg filtering via ``--rg`` and ``--saxs-qrg-max`` in ``optimize`` and ``score``
* Add ``subset -r/--results`` to select top ensembles from ``results.csv`` by ``saxs_score``
* Rename optimizer ``results.csv`` error headers from ``*_rmsd`` to ``*_rmse``
* Document the local ``X-EISDv2.1`` workflow updates and engineering walkthrough in the README
* Local workflow updates made by Kostantinos Vlasakakis, PhD Candidate

v0.2.4 (2025-06-10)
------------------------------------------------------------

v0.2.3 (2025-05-13)
------------------------------------------------------------

* Minor bugfix for parsing of data files for ``optimize`` module

v0.2.2 (2025-02-25)
------------------------------------------------------------

* Add option to treat PRE back-calculated data as intensity ratios

v0.2.1 (2025-02-25)
------------------------------------------------------------

* Overhaul of normal-loglike function for better error checking
* Switch score and RMSE calculations to ignore NaN values

v0.2.0 (2025-01-15)
------------------------------------------------------------

* Update syntax for NOE and PRE experimental values from ``value`` to ``dist_value``

v0.1.5 (2024-11-19)
------------------------------------------------------------

* Update default chemical shift back-calculator errors to the ones referred to in 10.1039/C9SC06561J

v0.1.4 (2023-08-03)
------------------------------------------------------------

* Restore CLI capabilities and linting

v0.1.3 (2023-08-03)
------------------------------------------------------------

* Fix bug associated with optimize

v0.1.2 (2023-07-10)
------------------------------------------------------------

* Fix bug associated with old numpy version

v0.1.1 (2023-04-12)
------------------------------------------------------------

* Fix scoring and optimization in Rh module

v0.1.0 (2023-01-27)
------------------------------------------------------------

* Subsetting subclient to create optimized ensembles from indices results

v0.0.10 (2023-01-27)
------------------------------------------------------------

* Optimization subclient functionalities

v0.0.9 (2022-10-04)
------------------------------------------------------------

* CS scoring functions clean and test
* Integrate CS BC by SPyCi-PDB (UCBShift) if needed

v0.0.8 (2022-09-30)
------------------------------------------------------------

* SAXS scoring functions clean and test
* Integrate SAXS BC by SPyCi-PDB if needed

v0.0.7 (2022-09-28)
------------------------------------------------------------

* JC and smFRET scoring functions
* Integrate JC and smFRET BC by SPyCi-PDB if needed

v0.0.6 (2022-09-26)
------------------------------------------------------------

* Fix tests

v0.0.5 (2022-09-26)
------------------------------------------------------------

* Update requirements.txt for tests
* Lint and passing general tests

v0.0.4 (2022-09-23)
------------------------------------------------------------

* Score module (#4)
* Main logic for scoring functions in core/components directory
* Installation of IDPConformerGenerator on top of X-EISDv2
* Update README
* Installation of SPyCi-PDB on top of X-EISDv2
* ASCII art

v0.0.3 (2022-08-30)
------------------------------------------------------------

* Installation instructions (#3)

v0.0.2 (2022-08-30)
------------------------------------------------------------

* Core CLI and libraries (#2)
* Rename docs for README and setup.py

v0.0.1 (2022-08-29)
------------------------------------------------------------

* Housekeeping items (#1)
* Building based on python-project-skeleton
* Renaming and changing tests structures
