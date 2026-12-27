Hands-on SAXS and chemical-shift tutorial
=========================================

This fixture contains three invented three-residue Cα traces and synthetic
predictions and observations. The supplied predictions exercise CSV and JSON
input, ensemble averaging, search, and result reporting. Coordinates are
only identity and geometry placeholders. The predictions were defined
numerically and were not calculated from these traces.

1. Run the bundled joint SAXS and chemical-shift example
--------------------------------------------------------

Follow the `installation guide <../../docs/installation.rst>`__ first.
From the repository root, with the environment active::

    export MPLBACKEND=Agg
    xeisd score -pdbs examples/toy/pool -df examples/toy/data -o toy_score.json
    xeisd workflow examples/toy/study.json --output toy_results
    test -f toy_results/COMPLETE
    cat toy_results/joint/ensemble_sizes.csv
    cat toy_results/joint/winning_members.csv

The first command scores all three models as one ensemble. The workflow
separately scores every single conformer and searches for two-member
ensembles. The equally weighted model1 + model2 pair reproduces the synthetic
target. It should beat the best single conformer under the same settings:
the first row of the ensemble-size summary has zero complementarity and the
second has positive complementarity. Inspect the winning PDB names and
weights, and open ``toy_results/joint/total_score_vs_ensemble_size.png``.
Re-run with a new output directory to retain both results.

2. Copy and adapt the workflow to SAXS only
-------------------------------------------

Keep your studies outside the source checkout. With the same environment
still active, from the repository root (choose an unused directory name)::

    cp -R examples/toy "$HOME/xeisd-practice"
    cd "$HOME/xeisd-practice"
    mkdir data_saxs
    cp data/*.saxs data_saxs/
    xeisd workflow study_saxs_only.json
    test -f saxs_results/COMPLETE
    cat saxs_results/saxs/ensemble_sizes.csv
    cat saxs_results/saxs/winning_members.csv

This second configuration reuses the same PDB pool and SAXS profiles but
omits the chemical shifts. The output is a new SAXS-only study in
``saxs_results/``. The expected two-member winner is again model1 + model2.
Do not directly compare the raw joint and SAXS-only totals: their
observables and likelihood terms differ.

Open ``study_saxs_only.json`` in a text editor. Its settings control:

* ``protein``: the study label.
* ``pool``: directory containing candidate PDBs.
* ``expected_pool_count``: optional check of the number of PDBs.
* ``ensemble_sizes``: include 1 for the exhaustive single-conformer
  baseline; larger searched sizes must be smaller than the candidate pool.
* ``search``: epochs (independent trials), exchange attempts per epoch,
  number of CPU cores, and random seed. Use small budgets while checking inputs.
* ``branches``: input data directories, chosen SAXS backend and optional
  scoring/search options.

Paths in the JSON are relative to the JSON file, not your shell's current
directory. Its ``output`` must not already exist. To retain past runs,
override it with ``xeisd workflow study_saxs_only.json --output saxs_run2``.

3. Substitute your own study inputs
-----------------------------------

Copy the template into a separate directory, then replace the three toy
PDBs with your own candidate structures. Update the count and ensemble
sizes. Place your experimental SAXS CSV (``index,value,error``, q in
inverse ångströms) in the data directory as ``exp_*.saxs``. For precomputed
predictions, supply ``bc_*.saxs`` in the same JSON format as the toy
file, with the q-grid and a profile for every PDB basename. Keep the
original measurement uncertainties and compatible intensity units.
For chemical shifts, add matching ``exp_*.cs`` and ``bc_*.cs`` files to a
separate joint data directory. To generate predictions live, install the
external calculator and select the appropriate backend (see the
`installation guide <../../docs/installation.rst>`__).

For real runs, start with a small pool and small search budgets to check
input formats and model identities. Scale up only after inspecting the
results. See the `workflow guide <../../docs/workflow.rst>`__ for generating
PDBs with IDPConformerGenerator/LDRS, comparing SAXS backends, amplitude
treatment, and interpreting ensemble scores. See the
`usage guide <../../docs/usage.rst>`__ for individual CLI options.

4. Record the run
-----------------

Record the repository commit from the source checkout with
``git rev-parse HEAD``, the Python version with ``python --version``, and
the installed package versions with ``python -m pip freeze``. The output
includes the used ``study.json``, ``pool.csv``, ``commands.jsonl``, input
provenance, per-size results, winning conformer identities/weights, and
plots. Record external software versions separately if you use them.
The synthetic data are for software verification, not validation of a
real protein structure or the original cl-Par-4 study.
