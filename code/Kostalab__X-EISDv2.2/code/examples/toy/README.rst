Synthetic SAXS and chemical-shift example
========================================

This fixture contains three invented three-residue Cα traces and synthetic
predictions and observations. The supplied predictions exercise CSV and JSON
input, ensemble averaging, search, and result reporting. Coordinates are
only identity and geometry placeholders. The predictions were defined
numerically and were not calculated from these traces.

From the repository root after installation::

    xeisd score -pdbs examples/toy/pool -df examples/toy/data -o toy_score.json
    xeisd workflow examples/toy/study.json --output toy_results

The equally weighted model1 + model2 pair reproduces the synthetic target.
It should beat the best single conformer under the same settings. Re-run
with a new output directory to keep the first result available for comparison.

These files were created for this repository and are distributed with it.
