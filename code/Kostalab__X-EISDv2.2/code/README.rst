X-EISDv2.2
==========

X-EISD (Extended Experimental Inferential Structure Determination) scores
candidate protein ensembles against solution experiments. For flexible proteins
and intrinsically disordered regions, measurements often reflect a population
of conformations. X-EISD searches a supplied conformer library for subsets
whose ensemble-averaged predictions agree with those measurements, accounting
for experimental and back-calculation uncertainty.

Versions
--------

* **EISD (2016)** introduced probabilistic ensemble selection from experimental
  observables.
* **X-EISD (2020)** extended the method to a broader range of measurements,
  including SAXS and smFRET. The
  `upstream X-EISDv2 implementation <https://github.com/THGLab/X-EISDv2>`__
  provides the modular command-line implementation on which this fork builds.
* **X-EISDv2.2** adds CRYSOL and Pepsi-SAXS workflows with explicit intensity
  scaling and optional shape-only fits, shared SAXS/chemical-shift reweighting,
  residual and covariance diagnostics, exhaustive one- and two-conformer
  scoring, and configurable comparisons across ensemble sizes. See the
  `changelog <CHANGELOG.rst>`__ for details.

Install and run an example
--------------------------

From this checkout, with Python 3.10 and a C++ compiler::

    python3.10 -m venv .venv
    source .venv/bin/activate
    python -m pip install --upgrade pip
    python -m pip install .
    xeisd --version
    xeisd score -pdbs examples/toy/pool -df examples/toy/data -o toy_score.json
    xeisd workflow examples/toy/study.json --output toy_results

The example uses synthetic SAXS and chemical shifts with precomputed
predictions, so it runs without third-party calculator executables. Inspect
``toy_results/joint/ensemble_sizes.csv``, ``winning_members.csv`` and
``total_score_vs_ensemble_size.png`` in that branch's output directory.
Installation options and external programs are covered in
`the installation guide <docs/installation.rst>`__.

From conformers to an ensemble
------------------------------

::

    FASTA + torsion library [+ folded template]       Measured observables + errors
                      |                                            |
       IDPConformerGenerator build or LDRS                         |
                      |                                            |
    Candidate PDBs --> Back-calculated observables ----------------+
                                                                   |
                            Score single conformers and search larger ensembles
                                                                   |
                                Scores, members, weights and fit diagnostics

Supply a PDB library or configure IDPConformerGenerator in
`examples/study.json <examples/study.json>`__. Give each experimental
condition its own input directory, retain its uncertainties, and supply
precomputed predictions or select a supported calculator. Run
``xeisd workflow study.json`` to score every single conformer and run
``xeisd optimize`` at the selected larger sizes. Ensemble sizes, epochs and
exchanges per epoch are editable. Interpret the gains over the best single
conformer under the same data and score settings. The
`workflow guide <docs/workflow.rst>`__ explains setup, the optional
CSSS-guided LDRS integration, and how to interpret the outputs.

Inputs and scoring
------------------

Use ``exp_*.<observable>`` for experiments and ``bc_*.<observable>`` for
precomputed predictions. Native observables include SAXS, chemical shifts,
J couplings, NOEs, PREs, RDCs, hydrodynamic radius, and smFRET. For example,
experimental SAXS CSV uses ``index,value,error`` and q in Å⁻¹. Chemical
shifts use ``index,resnum,atomname,value,error`` with shifts and uncertainties
in ppm. Keep calculated intensities and modeled errors in units compatible
with the experiment. The `input guide <docs/usage.rst>`__ covers the
format details, profile ordering, and live back-calculators. CRYSOL or
Pepsi-SAXS predicts SAXS, UCBShift predicts chemical shifts, and SPyCi-PDB
provides several other live calculators.

X-EISD adds the log scores of the selected experimental modules. For SAXS and
chemical shifts, the predicted observable is a population-weighted average.
Native scoring fits the discrepancy between each measurement and its
prediction with a Gaussian penalty for that discrepancy and a Gaussian
measurement term. The optional covariance scorer uses the sum of experimental
and forward-model covariance matrices. See
`scoring and interpretation <docs/methods.rst>`__ for the equations, amplitude
and units, conformer exchanges, and limits of inference.

Testing and citation
--------------------

Run ``python -m pip install pytest`` and ``python -m pytest tests`` from the
checkout. The `validation guide <docs/validation.rst>`__ explains what these
checks establish and how to reproduce the quick start.

Kosta Vlasakakis developed the v2.2 extensions. The upstream implementation
credits Zi Hao Liu. Cite `Lincoff et al. (2020) <https://doi.org/10.1038/s42004-020-0323-0>`__
for X-EISD and `Brookes and Head-Gordon (2016) <https://doi.org/10.1021/jacs.6b00351>`__
for EISD. See `authors <docs/AUTHORS.rst>`__ and
`CITATION.cff <CITATION.cff>`__ for the full attribution.
The `Regents of the University of California license <LICENSE>`__ governs
copying, modification and redistribution for educational, research and
not-for-profit purposes.
