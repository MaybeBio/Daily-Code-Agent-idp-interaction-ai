X-EISDv2.2
==========

A research extension of `THGLab/X-EISDv2 <https://github.com/THGLab/X-EISDv2>`__,
originally authored by Zi Hao (Nemo) Liu, with v2.2 extensions developed and
maintained by Kostantinos (Kosta) Vlasakakis at Old Dominion University.
The underlying EISD and X-EISD methods remain the work of their original
published authors. See `full authorship and acknowledgments <docs/AUTHORS.rst>`__.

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

Start on a Linux machine with Git, Python 3.10 or 3.12 (including the
system Python on Ubuntu 24.04), a C++ compiler, and network access to the
Python package index and public GitHub dependencies. On Ubuntu 24.04, if you
have administrator access, install the prerequisites with
``sudo apt install git build-essential python3 python3-venv python3-dev``.
For Python 3.10, use an existing installation or the Conda option in the
installation guide. Check your interpreter before creating the environment.

From a terminal::

    git clone https://github.com/Kostalab/X-EISDv2.2.git
    cd X-EISDv2.2
    python3 --version
    python3 -m venv .venv
    source .venv/bin/activate
    python -m pip install --upgrade pip
    python -m pip install "setuptools>=70,<80" wheel "pybind11>=2.13.6,<3"
    python -m pip install --no-build-isolation .
    python -m pip check
    xeisd --version
    export MPLBACKEND=Agg
    xeisd score -pdbs examples/toy/pool -df examples/toy/data -o toy_score.json
    xeisd workflow examples/toy/study.json --output toy_results

The build-tool step avoids the older pybind11 build pin in the upstream
IDPConformerGenerator revision when using a recent C++ compiler.
The example uses synthetic SAXS and chemical shifts with precomputed
predictions, so it runs without third-party calculator executables.
The first score command evaluates all three structures together. The workflow
then scores each conformer separately and searches two-member ensembles.
A successful workflow creates ``toy_results/COMPLETE``. In
``toy_results/joint/``, inspect ``ensemble_sizes.csv``, ``winning_members.csv``
and ``total_score_vs_ensemble_size.png``. The two-member winner should be
model1 + model2, with positive complementarity relative to the best single
conformer. Use a new output directory when rerunning.

Continue with the `hands-on tutorial <examples/toy/README.rst>`__ to copy the
example outside the repository, run SAXS alone, and substitute your own
inputs. To modify the software itself, follow
`the contributor guide <CONTRIBUTING.rst>`__.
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

Cite this version for the v2.2 software extensions, credit Zi Hao Liu and the
upstream X-EISDv2 contributors for the inherited implementation, and cite `Lincoff et al. (2020) <https://doi.org/10.1038/s42004-020-0323-0>`__
for X-EISD and `Brookes and Head-Gordon (2016) <https://doi.org/10.1021/jacs.6b00351>`__
for EISD. When using IDPConformerGenerator, LDRS, SPyCi-PDB, CRYSOL,
Pepsi-SAXS, UCBShift or other calculators, cite the corresponding publications
listed in `authors and attribution <docs/AUTHORS.rst>`__. See
`CITATION.cff <CITATION.cff>`__ for machine-readable citation metadata.
The upstream July 2026 initial-index fix is documented in
`PR #22 <https://github.com/THGLab/X-EISDv2/pull/22>`__.
The `Regents of the University of California license <LICENSE>`__ governs
copying, modification and redistribution for educational, research and
not-for-profit purposes.
