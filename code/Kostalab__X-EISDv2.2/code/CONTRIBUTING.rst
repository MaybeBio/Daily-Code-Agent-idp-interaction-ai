Contributing
============

.. start-here

Get a working checkout
----------------------

First follow the installation and synthetic workflow in the
`README <README.rst>`__. X-EISDv2.2 is developed at
`Kostalab/X-EISDv2.2 <https://github.com/Kostalab/X-EISDv2.2>`__.
The original THGLab project is credited in the authorship documentation;
it is a separate upstream project.

To propose changes to this version, fork Kostalab/X-EISDv2.2 on GitHub.
Clone your own fork (substitute your GitHub username), then record the
Kostalab repository as the source of upstream updates::

    git clone https://github.com/YOUR-USERNAME/X-EISDv2.2.git
    cd X-EISDv2.2
    git remote add upstream https://github.com/Kostalab/X-EISDv2.2.git
    git switch -c my-change

If you already have a clone and write access, you can create a feature
branch directly instead. Keep changes to your scientific study inputs
separate from changes to the software source.

Install for development
-----------------------

Create and activate an environment as in the installation guide.
From the root of your fork, with the selected Python and compiler::

    python3 -m venv .venv
    source .venv/bin/activate
    python -m pip install --upgrade pip
    python -m pip install "setuptools>=70,<80" wheel "pybind11>=2.13.6,<3"
    python -m pip install --no-build-isolation -e .
    python -m pip install pytest
    python -m pip check
    xeisd --version

An editable install means changes to Python files under ``src/xeisd/``
take effect in this environment without reinstalling. Use ``git status``
to review changes; do not commit virtual environments or private study
data. If you only want to change experimental inputs or search settings,
you do not need an editable install or a fork: copy the study example to
your own project directory and change its JSON configuration and inputs.

Validate changes
----------------

From the checkout::

    export MPLBACKEND=Agg
    python -m pytest tests
    xeisd workflow examples/toy/study.json --output toy_development_results
    test -f toy_development_results/COMPLETE

Choose a new output directory on repeat runs. Add tests covering any
changed behavior, including score/weight consistency when editing the
scientific methods. For documentation changes, build Sphinx::

    python -m pip install -r devtools/docs_requirements.txt
    python -m sphinx -W -b html docs docs/_build/html

GitHub Actions checks the test suite and examples on clean Linux runners;
see ``.github/workflows/tests.yml`` for the commands and Python versions.

Submit changes
--------------

Review and commit only the intended files. Describe changes in
``CHANGELOG.rst`` and retain credit for the original authors and other
contributors.

::

    git status
    git diff
    git add path/to/changed_file
    git commit -m "Describe the change"
    git push -u origin my-change

Open a pull request against the main branch of Kostalab/X-EISDv2.2, explain
the reason for the change and report the tests you ran. To synchronize a
feature branch with recent upstream changes, use ``git fetch upstream``,
then ``git merge upstream/main`` from your feature branch and resolve any
conflicts before rerunning tests. The Regents license governs use,
modification and redistribution.
