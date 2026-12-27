Optional CSSS-guided LDRS
=========================

The standard X-EISD install uses the public IDPConformerGenerator release
pinned in its package metadata. This directory provides the optional LDRS
CSSS extension for its original upstream base,
``0757fad0e172b387b9d4430566c500e6eebd62b1`` (IDPConformerGenerator 0.7.20).
The patch extends ``ldrs`` and reuses IDPConformerGenerator's fragment sampler.

Clone the upstream repository into a separate directory and apply the patch::

    git clone https://github.com/julie-forman-kay-lab/IDPConformerGenerator
    cd IDPConformerGenerator
    git checkout --detach 0757fad0e172b387b9d4430566c500e6eebd62b1
    git apply --check /path/to/X-EISDv2.2/integrations/idpconfgen-ldrs-csss.patch
    git apply /path/to/X-EISDv2.2/integrations/idpconfgen-ldrs-csss.patch

Install the patched copy using the IDPConformerGenerator requirements in a
separate Python environment, with a C++ compiler available. For example,
activate a Python 3.10 environment and run::

    python -m pip install -r requirements.txt
    python -m pip install .
    idpconfgen ldrs --help

Use the absolute path to that environment's ``idpconfgen`` executable as
``generator.executable`` in the study config. Add
``"csss": "inputs/secondary_structure.json"`` to ``generator`` and
``"--dloop-off"`` to its argument list.

Supply the CSSS probabilities on one-based **full FASTA positions** and
include each modeled disordered position. A flat dictionary applies to
identical chains. For different chain sequences, key the position dictionaries
by the FASTA chain identifiers. Select classes available in the torsion
database. The patch validates alignment and fragment coverage before modeling.
Folded anchors remain unrestricted.

Run the integration tests with the patched environment after installing
``pytest``::

    python -m pytest /path/to/X-EISDv2.2/integrations/test_cli_ldrs_csss.py

The conformer-generation and local disordered-region sampling methods are the
work of the original IDPConformerGenerator and LDRS authors; cite their
`2022 IDPConformerGenerator paper <https://doi.org/10.1021/acs.jpca.2c03726>`__
and `2023 LDRS paper <https://doi.org/10.1093/bioinformatics/btad739>`__ when
using this integration. See `full attribution <../docs/AUTHORS.rst>`__.

The optional patch modifies upstream IDPConformerGenerator code under its
Apache 2.0 terms. See `the upstream license copy <LICENSE-IDPConformerGenerator>`__.
