"""
Unit and regression test for the soursop package.
"""

# Import package, test suite, and other packages as needed
import hashlib
import os
import sys
from typing import Optional

import numpy as np
import pytest

import soursop


def test_soursop_imported():
    """Sample test, will always pass so long as import statement worked"""
    assert "soursop" in sys.modules


def _find_git_checkout_root(start_directory: str) -> Optional[str]:
    """Walk up from a directory to the root of the git checkout it is in.

    Parameters
    ----------
    start_directory : str
        Absolute path of the directory to start from.

    Returns
    -------
    str or None
        The first directory, going upwards, that holds a ``.git`` entry (a
        directory in a normal clone, a file in a worktree), or None if the
        filesystem root is reached without finding one.
    """
    directory = start_directory
    while True:
        if os.path.exists(os.path.join(directory, ".git")):
            return directory
        parent_directory = os.path.dirname(directory)
        if parent_directory == directory:
            return None
        directory = parent_directory


def test_repo_root_is_the_checkout_root():
    """``soursop._REPO_ROOT`` must be the directory that holds pyproject.toml.

    On Read the Docs the package is imported straight from a fresh clone and
    works its version out by running versioningit on ``_REPO_ROOT``. When the
    package moved into ``src/`` (2.0.8) that path was left pointing one level
    too low, at ``src/``, so the import failed there and every autodoc
    directive on the documentation site came out empty.
    """
    package_directory = os.path.dirname(os.path.abspath(soursop.__file__))
    checkout_root = _find_git_checkout_root(package_directory)
    if checkout_root is None:
        pytest.skip("soursop is not being run from a git checkout")

    assert soursop._REPO_ROOT == checkout_root
    assert os.path.isfile(os.path.join(soursop._REPO_ROOT, "pyproject.toml"))


def test_validate_tests(GS6_CO, NTL9_CO):
    """
    key function that ensures we can read in the input trajectories and they _exactly_ match what
    we expect them to be - if this fails no reason to expect anything else to work. This is basically
    a validation/verification step for the test suite. This basically provides a high-resolution way to
    ensure we know what data is being fed into the tests, and avoids the need to manually populated
    this data from within the test-file (i.e. we're effectively storing the test data in a binary,
    reading it in, and validating)

    """

    # hash the raw coordinate bytes: str(xyz) is numpy's abbreviated repr
    # ("..." in the middle) so it only covered the edge elements
    assert GS6_CO.traj.xyz.dtype == np.float32
    assert (
        hashlib.sha1(GS6_CO.traj.xyz.tobytes()).hexdigest()
        == "e61f53437321e9a91cf10ed60e0abcc378188c2d"
    )
    assert NTL9_CO.traj.xyz.dtype == np.float32
    assert (
        hashlib.sha1(NTL9_CO.traj.xyz.tobytes()).hexdigest()
        == "a4b40d7ed6ecfd2243d728a71c026f04463765ab"
    )


def test_read_in_trajectory(GS6_CO, NTL9_CO):
    """
    This function tests whether we can access the underlying `mdtraj` trajectory, and that it has been properly loaded
    by checking the values of the attributes.
    """
    assert GS6_CO.traj.n_frames == 5
    assert GS6_CO.traj.n_atoms == 66
    assert GS6_CO.traj.n_residues == 8

    assert NTL9_CO.traj.n_frames == 10
    assert NTL9_CO.traj.n_atoms == 908
    assert NTL9_CO.traj.n_residues == 56
