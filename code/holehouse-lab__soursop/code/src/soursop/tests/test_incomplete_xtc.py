"""
Reading an XTC file whose final frame was only partly written.

A trajectory that is still being written (or whose run stopped mid-write)
ends part-way through a frame, which makes ``mdtraj.load`` fail outright.
``SSTrajectory`` reads the complete frames instead, drops the incomplete final
frame and warns. Damage anywhere else in the file still raises.

The truncated files are built from the bundled GS6 trajectory in pytest's
temporary directory.
"""

import os
import warnings

import mdtraj as md
import numpy as np
import pytest

import soursop
from soursop.ssexceptions import SoursopWarning
from soursop.sstrajectory import SSTrajectory

test_data_dir = soursop.get_data("test_data")
GS6_XTC = os.path.join(test_data_dir, "gs6_AA.xtc")
GS6_PDB = os.path.join(test_data_dir, "gs6_AA.pdb")


def _frame_offsets(xtc):
    with md.formats.XTCTrajectoryFile(xtc) as f:
        return [int(o) for o in f.offsets]


@pytest.fixture
def truncated_xtc(tmp_path):
    """GS6 with its final frame cut off half-way (header intact)."""
    raw = open(GS6_XTC, "rb").read()
    last = _frame_offsets(GS6_XTC)[-1]
    path = tmp_path / "unfinished.xtc"
    path.write_bytes(raw[: last + (len(raw) - last) // 2])
    return str(path)


def test_md_load_fails_on_the_truncated_file(truncated_xtc):
    # the premise: mdtraj on its own cannot read any of the file
    with pytest.raises(RuntimeError):
        md.load(truncated_xtc, top=GS6_PDB)


def test_complete_frames_are_read_and_final_frame_dropped(truncated_xtc):
    full = md.load(GS6_XTC, top=GS6_PDB)
    with pytest.warns(SoursopWarning, match="final frame is incomplete"):
        T = SSTrajectory(truncated_xtc, GS6_PDB)
    assert T.n_frames == full.n_frames - 1
    np.testing.assert_array_equal(T.traj.xyz, full.xyz[:-1])
    np.testing.assert_array_equal(T.traj.time, full.time[:-1])
    np.testing.assert_allclose(T.traj.unitcell_vectors, full.unitcell_vectors[:-1])
    # analyses run as normal on the recovered frames
    np.testing.assert_allclose(
        T.proteinTrajectoryList[0].get_radius_of_gyration(),
        SSTrajectory(GS6_XTC, GS6_PDB)
        .proteinTrajectoryList[0]
        .get_radius_of_gyration()[:-1],
    )


def test_list_of_files_is_handled(truncated_xtc):
    # sssampling passes trajectories to SSTrajectory as a list of paths
    with pytest.warns(SoursopWarning, match="final frame is incomplete"):
        T = SSTrajectory([truncated_xtc], GS6_PDB)
    assert T.n_frames == md.load(GS6_XTC, top=GS6_PDB).n_frames - 1


def test_damage_before_the_final_frame_still_raises(tmp_path):
    raw = open(GS6_XTC, "rb").read()
    offsets = _frame_offsets(GS6_XTC)
    # frame 1 cut in half, every other frame intact
    half = (offsets[2] - offsets[1]) // 2
    path = tmp_path / "corrupt.xtc"
    path.write_bytes(raw[: offsets[1] + half] + raw[offsets[2] :])
    with pytest.raises(RuntimeError):
        SSTrajectory(str(path), GS6_PDB)


def test_complete_file_loads_without_a_warning():
    with warnings.catch_warnings():
        warnings.simplefilter("error", SoursopWarning)
        T = SSTrajectory(GS6_XTC, GS6_PDB)
    assert T.n_frames == md.load(GS6_XTC, top=GS6_PDB).n_frames


# --------------------------------------------------------------------------
# 2.0.8: the file can end anywhere inside the final frame, and small
# (uncompressed) systems are handled
# --------------------------------------------------------------------------

# mdtraj reads a file with fewer than this many stray bytes after its last
# complete frame without complaint (it treats them as the end of the file)
N_TRAILING_BYTES_MDTRAJ_IGNORES = 4

GAG_XTC = os.path.join(test_data_dir, "GXG_mpipi", "GAG", "__traj.xtc")
GAG_PDB = os.path.join(test_data_dir, "GXG_mpipi", "GAG", "__START.pdb")


def _assert_recovers_all_but_final_frame(tmp_path, xtc, pdb, final_frame_start):
    """Cut ``xtc`` at every byte of its final frame and check the recovery.

    Every cut that leaves an unreadable piece of the final frame must give
    back exactly the frames before it, with the incomplete-frame warning.
    """
    raw = open(xtc, "rb").read()
    full = md.load(xtc, top=pdb)
    path = str(tmp_path / "cut.xtc")

    first_cut = final_frame_start + N_TRAILING_BYTES_MDTRAJ_IGNORES
    for cut in range(first_cut, len(raw)):
        with open(path, "wb") as fh:
            fh.write(raw[:cut])
        with pytest.warns(SoursopWarning, match="final frame is incomplete"):
            T = SSTrajectory(path, pdb)
        kept = cut - final_frame_start
        assert T.n_frames == full.n_frames - 1, f"{kept} bytes of the final frame"
        np.testing.assert_array_equal(T.traj.xyz, full.xyz[:-1])
        np.testing.assert_array_equal(T.traj.time, full.time[:-1])


def test_final_frame_cut_anywhere_is_recovered(tmp_path):
    # Prior to 2.0.8 a file that ended inside the final frame's 92-byte
    # header (rather than inside its coordinates) still raised: mdtraj does
    # not index a frame with an incomplete header, so the last *complete*
    # frame was mistaken for the incomplete one, found to be readable, and
    # the original error re-raised.
    final_frame_start = _frame_offsets(GS6_XTC)[-1]
    _assert_recovers_all_but_final_frame(tmp_path, GS6_XTC, GS6_PDB, final_frame_start)


def test_final_frame_cut_in_header_reports_the_right_frame_count(tmp_path):
    raw = open(GS6_XTC, "rb").read()
    n_frames = md.load(GS6_XTC, top=GS6_PDB).n_frames
    path = tmp_path / "header_cut.xtc"
    # 40 bytes into the final frame: part-way through its box vectors
    path.write_bytes(raw[: _frame_offsets(GS6_XTC)[-1] + 40])
    with pytest.warns(SoursopWarning, match=f"the {n_frames - 1} complete frames"):
        SSTrajectory(str(path), GS6_PDB)


def test_small_uncompressed_system_is_recovered(tmp_path):
    # XTC files of nine atoms or fewer are stored uncompressed and mdtraj's
    # frame index asserts the file is a whole number of frames, so prior to
    # 2.0.8 an incomplete file of e.g. a three-bead peptide raised an
    # AssertionError from inside mdtraj.
    full = md.load(GAG_XTC, top=GAG_PDB)
    assert full.n_atoms <= 9
    frame_bytes = os.path.getsize(GAG_XTC) // full.n_frames
    final_frame_start = os.path.getsize(GAG_XTC) - frame_bytes
    _assert_recovers_all_but_final_frame(tmp_path, GAG_XTC, GAG_PDB, final_frame_start)


def test_single_complete_frame_then_partial_header(tmp_path):
    raw = open(GS6_XTC, "rb").read()
    offsets = _frame_offsets(GS6_XTC)
    path = tmp_path / "one_frame.xtc"
    path.write_bytes(raw[: offsets[1] + 20])
    with pytest.warns(SoursopWarning, match="final frame is incomplete"):
        T = SSTrajectory(str(path), GS6_PDB)
    assert T.n_frames == 1


def test_only_an_incomplete_frame_still_raises(tmp_path):
    # no complete frame at all: nothing to recover
    raw = open(GS6_XTC, "rb").read()
    offsets = _frame_offsets(GS6_XTC)
    path = tmp_path / "no_frames.xtc"
    path.write_bytes(raw[: offsets[1] // 2])
    with pytest.raises(RuntimeError):
        SSTrajectory(str(path), GS6_PDB)


# --------------------------------------------------------------------------
# 2.0.9: trajectories with no periodic box
# --------------------------------------------------------------------------


def _write_without_a_box(source_xtc, source_pdb, path):
    """Write a copy of a trajectory with its box vectors removed.

    An XTC file has no way to say "no box", so mdtraj writes an all-zero
    box, and reads one back as no box at all (``unitcell_vectors`` is
    ``None``). This is what a trajectory from a non-periodic simulation
    (a droplet boundary, say) looks like.
    """
    traj = md.load(source_xtc, top=source_pdb)
    traj.unitcell_vectors = None
    traj.save_xtc(str(path))


def test_no_box_final_frame_cut_anywhere_is_recovered(tmp_path):
    # Prior to 2.0.9 a trajectory with no box whose file ended inside the
    # final frame's header raised "ValueError: zero-dimensional arrays
    # cannot be concatenated": mdtraj hands back None rather than an array
    # for the box of such a file, and the boxes of the two reads that case
    # needs were passed straight to np.concatenate.
    no_box_xtc = str(tmp_path / "no_box.xtc")
    _write_without_a_box(GS6_XTC, GS6_PDB, no_box_xtc)
    assert md.load(no_box_xtc, top=GS6_PDB).unitcell_vectors is None

    final_frame_start = _frame_offsets(no_box_xtc)[-1]
    _assert_recovers_all_but_final_frame(
        tmp_path, no_box_xtc, GS6_PDB, final_frame_start
    )


def test_no_box_trajectory_is_recovered_without_a_box(tmp_path):
    no_box_xtc = str(tmp_path / "no_box.xtc")
    _write_without_a_box(GS6_XTC, GS6_PDB, no_box_xtc)
    raw = open(no_box_xtc, "rb").read()
    path = tmp_path / "header_cut.xtc"
    # 20 bytes into the final frame: part-way through its header
    path.write_bytes(raw[: _frame_offsets(no_box_xtc)[-1] + 20])
    with pytest.warns(SoursopWarning, match="final frame is incomplete"):
        T = SSTrajectory(str(path), GS6_PDB)
    assert T.traj.unitcell_vectors is None


def test_box_on_only_some_frames_matches_a_single_read(tmp_path):
    # the frames either side of the join can disagree on whether there is a
    # box. A complete file like that loads with zeros for the frames
    # without one, so the recovered frames must look the same
    traj = md.load(GS6_XTC, top=GS6_PDB)
    box = np.array(traj.unitcell_vectors)
    assert np.abs(box).sum(axis=(1, 2)).min() > 0
    # the last complete frame (the second read of the header-cut case) has
    # no box; every frame before it keeps its own
    box[-2] = 0.0
    traj.unitcell_vectors = box
    mixed_xtc = str(tmp_path / "mixed_box.xtc")
    traj.save_xtc(mixed_xtc)
    expected = md.load(mixed_xtc, top=GS6_PDB)

    raw = open(mixed_xtc, "rb").read()
    path = tmp_path / "header_cut.xtc"
    path.write_bytes(raw[: _frame_offsets(mixed_xtc)[-1] + 20])
    with pytest.warns(SoursopWarning, match="final frame is incomplete"):
        T = SSTrajectory(str(path), GS6_PDB)
    assert T.n_frames == expected.n_frames - 1
    # mdtraj stores a box as lengths and angles, so the all-zero box reads
    # back with NaNs in it on both sides (assert_allclose treats NaNs as
    # equal)
    np.testing.assert_allclose(T.traj.unitcell_vectors, expected.unitcell_vectors[:-1])
    assert np.all(np.isfinite(T.traj.unitcell_vectors[:-1]))
    assert not np.all(np.isfinite(T.traj.unitcell_vectors[-1]))
