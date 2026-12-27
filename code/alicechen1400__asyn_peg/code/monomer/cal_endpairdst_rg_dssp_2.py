import argparse
import sys

import numpy as np
import MDAnalysis as mda
from MDAnalysis import transformations as trans
from MDAnalysis.analysis.dssp import DSSP
from MDAnalysis.lib.distances import distance_array

DEFAULT_OUT = "dssp_endpair_rg.dat"

# Atom names DSSP needs for the backbone (the oxygen names match the ones
# MDAnalysis' DSSP accepts, e.g. CHARMM C-terminal OT1).
_BACKBONE_O = ("O", "O1", "OT1")


def _warn(msg):
    """Write a warning to stderr only, so it never pollutes stdout / pipes."""
    print(f"[WARNING] {msg}", file=sys.stderr)


def _protein_selection(resid_range=None):
    """Selection string for the protein, optionally limited to a resid range."""
    if resid_range is None:
        return "protein"
    return f"protein and resid {resid_range}"


def _make_whole(u):
    """
    Make the protein whole across periodic boundaries for every frame.

    Needs bond information. Returns True if unwrapping was set up, False if
    it could not be (the caller then falls back to minimum-image distances).
    """
    protein = u.select_atoms("protein")
    try:
        has_bonds = len(protein.bonds) > 0
    except Exception:
        has_bonds = False

    box = u.dimensions
    has_box = box is not None and bool(np.all(box[:3] > 0))

    if not (has_bonds and has_box):
        reason = "bonds" if not has_bonds else "box dimensions"
        _warn(f"no {reason} available: cannot make the protein whole. Rg is "
              "only correct if the trajectory is already unwrapped, and the "
              "end-to-end distance uses the minimum image convention.")
        return False

    u.trajectory.add_transformations(trans.unwrap(protein))
    return True


def get_endpair_resid_segid(u, resid_range=None):
    """
    Find the first and last protein residues (within resid_range, if given).

    Only protein residues are considered, so solvent, ions or lipids at the
    end of the topology are ignored.

    Parameters
    ----------
    u : MDAnalysis.Universe
    resid_range : str, optional
        MDAnalysis resid range such as '1:38'. Default: whole protein.

    Returns
    -------
    tuple
        (first_resid, first_segid, last_resid, last_segid); a segid is None
        if the topology has no (or an empty) segid for that residue.
    """
    selection = _protein_selection(resid_range)
    residues = u.select_atoms(selection).residues
    if len(residues) == 0:
        raise ValueError(f"No protein residues found for selection: {selection}")

    first_res = residues[0]
    last_res = residues[-1]

    # Formats without segments give an empty segid; treat that as "none".
    first_segid = first_res.segid or None
    last_segid = last_res.segid or None

    return (first_res.resid, first_segid, last_res.resid, last_segid)


def _ca_selection(resid, segid):
    if segid is None:
        return f"protein and resid {resid} and name CA"
    return f"protein and segid {segid} and resid {resid} and name CA"


def calc_dist(u, endpairs, use_box=True):
    """End-to-end (CA to CA) distance per frame."""
    residi, segidi, residf, segidf = endpairs

    first_atom = u.select_atoms(_ca_selection(residi, segidi))
    last_atom = u.select_atoms(_ca_selection(residf, segidf))

    if len(first_atom) != 1 or len(last_atom) != 1:
        raise ValueError(
            f"Found {len(first_atom)} atoms for the first end atom and "
            f"{len(last_atom)} atoms for the last end atom (expected 1 each)"
        )

    n_expected = len(u.trajectory)

    dists = []
    frames = []
    for ts in u.trajectory:
        box = u.dimensions if use_box else None
        dists.append(distance_array(first_atom.positions,
                                    last_atom.positions, box=box)[0, 0])
        frames.append(ts.frame)

    if len(frames) != n_expected:
        _warn(f"calc_dist: expected {n_expected} frames, got {len(frames)} "
              f"({n_expected - len(frames)} dropped)")

    return frames, np.array(dists, dtype=float)


def calc_rg(u, resid_range=None):
    """Radius of gyration (mass weighted) of the protein per frame."""
    selection = _protein_selection(resid_range)
    protein = u.select_atoms(selection)

    if len(protein) == 0:
        raise ValueError(f"No atoms found for Rg selection: {selection}")

    n_expected = len(u.trajectory)

    rg_all = []
    for ts in u.trajectory:
        rg_all.append(protein.radius_of_gyration())

    if len(rg_all) != n_expected:
        _warn(f"calc_rg: expected {n_expected} frames, got {len(rg_all)} "
              f"({n_expected - len(rg_all)} dropped)")

    return rg_all


def _complete_backbone_residues(residues):
    """
    Keep only residues with exactly one N, CA, C and O atom.

    DSSP raises an error if the counts of backbone atoms differ, which
    happens when a terminal residue has non-standard oxygen names. Dropped
    residues are reported on stderr.
    """
    keep = []
    for res in residues:
        names = list(res.atoms.names)
        ok = (names.count("N") == 1 and names.count("CA") == 1
              and names.count("C") == 1
              and sum(names.count(o) for o in _BACKBONE_O) == 1)
        keep.append(ok)

    keep = np.array(keep, dtype=bool)
    if not keep.all():
        dropped = residues[~keep]
        _warn("calc_dssp: skipping residues without a complete N/CA/C/O "
              f"backbone: {', '.join(f'{r.resname}{r.resid}' for r in dropped)}")
    return residues[keep]


def calc_dssp(u, resid_range=None):
    """
    Fraction of residues in helix (H) and strand (E) per frame.

    Returns
    -------
    selection : str
    resids : ndarray   residue ids, in the same order as the DSSP residue axis
    helicity, beta : ndarray, one value per frame
    """
    selection = _protein_selection(resid_range)
    residues = u.select_atoms(selection).residues

    if len(residues) == 0:
        raise ValueError(f"No atoms found for the selection: {selection}")

    residues = _complete_backbone_residues(residues)
    if len(residues) < 6:
        raise ValueError(
            f"DSSP needs at least 6 residues with a complete backbone, "
            f"got {len(residues)} for selection: {selection}"
        )

    selection_dssp = residues.atoms
    n_res_expected = len(residues)
    n_frames_expected = len(u.trajectory)

    dssp = DSSP(selection_dssp)
    dssp.run()

    codes = dssp.results.dssp          # shape (n_frames, n_residues)
    n_frames, n_residues = codes.shape

    if n_frames == 0:
        raise RuntimeError(f"DSSP analysed no frames for selection: {selection}")

    if n_frames != n_frames_expected:
        _warn(f"calc_dssp: expected {n_frames_expected} frames, "
              f"DSSP analysed {n_frames} ({n_frames_expected - n_frames} dropped)")

    if n_residues != n_res_expected:
        _warn(f"calc_dssp: selection had {n_res_expected} residues, "
              f"DSSP returned {n_residues} ({n_res_expected - n_residues} dropped)")

    resids = residues.resids
    if len(resids) != n_residues:
        _warn(f"calc_dssp: resids array length ({len(resids)}) doesn't match "
              f"DSSP residue axis ({n_residues}); residue labels may be misaligned")

    helicity = np.sum(codes == "H", axis=1) / n_residues
    beta = np.sum(codes == "E", axis=1) / n_residues

    print(f"  [+] Selection '{selection}': {n_residues} residues, {n_frames} frames")
    return selection, resids, helicity, beta


def _write_dat(output_file, frames, endpair_distances, rg_values,
               helicity_values, beta_propensities):
    """
    Write a column-aligned output file for trajectory analysis metrics.

    Columns: frame  endpair_distance  radius_of_gyration  helicity
             beta_sheet_propensity
    """
    n_frames = len(frames)
    lengths = {
        "frames": n_frames,
        "endpair distance": len(endpair_distances),
        "radius of gyration": len(rg_values),
        "helicity": len(helicity_values),
        "beta sheet": len(beta_propensities),
    }
    if len(set(lengths.values())) != 1:
        details = "\n".join(f"  {k}: {v}" for k, v in lengths.items())
        raise ValueError(f"Number of frames don't match:\n{details}")

    W = 24   # column width, wide enough for the long header names

    # np.savetxt prepends "# " (2 chars) to the header, so the first field is
    # W - 2 wide to keep the header aligned with the data.
    headers = [
        f"{'frame':>{W - 2}}",
        f"{'endpair_distance':>{W}}",
        f"{'radius_of_gyration':>{W}}",
        f"{'helicity':>{W}}",
        f"{'beta_sheet_propensity':>{W}}",
    ]
    header_string = " ".join(headers)

    data = np.column_stack([
        np.array(frames, dtype=float),
        np.array(endpair_distances, dtype=float),
        np.array(rg_values, dtype=float),
        np.array(helicity_values, dtype=float),
        np.array(beta_propensities, dtype=float),
    ])

    # Frame column: no decimals. Metric columns: 6 decimals.
    format_styles = [f"%{W}.0f"] + [f"%{W}.6f"] * 4

    np.savetxt(output_file, data, header=header_string, fmt=format_styles)

    print(f"  [✓] Saved {output_file} ({n_frames} frames recorded)")


def run(topology, trajectory, resid_range=None, outputfile=DEFAULT_OUT,
        unwrap=True):
    u = mda.Universe(topology, trajectory)

    whole = _make_whole(u) if unwrap else False

    print("Extracting endpairs...")
    endpairs = get_endpair_resid_segid(u, resid_range)
    print(f"  first: resid {endpairs[0]} segid {endpairs[1]}, "
          f"last: resid {endpairs[2]} segid {endpairs[3]}")

    print("\nCalculating endpair distance...")
    # Once the protein is whole, plain distances are right; otherwise use the
    # minimum image convention.
    frames, endpairdist_all = calc_dist(u, endpairs, use_box=not whole)

    print("\nCalculating radius of gyration...")
    rg_all = calc_rg(u, resid_range)

    print("\nCalculating helicity and beta sheet propensities...")
    _, _, helicity, beta = calc_dssp(u, resid_range=resid_range)

    print("\nWriting output file...")
    _write_dat(outputfile, frames, endpairdist_all, rg_all, helicity, beta)
    print("\nAll done.")


def _cli():
    p = argparse.ArgumentParser(
        description="End-to-end distance, radius of gyration, and DSSP "
                    "helicity / beta-sheet content per frame"
    )
    p.add_argument("--top", default="conf.psf",
                   help="Topology file (default: conf.psf)")
    p.add_argument("--traj", default="system.xtc",
                   help="Trajectory file (default: system.xtc)")
    p.add_argument("--out", default=DEFAULT_OUT,
                   help=f"Output file name (default: {DEFAULT_OUT})")
    p.add_argument("--resid", default=None,
                   help="Residue range, e.g. '1:38' or '98:141'. Applies to "
                        "the end-pair distance, Rg and DSSP. Omit for the "
                        "full protein (default)")
    p.add_argument("--no-unwrap", action="store_true",
                   help="Do not make the protein whole across periodic "
                        "boundaries (use if the trajectory is already "
                        "processed)")
    a = p.parse_args()

    run(
        topology=a.top,
        trajectory=a.traj,
        resid_range=a.resid,
        outputfile=a.out,
        unwrap=not a.no_unwrap,
    )


if __name__ == "__main__":
    _cli()
