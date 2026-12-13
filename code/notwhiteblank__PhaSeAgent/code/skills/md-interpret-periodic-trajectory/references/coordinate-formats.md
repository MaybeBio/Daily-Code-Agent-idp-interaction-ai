# Periodic Trajectory Fields and Tools

## LAMMPS Dump Files

Read `ITEM: TIMESTEP`, `ITEM: BOX BOUNDS`, and `ITEM: ATOMS` in the original file. Match adjacent frames by `id`. If IDs are absent, establish stable ordering by other means. Parallel decomposition and internal sorting can change row order. The box header records periodic directions, tilt, and bounds for each frame. [LAMMPS dump, Description](https://docs.lammps.org/stable/dump.html#description)

| Fields | Meaning | How to verify |
| --- | --- | --- |
| `x y z` | Cartesian coordinates | Check the input and output processing. By default, a dump can be written on a step when periodic boundaries have not been applied, so coordinates can lie slightly outside the box. Check `dump_modify pbc` when investigating this case |
| `xs ys zs` | Scaled coordinates | Convert each frame using its true origin and box basis vectors |
| `xu yu zu` | Coordinates unwrapped using the engine's image flags | Spot-check against `x y z`, the image flags, and the true box in the same frame. Check for image-counter resets at restart boundaries |
| `xsu ysu zsu` | Scaled unwrapped coordinates | Convert using the actual box for each frame. Values outside the primary cell can encode periodic crossings |
| `ix iy iz` | Periodic image indices along the three lattice directions | Check units, IDs, restart boundaries, and the associated coordinate fields. In a fixed box, combine the integer image-index differences with the wrapped coordinate differences |

Confirm these fields in the `dump custom` column header. For a new small model, save `id x y z xu yu zu ix iy iz` explicitly for comparison, along with the `units` setting, integration timestep, and actual output times. Check the contents or export history when identifying the format of an older file. [LAMMPS dump, syntax and image flags](https://docs.lammps.org/stable/dump.html)

For a triclinic box with true origin `o` and basis vectors stored as columns of `H`, scaled coordinates `s` map to `r = o + Hs`. A restricted triclinic `BOX BOUNDS xy xz yz` header stores bounding extents and tilt factors. Recover the actual box from those values. A general triclinic `BOX BOUNDS abc origin` header gives the three basis vectors and origin directly. Compare conversions for the same particle, frame, and box representation. [LAMMPS dump, restricted and general triclinic output](https://docs.lammps.org/stable/dump.html)

### Recover the Actual Coordinates from Bounding Extents

Read `xy`, `xz`, and `yz` from the final column of the three rows, in that order. Remove the offsets due to tilt before computing the actual box lengths and basis vectors. [LAMMPS triclinic box formulas](https://docs.lammps.org/stable/Howto_triclinic.html)

```text
xlo = xlo_bound - min(0, xy, xz, xy + xz)
xhi = xhi_bound - max(0, xy, xz, xy + xz)
ylo = ylo_bound - min(0, yz)
yhi = yhi_bound - max(0, yz)
zlo = zlo_bound
zhi = zhi_bound

a = (xhi - xlo, 0, 0)
b = (xy, yhi - ylo, 0)
c = (xz, yz, zhi - zlo)
```

Consider this box header and its three data rows.

```text
ITEM: BOX BOUNDS xy xz yz pp pp pp
-1 12  2
 1 10 -1
 0  6  1
```

The true origin is `(0, 1, 0)), with basis vectors `(10, 0, 0)`, `(2, 8, 0)`, and `(−1, 1, 6)`. The scaled coordinates `(0.25, 0.50, 0.50)` map to `(3.00, 5.50, 3.00)`. If the file also stores Cartesian coordinates, compare values for the same ID in the same frame. Set the comparison tolerance using the file's actual precision.

## GROMACS

- Use `gmx check -f traj.xtc` to inspect the original file for readable frames and timestamps. Cross-reference the effective run output settings for the atom selection and write interval. Compressed trajectory output can be restricted to specified groups. [gmx check](https://manual.gromacs.org/current/onlinehelp/gmx-check.html) · [GROMACS MDP output settings](https://manual.gromacs.org/current/user-guide/mdp-options.html#output-control)
- Use `gmx trjconv -pbc whole` to make molecules whole within a frame. The time-dependent `-pbc nojump` option starts from the supplied structure or the first trajectory frame. Record which inputs and starting structure were used and which transformations were applied. Verify physical image choices against independent evidence. [gmx trjconv](https://manual.gromacs.org/current/onlinehelp/gmx-trjconv.html)

## MDAnalysis

- **Molecular geometry and centering.** Use topology to establish molecular connectivity. When connectivity evidence is missing, treat molecule IDs as grouping information. [MDAnalysis trajectory transformations](https://userguide.mdanalysis.org/stable/examples/transformations/center_protein_in_box.html)
- **Unwrapping over time.** `NoJump` requires a valid periodic box for every frame. Use one transformation instance and iterate through the original trajectory in order from the first frame. Select analysis frames after the transformation. If only some directions are periodic, check how the transformation handles those directions before applying it. [MDAnalysis NoJump](https://docs.mdanalysis.org/stable/documentation_pages/transformations/nojump.html)
