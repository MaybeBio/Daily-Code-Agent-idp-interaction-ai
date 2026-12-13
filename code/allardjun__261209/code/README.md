# Anchored disordered peptide near a charged cylinder

A minimal, validated simulation of a short intrinsically disordered peptide tethered by one end next to a uniformly charged cylinder.
It is meant as a starting point for more complex projects.

- **Peptide model:** [CALVADOS 2](https://github.com/KULL-Centre/CALVADOS), one bead per residue, with Histatin 5 (24 residues) as the test sequence.
- **Engine:** [OpenMM](https://openmm.org) 8.
- **Anchor:** the N-terminal bead is held at a fixed point by a stiff harmonic spring, 1 nm above the cylinder surface.
- **Cylinder:** infinitely long, radius 5 nm, uniform surface charge; screened (Debye–Hückel) electrostatics plus a repulsive wall.

Each main piece is built twice, once with the package API and once from scratch, and the two are checked against each other.

![Hst5 anchored next to an uncharged and a charged cylinder](https://github.com/allardjun/261209/raw/HEAD/reports/figures/anchored_hst5.gif)

*Histatin 5 anchored next to an uncharged cylinder (left) and a negatively charged one (right).
Top: looking along the cylinder axis.
Bottom: looking across it, with the axis running left to right.
Blue beads are positive residues, red are negative, grey are neutral; the cross is the anchor point.
One frame per nanosecond of a 200 ns run.*

## Contents

| Path | What it is |
|---|---|
| [`code/`](https://github.com/allardjun/261209/blob/HEAD/code) | Python package, scripts and tests ([`code/README.md`](https://github.com/allardjun/261209/blob/HEAD/code/README.md) explains the layout) |
| [`reports/report.md`](https://github.com/allardjun/261209/blob/HEAD/reports/report.md) | Write-up: model, validation, results, references |
| [`reports/figures/`](https://github.com/allardjun/261209/blob/HEAD/reports/figures) | Figures for the report |
| [`reports/data/`](https://github.com/allardjun/261209/blob/HEAD/reports/data) | Small JSON summaries behind the figures |
| [`PROJECT.md`](https://github.com/allardjun/261209/blob/HEAD/PROJECT.md) | The original project brief |

## Quick start

Requires [uv](https://docs.astral.sh/uv/).
All dependency versions, including the CALVADOS git commit, are locked in `code/uv.lock`.

```bash
cd code
uv sync
uv run pytest                        # fast equivalence and physics checks
export PROJECTDIR=/somewhere/big     # simulation output goes to $PROJECTDIR/anchored_idp_cylinder
uv run python scripts/validate.py    # quick validation runs (minutes)
bash scripts/run_all.sh 7            # long runs (about 25 min each, run in parallel)
uv run python scripts/analyze.py     # report figures
uv run python scripts/render.py      # snapshots, GIF, and an MP4 movie in $PROJECTDIR
```

## Status

The minimal simulation is complete and validated.
The two pipelines (CALVADOS API and ab initio) agree with each other, with exact Boltzmann results, and with the measured size of free Histatin 5.
See the [report](https://github.com/allardjun/261209/blob/HEAD/reports/report.md) for the checks, a sweep over cylinder charge, and known limitations.

## License

GPL-3.0; see [`LICENSE`](https://github.com/allardjun/261209/blob/HEAD/LICENSE).
This matches CALVADOS, which the code imports and whose residue parameter table is bundled in `code/data/residues_CALVADOS2.csv`.
OpenMM and the other dependencies are installed under their own licenses.
