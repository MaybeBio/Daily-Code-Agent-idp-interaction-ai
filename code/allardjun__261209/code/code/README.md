# anchored_idp

A minimal simulation of a short disordered protein (Histatin 5) tethered by one end near a charged cylinder.
The chain uses the CALVADOS 2 model; the dynamics run in OpenMM.
The report is in [`../reports/report.md`](https://github.com/allardjun/261209/blob/HEAD/reports/report.md).

## Setup

Requires [uv](https://docs.astral.sh/uv/).
All dependency versions, including the exact CALVADOS git commit, are pinned in `uv.lock`.

```bash
cd code
uv sync          # creates .venv from uv.lock
uv run pytest    # ~2 s; API vs ab initio equivalence and cylinder-field checks
```

Outputs go to `$PROJECTDIR/anchored_idp_cylinder/` (set `ANCHORED_IDP_OUTDIR` to override).
Only small figures and JSON summaries are written into the repo, under `reports/`.

## Layout

| Path | Contents |
|---|---|
| `src/anchored_idp/config.py` | All parameters, as frozen dataclasses. Geometry convention is documented here. |
| `src/anchored_idp/physics.py` | Ab initio physics: bead properties, Debye–Hückel and Ashbaugh–Hatch pairs, the cylinder field. No CALVADOS import. |
| `src/anchored_idp/build.py` | `build_api` (chain from `calvados.sim.Sim`) and `build_abinitio` (chain written directly in OpenMM). |
| `src/anchored_idp/forces.py` | Anchor spring, cylinder electrostatics (tabulated Bessel function) and cylinder wall. Shared by both builds. |
| `src/anchored_idp/integrate.py` | OpenMM's `LangevinMiddleIntegrator` and a from-scratch BAOAB `CustomIntegrator`. |
| `src/anchored_idp/run.py` | `run_openmm` (our loop) and `run_calvados` (CALVADOS's own `Sim.simulate`). |
| `src/anchored_idp/analysis.py` | Rg, heights above the cylinder, Rg components, block-averaged errors. |
| `scripts/validate.py` | Quick validation runs (minutes). |
| `scripts/run_all.sh` | All long runs (about 25 min each, run in parallel). |
| `scripts/simulate.py` | One run; see `--help`. |
| `scripts/analyze.py` | Analysis of the long runs and the report figures. |
| `scripts/render.py` | Snapshots, a GIF for the report, and an MP4 movie (written to the output root), all from saved trajectories. |

## Reproducing the report

```bash
cd code
uv run pytest
uv run python scripts/validate.py          # equivalence, cylinder, anchor, boltzmann
bash scripts/run_all.sh 7                  # 9 long runs, 7 at a time
uv run python scripts/analyze.py           # free, crosscheck, sweep
uv run python scripts/render.py            # snapshots, movie, gif
```

## Using it as a starting point

Change parameters through `SimParams().replace(...)`, for example:

```python
from anchored_idp import SimParams
from anchored_idp.run import run_openmm

p = SimParams().replace(cylinder={"sigma": -0.4, "radius": 2.0}, solution={"ionic": 0.05})
run_openmm(p, "some/output/dir", builder="abinitio", integrator="baoab")
```

The ab initio build is the easier one to extend, since every force is written out in `build.py` and `forces.py`.
The API build is the reference: any change to the ab initio chain forces should keep `uv run pytest` passing.
