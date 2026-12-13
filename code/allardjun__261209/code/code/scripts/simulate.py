"""Run one simulation and store it under <output root>/runs/<tag>.

Pipelines:
  calvados  CALVADOS builds the chain and runs its own Sim.simulate() loop (LangevinMiddleIntegrator).
  abinitio  Our hand-built system, our loop, our BAOAB integrator.
  api-loop  CALVADOS builds the chain; our loop with OpenMM's LangevinMiddleIntegrator.

Examples:
  uv run python scripts/simulate.py --tag free_abinitio --pipeline abinitio --free
  uv run python scripts/simulate.py --tag sweep_s-0.30 --pipeline abinitio --sigma -0.3
"""

import argparse

from anchored_idp import SimParams
from anchored_idp.io import output_root
from anchored_idp.run import run_calvados, run_openmm


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tag", required=True)
    ap.add_argument("--pipeline", choices=["calvados", "abinitio", "api-loop"], default="abinitio")
    ap.add_argument("--free", action="store_true", help="No anchor and no cylinder: a free chain in solution.")
    ap.add_argument("--sigma", type=float, default=None, help="Cylinder surface charge density, e/nm^2.")
    ap.add_argument("--radius", type=float, default=None, help="Cylinder radius, nm.")
    ap.add_argument("--n-steps", type=int, default=20_000_000)
    ap.add_argument("--n-equil", type=int, default=200_000)
    ap.add_argument("--save-every", type=int, default=2_000)
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()

    p = SimParams().replace(
        run={"n_steps": args.n_steps, "n_equil": args.n_equil, "save_every": args.save_every, "seed": args.seed}
    )
    if args.free:
        p = p.replace(anchor={"enabled": False}, cylinder={"enabled": False})
    if args.sigma is not None:
        p = p.replace(cylinder={"sigma": args.sigma})
    if args.radius is not None:
        p = p.replace(cylinder={"radius": args.radius})

    outdir = output_root() / "runs" / args.tag
    if args.pipeline == "calvados":
        run_calvados(p, outdir)
    elif args.pipeline == "abinitio":
        run_openmm(p, outdir, builder="abinitio", integrator="baoab")
    else:
        run_openmm(p, outdir, builder="api", integrator="langevin_middle")
    print(f"wrote {outdir}")


if __name__ == "__main__":
    main()
