# Skills-BIOKT

Claude Code skills for molecular simulation and computational biochemistry, developed and maintained by the [BioKT lab](https://sites.google.com/view/biokt) (Theoretical Biochemistry Laboratory) at the University of the Basque Country (UPV/EHU) and the Donostia International Physics Center (DIPC).

## About the lab

The BioKT group works at the intersection of chemical physics and biochemistry, with a focus on protein dynamics, folding, and binding. Research topics include:

- Intrinsically disordered proteins and coupled folding-binding
- Protein conformational transitions studied with optical tweezers and AFM
- Kinetic models of metastable states using master equation approaches ([MasterMSM](https://github.com/daviddesancho/MasterMSM))
- Quantum mechanical investigations of protein–metal interactions

Simulations are run primarily with GROMACS and AMBER, analysed with MDtraj, and enhanced sampling is performed with PLUMED.

## Skills

| Skill | Description |
|---|---|
| `gmx-prep` | GROMACS MD simulation preparation: force field setup, solvation, equilibration, production, AWH, H-REMD, umbrella sampling |
| `gmx-install` | GROMACS source build with PLUMED, GPU (CUDA), and MPI support; includes benchmark testing |
| `amber-parameterize` | Small-molecule parameterization with AmberTools (antechamber, parmchk2, tleap); GAFF/GAFF2 force fields; GROMACS conversion via acpype |
| `dft-homo-lumo` | DFT geometry optimisation and HOMO/LUMO frontier orbital analysis using PySCF |
| `bash-parallelize` | Identify independent work items in a task description or bash loop and run them in parallel using subagents; safety-checks system load before launching |
| `plumed-us` | Umbrella sampling setup and analysis with PLUMED: multi-window RESTRAINT input files, WHAM analysis, free energy profiles and error bars |
| `plumed-metad` | Metadynamics setup and analysis with PLUMED: well-tempered metadynamics, free energy surfaces with sum_hills, reweighting, block error analysis, convergence assessment |
| `plumed-remd` | Replica simulations with PLUMED: umbrella sampling with replica exchange, bias-exchange metadynamics, parallel-tempering metadynamics, trajectory demuxing and WHAM analysis |
| `council` | Panel of independent fresh-context reviewers (funder-panel, domain-expert, feasibility and call-compliance personas; referee/editor personas for manuscripts; or question-fit, sampling, compute-budget and pre-mortem personas for simulation campaign plans) plus a separate synthesizer, for our own proposals, papers and plans |
| `overview` | Master project dashboard for multi-machine research: aggregates CHECKPOINT/TODO/JOBS from all your hosts into a prioritized digest; `analyze` (trends from saved snapshots), `plan` (weekly plan from your calendar with a cap on active fronts), `brief` (2–5 page executive PDF per project). Machines, paths and calendars live in a personal `~/.claude/overview/config.yaml` (see `overview/config.example.yaml`); companions: `checkpoint`, `todo`, `jobs`, `bitacora` |

## Installation

Clone this repository and run `install.sh` to symlink all skills into `~/.claude/skills/`:

```bash
git clone https://github.com/BioKT/Skills-BIOKT.git
cd Skills-BIOKT
bash install.sh
```

To update on any machine:

```bash
git pull && bash install.sh
```

### Setting up `overview`

`overview` reads your machines, project roots and calendars from a personal config file that is **not** part of this repository:

```bash
mkdir -p ~/.claude/overview
cp overview/config.example.yaml ~/.claude/overview/config.yaml   # then edit
```

or run `/overview init` and answer the questions. It needs SSH key access to the listed hosts. The `plan` mode additionally needs a calendar connector; `brief` needs `pandoc` and a LaTeX engine (`xelatex`).

## Usage

Invoke a skill from any Claude Code session:

```
/gmx-prep
/gmx-install
/gmx-install test
/amber-parameterize
/dft-homo-lumo
/bash-parallelize
/plumed-us
/plumed-metad
/plumed-remd
/council proposal file:main.tex call:call.pdf
/overview init
/overview
/overview brief MyProject
/council manuscript file:paper/main.tex
/council plan file:PLAN.md
```

## Acknowledgements

The `council` skill adapts the council / adversarial-review design (fresh-context panel members, a separate non-voting synthesizer) from Chris Blattman's [claudeblattman](https://github.com/chrisblattman/claudeblattman) starter kit (MIT).
