# TRACE tutorial: steady-state flux of guest molecules through a biomolecular condensate

This tutorial walks you through a complete TRACE flux simulation protocol. The example uses a
**(Y<sub>2</sub>S<sub>7</sub>)<sub>16</sub>Y<sub>2</sub>S<sub>4</sub> host condensate** (388 chains of 150 residues: 34 Tyr + 116 Ser) and
**G<sub>10</sub> guest chains** (deca-glycine). Every file you need is in this folder.

TRACE sets up a steady flux of guest molecules through a condensate:

* The **active site** sits in the middle of a condensate slab. This is the **source**: guests start here.
* Guests diffuse out of the cavity, through the condensate, and into the surrounding **dilute phase**. The dilute phase is the **sink**.
* After every 20 ns segment of MD, a Monte Carlo step finds every guest whose centre of mass is in the dilute phase and puts it back into the cavity. Repeating this keeps a constant flux of guests from the cavity, through the condensate, to the dilute phase.

```
 z = 0                                                                        z = 2000 Å
 |   dilute    |      host condensate      |cavity|      host condensate      |   dilute    |
 |   (sink)    |                           |(src) |                           |   (sink)    |
      guests leaving here  <-------------  guests  ------------->  guests leaving here
      are re-inserted into the cavity      start here               are re-inserted into the cavity
```

---

## Contents of this folder

```
tutorial/
├── README.md                       this file
├── params.sh                       all system parameters (edit this for your own system)
├── 01_setup_equilibration.sh       Steps 1-2: insert guests, set up equilibration
├── 02_setup_production.sh          Steps 3-4: repopulate the cavity, set up the production loop
├── requirements.txt                Python dependencies
├── forcefield/
│   └── potential_60_particle_types.dat   Mpipi parameters for host/cavity/guest bead types
├── input/
│   └── empty_cavity_HOST_Y34S116_NHOST_388/
│       ├── host_config.dat               pre-equilibrated host condensate + empty cavity (LAMMPS data file)
│       └── host_last_frame.lammpstrj     same system, last frame of its equilibration (unwrapped coords)
├── scripts/
│   ├── insert_guests.py            Step 1: place guest chains in the cavity
│   ├── equilibrate.lmp             Step 2: LAMMPS input for equilibration
│   ├── run_equilibration.slurm     Step 2: Slurm script
│   ├── repopulate_cavity.py        Step 3: move dilute guests into the cavity once, before production
│   ├── flux_run.lmp                Step 4: LAMMPS input for one 20 ns production segment
│   ├── submit.slurm                Step 4: Slurm script for one segment
│   ├── mc_chain_insertion.py       Step 4: Monte Carlo re-insertion between segments
│   └── simulate.sh                 Step 4: production loop (segment -> re-insertion -> segment ...)
└── trace_sim/                      small Python package used by the scripts
    ├── utils.py
    └── amino_acid_dict.json
```

The setup scripts create the simulation folders under `runs/`, which is ignored by git:

```
runs/host_Y34S116/guest_G10/
├── equilibrate/
└── production/
```

---

## 1. Prerequisites

**LAMMPS.** You need an MPI build that includes the `MOLECULE` and `EXTRA-PAIR` packages.
`EXTRA-PAIR` provides `pair_style wf/cut`, the Wang–Frenkel potential. The reference runs used
LAMMPS 29 Aug 2024. A minimal CMake build looks like this:

```bash
git clone -b stable https://github.com/lammps/lammps.git
mkdir lammps/build && cd lammps/build
cmake ../cmake -D BUILD_MPI=yes -D PKG_MOLECULE=yes -D PKG_EXTRA-PAIR=yes
make -j 8
```

**Python 3** with numpy, scipy and matplotlib:

```bash
pip install -r requirements.txt
```

**Slurm.** The workflow submits jobs with `sbatch` and checks on them with `squeue`.

**One-time edits for your cluster:**

1. In `scripts/run_equilibration.slurm` and `scripts/submit.slurm`, change the
   `module load` lines to whatever your LAMMPS build needs. If your cluster needs an
   account, also set `#SBATCH --account`.
2. Tell the scripts where your LAMMPS executable is:
   ```bash
   export LMP=/path/to/lmp      # add this line to your ~/.bashrc
   ```
   `sbatch` passes your environment on to the job, so the Slurm scripts can see `$LMP`.
   If `LMP` is not set, they fall back to `lmp`.

---

## 2. Example system

Here we have show an example system with Y34S116 host condensate and Glycine (G10) guests.

| Quantity | Value |
|---|---|
| Model | Mpipi residue-level coarse-grained model: one bead per amino acid, Wang–Frenkel pair potential + Debye–Hückel electrostatics |
| Box | 200 × 200 × 2000 Å, periodic in x, y and z |
| Host | 388 × Y34S116 (58,200 beads), slab around the cavity |
| Active-site (cavity) walls | 2738 frozen beads in two square-lattice walls at z = 950 Å and z = 1050 Å |
| Guests | 100 × G10 (1000 beads) |
| Total | 61,938 beads, 58,712 bonds |
| Temperature | 310 K, Langevin thermostat with 100 ps damping |
| Timestep | 10 fs |
| Equilibration | 40 ns |
| Production | 50 segments × 20 ns = 1 µs |

**Bead types and molecule IDs.** The scripts depend on these conventions:

| Block | LAMMPS atom types | Molecule IDs |
|---|---|---|
| Host chains | 1–20 | 2 … NHOST+1 (2–389) |
| Cavity walls | 21–40 | 1 |
| Guest chains | 41–60 | > NHOST+1 (390–489) |

Within each block the 20 amino acids are numbered as in `trace_sim/amino_acid_dict.json`
(for example G = 2, Y = 9, S = 15). A guest glycine is therefore type 42.

**How the active site walls work.** The wall beads never move: the `cavity` group is not
integrated. The force field gives them the following interactions:
- **With host beads:** the usual Mpipi interactions. The walls keep the host chains out of
  the cavity, and to the host they look like more condensate.
- **With guest beads:** none (ε = 0). Guests pass straight through the walls and diffuse into the condensate.
- **With other wall beads:** none (ε = 0).

---

## 3. Step 1: insert the guest chains into the cavity

You start from a host condensate that has already been equilibrated with an empty cavity
(`input/empty_cavity_HOST_Y34S116_NHOST_388/`). The guests are added to it as straight rods,
laid out on a lattice inside the cavity 1 Å away from the walls. They relax in Step 2.

```bash
cd tutorial
bash 01_setup_equilibration.sh            # add --submit to also run sbatch
```

This runs:

```bash
python3 scripts/insert_guests.py \
    --host_config input/empty_cavity_HOST_Y34S116_NHOST_388/host_config.dat \
    --host_traj   input/empty_cavity_HOST_Y34S116_NHOST_388/host_last_frame.lammpstrj \
    --guest_seq GGGGGGGGGG --nguests 100 \
    --box 0 200 0 200 0 2000 --cavity_width 100 \
    --out runs/host_Y34S116/guest_G10/equilibrate/initial_config.dat
```

It also copies `equilibrate.lmp`, `run_equilibration.slurm` and the force field into
`runs/host_Y34S116/guest_G10/equilibrate/`.

**Check.** The script should print:
```
Wrote .../initial_config.dat: 61938 atoms, 58712 bonds (100 x GGGGGGGGGG guests added to the cavity)
```

---

## 4. Step 2: equilibrate

```bash
cd runs/host_Y34S116/guest_G10/equilibrate
sbatch run_equilibration.slurm
```

This runs `equilibrate.lmp`: 4,000,000 steps (40 ns) at 310 K, with a new random seed for each
submission. On 32 cores (1 node) it takes about **3 h 20 min**, roughly 290 ns/day.

**Outputs:**

| File | Contents |
|---|---|
| `equilibrated_config.dat` | final configuration (LAMMPS data file) |
| `equilibrate.lammpstrj` | trajectory, one frame every 5 ns, unwrapped coordinates |
| `log.lammps`, `slurm-*.out` | thermodynamic output |

**Check.** `log.lammps` should end with `Total wall time`. The run must also have written
`equilibrated_config.dat`.

All run parameters in `equilibrate.lmp` are LAMMPS `index` variables. You can override any of
them on the command line, for example `-var nsteps 3000000`. `01_setup_equilibration.sh`
writes the values from `params.sh` into the file for you.

---

## 5. Step 3: repopulate the cavity

During equilibration some guests diffuse all the way into the dilute phase. Before production
starts, these guests are moved back into the cavity, which gives a well-defined source at t = 0.

```bash
cd tutorial
bash 02_setup_production.sh
```

This creates `runs/host_Y34S116/guest_G10/production/` and runs:

```bash
python3 scripts/repopulate_cavity.py \
    --trajectory    ../equilibrate/equilibrate.lammpstrj \
    --configuration ../equilibrate/equilibrated_config.dat \
    --target_num_guest_chains 25 \
    --logfile repopulate_cavity_logs.txt \
    --cavity_bounds 950.0 1050.0
cp equilibrated_config_after_repopulation.dat updated_config.dat
```

What the script does:

1. Fits the host density profile along z (cavity bins excluded) with a super-Gaussian.
   The interfaces are the steepest points of the fit.
2. Takes every guest whose centre of mass is more than 10 Å outside an interface and grows it
   again inside the cavity, as a self-avoiding walk with 3.81 Å steps and no bead closer than 7.31 Å to an existing guest or wall bead.
3. Counts the guests in the cavity. If there are fewer than `--target_num_guest_chains`,
   it adds new guest chains until the target is reached.

The script also copies `flux_run.lmp`, `submit.slurm` and `simulate.sh` into the production
folder. The path of this tutorial and the cavity bounds are written into `simulate.sh`.

---

## 6. Step 4: production

```bash
cd runs/host_Y34S116/guest_G10/production
nohup bash simulate.sh > output.log 2>&1 &      # or run "bash simulate.sh" inside screen/tmux
```

`simulate.sh` runs on the **primary node** for the whole simulation, about 3–4 days plus queue
time. Each iteration does the following:

1. Submits `submit.slurm`, which runs `flux_run.lmp` from `updated_config.dat` for one 20 ns
   segment. It then checks `squeue` every 5 min until the job has finished.
2. Saves `final_config.dat` as `final_config_<i>.dat`.
3. Runs `scripts/mc_chain_insertion.py`. It reads the last frame of `all.lammpstrj`, finds
   the interfaces and moves every guest in the dilute phase back into the cavity. Guests are
   only moved, never created or deleted. It writes `updated_config.dat`, the input for the next
   segment.

With the default settings, 50 iterations give 1 µs.

Each segment takes about 1.6 h on 32 cores. **If a segment fails**, the loop stops with a
message that tells you how to resume, for example:

```bash
bash simulate.sh 50 17      # run iterations 17 ... 50
```

A failed segment may already have appended some frames to the `*.lammpstrj` files.
Remove them before you analyse the trajectories.

**Outputs** in `production/`:

| File | Contents |
|---|---|
| `guest_chains.lammpstrj` | guest beads only, every 0.1 ns, appended over all segments (~0.4 GB). Use this file for flux and transit-time analysis |
| `proteins.lammpstrj` | host + guest beads, every 0.5 ns, appended (~5 GB) |
| `all.lammpstrj` | all beads including the cavity, every 10 ns, appended (~0.4 GB) |
| `final_config_<i>.dat` | configuration at the end of segment *i* |
| `updated_config_<i>.dat` | configuration after the re-insertion step that follows segment *i* |
| `MC_insertion_logs.txt` | one line per segment: `timestep  [molecule IDs moved to the cavity]` |
| `interface_loc_<i>.pdf` | host density profile and fitted interfaces, for checking the fit |
| `output.log`, `slurm-*.out`, `log.lammps` | progress and LAMMPS output; `log.lammps` holds only the last segment |

**How to monitor:**

```bash
tail output.log                  # current iteration
wc -l MC_insertion_logs.txt      # number of segments finished
```

Also open a few `interface_loc_<i>.pdf` files. The dashed lines should sit on the edges of the condensate.

**Time in the appended trajectories.** Each segment starts again from timestep 0. The first
frame of segment *i* is taken right after the re-insertion step. Its simulation time is
(*i* − 1) × 20 ns.

---

## 7. Using your own system

Edit `params.sh`. It is read by both setup scripts.

| Parameter | Meaning |
|---|---|
| `HOST`, `NHOST`, `HOST_DIR` | host name, number of host chains, folder with the empty-cavity template |
| `GUEST`, `GUEST_SEQ`, `NGUESTS` | guest name, guest sequence (one-letter codes), number of guests inserted in Step 1 |
| `TARGET_CAVITY_GUESTS` | minimum number of guests in the cavity at the start of production |
| `BOX`, `CAVITY_WIDTH`, `CAVITY_BOUNDS` | simulation box, distance between the cavity walls, z-range of the cavity |
| `EQUIL_STEPS`, `SEGMENT_STEPS`, `N_SEGMENTS`, `TEMPERATURE` | run lengths (timestep 10 fs) and temperature |

Things to keep in mind:

* **New host.** You need an empty-cavity template for it, with the same layout as `input/`: the
  cavity is molecule 1 with types 21–40, and the host chains are molecules 2 … NHOST+1 with types
  1–20. `NHOST` must match the template, because the LAMMPS group definitions use it.
* **Guest chain length.** Longer guests fit on fewer lattice sites in the cavity. If you ask for
  too many guests, `insert_guests.py` stops with an error.
  The original study used 65 chains of G20 or G30.
* **Different box or cavity.** `CAVITY_BOUNDS` must match the z positions of the wall beads in
  your template. The box length along z must be a multiple of 10 Å, which is the bin width of the density profile.

---

## 8. Known quirks

These all appear in the reference simulations too, and none of them affects the dynamics.

* **`Temp` reads about 296 K instead of 310 K.** The thermo temperature averages over all beads,
  including the frozen cavity beads: 310 × 59200/61938 ≈ 296 K. The mobile beads are at 310 K.
* **`PotEng` and `TotEng` print `-nan`.** The cavity–cavity pairs have ε = 0 in the force field,
  which gives NaN per-atom energies on the frozen wall beads only. Host and guest energies and
  forces are finite. You can check this with `compute pe/atom` on the `proteins` group.
* **`E_coul` is 0.** Electrostatics act only between charged residues (K, R, H, D, E), and Y, S
  and G are uncharged.
* **Restart files.** `restart1` and `restart2` are written every 5 ns. They are only for
  recovering a crashed segment by hand. `simulate.sh` restarts a failed segment from
  `updated_config.dat`, not from these files.
