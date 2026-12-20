# GAIVI_TRUST_RELAX v2: Mpipi-GG relaxation of the trust-score samples (CPU)

**Why a second run.** The first run relaxed 17,190 of the 22,833 regions and failed on 5,643, almost all longer than
100 residues. The jobs had picked up a personal LAMMPS build (7 Feb 2024, `~/lammps-gpu`) that came first on PATH, and
with it the 200-step minimization left the compressed bonds of STARLING's long frames unrelaxed, so the dynamics tore a
bond. Version 2 runs every region again with conda-forge LAMMPS {lammps_version} in its own env `{env}` (the jobs call
that binary explicitly), lets the minimization run up to {maxiter} steps, and keeps going past any frame that still
fails (recorded as missing) instead of losing the region. Tested on the Mac on 13 of the longest failed regions, every
frame relaxed. Results go to new folders, so the first run stays as it is for comparison.

This stage is part 2 of GAIVI_TRUST on its own. It relaxes every STARLING sample made in part 1, {n_regions} regions
({n_heldout} held-out chains and {n_proteome} human disordered regions, {residues} residues) with 400 frames each.
Every frame is energy-minimized in its own Mpipi-GG system (at most {maxiter} steps, displacement capped at 0.1 A per step)
and then followed for 10 ps of Langevin dynamics at 300 K, the recipe that restored STARLING's temperature response in
GAIVI_FIX. The relaxed frames are scored on the node, and only their energies, radii of gyration and coordinates are
kept (about {gb} GB). Each task works through its regions in file order, so the held-out chains, which give the
validation, finish first in every task.

Rough cost: about {cpu_h} CPU hours in {shards} one-core tasks on Quick, at most about {shard_h} hours of LAMMPS time
for the largest task (the time limit is {time}). The rate comes from the Mac test, doubled for GAIVI.

## Files

| File | What it is |
|---|---|
| `regions.tsv`, `settings.json` | the same rows and settings as GAIVI_TRUST (so the same shards) |
| `setup_relax_env.sh`, `check_lmp.sh` | the conda env `{env}` (LAMMPS {lammps_version} with `wf/cut`, and NumPy) and a style check |
| `submit_relax.sh`, `trust_relax.py` | the CPU array of {shards} shards |
| `src/` | the Python code the jobs import (NumPy only) |

## Steps

### 1. Copy and unpack this folder (zip from the Mac, then on GAIVI)

```bash
scp ~/Downloads/GAIVI_TRUST_RELAX.zip <you>@<gaivi>:~/
```

```bash
cd ~ && unzip -o GAIVI_TRUST_RELAX.zip
```

### 2. Make sure the part 1 samples are on GAIVI

The jobs read the samples from `/data/$USER/trust/samples`, where part 1 wrote them. Check that all {n_regions} files
are still there:

```bash
ls /data/$USER/trust/samples | grep -c npz
```

If they were deleted after the copy to the NAS, send them back from the Mac (about 11 GB):

```bash
rsync -av --progress "{nas_samples}/" <you>@<gaivi>:/data/<you>/trust/samples/
```

To use samples in another folder, put `SAMPLES=/that/folder` in front of the submit commands below.

### 3. LAMMPS environment (once)

This can run on the login node. It creates `{env}` (a new env, so the one from the first run is left alone) and ends
with `LAMMPS ok` and a NumPy version.

```bash
bash ~/GAIVI_TRUST_RELAX/setup_relax_env.sh
```

### 4. Test one region

```bash
bash ~/GAIVI_TRUST_RELAX/submit_relax.sh test
```

The script prints the samples folder with its file count, and the output folder (`{out_root}`, or the same name under
your home folder if that is not writable). When the job ends, `logs/relax_0.out` should name the LAMMPS binary inside
`{env}` and end with `<name> heldout N=<length> ok lammps <s> (<ms> ms/frame), 0 failed frames`, and `relaxed/` should
hold one `.npz`.

```bash
cat {out_root}/logs/relax_0.out
```

If the test log shows an error, stop here and share `logs/relax_0.out` and `logs/relax_0.err`.

### 5. Submit the rest

```bash
bash ~/GAIVI_TRUST_RELAX/submit_relax.sh
```

Each task asks for one CPU, 6 GB and {time} on Quick. The test region is not redone.

### 6. Monitor

```bash
squeue -u $USER
```

```bash
ls {out_root}/relaxed | wc -l
```

```bash
grep -h error {out_root}/logs/relax_shard*.tsv | head
```

The count should reach {n_regions}. `logs/relax_shard<k>.tsv` has one line per region (name, set, length, status,
seconds).

### 7. Rerun failures

Resubmit only the affected shards, for example 3 and 5 (shard k holds the rows k, k + {shards}, k + {shards} x 2 and
so on of `regions.tsv`). Finished regions are skipped.

```bash
bash ~/GAIVI_TRUST_RELAX/submit_relax.sh 3,5
```

### 8. Copy the results to the NAS (from the Mac)

```bash
rsync -av --progress <you>@<gaivi>:{out_root}/ "{copy_back}/"
```

This puts the second run's `relaxed/` and logs in a `v2` folder next to the samples, beside the first run's. GAIVI_TRUST_RELAX is done when `relaxed/` holds
{n_regions} files.

## Troubleshooting

- `no samples folder`: do step 2, or set `SAMPLES=/path/to/samples`.
- `LAMMPS binary not found` or `MISSING wf/cut`: rerun `setup_relax_env.sh`. The jobs always use the LAMMPS inside
  `{env}`, so another build on PATH no longer matters.
- A region reports a few failed frames: expected to be rare, and those frames are left out of its relaxed response.
  A region with more than 20 failed frames is logged as an error.
- A task runs out of time: resubmit its shard, since finished regions are kept.
- Paste the first lines of `logs/relax_<k>.err` when asking for help.
