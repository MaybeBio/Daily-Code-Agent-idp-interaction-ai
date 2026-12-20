# GAIVI_TRUST: STARLING samples and their Mpipi-GG relaxation for the trust score

This stage produces everything the KDD 2027 trust score needs from the cluster. It covers {n_regions} regions
({residues} residues), namely {n_heldout} held-out chains scored against the Mpipi-GG simulations, listed first, and
{n_proteome} human disordered regions.{scope_note} Part 1 (GPU) generates 400 STARLING conformations per region at 150 mM with the
same settings and code as GAIVI_M3_STARLING. It turns each one into 3D coordinates with STARLING's own MDS and computes
the Mpipi-GG energies on the node, keeping only coordinates and per-sample energies (about {gb_samples} GB with the relaxed
coordinates, instead of the distance maps). Part 2 (CPU) relaxes every frame in Mpipi-GG with the GAIVI_FIX recipe (minimization, then 10 ps
of Langevin dynamics at 300 K) and keeps the relaxed coordinates and energies. Scoring happens later on the Mac.

Rough cost: about {gpu_h} GPU hours for part 1 ({sample_shards} tasks) and about {cpu_h} CPU hours for part 2
({relax_shards} one-core tasks on Quick).

## Files

| File | What it is |
|---|---|
| `regions.tsv` | one row per region: name, set (heldout or proteome), length, seed, sequence |
| `settings.json` | STARLING, MDS, energy and relaxation settings |
| `setup_env.sh` | the conda env `starling` and its two checkpoints (identical to GAIVI_M3_STARLING, reused if it exists) |
| `setup_relax_env.sh`, `check_lmp.sh` | the conda env `trust_relax` (LAMMPS with `wf/cut`, and NumPy) and a style check |
| `submit_sample.sh`, `trust_sample.py` | part 1, GPU array of {sample_shards} shards |
| `submit_relax.sh`, `trust_relax.py` | part 2, CPU array of {relax_shards} shards |
| `src/` | the Python code both parts import (NumPy only, apart from STARLING in part 1) |

## Steps

### 1. Copy and unpack this folder (zip from the Mac, then on GAIVI)

```bash
scp ~/Downloads/GAIVI_TRUST.zip <you>@<gaivi>:~/
```

```bash
cd ~ && unzip -o GAIVI_TRUST.zip
```

### 2. Environments (once)

The `starling` env from M3 is reused. If it is gone, build it on a GPU node as in M3:

```bash
srun --gres=gpu:1 --cpus-per-task=4 --mem=16G --time=01:00:00 --pty bash
```

```bash
bash ~/GAIVI_TRUST/setup_env.sh
```

Then leave the node with `exit`. The relaxation env can be built on the login node. It ends with `LAMMPS ok` and a
NumPy version:

```bash
bash ~/GAIVI_TRUST/setup_relax_env.sh
```

### 3. Test part 1 on three regions

```bash
source /apps/anaconda3/etc/profile.d/conda.sh && conda activate starling && bash ~/GAIVI_TRUST/submit_sample.sh test
```

The script prints the output folder, `/data/$USER/trust` (or `~/trust` if `/data` is not writable). When the job ends,
`logs/sample_0.out` should show three lines of the form `<name> heldout N=<length> ok gen <s> mds <s> total <s>`, and
`samples/` should hold three `.npz` files of a few hundred kB each.

```bash
cat /data/$USER/trust/logs/sample_0.out
```

### 4. Test part 2 on one region

```bash
bash ~/GAIVI_TRUST/submit_relax.sh test
```

`logs/relax_0.out` should end with `<name> heldout N=<length> ok lammps <s> (<ms> ms/frame)`, and `relaxed/` should
hold one `.npz`. If either test log shows an error, stop here and share both log files.

### 5. Submit part 1

```bash
bash ~/GAIVI_TRUST/submit_sample.sh
```

Each task asks for 1 GPU, 4 CPUs, 24 GB and {sample_time}, and avoids nodes {exclude}. Finished regions are skipped,
so the three test regions are not redone.

### 6. Submit part 2 when part 1 has finished

```bash
bash ~/GAIVI_TRUST/submit_relax.sh
```

Each task asks for one CPU, 6 GB and {relax_time} on Quick. A region whose samples are not there yet is logged as
`missing samples` and done when the shard is resubmitted.

### 7. Monitor

```bash
squeue -u $USER
```

```bash
ls /data/$USER/trust/samples | wc -l; ls /data/$USER/trust/relaxed | wc -l
```

```bash
grep -h error /data/$USER/trust/logs/*.tsv | head
```

Both counts should reach {n_regions}. `logs/sample_shard<k>.tsv` and `logs/relax_shard<k>.tsv` have one line per region
(name, set, length, status, seconds).

### 8. Rerun failures

Resubmit only the affected shards, for example 3 and 5 (shard k holds the rows k, k + n, k + 2n of `regions.tsv`).
Finished regions are skipped.

```bash
bash ~/GAIVI_TRUST/submit_sample.sh 3,5
```

```bash
bash ~/GAIVI_TRUST/submit_relax.sh 3,5
```

### 9. Copy the results to the NAS (from the Mac)

The results go to the NAS, never to the Mac's disk.

```bash
rsync -av --progress <you>@<gaivi>:/data/<you>/trust/ "{copy_back}/"
```

GAIVI_TRUST is done when `samples/` and `relaxed/` each hold {n_regions} files.

## Troubleshooting

- `NumPy was built with baseline optimizations (X86_V2)` during setup: build the `starling` env on a GPU node (step 2).
- `LAMMPS binary not found` or `MISSING wf/cut`: rerun `setup_relax_env.sh`, or put `LMP=/path/to/lmp` in front of the
  submit command (any LAMMPS with the EXTRA-PAIR and MOLECULE packages works).
- `Permission denied` under `/data`: both submit scripts fall back to `~/trust`; use that path in steps 3 to 9.
- A task fails at once on one node: add the node to `--exclude` in `submit_sample.sh` and resubmit that shard.
- Paste the first lines of `logs/sample_<k>.err` or `logs/relax_<k>.err` when asking for help.
