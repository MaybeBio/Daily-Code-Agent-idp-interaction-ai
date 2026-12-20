"""
GAIVI_TRUST, CPU part: relax the STARLING frames of one shard of regions.tsv in Mpipi-GG, with the recipe that fixed
STARLING in GAIVI_FIX/relax (per frame: minimisation of at most 200 steps with displacement capped at 0.1 A, then
10 ps of Langevin dynamics at 300 K, 20 fs steps, damping 5 ps).

Per region with a finished <samples>/<name>.npz (default <out>/samples): the Mpipi-GG system (sresp.mpipi_system), relax.in (system plus
sresp.trust.RELAX_TAIL) and frames.dump go to a temporary folder, LAMMPS relaxes every frame, and the relaxed frames
are scored on the node (Rg and the same per-sample energies as the raw samples). Only <out>/relaxed/<name>.npz is kept
(rg, H, Hcap1, clash summaries for the minimised and the relaxed frames, and the relaxed coordinates in nm as float32);
the dumps are deleted. A frame that makes LAMMPS stop is kept as NaN (listed in failed_frames) and the run restarts
after it, so one bad frame no longer costs the region. Regions without samples yet are logged as missing and done on resubmission; finished ones are
skipped.

    python trust_relax.py --regions regions.tsv --settings settings.json --out OUT --shard 0 --n-shards 500 [--limit 1]
LAMMPS: $LMP if set, else lmp (or lmp_serial) on PATH.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), 'src'))  # repo layout (scripts/ next to src/)
sys.path.insert(0, os.path.join(HERE, 'src'))                   # stage layout (src/ next to this file)

from sresp import io  # noqa: E402
from sresp.forcefield.mpipi_gg import MpipiGG, _read_seq_dat  # noqa: E402
from sresp.mpipi_system import write_system  # noqa: E402
from sresp.trust import RELAX_TAIL, per_sample, read_dump, unwrap, write_dump  # noqa: E402

CHUNK = 50  # frames per distance-map batch (keeps memory under about 1 GB for 380 residues)


def lammps() -> str:
    """$LMP if set, else the lmp of the active Python env (the trust_relax conda env), else lmp on PATH.

    The env's own binary comes before PATH on purpose: on GAIVI a personal LAMMPS build earlier on PATH (7 Feb 2024)
    left the compressed bonds of long STARLING frames unrelaxed and blew up, whereas conda-forge LAMMPS
    (22 Jul 2025) minimizes them properly."""
    env_lmp = os.path.join(sys.prefix, 'bin', 'lmp')
    exe = os.environ.get('LMP') or (env_lmp if os.path.exists(env_lmp) else None) or shutil.which('lmp') \
        or shutil.which('lmp_serial')
    if not exe:
        raise RuntimeError('no LAMMPS: set LMP or activate the trust_relax env')
    return exe


def score_frames(ff: MpipiGG, xyz_A: np.ndarray, box_A: float, caps, hot_kT) -> dict:
    xyz_nm = unwrap(xyz_A, box_A) * 0.1
    parts = [per_sample(ff, io.distance_maps(xyz_nm[a:a + CHUNK]), caps, hot_kT) for a in range(0, len(xyz_nm), CHUNK)]
    out = {k: np.concatenate([p[k] for p in parts]) for k in parts[0]}
    out['xyz_nm'] = xyz_nm.astype(np.float32)
    return out


def _n_frames(path: str) -> int:
    return open(path).read().count('ITEM: TIMESTEP') if os.path.exists(path) else 0


def one_region(name: str, seq: str, samples: str, out_npz: str, tmp: str, st: dict, lmp: str) -> str:
    """Relax every frame; a frame that makes LAMMPS stop is recorded as failed (NaN) and the run restarts after it."""
    r = st['relax']
    xyz_nm = np.load(samples)['xyz_nm'].astype(np.float64)
    n = len(xyz_nm)
    write_system(seq, tmp, name)
    _, _, _, box_A = _read_seq_dat(os.path.join(tmp, 'seq.dat'))
    system = open(os.path.join(tmp, 'run.in')).read()
    # MDS frames are centred near the origin; shift into the box before wrapping
    write_dump(os.path.join(tmp, 'frames.dump'), xyz_nm * 10.0 + box_A / 2.0, box_A)
    t0, k0, seg, failed, parts, version = time.time(), 1, 0, [], {'min': [], 'md': []}, ''
    while k0 <= n:
        files = {'min': f'relaxed_min_{seg}.dump', 'md': f'relaxed_md_{seg}.dump'}
        tail = RELAX_TAIL.format(timestep=r['timestep_fs'], dmax=r['dmax_A'], seed=r['seed'], k0=k0, n=n,
                                 ftol=r['ftol'], maxiter=r['maxiter'], maxeval=r['maxeval'], T=r['temperature_K'],
                                 damp=r['damp_fs'], md_steps=r['md_steps'], min_dump=files['min'],
                                 md_dump=files['md'])
        open(os.path.join(tmp, 'relax.in'), 'w').write(system + tail)
        log = f'log.relax.{seg}'
        p = subprocess.run([lmp, '-in', 'relax.in', '-log', log, '-screen', 'none'], cwd=tmp,
                           capture_output=True, text=True)
        if not version and os.path.exists(os.path.join(tmp, log)):
            version = open(os.path.join(tmp, log)).readline().strip()
        m = _n_frames(os.path.join(tmp, files['md']))  # frames finished in this segment
        for v in ('min', 'md'):
            if m:
                xyz_A, L = read_dump(os.path.join(tmp, files[v]))
                parts[v].append((k0, xyz_A[:m], L))
        if p.returncode == 0:
            if m != n - k0 + 1:
                raise RuntimeError(f'segment from frame {k0} wrote {m} of {n - k0 + 1} frames')
            break
        bad = k0 + m
        failed.append(bad)
        if len(failed) > st['relax'].get('max_failed_frames', 20):
            tail_log = open(os.path.join(tmp, log)).read()[-400:] if os.path.exists(os.path.join(tmp, log)) else ''
            raise RuntimeError(f'more than {len(failed) - 1} frames failed (LAMMPS exit {p.returncode}): {tail_log}')
        k0, seg = bad + 1, seg + 1
    t_lmp = time.time() - t0
    ff = MpipiGG.from_run(tmp)
    res = {}
    for v in ('min', 'md'):
        full = None
        for start, xyz_A, L in parts[v]:
            s = score_frames(ff, xyz_A, L, tuple(st['caps']), st['hot_kT'])
            if full is None:
                full = {k: np.full((n,) + val.shape[1:], np.nan, dtype=val.dtype) for k, val in s.items()}
            for k, val in s.items():
                full[k][start - 1:start - 1 + len(val)] = val
        for k, val in full.items():
            if v == 'md' or k != 'xyz_nm':
                res[f'{k}_{v}'] = val
    np.savez(out_npz + '.tmp.npz', **res, seconds_lammps=round(t_lmp, 1), n_frames=n,
             failed_frames=np.array(failed, dtype=int), lammps_version=version)
    os.replace(out_npz + '.tmp.npz', out_npz)
    return (f'ok lammps {t_lmp:.1f}s ({1000 * t_lmp / n:.0f} ms/frame), {len(failed)} failed frames'
            + (f' {failed}' if failed else ''))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--regions', required=True)
    ap.add_argument('--settings', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--shard', type=int, required=True)
    ap.add_argument('--n-shards', type=int, required=True)
    ap.add_argument('--limit', type=int, default=None, help='only the first N regions of the shard (test)')
    ap.add_argument('--samples', default=None, help='folder of the part 1 sample files (default <out>/samples)')
    a = ap.parse_args()
    st = json.load(open(a.settings))
    lmp = lammps()
    sdir = a.samples or os.path.join(a.out, 'samples')
    rows = list(csv.DictReader(open(a.regions), delimiter='\t'))
    mine = [r for k, r in enumerate(rows) if k % a.n_shards == a.shard][:a.limit]
    os.makedirs(os.path.join(a.out, 'relaxed'), exist_ok=True)
    os.makedirs(os.path.join(a.out, 'logs'), exist_ok=True)
    log = open(os.path.join(a.out, 'logs', f'relax_shard{a.shard}.tsv'), 'a')
    print(f'shard {a.shard}/{a.n_shards}: {len(mine)} regions, LAMMPS {lmp}', flush=True)
    for r in mine:
        samples = os.path.join(sdir, f'{r["name"]}.npz')
        out_npz = os.path.join(a.out, 'relaxed', f'{r["name"]}.npz')
        if os.path.exists(out_npz):
            continue
        t0 = time.time()
        if not os.path.exists(samples):
            status = 'missing samples'
        else:
            tmp = tempfile.mkdtemp(prefix='relax_', dir=os.environ.get('TMPDIR'))
            try:
                status = one_region(r['name'], r['sequence'], samples, out_npz, tmp, st, lmp)
            except Exception as e:  # keep going; logged, and retried when the shard is resubmitted
                status = f'error: {type(e).__name__}: {e}'
            finally:
                shutil.rmtree(tmp, ignore_errors=True)
        log.write(f'{r["name"]}\t{r["set"]}\t{r["n_residues"]}\t{status}\t{time.time() - t0:.1f}\n')
        log.flush()
        print(f'{r["name"]} {r["set"]} N={r["n_residues"]} {status} total {time.time() - t0:.1f}s', flush=True)


if __name__ == '__main__':
    main()
