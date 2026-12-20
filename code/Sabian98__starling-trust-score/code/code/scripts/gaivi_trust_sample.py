"""
GAIVI_TRUST, GPU part: STARLING ensembles of one shard of regions.tsv (rows k with k % n_shards == shard), kept as 3D
coordinates and per-sample energies only.

Per region: STARLING generates the ensemble exactly as GAIVI_M3_STARLING (sresp.starling_runner.generate_cached, same
settings) into a temporary .starling file; STARLING's own MDS turns each distance map into 3D coordinates (as
Ensemble.build_ensemble_trajectory, the frames the relaxation starts from); the Mpipi-GG energies of the distance maps
(H, H with steric repulsion capped at 0.5, 1 and 2 kT, clash summaries, sresp.trust.per_sample) are computed on the
node. Only <out>/samples/<name>.npz is kept and the .starling file is deleted, since distance maps would need about
330 GB for the proteome. Finished regions are skipped, so a resubmitted shard resumes. Runs from the stage folder,
which carries a copy of src/sresp.

    python trust_sample.py --regions regions.tsv --settings settings.json --out OUT --shard 0 --n-shards 64 [--limit 2]
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import shutil
import sys
import tempfile
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), 'src'))  # repo layout (scripts/ next to src/)
sys.path.insert(0, os.path.join(HERE, 'src'))                   # stage layout (src/ next to this file)

from sresp import io  # noqa: E402
from sresp.forcefield.mpipi_gg import MpipiGG  # noqa: E402
from sresp.mpipi_system import write_system  # noqa: E402
from sresp.trust import per_sample  # noqa: E402


def reconstruct(maps_nm: np.ndarray, mds: dict) -> np.ndarray:
    """(n, N, 3) coordinates in nm with STARLING's own MDS (as scripts/pilot_reconstruct.py)."""
    import torch
    from starling import utilities
    from starling.structure.coordinates import generate_3d_coordinates_from_distances
    device = str(utilities.check_device(mds['device']))
    with torch.no_grad():
        xyz = generate_3d_coordinates_from_distances(device, mds['batch_size'], mds['num_cpus_mds'],
                                                     mds['num_mds_init'], (maps_nm * 10.0).astype(np.float32),
                                                     progress_bar=False)
    # the function divides by configs.CONVERT_ANGSTROM_TO_NM itself, so its output is already in nm
    return (xyz.cpu().numpy() if hasattr(xyz, 'cpu') else np.asarray(xyz)).astype(np.float32)


def one_region(r: dict, st: dict, out_npz: str, tmp: str) -> str:
    from sresp.starling_runner import generate_cached
    t0 = time.time()
    path = generate_cached(r['name'], r['sequence'], os.path.join(tmp, 'cache'), ionic_strength=st['ionic_strength_mM'],
                           conformations=st['conformations'], steps=st['steps'], sampler=st['sampler'],
                           batch_size=st['batch_size'], device=st['device'], seed=int(r['seed']))
    t_gen = time.time() - t0
    ens = io.load_starling(path)
    if ens.sequence != r['sequence']:
        raise ValueError('STARLING returned a different sequence')
    meta = json.load(open(path[:-len('.starling')] + '.json'))
    t1 = time.time()
    xyz = reconstruct(ens.maps, st['mds'])
    t_mds = time.time() - t1
    sysdir = os.path.join(tmp, 'system')
    write_system(r['sequence'], sysdir, r['name'])
    arr = per_sample(MpipiGG.from_run(sysdir), ens.maps, tuple(st['caps']), st['hot_kT'])
    bonds = np.linalg.norm(np.diff(xyz, axis=1), axis=2)
    np.savez(out_npz + '.tmp.npz', xyz_nm=xyz, **arr, sequence=r['sequence'], seed=int(r['seed']),
             starling_version=meta['starling_version'], torch_version=meta['torch_version'],
             seconds_generate=round(t_gen, 1), seconds_mds=round(t_mds, 1),
             median_bond_map_nm=float(np.median(np.diagonal(ens.maps, 1, 1, 2))),
             median_bond_xyz_nm=float(np.median(bonds)))
    os.replace(out_npz + '.tmp.npz', out_npz)
    return f'ok gen {t_gen:.1f}s mds {t_mds:.1f}s'


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--regions', required=True)
    ap.add_argument('--settings', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--shard', type=int, required=True)
    ap.add_argument('--n-shards', type=int, required=True)
    ap.add_argument('--limit', type=int, default=None, help='only the first N regions of the shard (test)')
    a = ap.parse_args()
    st = json.load(open(a.settings))
    rows = list(csv.DictReader(open(a.regions), delimiter='\t'))
    mine = [r for k, r in enumerate(rows) if k % a.n_shards == a.shard][:a.limit]
    os.makedirs(os.path.join(a.out, 'samples'), exist_ok=True)
    os.makedirs(os.path.join(a.out, 'logs'), exist_ok=True)
    log = open(os.path.join(a.out, 'logs', f'sample_shard{a.shard}.tsv'), 'a')
    print(f'shard {a.shard}/{a.n_shards}: {len(mine)} regions', flush=True)
    for r in mine:
        out_npz = os.path.join(a.out, 'samples', f'{r["name"]}.npz')
        if os.path.exists(out_npz):
            continue
        t0 = time.time()
        tmp = tempfile.mkdtemp(prefix='trust_', dir=os.environ.get('TMPDIR'))
        try:
            status = one_region(r, st, out_npz, tmp)
        except Exception as e:  # keep going; logged, and retried when the shard is resubmitted
            status = f'error: {type(e).__name__}: {e}'
        finally:
            shutil.rmtree(tmp, ignore_errors=True)
        log.write(f'{r["name"]}\t{r["set"]}\t{r["n_residues"]}\t{status}\t{time.time() - t0:.1f}\n')
        log.flush()
        print(f'{r["name"]} {r["set"]} N={r["n_residues"]} {status} total {time.time() - t0:.1f}s', flush=True)


if __name__ == '__main__':
    main()
