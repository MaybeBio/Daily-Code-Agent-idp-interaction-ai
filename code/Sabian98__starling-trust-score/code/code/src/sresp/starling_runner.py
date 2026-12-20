"""
STARLING generation at matched conditions, cached on disk.

Cache key = sequence name, ionic strength, number of samples, steps, sampler, package version and
seed, all in the file name; a JSON sidecar keeps the sequence and settings. Ensembles are saved
uncompressed: compress=True rounds maps to 0.1 Angstrom in float16, which distorts energies near
the repulsive wall.
"""
from __future__ import annotations

import json
import os
import time


def cache_name(name: str, ionic_strength: float, conformations: int, steps: int, sampler: str,
               version: str, seed: int) -> str:
    return (f'{name}_I{int(ionic_strength)}mM_n{conformations}_s{steps}_{sampler}'
            f'_v{version}_seed{seed}')


def generate_cached(name: str, sequence: str, cache_dir: str, *, ionic_strength: float = 150,
                    conformations: int = 200, steps: int = 30, sampler: str = 'ddim',
                    batch_size: int = 100, device: str | None = None, seed: int = 0,
                    constraint=None, tag: str = '') -> str:
    """
    Path of the cached .starling file for these settings; generates it if missing. With a guidance constraint, `tag`
    (no dots) names it in the file, so guided and unguided ensembles never share a cache entry.
    """
    import numpy as np
    import torch
    import starling
    from starling import generate

    if constraint is not None and not tag:
        raise ValueError('a guided ensemble needs a tag for its cache name')
    os.makedirs(cache_dir, exist_ok=True)
    stem = os.path.join(cache_dir, cache_name(name, ionic_strength, conformations, steps, sampler,
                                              starling.__version__, seed) + (f'_{tag}' if tag else ''))
    path = stem + '.starling'
    if os.path.exists(path):
        return path
    torch.manual_seed(seed)
    np.random.seed(seed)
    t0 = time.time()
    ens = generate(sequence, conformations=conformations, ionic_strength=ionic_strength,
                   steps=steps, sampler=sampler, batch_size=min(batch_size, conformations),
                   device=device, return_single_ensemble=True, show_progress_bar=False,
                   show_per_step_progress_bar=False, constraint=constraint)
    seconds = time.time() - t0
    # save() strips anything after the last dot, so pass the full name (the version has dots)
    ens.save(path, compress=False, reduce_precision=False, verbose=False)
    if not os.path.exists(path):
        raise RuntimeError(f'STARLING did not write {path}')
    with open(stem + '.json', 'w') as fh:
        json.dump({'name': name, 'sequence': sequence, 'ionic_strength_mM': ionic_strength,
                   'conformations': conformations, 'steps': steps, 'sampler': sampler,
                   'batch_size': batch_size, 'device': device, 'seed': seed,
                   'starling_version': starling.__version__, 'torch_version': torch.__version__,
                   'seconds': round(seconds, 1), 'tag': tag,
                   'constraint': type(constraint).__name__ if constraint is not None else None},
                  fh, indent=2)
    return path
