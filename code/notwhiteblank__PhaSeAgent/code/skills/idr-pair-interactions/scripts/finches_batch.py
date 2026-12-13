"""Resumable numerical FINCHES batches. Scientific pair selection stays with the researcher."""
import argparse
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import tempfile
import time

from draw_checkpoints import Checkpoints, CheckpointBusy, atomic_json, canonical, digest, locked, shuffled_pair


def validate(plan):
    if plan.get('version') != 1 or not isinstance(plan.get('pairs'), list) or not plan['pairs']:
        raise ValueError('Expected version 1 and a nonempty pairs list')
    names = []
    for pair in plan['pairs']:
        names.append(pair['id'])
        if not isinstance(pair['id'], str) or not pair['id']:
            raise ValueError('Each pair needs a nonempty id')
        for key in ['seq1', 'seq2']:
            if not isinstance(pair[key], str) or not pair[key] or set(pair[key]) - set('ACDEFGHIKLMNPQRSTVWY'):
                raise ValueError(f'{pair["id"]}: unresolved amino acids in {key}')
        w = pair.get('window', plan.get('window', 31))
        n = pair.get('n_null', plan.get('n_null'))
        if type(w) is not int or w < 1 or w % 2 != 1 or min(len(pair['seq1']), len(pair['seq2'])) < w:
            raise ValueError(f'{pair["id"]}: invalid odd window for input lengths')
        if type(n) is not int or n < 0:
            raise ValueError('Explicit nonnegative n_null is required; the runner sets no scientific budget')
        for key in ['start1', 'start2']:
            if type(pair.get(key)) is not int or pair[key] < 1:
                raise ValueError(f'{pair["id"]}: original-protein {key} is required')
        if not pair.get('region_source1') or not pair.get('region_source2'):
            raise ValueError('Both continuous region sources are required; the runner does not establish IDR eligibility')
    if len(set(names)) != len(names):
        raise ValueError('Pair ids must be unique')
    if type(plan.get('seed')) is not int:
        raise ValueError('Explicit integer seed is required')
    return plan


class Finches:
    def __init__(self, plan):
        import finches
        from finches import Mpipi_frontend
        # Record installed source/data identity, including local compatibility patches.
        root = Path(finches.__file__).resolve().parent
        files = sorted(p for p in root.rglob('*') if p.is_file() and
                       '__pycache__' not in p.parts and p.suffix in {'.py', '.so', '.pickle', '.pkl', '.npy', '.npz'})
        h = hashlib.sha256()
        for p in files:
            h.update(str(p.relative_to(root)).encode()); h.update(p.read_bytes())
        self.identity = {'model': 'Mpipi', 'distribution': importlib.metadata.version('finches'),
                         'reported_version': getattr(finches, '__version__', None), 'installed_sha256': h.hexdigest()}
        self.model = Mpipi_frontend(salt=plan.get('salt_M', 0.150), dielectric=plan.get('dielectric', 80.0))

    def score(self, seq1, seq2, window, matrix_file, pair):
        import numpy as np
        # In this frontend, these flags affect returned display profiles only.
        # Re-predicting disorder for every shuffle does not change numerical intermaps.
        (values, p1, p2), _, _ = self.model.intermolecular_idr_matrix(
            seq1, seq2, window_size=window, use_cython=True,
            use_aliphatic_weighting=True, use_charge_weighting=True,
            disorder_1=False, disorder_2=False, null_shuffle=False)
        half = (window - 1) // 2
        if (values.shape != (len(seq1)-window+1, len(seq2)-window+1) or
                not np.array_equal(p1, np.arange(half+1, len(seq1)-half+1)) or
                not np.array_equal(p2, np.arange(half+1, len(seq2)-half+1)) or
                not np.isfinite(values).all()):
            raise ValueError('Unexpected matrix values, shape or coordinate convention')
        result = {'epsilon_1_in_2': float(self.model.epsilon(seq1, seq2)),
                  'epsilon_2_in_1': float(self.model.epsilon(seq2, seq1)),
                  'matrix_mean': float(values.mean()), 'shape': list(values.shape)}
        if matrix_file is not None:
            matrix_file.parent.mkdir(parents=True, exist_ok=True)
            with tempfile.NamedTemporaryFile(dir=matrix_file.parent, suffix='.npz', delete=False) as f:
                tmp = Path(f.name)
                try:
                    np.savez_compressed(f, values=values, positions1_local=p1, positions2_local=p2,
                                        positions1_protein=p1+pair['start1']-1,
                                        positions2_protein=p2+pair['start2']-1)
                    f.flush(); os.fsync(f.fileno())
                    os.replace(tmp, matrix_file)
                finally:
                    tmp.unlink(missing_ok=True)
            result.update(matrix=str(matrix_file.resolve()), matrix_sha256=hashlib.sha256(matrix_file.read_bytes()).hexdigest())
        return result


def run(plan, output, backend):
    validate(plan)
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    frozen = {'plan': plan, 'backend': backend.identity,
              'numerics': {'disorder_1': False, 'disorder_2': False, 'null_shuffle': False,
                           'use_cython': True, 'use_aliphatic_weighting': True, 'use_charge_weighting': True}}
    with locked(output/'plan.lock', unit='plan'):
        if (output/'plan.json').exists() and json.loads((output/'plan.json').read_text()) != frozen:
            raise ValueError('Output belongs to different inputs/model/settings; choose another output directory')
        atomic_json(output/'plan.json', frozen)
    errors, busy, specs = [], [], []

    def event(row):
        row = {'at': time.time(), **row}
        fd = os.open(output/'progress.jsonl', os.O_WRONLY | os.O_CREAT | os.O_APPEND, 0o600)
        try:
            os.write(fd, (canonical(row)+'\n').encode())
        finally:
            os.close(fd)
        print(canonical(row), flush=True)

    for pair in plan['pairs']:
        identity = {'settings': {k: v for k, v in plan.items() if k != 'pairs'},
                    'backend': backend.identity, 'numerics': frozen['numerics'], 'pair': pair}
        store = Checkpoints(output/'checkpoints', identity)
        units = ['observed', *[f'null:{i}' for i in range(pair.get('n_null', plan.get('n_null')))]]
        specs.append((pair, store, units))
        window = pair.get('window', plan.get('window', 31))
        for unit in units:
            reused = store.filename(unit).exists()
            try:
                def compute():
                    t0 = time.monotonic()
                    event({'pair': pair['id'], 'unit': unit, 'state': 'started'})
                    a, b = ((pair['seq1'], pair['seq2']) if unit == 'observed' else shuffled_pair(
                        pair['seq1'], pair['seq2'], identity=identity, seed=plan['seed'], draw=int(unit.split(':')[1])))
                    f = store.directory/'observed.npz' if unit == 'observed' else None
                    return {**backend.score(a, b, window, f, pair), 'seconds': time.monotonic()-t0}
                result = store.compute(unit, compute)
                if unit == 'observed':
                    f = Path(result['matrix'])
                    if not f.is_file() or hashlib.sha256(f.read_bytes()).hexdigest() != result['matrix_sha256']:
                        raise ValueError('Observed checkpoint matrix missing/changed; no silent reuse')
                event({'pair': pair['id'], 'unit': unit, 'state': 'reused' if reused else 'completed',
                       'seconds': result['seconds']})
            except CheckpointBusy as exc:
                row = {'pair': pair['id'], 'unit': unit, **exc.as_dict()}
                busy.append(row); event(row)
            except Exception as exc:
                row = {'pair': pair['id'], 'unit': unit, 'state': 'failed', 'error': f'{type(exc).__name__}: {exc}'}
                errors.append(row); event(row)
    # Re-read under one aggregation lock, so a concurrent worker cannot replace a newer snapshot.
    try:
        with locked(output/'status.lock', unit='aggregate'):
            rows = []
            for pair, store, units in specs:
                ready, missing = [], []
                for unit in units:
                    try:
                        result = store.read(unit)
                        if unit == 'observed' and (not Path(result['matrix']).is_file() or
                            hashlib.sha256(Path(result['matrix']).read_bytes()).hexdigest() != result['matrix_sha256']):
                            raise ValueError('Observed matrix missing/changed')
                        ready.append({'unit': unit, 'result': result})
                    except (OSError, ValueError, KeyError):
                        missing.append(unit)
                rows.append({'id': pair['id'], 'state': 'completed' if not missing else 'partial',
                             'expected': len(units), 'completed': len(ready), 'missing': missing,
                             'results': ready})
            state = 'completed' if all(r['state'] == 'completed' for r in rows) else 'partial'
            summary = {'state': state, 'updatedAt': int(time.time()*1000), 'pairs': rows, 'errors': errors, 'busy': busy}
            atomic_json(output/'status.json', summary)
            event({'state': state, 'expected': sum(r['expected'] for r in rows),
                   'completed': sum(r['completed'] for r in rows)})
            return summary
    except CheckpointBusy as exc:
        event(exc.as_dict())
        return {'state': 'partial', 'busy': [exc.as_dict()]}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input', required=True, type=Path)
    p.add_argument('--output', required=True, type=Path)
    p.add_argument('--plan-only', action='store_true')
    a = p.parse_args()
    plan = validate(json.loads(a.input.read_text()))
    if a.plan_only:
        print(canonical({'pairs': len(plan['pairs']), 'units': sum(1+x.get('n_null', plan.get('n_null')) for x in plan['pairs'])}))
        return
    summary = run(plan, a.output, Finches(plan))
    if summary['state'] == 'completed':
        from finches_results import summarize, publish
        handoff = summarize(a.output)
        destination = a.output/'interpretation'/handoff['revision']
        publish(handoff, destination)
        print(canonical({'state': handoff['state'], 'interpretation': str(destination),
                         'revision': handoff['revision']}), flush=True)
        if handoff['state'] != 'completed':
            raise SystemExit(3)
    raise SystemExit(0 if summary['state'] == 'completed' else 3)


if __name__ == '__main__':
    main()
