#!/usr/bin/env python3
"""Run a resumable GPU CoDropleT batch from FASTA and pair_id/id_1/id_2 TSV."""
import argparse
import csv
import fcntl
import json
import os
from pathlib import Path
import sys
import time

from execution import StageError, cache_artifact, fingerprint, key, read_fasta, run, write_json
from msa import prepare_many

SCRIPTS = Path(__file__).resolve().parent


def _default_resources() -> Path:
    env_val = os.environ.get("PHASEAGENT_CONDENSATE_RESOURCES", "").strip()
    if env_val:
        return Path(env_val)
    return SCRIPTS.parents[2] / "resources" / "execution" / "condensate-tools.json"


def _expand_config_values(value):
    defaults = {
        "PHASEAGENT_HOME": os.environ.get("PHASEAGENT_HOME", str(Path.home() / ".local" / "share" / "phaseagent")),
        "PHASEAGENT_APP_DIR": os.environ.get("PHASEAGENT_APP_DIR", str(SCRIPTS.parents[2])),
    }
    if isinstance(value, str):
        out = value
        for k, v in defaults.items():
            out = out.replace(f"${{{k}}}", v)
        return os.path.expandvars(out)
    if isinstance(value, dict):
        return {k: _expand_config_values(v) for k, v in value.items()}
    if isinstance(value, list):
        return [_expand_config_values(v) for v in value]
    return value


def execute(args):
    config = _expand_config_values(json.loads(args.resources.read_text())['codroplet'])
    if not 1 <= config.get('max_length', 1024) <= 1024 or config.get('threads', 4) < 1 or config.get('recycles', 3) < 0:
        raise StageError('invalid_configuration', 'Invalid model length/thread/recycle settings')
    records = read_fasta(args.fasta)
    with args.pairs.open() as stream:
        pairs = list(csv.DictReader(stream, delimiter='\t'))
    if not pairs or not {'pair_id', 'id_1', 'id_2'} <= set(pairs[0]):
        raise StageError('invalid_input', 'Pair TSV requires pair_id, id_1, id_2')
    if len({r['pair_id'] for r in pairs}) != len(pairs):
        raise StageError('invalid_input', 'Duplicate pair_id')
    needed = {r[s] for r in pairs for s in ('id_1', 'id_2')}
    if needed - set(records):
        raise StageError('invalid_input', f'FASTA missing IDs: {sorted(needed-set(records))}')
    records = {n: s for n, s in records.items() if n in needed}
    args.out.mkdir(parents=True, exist_ok=True)
    args.cache.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    env.update(config.get('environment', {}))
    for name in config.get('unset_environment', []):
        env.pop(name, None)
    threads = config.get('threads', 4)
    python = config['python']  # Preserve venv symlink: never Path.resolve().
    state = {'status': 'running', 'inputs': {'sequences': records, 'pairs': pairs}, 'proteins': {}, 'pairs': {}}
    statefile = args.out / 'status.json'
    if statefile.exists():
        previous = json.loads(statefile.read_text())
        if previous.get('inputs') != state['inputs']:
            raise StageError('input_changed', 'Output belongs to another batch; choose another --out')
    write_json(statefile, state)
    # Locks cover publication and GPU use within this cache, without model polling.
    with (args.cache / '.lock').open('a') as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise StageError('cache_busy', 'Another batch is using this cache') from exc
        allowed = {n: seq for n, seq in records.items() if len(seq) <= config.get('max_length', 1024)}
        for n in records.keys() - allowed.keys():
            state['proteins'][n] = {'status': 'unsupported_length', 'length': len(records[n])}
        if allowed:
            msas, selection = prepare_many(allowed, config['msa'], args.cache / 'msa', python)
            state['msa_selection'] = selection
            for n, failure in selection.get('failures', {}).items():
                state['proteins'][n] = {'status': 'failed', 'stage': 'msa', **failure}
        else:
            msas = {}
        checkpoint_sha = fingerprint(config['checkpoint']) if msas else None
        af2_sha = fingerprint(Path(config['af2_data']) / 'params/params_model_3_ptm.npz') if msas else None
        representations = {}
        for n, seq in allowed.items():
            if n not in msas:
                continue
            internal = 'p' + key(seq)[:20]
            identity = {'sequence': seq, 'msa_sha256': msas[n]['sha256'], 'msa_settings': msas[n]['settings'],
                        'recycles': config.get('recycles', 3), 'af2_sha256': af2_sha,
                        'runtime_id': config['runtime_id'], 'generator_sha256': fingerprint(SCRIPTS / 'generate_representations.py')}
            directory = args.cache / 'representations' / key(identity)
            directory.mkdir(parents=True, exist_ok=True)
            saved = directory / 'cache.json'
            try:
                if saved.exists():
                    rep = json.loads(saved.read_text())
                    if rep['identity'] != identity:
                        raise StageError('cache_changed', f'Changed representation identity: {directory}')
                    # Full array validation happens once in predict_pairs, on use.
                    if not (Path(rep['directory']) / 'representation.json').exists():
                        raise StageError('cache_changed', f'Missing representation: {directory}')
                    rep['reused'] = True
                else:
                    attempt = directory / str(time.time_ns())
                    fasta = directory / 'query.fasta'
                    fasta.write_text(f'>{internal}\n{seq}\n')
                    timing = run([python, SCRIPTS / 'generate_representations.py', '--fasta', fasta,
                                  '--out', attempt, '--af2-data', config['af2_data'], '--msa-mode', 'custom',
                                  '--a3m', msas[n]['path'], '--platform', 'gpu', '--threads', threads,
                                  '--recycles', config.get('recycles', 3)], directory / f'{attempt.name}.log',
                                 config.get('representation_timeout_seconds', 3600), env)
                    rep = {'identity': identity, 'directory': str(attempt.resolve()), 'id': internal,
                           'cache_key': key(identity), 'timing': timing, 'reused': False}
                    write_json(saved, rep)
                representations[n] = rep
                state['proteins'][n] = {'status': 'completed', **rep}
            except StageError as exc:
                state['proteins'][n] = {'status': 'failed', 'code': exc.code, 'error': str(exc)}
            write_json(statefile, state)
        valid = [r for r in pairs if all(n in representations for n in (r['id_1'], r['id_2']))]
        for r in pairs:
            if r not in valid:
                state['pairs'][r['pair_id']] = {'status': 'blocked_input'}
        if valid:
            # Include author's actual padding length in the result cache identity.
            crop = max(len(records[r[s]]) for r in valid for s in ('id_1', 'id_2'))
            pending, identities = [], {}
            for r in valid:
                identity = {'left': representations[r['id_1']]['cache_key'],
                            'right': representations[r['id_2']]['cache_key'], 'crop_size': crop,
                            'checkpoint_sha256': checkpoint_sha, 'runtime_id': config['runtime_id'],
                            'predictor_sha256': fingerprint(SCRIPTS / 'predict_pairs.py')}
                identities[r['pair_id']] = identity
                resultfile = args.cache / 'pairs' / key(identity) / 'result.json'
                if resultfile.exists():
                    result = json.loads(resultfile.read_text())
                    result['profile_file'] = cache_artifact(result['profile_file'], resultfile.parent / 'profiles.pkl', result['profile_sha256'])
                    write_json(resultfile, result)
                    state['pairs'][r['pair_id']] = {**result, 'reused': True}
                else:
                    pending.append(r)
            if pending:
                requested = list(pending)
                if max(len(records[r[s]]) for r in pending for s in ('id_1', 'id_2')) < crop:
                    # One existing pair preserves the author's original padding
                    # context when only shorter, newly added pairs are pending.
                    requested.append(next(r for r in valid if any(len(records[r[s]]) == crop for s in ('id_1', 'id_2'))))
                attempt = args.out / 'predictions' / str(time.time_ns())
                attempt.mkdir(parents=True)
                csvfile = attempt / 'pairs.csv'
                rows = []
                for i, r in enumerate(requested):
                    row = {'raw_id': i}
                    for s in ('1', '2'):
                        n = r['id_' + s]
                        row.update({f'id_{s}': representations[n]['id'], f'len_{s}': len(records[n]),
                                    f'dir_{s}': representations[n]['directory'], f'seq_{s}': records[n]})
                    rows.append(row)
                with csvfile.open('w') as stream:
                    w = csv.DictWriter(stream, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
                try:
                    run([python, SCRIPTS / 'predict_pairs.py', '--csv', csvfile, '--out', attempt / 'native',
                         '--checkpoint', config['checkpoint'], '--platform', 'gpu', '--threads', threads],
                        attempt / 'run.log', config.get('prediction_timeout_seconds', 1800), env)
                    native = json.loads((attempt / 'native/status.json').read_text())
                    profile = attempt / 'native/profiles.pkl'
                    profile_sha = fingerprint(profile)
                    for i, r in enumerate(requested):
                        result = {'status': 'completed', 'score': native['scores'][str(i)],
                                  'identity': identities[r['pair_id']], 'profile_file': str(profile.resolve()),
                                  'profile_raw_id': i, 'profile_sha256': profile_sha,
                                  'score_semantics': 'author sigmoid global co-condensation score; not calibrated probability',
                                  'profile_semantics': native['profile_semantics']}
                        cache_dir = args.cache / 'pairs' / key(result['identity'])
                        result['profile_file'] = cache_artifact(profile, cache_dir / 'profiles.pkl', profile_sha)
                        write_json(cache_dir / 'result.json', result)
                        state['pairs'][r['pair_id']] = {**result, 'reused': False}
                except StageError as exc:
                    for r in pending:
                        state['pairs'][r['pair_id']] = {'status': 'failed', 'code': exc.code, 'error': str(exc)}
        state['status'] = 'completed' if all(r['status'] == 'completed' for r in state['pairs'].values()) else 'partial'
        write_json(statefile, state)
    with (args.out / 'scores.tsv').open('w') as stream:
        w = csv.DictWriter(stream, delimiter='\t', fieldnames=['pair_id', 'id_1', 'id_2', 'score', 'status', 'reused'])
        w.writeheader()
        for r in pairs:
            result = state['pairs'][r['pair_id']]
            w.writerow({**{k: r[k] for k in ('pair_id', 'id_1', 'id_2')},
                        **{k: result.get(k, '') for k in ('score', 'status', 'reused')}})
    return state['status']


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--resources', type=Path, default=_default_resources())
    for name in ('fasta', 'pairs', 'out', 'cache'):
        p.add_argument('--' + name, required=True, type=Path)
    a = p.parse_args()
    a.out = a.out.absolute(); a.cache = a.cache.absolute()
    try:
        a.out.mkdir(parents=True, exist_ok=True)
        with (a.out / '.lock').open('a') as lock:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            status = execute(a)
    except (StageError, OSError, ValueError, KeyError) as exc:
        a.out.mkdir(parents=True, exist_ok=True)
        write_json(a.out / 'failure.json', {'status': 'blocked', 'code': getattr(exc, 'code', 'configuration_or_io_error'), 'error': str(exc)})
        print(json.dumps({'status': 'blocked', 'error': str(exc)}))
        return 1
    (a.out / 'failure.json').unlink(missing_ok=True)
    print(json.dumps({'status': status, 'output': str(a.out)}))
    return 0 if status == 'completed' else 2


if __name__ == '__main__':
    sys.exit(main())
