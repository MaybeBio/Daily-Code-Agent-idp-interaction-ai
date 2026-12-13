"""Prepared MSA backends. No installation or ad-hoc alignment conversion."""
import argparse
import json
import os
from pathlib import Path
import sys
import time

from execution import StageError, fingerprint, key, run, write_json


def validate_a3m(path, sequence):
    records = []
    for line in Path(path).read_text().splitlines():
        if line.startswith('>'):
            records.append('')
        elif line and not line.startswith('#'):
            if not records:
                raise StageError('invalid_msa', 'A3M lacks a query header')
            records[-1] += line.strip()
    if not records or records[0] != sequence:
        raise StageError('invalid_msa', 'A3M query differs from submitted sequence')
    for record in records:
        aligned = ''.join(c for c in record if not c.islower())
        # Match AF2's HHBLITS_AA_TO_ID, including ambiguous homolog residues.
        if len(aligned) != len(sequence) or set(aligned) - set('ABCDEFGHIJKLMNOPQRSTUVWXYZ-'):
            raise StageError('invalid_msa', 'A3M alignment columns/alphabet differ')
    return len(records)


def database_identity(config):
    manifest = Path(config['database_manifest'])
    try:
        db = json.loads(manifest.read_text())
        if db['status'] != 'completed':
            raise StageError('database_unprepared', f'Database restoration is incomplete: {manifest}')
        for name, info in db['files'].items():
            path = manifest.parent / name
            st = path.stat()
            if st.st_size != info['size'] or st.st_mtime_ns != info['mtime_ns']:
                raise StageError('database_changed', f'Database file changed: {path}')
            with path.open('rb'):
                pass
    except PermissionError as exc:
        raise StageError('permission_denied', f'Cannot read database: {exc.filename}') from exc
    except FileNotFoundError as exc:
        raise StageError('database_missing', str(exc)) from exc
    return db


def prepare_one(identifier, sequence, backend, config, cache, python, timeout):
    settings = {'backend': backend}
    if backend == 'local-hhblits':
        db = database_identity(config)
        settings.update(database_id=db['database_id'], hhblits_sha256=fingerprint(config['hhblits']),
                        iterations=config.get('iterations', 2), evalue=config.get('evalue', 0.001))
    else:
        settings.update(host=config.get('host', 'https://api.colabfold.com'), use_env=config.get('use_env', True),
                        database_release=config['database_release'], runtime_id=config['runtime_id'])
    identity = {'sequence': sequence, 'settings': settings, 'adapter_sha256': fingerprint(__file__)}
    directory = cache / key(identity)
    directory.mkdir(parents=True, exist_ok=True)
    done = directory / 'msa.json'
    a3m = directory / 'alignment.a3m'
    if done.exists():
        saved = json.loads(done.read_text())
        if saved.get('identity') != identity or fingerprint(a3m) != saved['sha256']:
            raise StageError('cache_changed', f'MSA cache changed: {directory}')
        return {**saved, 'path': str(a3m), 'reused': True}
    (directory / 'query.fasta').write_text(f'>{identifier}\n{sequence}\n')
    attempts = directory / 'attempts'
    attempts.mkdir(exist_ok=True)
    attempt = attempts / str(time.time_ns())
    attempt.mkdir()
    pending = attempt / 'alignment.a3m'
    if backend == 'local-hhblits':
        command = [config['hhblits'], '-i', directory / 'query.fasta', '-d', db['database_prefix'],
                   '-oa3m', pending, '-o', attempt / 'hits.hhr', '-cpu', str(config.get('threads', 4)),
                   '-n', str(settings['iterations']), '-e', str(settings['evalue'])]
    else:
        command = [python, Path(__file__), '--online-worker', directory / 'query.fasta', pending,
                   settings['host'], str(int(settings['use_env']))]
    timing = run(command, attempt / 'run.log', timeout)
    depth = validate_a3m(pending, sequence)
    pending.replace(a3m)
    result = {'identity': identity, 'settings': settings, 'sha256': fingerprint(a3m),
              'depth': depth, 'timing': timing, 'path': str(a3m.resolve())}
    write_json(done, result)
    return result


def prepare_many(records, config, cache, python):
    backend = config['backend']
    if backend not in ('local-hhblits', 'online'):
        raise StageError('invalid_configuration', 'Choose local-hhblits or online')
    if config.get('attempts', 2) < 1 or config.get('threads', 4) < 1:
        raise StageError('invalid_configuration', 'Attempt and thread counts must be positive')
    deadline = time.monotonic() + config.get('network_budget_seconds', 240)
    results = {}
    failures = {}
    try:
        for name, seq in records.items():
            if backend == 'local-hhblits':
                try:
                    results[name] = prepare_one(name, seq, backend, config, cache, python, config.get('timeout_seconds', 1200))
                except StageError as exc:
                    if exc.code not in ('timeout', 'execution_failed', 'invalid_msa'):
                        raise
                    failures[name] = {'code': exc.code, 'error': str(exc)}
                continue
            for attempt in range(config.get('attempts', 2)):
                remaining = deadline - time.monotonic()
                if remaining <= 0:
                    raise StageError('network_timeout', 'MSA network budget exhausted')
                try:
                    results[name] = prepare_one(name, seq, backend, config, cache, python,
                                               min(config.get('request_timeout_seconds', 90), remaining))
                    break
                except StageError:
                    if attempt + 1 >= config.get('attempts', 2):
                        raise
    except StageError as exc:
        if backend != 'online' or config.get('fallback') != 'local-hhblits':
            raise
        # Restart the *whole* set with one declared backend. Never mix input
        # methods within a comparison batch or silently use single-sequence.
        results = {name: prepare_one(name, seq, 'local-hhblits', config, cache, python,
                                    config.get('timeout_seconds', 1200)) for name, seq in records.items()}
        return results, {'requested': backend, 'actual': 'local-hhblits', 'fallback_reason': str(exc),
                         'fallback_code': exc.code}
    return results, {'requested': backend, 'actual': backend, 'failures': failures}


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--online-worker', nargs=4)
    a = p.parse_args()
    query, out, host, use_env = a.online_worker
    from colabfold.colabfold import run_mmseqs2
    sequence = ''.join(Path(query).read_text().splitlines()[1:])
    a3ms = run_mmseqs2(sequence, str(Path(out).parent / 'service'), use_env=bool(int(use_env)), host_url=host)
    Path(out).write_text(a3ms[0])
