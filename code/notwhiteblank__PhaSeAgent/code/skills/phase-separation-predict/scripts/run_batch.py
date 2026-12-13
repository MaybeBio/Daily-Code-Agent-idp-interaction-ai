#!/usr/bin/env python3
"""Compute shared PhaSePred features once, then score only complete inputs.

Uses a prepared PhaSePred Python environment. Components run in bounded child
processes; successful per-sequence features survive failures and restarts.
"""
import argparse
import csv
import fcntl
import hashlib
import json
import math
import os
from pathlib import Path
import signal
import subprocess
import sys
import time

BASE = ['Hydropathy', 'FCR', 'IDR', 'LCR', 'PScore', 'PLAAC', 'catGRANULE', 'DeepCoil']
HUMAN = BASE + ['Phos freq', 'DeepPhase']
COMPONENTS = {'native': ['Hydropathy', 'FCR'], 'espritz': ['IDR'], 'seg': ['LCR'],
              'pscore': ['PScore'], 'plaac': ['PLAAC'], 'catgranule': ['catGRANULE'],
              'deepcoil': ['DeepCoil'], 'phosphosite': ['Phos freq'], 'deepphase': ['DeepPhase']}


def digest(path):
    with Path(path).open('rb') as stream:
        if hasattr(hashlib, 'file_digest'):
            return hashlib.file_digest(stream, 'sha256').hexdigest()
        hasher = hashlib.sha256()
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            hasher.update(chunk)
        return hasher.hexdigest()


def key(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True).encode()).hexdigest()


def save(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_suffix('.tmp')
    temp.write_text(json.dumps(value, indent=2, allow_nan=False) + '\n')
    temp.replace(path)


def fasta(path):
    result = {}; current = None
    for line in path.read_text().splitlines():
        if line.startswith('>'):
            current = line[1:].split()[0]
            if current.startswith(('sp|', 'tr|')):
                current = current.split('|')[1]
            if current in result:
                raise ValueError(f'Duplicate FASTA accession: {current}')
            result[current] = ''
        elif line.strip():
            if current is None:
                raise ValueError('Sequence before FASTA header')
            result[current] += line.strip().upper()
    if not result or any(not s or set(s)-set('ACDEFGHIKLMNPQRSTVWY') for s in result.values()):
        raise ValueError('Use nonempty canonical amino-acid sequences')
    return result


def child(config, component, payload, directory):
    for required in config.get('required_files', {}).get(component, []):
        try:
            with Path(required).open('rb'):
                pass
        except OSError as exc:
            raise RuntimeError(f'{component}: prepared resource is unreadable: {required}') from exc
    directory.mkdir(parents=True, exist_ok=True)
    job = directory / f'{component}-{time.time_ns()}'
    inp, out, log = job.with_suffix('.input.json'), job.with_suffix('.output.json'), job.with_suffix('.log')
    save(inp, payload)
    env = os.environ.copy(); env.update(config.get('environment', {}))
    temp = directory / 'tmp'; temp.mkdir(exist_ok=True)
    env.update(TMPDIR=str(temp.resolve()), MPLCONFIGDIR=str((directory / 'matplotlib').resolve()))
    for name in config.get('unset_environment', []):
        env.pop(name, None)
    with log.open('w') as stream:
        proc = subprocess.Popen([config['python'], __file__, '--component-worker', component,
                                 '--input', str(inp), '--output', str(out)],
                                stdout=stream, stderr=subprocess.STDOUT, env=env, start_new_session=True)
        try:
            rc = proc.wait(timeout=config.get('component_timeout_seconds', 900))
        except BaseException as exc:
            os.killpg(proc.pid, signal.SIGTERM)
            try:
                proc.wait(timeout=5)
            except subprocess.TimeoutExpired:
                os.killpg(proc.pid, signal.SIGKILL); proc.wait()
            if isinstance(exc, subprocess.TimeoutExpired):
                raise RuntimeError(f'{component}: timeout; log: {log}') from exc
            raise
    if rc or not out.exists():
        raise RuntimeError(f'{component}: failed with exit {rc}; log: {log}')
    return json.loads(out.read_text())


def worker(component, payload):
    from phasepred import tools
    records = payload['records']
    if component == 'score':
        import pandas as pd
        from phasepred.predictor import load_ensemble, load_single_model, predict_scores
        from phasepred.models import model_dir_is_stale
        root = Path(payload['models_dir']); results = []
        for mode in payload['modes']:
            columns = HUMAN if mode.startswith('h') else BASE
            eligible, blocked = [], []
            for record in records:
                missing = [c for c in columns if record.get(c) is None]
                status = ('ineligible_human_input' if mode.startswith('h') and not record['human_eligible'] else
                          'missing_features' if missing else 'completed')
                if status == 'completed':
                    eligible.append(record)
                else:
                    blocked.append({'UniprotEntry': record['accession'], 'mode': mode, 'status': status,
                                    'missing_features': missing, 'score': None})
            if eligible:
                try:
                    path = root / f'{mode}.joblib'
                    if path.exists():
                        models = [load_single_model(path)]; stale, reason = True, 'legacy model lacks feature-definition tag'
                        model_files = [path]
                    else:
                        models = load_ensemble(root / mode)
                        stale, reason = model_dir_is_stale(root / mode)
                        model_files = sorted((root / mode).glob('8f_model_*.joblib'))
                    model_identity = {str(p.name): digest(p) for p in model_files}
                    frame = pd.DataFrame([{**r, 'UniprotEntry': r['accession']} for r in eligible])
                    predicted = predict_scores(models, frame, columns)
                    for r in predicted.to_dict(orient='records'):
                        score = float(r['score'])
                        results.append({**r, 'score': score if math.isfinite(score) else None,
                                        'mode': mode, 'status': 'completed' if math.isfinite(score) else 'nonfinite_score',
                                        'missing_features': [], 'stale': bool(stale), 'stale_reason': str(reason),
                                        'model_files': model_identity})
                except Exception as exc:
                    results.extend({"UniprotEntry": r["accession"], "mode": mode, "status": "model_failed",
                                    "score": None, "missing_features": [], "error": str(exc)} for r in eligible)
            results.extend(blocked)
        return results
    if component == 'native':
        from phasepred.features import compute_native_features
        return {r['accession']: {k: float(v) for k, v in compute_native_features(r['sequence']).items() if k in BASE} for r in records}
    if component == 'catgranule':
        from catgranule import score_sequence, CatGranuleInputError
        values = {}
        for r in records:
            try:
                values[r['accession']] = float(score_sequence(r['sequence'])['single'])
            except CatGranuleInputError:
                continue
    elif component == 'deepphase':
        values = tools.lookup_deepphase([r['accession'] for r in records])
    else:
        func = tools.compute_phos_freq if component == 'phosphosite' else getattr(tools, 'run_' + component)
        values = func(records)
    column = COMPONENTS[component][0]
    return {n: {column: float(v)} for n, v in values.items() if math.isfinite(float(v))}


MODE_KEYS = {'SaPS': 'SaPS-8fea', 'PdPS': 'PdPS-8fea',
             'hSaPS': 'SaPS-10fea', 'hPdPS': 'PdPS-10fea'}


def lookup_archive(records, modes, archive_dir, cache, allow_web=False):
    """Return archive scores only when every requested mode is complete."""
    try:
        from phasepred_lookup import lookup_many
    except ImportError:
        return {}, {'status': 'unavailable', 'reason': 'phasepred_lookup module not found'}
    try:
        rows = lookup_many(list(records), archive_dir, 'human', cache, allow_web=allow_web)
    except (OSError, ValueError) as exc:
        return {}, {'status': 'failed', 'error': str(exc)}
    covered, mismatched = {}, []
    for row in rows:
        accession = row.get('accession')
        if accession not in records:
            continue
        if row.get('sequence') and row['sequence'] != records[accession]['sequence']:
            mismatched.append(accession)
            continue
        scores = {}
        for mode in modes:
            value = row.get('scores', {}).get(MODE_KEYS[mode])
            if value is not None and math.isfinite(float(value)):
                scores[mode] = float(value)
        if set(scores) == set(modes):
            covered[accession] = scores
    return covered, {'status': 'ok', 'reused': len(covered),
                     'local': len(records) - len(covered),
                     'sequence_mismatch': mismatched}


def _expand_config_values(value):
    defaults = {
        "PHASEAGENT_HOME": os.environ.get("PHASEAGENT_HOME", str(Path.home() / ".local" / "share" / "phaseagent")),
        "PHASEAGENT_APP_DIR": os.environ.get("PHASEAGENT_APP_DIR", str(Path(__file__).resolve().parents[3])),
    }
    if isinstance(value, str):
        out = value
        for key, val in defaults.items():
            out = out.replace(f"${{{key}}}", val)
        return os.path.expandvars(out)
    if isinstance(value, dict):
        return {k: _expand_config_values(v) for k, v in value.items()}
    if isinstance(value, list):
        return [_expand_config_values(v) for v in value]
    return value


def execute(a):
    config = _expand_config_values(json.loads(a.resources.read_text())['phasepred'])
    sequences = fasta(a.fasta)
    modes = a.modes.split(',')
    if not modes or set(modes)-{'SaPS', 'PdPS', 'hSaPS', 'hPdPS'}:
        raise ValueError('Select SaPS,PdPS,hSaPS,hPdPS without spaces')
    human = fasta(a.human_reference) if a.human_reference else {}
    records = {n: {'accession': n, 'sequence': s, 'human_eligible': human.get(n) == s} for n, s in sequences.items()}
    lookup, lookup_info = {}, {'status': 'disabled'}
    if getattr(a, 'lookup', False):
        archive = Path(config.get('web_archive', Path(__file__).resolve().parents[3] / 'PhaSePred/data/raw/external/phasepred_web'))
        lookup, lookup_info = lookup_archive(records, modes, archive, a.cache, allow_web=getattr(a, 'lookup_web', False))
    local_records = [r for n, r in records.items() if n not in lookup]
    for accession in lookup:
        records[accession]['lookup_source'] = 'archive-lookup'
    a.out.mkdir(parents=True, exist_ok=True); a.cache.mkdir(parents=True, exist_ok=True)
    source = Path(config['source_root'])
    context = {'runtime_id': config['runtime_id'], 'adapter': digest(__file__),
               'source': {str(p.relative_to(source)): digest(p) for p in sorted(source.glob('*.py'))},
               'environment': config.get('environment', {})}
    signature = key({'sequences': sequences, 'modes': modes, 'human': human, 'context': context})
    if (a.out / 'status.json').exists() and json.loads((a.out / 'status.json').read_text())['input_key'] != signature:
        raise ValueError('Output belongs to different inputs/settings; use another --out')
    status = {'input_key': signature, 'status': 'running', 'components': {}, 'context': context, 'lookup': lookup_info}
    with (a.cache / '.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        for component, columns in COMPONENTS.items():
            selected = [r for r in local_records if component not in ('phosphosite', 'deepphase') or
                        (r['human_eligible'] and any(m.startswith('h') for m in modes))]
            if not selected:
                continue
            dependency = dict(context)
            binding = config.get('tool_bindings', {}).get(component)
            if binding:
                dependency['tool'] = {str(p): digest(p) for p in map(Path, binding) if p.is_file()}
            dependency['required_files'] = {str(p): digest(p) if p.is_file() else 'missing'
                                            for p in map(Path, config.get('required_files', {}).get(component, []))}
            datafile = config.get('data_files', {}).get(component)
            if datafile:
                dependency['data'] = digest(datafile) if Path(datafile).is_file() else 'missing'
            paths = {}; missing = []
            for r in selected:
                identity = {'accession': r['accession'], 'sequence': r['sequence'], 'component': component, 'dependencies': dependency}
                path = a.cache / component / (key(identity) + '.json'); paths[r['accession']] = path
                if path.exists():
                    r.update(json.loads(path.read_text())['values'])
                else:
                    missing.append({'accession': r['accession'], 'sequence': r['sequence']})
            info = {'reused': len(selected)-len(missing), 'computed': 0}
            if missing:
                # DeepCoil already bounds its in-memory embeddings to four
                # proteins / 4000 residues. Publish after each such group so
                # interruption late in a large study cannot discard earlier work.
                groups = []; group = []; residues = 0
                for record in missing:
                    if component == 'deepcoil' and group and (len(group) >= 4 or residues + len(record['sequence']) > 4000):
                        groups.append(group); group = []; residues = 0
                    group.append(record); residues += len(record['sequence'])
                if group:
                    groups.append(group)
                for group in groups:
                    try:
                        values = child(config, component, {'records': group}, a.out / 'jobs')
                        for n, row in values.items():
                            if n not in paths or any(c not in row or not isinstance(row[c], (int, float)) or not math.isfinite(row[c]) for c in columns):
                                continue
                            records[n].update(row)
                            save(paths[n], {'values': row}); info['computed'] += 1
                    except RuntimeError as exc:
                        info.setdefault('errors', []).append(str(exc))
            info['missing_ids'] = [r['accession'] for r in selected if any(r.get(c) is None for c in columns)]
            status['components'][component] = info
            save(a.out / 'status.json', status)
        save(a.out / 'features.json', list(records.values()))
        model_root = Path(config['models_dir'])
        model_files = []
        for mode in modes:
            model_files.extend((model_root / mode).glob('*'))
            if (model_root / f'{mode}.joblib').is_file():
                model_files.append(model_root / f'{mode}.joblib')
        model_identity = {str(p): digest(p) for p in sorted(set(model_files)) if p.is_file()}
        lookup_results = [{'UniprotEntry': accession, 'mode': mode, 'score': score,
                           'status': 'completed', 'missing_features': [], 'stale': False,
                           'source': 'archive-lookup'}
                          for accession, scores in lookup.items() for mode, score in scores.items()]
        if local_records:
            payload = {'records': local_records, 'modes': modes, 'models_dir': config['models_dir']}
            score_cache = a.cache / 'scores' / (key({'input': payload, 'models': model_identity, 'context': context}) + '.json')
            if score_cache.exists():
                local_results = json.loads(score_cache.read_text())
                status['scores_reused'] = True
            else:
                local_results = child(config, 'score', payload, a.out / 'jobs')
                if all(r['status'] != 'model_failed' for r in local_results):
                    save(score_cache, local_results)
                status['scores_reused'] = False
        else:
            local_results = []
            status['scores_reused'] = True
        results = lookup_results + local_results
        status.update(status='completed' if all(r['status'] == 'completed' for r in results) else 'partial', results=results)
        save(a.out / 'status.json', status)
    with (a.out / 'scores.tsv').open('w') as stream:
        w = csv.DictWriter(stream, delimiter='\t', fieldnames=['UniprotEntry', 'mode', 'score', 'status', 'missing_features', 'stale', 'source'])
        w.writeheader()
        for r in results:
            row = {c: r.get(c, '') for c in w.fieldnames}; row['missing_features'] = ','.join(row['missing_features'])
            row['source'] = row['source'] or 'local-model'
            w.writerow(row)
    return status['status']


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--component-worker', choices=list(COMPONENTS) + ['score'])
    p.add_argument('--input', type=Path); p.add_argument('--output', type=Path)
    for n in ('resources', 'fasta', 'out', 'cache', 'human-reference'):
        p.add_argument('--' + n, type=Path)
    p.add_argument('--modes', default='SaPS,PdPS')
    p.add_argument('--no-lookup', dest='lookup', action='store_false', help='skip the downloaded web archive')
    p.add_argument('--lookup-web', action='store_true', help='allow web API lookup for missing accessions')
    a = p.parse_args()
    if a.component_worker:
        payload = json.loads(a.input.read_text())
        aliases = {}
        if a.component_worker not in ('score', 'phosphosite', 'deepphase'):
            # External tools sanitize FASTA IDs differently. Give them unique,
            # simple names and map results back explicitly; never join by order.
            normalized = []
            for index, r in enumerate(payload['records']):
                alias = f'seq{index}'; aliases[alias] = r['accession']
                normalized.append({**r, 'accession': alias})
            payload['records'] = normalized
        result = worker(a.component_worker, payload)
        if aliases:
            result = {aliases[n]: v for n, v in result.items() if n in aliases}
        save(a.output, result)
        return 0
    if not all((a.fasta, a.out, a.cache)):
        p.error('--fasta, --out, --cache are required')
    if not a.resources:
        env_res = os.environ.get('PHASEAGENT_CONDENSATE_RESOURCES', '').strip()
        a.resources = Path(env_res) if env_res else (Path(__file__).resolve().parents[3] / 'resources/execution/condensate-tools.json')
    a.out = a.out.absolute(); a.cache = a.cache.absolute()
    try:
        a.out.mkdir(parents=True, exist_ok=True)
        with (a.out / '.lock').open('a') as lock:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            result = execute(a)
    except (OSError, ValueError, RuntimeError, KeyError) as exc:
        save(a.out / 'failure.json', {'status': 'blocked', 'error': str(exc)})
        print(json.dumps({'status': 'blocked', 'error': str(exc)})); return 1
    (a.out / 'failure.json').unlink(missing_ok=True)
    print(json.dumps({'status': result, 'output': str(a.out)}))
    return 0 if result == 'completed' else 2


if __name__ == '__main__':
    sys.exit(main())
