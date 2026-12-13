"""Summarize saved Mpipi batches and check literal sequence coordinates; no model calls."""
import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import statistics

from draw_checkpoints import Checkpoints, atomic_json, canonical, digest, locked


SEMANTICS = {
    'version': 'mpipi-epsilon-baseline-v1',
    'basis': 'references/finches.md; validate the installed frontend before calculation',
    'metric': 'epsilon (not matrix_mean, Kd, free energy or binding probability)',
    'direction': 'negative: model attraction; positive: model repulsion; zero: baseline',
    'baseline': 0,
    'tails': 'count(null <= observed)/n and count(null >= observed)/n; exact ties in both',
    'tail_scope': 'descriptive finite-shuffle fractions, not p-values or confidence',
    'limitations': 'No universal near-zero tolerance, partner cutoff, recruitment direction or client call. '
                   'Different sequence lengths/directions are not affinity rankings. '
                   'A positive epsilon can be smaller than its nulls and remain repulsive on the raw scale.',
}
METRICS = ('epsilon_1_in_2', 'epsilon_2_in_1')


def finite(value):
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
        raise ValueError('Expected a finite numeric score')
    return float(value)


def epsilon_stats(observed, nulls):
    observed = finite(observed)
    nulls = [finite(x) for x in nulls]
    meaning = 'model_attraction' if observed < 0 else 'model_repulsion' if observed > 0 else 'baseline'
    result = {'observed': observed, 'raw_scale_meaning': meaning, 'n': len(nulls),
              'n_le': sum(x <= observed for x in nulls), 'n_ge': sum(x >= observed for x in nulls),
              'n_eq': sum(x == observed for x in nulls)}
    result.update(fraction_le=result['n_le']/len(nulls) if nulls else None,
                  fraction_ge=result['n_ge']/len(nulls) if nulls else None,
                  null_min=min(nulls) if nulls else None, null_max=max(nulls) if nulls else None,
                  null_median=statistics.median(nulls) if nulls else None,
                  observed_minus_null_median=observed-statistics.median(nulls) if nulls else None)
    return result


def coordinate_checks(document):
    """Check 1-based closed intervals against the supplied full sequence, never relocate them."""
    if document.get('version') != 1 or not isinstance(document.get('proteins'), dict):
        raise ValueError('Expected version 1 and a proteins object')
    regions, claims = document.get('regions', []), document.get('claims', [])
    if not isinstance(regions, list) or not isinstance(claims, list) or not (regions or claims):
        raise ValueError('Provide nonempty regions or claims')
    ids = [r['id'] for r in regions + claims]
    if any(not isinstance(x, str) or not x for x in ids) or len(set(ids)) != len(ids):
        raise ValueError('Region/claim ids must be nonempty and unique')
    by_region = {r['id']: r for r in regions}
    rows = []
    for kind, entries in [('region', regions), ('claim', claims)]:
        for r in entries:
            protein = document['proteins'][r['protein_id']]
            seq, expected = protein['sequence'], r['sequence']
            if (not isinstance(seq, str) or not seq or not seq.isalpha() or not seq.isupper()
                    or not isinstance(expected, str) or not expected or not expected.isalpha()
                    or not expected.isupper() or not protein.get('source')):
                raise ValueError('Use uppercase literal sequences and provide their source')
            a, b = r['start'], r['end']
            bounds = type(a) is int and type(b) is int and 1 <= a <= b <= len(seq)
            actual = seq[a-1:b] if bounds else None
            row = {'id': r['id'], 'kind': kind, 'protein_id': r['protein_id'], 'start': a, 'end': b,
                   'source': protein['source'], 'sequence_version': protein.get('version', 'unknown'),
                   'full_sequence_sha256': hashlib.sha256(seq.encode()).hexdigest(),
                   'expected_sequence': expected, 'actual_sequence': actual,
                   'bounds_valid': bounds, 'sequence_matches': bounds and actual == expected}
            problems = []
            if not bounds:
                problems.append('interval_out_of_bounds_or_invalid')
            elif actual != expected:
                problems.append('sequence_mismatch')
            if 'within_region' in r:
                outer = by_region[r['within_region']]
                outer_valid = (type(outer['start']) is int and type(outer['end']) is int
                               and 1 <= outer['start'] <= outer['end'] <= len(seq))
                contained = (bounds and outer_valid and outer['protein_id'] == r['protein_id']
                             and outer['start'] <= a <= b <= outer['end'])
                row.update(within_region=r['within_region'], interval_contained=contained)
                if not contained:
                    problems.append('not_contained_in_declared_region')
            if not row['sequence_matches']:
                row['literal_match_starts_1based'] = [i+1 for i in range(len(seq)-len(expected)+1)
                                                    if seq.startswith(expected, i)]
            row.update(state='failed' if problems else 'passed', problems=problems)
            rows.append(row)
    return {'version': 1, 'input_sha256': digest(document),
            'state': 'passed' if all(r['state'] == 'passed' for r in rows) else 'failed', 'checks': rows,
            'scope': 'Literal sequence/interval consistency only; not motif function or IDR validation.'}


def verify_matrix(result, pair, window):
    import numpy as np
    path = Path(result['matrix'])
    if hashlib.sha256(path.read_bytes()).hexdigest() != result['matrix_sha256']:
        raise ValueError('Observed matrix hash mismatch')
    half = (window-1)//2
    axes = [np.arange(half+1, len(pair[f'seq{i}'])-half+1) for i in (1, 2)]
    with np.load(path, allow_pickle=False) as data:
        values = data['values']
        if (values.shape != tuple(len(x) for x in axes) or list(values.shape) != result['shape']
                or not np.isfinite(values).all()
                or not math.isclose(float(values.mean()), finite(result['matrix_mean']), rel_tol=1e-12, abs_tol=1e-12)):
            raise ValueError('Observed matrix shape/mean/values mismatch')
        for i, axis in enumerate(axes, 1):
            if (not np.array_equal(data[f'positions{i}_local'], axis)
                    or not np.array_equal(data[f'positions{i}_protein'], axis+pair[f'start{i}']-1)):
                raise ValueError('Observed matrix coordinate mismatch')


def summarize(calculation):
    """Read immutable checkpoints, not the possibly stale status.json aggregate."""
    from finches_batch import validate
    root = Path(calculation).resolve()
    frozen = json.loads((root/'plan.json').read_text())
    plan = validate(frozen['plan'])
    if frozen['backend'].get('model') != 'Mpipi' or frozen['numerics'].get('null_shuffle') is not False:
        raise ValueError('This summary contract supports raw Mpipi batches, not other or normalized scales')
    rows, inputs = [], []
    for pair in plan['pairs']:
        identity = {'settings': {k: v for k, v in plan.items() if k != 'pairs'},
                    'backend': frozen['backend'], 'numerics': frozen['numerics'], 'pair': pair}
        store = Checkpoints(root/'checkpoints', identity)
        expected = pair.get('n_null', plan.get('n_null'))
        ready, problems = {}, []
        for unit in ['observed', *[f'null:{i}' for i in range(expected)]]:
            try:
                result = store.read(unit)
                for metric in METRICS:
                    finite(result[metric])
                if unit == 'observed':
                    verify_matrix(result, pair, pair.get('window', plan.get('window', 31)))
                ready[unit] = result
                inputs.append({'pair': pair['id'], 'unit': unit, 'checkpoint_sha256': digest(result)})
            except (OSError, ValueError, KeyError, TypeError) as exc:
                problems.append({'unit': unit, 'error': f'{type(exc).__name__}: {exc}'})
        row = {'id': pair['id'], 'state': 'partial' if problems else 'completed',
               'expected_nulls': expected, 'available_nulls': len([x for x in ready if x != 'observed']),
               'window': pair.get('window', plan.get('window', 31)),
               'regions': [{'chain': i, 'start': pair[f'start{i}'],
                            'end': pair[f'start{i}']+len(pair[f'seq{i}'])-1,
                            'sequence_sha256': hashlib.sha256(pair[f'seq{i}'].encode()).hexdigest(),
                            'source': pair[f'region_source{i}']} for i in (1, 2)],
               'mapping_scope': 'Input offsets and matrix axes checked; full-protein sequence requires coordinate checks.',
               'problems': problems, 'metrics': {}}
        if 'observed' in ready:
            row.update(matrix=ready['observed']['matrix'], matrix_sha256=ready['observed']['matrix_sha256'])
            for metric in METRICS:
                row['metrics'][metric] = epsilon_stats(ready['observed'][metric],
                    [r[metric] for u, r in ready.items() if u != 'observed'])
        rows.append(row)
    content = {'version': 1, 'state': 'completed' if all(r['state'] == 'completed' for r in rows) else 'partial',
               'scope': 'Numerical summary only, not acceptance of the scientific task or partner ranking.',
               'calculation': str(root), 'plan_sha256': digest(frozen), 'backend': frozen['backend'],
               'settings': {k: v for k, v in plan.items() if k != 'pairs'}, 'numerics': frozen['numerics'],
               'semantics': SEMANTICS, 'checkpoint_refs': inputs, 'pairs': rows}
    return {'revision': digest(content), **content}


def publish(summary, output):
    """Publish a versioned handoff; refuse to silently replace a different revision."""
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    fields = ['pair_id', 'state', 'metric', 'observed', 'raw_scale_meaning', 'n', 'expected_nulls',
              'n_le', 'n_ge', 'n_eq', 'fraction_le', 'fraction_ge', 'null_median',
              'observed_minus_null_median', 'revision']
    table = io.StringIO()
    writer = csv.DictWriter(table, fieldnames=fields, delimiter='\t', lineterminator='\n')
    writer.writeheader()
    lines = ['# FINCHES 数值交接', '', f"版本：`{summary['revision']}`；状态：{summary['state']}。", '',
             '负 ε 偏吸引，正 ε 偏排斥；零是基线，没有通用的“接近 +1 无偏好”规则。',
             '两侧比例分别计数 null ≤ observed 和 null ≥ observed，等值进入两侧；不是 p 值或结合置信度。',
             '原始分数方向与相对背景的位置分别解释；较少置乱、扫描选择和多重比较限制仍需说明。', '',
             '| 区段对 | 方向 | ε | 模型含义 | null ≤ 原值 | null ≥ 原值 | 有效/预期置乱 |',
             '| --- | --- | ---: | --- | --- | --- | --- |']
    meanings = {'model_attraction': '偏吸引', 'model_repulsion': '偏排斥', 'baseline': '基线'}
    for pair in summary['pairs']:
        if not pair['metrics']:
            writer.writerow({'pair_id': pair['id'], 'state': pair['state'],
                             'expected_nulls': pair['expected_nulls'], 'revision': summary['revision']})
        for metric, stats in pair['metrics'].items():
            writer.writerow({**{k: v for k, v in stats.items() if k in fields},
                             'pair_id': pair['id'], 'state': pair['state'], 'metric': metric,
                             'expected_nulls': pair['expected_nulls'], 'revision': summary['revision']})
            label = pair['id'].replace('|', '\\|').replace('\n', ' ')
            lines.append(f"| {label} | {metric} | {stats['observed']:.6g} | "
                         f"{meanings[stats['raw_scale_meaning']]} | {stats['n_le']}/{stats['n']} | "
                         f"{stats['n_ge']}/{stats['n']} | {stats['n']}/{pair['expected_nulls']} |")
    lines.extend(['', '零次置乱时尾比例未定义（表中计数为 0/0）；partial 行只描述可读单元，不能当作整批完成。',
                  '本交接不证明直接结合、共同凝聚、选择性招募或 client 身份。坐标还需与完整序列核验。', ''])
    payloads = {'summary.json': canonical(summary)+'\n', 'metrics.tsv': table.getvalue(),
                'handoff.md': '\n'.join(lines)}
    manifest = {'revision': summary['revision'], 'files': {name: hashlib.sha256(text.encode()).hexdigest()
                                                        for name, text in payloads.items()}}
    with locked(output/'summary.lock', unit='summary'):
        if (output/'manifest.json').exists():
            if json.loads((output/'manifest.json').read_text()) != manifest:
                raise ValueError('Output has a different revision; choose a new summary directory')
            if any(not (output/name).is_file() or hashlib.sha256((output/name).read_bytes()).hexdigest() != sha
                   for name, sha in manifest['files'].items()):
                raise ValueError('Published handoff changed; preserve it and choose another output directory')
            return
        # The manifest is the commit marker. Readers must ignore an uncommitted directory.
        for name, text in payloads.items():
            (output/name).write_text(text)
        atomic_json(output/'manifest.json', manifest)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_subparsers(dest='mode', required=True)
    summary = modes.add_parser('summarize')
    summary.add_argument('--calculation', type=Path, required=True)
    summary.add_argument('--output', type=Path, required=True)
    coords = modes.add_parser('coordinates')
    coords.add_argument('--input', type=Path, required=True)
    coords.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    try:
        if args.mode == 'summarize':
            result = summarize(args.calculation)
            publish(result, args.output)
        else:
            result = coordinate_checks(json.loads(args.input.read_text()))
            with locked(args.output.with_suffix(args.output.suffix+'.lock'), unit='coordinates'):
                if args.output.exists() and json.loads(args.output.read_text()) != result:
                    raise ValueError('Coordinate output differs; choose a new output filename')
                atomic_json(args.output, result)
        print(canonical({'state': result['state'], 'output': str(args.output), 'revision': result.get('revision')}))
        return 0 if result['state'] in ('completed', 'passed') else 3
    except (OSError, ValueError, KeyError, TypeError) as exc:
        parser.exit(2, f'{type(exc).__name__}: {exc}\n')


if __name__ == '__main__':
    raise SystemExit(main())
