"""Observable numerical/coordinate invariants; no FINCHES model downloads or inference."""
import contextlib
import hashlib
import io
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

SCRIPTS = Path(__file__).resolve().parents[2]/'skills/idr-pair-interactions/scripts'
sys.path.insert(0, str(SCRIPTS))
from draw_checkpoints import atomic_json
from finches_batch import main as batch_main, run
from finches_results import coordinate_checks, epsilon_stats, publish, summarize


class Backend:
    # Synthetic fixture with actual NPZ axes, never used as biological evidence.
    identity = {'model': 'Mpipi', 'distribution': 'synthetic-test-only'}

    def __init__(self):
        self.calls = 0

    def score(self, a, b, window, filename, pair):
        self.calls += 1
        half = (window-1)//2
        p1 = np.arange(half+1, len(a)-half+1)
        p2 = np.arange(half+1, len(b)-half+1)
        values = np.full((len(p1), len(p2)), -0.5)
        result = {'epsilon_1_in_2': -2.0, 'epsilon_2_in_1': 1.0,
                  'matrix_mean': -0.5, 'shape': list(values.shape), 'seconds': 0.0}
        if filename:
            filename.parent.mkdir(parents=True, exist_ok=True)
            np.savez(filename, values=values, positions1_local=p1, positions2_local=p2,
                     positions1_protein=p1+pair['start1']-1, positions2_protein=p2+pair['start2']-1)
            result.update(matrix=str(filename.resolve()), matrix_sha256=hashlib.sha256(filename.read_bytes()).hexdigest())
        return result


def plan(n_null=3):
    return {'version': 1, 'seed': 7, 'window': 3, 'n_null': n_null, 'pairs': [
        {'id': 'A__B', 'seq1': 'GQSYGQSY', 'seq2': 'RGRGRGRG', 'start1': 101, 'start2': 201,
         'region_source1': 'synthetic fixture', 'region_source2': 'synthetic fixture'}]}


def coordinates():
    return {'version': 1, 'proteins': {'X': {'sequence': 'ACDEFGHIKLMNPQ', 'source': 'synthetic fixture'}},
            'regions': [{'id': 'r', 'protein_id': 'X', 'start': 3, 'end': 9, 'sequence': 'DEFGHIK'}],
            'claims': [{'id': 'motif', 'protein_id': 'X', 'start': 4, 'end': 6,
                        'sequence': 'EFG', 'within_region': 'r'}]}


class InterpretationTests(unittest.TestCase):
    def test_ties_are_in_both_tails_and_direction_is_not_confidence(self):
        s = epsilon_stats(-2, [-4, -2, -2, 0])
        self.assertEqual((s['n_le'], s['n_ge'], s['n_eq']), (3, 3, 2))
        self.assertEqual((s['fraction_le'], s['fraction_ge']), (0.75, 0.75))
        self.assertEqual(s['raw_scale_meaning'], 'model_attraction')
        # Relative to background can be smaller even while raw epsilon is positive.
        s = epsilon_stats(1, [2, 3, 4])
        self.assertEqual(s['raw_scale_meaning'], 'model_repulsion')
        self.assertLess(s['observed_minus_null_median'], 0)
        self.assertEqual(s['fraction_le'], 0)

    def test_no_nulls_all_ties_zero_and_nonfinite(self):
        self.assertIsNone(epsilon_stats(0, [])['fraction_le'])
        self.assertEqual(epsilon_stats(0, [])['raw_scale_meaning'], 'baseline')
        s = epsilon_stats(-1, [-1]*20)
        self.assertEqual((s['fraction_le'], s['fraction_ge']), (1, 1))
        for bad in [float('nan'), float('inf'), True, '1']:
            with self.assertRaises(ValueError):
                epsilon_stats(bad, [])
            with self.assertRaises(ValueError):
                epsilon_stats(1, [bad])

    def test_coordinate_containment_and_literal_mismatch_are_separate(self):
        c = coordinates()
        self.assertEqual(coordinate_checks(c)['state'], 'passed')
        c['claims'][0].update(start=5, end=7)
        r = coordinate_checks(c)
        self.assertEqual(r['state'], 'failed')
        self.assertEqual(r['checks'][1]['actual_sequence'], 'FGH')
        self.assertTrue(r['checks'][1]['interval_contained'])
        self.assertEqual(r['checks'][1]['literal_match_starts_1based'], [4])
        self.assertEqual(c['claims'][0]['start'], 5)  # no silent relocation
        c['claims'][0].update(start=2, end=4, sequence='CDE')
        self.assertFalse(coordinate_checks(c)['checks'][1]['interval_contained'])

    def test_coordinate_bounds_types_and_duplicate_ids(self):
        for start, end in [(0, 3), (True, 3), (3, 99), (4, 3)]:
            c = coordinates(); c['claims'][0].update(start=start, end=end)
            self.assertEqual(coordinate_checks(c)['state'], 'failed')
        c = coordinates(); c['claims'][0]['id'] = 'r'
        with self.assertRaises(ValueError):
            coordinate_checks(c)

    def make_batch(self, folder, n_null=3):
        backend = Backend()
        with contextlib.redirect_stdout(io.StringIO()):
            run(plan(n_null), folder, backend)
        return backend

    def test_handoff_uses_checkpoints_and_preserves_all_raw_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)/'raw'; backend = self.make_batch(root)
            before = {str(p): p.read_bytes() for p in root.rglob('*') if p.is_file()}
            s = summarize(root)
            self.assertEqual(s['state'], 'completed')
            self.assertEqual(s['pairs'][0]['regions'][0]['end'], 108)
            m = s['pairs'][0]['metrics']
            self.assertEqual(m['epsilon_1_in_2']['raw_scale_meaning'], 'model_attraction')
            self.assertEqual(m['epsilon_2_in_1']['raw_scale_meaning'], 'model_repulsion')
            out = Path(tmp)/'summary'; publish(s, out); publish(s, out)
            manifest = json.loads((out/'manifest.json').read_text())
            for name, sha in manifest['files'].items():
                self.assertEqual(hashlib.sha256((out/name).read_bytes()).hexdigest(), sha)
            self.assertEqual(backend.calls, 4)
            for path, content in before.items():
                self.assertEqual(Path(path).read_bytes(), content)
            # A stale success aggregate cannot mask a missing independent draw.
            null = next(p for p in root.glob('checkpoints/*/*.json')
                        if json.loads(p.read_text())['unit'] == 'null:0')
            null.unlink()
            partial = summarize(root)
            self.assertEqual(partial['state'], 'partial')
            self.assertEqual(partial['pairs'][0]['available_nulls'], 2)
            with self.assertRaisesRegex(ValueError, 'different revision'):
                publish(partial, out)

    def test_bad_checkpoint_and_matrix_do_not_become_success(self):
        for corruption in ['nonfinite', 'identity', 'matrix', 'axes']:
            with self.subTest(corruption=corruption), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp); self.make_batch(root)
                f = next(p for p in root.glob('checkpoints/*/*.json')
                         if json.loads(p.read_text())['unit'] == 'observed')
                d = json.loads(f.read_text())
                if corruption == 'nonfinite':
                    d['result']['epsilon_1_in_2'] = float('nan')
                elif corruption == 'identity':
                    d['identity']['pair']['start1'] = 102
                elif corruption == 'matrix':
                    Path(d['result']['matrix']).write_bytes(b'corrupt')
                else:
                    matrix = Path(d['result']['matrix'])
                    with np.load(matrix) as raw:
                        arrays = {k: raw[k] for k in raw.files}
                    arrays['positions1_protein'] += 1
                    np.savez(matrix, **arrays)
                    d['result']['matrix_sha256'] = hashlib.sha256(matrix.read_bytes()).hexdigest()
                f.write_text(json.dumps(d))
                s = summarize(root)
                self.assertEqual(s['state'], 'partial')
                self.assertFalse(s['pairs'][0]['metrics'])

    def test_no_background_and_unknown_scale(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp); self.make_batch(root, 0)
            s = summarize(root)
            self.assertEqual(s['state'], 'completed')
            self.assertIsNone(s['pairs'][0]['metrics']['epsilon_1_in_2']['fraction_le'])
            frozen = json.loads((root/'plan.json').read_text())
            frozen['backend']['model'] = 'other'
            atomic_json(root/'plan.json', frozen)
            with self.assertRaisesRegex(ValueError, 'raw Mpipi'):
                summarize(root)

    def test_modified_published_files_are_detected(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)/'raw'; self.make_batch(root)
            s = summarize(root); out = Path(tmp)/'summary'; publish(s, out)
            (out/'handoff.md').write_text('changed interpretation')
            with self.assertRaisesRegex(ValueError, 'handoff changed'):
                publish(s, out)

    def test_batch_cli_automatically_publishes_the_numeric_handoff(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp); source = root/'pairs.json'; output = root/'calculation'
            atomic_json(source, plan())
            args = ['finches_batch.py', '--input', str(source), '--output', str(output)]
            with patch('finches_batch.Finches', return_value=Backend()), patch.object(sys, 'argv', args), \
                    contextlib.redirect_stdout(io.StringIO()), self.assertRaises(SystemExit) as end:
                batch_main()
            self.assertEqual(end.exception.code, 0)
            published = list((output/'interpretation').glob('*/manifest.json'))
            self.assertEqual(len(published), 1)
            handoff = json.loads((published[0].parent/'summary.json').read_text())
            self.assertEqual(handoff['state'], 'completed')
            self.assertEqual(handoff['revision'], published[0].parent.name)

    def test_cli_failure_is_nonzero_and_does_not_replace_prior_coordinate_output(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/'input.json'; out = Path(tmp)/'out.json'
            c = coordinates(); c['claims'][0]['start'] = 5
            atomic_json(path, c)
            cmd = [sys.executable, str(SCRIPTS/'finches_results.py'), 'coordinates',
                   '--input', str(path), '--output', str(out)]
            first = subprocess.run(cmd, capture_output=True, text=True)
            self.assertEqual(first.returncode, 3, first.stderr)
            original = out.read_bytes()
            atomic_json(path, coordinates())
            second = subprocess.run(cmd, capture_output=True, text=True)
            self.assertEqual(second.returncode, 2, second.stderr)
            self.assertEqual(out.read_bytes(), original)


if __name__ == '__main__':
    unittest.main()
