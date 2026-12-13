"""Behavioral tests for recovery, bounded execution and consistent MSA inputs."""
import argparse
import hashlib
import importlib.util
import io
import json
from pathlib import Path
import sys
import tarfile
import tempfile
import time
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'skills/codroplet-predict/scripts'))
from execution import StageError, cache_artifact, run, read_fasta
from msa import validate_a3m, prepare_many, database_identity


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec); spec.loader.exec_module(module)
    return module


restore = load('restore_database', ROOT / 'skills/codroplet-predict/scripts/prepare_hhsuite_database.py')
codroplet = load('codroplet_batch', ROOT / 'skills/codroplet-predict/scripts/run_batch.py')
phasepred = load('phasepred_batch', ROOT / 'skills/phase-separation-predict/scripts/run_batch.py')


class ToolchainTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(); self.root = Path(self.tmp.name)

    def tearDown(self):
        self.tmp.cleanup()

    def archive(self, bad=False):
        archive = self.root / 'db.tar'; files = {'test' + s: b'public database fixture\n' for s in restore.SUFFIXES}
        sums = ''.join(f'{hashlib.md5(data).hexdigest()}  {name}\n' for name, data in files.items())
        if bad:
            sums = sums.replace(hashlib.md5(next(iter(files.values()))).hexdigest(), '0'*32)
        files['test.md5sums'] = sums.encode()
        with tarfile.open(archive, 'w') as tar:
            for name, data in files.items():
                info = tarfile.TarInfo(name); info.mode = 0o600; info.uid = 65534; info.size = len(data)
                tar.addfile(info, io.BytesIO(data))
        return archive

    def test_restore_resumes_partial_and_owns_readable_files_without_touching_archive(self):
        archive = self.archive(); original = archive.read_bytes()
        out = self.root / 'restored'; out.mkdir()
        (out / 'test_a3m.ffdata.partial').write_bytes(b'public ')
        state = restore.restore(archive, out, 'test')
        self.assertEqual(state['status'], 'completed')
        self.assertEqual((out / 'test_a3m.ffdata').stat().st_mode & 0o777, 0o644)
        self.assertEqual((out / 'test_a3m.ffdata').read_bytes(), b'public database fixture\n')
        mtime = (out / 'test_a3m.ffdata').stat().st_mtime_ns
        restore.restore(archive, out, 'test')
        self.assertEqual(mtime, (out / 'test_a3m.ffdata').stat().st_mtime_ns)
        self.assertEqual(archive.read_bytes(), original)

    def test_restore_bad_checksum_never_publishes_database(self):
        out = self.root / 'restored'
        with self.assertRaisesRegex(ValueError, 'checksum'):
            restore.restore(self.archive(bad=True), out, 'test')
        self.assertFalse((out / 'test_a3m.ffdata').exists())
        self.assertNotEqual(json.loads((out / 'database.json').read_text())['status'], 'completed')

    def test_alignment_preserves_query_and_alignment_columns(self):
        path = self.root / 'a.a3m'; path.write_text('>q\nACD\n>hit\nAcC-\n')
        self.assertEqual(validate_a3m(path, 'ACD'), 2)
        with self.assertRaisesRegex(StageError, 'query differs'):
            validate_a3m(path, 'AAA')
        path.write_text('>q\nACD\n>hit\nAC\n')
        with self.assertRaisesRegex(StageError, 'columns'):
            validate_a3m(path, 'ACD')

    def test_timeout_is_bounded_and_preserves_log(self):
        start = time.monotonic(); log = self.root / 'timeout.log'
        with self.assertRaises(StageError) as context:
            run([sys.executable, '-u', '-c', 'import time; print("started"); time.sleep(20)'], log, 0.2)
        self.assertEqual(context.exception.code, 'timeout')
        self.assertLess(time.monotonic()-start, 3)
        self.assertIn('started', log.read_text())

    def test_cached_artifact_survives_removal_of_previous_task_output(self):
        source = self.root/'task-output'; source.write_bytes(b'local prediction artifact')
        expected = hashlib.sha256(source.read_bytes()).hexdigest()
        target = self.root/'cache/profile'
        cached = cache_artifact(source, target, expected)
        source.unlink()
        self.assertEqual(cache_artifact(source, target, expected), cached)
        target.write_bytes(b'changed')
        with self.assertRaisesRegex(StageError, 'Cached artifact changed'):
            cache_artifact(source, target, expected)

    def test_fallback_rebuilds_entire_batch_instead_of_mixing_methods(self):
        seen = []
        def prepare(name, seq, backend, *args):
            seen.append((name, backend))
            if name == 'b' and backend == 'online':
                raise StageError('timeout', 'service timeout')
            return {'settings': {'backend': backend}}
        config = {'backend': 'online', 'attempts': 1, 'fallback': 'local-hhblits'}
        with patch('msa.prepare_one', prepare):
            results, selection = prepare_many({'a': 'AC', 'b': 'AD'}, config, self.root, sys.executable)
        self.assertEqual({r['settings']['backend'] for r in results.values()}, {'local-hhblits'})
        self.assertEqual(selection['fallback_code'], 'timeout')
        self.assertIn(('a', 'local-hhblits'), seen)

    def test_no_undeclared_fallback_or_retry_after_budget(self):
        with patch('msa.prepare_one') as prepare:
            with self.assertRaises(StageError):
                prepare_many({'a': 'AC'}, {'backend': 'online', 'network_budget_seconds': 0}, self.root, sys.executable)
            prepare.assert_not_called()

    def test_database_access_failure_is_reported_before_search(self):
        db = self.root / 'database.json'
        db.write_text(json.dumps({'status': 'completed', 'files': {'missing.ffdata': {'size': 1, 'mtime_ns': 1}}}))
        with self.assertRaises(StageError) as context:
            database_identity({'database_manifest': str(db)})
        self.assertEqual(context.exception.code, 'database_missing')

    def test_duplicate_identity_is_not_silently_dropped(self):
        path = self.root / 'input.fasta'; path.write_text('>same\nAC\n>same\nAD\n')
        with self.assertRaises(StageError):
            read_fasta(path)
        with self.assertRaises(ValueError):
            phasepred.fasta(path)

    def test_unsupported_length_is_reported_without_launching_or_reading_weights(self):
        resource = self.root / 'resources.json'
        resource.write_text(json.dumps({'codroplet': {'python': 'unused', 'msa': {}, 'threads': 1}}))
        seq = self.root / 'input.fasta'; seq.write_text('>long\n' + 'A'*1025 + '\n')
        pairs = self.root / 'pairs.tsv'; pairs.write_text('pair_id\tid_1\tid_2\npair\tlong\tlong\n')
        args = argparse.Namespace(resources=resource, fasta=seq, pairs=pairs, out=self.root/'out', cache=self.root/'cache')
        with patch.object(codroplet, 'prepare_many') as msa, patch.object(codroplet, 'run') as model:
            self.assertEqual(codroplet.execute(args), 'partial')
            msa.assert_not_called(); model.assert_not_called()
        saved = json.loads((args.out/'status.json').read_text())
        self.assertEqual(saved['proteins']['long']['status'], 'unsupported_length')
        original = (args.out/'status.json').read_text()
        seq.write_text('>long\nACD\n')
        with self.assertRaisesRegex(StageError, 'another batch'):
            codroplet.execute(args)
        self.assertEqual((args.out/'status.json').read_text(), original)

    def test_feature_cache_survives_component_failure_and_reuses_zero(self):
        root = self.root; source = root / 'source'; source.mkdir()
        resource = root / 'resources.json'
        resource.write_text(json.dumps({'phasepred': {'source_root': str(source), 'runtime_id': 'test', 'models_dir': 'unused'}}))
        seq = root / 'input.fasta'; seq.write_text('>a\nACD\n')
        args = argparse.Namespace(resources=resource, fasta=seq, human_reference=None, modes='SaPS', out=root/'out', cache=root/'cache')
        calls = []
        def compute(config, component, payload, directory):
            calls.append(component)
            if component == 'score':
                row = payload['records'][0]
                missing = [c for c in phasepred.BASE if c not in row]
                return [{'UniprotEntry': 'a', 'mode': 'SaPS', 'score': None, 'status': 'missing_features', 'missing_features': missing}]
            if component == 'deepcoil':
                raise RuntimeError('tool unavailable')
            return {'a': {c: 0.0 for c in phasepred.COMPONENTS[component]}}
        with patch.object(phasepred, 'child', compute):
            self.assertEqual(phasepred.execute(args), 'partial')
            calls.clear()
            self.assertEqual(phasepred.execute(args), 'partial')
        self.assertEqual(calls, ['deepcoil'])
        features = json.loads((root/'out/features.json').read_text())[0]
        self.assertEqual(features['IDR'], 0.0)
        self.assertNotIn('DeepCoil', features)

    def test_deepcoil_group_failure_preserves_completed_groups(self):
        source = self.root/'source'; source.mkdir()
        resource = self.root/'resources.json'
        resource.write_text(json.dumps({'phasepred': {'source_root': str(source), 'runtime_id': 'test', 'models_dir': 'unused'}}))
        seq = self.root/'input.fasta'; seq.write_text(''.join(f'>a{i}\nACD\n' for i in range(6)))
        args = argparse.Namespace(resources=resource, fasta=seq, human_reference=None, modes='SaPS', out=self.root/'out', cache=self.root/'cache')
        deep_groups = []
        def compute(config, component, payload, directory):
            if component == 'score':
                return [{'UniprotEntry': r['accession'], 'mode': 'SaPS', 'score': None,
                         'status': 'missing_features', 'missing_features': ['DeepCoil']}
                        for r in payload['records']]
            if component == 'deepcoil':
                names = [r['accession'] for r in payload['records']]; deep_groups.append(names)
                if 'a4' in names:
                    raise RuntimeError('last group failed')
            return {r['accession']: {c: 0.0 for c in phasepred.COMPONENTS[component]} for r in payload['records']}
        with patch.object(phasepred, 'child', compute):
            phasepred.execute(args); phasepred.execute(args)
        self.assertEqual([len(g) for g in deep_groups], [4, 2, 2])
        self.assertEqual(deep_groups[-1], ['a4', 'a5'])


if __name__ == '__main__':
    unittest.main()
