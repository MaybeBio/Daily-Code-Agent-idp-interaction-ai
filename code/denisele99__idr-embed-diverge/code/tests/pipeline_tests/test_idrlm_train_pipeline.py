"""CLI orchestration tests; no model training or external service calls."""
import importlib.util
import os
import sys
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock

import pytest


@pytest.fixture
def pipeline():
    root = Path(__file__).resolve().parents[2]
    path = Path(os.environ.get('IDRLM_PIPELINE_SCRIPT', root / 'scripts/run_train_idrlm.py')).resolve()
    assert path.is_file(), f'Pipeline not found: {path}. Set IDRLM_PIPELINE_SCRIPT.'
    spec = importlib.util.spec_from_file_location('train_idrlm_pipeline', path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture
def config_file(tmp_path):
    path = tmp_path / 'training.yaml'
    path.write_text('seed: 42\n', encoding='utf-8')
    return path


def set_cli(monkeypatch, *args):
    monkeypatch.setattr(sys, 'argv', ['train_idrlm.py', *map(str, args)])


def test_valid_config(pipeline, config_file, monkeypatch):
    set_cli(monkeypatch, '--config', config_file)
    assert pipeline.parse_args().config == config_file.resolve()


def test_relative_config(pipeline, config_file, monkeypatch):
    monkeypatch.chdir(config_file.parent)
    set_cli(monkeypatch, '--config', config_file.name)
    assert pipeline.parse_args().config == config_file.resolve()


@pytest.mark.parametrize('case', ['missing_argument', 'missing_file', 'directory'])
def test_invalid_config(pipeline, tmp_path, monkeypatch, capsys, case):
    if case == 'missing_argument':
        set_cli(monkeypatch)
    else:
        path = tmp_path / 'missing.yaml' if case == 'missing_file' else tmp_path
        set_cli(monkeypatch, '--config', path)
    with pytest.raises(SystemExit) as exc:
        pipeline.parse_args()
    assert exc.value.code == 2
    assert '--config' in capsys.readouterr().err


def test_help(pipeline, monkeypatch, capsys):
    set_cli(monkeypatch, '--help')
    with pytest.raises(SystemExit) as exc:
        pipeline.parse_args()
    assert exc.value.code == 0
    assert '--config' in capsys.readouterr().out


@pytest.fixture
def mocked_pipeline(pipeline, config_file, monkeypatch):
    set_cli(monkeypatch, '--config', config_file)
    raw = SimpleNamespace(seed=42, resume_checkpoint_path=None)
    resolved = SimpleNamespace(seed=42, resume_checkpoint_path=None,
                               train_data_path=config_file.parent / 'data.fasta')
    calls = Mock()
    calls.load_training_config.return_value = raw
    calls.resolve_config_paths.return_value = resolved
    calls.train_idrlm.return_value = {'eval_loss': 1.0}
    for name in ('load_training_config', 'resolve_config_paths', 'train_idrlm'):
        monkeypatch.setattr(pipeline, name, getattr(calls, name))
    return calls, raw, resolved


def test_pipeline_execution(pipeline, config_file, mocked_pipeline):
    from unittest.mock import call
    calls, raw, resolved = mocked_pipeline
    pipeline.main()
    assert calls.mock_calls == [
        call.load_training_config(config_file.resolve()),
        call.resolve_config_paths(config=raw, config_path=config_file.resolve(),
            path_keys={'train_data_path', 'model_config_path', 'resume_checkpoint_path',
                       'checkpoint_output_dir', 'final_model_dir'}),
        call.train_idrlm(resolved),
    ]
    assert calls.train_idrlm.call_args.args[0] is resolved


@pytest.mark.parametrize('stage', ['load_training_config', 'resolve_config_paths', 'train_idrlm'])
def test_pipeline_failure(pipeline, mocked_pipeline, stage):
    calls, _, _ = mocked_pipeline
    getattr(calls, stage).side_effect = RuntimeError('test failure')
    with pytest.raises(RuntimeError, match='test failure'):
        pipeline.main()
    if stage != 'train_idrlm':
        calls.train_idrlm.assert_not_called()
    if stage == 'load_training_config':
        calls.resolve_config_paths.assert_not_called()
