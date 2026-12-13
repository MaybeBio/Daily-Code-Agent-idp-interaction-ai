"""ESM pipeline tests without downloading weights or requiring a GPU.
Set ESM_MODULE to the module's import path if different from the default.
"""
import importlib
import os
from unittest.mock import Mock

import h5py
import numpy as np
import pandas as pd
import pytest
import torch

@pytest.fixture
def m(monkeypatch):
    hub = Mock(
        side_effect=AssertionError("Unexpected real model loading")
    )
    monkeypatch.setattr(torch.hub, "load", hub)

    module = importlib.import_module(
        os.getenv("ESM_MODULE", "idr_diverge.embed.esm_embed")
    )

    original_get_esm_model = module.get_esm_model
    original_get_esm_model.cache_clear()

    yield module

    original_get_esm_model.cache_clear()

# @pytest.fixture
# def m(monkeypatch):
#     hub = Mock(side_effect=AssertionError('Unexpected real model loading'))
#     monkeypatch.setattr(torch.hub, 'load', hub)
#     module = importlib.import_module(os.getenv('ESM_MODULE', 'idr_diverge.embed.esm_embed'))
#     module.get_esm_model.cache_clear()
#     yield module
#     module.get_esm_model.cache_clear()


@pytest.fixture
def fasta(tmp_path):
    path = tmp_path / 'input.fasta'
    path.write_text('>p1 description\nAC-\nD\n>p2\nEF\n>p3\nGHIK\n')
    return path


def test_read_fasta(m, fasta):
    records = m.read_fasta(fasta)
    assert [r.name for r in records] == ['p1', 'p2', 'p3']
    assert [str(r.seq) for r in records] == ['ACD', 'EF', 'GHIK']


def test_single_file(m, fasta):
    assert len(m.load_fasta_sequences(str(fasta))) == 3


@pytest.mark.parametrize('as_string', [False, True])
def test_directory_filter(m, tmp_path, as_string):
    for i, suffix in enumerate(['.fasta', '.FA', '.faa', '.fas']):
        (tmp_path / f'p{i}{suffix}').write_text(f'>p{i}\nAC\n')
    (tmp_path / 'ignore.txt').write_text('>ignored\nAC\n')
    (tmp_path / 'folder.fa').mkdir()
    records = m.load_fasta_sequences(str(tmp_path) if as_string else tmp_path, True)
    assert sorted(r.name for r in records) == ['p0', 'p1', 'p2', 'p3']


def test_model_cached_gpu_branch(m, monkeypatch):
    model, alphabet = Mock(), Mock()
    model.eval.return_value = model
    converter = alphabet.get_batch_converter.return_value
    load = Mock(return_value=(model, alphabet))
    monkeypatch.setattr(torch.hub, 'load', load)
    monkeypatch.setattr(torch.cuda, 'is_available', lambda: True)
    assert m.get_esm_model() == (model, converter)
    assert m.get_esm_model() == (model, converter)
    load.assert_called_once_with('facebookresearch/esm:main', m.ESM_MODEL_NAME)
    model.eval.assert_called_once_with()
    model.to.assert_called_once_with('cuda')
    alphabet.get_batch_converter.assert_called_once_with()


def test_model_cached_cpu_branch(m, monkeypatch):
    model, alphabet = Mock(), Mock()
    model.eval.return_value = model
    load = Mock(return_value=(model, alphabet))
    freeze, optimize = Mock(), Mock()
    monkeypatch.setattr(torch.hub, 'load', load)
    monkeypatch.setattr(torch.cuda, 'is_available', lambda: False)
    monkeypatch.setattr(torch._C, '_jit_set_profiling_mode', Mock())
    monkeypatch.setattr(torch, 'set_num_threads', Mock())
    monkeypatch.setattr(torch.jit, 'freeze', freeze)
    monkeypatch.setattr(torch.jit, 'optimize_for_inference', optimize)
    assert m.get_esm_model()[0] is optimize.return_value
    assert m.get_esm_model()[0] is optimize.return_value
    load.assert_called_once()
    freeze.assert_called_once_with(model)
    optimize.assert_called_once_with(freeze.return_value)


def test_residue_embeddings(m, monkeypatch):
    tokens = torch.tensor([[0, 1, 2, 3, 4]])
    values = torch.arange(5 * m.ESM_EMBED_DIM, dtype=torch.float32).reshape(1, 5, -1)
    converter = Mock(return_value=(['protein'], ['ACD'], tokens))
    def model(input_tokens, repr_layers):
        assert not torch.is_grad_enabled()
        assert input_tokens is tokens
        assert repr_layers == [33]
        return {'representations': {33: values}}
    monkeypatch.setattr(m, 'get_esm_model', lambda: (model, converter))
    monkeypatch.setattr(torch.cuda, 'is_available', lambda: False)
    actual = m.embed_sequence_residue_level('ACD')
    assert actual.shape == (3, 1280)
    np.testing.assert_array_equal(actual, values[0, 1:4].numpy())
    converter.assert_called_once_with([('protein', 'ACD')])


@pytest.mark.parametrize('length,limit,sizes', [(4, 4, [4]), (5, 4, [2, 3]), (11, 4, [3, 4, 4]), (1023, 1022, [511, 512]), (2200, 1022, [733, 733, 734])])
def test_chunking(m, monkeypatch, length, limit, sizes):
    seq = ('ACDEFGHIKLMNPQRSTVWY' * (length // 20 + 1))[:length]
    chunks = []
    def embed(s):
        chunks.append(s)
        return np.array([[ord(c)] for c in s], dtype=np.float32)
    monkeypatch.setattr(m, 'embed_sequence_residue_level', embed)
    actual = m.embed_long_sequence(seq, limit)
    assert list(map(len, chunks)) == sizes
    assert ''.join(chunks) == seq
    np.testing.assert_array_equal(actual[:, 0], [ord(c) for c in seq])


def test_mean_pooling(m, monkeypatch):
    monkeypatch.setattr(m, 'embed_long_sequence', lambda s: np.array([[1, 2], [3, 8], [8, 2]], dtype=np.float32))
    np.testing.assert_allclose(m.get_sequence_embedding('ACD'), [4, 4])


def test_output_paths(m, monkeypatch, tmp_path):
    monkeypatch.setattr(m, 'OUTPUT_DIR', tmp_path / 'default')
    assert m.resolve_output_path('sample', '.csv') == tmp_path / 'default/sample.csv'
    assert (tmp_path / 'default').is_dir()
    custom = tmp_path / 'nested/other/sample'
    assert m.resolve_output_path(custom, '.h5') == custom.with_suffix('.h5')
    assert custom.parent.is_dir()


@pytest.mark.parametrize('items,size,expected', [([], 2, []), ([1], 2, [(0, [1])]), ([1,2,3,4,5], 2, [(0,[1,2]),(2,[3,4]),(4,[5])])])
def test_batches(m, items, size, expected):
    assert list(m.iter_batches(items, size)) == expected


def test_csv_hdf5_equivalence_and_overwrite(m, monkeypatch, fasta, tmp_path):
    monkeypatch.setattr(m, 'BATCH_SIZE', 2)
    def residue_embed(s):
        return np.array([[ord(c), i] for i, c in enumerate(s)], dtype=np.float32)
    monkeypatch.setattr(m, 'embed_sequence_residue_level', residue_embed)
    monkeypatch.setattr(m, 'ESM_EMBED_DIM', 2)
    expected = np.array([[200/3, 1], [69.5, .5], [73, 1.5]], dtype=np.float32)
    # G,H,I,K have ASCII values 71,72,73,75 (mean 72.75).
    expected[2,0] = 72.75
    for _ in range(2):
        csv = m.get_esm_embeddings_csv(fasta, tmp_path / 'nested/result')
        h5 = m.get_esm_embeddings_hdf5(fasta, tmp_path / 'nested/result')
        frame = pd.read_csv(csv, header=None, index_col=0)
        assert frame.index.tolist() == ['p1', 'p2', 'p3']
        np.testing.assert_allclose(frame.to_numpy(), expected, rtol=1e-6)
        with h5py.File(h5, 'r') as f:
            assert f['ids'].asstr()[:].tolist() == ['p1', 'p2', 'p3']
            assert f['embeddings'].shape == (3, 2)
            assert f['embeddings'].dtype == np.float32
            np.testing.assert_allclose(f['embeddings'][:], expected, rtol=1e-6)
            np.testing.assert_allclose(f['embeddings'][:], frame.to_numpy(), rtol=1e-6)
