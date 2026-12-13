"""CPU-only tests for the IDR-LM embedding pipeline."""
import pytest
import torch
import numpy as np
import pandas as pd
from types import SimpleNamespace
from transformers import BertConfig, BertModel, BertTokenizer
from idr_diverge.IDR_LM_train import idrlm_embed


@pytest.fixture
def training_config():
    return SimpleNamespace(batch_size=2, max_seq_length=8, model_config_path=None)


@pytest.fixture
def tokenizer(tmp_path):
    vocab = ['[PAD]', '[UNK]', '[CLS]', '[SEP]', '[MASK]', *list('ACDEFGHIKLMNPQRSTVWY')]
    path = tmp_path / 'vocab.txt'
    path.write_text('\n'.join(vocab))
    return BertTokenizer(vocab_file=str(path), do_lower_case=False)


@pytest.fixture
def model(tokenizer):
    torch.manual_seed(42)
    config = BertConfig(vocab_size=len(tokenizer), hidden_size=16,
                        num_hidden_layers=2, num_attention_heads=2,
                        intermediate_size=32, max_position_embeddings=32,
                        output_hidden_states=True)
    return BertModel(config).eval()


def test_load_file_2_data(tmp_path):
    path = tmp_path / 'test.fasta'
    path.write_text('>protein_1\nACDEFG\n>protein_2\nMNPQRST\n')
    assert idrlm_embed.load_file_2_data(path) == [
        ['>protein_1', 'ACDEFG'], ['>protein_2', 'MNPQRST']]


def test_convert_sequences_to_inputs(tokenizer):
    inputs = idrlm_embed.convert_sequences_to_inputs(['ACD'], tokenizer, 8)
    assert len(inputs) == 1
    ids, mask = inputs[0]
    expected = tokenizer.convert_tokens_to_ids(
        ['[CLS]', 'A', 'C', 'D', '[SEP]', '[PAD]', '[PAD]', '[PAD]'])
    np.testing.assert_array_equal(ids, expected)
    np.testing.assert_array_equal(mask, [1, 1, 1, 1, 1, 0, 0, 0])


@pytest.mark.parametrize('sequence, expected_chunks', [
    ('A', 1), ('ACDEFG', 1), ('ACDEFGH', 2),
    ('ACDEFGHIKLMN', 2), ('ACDEFGHIKLMNP', 3)])
def test_sequence_splitting(tokenizer, sequence, expected_chunks):
    inputs = idrlm_embed.convert_sequences_to_inputs([sequence], tokenizer, 8)
    assert len(inputs) == expected_chunks
    assert sum(int(mask.sum()) - 2 for _, mask in inputs) == len(sequence)


def test_embedding_shape(tokenizer, model, training_config):
    sequences = ['ACD', 'ACDEFG', 'ACDEFGHIKLMNP']
    inputs = idrlm_embed.convert_sequences_to_inputs(sequences, tokenizer, training_config.max_seq_length)
    embeddings = idrlm_embed.get_encoding_from_model(sequences, inputs, model, training_config)
    assert len(embeddings) == len(sequences)
    for embedding in embeddings:
        assert isinstance(embedding, np.ndarray)
        assert embedding.shape == (model.config.hidden_size,)
        assert np.isfinite(embedding).all()


@pytest.mark.parametrize('sequence', ['A', 'ACD', 'ACDEFG', 'ACDEFGH', 'ACDEFGHIKLMN', 'ACDEFGHIKLMNP'])
def test_mean_pooling(tokenizer, model, training_config, sequence):
    inputs = idrlm_embed.convert_sequences_to_inputs([sequence], tokenizer, training_config.max_seq_length)
    actual = idrlm_embed.get_encoding_from_model([sequence], inputs, model, training_config)[0]
    residues = []
    with torch.no_grad():
        for ids, mask in inputs:
            ids = torch.tensor(ids).long().unsqueeze(0)
            mask = torch.tensor(mask).long().unsqueeze(0)
            hidden = model(input_ids=ids, attention_mask=mask).hidden_states[-1][0]
            residues.append(hidden[mask[0].bool()][1:-1].cpu().numpy())
    all_residues = np.concatenate(residues, axis=0)
    assert len(all_residues) == len(sequence)
    np.testing.assert_allclose(actual, all_residues.mean(axis=0), rtol=1e-5, atol=1e-6)


def test_load_random_model(tmp_path, model):
    path = tmp_path / 'bert_config.json'
    model.config.to_json_file(str(path))
    loaded = idrlm_embed.load_idrlm_model(model_checkpoint_path=None, model_config_path=path, device='cpu')
    assert loaded.config.hidden_size == 16
    assert loaded.config.output_hidden_states
    assert not loaded.training
    assert next(loaded.parameters()).device.type == 'cpu'


def test_load_pretrained_model(tmp_path, model):
    path = tmp_path / 'checkpoint'
    model.save_pretrained(str(path))
    loaded = idrlm_embed.load_idrlm_model(model_checkpoint_path=path, device='cpu')
    assert not loaded.training
    for name, param in model.state_dict().items():
        torch.testing.assert_close(param, loaded.state_dict()[name])


def test_generate_embeddings(tmp_path, monkeypatch, tokenizer, model, training_config):
    calls = []
    def mock_load_model(*args, **kwargs):
        calls.append(1)
        return model
    monkeypatch.setattr(idrlm_embed, 'load_idrlm_model', mock_load_model)
    monkeypatch.setattr(idrlm_embed.BertTokenizer, 'from_pretrained', lambda *args, **kwargs: tokenizer)
    data = [(f'>protein_{i}', 'ACDEFGH') for i in range(101)]
    idrlm_embed.generate_embeddings(data=data, encoding_path=tmp_path,
        model_checkpoint_path=None, training_config=training_config, out_name='test_embeddings')
    path = tmp_path / 'test_embeddings.csv'
    assert path.exists()
    df = pd.read_csv(path, header=None)
    assert df.shape == (101, 17)
    assert df.iloc[:, 0].is_unique
    assert df.iloc[:, 0].tolist() == [f'protein_{i}' for i in range(101)]
    assert np.isfinite(df.iloc[:, 1:].to_numpy()).all()
    assert len(calls) == 1


def test_generate_embeddings_rerun(tmp_path, monkeypatch, tokenizer, model, training_config):
    """Fails if rerunning appends duplicate rows instead of overwriting."""
    monkeypatch.setattr(idrlm_embed, 'load_idrlm_model', lambda *args, **kwargs: model)
    monkeypatch.setattr(idrlm_embed.BertTokenizer, 'from_pretrained', lambda *args, **kwargs: tokenizer)
    data = [('>protein_1', 'ACDEFG'), ('>protein_2', 'MNPQRS')]
    for _ in range(2):
        idrlm_embed.generate_embeddings(data=data, encoding_path=tmp_path,
            model_checkpoint_path=None, training_config=training_config, out_name='test_embeddings')
    df = pd.read_csv(tmp_path / 'test_embeddings.csv', header=None)
    assert len(df) == len(data)
    assert df.iloc[:, 0].is_unique
