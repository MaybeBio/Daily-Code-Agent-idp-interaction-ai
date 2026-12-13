"""Offline tests for IDR-LM training. Run with python -m pytest -v."""
from types import SimpleNamespace
from unittest.mock import Mock

import pytest
import torch
from datasets import Dataset, DatasetDict
from transformers import BertConfig, BertForMaskedLM, BertTokenizer

from idr_diverge.IDR_LM_train import idrlm_train as m


@pytest.fixture
def tokenizer(tmp_path):
    vocab = tmp_path / 'vocab.txt'
    vocab.write_text('\n'.join(['[PAD]', '[UNK]', '[CLS]', '[SEP]', '[MASK]'] + list('ACDEFGHIKLMNPQRSTVWY')) + '\n')
    return BertTokenizer(vocab_file=str(vocab), do_lower_case=False)


@pytest.fixture
def fasta(tmp_path):
    path = tmp_path / 'sample.fasta'
    path.write_text('>id1\nAC\nDE\n>id2\nFGHI\n>id3\nKLMN\n>id4\nPQRS\n>id5\nTVWY\n>id6\nAAAA\n>id7\nCCCC\n>id8\nDDDD\n')
    return path


@pytest.fixture
def config_file(tmp_path, tokenizer):
    path = tmp_path / 'bert_config.json'
    BertConfig(vocab_size=len(tokenizer), hidden_size=16,
               num_hidden_layers=1, num_attention_heads=2,
               intermediate_size=32, max_position_embeddings=32,
               pad_token_id=tokenizer.pad_token_id).to_json_file(str(path))
    return path


# @pytest.fixture
# def training_config(tmp_path, fasta, config_file):
#     return SimpleNamespace(train_data_path=fasta, model_config_path=config_file,
#         resume_checkpoint_path=None, checkpoint_output_dir=tmp_path/'checkpoints',
#         final_model_dir=tmp_path/'final', seed=42, test_size=.25,
#         max_seq_length=8, masked_lm_prob=.5, batch_size=2,
#         num_train_epochs=1, learning_rate=1e-4, no_cuda=True,
#         warmup_proportion=0., wandb_project='test', wandb_run_name='offline')

#set seed and gradient accumulation steps to something different than the default to ensure that they are actually being passed to the training arguments
@pytest.fixture
def training_config(tmp_path, fasta, config_file):
    return SimpleNamespace(
        train_data_path=fasta,
        model_config_path=config_file,
        resume_checkpoint_path=None,
        checkpoint_output_dir=tmp_path / "checkpoints",
        final_model_dir=tmp_path / "final",
        seed=123,
        test_size=0.25,
        max_seq_length=8,
        masked_lm_prob=0.5,
        batch_size=2,
        num_train_epochs=1,
        learning_rate=1e-4,
        no_cuda=True,
        warmup_proportion=0.0,
        gradient_accumulation_steps=2,
        wandb_project="test",
        wandb_run_name="offline"
    )

def test_read_fasta(fasta):
    records = m.read_fasta(fasta)
    assert len(records) == 8
    assert records[0] == {'id': 'id1', 'sequences': 'ACDE'}
    assert records[-1] == {'id': 'id8', 'sequences': 'DDDD'}


def test_load_fasta_as_dataset(fasta):
    ds = m.load_fasta_as_dataset(fasta)
    assert isinstance(ds, Dataset)
    assert len(ds) == 8
    assert set(ds.column_names) == {'id', 'sequences'}
    assert len(set(ds['id'])) == 8


@pytest.mark.parametrize('sequences,length,expected', [
    (['ACD','EF'], 10, [['[CLS]','A','C','D','[SEP]','E','F','[SEP]','[PAD]','[PAD]']]),
    (['ACD','EF'], 6, [['[CLS]','A','C','D','[SEP]','[PAD]'], ['[CLS]','E','F','[SEP]','[PAD]','[PAD]']]),
    (['ACDEFG'], 6, [['[CLS]','A','C','D','E','[SEP]']]),
    (['AC','DE'], 7, [['[CLS]','A','C','[SEP]','D','E','[SEP]']]),
])
def test_combine_sequences(tokenizer, sequences, length, expected):
    result = m.combine_sequences(sequences, tokenizer, length)
    assert result['input_ids'] == [tokenizer.convert_tokens_to_ids(row) for row in expected]
    assert result['attention_mask'] == [[int(t != '[PAD]') for t in row] for row in expected]


def test_tokenize_dataset(tokenizer):
    ds = DatasetDict({'train': Dataset.from_dict({'sequences':['AC','DE']}),
                      'test': Dataset.from_dict({'sequences':['FG']})})
    result = m.tokenize_dataset(ds, tokenizer, 8)
    for split, sequences in [('train',['AC','DE']), ('test',['FG'])]:
        expected = m.combine_sequences(sequences, tokenizer, 8)
        assert result[split][:] == expected
        assert tokenizer.unk_token_id not in result[split][0]['input_ids']


def test_reproducible_split(fasta, tokenizer):
    a = m.load_and_tokenize_dataset(fasta, tokenizer, 42, .25, 8)
    b = m.load_and_tokenize_dataset(fasta, tokenizer, 42, .25, 8)
    observed = []
    for split, count in [('train',6), ('test',2)]:
        assert a[split][:] == b[split][:]
        assert len(a[split]) == count  # four residues per input; two cannot fit
        for row in a[split]:
            tokens = tokenizer.convert_ids_to_tokens(row['input_ids'])
            observed.append(''.join(t for t in tokens if t not in tokenizer.all_special_tokens))
    assert sorted(observed) == sorted(r['sequences'] for r in m.read_fasta(fasta))


def test_initialize_wandb(monkeypatch):
    init = Mock()
    monkeypatch.setattr(m.wandb, 'init', init)
    monkeypatch.delenv('WANDB_LOG_MODEL', raising=False)
    assert m.initialize_wandb('project','run') is init.return_value
    init.assert_called_once_with(project='project', name='run')
    assert m.os.environ['WANDB_LOG_MODEL'] == 'checkpoint'


def test_load_model_random(config_file):
    model = m.load_model(config_file)
    assert isinstance(model, BertForMaskedLM)
    assert model.config.hidden_size == 16
    assert model.config.num_hidden_layers == 1


def test_load_model_checkpoint(config_file, tmp_path):
    original = m.load_model(config_file)
    checkpoint = tmp_path / 'checkpoint'
    original.save_pretrained(checkpoint)
    loaded = m.load_model(config_file, checkpoint)
    for name, tensor in original.state_dict().items():
        torch.testing.assert_close(tensor, loaded.state_dict()[name], rtol=0, atol=0)


def test_build_training_args(training_config):
    args = m.build_training_args(training_config, logging_steps=3)
    assert args.output_dir == str(training_config.checkpoint_output_dir)
    assert args.per_device_train_batch_size == 2
    assert args.per_device_eval_batch_size == 2
    assert args.learning_rate == pytest.approx(1e-4)
    assert args.num_train_epochs == 1
    assert args.logging_steps == 3
    assert args.load_best_model_at_end
    
    assert args.seed == training_config.seed
    assert args.gradient_accumulation_steps == training_config.gradient_accumulation_steps
    assert args.warmup_ratio == training_config.warmup_proportion


def test_validate_valid_dataset():
    m.validate_tokenized_dataset({'train':Dataset.from_dict({'input_ids':[[1]*8]})}, 8)


@pytest.mark.parametrize('rows', [[{'input_ids':[1]*7}], [{'input_ids':[1]*8},{'input_ids':[1]*9}]])
def test_validate_invalid_training_length(rows):
    # Dataset supports column access as used by the production function.
    with pytest.raises(AssertionError):
        m.validate_tokenized_dataset({'train':Dataset.from_list(rows)}, 8)


@pytest.mark.xfail(strict=True, reason='Validation currently ignores the test split')
def test_validate_invalid_test_length():
    ds = DatasetDict({'train':Dataset.from_dict({'input_ids':[[1]*8]}),
                      'test':Dataset.from_dict({'input_ids':[[1]*9]})})
    with pytest.raises((AssertionError, ValueError)):
        m.validate_tokenized_dataset(ds, 8)


@pytest.mark.xfail(strict=True, reason='Missing checkpoint silently initializes random weights')
def test_missing_checkpoint(config_file, tmp_path):
    with pytest.raises(FileNotFoundError):
        m.load_model(config_file, tmp_path/'missing')


def test_train_idrlm(training_config, tokenizer, monkeypatch):
    """Real tiny CPU training; mock only external services and tokenizer download."""
    run = Mock()
    monkeypatch.setattr(m, 'initialize_wandb', Mock(return_value=run))
    monkeypatch.setattr(m.BertTokenizer, 'from_pretrained', Mock(return_value=tokenizer))
    original = m.build_training_args
    def offline_args(config, logging_steps):
        args = original(config, logging_steps)
        args.report_to = []
        args.disable_tqdm = True
        return args
    monkeypatch.setattr(m, 'build_training_args', offline_args)
    torch.manual_seed(42)
    result = m.train_idrlm(training_config)
    assert 'eval_loss' in result
    assert torch.isfinite(torch.tensor(result['eval_loss']))
    output = training_config.final_model_dir
    assert (output/'config.json').is_file()
    assert (output/'vocab.txt').is_file()
    assert any((output/name).is_file() for name in ['model.safetensors','pytorch_model.bin'])
    restored = BertForMaskedLM.from_pretrained(str(output))
    assert restored.config.hidden_size == 16
    run.finish.assert_called_once()


def test_wandb_cleanup_on_failure(training_config, monkeypatch):
    run = Mock()
    monkeypatch.setattr(m, 'initialize_wandb', Mock(return_value=run))
    monkeypatch.setattr(m.BertTokenizer, 'from_pretrained', Mock(side_effect=RuntimeError('tokenizer failure')))
    with pytest.raises(RuntimeError, match='tokenizer failure'):
        m.train_idrlm(training_config)
    run.finish.assert_called_once()

