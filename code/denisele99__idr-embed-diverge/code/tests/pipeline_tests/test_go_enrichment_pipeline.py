"""Integration tests for the GO enrichment CLI.
Set GO_PIPELINE_SCRIPT to the repository-relative path of the pipeline script.
Run: python -m pytest tests/test_go_enrichment_pipeline.py -v
"""
import ast
import importlib.util
import math
import os
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import pytest
import yaml


@pytest.fixture
def pipeline():
    path = Path(os.environ.get('GO_PIPELINE_SCRIPT', 'scripts/run_go_enrichment.py'))
    if not path.is_file():
        pytest.fail(f'Pipeline not found: {path}. Set GO_PIPELINE_SCRIPT to its path.')
    spec = importlib.util.spec_from_file_location('go_pipeline_under_test', path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture
def inputs(tmp_path):
    ids = [f'P{i:05d}_IDR_1_30' for i in range(20)]
    # Query is unannotated; its five nearest neighbours share one GO term.
    angles = [0, .01, .02, .03, .04, .05] + list(np.linspace(1, 2, 14))
    embeddings = pd.DataFrame([[i, math.cos(a), math.sin(a)] for i, a in zip(ids, angles)])
    embeddings.to_csv(tmp_path / 'embeddings.csv', header=False, index=False)
    pd.DataFrame({'Entry': [f'P{i:05d}' for i in range(1, 6)],
                  'Gene Ontology IDs': ['GO:0000001'] * 5}).to_csv(tmp_path / 'go.tsv', sep='\t', index=False)
    hits = [ids[0], ids[1], ids[1], *ids[2:6], ids[6]]
    pd.DataFrame([(ids[0], h) for h in hits]).to_csv(tmp_path / 'blast.tsv', sep='\t', header=False, index=False)
    config = dict(go_annotations='go.tsv', target_embeddings='embeddings.csv',
                  target_blast_output='blast.tsv', output='results/go.csv',
                  query_ids=ids[0], query_all=False, k=5, alpha=.05, search_method='knn')
    return tmp_path, ids, config


def run_pipeline(pipeline, inputs, monkeypatch, mode, extra=(), **updates):
    root, ids, config = inputs
    config = dict(config, search_method=mode, **{})
    config.update(updates)
    config_path = root / 'config.yaml'
    config_path.write_text(yaml.safe_dump(config))
    monkeypatch.setattr(sys, 'argv', ['pipeline', '--config', str(config_path), *extra])
    pipeline.main()
    output = root / config['output']
    if '--output' in extra:
        output = Path(extra[extra.index('--output') + 1])
    assert output.is_file()
    df = pd.read_csv(output, index_col=0)
    assert df.index.name == 'query_id'
    assert df.index.is_unique
    for col in ('term_adj_p', 'term_counts'):
        df[col] = df[col].map(ast.literal_eval)
    return df


def assert_enriched(df, query):
    assert list(df.index) == [query]
    assert df.loc[query, 'term_counts'] == {'GO:0000001': '5/5'}
    assert df.loc[query, 'term_adj_p'] == pytest.approx({'GO:0000001': 1 / math.comb(20, 5)})


@pytest.mark.parametrize('mode', ['knn', 'BLAST'])
def test_known_enrichment(pipeline, inputs, monkeypatch, mode):
    df = run_pipeline(pipeline, inputs, monkeypatch, mode)
    assert_enriched(df, inputs[1][0])


def test_random_pipeline(pipeline, inputs, monkeypatch):
    _, ids, _ = inputs
    df = run_pipeline(pipeline, inputs, monkeypatch, 'RANDOM')
    # Independently reproduce the default seeded sample, then compute the
    # hypergeometric upper tail without using the enrichment implementation.
    sample = np.random.default_rng(42).choice(ids[1:], size=5, replace=False)
    count = len(set(sample) & set(ids[1:6]))
    p = sum(math.comb(5, j) * math.comb(15, 5-j) for j in range(count, 6)) / math.comb(20, 5)
    assert list(df.index) == [ids[0]]
    expected = {'GO:0000001': p} if p < .05 else {}
    assert df.iloc[0]['term_adj_p'] == pytest.approx(expected)
    assert df.iloc[0]['term_counts'] == ({'GO:0000001': f'{count}/5'} if expected else {})
    again = run_pipeline(pipeline, inputs, monkeypatch, 'RANDOM')
    pd.testing.assert_frame_equal(df, again)


def test_cli_overrides(pipeline, inputs, monkeypatch):
    root, ids, _ = inputs
    out = root / 'override' / 'result.csv'
    df = run_pipeline(pipeline, inputs, monkeypatch, 'RANDOM',
                      extra=('--search_method', 'knn', '--query_ids', ids[0], '--k', '5', '--alpha', '.05', '--output', str(out)),
                      k=1, alpha=1e-10, query_ids=ids[6])
    assert_enriched(df, ids[0])
    assert not (root / 'results/go.csv').exists()


def test_all_queries(pipeline, inputs, monkeypatch):
    df = run_pipeline(pipeline, inputs, monkeypatch, 'RANDOM', query_ids=None)
    assert set(df.index) == set(inputs[1])
    assert len(df) == len(inputs[1])
    for pvals, counts in zip(df.term_adj_p, df.term_counts):
        assert set(pvals) == set(counts)
        assert all(0 <= p < .05 for p in pvals.values())
        for count in counts.values():
            study, background = map(int, count.split('/'))
            assert 0 < study <= min(5, background)
            assert background == 5


@pytest.mark.xfail(reason='BLAST --dataset currently overrides embedding background', strict=True)
def test_blast_dataset_override(pipeline, inputs, monkeypatch):
    df = run_pipeline(pipeline, inputs, monkeypatch, 'BLAST', extra=('--dataset', str(inputs[0] / 'blast.tsv')))
    assert_enriched(df, inputs[1][0])


@pytest.mark.xfail(reason='YAML query_ids lists are not supported by parse_query_ids', strict=True)
def test_yaml_query_list(pipeline, inputs, monkeypatch):
    df = run_pipeline(pipeline, inputs, monkeypatch, 'RANDOM', query_ids=inputs[1][:2])
    assert list(df.index) == inputs[1][:2]


@pytest.mark.xfail(reason='Literal null string leaves query_all uninitialized', strict=True)
def test_literal_null(pipeline, inputs, monkeypatch):
    df = run_pipeline(pipeline, inputs, monkeypatch, 'RANDOM', query_ids='null')
    assert set(df.index) == set(inputs[1])
