"""Tests for IDR-level GO enrichment and neighbour selection."""
import importlib
import os
from math import comb
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

# Change this default if the module lives elsewhere in your package.
go = importlib.import_module(os.environ.get(
    'GO_ENRICHMENT_MODULE', 'idr_diverge.go_enrichment.go_enrichment_idrlvl'))

A, B, C = 'GO:0000001', 'GO:0000002', 'GO:0000003'


@pytest.fixture
def population():
    ids = [f'P{i}_IDR_1_20' for i in range(20)]
    annotations = {f'P{i}': [A] if i < 5 else [B] for i in range(20)}
    annotations['P19'].append(C)
    return ids, annotations


def test_read_annotations(tmp_path):
    df = pd.DataFrame({'Entry': [' P1 ', 'P2', None, 'P3'],
                       'Gene Ontology IDs': [f'{A}; {B};', None, C, ' ; ']})
    expected = {'P1': [A, B]}
    assert go.read_go_annotations(df) == expected
    for ext, sep in [('csv', ','), ('tsv', '\t')]:
        path = tmp_path / f'annotations.{ext}'
        df.to_csv(path, sep=sep, index=False)
        assert go.read_go_annotations(str(path)) == expected


@pytest.mark.parametrize('identifier,expected', [
    ('HUMAN_Q14004_IDR_1_694', 'Q14004'),
    ('Q14004_IDR_1_694', 'Q14004'), ('Q14004', 'Q14004')])
def test_extract_gene_id(identifier, expected):
    assert go._extract_gene_id(identifier) == expected


def test_idr_level_counts():
    ids = ['P1_IDR_1_20', 'P1_IDR_30_50', 'P2_IDR_1_20', 'P3_IDR_1_20']
    model = go.GOEnrichment(ids + [ids[0]], {'P1': [A, A, B], 'P2': [B]}, .05)
    assert model.background_ids == ids
    assert model.background_go_counts == {A: 2, B: 3}
    assert model.id_to_go_terms[ids[3]] == set()


def test_fisher_and_bh(population):
    ids, annotations = population
    model = go.GOEnrichment(ids, annotations, .05)
    terms, p, counts = model.run_enrichment(ids[:5] + [ids[0]], alpha=.05)
    # All five A-positive IDRs are selected from twenty. The other two
    # background terms have p=1, so BH multiplies the smallest p by 3.
    expected = 3 / comb(20, 5)
    assert terms == [A]
    assert p[A] == pytest.approx(expected)
    assert counts == {A: '5/5'}


def test_unannotated_ids_in_denominator():
    ids = [f'P{i}_IDR_1_20' for i in range(20)]
    model = go.GOEnrichment(ids, {f'P{i}': [A] for i in range(5)}, .05)
    _, p, _ = model.run_enrichment(ids[:5], alpha=.05)
    assert p[A] == pytest.approx(1 / comb(20, 5))


def test_missing_study_id(population):
    ids, annotations = population
    with pytest.raises(ValueError, match='not in the background'):
        go.GOEnrichment(ids, annotations, .05).run_enrichment(['missing'])


def test_empty_and_full_study(population):
    ids, annotations = population
    model = go.GOEnrichment(ids, annotations, .05)
    assert model.run_enrichment([]) == ([], {}, {})
    assert model.run_enrichment(ids) == ([], {}, {})
    assert go.GOEnrichment(ids, {}, .05).run_enrichment(ids[:5]) == ([], {}, {})


def test_alpha_override(population):
    ids, annotations = population
    model = go.GOEnrichment(ids, annotations, .00001)
    assert model.run_enrichment(ids[:5], alpha=None) == ([], {}, {})
    assert model.run_enrichment(ids[:5], alpha=.05)[0] == [A]


@pytest.fixture
def distance_model(population, monkeypatch):
    ids, annotations = population
    # Synthetic distances with a unique ordering; isolate neighbour selection
    # from the embedding-distance implementation.
    distances = np.abs(np.arange(20)[:, None] - np.arange(20)[None, :]).astype(float)
    monkeypatch.setattr(go, '_load_embeddings', lambda path: pd.DataFrame())
    class FakeLookup:
        embedding_db = None
        def __init__(self, df): pass
        def run_embedding_lookup_distance(self, queries, metric):
            assert metric == 'cosine'
            return distances, ids
    monkeypatch.setattr(go, 'EmbedDistanceMatrix', FakeLookup)
    return go.DistanceMatrix('synthetic.csv', annotations)


def test_knn(distance_model):
    ids = distance_model.distance_ids
    result = distance_model.find_kNN([ids[0]], k=4)
    assert set(result[ids[0]]) == set(ids[1:5])
    assert len(result[ids[0]]) == 4
    with pytest.raises(ValueError, match='None of the query IDs'):
        distance_model.find_kNN(['missing'], k=4)


def test_knn_dataframe(distance_model):
    q = distance_model.distance_ids[0]
    df = distance_model.go_enrichment_dataframe([q], k=4, alpha=.05)
    assert df.index.name == 'query_id'
    assert df.loc[q, 'term_list'] == [A]
    assert df.loc[q, 'term_counts'] == {A: '4/5'}
    assert df.loc[q, 'term_adj_p'][A] == pytest.approx(3 * 5 / comb(20, 4))


def test_go_function_labels():
    graph = SimpleNamespace(nodes={A: {'name': 'synthetic function'}})
    assert go.go_ID_to_function([A, B], graph=graph) == {A: 'synthetic function'}


def test_blast(tmp_path, population):
    ids, annotations = population
    q = ids[19]
    path = tmp_path / 'blast.tsv'
    hits = [q, ids[0], ids[0], *ids[1:6]]
    pd.DataFrame([(q, h) for h in hits]).to_csv(path, sep='\t', header=False, index=False)
    out = tmp_path / 'blast.csv'
    df = go.go_enrichment_from_blast(str(path), annotations, background_ids=ids,
                                    query_ids=[q], k=5, alpha=.05, out_csv=str(out))
    assert df.loc[q, 'term_counts'] == {A: '5/5'}
    assert df.loc[q, 'term_adj_p'][A] == pytest.approx(3 / comb(20, 5))
    assert out.exists()


def test_random_sampling(monkeypatch, population, tmp_path):
    ids, annotations = population
    original = go.GOEnrichment.run_enrichment
    samples = []
    def capture(self, study_ids, alpha=.01):
        samples.append(list(study_ids))
        return original(self, study_ids, alpha=alpha)
    monkeypatch.setattr(go.GOEnrichment, 'run_enrichment', capture)
    kwargs = dict(query_ids=ids[:2], background_ids=ids + [ids[0]],
                  go_annotation_dict=annotations, k=5, seed=42)
    first = go.go_enrichment_random(**kwargs, out_csv=str(tmp_path / 'random.csv'))
    second = go.go_enrichment_random(**kwargs)
    pd.testing.assert_frame_equal(first, second)
    assert samples[:2] == samples[2:]
    for q, sample in zip(ids[:2], samples[:2]):
        assert len(sample) == len(set(sample)) == 5
        assert q not in sample
        assert set(sample) <= set(ids)
    assert (tmp_path / 'random.csv').exists()
    with pytest.raises(ValueError):
        go.go_enrichment_random(**{**kwargs, 'k': 20})


# Regression tests for known or suspected edge cases. Strict xfail makes
# pytest flag these when fixed, so the markers can then be removed.
@pytest.mark.xfail(strict=True, reason='argpartition kth is out of bounds for k=n-1')
def test_knn_all_other_ids(distance_model):
    ids = distance_model.distance_ids
    assert set(distance_model.find_kNN([ids[0]], k=len(ids)-1)[ids[0]]) == set(ids[1:])


@pytest.mark.xfail(strict=True, reason='run_enrichment defaults to .01 rather than self.alpha')
def test_default_alpha_uses_constructor(population):
    ids, annotations = population
    model = go.GOEnrichment(ids, annotations, .00001)
    assert model.run_enrichment(ids[:5]) == ([], {}, {})
