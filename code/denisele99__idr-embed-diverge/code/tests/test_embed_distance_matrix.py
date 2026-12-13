"""Tests for the original, unmodified EmbedDistanceMatrix implementation.
Set EMBED_DISTANCE_MODULE to the actual dotted module path if needed.
"""
import importlib
import os

import numpy as np
import pandas as pd
import pytest
from sklearn.metrics import pairwise_distances


@pytest.fixture
def cls():
    module = importlib.import_module(os.getenv(
        'EMBED_DISTANCE_MODULE', 'idr_diverge.distances.embed_distance'))
    return module.EmbedDistanceMatrix


@pytest.fixture
def database():
    return pd.DataFrame([['A', 1., 0.], ['B', 0., 1.],
                         ['C', -1., 0.]])


@pytest.fixture
def matrix(cls, database):
    return cls(database)


def test_initialization(matrix):
    assert list(matrix.ids) == ['A', 'B', 'C']
    assert list(matrix.embedding_db) == ['A', 'B', 'C']
    np.testing.assert_array_equal(matrix.raw_data, [[1, 0], [0, 1], [-1, 0]])
    np.testing.assert_array_equal(matrix.embedding_db['B'], [0, 1])
    assert list(matrix.distance_ids) == list(matrix.ids)
    np.testing.assert_allclose(matrix.distance_matrix,
                               [[0, 1, 2], [1, 0, 1], [2, 1, 0]], atol=1e-7)


@pytest.mark.parametrize('metric, expected', [
    ('cosine', [[0, 1, 2], [1, 0, 1]]),
    ('euclidean', [[0, np.sqrt(2), 2], [np.sqrt(2), 0, np.sqrt(2)]])])
@pytest.mark.parametrize('kind', ['dict', 'array'])
def test_lookup(matrix, metric, expected, kind):
    vectors = np.array([[1., 0.], [0., 1.]])
    queries = dict(zip(['q2', 'q1'], vectors)) if kind == 'dict' else vectors
    distances, ids = matrix.run_embedding_lookup_distance(queries, metric)
    assert list(ids) == (['q2', 'q1'] if kind == 'dict' else [0, 1])
    np.testing.assert_allclose(distances, expected, atol=1e-7)


@pytest.mark.parametrize('queries, ids', [({'q': [1., 0.]}, ['q']),
                                         (np.array([[1., 0.]]), [0])])
def test_single_query(matrix, queries, ids):
    distances, actual_ids = matrix.run_embedding_lookup_distance(queries)
    assert list(actual_ids) == ids
    assert distances.shape == (1, 3)
    np.testing.assert_allclose(distances, [[0, 1, 2]], atol=1e-7)


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
def test_realistic_embedding_dimensions(cls, dtype):
    rng = np.random.default_rng(42)
    base = rng.normal(size=(20, 1280)).astype(dtype)
    queries = rng.normal(size=(5, 1280)).astype(dtype)
    df = pd.DataFrame(base)
    df.insert(0, 'ID', [f'p{i}' for i in range(len(base))])
    obj = cls(df)
    distances, ids = obj.run_embedding_lookup_distance(queries)
    # Independent cosine formula (not the implementation's sklearn call).
    expected = 1 - (queries @ base.T) / (
        np.linalg.norm(queries, axis=1)[:, None] * np.linalg.norm(base, axis=1)[None, :])
    np.testing.assert_allclose(distances, expected, rtol=1e-5, atol=1e-6)
    assert list(ids) == list(range(5))
    np.testing.assert_array_equal(np.argsort(distances, axis=1), np.argsort(expected, axis=1))


@pytest.mark.parametrize('rows', [[['D', 0., -1.]],
                                  [['D', 0., -1.], ['E', 1., 1.]]])
def test_extension(matrix, rows):
    query = pd.DataFrame(rows)
    before = matrix.distance_matrix.copy()
    raw_before = matrix.raw_data.copy()
    extended, ids = matrix.add_to_distance_matrix(query)
    combined = np.vstack([raw_before, query.iloc[:, 1:].to_numpy()])
    expected = pairwise_distances(combined, metric='cosine')
    assert ids == ['A', 'B', 'C'] + query.iloc[:, 0].tolist()
    np.testing.assert_allclose(extended, expected, atol=1e-7)
    np.testing.assert_allclose(extended, extended.T, atol=1e-7)
    np.testing.assert_array_equal(extended[:3, :3], before)
    np.testing.assert_array_equal(matrix.distance_matrix, before)
    np.testing.assert_array_equal(matrix.raw_data, raw_before)
    assert list(matrix.ids) == ['A', 'B', 'C']
    assert list(matrix.embedding_db) == ['A', 'B', 'C']


def test_duplicate_queries_keep_first(matrix, capsys):
    query = pd.DataFrame([['D', 0., -1.], ['D', 1., 0.]])
    actual, ids = matrix.add_to_distance_matrix(query)
    expected, expected_ids = matrix.add_to_distance_matrix(query.iloc[:1])
    assert ids == expected_ids
    np.testing.assert_array_equal(actual, expected)
    assert 'Duplicate IDs' in capsys.readouterr().out


def test_duplicate_database_ids(cls, database):
    with pytest.raises(ValueError, match='Duplicate IDs'):
        cls(pd.concat([database, database.iloc[:1]], ignore_index=True))


@pytest.mark.parametrize('target', ['database', 'query'])
def test_missing_features(cls, matrix, target):
    df = pd.DataFrame(['A'])
    with pytest.raises(ValueError, match='feature column'):
        cls(df) if target == 'database' else matrix.add_to_distance_matrix(df)


def test_invalid_metric(matrix):
    with pytest.raises(ValueError, match='valid distance metric'):
        matrix.run_embedding_lookup_distance(np.array([[1., 0.]]), 'not_a_metric')


@pytest.mark.parametrize('operation', ['lookup', 'extend'])
def test_dimension_mismatch(matrix, operation):
    with pytest.raises(ValueError):
        if operation == 'lookup':
            matrix.run_embedding_lookup_distance(np.ones((1, 3)))
        else:
            matrix.add_to_distance_matrix(pd.DataFrame([['D', 1., 2., 3.]]))


def test_empty_database(cls):
    with pytest.raises(ValueError):
        cls(pd.DataFrame(columns=['ID', 'x', 'y']))


@pytest.mark.xfail(reason='1D array generates one ID per feature', strict=True, raises=AssertionError)
def test_single_1d_query_ids(matrix):
    distances, ids = matrix.run_embedding_lookup_distance(np.array([1., 0.]))
    np.testing.assert_allclose(distances, [[0, 1, 2]], atol=1e-7)
    assert list(ids) == [0]


@pytest.mark.xfail(reason='squeeze collapses the feature axis', strict=True, raises=ValueError)
def test_single_feature_database(cls):
    obj = cls(pd.DataFrame([['A', 1.], ['B', -1.]]))
    np.testing.assert_allclose(obj.distance_matrix, [[0, 2], [2, 0]], atol=1e-7)


@pytest.mark.xfail(reason='duplicate reporting assumes ID column is named 0', strict=True, raises=KeyError)
def test_duplicate_queries_named_column(matrix):
    query = pd.DataFrame([['D', 0., -1.], ['D', 1., 0.]], columns=['ID', 'x', 'y'])
    extended, ids = matrix.add_to_distance_matrix(query)
    assert ids == ['A', 'B', 'C', 'D']
    assert extended.shape == (4, 4)


@pytest.mark.xfail(reason='sklearn rejects empty query arrays during extension', strict=True, raises=ValueError)
def test_empty_extension(matrix):
    extended, ids = matrix.add_to_distance_matrix(pd.DataFrame(columns=[0, 1, 2]))
    assert ids == list(matrix.ids)
    np.testing.assert_array_equal(extended, matrix.distance_matrix)
