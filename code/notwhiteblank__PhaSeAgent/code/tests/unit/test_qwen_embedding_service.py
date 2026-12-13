import importlib.util
from pathlib import Path
import unittest

try:
    from fastapi.testclient import TestClient
except ImportError:
    TestClient = None

spec = importlib.util.spec_from_file_location(
    'qwen_embedding_service',
    Path(__file__).resolve().parents[2] / 'services/rag-local/qwen_embedding_service.py',
)
service = importlib.util.module_from_spec(spec)
spec.loader.exec_module(service)


@unittest.skipIf(TestClient is None, 'FastAPI is available in the model or legacy environment')
class QwenServiceTests(unittest.TestCase):
    def test_original_encoder_contract_and_invalid_requests(self):
        calls = []

        class Tensor:
            def cpu(self):
                return self

            def float(self):
                return self

            def tolist(self):
                return [[1.0] + [0.0] * 2047]

        class Model:
            def process(self, inputs, normalize):
                calls.append((inputs, normalize))
                return Tensor()

        with TestClient(service.create_app('synthetic-model', lambda _: Model())) as client:
            result = client.post('/v1/embeddings', json={'model': service.MODEL_NAME, 'input': 'synthetic text'})
            self.assertEqual(result.status_code, 200)
            self.assertEqual(len(result.json()['data'][0]['embedding']), 2048)
            self.assertEqual(calls, [([{'text': 'synthetic text'}], True)])
            self.assertEqual(client.get('/v1/models').json()['data'][0]['adapter'], service.ADAPTER)
            for changes in ({'model': 'wrong-model'}, {'dimensions': 512}, {'input': [1, 2]}, {'input': []}, {'encoding_format': 'base64'}):
                result = client.post('/v1/embeddings', json={'model': service.MODEL_NAME, 'input': 'synthetic', **changes})
                self.assertIn(result.status_code, (400, 422))
            self.assertEqual(len(calls), 1)
