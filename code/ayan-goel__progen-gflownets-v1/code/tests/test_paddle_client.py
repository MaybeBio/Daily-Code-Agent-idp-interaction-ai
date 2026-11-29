"""Real subprocess IPC with synthetic scores only; no pretrained models loaded."""

import io
import json
import os
import subprocess
import sys
import tempfile
import textwrap
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

from stability_gfn.activation.paddle_client import PaddleClient
from stability_gfn.activation.paddle_worker import serve


class SyntheticScorer:
    def predict(self, sequences):
        print("synthetic scorer diagnostic")
        if sequences == ["FAIL"]:
            raise ValueError("synthetic failure")
        return np.asarray([sequence.count("D") for sequence in sequences], dtype=float)


class PaddleWorkerTests(unittest.TestCase):
    def test_protocol_errors_close_and_logs_do_not_pollute_json(self):
        requests = [
            {"id": 0, "operation": "predict", "sequences": ["AAD", "DDD"]},
            {"id": 1, "operation": "predict", "sequences": ["FAIL"]},
            {"id": 2, "operation": "close"},
            {"id": 3, "operation": "predict", "sequences": ["A"]},
        ]
        incoming = io.StringIO("\n".join(json.dumps(row) for row in requests) + "\n")
        outgoing = io.StringIO()
        with patch("sys.stderr", new=io.StringIO()) as logs:
            serve(SyntheticScorer(), incoming, outgoing)
        responses = [json.loads(line) for line in outgoing.getvalue().splitlines()]
        self.assertEqual(len(responses), 3)
        self.assertEqual(responses[0]["scores"], [1, 3])
        self.assertIn("synthetic failure", responses[1]["error"])
        self.assertTrue(responses[2]["closed"])
        self.assertIn("synthetic scorer diagnostic", logs.getvalue())
        # EOF is normal and does not require a final shutdown request.
        serve(SyntheticScorer(), io.StringIO(""), io.StringIO())


class PaddleClientTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary.name)
        self.processes = []
        self.launch_arguments = []

    def tearDown(self):
        for process in self.processes:
            if process.poll() is None:
                process.kill()
                process.wait()
        self.temporary.cleanup()

    def launch_fake(self, behavior="normal", **client_options):
        script = self.root / f"worker_{len(self.processes)}.py"
        script.write_text(
            textwrap.dedent(f"""
            import json, os, sys, time
            behavior = {behavior!r}
            if behavior == 'startup_eof':
                sys.exit(7)
            print(json.dumps({{'ready': True, 'protocol': 1, 'cpu_only': True}}), flush=True)
            if behavior == 'blocked_write':
                time.sleep(10)
                sys.exit(0)
            for line in sys.stdin:
                request = json.loads(line)
                if request['operation'] == 'close':
                    print(json.dumps({{'id': request['id'], 'ok': True, 'closed': True}}), flush=True)
                    break
                if behavior == 'eof':
                    sys.exit(9)
                if behavior == 'timeout':
                    time.sleep(10)
                if behavior == 'error':
                    response = {{'id': request['id'], 'ok': False, 'error': 'synthetic remote error'}}
                elif behavior == 'bad_id':
                    response = {{'id': -1, 'ok': True, 'scores': [0]}}
                else:
                    response = {{'id': request['id'], 'ok': True,
                        'scores': [s.count('D') for s in request['sequences']]}}
                print(json.dumps(response), flush=True)
            """)
        )
        real_popen = subprocess.Popen

        def substitute_command(command, **kwargs):
            self.launch_arguments.append((command, kwargs))
            process = real_popen([sys.executable, "-u", str(script)], **kwargs)
            self.processes.append(process)
            return process

        assets = (Path(sys.executable), self.root, {"synthetic": True})
        with patch(
            "stability_gfn.activation.paddle_client.verify_paddle_inputs",
            return_value=assets,
        ):
            with patch(
                "stability_gfn.activation.paddle_client.subprocess.Popen",
                side_effect=substitute_command,
            ):
                return PaddleClient(**client_options)

    def test_persistent_ordered_predictions_and_parent_environment(self):
        with patch.dict(os.environ, {"CUDA_VISIBLE_DEVICES": "4"}):
            with self.launch_fake() as client:
                process = self.processes[-1]
                np.testing.assert_array_equal(
                    client.predict(["A" * 53, "D" * 53]), [0, 53]
                )
                np.testing.assert_array_equal(client.predict(["DD" + "A" * 51]), [2])
                self.assertEqual(client.predict([]).shape, (0,))
                self.assertIsNone(process.poll())
                self.assertEqual(os.environ["CUDA_VISIBLE_DEVICES"], "4")
                self.assertEqual(client.provenance()["scored_sequences"], 3)
                child_environment = self.launch_arguments[-1][1]["env"]
                self.assertEqual(child_environment["CUDA_VISIBLE_DEVICES"], "")
                self.assertEqual(child_environment["OMP_NUM_THREADS"], "2")
                with self.assertRaises(ValueError):
                    client.predict(["X" * 53])
            self.assertEqual(process.returncode, 0)
            self.assertTrue(process.stdin.closed)
            self.assertTrue(process.stdout.closed)
            client.close()
            with self.assertRaises(RuntimeError):
                client.predict(["A" * 53])

    def test_remote_error_and_eof_reap_failed_workers(self):
        for behavior in ("error", "eof", "bad_id"):
            with self.subTest(behavior=behavior):
                client = self.launch_fake(behavior)
                with self.assertRaises(RuntimeError):
                    client.predict(["A" * 53])
                self.assertIsNotNone(self.processes[-1].poll())
        with self.assertRaises(RuntimeError):
            self.launch_fake("startup_eof")
        self.assertIsNotNone(self.processes[-1].poll())

    def test_read_and_large_write_timeouts_reap_workers(self):
        for behavior in ("timeout", "blocked_write"):
            with self.subTest(behavior=behavior):
                client = self.launch_fake(behavior, request_timeout=0.05)
                sequences = ["A" * 53] * (3000 if behavior == "blocked_write" else 1)
                with self.assertRaises(TimeoutError):
                    client.predict(sequences)
                self.assertIsNotNone(self.processes[-1].poll())


if __name__ == "__main__":
    unittest.main()
