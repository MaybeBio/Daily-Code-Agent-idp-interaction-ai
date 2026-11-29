"""Synchronous persistent PADDLE IPC, isolated from the ProGen GPU runtime."""

import json
import math
import os
import selectors
import subprocess
import time
from collections.abc import Sequence
from pathlib import Path

import numpy as np

from .assets import ROOT, project_path, read_config, verify_assets
from .paddle_worker import PROTOCOL_VERSION
from .scorer import ALPHABET, WINDOW_LENGTH


def verify_paddle_inputs():
    """Verify the existing scorer assets without importing a model runtime."""
    config = read_config()
    provenance = verify_assets(config, fetch=False)
    models = project_path(config["data_root"]) / "paddle" / "models"
    python = ROOT / ".venv-activation" / "bin" / "python"
    if not python.is_file():
        raise FileNotFoundError(
            f"Missing {python}; run scripts/setup_activation_audit.sh first."
        )
    return python, models, provenance


class PaddleClient:
    """Keep the ten-member CPU scorer loaded across training batches.

    One caller issues requests serially. The child inherits a copy of the caller's
    environment with CPU-only overrides, preserving the caller's CUDA selection.
    Context-manager exit always closes pipes and reaps the process; exceptions
    and timeouts terminate a failed worker rather than continuing partial scores.
    """

    def __init__(
        self,
        batch_size=256,
        cpu_threads=2,
        startup_timeout=180.0,
        request_timeout=180.0,
        stderr_path=None,
    ):
        for name, value in (("batch_size", batch_size), ("cpu_threads", cpu_threads)):
            if type(value) is not int or value < 1:
                raise ValueError(f"{name} must be a positive integer.")
        for name, value in (
            ("startup_timeout", startup_timeout),
            ("request_timeout", request_timeout),
        ):
            if not math.isfinite(value) or value <= 0:
                raise ValueError(f"{name} must be finite and positive.")
        python, models, asset_provenance = verify_paddle_inputs()
        self._process = None
        self._stderr_handle = None
        self._closed = False
        self._buffer = b""
        self._next_id = 0
        self._request_timeout = request_timeout
        self._asset_provenance = asset_provenance
        self._settings = {"batch_size": batch_size, "cpu_threads": cpu_threads}
        self._scored_sequences = 0
        self._requests = 0
        environment = os.environ.copy()
        environment["CUDA_VISIBLE_DEVICES"] = ""
        environment["TF_CPP_MIN_LOG_LEVEL"] = "2"
        environment["TF_ENABLE_ONEDNN_OPTS"] = "0"
        environment["PYTHONUNBUFFERED"] = "1"
        environment["PYTHONPATH"] = str(ROOT / "src") + (
            os.pathsep + environment["PYTHONPATH"]
            if environment.get("PYTHONPATH")
            else ""
        )
        for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
            environment[variable] = str(cpu_threads)
        command = [
            str(python),
            "-u",
            "-m",
            "stability_gfn.activation.paddle_worker",
            "--models",
            str(models),
            "--batch-size",
            str(batch_size),
            "--cpu-threads",
            str(cpu_threads),
        ]
        try:
            if stderr_path is not None:
                stderr_path = Path(stderr_path)
                stderr_path.parent.mkdir(parents=True, exist_ok=True)
                self._stderr_handle = stderr_path.open("a", buffering=1)
            self._process = subprocess.Popen(
                command,
                cwd=ROOT,
                env=environment,
                stdin=subprocess.PIPE,
                stdout=subprocess.PIPE,
                stderr=self._stderr_handle,
                bufsize=0,
            )
            os.set_blocking(self._process.stdin.fileno(), False)
            handshake = self._receive(startup_timeout)
            if not handshake.get("ready"):
                raise RuntimeError(
                    f"PADDLE worker failed to load: {handshake.get('error')}"
                )
            if handshake.get("protocol") != PROTOCOL_VERSION or not handshake.get(
                "cpu_only"
            ):
                raise RuntimeError(
                    "PADDLE worker returned an incompatible CPU protocol."
                )
        except BaseException:
            self.close(graceful=False)
            raise

    def _send(self, message, timeout=None):
        payload = (json.dumps(message, allow_nan=False) + "\n").encode("utf-8")
        deadline = time.monotonic() + (
            self._request_timeout if timeout is None else timeout
        )
        try:
            # Raw pipes can write fewer bytes than requested. Complete the record
            # before waiting for a response, including large evaluation batches.
            with selectors.DefaultSelector() as selector:
                selector.register(self._process.stdin, selectors.EVENT_WRITE)
                view = memoryview(payload)
                while view:
                    remaining = deadline - time.monotonic()
                    if remaining <= 0 or not selector.select(remaining):
                        raise TimeoutError(
                            "Timed out sending to the PADDLE CPU worker."
                        )
                    try:
                        written = os.write(self._process.stdin.fileno(), view)
                    except BlockingIOError:
                        continue
                    if written == 0:
                        raise BrokenPipeError("PADDLE worker stopped reading requests.")
                    view = view[written:]
        except TimeoutError:
            raise
        except (BrokenPipeError, OSError) as error:
            raise RuntimeError(
                "Could not send a request to the PADDLE worker."
            ) from error

    def _receive(self, timeout):
        deadline = time.monotonic() + timeout
        with selectors.DefaultSelector() as selector:
            selector.register(self._process.stdout, selectors.EVENT_READ)
            while b"\n" not in self._buffer:
                remaining = deadline - time.monotonic()
                if remaining <= 0 or not selector.select(remaining):
                    raise TimeoutError("Timed out waiting for the PADDLE CPU worker.")
                chunk = os.read(self._process.stdout.fileno(), 65536)
                if not chunk:
                    raise RuntimeError(
                        "PADDLE worker exited before returning a complete response "
                        f"(exit status {self._process.poll()}). Check its stderr log."
                    )
                self._buffer += chunk
                if len(self._buffer) > 16 * 1024 * 1024:
                    raise RuntimeError(
                        "PADDLE worker exceeded the JSON response limit."
                    )
        line, self._buffer = self._buffer.split(b"\n", 1)
        try:
            message = json.loads(line)
        except (UnicodeError, json.JSONDecodeError) as error:
            raise RuntimeError(
                "PADDLE worker returned invalid JSON; check stderr."
            ) from error
        if not isinstance(message, dict):
            raise RuntimeError("PADDLE worker response must be a JSON object.")
        return message

    def predict(self, sequences: Sequence[str]) -> np.ndarray:
        """Return one finite native-53 PADDLE Z score per input, preserving order."""
        if self._closed:
            raise RuntimeError("PADDLE worker is closed.")
        if isinstance(sequences, str):
            raise TypeError("Supply a sequence collection, such as [sequence].")
        sequences = list(sequences)
        for index, sequence in enumerate(sequences):
            if (
                not isinstance(sequence, str)
                or len(sequence) != WINDOW_LENGTH
                or set(sequence) - set(ALPHABET)
            ):
                raise ValueError(f"Sequence {index} must be a canonical native 53-mer.")
        if not sequences:
            return np.empty(0, dtype=np.float32)
        request_id = self._next_id
        self._next_id += 1
        try:
            self._send(
                {"id": request_id, "operation": "predict", "sequences": sequences}
            )
            response = self._receive(self._request_timeout)
            if response.get("id") != request_id:
                raise RuntimeError(
                    "PADDLE worker response id does not match the request."
                )
            if not response.get("ok"):
                raise RuntimeError(f"PADDLE prediction failed: {response.get('error')}")
            scores = np.asarray(response.get("scores"), dtype=np.float32)
            if scores.shape != (len(sequences),) or not np.isfinite(scores).all():
                raise RuntimeError(
                    "PADDLE worker returned invalid score shape or values."
                )
        except BaseException:
            self.close(graceful=False)
            raise
        self._requests += 1
        self._scored_sequences += len(sequences)
        return scores

    def provenance(self):
        return {
            "assets": self._asset_provenance,
            "runtime": ".venv-activation CPU-only persistent subprocess",
            "protocol_version": PROTOCOL_VERSION,
            **self._settings,
            "prediction_requests": self._requests,
            "scored_sequences": self._scored_sequences,
        }

    def close(self, graceful=True):
        """Stop and reap the owned worker without masking an active exception."""
        if self._closed:
            return
        self._closed = True
        process = self._process
        try:
            if process is not None:
                if graceful and process.poll() is None:
                    try:
                        self._send(
                            {"id": self._next_id, "operation": "close"}, timeout=5.0
                        )
                        self._receive(min(5.0, self._request_timeout))
                    except (OSError, RuntimeError, TimeoutError):
                        pass
                if process.stdin is not None:
                    process.stdin.close()
                try:
                    process.wait(timeout=5.0 if graceful else 0.1)
                except subprocess.TimeoutExpired:
                    process.terminate()
                    try:
                        process.wait(timeout=3.0)
                    except subprocess.TimeoutExpired:
                        process.kill()
                        process.wait(timeout=3.0)
                if process.stdout is not None:
                    process.stdout.close()
        finally:
            if self._stderr_handle is not None:
                self._stderr_handle.close()

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_value, traceback):
        self.close(graceful=exc_type is None)
