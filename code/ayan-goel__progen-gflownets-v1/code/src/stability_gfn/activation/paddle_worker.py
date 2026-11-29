"""Persistent, CPU-only PADDLE worker for the ProGen training process.

Run this module in .venv-activation. Standard output is JSON-lines IPC only;
all model imports and prediction logs go to standard error. Importing this
module itself does not import TensorFlow or load pretrained weights.
"""

import argparse
import contextlib
import json
import os
import sys
import traceback
from pathlib import Path

PROTOCOL_VERSION = 1


def _send(stream, message):
    stream.write(json.dumps(message, allow_nan=False) + "\n")
    stream.flush()


def serve(scorer, input_stream, output_stream):
    """Serve one synchronous request at a time, including orderly EOF shutdown.

    ``scorer`` is injected so the IPC lifecycle can be tested with synthetic
    predictions without importing TensorFlow or executing a real model.
    """
    for line in input_stream:
        request_id = None
        try:
            request = json.loads(line)
            if not isinstance(request, dict):
                raise ValueError("A worker request must be a JSON object.")
            request_id = request.get("id")
            if type(request_id) is not int:
                raise ValueError("A worker request requires an integer id.")
            operation = request.get("operation")
            if operation == "close":
                _send(output_stream, {"id": request_id, "ok": True, "closed": True})
                return
            if operation != "predict":
                raise ValueError(f"Unsupported worker operation: {operation!r}")
            sequences = request.get("sequences")
            if not isinstance(sequences, list):
                raise ValueError("Prediction requests require a list of sequences.")
            with contextlib.redirect_stdout(sys.stderr):
                predictions = scorer.predict(sequences)
            _send(
                output_stream,
                {"id": request_id, "ok": True, "scores": predictions.tolist()},
            )
        except Exception as error:
            traceback.print_exc(file=sys.stderr)
            _send(
                output_stream,
                {
                    "id": request_id,
                    "ok": False,
                    "error": f"{type(error).__name__}: {error}",
                },
            )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--models", type=Path, required=True)
    parser.add_argument("--batch-size", type=int, default=256)
    parser.add_argument("--cpu-threads", type=int, default=2)
    args = parser.parse_args()
    if args.batch_size < 1 or args.cpu_threads < 1:
        parser.error("batch size and CPU threads must be positive")

    # Modify only this isolated child, never the caller's selected ProGen GPU.
    os.environ["CUDA_VISIBLE_DEVICES"] = ""
    os.environ["TF_CPP_MIN_LOG_LEVEL"] = "2"
    os.environ["TF_ENABLE_ONEDNN_OPTS"] = "0"
    for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[variable] = str(args.cpu_threads)
    protocol_output = sys.stdout
    try:
        with contextlib.redirect_stdout(sys.stderr):
            from .scorer import PaddleNoSS

            scorer = PaddleNoSS.from_directory(
                args.models,
                batch_size=args.batch_size,
                cpu_threads=args.cpu_threads,
            )
        _send(
            protocol_output,
            {
                "ready": True,
                "protocol": PROTOCOL_VERSION,
                "cpu_only": True,
                "cpu_threads": args.cpu_threads,
                "batch_size": args.batch_size,
            },
        )
        serve(scorer, sys.stdin, protocol_output)
    except Exception as error:
        traceback.print_exc(file=sys.stderr)
        _send(
            protocol_output,
            {
                "ready": False,
                "protocol": PROTOCOL_VERSION,
                "error": f"{type(error).__name__}: {error}",
            },
        )
        raise SystemExit(1) from error


if __name__ == "__main__":
    main()
