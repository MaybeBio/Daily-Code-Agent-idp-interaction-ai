"""CPU-only entry point for TADA measured-data validation."""

import argparse
import json
import os
from pathlib import Path

os.environ["CUDA_VISIBLE_DEVICES"] = ""
os.environ.setdefault("TF_CPP_MIN_LOG_LEVEL", "2")
os.environ.setdefault("TF_ENABLE_ONEDNN_OPTS", "0")
os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")
os.environ.setdefault(
    "MPLCONFIGDIR",
    str(Path(__file__).resolve().parents[3] / "data/tada-audit-v1/matplotlib"),
)

from .tada_audit import inspect_inputs, read_config, run_audit  # noqa: E402


def main():
    parser = argparse.ArgumentParser(
        description="Frozen TADA versus measured activity (CPU only)"
    )
    parser.add_argument("--config", default="configs/tada-audit.json")
    parser.add_argument(
        "--output", help="New output folder; defaults to the versioned config"
    )
    parser.add_argument(
        "--resume",
        action="store_true",
        help="Reuse completed score chunks; requires identical inputs/source/environment",
    )
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument(
        "--prepare", action="store_true", help="Fetch/verify assets; no model execution"
    )
    modes.add_argument(
        "--check-only",
        action="store_true",
        help="Check assets/data only; no model execution",
    )
    args = parser.parse_args()
    config = read_config(args.config)
    if args.prepare or args.check_only:
        rows, audit = inspect_inputs(config, fetch=args.prepare)
        print(
            json.dumps(
                {
                    "ready": True,
                    "rows": len(rows),
                    "parents": len({row["parent_id"] for row in rows}),
                    "real_model_executed": False,
                    "input_audit": audit,
                },
                indent=2,
            )
        )
    else:
        print(run_audit(config, args.output or config["output"], resume=args.resume))


if __name__ == "__main__":
    main()
