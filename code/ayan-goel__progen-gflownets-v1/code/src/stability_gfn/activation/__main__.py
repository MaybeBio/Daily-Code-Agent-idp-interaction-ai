"""Standalone CPU entry point; no dependency on the ProGen experiment CLI."""

import argparse
import json
import os

# Enforce CPU even when called directly with python -m rather than the wrapper.
os.environ["CUDA_VISIBLE_DEVICES"] = ""
os.environ.setdefault("TF_CPP_MIN_LOG_LEVEL", "2")
os.environ.setdefault("TF_ENABLE_ONEDNN_OPTS", "0")
os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")

from .assets import project_path, read_config  # noqa: E402
from .audit import inspect_inputs, run_audit, write_json  # noqa: E402


def main():
    parser = argparse.ArgumentParser(
        description="Frozen activation-scorer audit (CPU only)"
    )
    parser.add_argument("--config", default="configs/activation-audit.json")
    parser.add_argument(
        "--output", help="Fresh output folder; defaults to the versioned config"
    )
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument(
        "--prepare", action="store_true", help="Fetch/verify inputs; no real scoring"
    )
    modes.add_argument(
        "--check-only", action="store_true", help="Verify inputs; no model execution"
    )
    args = parser.parse_args()
    config = read_config(args.config)
    if args.prepare or args.check_only:
        _, audit = inspect_inputs(config, fetch=args.prepare)
        if args.prepare:
            path = project_path(config["data_root"]) / "preparation.json"
            write_json(path, audit)
        print(
            json.dumps(
                {
                    "ready": True,
                    "rows": audit["dataset"]["retained_rows"],
                    "parents": audit["dataset"]["parent_groups"],
                    "species_counts": audit["dataset"]["species_counts"],
                    "excluded_parents": audit["dataset"][
                        "automatically_excluded_parent_ids"
                    ],
                    "real_model_executed": False,
                },
                indent=2,
            )
        )
    else:
        print(run_audit(config, args.output or config["output"]))


if __name__ == "__main__":
    main()
