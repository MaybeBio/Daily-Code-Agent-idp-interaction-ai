"""Stable command-line entry points for the research pipeline."""

from __future__ import annotations

import argparse
import importlib
import sys
from collections.abc import Sequence


COMMANDS = {
    "predict": "esm_mppnet.predict",
    "extract-features": "esm_mppnet.features",
    "validate-data": "esm_mppnet.validate_data",
    "make-folds": "cv_experiment.make_folds",
    "train-cv": "cv_experiment.run_cv",
    "analyze-oof": "cv_experiment.analyze_oof",
    "analyze-global": "cv_experiment.analyze_global_metrics",
    "analyze-global-disjoint": "cv_experiment.analyze_global_metrics_new",
    "plot-disorder-density": "cv_experiment.order_disorder_density",
    "summarize-final": "cv_experiment.summarize_final",
    "train-final": "cv_experiment.run_final_multi",
    "summarize-resources": "cv_experiment.summarize_resources",
}


def main(argv: Sequence[str] | None = None) -> None:
    args = list(sys.argv[1:] if argv is None else argv)
    parser = argparse.ArgumentParser(
        prog="esm-mppnet",
        description="ESM-MPPNet feature extraction, training, and evaluation pipeline.",
    )
    parser.add_argument("command", choices=sorted(COMMANDS))
    parser.add_argument("arguments", nargs=argparse.REMAINDER)
    if not args:
        parser.print_help()
        return
    parsed = parser.parse_args(args)
    module = importlib.import_module(COMMANDS[parsed.command])
    original = sys.argv
    try:
        sys.argv = [f"esm-mppnet {parsed.command}", *parsed.arguments]
        module.main()
    finally:
        sys.argv = original
