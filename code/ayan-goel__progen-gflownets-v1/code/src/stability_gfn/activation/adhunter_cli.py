"""Score only hash-frozen activation-study outputs with withheld ADhunter."""

import argparse
import json
import math
import time
from pathlib import Path

import numpy as np

from .adhunter_assets import DEFAULT_ASSETS, check_assets
from .assets import project_path, sha256
from .generation_evaluation import load_frozen_candidates, verify_generation_freeze

EVALUATOR_SOURCES = (
    "adhunter_assets.py", "adhunter_model.py", "adhunter_scorer.py", "adhunter_cli.py",
    "generation_evaluation.py",
)


def _verify_evaluator_contract(manifest, provenance):
    """Bind the current scorer and its assets to identities frozen before scoring."""
    artifacts = manifest["artifacts"]
    if artifacts["evaluator_manifest"]["sha256"] != provenance["manifest_sha256"]:
        raise ValueError("ADhunter assets differ from the frozen evaluator contract.")
    source_root = Path(__file__).parent
    for name in EVALUATOR_SOURCES:
        entry = artifacts.get(f"source/{name}")
        if entry is None or entry["sha256"] != sha256(source_root / name):
            raise ValueError(f"ADhunter implementation differs from frozen source: {name}")


def score_frozen_manifest(
    manifest_path, output, device="cpu", batch_size=16,
    assets=DEFAULT_ASSETS, data_root=None, *, scorer_factory=None,
):
    """Write one prediction per committed ID without filtering or reordering rows.

    ``scorer_factory`` supports tiny synthetic tests; the public CLI always uses
    the real pinned scorer. Exact duplicate tails share deterministic computation,
    but every original row remains in the output and its evaluation denominator.
    """
    started = time.monotonic()
    manifest_path = project_path(manifest_path).resolve()
    output = project_path(output).resolve()
    rows, manifest = load_frozen_candidates(manifest_path)
    provenance = check_assets(assets=assets, data_root=data_root)
    _verify_evaluator_contract(manifest, provenance)
    if batch_size < 1:
        raise ValueError("ADhunter batch size must be positive.")
    output.mkdir(parents=True, exist_ok=False)
    status_path = output / "status.json"
    status_path.write_text(json.dumps({"status": "running"}, indent=2) + "\n")
    try:
        if scorer_factory is None:
            # No ESM/model import occurs until the complete freeze has passed.
            from .adhunter_scorer import AdhunterScorer

            scorer_factory = AdhunterScorer
        scorer = scorer_factory(
            device=device, batch_size=batch_size, assets=assets, data_root=data_root
        )
        sequences = list(dict.fromkeys(row["tail"] for row in rows))
        print(
            f"ADhunter final evaluation: {len(rows)} frozen rows, "
            f"{len(sequences)} unique 53-residue tails", flush=True,
        )
        scores = {}
        # Chunk only for progress reporting; the scorer uses its smaller ESM batch.
        chunk_size = batch_size * 16
        for start in range(0, len(sequences), chunk_size):
            chunk = sequences[start:start + chunk_size]
            means, variances = scorer.predict_with_uncertainty(chunk)
            means = np.asarray(means)
            variances = np.asarray(variances)
            if (
                means.shape != (len(chunk),)
                or variances.shape != (len(chunk),)
                or not np.isfinite(means).all()
                or not np.isfinite(variances).all()
                or (variances < 0).any()
            ):
                raise RuntimeError("ADhunter returned invalid ensemble outputs.")
            for sequence, mean, variance in zip(chunk, means, variances):
                scores[sequence] = (float(mean), float(variance))
            print(
                f"ADhunter scored {min(start + chunk_size, len(sequences))}"
                f"/{len(sequences)} unique tails", flush=True,
            )
        # A changed input invalidates the result even if it changed during inference.
        verify_generation_freeze(manifest_path)
        _verify_evaluator_contract(manifest, provenance)
        with (output / "predictions.jsonl").open("x") as handle:
            for row in rows:
                mean, variance = scores[row["tail"]]
                handle.write(json.dumps({
                    "id": row["id"],
                    "adhunter_score": mean,
                    "ensemble_variance": variance,
                }, allow_nan=False) + "\n")
        final_provenance = {
            "final_manifest_sha256": sha256(manifest_path),
            "frozen_payload_sha256": manifest["manifest_sha256"],
            "candidates_sha256": manifest["artifacts"]["candidates"]["sha256"],
            "evaluator": scorer.provenance,
            "rows_requested": len(rows),
            "unique_tails_scored": len(sequences),
            "esm_forward_batches": math.ceil(len(sequences) / batch_size),
            "head_sequence_evaluations": 20 * len(sequences),
            "duplicates_retained_in_outputs": len(rows) - len(sequences),
            "predictions_sha256": sha256(output / "predictions.jsonl"),
            "elapsed_seconds": time.monotonic() - started,
            "outputs_selected_using_adhunter": False,
            "activity_threshold": None,
        }
        (output / "provenance.json").write_text(
            json.dumps(final_provenance, indent=2, allow_nan=False) + "\n"
        )
        status_path.write_text(json.dumps({
            "status": "complete", "rows": len(rows),
            "elapsed_seconds": time.monotonic() - started,
        }, indent=2) + "\n")
    except Exception as error:
        status_path.write_text(json.dumps({
            "status": "failed", "error": str(error),
            "elapsed_seconds": time.monotonic() - started,
        }, indent=2) + "\n")
        raise
    return output / "predictions.jsonl"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--device", choices=("cpu", "cuda"), default="cpu")
    parser.add_argument("--batch-size", type=int, default=16)
    parser.add_argument("--assets", default=DEFAULT_ASSETS)
    parser.add_argument("--data-root")
    args = parser.parse_args()
    print(score_frozen_manifest(
        args.manifest, args.output, args.device, args.batch_size,
        args.assets, args.data_root,
    ))
