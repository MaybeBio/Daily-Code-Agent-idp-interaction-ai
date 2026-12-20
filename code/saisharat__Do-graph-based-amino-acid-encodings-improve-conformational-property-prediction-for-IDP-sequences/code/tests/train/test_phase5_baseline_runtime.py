from pathlib import Path
import tempfile
import sys

import numpy as np
import pandas as pd
import torch


ROOT = Path(__file__).resolve().parents[2]

if str(ROOT) not in sys.path:

    sys.path.insert(
        0,
        str(ROOT),
    )


from src.eval.phase5_metrics import (
    classification_metrics,
    regression_metrics,
    multitask_metrics,
)

from src.train.phase5_engine import (
    EarlyStoppingState,
    atomic_torch_save,
    atomic_write_parquet,
    build_run_identity,
    capture_rng_state,
    configure_reproducibility,
    load_checkpoint,
    restore_rng_state,
)


def run():

    # ======================================================================
    # T01 — Regression metrics.
    # ======================================================================

    y = np.asarray(
        [
            1.0,
            2.0,
            3.0,
        ]
    )

    metrics = regression_metrics(
        y,
        y,
    )

    if not (
        metrics[
            "r2"
        ]
        ==
        1.0
        and
        metrics[
            "rmse"
        ]
        ==
        0.0
        and
        metrics[
            "mae"
        ]
        ==
        0.0
    ):

        raise AssertionError(
            "T01 perfect regression metric contract failed."
        )

    print(
        "[PASS] T01 regression metric contract"
    )


    # ======================================================================
    # T02 — Classification metrics.
    # ======================================================================

    labels = np.asarray(
        [
            0,
            1,
            2,
            0,
            1,
            2,
        ]
    )

    cls = classification_metrics(
        labels,
        labels,
    )

    if not (
        cls[
            "accuracy"
        ]
        ==
        1.0
        and
        cls[
            "macro_f1"
        ]
        ==
        1.0
        and
        cls[
            "mcc"
        ]
        ==
        1.0
    ):

        raise AssertionError(
            "T02 perfect classification metric contract failed."
        )

    print(
        "[PASS] T02 classification metric contract"
    )


    # ======================================================================
    # T03 — Full metric surface.
    # ======================================================================

    full = multitask_metrics(
        rg_true=y,
        rg_pred=y,
        nu_true=y,
        nu_pred=y,
        regime_true=labels,
        regime_pred=labels,
    )

    if set(
        full
    ) != {
        "rg",
        "nu",
        "folding_regime",
    }:

        raise AssertionError(
            "T03 multitask metric surface failed."
        )

    print(
        "[PASS] T03 multitask metric surface"
    )


    # ======================================================================
    # T04 — Reproducibility/RNG restoration.
    # ======================================================================

    configure_reproducibility(
        20260709
    )

    state = capture_rng_state()

    a = torch.randn(
        5
    )

    restore_rng_state(
        state
    )

    b = torch.randn(
        5
    )

    if not torch.equal(
        a,
        b,
    ):

        raise AssertionError(
            "T04 torch RNG restoration failed."
        )

    print(
        "[PASS] T04 deterministic RNG restoration"
    )


    # ======================================================================
    # T05 — Early-stopping semantics.
    # ======================================================================

    es = EarlyStoppingState()

    improved = es.update(
        value=1.0,
        epoch=0,
        min_delta=0.0,
    )

    if not improved:

        raise AssertionError(
            "T05 initial validation value was not accepted."
        )

    for epoch in range(
        1,
        16,
    ):

        es.update(
            value=1.1,
            epoch=epoch,
            min_delta=0.0,
        )

    if not es.should_stop(
        completed_epochs=16,
        minimum_epochs=5,
        patience=15,
    ):

        raise AssertionError(
            "T05 patience=15 semantics failed."
        )

    print(
        "[PASS] T05 early-stopping patience contract"
    )


    # ======================================================================
    # T06 — Canonical run hash determinism.
    # ======================================================================

    kwargs = dict(
        model_id="MTEST",
        encoder_id="COUNT20",
        objective_id="O0_supervised_baseline",
        seed=20260709,
        dataset_id="TEST_ONLY",
        split_protocol_sha256="a" * 64,
        architecture_config={
            "hidden_dims": [
                256,
                128,
            ]
        },
        training_protocol_sha256="b" * 64,
        preprocessing_state_sha256="c" * 64,
        o0_contract_sha256="d" * 64,
        short_hash_length=12,
    )

    a = build_run_identity(
        **kwargs
    )

    b = build_run_identity(
        **kwargs
    )

    if a != b:

        raise AssertionError(
            "T06 run identity is not deterministic."
        )

    if len(
        a[
            "config_hash12"
        ]
    ) != 12:

        raise AssertionError(
            "T06 short config hash length failed."
        )

    print(
        "[PASS] T06 deterministic run/config hash contract"
    )


    # ======================================================================
    # T07 — Atomic checkpoint + arbitrary RNG-state round-trip.
    # ======================================================================

    with tempfile.TemporaryDirectory() as td:

        checkpoint_path = (
            Path(td)
            / "checkpoint.pt"
        )

        configure_reproducibility(
            20260709
        )

        model = torch.nn.Linear(
            3,
            2,
        )

        optimizer = torch.optim.AdamW(
            model.parameters(),
            lr=1e-3,
        )

        checkpoint = {
            "epoch":
                4,

            "config_hash":
                "abc123",

            "model_state":
                model.state_dict(),

            "optimizer_state":
                optimizer.state_dict(),

            "rng_state":
                capture_rng_state(),
        }

        atomic_torch_save(
            checkpoint,
            checkpoint_path,
        )

        loaded = load_checkpoint(
            checkpoint_path
        )

        if loaded[
            "epoch"
        ] != 4:

            raise AssertionError(
                "T07 checkpoint epoch round-trip failed."
            )

        if loaded[
            "config_hash"
        ] != "abc123":

            raise AssertionError(
                "T07 checkpoint config-hash round-trip failed."
            )

    print(
        "[PASS] T07 atomic checkpoint round-trip"
    )


    # ======================================================================
    # T08 — Atomic Parquet prediction persistence.
    # ======================================================================

    with tempfile.TemporaryDirectory() as td:

        path = (
            Path(td)
            / "predictions.parquet"
        )

        frame = pd.DataFrame(
            {
                "observation_id": [
                    "obs1",
                    "obs2",
                ],

                "rg_true": [
                    20.0,
                    21.0,
                ],

                "rg_pred": [
                    19.9,
                    21.2,
                ],
            }
        )

        atomic_write_parquet(
            frame,
            path,
        )

        loaded = pd.read_parquet(
            path,
            engine="pyarrow",
        )

        if not loaded.equals(
            frame
        ):

            raise AssertionError(
                "T08 Parquet round-trip failed."
            )

    print(
        "[PASS] T08 atomic Parquet round-trip"
    )


    print(
        "[PASS] ALL PHASE-5 BASELINE RUNTIME UNIT TESTS PASSED"
    )


if __name__ == "__main__":

    run()
