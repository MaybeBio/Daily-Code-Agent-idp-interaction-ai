from pathlib import Path
import math
import sys

import torch
import torch.nn.functional as F


ROOT = Path(__file__).resolve().parents[2]

if str(ROOT) not in sys.path:
    sys.path.insert(
        0,
        str(ROOT),
    )


from src.objectives.phase5_o0 import (
    CLASS_ENCODING,
    CLASS_ORDER,
    build_o0_from_preprocessing_state,
    load_and_validate_preprocessing_state,
)


STATE_PATH = (
    ROOT
    / "outputs/manifests/"
      "phase5_baseline_preprocessing_state.json"
)


EXPECTED_STATE_SHA = (
    "1c2a3dcb4f55e331d6361e39e93b2adc038288760f9b474ae97d4e56fac2469e"
)


def sha256_file(path):

    import hashlib

    h = hashlib.sha256()

    with Path(path).open("rb") as f:

        for block in iter(
            lambda: f.read(8 * 1024 * 1024),
            b"",
        ):
            h.update(block)

    return h.hexdigest()


def assert_close(
    a,
    b,
    *,
    atol=1e-6,
    rtol=1e-6,
    message="tensor mismatch",
):

    if not torch.allclose(
        a,
        b,
        atol=atol,
        rtol=rtol,
    ):

        raise AssertionError(
            message
        )


def run():

    torch.manual_seed(
        20260709
    )


    # T00 — lineage/train-only state.
    if sha256_file(
        STATE_PATH
    ) != EXPECTED_STATE_SHA:

        raise AssertionError(
            "T00 preprocessing-state SHA mismatch."
        )

    state = load_and_validate_preprocessing_state(
        STATE_PATH
    )

    print(
        "[PASS] T00 preprocessing-state lineage and train-only guards"
    )


    # T01 — exact class weights.
    if tuple(
        state[
            "regime"
        ][
            "class_order"
        ]
    ) != CLASS_ORDER:

        raise AssertionError(
            "T01 class order mismatch."
        )

    if state[
        "regime"
    ][
        "encoding"
    ] != CLASS_ENCODING:

        raise AssertionError(
            "T01 class encoding mismatch."
        )

    total = sum(
        int(
            state[
                "regime"
            ][
                "counts"
            ][
                label
            ]
        )

        for label
        in CLASS_ORDER
    )

    for label in CLASS_ORDER:

        count = int(
            state[
                "regime"
            ][
                "counts"
            ][
                label
            ]
        )

        observed = float(
            state[
                "regime"
            ][
                "weights"
            ][
                label
            ]
        )

        expected = (
            total
            /
            (
                len(CLASS_ORDER)
                *
                count
            )
        )

        if not math.isclose(
            observed,
            expected,
            rel_tol=1e-12,
            abs_tol=1e-12,
        ):

            raise AssertionError(
                f"T01 class weight mismatch for {label}."
            )

    print(
        "[PASS] T01 exact training-only regime class-weight contract"
    )


    transform, objective = build_o0_from_preprocessing_state(
        STATE_PATH
    )


    # T02 — no trainable parameters in target/objective contract.
    if any(
        p.requires_grad
        for p
        in transform.parameters()
    ):

        raise AssertionError(
            "T02 target transform has trainable parameters."
        )

    if any(
        p.requires_grad
        for p
        in objective.parameters()
    ):

        raise AssertionError(
            "T02 objective has trainable parameters."
        )

    print(
        "[PASS] T02 frozen target-transform/objective construction"
    )


    # T03 — physical -> z -> physical.
    rg = torch.tensor(
        [12.5, 24.0, 39.25],
        dtype=torch.float32,
    )

    nu = torch.tensor(
        [0.41, 0.50, 0.58],
        dtype=torch.float32,
    )

    regime = torch.tensor(
        [0, 1, 2],
        dtype=torch.long,
    )

    targets = transform.standardize_targets(
        rg=rg,
        nu=nu,
        regime=regime,
    )

    assert_close(
        transform.inverse_rg(
            targets[
                "rg_z"
            ]
        ),
        rg,
        atol=2e-6,
        rtol=2e-6,
        message="T03 Rg round-trip failed.",
    )

    assert_close(
        transform.inverse_nu(
            targets[
                "nu_z"
            ]
        ),
        nu,
        atol=2e-7,
        rtol=2e-6,
        message="T03 nu round-trip failed.",
    )

    if not torch.equal(
        targets[
            "regime"
        ],
        regime,
    ):

        raise AssertionError(
            "T03 regime codes changed."
        )

    print(
        "[PASS] T03 target standardization/inverse-transform round trip"
    )


    # T04 — Huber(delta=1) exact known-value check.
    pred = torch.tensor(
        [0.0, 0.5, 2.0],
        dtype=torch.float32,
    )

    target = torch.zeros(
        3,
        dtype=torch.float32,
    )

    observed_huber = F.huber_loss(
        pred,
        target,
        delta=1.0,
        reduction="mean",
    )

    expected_huber = torch.tensor(
        (
            0.0
            +
            0.125
            +
            1.5
        )
        /
        3.0,
        dtype=torch.float32,
    )

    assert_close(
        observed_huber,
        expected_huber,
        atol=1e-7,
        rtol=1e-7,
        message="T04 Huber(delta=1) semantics failed.",
    )

    print(
        "[PASS] T04 Huber(delta=1.0) known-value contract"
    )


    # T05 — independently reproduce PyTorch weighted CE denominator.
    logits = torch.tensor(
        [
            [2.0, 0.0, -1.0],
            [0.0, 1.0, 0.5],
            [-1.0, 0.0, 2.0],
        ],
        dtype=torch.float32,
    )

    y = torch.tensor(
        [0, 1, 2],
        dtype=torch.long,
    )

    weights = (
        objective
        .class_weights
        .detach()
        .clone()
    )

    observed_ce = F.cross_entropy(
        logits,
        y,
        weight=weights,
        reduction="mean",
        label_smoothing=0.0,
    )

    log_probs = torch.log_softmax(
        logits,
        dim=-1,
    )

    numerator = -(
        weights[y]
        *
        log_probs[
            torch.arange(
                len(y)
            ),
            y,
        ]
    ).sum()

    denominator = weights[
        y
    ].sum()

    manual_ce = (
        numerator
        /
        denominator
    )

    assert_close(
        observed_ce,
        manual_ce,
        atol=1e-7,
        rtol=1e-7,
        message="T05 weighted-CE semantics failed.",
    )

    print(
        "[PASS] T05 class-weighted CE reduction contract"
    )


    # T06 — exact O0 loss combination.
    output = {

        "rg_z":
            torch.tensor(
                [0.0, 0.5, 2.0],
                dtype=torch.float32,
                requires_grad=True,
            ),

        "nu_z":
            torch.tensor(
                [0.0, -0.5, -2.0],
                dtype=torch.float32,
                requires_grad=True,
            ),

        "regime_logits":
            logits.clone()
            .detach()
            .requires_grad_(),
    }

    target_dict = {

        "rg_z":
            torch.zeros(
                3,
                dtype=torch.float32,
            ),

        "nu_z":
            torch.zeros(
                3,
                dtype=torch.float32,
            ),

        "regime":
            y,
    }

    losses = objective(
        output,
        target_dict,
    )

    expected_keys = {
        "loss_rg",
        "loss_nu",
        "loss_regime",
        "loss_data",
        "loss_total",
    }

    if set(
        losses
    ) != expected_keys:

        raise AssertionError(
            "T06 O0 loss-key contract failed."
        )

    manual_data = torch.stack(
        [
            losses[
                "loss_rg"
            ],
            losses[
                "loss_nu"
            ],
            losses[
                "loss_regime"
            ],
        ]
    ).mean()

    assert_close(
        losses[
            "loss_data"
        ],
        manual_data,
        atol=0.0,
        rtol=0.0,
        message="T06 L_data arithmetic mean failed.",
    )

    assert_close(
        losses[
            "loss_total"
        ],
        losses[
            "loss_data"
        ],
        atol=0.0,
        rtol=0.0,
        message="T06 O0 loss_total != loss_data.",
    )

    print(
        "[PASS] T06 O0 three-component arithmetic-mean contract"
    )


    # T07 — gradients reach all prediction branches.
    losses[
        "loss_total"
    ].backward()

    for key in (
        "rg_z",
        "nu_z",
        "regime_logits",
    ):

        grad = output[
            key
        ].grad

        if grad is None:

            raise AssertionError(
                f"T07 no gradient for {key}."
            )

        if not torch.isfinite(
            grad
        ).all().item():

            raise AssertionError(
                f"T07 non-finite gradient for {key}."
            )

    print(
        "[PASS] T07 O0 differentiability to all prediction branches"
    )


    # T08 — decode standardized predictions to physical units/probabilities.
    decoded = transform.decode_predictions(
        {

            "rg_z":
                torch.tensor(
                    [-1.0, 0.0, 1.0],
                    dtype=torch.float32,
                ),

            "nu_z":
                torch.tensor(
                    [-1.0, 0.0, 1.0],
                    dtype=torch.float32,
                ),

            "regime_logits":
                torch.tensor(
                    [
                        [3.0, 1.0, 0.0],
                        [0.0, 3.0, 1.0],
                        [0.0, 1.0, 3.0],
                    ],
                    dtype=torch.float32,
                ),
        }
    )

    if tuple(
        decoded[
            "regime_probabilities"
        ].shape
    ) != (3, 3):

        raise AssertionError(
            "T08 regime probability shape mismatch."
        )

    assert_close(
        decoded[
            "regime_probabilities"
        ].sum(
            dim=1
        ),
        torch.ones(
            3
        ),
        atol=1e-6,
        rtol=1e-6,
        message=(
            "T08 regime probabilities "
            "do not sum to one."
        ),
    )

    expected_pred = torch.tensor(
        [0, 1, 2],
        dtype=torch.long,
    )

    if not torch.equal(
        decoded[
            "regime_predicted_class"
        ],
        expected_pred,
    ):

        raise AssertionError(
            "T08 predicted classes mismatch."
        )

    print(
        "[PASS] T08 prediction inverse-transform/probability contract"
    )


    # T09 — invalid class must fail closed.
    try:

        transform.standardize_targets(
            rg=torch.tensor(
                [20.0]
            ),
            nu=torch.tensor(
                [0.5]
            ),
            regime=torch.tensor(
                [3]
            ),
        )

    except ValueError:
        pass

    else:

        raise AssertionError(
            "T09 invalid regime code did not fail closed."
        )

    print(
        "[PASS] T09 invalid regime-code guard"
    )


    # T10 — shape mismatch must fail closed.
    try:

        objective(
            {
                "rg_z":
                    torch.zeros(
                        2
                    ),

                "nu_z":
                    torch.zeros(
                        2
                    ),

                "regime_logits":
                    torch.zeros(
                        3,
                        3,
                    ),
            },
            {
                "rg_z":
                    torch.zeros(
                        2
                    ),

                "nu_z":
                    torch.zeros(
                        2
                    ),

                "regime":
                    torch.zeros(
                        2,
                        dtype=torch.long,
                    ),
            },
        )

    except ValueError:
        pass

    else:

        raise AssertionError(
            "T10 shape mismatch did not fail closed."
        )

    print(
        "[PASS] T10 output/target shape guard"
    )

    print(
        "[PASS] ALL PHASE-5 O0 OBJECTIVE TESTS PASSED"
    )


if __name__ == "__main__":

    run()
