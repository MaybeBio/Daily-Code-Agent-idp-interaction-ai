from pathlib import Path
import sys

import torch


ROOT = Path(__file__).resolve().parents[2]

if str(ROOT) not in sys.path:

    sys.path.insert(
        0,
        str(ROOT),
    )


from src.objectives.phase5_o0 import (
    FrozenTargetTransform,
    O0SupervisedObjective,
)

from src.objectives.phase5_o1 import (
    O1PhysicsObjective,
)


FLORY_A = 2.33973799841037


def require(
    condition,
    message,
):

    if not bool(
        condition
    ):

        raise AssertionError(
            message
        )


def run():

    transform = FrozenTargetTransform(
        rg_mean=0.0,
        rg_scale=1.0,
        nu_mean=0.0,
        nu_scale=1.0,
    )


    o0 = O0SupervisedObjective(
        class_weights=[
            2.0,
            0.5,
            10.0,
        ],
        huber_delta=1.0,
    )


    o1 = O1PhysicsObjective(
        o0_objective=o0,
        flory_prefactor=FLORY_A,
        rg_scale=1.0,
        beta=0.05,
        nu_lower=0.45,
        nu_upper=0.55,
    )


    # ==============================================================================================
    # T01 — Exact Flory relation + consistent regime heads.
    # ==============================================================================================

    nu = torch.tensor(
        [
            0.40,
            0.50,
            0.60,
        ],
        dtype=torch.float32,
    )


    length = torch.tensor(
        [
            50,
            100,
            150,
        ],
        dtype=torch.long,
    )


    rg = (
        FLORY_A
        *
        torch.exp(
            nu
            *
            torch.log(
                length.float()
            )
        )
    )


    logits = torch.tensor(
        [
            [
                40.0,
                -40.0,
                -40.0,
            ],
            [
                -40.0,
                40.0,
                -40.0,
            ],
            [
                -40.0,
                -40.0,
                40.0,
            ],
        ],
        dtype=torch.float32,
    )


    output = {

        "rg_z":
            rg.clone()
            .detach()
            .requires_grad_(),

        "nu_z":
            nu.clone()
            .detach()
            .requires_grad_(),

        "regime_logits":
            logits.clone()
            .detach()
            .requires_grad_(),
    }


    targets = {

        "rg_z":
            rg.detach(),

        "nu_z":
            nu.detach(),

        "regime":
            torch.tensor(
                [
                    0,
                    1,
                    2,
                ],
                dtype=torch.long,
            ),
    }


    losses = o1(
        output,
        targets,
        {
            "length":
                length
        },
        transform,
    )


    require(
        abs(
            float(
                losses[
                    "loss_flory"
                ].item()
            )
        )
        <
        1e-8,
        (
            "T01 exact Flory relation "
            "did not yield ~zero penalty."
        ),
    )


    require(
        float(
            losses[
                "loss_regime_coherence"
            ].item()
        )
        <
        1e-6,
        (
            "T01 consistent regime heads "
            "did not yield ~zero penalty."
        ),
    )


    print(
        "[PASS] T01 exact Flory + consistent "
        "regime zero-penalty contract"
    )


    # ==============================================================================================
    # T02 — Contradictory predicted nu / regime probability.
    # ==============================================================================================

    bad_output = {

        # FIX:
        # This must be one sample, not the full three-sample rg tensor.
        "rg_z":
            rg[
                :1
            ].clone(),

        "nu_z":
            torch.tensor(
                [
                    0.60
                ],
                dtype=torch.float32,
                requires_grad=True,
            ),

        "regime_logits":
            torch.tensor(
                [
                    [
                        40.0,
                        -40.0,
                        -40.0,
                    ]
                ],
                dtype=torch.float32,
                requires_grad=True,
            ),
    }


    bad_losses = o1(
        bad_output,
        {

            "rg_z":
                rg[
                    :1
                ],

            "nu_z":
                torch.tensor(
                    [
                        0.60
                    ],
                    dtype=torch.float32,
                ),

            "regime":
                torch.tensor(
                    [
                        0
                    ],
                    dtype=torch.long,
                ),
        },
        {
            "length":
                length[
                    :1
                ]
        },
        transform,
    )


    require(
        float(
            bad_losses[
                "loss_regime_coherence"
            ].item()
        )
        >
        0.0,
        (
            "T02 contradictory nu/class heads "
            "were not penalized."
        ),
    )


    print(
        "[PASS] T02 contradictory "
        "nu/class-head coherence penalty"
    )


    # ==============================================================================================
    # T03 — Exact total equation.
    # ==============================================================================================

    expected_total = (
        losses[
            "loss_data"
        ]
        +
        0.05
        *
        (
            losses[
                "loss_flory"
            ]
            +
            losses[
                "loss_regime_coherence"
            ]
        )
    )


    require(
        torch.allclose(
            losses[
                "loss_total"
            ],
            expected_total,
            atol=0.0,
            rtol=0.0,
        ),
        (
            "T03 O1 total equation failed."
        ),
    )


    print(
        "[PASS] T03 O1 total-loss equation"
    )


    # ==============================================================================================
    # T04 — Gradients reach all three model-output branches.
    # ==============================================================================================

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


        require(
            grad is not None,
            (
                f"T04 no gradient for {key}."
            ),
        )


        require(
            torch.isfinite(
                grad
            ).all().item(),
            (
                f"T04 non-finite gradient "
                f"for {key}."
            ),
        )


    print(
        "[PASS] T04 O1 gradients reach "
        "all prediction heads"
    )


    # ==============================================================================================
    # T05 — Missing chain length must fail closed.
    # ==============================================================================================

    try:

        o1(
            output,
            targets,
            {},
            transform,
        )

    except ValueError:

        pass

    else:

        raise AssertionError(
            (
                "T05 missing chain length "
                "did not fail closed."
            )
        )


    print(
        "[PASS] T05 missing-length guard"
    )


    print(
        "[PASS] ALL PHASE-5 O1 OBJECTIVE TESTS PASSED"
    )


if __name__ == "__main__":

    run()
