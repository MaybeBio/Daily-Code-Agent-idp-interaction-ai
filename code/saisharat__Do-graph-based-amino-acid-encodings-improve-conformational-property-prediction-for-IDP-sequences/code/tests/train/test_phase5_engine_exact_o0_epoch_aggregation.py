from pathlib import Path
import sys

import torch
from torch import nn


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

from src.train.phase5_engine import (
    ExactO0EpochAccumulator,
    make_o0_loss_adapter,
    run_epoch,
)


def assert_close(
    a,
    b,
    *,
    atol=1e-7,
    rtol=1e-7,
    message="values differ",
):

    a = float(a)
    b = float(b)

    if abs(
        a - b
    ) > (
        atol
        +
        rtol
        *
        abs(b)
    ):

        raise AssertionError(
            f"{message}: {a} vs {b}"
        )


class DummyFixedModel(nn.Module):

    def __init__(
        self,
    ) -> None:

        super().__init__()

        # Parameter exists only so this remains a legal nn.Module.
        # No optimizer is used in this test.
        self.bias = nn.Parameter(
            torch.tensor(
                0.0
            )
        )


    def forward(
        self,
        features,
        temperature_z,
    ):

        del temperature_z

        batch_size = int(
            features.shape[0]
        )

        rg_z = (
            torch.zeros(
                batch_size,
                device=features.device,
            )
            +
            self.bias
            *
            0.0
        )

        nu_z = (
            torch.zeros(
                batch_size,
                device=features.device,
            )
            +
            self.bias
            *
            0.0
        )

        logits = torch.tensor(
            [
                0.2,
                0.1,
                -0.3,
            ],
            dtype=torch.float32,
            device=features.device,
        ).reshape(
            1,
            3,
        ).repeat(
            batch_size,
            1,
        )

        return {
            "rg_z":
                rg_z,

            "nu_z":
                nu_z,

            "regime_logits":
                logits,
        }


def make_batch(
    regimes,
):

    n = len(
        regimes
    )

    return {
        "representation_kind":
            "fixed",

        "features":
            torch.zeros(
                n,
                2,
                dtype=torch.float32,
            ),

        "temperature_z":
            torch.zeros(
                n,
                1,
                dtype=torch.float32,
            ),

        "rg":
            torch.zeros(
                n,
                dtype=torch.float32,
            ),

        "nu":
            torch.zeros(
                n,
                dtype=torch.float32,
            ),

        "regime":
            torch.tensor(
                regimes,
                dtype=torch.long,
            ),
    }


def run():

    # ----------------------------------------------------------------------
    # T01 — direct accumulator denominator defense.
    # ----------------------------------------------------------------------

    accumulator = ExactO0EpochAccumulator()

    weights = [
        2.0,
        0.5,
        10.0,
    ]

    losses1 = {
        "loss_rg":
            torch.tensor(0.2),

        "loss_nu":
            torch.tensor(0.4),

        "loss_regime":
            torch.tensor(1.0),

        "loss_data":
            torch.tensor(
                (0.2 + 0.4 + 1.0) / 3.0
            ),

        "loss_total":
            torch.tensor(
                (0.2 + 0.4 + 1.0) / 3.0
            ),
    }

    losses2 = {
        "loss_rg":
            torch.tensor(0.8),

        "loss_nu":
            torch.tensor(1.0),

        "loss_regime":
            torch.tensor(3.0),

        "loss_data":
            torch.tensor(
                (0.8 + 1.0 + 3.0) / 3.0
            ),

        "loss_total":
            torch.tensor(
                (0.8 + 1.0 + 3.0) / 3.0
            ),
    }


    accumulator.update(
        losses=losses1,
        regime_target=torch.tensor(
            [0, 0],
            dtype=torch.long,
        ),
        class_weights=weights,
        batch_size=2,
    )

    accumulator.update(
        losses=losses2,
        regime_target=torch.tensor(
            [2],
            dtype=torch.long,
        ),
        class_weights=weights,
        batch_size=1,
    )

    result = accumulator.finalize()


    expected_rg = (
        0.2 * 2
        +
        0.8
    ) / 3.0

    expected_nu = (
        0.4 * 2
        +
        1.0
    ) / 3.0

    expected_ce = (
        1.0
        *
        4.0
        +
        3.0
        *
        10.0
    ) / 14.0

    expected_data = (
        expected_rg
        +
        expected_nu
        +
        expected_ce
    ) / 3.0


    assert_close(
        result[
            "loss_rg"
        ],
        expected_rg,
        message="T01 exact Rg aggregation failed",
    )

    assert_close(
        result[
            "loss_nu"
        ],
        expected_nu,
        message="T01 exact nu aggregation failed",
    )

    assert_close(
        result[
            "loss_regime"
        ],
        expected_ce,
        message="T01 exact weighted CE aggregation failed",
    )

    assert_close(
        result[
            "loss_total"
        ],
        expected_data,
        message="T01 exact O0 total aggregation failed",
    )


    print(
        "[PASS] T01 exact weighted-CE denominator accumulator"
    )


    # ----------------------------------------------------------------------
    # T02 — make_o0_loss_adapter exposes frozen aggregation metadata.
    # ----------------------------------------------------------------------

    objective = O0SupervisedObjective(
        class_weights=weights,
        huber_delta=1.0,
    )

    adapter = make_o0_loss_adapter(
        objective
    )


    if getattr(
        adapter,
        "_resobj2_objective_id",
        None,
    ) != "O0_supervised_baseline":

        raise AssertionError(
            "T02 objective aggregation metadata missing."
        )


    if tuple(
        getattr(
            adapter,
            "_resobj2_class_weights",
            (),
        )
    ) != tuple(
        weights
    ):

        raise AssertionError(
            "T02 class-weight metadata mismatch."
        )


    print(
        "[PASS] T02 O0 aggregation metadata contract"
    )


    # ----------------------------------------------------------------------
    # T03 — run_epoch() equals direct full-epoch objective.
    #
    # Two deliberately unequal batches:
    #     batch A: classes [0,0]
    #     batch B: class [2]
    #
    # This specifically fails under ordinary batch-size averaging
    # of weighted CE.
    # ----------------------------------------------------------------------

    transform = FrozenTargetTransform(
        rg_mean=0.0,
        rg_scale=1.0,
        nu_mean=0.0,
        nu_scale=1.0,
    )

    model = DummyFixedModel()

    loader = [
        make_batch(
            [0, 0]
        ),
        make_batch(
            [2]
        ),
    ]


    epoch_result = run_epoch(
        model=model,
        loader=loader,
        transform=transform,
        loss_adapter=adapter,
        device=torch.device(
            "cpu"
        ),
        optimizer=None,
        training=False,
    )


    with torch.no_grad():

        full_features = torch.zeros(
            3,
            2,
        )

        full_temp = torch.zeros(
            3,
            1,
        )

        output = model(
            full_features,
            full_temp,
        )

        direct_losses = objective(
            output,
            {
                "rg_z":
                    torch.zeros(
                        3
                    ),

                "nu_z":
                    torch.zeros(
                        3
                    ),

                "regime":
                    torch.tensor(
                        [0, 0, 2],
                        dtype=torch.long,
                    ),
            },
        )


    for key in (
        "loss_rg",
        "loss_nu",
        "loss_regime",
        "loss_data",
        "loss_total",
    ):

        assert_close(
            epoch_result[
                key
            ],
            direct_losses[
                key
            ].item(),
            atol=2e-7,
            rtol=2e-7,
            message=(
                f"T03 full-epoch equality failed for {key}"
            ),
        )


    print(
        "[PASS] T03 run_epoch equals direct full-epoch O0 objective"
    )


    # ----------------------------------------------------------------------
    # T04 — fail closed for an adapter lacking declared aggregation.
    # ----------------------------------------------------------------------

    def undeclared_adapter(
        output,
        targets,
        batch,
        transform,
    ):

        del output
        del targets
        del batch
        del transform

        raise AssertionError(
            "Undeclared adapter must never execute."
        )


    try:

        run_epoch(
            model=model,
            loader=loader,
            transform=transform,
            loss_adapter=undeclared_adapter,
            device=torch.device(
                "cpu"
            ),
            optimizer=None,
            training=False,
        )

    except RuntimeError:
        pass

    else:

        raise AssertionError(
            "T04 undeclared aggregation did not fail closed."
        )


    print(
        "[PASS] T04 undeclared objective aggregation fails closed"
    )


    print(
        "[PASS] ALL CELL-11R EXACT-EPOCH-AGGREGATION TESTS PASSED"
    )


if __name__ == "__main__":

    run()
