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

from src.objectives.phase5_o1 import (
    O1PhysicsObjective,
)

from src.train.phase5_engine import (
    make_o1_loss_adapter,
    run_epoch,
)


class DummyModel(nn.Module):

    def __init__(
        self,
    ):

        super().__init__()

        self.anchor = nn.Parameter(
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

        # features columns:
        #   0 = rg prediction
        #   1 = nu prediction
        #   2..4 = logits

        return {

            "rg_z":
                features[
                    :,
                    0
                ]
                +
                self.anchor
                *
                0.0,

            "nu_z":
                features[
                    :,
                    1
                ]
                +
                self.anchor
                *
                0.0,

            "regime_logits":
                features[
                    :,
                    2:5
                ]
                +
                self.anchor
                *
                0.0,
        }


def make_batch(
    rows,
    regimes,
    lengths,
):

    rows = torch.tensor(
        rows,
        dtype=torch.float32,
    )


    n = int(
        rows.shape[
            0
        ]
    )


    return {

        "representation_kind":
            "fixed",

        "features":
            rows,

        "temperature_z":
            torch.zeros(
                n,
                1,
            ),

        "rg":
            torch.zeros(
                n,
            ),

        "nu":
            torch.zeros(
                n,
            ),

        "regime":
            torch.tensor(
                regimes,
                dtype=torch.long,
            ),

        "length":
            torch.tensor(
                lengths,
                dtype=torch.long,
            ),
    }


def assert_close(
    a,
    b,
    name,
):

    a = float(
        a
    )

    b = float(
        b
    )


    if abs(
        a
        -
        b
    ) > (
        2e-6
        +
        2e-6
        *
        abs(
            b
        )
    ):

        raise AssertionError(
            f"{name}: {a} != {b}"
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
        flory_prefactor=2.3,
        rg_scale=1.0,
        beta=0.05,
        nu_lower=0.45,
        nu_upper=0.55,
    )


    adapter = make_o1_loss_adapter(
        o1
    )


    model = DummyModel()


    batch1 = make_batch(

        rows=[
            [
                15.0,
                0.40,
                4.0,
                0.0,
                0.0,
            ],
            [
                20.0,
                0.48,
                3.0,
                1.0,
                0.0,
            ],
        ],

        regimes=[
            0,
            1,
        ],

        lengths=[
            50,
            100,
        ],
    )


    batch2 = make_batch(

        rows=[
            [
                30.0,
                0.60,
                0.0,
                0.0,
                4.0,
            ],
        ],

        regimes=[
            2,
        ],

        lengths=[
            150,
        ],
    )


    epoch = run_epoch(
        model=model,
        loader=[
            batch1,
            batch2,
        ],
        transform=transform,
        loss_adapter=adapter,
        device=torch.device(
            "cpu"
        ),
        optimizer=None,
        training=False,
    )


    # Direct full-epoch evaluation.

    features = torch.cat(
        [
            batch1[
                "features"
            ],
            batch2[
                "features"
            ],
        ],
        dim=0,
    )


    length = torch.cat(
        [
            batch1[
                "length"
            ],
            batch2[
                "length"
            ],
        ],
        dim=0,
    )


    regime = torch.cat(
        [
            batch1[
                "regime"
            ],
            batch2[
                "regime"
            ],
        ],
        dim=0,
    )


    with torch.no_grad():

        output = model(
            features,
            torch.zeros(
                3,
                1,
            ),
        )


        direct = o1(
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
                    regime,
            },
            {
                "length":
                    length
            },
            transform,
        )


    for key in (

        "loss_rg",
        "loss_nu",
        "loss_regime",
        "loss_data",

        "loss_flory",
        "loss_regime_coherence",
        "loss_physics",

        "loss_total",
    ):

        assert_close(
            epoch[
                key
            ],
            direct[
                key
            ].item(),
            key,
        )


    print(
        "[PASS] T01 run_epoch equals direct "
        "full-epoch O1 objective"
    )


    print(
        "[PASS] ALL CELL-12 EXACT-O1-EPOCH TESTS PASSED"
    )


if __name__ == "__main__":

    run()
