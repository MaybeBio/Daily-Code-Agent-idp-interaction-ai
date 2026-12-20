from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, Mapping
import math

import torch
from torch import Tensor, nn
import torch.nn.functional as F


from src.objectives.phase5_o0 import (
    build_o0_from_preprocessing_state,
)


def _require(
    condition: bool,
    message: str,
) -> None:

    if not bool(condition):
        raise ValueError(message)


class O1PhysicsObjective(nn.Module):

    def __init__(
        self,
        *,
        o0_objective: nn.Module,
        flory_prefactor: float,
        rg_scale: float,
        beta: float = 0.05,
        nu_lower: float = 0.45,
        nu_upper: float = 0.55,
    ) -> None:

        super().__init__()

        _require(
            math.isfinite(
                float(
                    flory_prefactor
                )
            )
            and
            float(
                flory_prefactor
            )
            >
            0.0,
            (
                "Flory prefactor must be "
                "positive and finite."
            ),
        )

        _require(
            math.isfinite(
                float(
                    rg_scale
                )
            )
            and
            float(
                rg_scale
            )
            >
            0.0,
            (
                "Rg normalization scale must "
                "be positive and finite."
            ),
        )

        _require(
            0.01
            <=
            float(
                beta
            )
            <=
            0.10,
            (
                "beta must remain inside "
                "the frozen initial O1 range."
            ),
        )

        _require(
            float(
                nu_lower
            )
            <
            float(
                nu_upper
            ),
            (
                "nu_lower must be below nu_upper."
            ),
        )

        self.o0 = o0_objective

        self.register_buffer(
            "flory_prefactor",
            torch.tensor(
                float(
                    flory_prefactor
                ),
                dtype=torch.float32,
            ),
        )

        self.register_buffer(
            "rg_scale",
            torch.tensor(
                float(
                    rg_scale
                ),
                dtype=torch.float32,
            ),
        )

        self.beta = float(
            beta
        )

        self.nu_lower = float(
            nu_lower
        )

        self.nu_upper = float(
            nu_upper
        )

        self.regime_scale = (
            self.nu_upper
            -
            self.nu_lower
        )


    @property
    def class_weights(
        self,
    ) -> Tensor:

        return self.o0.class_weights


    def forward(
        self,
        output: Mapping[str, Tensor],
        targets: Mapping[str, Tensor],
        batch: Mapping[str, Any],
        transform: nn.Module,
    ) -> Dict[str, Tensor]:

        o0 = self.o0(
            output,
            targets,
        )

        if "length" not in batch:

            raise ValueError(
                "O1 requires raw chain length "
                "in batch['length']."
            )


        length = batch[
            "length"
        ]


        _require(
            isinstance(
                length,
                Tensor,
            ),
            (
                "batch['length'] must be "
                "a tensor."
            ),
        )


        _require(
            length.ndim
            ==
            1,
            (
                "batch['length'] must have "
                "shape (B,), "
                f"got {tuple(length.shape)}."
            ),
        )


        decoded = transform.decode_predictions(
            output
        )


        rg_pred = decoded[
            "rg"
        ]

        nu_pred = decoded[
            "nu"
        ]

        probabilities = decoded[
            "regime_probabilities"
        ]


        _require(
            int(
                length.shape[
                    0
                ]
            )
            ==
            int(
                rg_pred.shape[
                    0
                ]
            ),
            (
                "O1 length/prediction "
                "batch mismatch."
            ),
        )


        length_f = length.to(
            device=rg_pred.device,
            dtype=rg_pred.dtype,
        )


        _require(
            torch.isfinite(
                length_f
            ).all().item()
            and
            torch.all(
                length_f
                >
                0
            ).item(),
            (
                "O1 chain lengths must be "
                "positive and finite."
            ),
        )


        log_n = torch.log(
            length_f
        )


        expected_rg = (
            self.flory_prefactor.to(
                device=rg_pred.device,
                dtype=rg_pred.dtype,
            )
            *
            torch.exp(
                nu_pred
                *
                log_n
            )
        )


        _require(
            torch.isfinite(
                expected_rg
            ).all().item(),
            (
                "Non-finite Flory expectation; "
                "refusing silent exponent clipping."
            ),
        )


        flory_residual = (
            rg_pred
            -
            expected_rg
        ) / self.rg_scale.to(
            device=rg_pred.device,
            dtype=rg_pred.dtype,
        )


        loss_flory = torch.mean(
            flory_residual
            *
            flory_residual
        )


        width = float(
            self.regime_scale
        )


        v_collapsed = (
            F.relu(
                nu_pred
                -
                self.nu_lower
            )
            /
            width
        ) ** 2


        v_intermediate = (
            F.relu(
                self.nu_lower
                -
                nu_pred
            )
            /
            width
        ) ** 2 + (
            F.relu(
                nu_pred
                -
                self.nu_upper
            )
            /
            width
        ) ** 2


        v_expanded = (
            F.relu(
                self.nu_upper
                -
                nu_pred
            )
            /
            width
        ) ** 2


        loss_regime_coherence = torch.mean(

            probabilities[
                :,
                0
            ]
            *
            v_collapsed

            +

            probabilities[
                :,
                1
            ]
            *
            v_intermediate

            +

            probabilities[
                :,
                2
            ]
            *
            v_expanded
        )


        loss_physics = (
            loss_flory
            +
            loss_regime_coherence
        )


        loss_total = (
            o0[
                "loss_data"
            ]
            +
            self.beta
            *
            loss_physics
        )


        for name, value in (
            (
                "loss_flory",
                loss_flory,
            ),
            (
                "loss_regime_coherence",
                loss_regime_coherence,
            ),
            (
                "loss_physics",
                loss_physics,
            ),
            (
                "loss_total",
                loss_total,
            ),
        ):

            _require(
                torch.isfinite(
                    value
                ).item(),
                f"{name} is non-finite.",
            )


        return {

            "loss_rg":
                o0[
                    "loss_rg"
                ],

            "loss_nu":
                o0[
                    "loss_nu"
                ],

            "loss_regime":
                o0[
                    "loss_regime"
                ],

            "loss_data":
                o0[
                    "loss_data"
                ],

            "loss_flory":
                loss_flory,

            "loss_regime_coherence":
                loss_regime_coherence,

            "loss_physics":
                loss_physics,

            "loss_total":
                loss_total,
        }


def build_o1_from_preprocessing_state(
    state_path: str | Path,
    *,
    flory_prefactor: float,
    beta: float = 0.05,
) -> tuple[
    nn.Module,
    O1PhysicsObjective,
]:

    transform, o0 = (
        build_o0_from_preprocessing_state(
            state_path
        )
    )


    rg_scale = float(
        transform
        .rg_scale
        .detach()
        .cpu()
        .item()
    )


    objective = O1PhysicsObjective(
        o0_objective=o0,
        flory_prefactor=float(
            flory_prefactor
        ),
        rg_scale=rg_scale,
        beta=float(
            beta
        ),
        nu_lower=0.45,
        nu_upper=0.55,
    )


    return (
        transform,
        objective,
    )
