from __future__ import annotations

from pathlib import Path
from typing import Dict, Mapping, Sequence, Any
import json
import math

import torch
from torch import Tensor, nn
import torch.nn.functional as F


CLASS_ORDER = (
    "Collapsed",
    "Intermediate",
    "Expanded",
)

CLASS_ENCODING = {
    "Collapsed": 0,
    "Intermediate": 1,
    "Expanded": 2,
}

NUM_CLASSES = 3
GLOBAL_SEED_AUTHORITY = 20260709


def _require(condition: bool, message: str) -> None:
    if not bool(condition):
        raise ValueError(message)


def _as_float_tensor(
    value: Tensor,
    *,
    name: str,
) -> Tensor:

    _require(
        isinstance(value, Tensor),
        f"{name} must be a torch.Tensor.",
    )

    x = value.float()

    _require(
        torch.isfinite(x).all().item(),
        f"{name} contains non-finite values.",
    )

    return x


def _validate_vector(
    value: Tensor,
    *,
    name: str,
    batch_size: int | None = None,
) -> Tensor:

    x = _as_float_tensor(
        value,
        name=name,
    )

    _require(
        x.ndim == 1,
        (
            f"{name} must have shape (B,), "
            f"got {tuple(x.shape)}."
        ),
    )

    if batch_size is not None:

        _require(
            int(x.shape[0]) == int(batch_size),
            (
                f"{name} batch size mismatch: "
                f"{x.shape[0]} != {batch_size}"
            ),
        )

    return x


def _validate_regime_target(
    value: Tensor,
    *,
    batch_size: int,
) -> Tensor:

    _require(
        isinstance(value, Tensor),
        "regime target must be a torch.Tensor.",
    )

    _require(
        value.ndim == 1,
        (
            "regime target must have shape (B,), "
            f"got {tuple(value.shape)}."
        ),
    )

    _require(
        int(value.shape[0]) == int(batch_size),
        (
            "regime target batch size mismatch: "
            f"{value.shape[0]} != {batch_size}"
        ),
    )

    if value.dtype.is_floating_point:

        _require(
            torch.isfinite(value).all().item(),
            "regime target contains non-finite values.",
        )

        rounded = value.round()

        _require(
            torch.equal(value, rounded),
            (
                "floating regime targets must "
                "be exact integer codes."
            ),
        )

        y = rounded.to(
            dtype=torch.long
        )

    else:

        y = value.to(
            dtype=torch.long
        )

    _require(
        torch.all(
            (y >= 0)
            &
            (y < NUM_CLASSES)
        ).item(),
        "regime target codes must lie in {0,1,2}.",
    )

    return y


def _state_scalar(
    state: Mapping[str, Any],
    target: str,
    field: str,
) -> float:

    values = state[
        "targets"
    ][
        target
    ][
        field
    ]

    _require(
        isinstance(values, list)
        and len(values) == 1,
        f"{target}.{field} must contain one scalar.",
    )

    value = float(
        values[0]
    )

    _require(
        math.isfinite(value),
        f"{target}.{field} is non-finite.",
    )

    return value


def load_and_validate_preprocessing_state(
    path: str | Path,
) -> Dict[str, Any]:

    path = Path(path)

    _require(
        path.is_file(),
        f"Preprocessing state missing: {path}",
    )

    with path.open(
        "r",
        encoding="utf-8",
    ) as f:

        state = json.load(f)

    _require(
        state.get("state_id")
        ==
        "RESOBJ2-P5-BASELINE-PREPROCESSING-STATE-v1.0.0",
        "Unexpected preprocessing-state ID.",
    )

    _require(
        int(
            state.get("project_seed_authority")
        )
        ==
        GLOBAL_SEED_AUTHORITY,
        "Project seed authority mismatch.",
    )

    _require(
        state.get("fit_partition")
        ==
        "train",
        "Preprocessing state was not fitted on train.",
    )

    _require(
        int(
            state.get(
                "validation_observations_used_for_fit"
            )
        )
        ==
        0,
        "Validation observations entered preprocessing fit.",
    )

    _require(
        int(
            state.get(
                "test_observations_used_for_fit"
            )
        )
        ==
        0,
        "Test observations entered preprocessing fit.",
    )

    regime = state[
        "regime"
    ]

    _require(
        tuple(
            regime[
                "class_order"
            ]
        )
        ==
        CLASS_ORDER,
        (
            "Regime class order mismatch: "
            f"{regime['class_order']}"
        ),
    )

    _require(
        regime[
            "encoding"
        ]
        ==
        CLASS_ENCODING,
        (
            "Regime class encoding mismatch: "
            f"{regime['encoding']}"
        ),
    )

    counts = {
        label:
            int(
                regime[
                    "counts"
                ][
                    label
                ]
            )

        for label
        in CLASS_ORDER
    }

    weights = {
        label:
            float(
                regime[
                    "weights"
                ][
                    label
                ]
            )

        for label
        in CLASS_ORDER
    }

    total = int(
        sum(
            counts.values()
        )
    )

    _require(
        total > 0,
        "Training class counts sum to zero.",
    )

    k = len(
        CLASS_ORDER
    )

    for label in CLASS_ORDER:

        _require(
            counts[label] > 0,
            (
                f"Training class "
                f"{label!r} has zero observations."
            ),
        )

        expected = (
            total
            /
            (
                k
                *
                counts[label]
            )
        )

        _require(
            math.isclose(
                weights[label],
                expected,
                rel_tol=1e-12,
                abs_tol=1e-12,
            ),
            (
                f"Class weight for {label!r} "
                "does not match "
                "N_train/(K*n_class)."
            ),
        )

    for target in (
        "rg",
        "nu",
    ):

        mean = _state_scalar(
            state,
            target,
            "mean",
        )

        scale = _state_scalar(
            state,
            target,
            "scale",
        )

        _require(
            math.isfinite(mean),
            f"{target} mean is non-finite.",
        )

        _require(
            scale > 0.0
            and
            math.isfinite(scale),
            (
                f"{target} scale must be "
                "positive and finite."
            ),
        )

    return state


class FrozenTargetTransform(nn.Module):

    def __init__(
        self,
        *,
        rg_mean: float,
        rg_scale: float,
        nu_mean: float,
        nu_scale: float,
    ) -> None:

        super().__init__()

        for name, value in (
            ("rg_mean", rg_mean),
            ("rg_scale", rg_scale),
            ("nu_mean", nu_mean),
            ("nu_scale", nu_scale),
        ):

            _require(
                math.isfinite(
                    float(value)
                ),
                f"{name} must be finite.",
            )

        _require(
            float(rg_scale) > 0.0,
            "rg_scale must be positive.",
        )

        _require(
            float(nu_scale) > 0.0,
            "nu_scale must be positive.",
        )

        self.register_buffer(
            "rg_mean",
            torch.tensor(
                float(rg_mean),
                dtype=torch.float32,
            ),
        )

        self.register_buffer(
            "rg_scale",
            torch.tensor(
                float(rg_scale),
                dtype=torch.float32,
            ),
        )

        self.register_buffer(
            "nu_mean",
            torch.tensor(
                float(nu_mean),
                dtype=torch.float32,
            ),
        )

        self.register_buffer(
            "nu_scale",
            torch.tensor(
                float(nu_scale),
                dtype=torch.float32,
            ),
        )


    def standardize_rg(
        self,
        rg: Tensor,
    ) -> Tensor:

        x = _as_float_tensor(
            rg,
            name="rg",
        )

        return (
            x
            -
            self.rg_mean
        ) / self.rg_scale


    def standardize_nu(
        self,
        nu: Tensor,
    ) -> Tensor:

        x = _as_float_tensor(
            nu,
            name="nu",
        )

        return (
            x
            -
            self.nu_mean
        ) / self.nu_scale


    def inverse_rg(
        self,
        rg_z: Tensor,
    ) -> Tensor:

        z = _as_float_tensor(
            rg_z,
            name="rg_z",
        )

        return (
            z
            *
            self.rg_scale
            +
            self.rg_mean
        )


    def inverse_nu(
        self,
        nu_z: Tensor,
    ) -> Tensor:

        z = _as_float_tensor(
            nu_z,
            name="nu_z",
        )

        return (
            z
            *
            self.nu_scale
            +
            self.nu_mean
        )


    def standardize_targets(
        self,
        *,
        rg: Tensor,
        nu: Tensor,
        regime: Tensor,
    ) -> Dict[str, Tensor]:

        rg_z = self.standardize_rg(
            rg
        )

        nu_z = self.standardize_nu(
            nu
        )

        _require(
            rg_z.ndim == 1
            and
            nu_z.ndim == 1,
            "rg and nu targets must have shape (B,).",
        )

        _require(
            rg_z.shape
            ==
            nu_z.shape,
            "rg and nu target shapes differ.",
        )

        y = _validate_regime_target(
            regime,
            batch_size=int(
                rg_z.shape[0]
            ),
        )

        return {
            "rg_z":
                rg_z,

            "nu_z":
                nu_z,

            "regime":
                y,
        }


    def decode_predictions(
        self,
        output: Mapping[str, Tensor],
    ) -> Dict[str, Tensor]:

        required = {
            "rg_z",
            "nu_z",
            "regime_logits",
        }

        _require(
            set(output)
            ==
            required,
            (
                "Prediction output keys mismatch: "
                f"{sorted(output)}"
            ),
        )

        rg_z = _validate_vector(
            output[
                "rg_z"
            ],
            name="output.rg_z",
        )

        batch_size = int(
            rg_z.shape[0]
        )

        nu_z = _validate_vector(
            output[
                "nu_z"
            ],
            name="output.nu_z",
            batch_size=batch_size,
        )

        logits = _as_float_tensor(
            output[
                "regime_logits"
            ],
            name="output.regime_logits",
        )

        _require(
            logits.ndim == 2
            and
            tuple(
                logits.shape
            )
            ==
            (
                batch_size,
                NUM_CLASSES,
            ),
            (
                "regime_logits must have shape "
                f"({batch_size}, {NUM_CLASSES}), "
                f"got {tuple(logits.shape)}."
            ),
        )

        probabilities = torch.softmax(
            logits,
            dim=-1,
        )

        predicted_class = (
            probabilities.argmax(
                dim=-1
            )
        )

        return {
            "rg":
                self.inverse_rg(
                    rg_z
                ),

            "nu":
                self.inverse_nu(
                    nu_z
                ),

            "regime_logits":
                logits,

            "regime_probabilities":
                probabilities,

            "regime_predicted_class":
                predicted_class,
        }


class O0SupervisedObjective(nn.Module):

    def __init__(
        self,
        *,
        class_weights: Sequence[float],
        huber_delta: float = 1.0,
    ) -> None:

        super().__init__()

        _require(
            len(class_weights)
            ==
            NUM_CLASSES,
            (
                "class_weights must contain exactly "
                f"{NUM_CLASSES} values."
            ),
        )

        _require(
            float(huber_delta) > 0.0
            and
            math.isfinite(
                float(huber_delta)
            ),
            "huber_delta must be positive and finite.",
        )

        weight_tensor = torch.tensor(
            [
                float(x)
                for x
                in class_weights
            ],
            dtype=torch.float32,
        )

        _require(
            torch.isfinite(
                weight_tensor
            ).all().item()
            and
            torch.all(
                weight_tensor > 0
            ).item(),
            "class_weights must be finite and positive.",
        )

        self.register_buffer(
            "class_weights",
            weight_tensor,
        )

        self.huber_delta = float(
            huber_delta
        )


    def forward(
        self,
        output: Mapping[str, Tensor],
        targets: Mapping[str, Tensor],
    ) -> Dict[str, Tensor]:

        required_output = {
            "rg_z",
            "nu_z",
            "regime_logits",
        }

        required_targets = {
            "rg_z",
            "nu_z",
            "regime",
        }

        _require(
            set(output)
            ==
            required_output,
            (
                "O0 output keys mismatch: "
                f"{sorted(output)}"
            ),
        )

        _require(
            set(targets)
            ==
            required_targets,
            (
                "O0 target keys mismatch: "
                f"{sorted(targets)}"
            ),
        )

        rg_pred = _validate_vector(
            output[
                "rg_z"
            ],
            name="output.rg_z",
        )

        batch_size = int(
            rg_pred.shape[0]
        )

        nu_pred = _validate_vector(
            output[
                "nu_z"
            ],
            name="output.nu_z",
            batch_size=batch_size,
        )

        logits = _as_float_tensor(
            output[
                "regime_logits"
            ],
            name="output.regime_logits",
        )

        _require(
            logits.ndim == 2
            and
            tuple(
                logits.shape
            )
            ==
            (
                batch_size,
                NUM_CLASSES,
            ),
            (
                "output.regime_logits must have shape "
                f"({batch_size}, {NUM_CLASSES}), "
                f"got {tuple(logits.shape)}."
            ),
        )

        rg_target = _validate_vector(
            targets[
                "rg_z"
            ],
            name="targets.rg_z",
            batch_size=batch_size,
        )

        nu_target = _validate_vector(
            targets[
                "nu_z"
            ],
            name="targets.nu_z",
            batch_size=batch_size,
        )

        regime_target = _validate_regime_target(
            targets[
                "regime"
            ],
            batch_size=batch_size,
        )

        rg_target = rg_target.to(
            device=rg_pred.device,
            dtype=rg_pred.dtype,
        )

        nu_target = nu_target.to(
            device=nu_pred.device,
            dtype=nu_pred.dtype,
        )

        regime_target = regime_target.to(
            device=logits.device,
        )

        weights = self.class_weights.to(
            device=logits.device,
            dtype=logits.dtype,
        )

        loss_rg = F.huber_loss(
            rg_pred,
            rg_target,
            reduction="mean",
            delta=self.huber_delta,
        )

        loss_nu = F.huber_loss(
            nu_pred,
            nu_target,
            reduction="mean",
            delta=self.huber_delta,
        )

        loss_regime = F.cross_entropy(
            logits,
            regime_target,
            weight=weights,
            reduction="mean",
            label_smoothing=0.0,
        )

        loss_data = torch.stack(
            [
                loss_rg,
                loss_nu,
                loss_regime,
            ]
        ).mean()

        _require(
            torch.isfinite(
                loss_data
            ).item(),
            "O0 loss_data is non-finite.",
        )

        return {
            "loss_rg":
                loss_rg,

            "loss_nu":
                loss_nu,

            "loss_regime":
                loss_regime,

            "loss_data":
                loss_data,

            "loss_total":
                loss_data,
        }


def build_o0_from_preprocessing_state(
    state_path: str | Path,
) -> tuple[
    FrozenTargetTransform,
    O0SupervisedObjective,
]:

    state = load_and_validate_preprocessing_state(
        state_path
    )

    rg_mean = _state_scalar(
        state,
        "rg",
        "mean",
    )

    rg_scale = _state_scalar(
        state,
        "rg",
        "scale",
    )

    nu_mean = _state_scalar(
        state,
        "nu",
        "mean",
    )

    nu_scale = _state_scalar(
        state,
        "nu",
        "scale",
    )

    weights = [
        float(
            state[
                "regime"
            ][
                "weights"
            ][
                label
            ]
        )

        for label
        in CLASS_ORDER
    ]

    transform = FrozenTargetTransform(
        rg_mean=rg_mean,
        rg_scale=rg_scale,
        nu_mean=nu_mean,
        nu_scale=nu_scale,
    )

    objective = O0SupervisedObjective(
        class_weights=weights,
        huber_delta=1.0,
    )

    return (
        transform,
        objective,
    )
