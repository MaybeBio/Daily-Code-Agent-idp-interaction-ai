from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any, Callable, Dict, Mapping
import hashlib
import json
import os
import random
import tempfile

import numpy as np
import pandas as pd
import torch
from torch import Tensor, nn
import yaml


from src.models.phase5_baseline_models import (
    FixedVectorMLPBaseline,
    OrdinalEmbeddingCNNBaseline,
    ResidueMLPPoolBaseline,
    SequenceCNNBaseline,
)


LossAdapter = Callable[
    [
        Mapping[str, Tensor],
        Mapping[str, Tensor],
        Mapping[str, Any],
        nn.Module,
    ],
    Mapping[str, Tensor],
]


def _require(condition: bool, message: str) -> None:
    if not bool(condition):
        raise RuntimeError(message)


def sha256_file(
    path: str | Path,
    chunk: int = 8 * 1024 * 1024,
) -> str:

    path = Path(path)

    _require(
        path.is_file(),
        f"Missing file: {path}",
    )

    h = hashlib.sha256()

    with path.open("rb") as f:

        for block in iter(
            lambda: f.read(chunk),
            b"",
        ):
            h.update(block)

    return h.hexdigest()


def canonical_sha256(
    obj: Mapping[str, Any],
) -> str:

    payload = json.dumps(
        obj,
        sort_keys=True,
        separators=(",", ":"),
        ensure_ascii=False,
        allow_nan=False,
    ).encode("utf-8")

    return hashlib.sha256(
        payload
    ).hexdigest()


def load_yaml(
    path: str | Path,
) -> Any:

    with Path(path).open(
        "r",
        encoding="utf-8",
    ) as f:

        return yaml.safe_load(f)


def configure_reproducibility(
    seed: int,
) -> None:

    seed = int(
        seed
    )

    os.environ[
        "PYTHONHASHSEED"
    ] = str(seed)

    os.environ.setdefault(
        "CUBLAS_WORKSPACE_CONFIG",
        ":4096:8",
    )

    random.seed(
        seed
    )

    np.random.seed(
        seed
    )

    torch.manual_seed(
        seed
    )

    if torch.cuda.is_available():

        torch.cuda.manual_seed_all(
            seed
        )

    torch.use_deterministic_algorithms(
        True
    )

    if hasattr(
        torch.backends,
        "cudnn",
    ):

        torch.backends.cudnn.deterministic = True
        torch.backends.cudnn.benchmark = False


def capture_rng_state() -> Dict[str, Any]:

    state = {
        "python":
            random.getstate(),

        "numpy":
            np.random.get_state(),

        "torch_cpu":
            torch.get_rng_state(),
    }

    if torch.cuda.is_available():

        state[
            "torch_cuda"
        ] = torch.cuda.get_rng_state_all()

    else:

        state[
            "torch_cuda"
        ] = None

    return state


def restore_rng_state(
    state: Mapping[str, Any],
) -> None:

    random.setstate(
        state[
            "python"
        ]
    )

    np.random.set_state(
        state[
            "numpy"
        ]
    )

    torch.set_rng_state(
        state[
            "torch_cpu"
        ]
    )

    cuda_state = state.get(
        "torch_cuda"
    )

    if (
        cuda_state is not None
        and
        torch.cuda.is_available()
    ):

        torch.cuda.set_rng_state_all(
            cuda_state
        )


def architecture_config_for_encoder(
    protocol: Mapping[str, Any],
    encoder_id: str,
) -> tuple[
    str,
    Mapping[str, Any],
]:

    architecture = protocol[
        "architecture"
    ]

    matches = []

    for family, cfg in architecture.items():

        if encoder_id in cfg[
            "applies_to"
        ]:

            matches.append(
                (
                    family,
                    cfg,
                )
            )

    _require(
        len(matches) == 1,
        (
            f"Expected exactly one architecture family "
            f"for {encoder_id}; observed {len(matches)}."
        ),
    )

    return matches[0]


def build_model_for_encoder(
    *,
    encoder_id: str,
    feature_dim: int | None,
    protocol: Mapping[str, Any],
) -> nn.Module:

    family, cfg = architecture_config_for_encoder(
        protocol,
        encoder_id,
    )

    if family == "fixed_vector_mlp":

        _require(
            feature_dim is not None,
            "Fixed-vector model requires feature_dim.",
        )

        return FixedVectorMLPBaseline(
            feature_dim=int(
                feature_dim
            ),
            hidden_dims=cfg[
                "hidden_dims"
            ],
            head_hidden_dim=int(
                cfg[
                    "head_hidden_dim"
                ]
            ),
            dropout=float(
                cfg[
                    "dropout"
                ]
            ),
        )


    if family == "sequence_cnn":

        _require(
            feature_dim is not None,
            "Sequence CNN requires feature_dim.",
        )

        return SequenceCNNBaseline(
            input_dim=int(
                feature_dim
            ),
            conv_channels=cfg[
                "conv_channels"
            ],
            kernel_sizes=cfg[
                "kernel_sizes"
            ],
            head_hidden_dim=int(
                cfg[
                    "head_hidden_dim"
                ]
            ),
            dropout=float(
                cfg[
                    "dropout"
                ]
            ),
        )


    if family == "ordinal_embedding_cnn":

        return OrdinalEmbeddingCNNBaseline(
            embedding_dim=int(
                cfg[
                    "embedding_dim"
                ]
            ),
            conv_channels=cfg[
                "conv_channels"
            ],
            kernel_sizes=cfg[
                "kernel_sizes"
            ],
            head_hidden_dim=int(
                cfg[
                    "head_hidden_dim"
                ]
            ),
            dropout=float(
                cfg[
                    "dropout"
                ]
            ),
        )


    if family == "rfe_residue_mlp_pool":

        _require(
            feature_dim is not None,
            "RFE model requires feature_dim.",
        )

        return ResidueMLPPoolBaseline(
            input_dim=int(
                feature_dim
            ),
            residue_hidden_dims=cfg[
                "residue_hidden_dims"
            ],
            head_hidden_dim=int(
                cfg[
                    "head_hidden_dim"
                ]
            ),
            dropout=float(
                cfg[
                    "dropout"
                ]
            ),
        )


    raise RuntimeError(
        f"Unsupported architecture family: {family}"
    )


def build_optimizer(
    model: nn.Module,
    protocol: Mapping[str, Any],
) -> torch.optim.Optimizer:

    cfg = protocol[
        "optimization"
    ][
        "optimizer"
    ]

    _require(
        cfg[
            "name"
        ]
        ==
        "AdamW",
        "Only the frozen AdamW protocol is permitted.",
    )

    return torch.optim.AdamW(
        model.parameters(),
        lr=float(
            cfg[
                "learning_rate"
            ]
        ),
        weight_decay=float(
            cfg[
                "weight_decay"
            ]
        ),
        betas=tuple(
            float(x)
            for x
            in cfg[
                "betas"
            ]
        ),
        eps=float(
            cfg[
                "eps"
            ]
        ),
    )


def move_batch_to_device(
    batch: Mapping[str, Any],
    device: torch.device,
) -> Dict[str, Any]:

    out = {}

    for key, value in batch.items():

        if isinstance(
            value,
            Tensor,
        ):

            out[
                key
            ] = value.to(
                device
            )

        else:

            out[
                key
            ] = value

    return out


def forward_baseline(
    model: nn.Module,
    batch: Mapping[str, Any],
) -> Mapping[str, Tensor]:

    kind = batch[
        "representation_kind"
    ]

    if kind == "fixed":

        return model(
            batch[
                "features"
            ],
            batch[
                "temperature_z"
            ],
        )

    if kind == "residue":

        return model(
            batch[
                "x"
            ],
            batch[
                "mask"
            ],
            batch[
                "temperature_z"
            ],
        )

    if kind == "ordinal":

        return model(
            batch[
                "ordinal_ids"
            ],
            batch[
                "mask"
            ],
            batch[
                "temperature_z"
            ],
        )

    raise RuntimeError(
        f"Unsupported representation_kind: {kind}"
    )


def physical_targets_to_standardized(
    transform: nn.Module,
    batch: Mapping[str, Any],
) -> Mapping[str, Tensor]:

    return transform.standardize_targets(
        rg=batch[
            "rg"
        ],
        nu=batch[
            "nu"
        ],
        regime=batch[
            "regime"
        ],
    )


def make_o0_loss_adapter(
    objective: nn.Module,
) -> LossAdapter:

    _require(
        hasattr(
            objective,
            "class_weights",
        ),
        (
            "Frozen O0 objective does not expose "
            "class_weights."
        ),
    )

    class_weights = (
        objective
        .class_weights
        .detach()
        .cpu()
        .to(
            dtype=torch.float64
        )
        .tolist()
    )

    _require(
        len(class_weights) == 3,
        (
            "O0 class-weight metadata must "
            "contain three values."
        ),
    )

    _require(
        all(
            np.isfinite(
                value
            )
            and
            value > 0.0
            for value
            in class_weights
        ),
        "O0 class-weight metadata is invalid.",
    )


    def adapter(
        output,
        targets,
        batch,
        transform,
    ):

        del batch
        del transform

        return objective(
            output,
            targets,
        )


    # Explicit aggregation metadata.
    #
    # PyTorch class-weighted CE with reduction='mean'
    # is normalized by:
    #
    #     sum_i weight[y_i]
    #
    # not by the ordinary sample count.
    #
    # run_epoch() therefore requires these exact
    # frozen class weights to reconstruct an exact
    # epoch-level O0 objective.

    adapter._resobj2_objective_id = (
        "O0_supervised_baseline"
    )

    adapter._resobj2_class_weights = tuple(
        float(x)
        for x
        in class_weights
    )

    adapter._resobj2_epoch_aggregation = (
        "EXACT_O0_WEIGHTED_CE_DENOMINATOR"
    )

    return adapter


@dataclass
class ExactO0EpochAccumulator:
    """
    Exact epoch-level aggregation for the frozen O0 objective.

    Huber components:
        ordinary sample means, therefore aggregate by n_batch.

    Weighted cross entropy:
        PyTorch reduction='mean' divides by the sum of
        target-class weights in that batch. Therefore:

            epoch_CE =
                sum_b(batch_CE_b * weight_denominator_b)
                /
                sum_b(weight_denominator_b)

    O0 then reconstructs:

        loss_data =
            mean(
                epoch_loss_rg,
                epoch_loss_nu,
                epoch_loss_regime
            )

        loss_total = loss_data
    """

    n_total: int = 0

    rg_numerator: float = 0.0
    nu_numerator: float = 0.0

    regime_numerator: float = 0.0
    regime_denominator: float = 0.0


    def update(
        self,
        *,
        losses: Mapping[str, Tensor],
        regime_target: Tensor,
        class_weights,
        batch_size: int,
    ) -> None:

        required = {
            "loss_rg",
            "loss_nu",
            "loss_regime",
            "loss_data",
            "loss_total",
        }

        _require(
            set(losses) == required,
            (
                "Unexpected O0 loss keys during "
                "epoch aggregation."
            ),
        )

        batch_size = int(
            batch_size
        )

        _require(
            batch_size > 0,
            "Cannot aggregate an empty batch.",
        )

        _require(
            int(
                regime_target.shape[0]
            )
            ==
            batch_size,
            (
                "Regime-target size differs "
                "from batch size."
            ),
        )

        weights = torch.as_tensor(
            class_weights,
            dtype=torch.float64,
            device=regime_target.device,
        )

        _require(
            weights.shape == (3,),
            (
                "Expected exactly three frozen "
                "regime class weights."
            ),
        )

        y = regime_target.to(
            dtype=torch.long
        )

        _require(
            torch.all(
                (y >= 0)
                &
                (y < 3)
            ).item(),
            "Regime target outside {0,1,2}.",
        )

        ce_denominator = float(
            weights[
                y
            ]
            .sum()
            .detach()
            .cpu()
            .item()
        )

        _require(
            np.isfinite(
                ce_denominator
            )
            and
            ce_denominator > 0.0,
            (
                "Weighted-CE batch denominator "
                "is invalid."
            ),
        )

        loss_rg = float(
            losses[
                "loss_rg"
            ]
            .detach()
            .cpu()
            .item()
        )

        loss_nu = float(
            losses[
                "loss_nu"
            ]
            .detach()
            .cpu()
            .item()
        )

        loss_regime = float(
            losses[
                "loss_regime"
            ]
            .detach()
            .cpu()
            .item()
        )

        loss_data = float(
            losses[
                "loss_data"
            ]
            .detach()
            .cpu()
            .item()
        )

        loss_total = float(
            losses[
                "loss_total"
            ]
            .detach()
            .cpu()
            .item()
        )

        for name, value in (
            ("loss_rg", loss_rg),
            ("loss_nu", loss_nu),
            ("loss_regime", loss_regime),
            ("loss_data", loss_data),
            ("loss_total", loss_total),
        ):

            _require(
                np.isfinite(
                    value
                ),
                f"Non-finite {name}.",
            )

        _require(
            np.isclose(
                loss_data,
                loss_total,
                rtol=1e-6,
                atol=1e-7,
            ),
            (
                "O0 batch contract changed: "
                "loss_total != loss_data."
            ),
        )

        self.n_total += batch_size

        self.rg_numerator += (
            loss_rg
            *
            batch_size
        )

        self.nu_numerator += (
            loss_nu
            *
            batch_size
        )

        self.regime_numerator += (
            loss_regime
            *
            ce_denominator
        )

        self.regime_denominator += (
            ce_denominator
        )


    def finalize(
        self,
    ) -> Dict[str, float]:

        _require(
            self.n_total > 0,
            "Epoch contained zero observations.",
        )

        _require(
            self.regime_denominator > 0.0,
            (
                "Epoch weighted-CE denominator "
                "is zero."
            ),
        )

        loss_rg = (
            self.rg_numerator
            /
            self.n_total
        )

        loss_nu = (
            self.nu_numerator
            /
            self.n_total
        )

        loss_regime = (
            self.regime_numerator
            /
            self.regime_denominator
        )

        loss_data = (
            loss_rg
            +
            loss_nu
            +
            loss_regime
        ) / 3.0

        values = {
            "loss_rg":
                float(
                    loss_rg
                ),

            "loss_nu":
                float(
                    loss_nu
                ),

            "loss_regime":
                float(
                    loss_regime
                ),

            "loss_data":
                float(
                    loss_data
                ),

            "loss_total":
                float(
                    loss_data
                ),
        }

        _require(
            all(
                np.isfinite(
                    value
                )
                for value
                in values.values()
            ),
            "Final exact O0 epoch loss is non-finite.",
        )

        return values


def make_o1_loss_adapter(
    objective: nn.Module,
) -> LossAdapter:

    _require(
        hasattr(
            objective,
            "class_weights",
        ),
        (
            "O1 objective does not expose "
            "frozen class weights."
        ),
    )

    _require(
        hasattr(
            objective,
            "beta",
        ),
        (
            "O1 objective does not expose beta."
        ),
    )


    weights = (
        objective
        .class_weights
        .detach()
        .cpu()
        .to(
            dtype=torch.float64
        )
        .tolist()
    )


    beta = float(
        objective.beta
    )


    _require(
        len(
            weights
        )
        ==
        3,
        (
            "O1 requires exactly three "
            "frozen regime class weights."
        ),
    )


    _require(
        all(
            np.isfinite(
                value
            )
            and
            float(
                value
            )
            >
            0.0
            for value
            in weights
        ),
        (
            "O1 class weights are invalid."
        ),
    )


    _require(
        np.isfinite(
            beta
        )
        and
        0.01
        <=
        beta
        <=
        0.10,
        (
            "O1 beta is outside its "
            "frozen permitted range."
        ),
    )


    def adapter(
        output,
        targets,
        batch,
        transform,
    ):

        return objective(
            output,
            targets,
            batch,
            transform,
        )


    adapter._resobj2_objective_id = (
        "O1_physics_consistency"
    )

    adapter._resobj2_class_weights = tuple(
        float(
            x
        )
        for x
        in weights
    )

    adapter._resobj2_beta = beta

    adapter._resobj2_epoch_aggregation = (
        "EXACT_O1_WEIGHTED_CE_PLUS_SAMPLE_MEAN_PHYSICS"
    )


    return adapter


@dataclass
class ExactO1EpochAccumulator:

    class_weights: tuple
    beta: float


    def __post_init__(
        self,
    ) -> None:

        _require(
            len(
                self.class_weights
            )
            ==
            3,
            (
                "Exact O1 accumulator requires "
                "three class weights."
            ),
        )

        _require(
            np.isfinite(
                self.beta
            ),
            (
                "Exact O1 accumulator beta "
                "is non-finite."
            ),
        )

        self.o0 = (
            ExactO0EpochAccumulator()
        )

        self.n_physics = 0

        self.flory_numerator = 0.0

        self.coherence_numerator = 0.0


    def update(
        self,
        *,
        losses: Mapping[str, Tensor],
        regime_target: Tensor,
        batch_size: int,
    ) -> None:

        required = {

            "loss_rg",
            "loss_nu",
            "loss_regime",
            "loss_data",

            "loss_flory",
            "loss_regime_coherence",
            "loss_physics",

            "loss_total",
        }


        _require(
            set(
                losses
            )
            ==
            required,
            (
                "Unexpected O1 loss keys: "
                f"{sorted(losses)}"
            ),
        )


        # Reuse the exact O0 epoch aggregation.
        #
        # For purposes of ExactO0EpochAccumulator,
        # loss_total must equal loss_data. Therefore
        # we explicitly construct the O0 sub-contract.

        o0_subset = {

            "loss_rg":
                losses[
                    "loss_rg"
                ],

            "loss_nu":
                losses[
                    "loss_nu"
                ],

            "loss_regime":
                losses[
                    "loss_regime"
                ],

            "loss_data":
                losses[
                    "loss_data"
                ],

            "loss_total":
                losses[
                    "loss_data"
                ],
        }


        self.o0.update(
            losses=o0_subset,
            regime_target=regime_target,
            class_weights=self.class_weights,
            batch_size=batch_size,
        )


        loss_flory = float(
            losses[
                "loss_flory"
            ]
            .detach()
            .cpu()
            .item()
        )


        loss_coherence = float(
            losses[
                "loss_regime_coherence"
            ]
            .detach()
            .cpu()
            .item()
        )


        loss_physics = float(
            losses[
                "loss_physics"
            ]
            .detach()
            .cpu()
            .item()
        )


        batch_total = float(
            losses[
                "loss_total"
            ]
            .detach()
            .cpu()
            .item()
        )


        batch_data = float(
            losses[
                "loss_data"
            ]
            .detach()
            .cpu()
            .item()
        )


        for name, value in (
            (
                "loss_flory",
                loss_flory,
            ),
            (
                "loss_regime_coherence",
                loss_coherence,
            ),
            (
                "loss_physics",
                loss_physics,
            ),
            (
                "loss_total",
                batch_total,
            ),
            (
                "loss_data",
                batch_data,
            ),
        ):

            _require(
                np.isfinite(
                    value
                ),
                (
                    f"Non-finite O1 batch "
                    f"value: {name}."
                ),
            )


        _require(
            np.isclose(
                loss_physics,
                loss_flory
                +
                loss_coherence,
                rtol=1e-6,
                atol=1e-7,
            ),
            (
                "Batch O1 physics "
                "combination changed."
            ),
        )


        _require(
            np.isclose(
                batch_total,
                batch_data
                +
                self.beta
                *
                loss_physics,
                rtol=1e-6,
                atol=1e-7,
            ),
            (
                "Batch O1 total equation changed."
            ),
        )


        n = int(
            batch_size
        )


        _require(
            n > 0,
            (
                "Cannot aggregate an empty "
                "O1 batch."
            ),
        )


        self.n_physics += n


        self.flory_numerator += (
            loss_flory
            *
            n
        )


        self.coherence_numerator += (
            loss_coherence
            *
            n
        )


    def finalize(
        self,
    ) -> Dict[str, float]:

        base = self.o0.finalize()


        _require(
            self.n_physics > 0,
            (
                "O1 epoch contains zero "
                "physics observations."
            ),
        )


        loss_flory = (
            self.flory_numerator
            /
            self.n_physics
        )


        loss_coherence = (
            self.coherence_numerator
            /
            self.n_physics
        )


        loss_physics = (
            loss_flory
            +
            loss_coherence
        )


        loss_total = (
            base[
                "loss_data"
            ]
            +
            self.beta
            *
            loss_physics
        )


        result = {

            "loss_rg":
                base[
                    "loss_rg"
                ],

            "loss_nu":
                base[
                    "loss_nu"
                ],

            "loss_regime":
                base[
                    "loss_regime"
                ],

            "loss_data":
                base[
                    "loss_data"
                ],

            "loss_flory":
                float(
                    loss_flory
                ),

            "loss_regime_coherence":
                float(
                    loss_coherence
                ),

            "loss_physics":
                float(
                    loss_physics
                ),

            "loss_total":
                float(
                    loss_total
                ),
        }


        _require(
            all(
                np.isfinite(
                    value
                )
                for value
                in result.values()
            ),
            (
                "Final exact O1 epoch "
                "loss is non-finite."
            ),
        )


        return result


def run_epoch(
    *,
    model: nn.Module,
    loader,
    transform: nn.Module,
    loss_adapter: LossAdapter,
    device: torch.device,
    optimizer: torch.optim.Optimizer | None,
    training: bool,
) -> Dict[str, float]:

    if training:

        _require(
            optimizer is not None,
            (
                "Training epoch requires "
                "an optimizer."
            ),
        )

        model.train()

    else:

        model.eval()


    objective_id = getattr(
        loss_adapter,
        "_resobj2_objective_id",
        None,
    )


    aggregation_mode = getattr(
        loss_adapter,
        "_resobj2_epoch_aggregation",
        None,
    )


    class_weights = getattr(
        loss_adapter,
        "_resobj2_class_weights",
        None,
    )


    if (
        objective_id
        ==
        "O0_supervised_baseline"
    ):

        _require(
            aggregation_mode
            ==
            "EXACT_O0_WEIGHTED_CE_DENOMINATOR",
            (
                "Invalid O0 epoch "
                "aggregation declaration."
            ),
        )

        _require(
            class_weights is not None,
            (
                "O0 aggregation lacks "
                "class weights."
            ),
        )

        accumulator = (
            ExactO0EpochAccumulator()
        )


    elif (
        objective_id
        ==
        "O1_physics_consistency"
    ):

        _require(
            aggregation_mode
            ==
            "EXACT_O1_WEIGHTED_CE_PLUS_SAMPLE_MEAN_PHYSICS",
            (
                "Invalid O1 epoch "
                "aggregation declaration."
            ),
        )

        _require(
            class_weights is not None,
            (
                "O1 aggregation lacks "
                "class weights."
            ),
        )


        beta = getattr(
            loss_adapter,
            "_resobj2_beta",
            None,
        )


        _require(
            beta is not None,
            (
                "O1 aggregation lacks beta."
            ),
        )


        accumulator = ExactO1EpochAccumulator(
            class_weights=tuple(
                class_weights
            ),
            beta=float(
                beta
            ),
        )


    else:

        raise RuntimeError(
            (
                "run_epoch() has no exact "
                "registered epoch aggregation "
                f"for objective {objective_id!r}."
            )
        )


    context = (
        torch.enable_grad()
        if training
        else
        torch.no_grad()
    )


    with context:

        for raw_batch in loader:

            batch = move_batch_to_device(
                raw_batch,
                device,
            )


            batch_size = int(
                batch[
                    "rg"
                ].shape[
                    0
                ]
            )


            if training:

                optimizer.zero_grad(
                    set_to_none=True
                )


            output = forward_baseline(
                model,
                batch,
            )


            targets = (
                physical_targets_to_standardized(
                    transform,
                    batch,
                )
            )


            losses = loss_adapter(
                output,
                targets,
                batch,
                transform,
            )


            if training:

                losses[
                    "loss_total"
                ].backward()

                optimizer.step()


            if (
                objective_id
                ==
                "O0_supervised_baseline"
            ):

                accumulator.update(
                    losses=losses,
                    regime_target=targets[
                        "regime"
                    ],
                    class_weights=class_weights,
                    batch_size=batch_size,
                )


            else:

                accumulator.update(
                    losses=losses,
                    regime_target=targets[
                        "regime"
                    ],
                    batch_size=batch_size,
                )


    return accumulator.finalize()


def atomic_torch_save(
    obj: Mapping[str, Any],
    path: str | Path,
) -> None:

    path = Path(path)

    path.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    fd, tmp_name = tempfile.mkstemp(
        prefix=f".{path.name}.",
        suffix=".tmp",
        dir=str(
            path.parent
        ),
    )

    os.close(fd)

    tmp_path = Path(
        tmp_name
    )

    try:

        torch.save(
            obj,
            tmp_path,
        )

        os.replace(
            tmp_path,
            path,
        )

    finally:

        if tmp_path.exists():

            tmp_path.unlink()


def load_checkpoint(
    path: str | Path,
    *,
    map_location: str | torch.device = "cpu",
) -> Mapping[str, Any]:

    return torch.load(
        Path(path),
        map_location=map_location,
        weights_only=False,
    )


@dataclass
class EarlyStoppingState:

    best_value: float = float(
        "inf"
    )

    best_epoch: int = -1

    epochs_without_improvement: int = 0


    def update(
        self,
        *,
        value: float,
        epoch: int,
        min_delta: float,
    ) -> bool:

        value = float(
            value
        )

        min_delta = float(
            min_delta
        )

        improved = (
            value
            <
            (
                self.best_value
                -
                min_delta
            )
        )

        if improved:

            self.best_value = value
            self.best_epoch = int(
                epoch
            )
            self.epochs_without_improvement = 0

        else:

            self.epochs_without_improvement += 1

        return improved


    def should_stop(
        self,
        *,
        completed_epochs: int,
        minimum_epochs: int,
        patience: int,
    ) -> bool:

        if int(
            completed_epochs
        ) < int(
            minimum_epochs
        ):

            return False

        return (
            self.epochs_without_improvement
            >=
            int(
                patience
            )
        )


def build_run_identity(
    *,
    model_id: str,
    encoder_id: str,
    objective_id: str,
    seed: int,
    dataset_id: str,
    split_protocol_sha256: str,
    architecture_config: Mapping[str, Any],
    training_protocol_sha256: str,
    preprocessing_state_sha256: str,
    o0_contract_sha256: str,
    short_hash_length: int = 12,
) -> Dict[str, str]:

    config = {

        "dataset_id":
            str(
                dataset_id
            ),

        "split_protocol_sha256":
            str(
                split_protocol_sha256
            ),

        "model_id":
            str(
                model_id
            ),

        "encoder_id":
            str(
                encoder_id
            ),

        "objective_id":
            str(
                objective_id
            ),

        "seed":
            int(
                seed
            ),

        "model_architecture_config":
            architecture_config,

        "training_protocol_sha256":
            str(
                training_protocol_sha256
            ),

        "preprocessing_state_sha256":
            str(
                preprocessing_state_sha256
            ),

        "o0_contract_sha256":
            str(
                o0_contract_sha256
            ),
    }

    full_hash = canonical_sha256(
        config
    )

    short_hash = full_hash[
        :int(
            short_hash_length
        )
    ]

    run_id = (
        f"{model_id}__"
        f"{encoder_id}__"
        f"{objective_id}__"
        f"s{int(seed)}__"
        f"{short_hash}"
    )

    return {
        "run_id":
            run_id,

        "config_hash":
            full_hash,

        "config_hash12":
            short_hash,
    }


def atomic_write_parquet(
    frame: pd.DataFrame,
    path: str | Path,
) -> None:

    path = Path(path)

    path.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    fd, tmp_name = tempfile.mkstemp(
        prefix=f".{path.name}.",
        suffix=".parquet",
        dir=str(
            path.parent
        ),
    )

    os.close(fd)

    tmp_path = Path(
        tmp_name
    )

    try:

        frame.to_parquet(
            tmp_path,
            index=False,
            engine="pyarrow",
        )

        os.replace(
            tmp_path,
            path,
        )

    finally:

        if tmp_path.exists():

            tmp_path.unlink()
