from __future__ import annotations

from typing import Dict, Iterable, Sequence

import torch
from torch import Tensor, nn


NUM_REGIME_CLASSES = 3
ORDINAL_VOCAB_SIZE = 21
ORDINAL_PADDING_INDEX = 0


def _require(condition: bool, message: str) -> None:
    if not bool(condition):
        raise ValueError(message)


def _validate_temperature(
    temperature_z: Tensor,
    batch_size: int,
) -> None:

    _require(
        temperature_z.ndim == 2,
        (
            "temperature_z must have shape "
            "(batch, 1)."
        ),
    )

    _require(
        temperature_z.shape == (batch_size, 1),
        (
            "temperature_z shape mismatch: "
            f"{tuple(temperature_z.shape)}"
        ),
    )

    _require(
        torch.isfinite(
            temperature_z
        ).all().item(),
        "temperature_z contains non-finite values.",
    )


def _validate_sequence_mask(
    mask: Tensor,
    batch_size: int,
    length: int,
) -> Tensor:

    _require(
        mask.ndim == 2,
        "mask must have shape (batch, length).",
    )

    _require(
        tuple(mask.shape)
        ==
        (batch_size, length),
        (
            "mask shape mismatch: "
            f"{tuple(mask.shape)}"
        ),
    )

    if mask.dtype is not torch.bool:
        mask = mask.to(
            dtype=torch.bool
        )

    valid_counts = mask.sum(
        dim=1
    )

    _require(
        torch.all(
            valid_counts > 0
        ).item(),
        (
            "Every sequence must contain "
            "at least one valid residue."
        ),
    )

    return mask


def masked_mean_pool(
    values: Tensor,
    mask: Tensor,
) -> Tensor:
    """
    Mean over valid residue positions only.

    values: (B, L, C)
    mask:   (B, L), True for real residues
    """

    _require(
        values.ndim == 3,
        "values must have shape (B, L, C).",
    )

    batch_size, length, _ = values.shape

    mask = _validate_sequence_mask(
        mask,
        batch_size,
        length,
    )

    weights = mask.unsqueeze(
        -1
    ).to(
        dtype=values.dtype
    )

    numerator = (
        values
        *
        weights
    ).sum(
        dim=1
    )

    denominator = weights.sum(
        dim=1
    ).clamp_min(
        1.0
    )

    return (
        numerator
        /
        denominator
    )


def make_mlp(
    input_dim: int,
    hidden_dims: Sequence[int],
    dropout: float,
) -> tuple[nn.Module, int]:

    _require(
        int(input_dim) > 0,
        "input_dim must be positive.",
    )

    _require(
        0.0 <= float(dropout) < 1.0,
        "dropout must lie in [0, 1).",
    )

    dims = [
        int(input_dim)
    ] + [
        int(x)
        for x
        in hidden_dims
    ]

    _require(
        all(
            d > 0
            for d
            in dims
        ),
        "All MLP dimensions must be positive.",
    )

    layers: list[nn.Module] = []

    for in_dim, out_dim in zip(
        dims[:-1],
        dims[1:],
    ):

        layers.append(
            nn.Linear(
                in_dim,
                out_dim,
            )
        )

        layers.append(
            nn.GELU()
        )

        if dropout > 0.0:

            layers.append(
                nn.Dropout(
                    p=float(dropout)
                )
            )

    if len(hidden_dims) == 0:

        return (
            nn.Identity(),
            int(input_dim),
        )

    return (
        nn.Sequential(
            *layers
        ),
        int(hidden_dims[-1]),
    )


class TemperatureConditionedMultiTaskHead(nn.Module):
    """
    Shared condition-aware prediction head.

    Temperature is concatenated only after sequence-level
    representation extraction, preserving the distinction between:

        sequence representation
        and
        observation-level thermodynamic condition.

    Outputs:
        rg_z          : (B,)
        nu_z          : (B,)
        regime_logits : (B, 3)
    """

    def __init__(
        self,
        latent_dim: int,
        head_hidden_dim: int,
        dropout: float,
    ) -> None:

        super().__init__()

        _require(
            int(latent_dim) > 0,
            "latent_dim must be positive.",
        )

        _require(
            int(head_hidden_dim) > 0,
            "head_hidden_dim must be positive.",
        )

        _require(
            0.0 <= float(dropout) < 1.0,
            "dropout must lie in [0, 1).",
        )

        self.latent_dim = int(
            latent_dim
        )

        self.head_hidden_dim = int(
            head_hidden_dim
        )

        fused_dim = (
            self.latent_dim
            +
            1
        )

        layers: list[nn.Module] = [
            nn.Linear(
                fused_dim,
                self.head_hidden_dim,
            ),
            nn.GELU(),
        ]

        if dropout > 0.0:

            layers.append(
                nn.Dropout(
                    p=float(dropout)
                )
            )

        self.shared = nn.Sequential(
            *layers
        )

        self.rg_head = nn.Linear(
            self.head_hidden_dim,
            1,
        )

        self.nu_head = nn.Linear(
            self.head_hidden_dim,
            1,
        )

        self.regime_head = nn.Linear(
            self.head_hidden_dim,
            NUM_REGIME_CLASSES,
        )


    def fuse_inputs(
        self,
        latent: Tensor,
        temperature_z: Tensor,
    ) -> Tensor:

        _require(
            latent.ndim == 2,
            "latent must have shape (B, D).",
        )

        _require(
            latent.shape[1]
            ==
            self.latent_dim,
            (
                "latent dimension mismatch: "
                f"{latent.shape[1]} != "
                f"{self.latent_dim}"
            ),
        )

        _require(
            torch.isfinite(
                latent
            ).all().item(),
            "latent contains non-finite values.",
        )

        _validate_temperature(
            temperature_z,
            latent.shape[0],
        )

        return torch.cat(
            [
                latent,
                temperature_z.to(
                    dtype=latent.dtype
                ),
            ],
            dim=1,
        )


    def forward(
        self,
        latent: Tensor,
        temperature_z: Tensor,
    ) -> Dict[str, Tensor]:

        fused = self.fuse_inputs(
            latent,
            temperature_z,
        )

        hidden = self.shared(
            fused
        )

        return {
            "rg_z":
                self.rg_head(
                    hidden
                ).squeeze(-1),

            "nu_z":
                self.nu_head(
                    hidden
                ).squeeze(-1),

            "regime_logits":
                self.regime_head(
                    hidden
                ),
        }


class FixedVectorMLPBaseline(nn.Module):
    """
    Used for:
        COUNT20
        COMP20
        BAAI_DIR400_BM05
        ESM2_T30_150M_MEAN
    """

    def __init__(
        self,
        feature_dim: int,
        hidden_dims: Sequence[int],
        head_hidden_dim: int,
        dropout: float,
    ) -> None:

        super().__init__()

        self.feature_dim = int(
            feature_dim
        )

        self.encoder, latent_dim = make_mlp(
            input_dim=self.feature_dim,
            hidden_dims=hidden_dims,
            dropout=dropout,
        )

        self.head = TemperatureConditionedMultiTaskHead(
            latent_dim=latent_dim,
            head_hidden_dim=head_hidden_dim,
            dropout=dropout,
        )


    def encode(
        self,
        features: Tensor,
    ) -> Tensor:

        _require(
            features.ndim == 2,
            "features must have shape (B, D).",
        )

        _require(
            features.shape[1]
            ==
            self.feature_dim,
            (
                "feature dimension mismatch: "
                f"{features.shape[1]} != "
                f"{self.feature_dim}"
            ),
        )

        _require(
            torch.isfinite(
                features
            ).all().item(),
            "features contain non-finite values.",
        )

        return self.encoder(
            features.float()
        )


    def forward(
        self,
        features: Tensor,
        temperature_z: Tensor,
    ) -> Dict[str, Tensor]:

        latent = self.encode(
            features
        )

        return self.head(
            latent,
            temperature_z,
        )


class SequenceCNNEncoder(nn.Module):
    """
    Order-aware 1-D convolutional encoder.

    Inputs:
        x    : (B, L, C)
        mask : (B, L)

    Masked/padded positions are zeroed before the first convolution
    and again after every convolutional block. This prevents padded
    activations from propagating back into valid positions through
    later convolution layers.
    """

    def __init__(
        self,
        input_dim: int,
        conv_channels: Sequence[int],
        kernel_sizes: Sequence[int],
        dropout: float,
    ) -> None:

        super().__init__()

        _require(
            int(input_dim) > 0,
            "input_dim must be positive.",
        )

        _require(
            len(conv_channels) > 0,
            "At least one convolutional layer is required.",
        )

        _require(
            len(conv_channels)
            ==
            len(kernel_sizes),
            (
                "conv_channels and kernel_sizes "
                "must have identical lengths."
            ),
        )

        _require(
            0.0 <= float(dropout) < 1.0,
            "dropout must lie in [0, 1).",
        )

        self.input_dim = int(
            input_dim
        )

        channels = [
            int(input_dim)
        ] + [
            int(c)
            for c
            in conv_channels
        ]

        blocks = []

        for in_channels, out_channels, kernel_size in zip(
            channels[:-1],
            channels[1:],
            kernel_sizes,
        ):

            kernel_size = int(
                kernel_size
            )

            _require(
                out_channels > 0,
                "Convolution channel count must be positive.",
            )

            _require(
                kernel_size > 0
                and
                kernel_size % 2 == 1,
                (
                    "Kernel sizes must be positive odd "
                    "integers so sequence length is preserved."
                ),
            )

            layers: list[nn.Module] = [
                nn.Conv1d(
                    in_channels=in_channels,
                    out_channels=out_channels,
                    kernel_size=kernel_size,
                    padding=kernel_size // 2,
                    bias=True,
                ),
                nn.GELU(),
            ]

            if dropout > 0.0:

                layers.append(
                    nn.Dropout(
                        p=float(dropout)
                    )
                )

            blocks.append(
                nn.Sequential(
                    *layers
                )
            )

        self.blocks = nn.ModuleList(
            blocks
        )

        self.output_dim = int(
            conv_channels[-1]
        )


    def forward(
        self,
        x: Tensor,
        mask: Tensor,
    ) -> Tensor:

        _require(
            x.ndim == 3,
            "x must have shape (B, L, C).",
        )

        batch_size, length, channels = x.shape

        _require(
            channels == self.input_dim,
            (
                "Input feature dimension mismatch: "
                f"{channels} != {self.input_dim}"
            ),
        )

        _require(
            torch.isfinite(
                x
            ).all().item(),
            "x contains non-finite values.",
        )

        mask = _validate_sequence_mask(
            mask,
            batch_size,
            length,
        )

        mask_channel = mask.unsqueeze(
            1
        ).to(
            dtype=x.dtype
        )

        # Conv1d expects (B, C, L).
        h = x.float().transpose(
            1,
            2,
        )

        h = (
            h
            *
            mask_channel
        )

        for block in self.blocks:

            h = block(
                h
            )

            # Critical padding guard.
            h = (
                h
                *
                mask_channel
            )

        h = h.transpose(
            1,
            2,
        )

        return masked_mean_pool(
            h,
            mask,
        )


class SequenceCNNBaseline(nn.Module):
    """
    Used for continuous/binary residue-level sequence representations:
        OHE20
        BLOSUM62_RAW20
        ATCHLEY5
        VHSE8
    """

    def __init__(
        self,
        input_dim: int,
        conv_channels: Sequence[int],
        kernel_sizes: Sequence[int],
        head_hidden_dim: int,
        dropout: float,
    ) -> None:

        super().__init__()

        self.sequence_encoder = SequenceCNNEncoder(
            input_dim=input_dim,
            conv_channels=conv_channels,
            kernel_sizes=kernel_sizes,
            dropout=dropout,
        )

        self.head = TemperatureConditionedMultiTaskHead(
            latent_dim=self.sequence_encoder.output_dim,
            head_hidden_dim=head_hidden_dim,
            dropout=dropout,
        )


    def encode(
        self,
        x: Tensor,
        mask: Tensor,
    ) -> Tensor:

        return self.sequence_encoder(
            x,
            mask,
        )


    def forward(
        self,
        x: Tensor,
        mask: Tensor,
        temperature_z: Tensor,
    ) -> Dict[str, Tensor]:

        latent = self.encode(
            x,
            mask,
        )

        return self.head(
            latent,
            temperature_z,
        )


class OrdinalEmbeddingCNNBaseline(nn.Module):
    """
    ORDINAL20 model.

    Frozen ORDINAL20 values remain categorical IDs:
        0     = padding only
        1..20 = canonical residues

    The raw IDs are NEVER interpreted as continuous scalar features.
    """

    def __init__(
        self,
        embedding_dim: int,
        conv_channels: Sequence[int],
        kernel_sizes: Sequence[int],
        head_hidden_dim: int,
        dropout: float,
    ) -> None:

        super().__init__()

        _require(
            int(embedding_dim) > 0,
            "embedding_dim must be positive.",
        )

        self.embedding = nn.Embedding(
            num_embeddings=ORDINAL_VOCAB_SIZE,
            embedding_dim=int(embedding_dim),
            padding_idx=ORDINAL_PADDING_INDEX,
        )

        self.sequence_encoder = SequenceCNNEncoder(
            input_dim=int(embedding_dim),
            conv_channels=conv_channels,
            kernel_sizes=kernel_sizes,
            dropout=dropout,
        )

        self.head = TemperatureConditionedMultiTaskHead(
            latent_dim=self.sequence_encoder.output_dim,
            head_hidden_dim=head_hidden_dim,
            dropout=dropout,
        )


    def encode(
        self,
        ordinal_ids: Tensor,
        mask: Tensor,
    ) -> Tensor:

        _require(
            ordinal_ids.ndim == 2,
            (
                "ordinal_ids must have shape "
                "(B, L)."
            ),
        )

        batch_size, length = ordinal_ids.shape

        mask = _validate_sequence_mask(
            mask,
            batch_size,
            length,
        )

        ids = ordinal_ids.to(
            dtype=torch.long
        )

        _require(
            torch.all(
                ids >= 0
            ).item()
            and
            torch.all(
                ids <= 20
            ).item(),
            "ORDINAL20 IDs must lie in 0..20.",
        )

        _require(
            torch.all(
                ids[
                    mask
                ]
                >= 1
            ).item(),
            (
                "Valid residue positions must "
                "contain ORDINAL20 IDs 1..20."
            ),
        )

        _require(
            torch.all(
                ids[
                    ~mask
                ]
                ==
                ORDINAL_PADDING_INDEX
            ).item(),
            (
                "Masked padding positions must "
                "contain ORDINAL20 ID 0."
            ),
        )

        embedded = self.embedding(
            ids
        )

        return self.sequence_encoder(
            embedded,
            mask,
        )


    def forward(
        self,
        ordinal_ids: Tensor,
        mask: Tensor,
        temperature_z: Tensor,
    ) -> Dict[str, Tensor]:

        latent = self.encode(
            ordinal_ids,
            mask,
        )

        return self.head(
            latent,
            temperature_z,
        )


class ResidueMLPPoolBaseline(nn.Module):
    """
    M3 frozen-random representation model.

    A shared MLP is applied independently to every residue,
    followed by explicit masked mean pooling.

    Used for:
        RFE5
        RFE8
        RFE20
    """

    def __init__(
        self,
        input_dim: int,
        residue_hidden_dims: Sequence[int],
        head_hidden_dim: int,
        dropout: float,
    ) -> None:

        super().__init__()

        self.input_dim = int(
            input_dim
        )

        self.residue_mlp, latent_dim = make_mlp(
            input_dim=self.input_dim,
            hidden_dims=residue_hidden_dims,
            dropout=dropout,
        )

        self.latent_dim = int(
            latent_dim
        )

        self.head = TemperatureConditionedMultiTaskHead(
            latent_dim=self.latent_dim,
            head_hidden_dim=head_hidden_dim,
            dropout=dropout,
        )


    def encode(
        self,
        x: Tensor,
        mask: Tensor,
    ) -> Tensor:

        _require(
            x.ndim == 3,
            "x must have shape (B, L, C).",
        )

        batch_size, length, channels = x.shape

        _require(
            channels == self.input_dim,
            (
                "Input feature dimension mismatch: "
                f"{channels} != {self.input_dim}"
            ),
        )

        _require(
            torch.isfinite(
                x
            ).all().item(),
            "x contains non-finite values.",
        )

        mask = _validate_sequence_mask(
            mask,
            batch_size,
            length,
        )

        # Ensure padded values cannot affect the shared MLP.
        x = (
            x.float()
            *
            mask.unsqueeze(-1).to(
                dtype=x.dtype
            )
        )

        h = self.residue_mlp(
            x
        )

        return masked_mean_pool(
            h,
            mask,
        )


    def forward(
        self,
        x: Tensor,
        mask: Tensor,
        temperature_z: Tensor,
    ) -> Dict[str, Tensor]:

        latent = self.encode(
            x,
            mask,
        )

        return self.head(
            latent,
            temperature_z,
        )


def validate_multitask_output(
    output: Dict[str, Tensor],
    batch_size: int,
) -> None:

    required = {
        "rg_z",
        "nu_z",
        "regime_logits",
    }

    _require(
        set(output) == required,
        (
            "Unexpected output keys: "
            f"{sorted(output)}"
        ),
    )

    _require(
        tuple(
            output[
                "rg_z"
            ].shape
        )
        ==
        (batch_size,),
        "rg_z shape mismatch.",
    )

    _require(
        tuple(
            output[
                "nu_z"
            ].shape
        )
        ==
        (batch_size,),
        "nu_z shape mismatch.",
    )

    _require(
        tuple(
            output[
                "regime_logits"
            ].shape
        )
        ==
        (
            batch_size,
            NUM_REGIME_CLASSES,
        ),
        "regime_logits shape mismatch.",
    )

    for key, value in output.items():

        _require(
            torch.isfinite(
                value
            ).all().item(),
            (
                f"Output {key!r} "
                "contains non-finite values."
            ),
        )
