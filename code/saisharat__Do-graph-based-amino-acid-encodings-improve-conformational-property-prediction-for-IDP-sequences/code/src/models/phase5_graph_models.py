from __future__ import annotations

from typing import Dict

import torch
from torch import nn

from torch_geometric.nn import (
    GINEConv,
    global_add_pool,
    global_mean_pool,
)


class Phase5CoreGINE(nn.Module):
    """
    Common Phase-5 GINE model for M4/M5/M6.

    Frozen graph input:
        x          : [N,25] float32
        edge_index : [2,E] int64
        edge_attr  : [E,3] float32
        edge_type  : [E,6] uint8 multi-hot

    Runtime GINE edge representation:
        cat(edge_attr.float(), edge_type.float()) -> [E,9]

    The persisted Phase-4 topology is never modified.
    """

    def __init__(
        self,
        *,
        node_dim: int = 25,
        edge_attr_dim: int = 3,
        edge_type_dim: int = 6,
        hidden_dim: int = 128,
        num_layers: int = 3,
        dropout: float = 0.10,
    ) -> None:

        super().__init__()


        self.node_dim = int(
            node_dim
        )

        self.edge_attr_dim = int(
            edge_attr_dim
        )

        self.edge_type_dim = int(
            edge_type_dim
        )

        self.edge_dim = (
            self.edge_attr_dim
            + self.edge_type_dim
        )

        self.hidden_dim = int(
            hidden_dim
        )

        self.num_layers = int(
            num_layers
        )

        self.dropout_p = float(
            dropout
        )


        if self.node_dim != 25:
            raise ValueError(
                "Phase-5 core node_dim must be 25."
            )


        if self.edge_attr_dim != 3:
            raise ValueError(
                "Phase-5 edge_attr_dim must be 3."
            )


        if self.edge_type_dim != 6:
            raise ValueError(
                "Phase-5 edge_type_dim must be 6."
            )


        if self.edge_dim != 9:
            raise ValueError(
                "Phase-5 GINE edge_dim must be 9."
            )


        if self.hidden_dim < 1:
            raise ValueError(
                "hidden_dim must be positive."
            )


        if self.num_layers < 1:
            raise ValueError(
                "num_layers must be positive."
            )


        self.node_projection = nn.Sequential(
            nn.Linear(
                self.node_dim,
                self.hidden_dim,
            ),
            nn.ReLU(),
            nn.LayerNorm(
                self.hidden_dim
            ),
        )


        self.convs = nn.ModuleList()

        self.norms = nn.ModuleList()


        for _ in range(
            self.num_layers
        ):

            message_mlp = nn.Sequential(
                nn.Linear(
                    self.hidden_dim,
                    2 * self.hidden_dim,
                ),
                nn.ReLU(),
                nn.Linear(
                    2 * self.hidden_dim,
                    self.hidden_dim,
                ),
            )


            self.convs.append(
                GINEConv(
                    nn=message_mlp,
                    train_eps=True,
                    edge_dim=self.edge_dim,
                )
            )


            self.norms.append(
                nn.LayerNorm(
                    self.hidden_dim
                )
            )


        self.message_dropout = nn.Dropout(
            self.dropout_p
        )


        pooled_dim = (
            2 * self.hidden_dim
        )


        self.shared_trunk = nn.Sequential(
            nn.Linear(
                pooled_dim + 1,
                self.hidden_dim,
            ),
            nn.ReLU(),
            nn.LayerNorm(
                self.hidden_dim
            ),
            nn.Dropout(
                self.dropout_p
            ),
            nn.Linear(
                self.hidden_dim,
                self.hidden_dim,
            ),
            nn.ReLU(),
        )


        self.rg_head = nn.Linear(
            self.hidden_dim,
            1,
        )

        self.nu_head = nn.Linear(
            self.hidden_dim,
            1,
        )

        self.regime_head = nn.Linear(
            self.hidden_dim,
            3,
        )


    def _prepare_edge_features(
        self,
        edge_index: torch.Tensor,
        edge_attr: torch.Tensor,
        edge_type: torch.Tensor,
    ) -> torch.Tensor:

        if (
            edge_index.ndim != 2
            or edge_index.shape[0] != 2
        ):
            raise RuntimeError(
                "edge_index must have shape [2,E]."
            )


        edge_count = int(
            edge_index.shape[1]
        )


        if (
            edge_attr.ndim != 2
            or edge_attr.shape
            != (
                edge_count,
                self.edge_attr_dim,
            )
        ):
            raise RuntimeError(
                "edge_attr must have shape [E,3]."
            )


        if (
            edge_type.ndim != 2
            or edge_type.shape
            != (
                edge_count,
                self.edge_type_dim,
            )
        ):
            raise RuntimeError(
                "edge_type must have frozen shape [E,6]."
            )


        if edge_type.dtype != torch.uint8:
            raise RuntimeError(
                "edge_type must retain frozen torch.uint8 dtype."
            )


        binary = (
            (edge_type == 0)
            |
            (edge_type == 1)
        )


        if not bool(
            binary.all()
        ):
            raise RuntimeError(
                "edge_type contains non-binary values."
            )


        if not bool(
            (
                edge_type.to(
                    dtype=torch.int16
                )
                .sum(
                    dim=1
                )
                >= 1
            ).all()
        ):
            raise RuntimeError(
                "edge_type contains an edge with no relation membership."
            )


        # Preserve the six frozen multi-hot channels exactly.
        relation_membership = edge_type.to(
            dtype=torch.float32
        )


        return torch.cat(
            (
                edge_attr.to(
                    dtype=torch.float32
                ),
                relation_membership,
            ),
            dim=-1,
        )


    def encode_graph(
        self,
        data,
    ) -> torch.Tensor:

        x = data.x

        edge_index = data.edge_index

        edge_attr = data.edge_attr

        edge_type = data.edge_type

        batch = data.batch


        if (
            x.ndim != 2
            or x.shape[1] != self.node_dim
        ):
            raise RuntimeError(
                "x must have shape [N,25]."
            )


        if torch.any(
            edge_index[
                0
            ]
            ==
            edge_index[
                1
            ]
        ):
            raise RuntimeError(
                "Serialized self-loop edge encountered."
            )


        edge_features = (
            self._prepare_edge_features(
                edge_index,
                edge_attr,
                edge_type,
            )
        )


        if edge_features.shape[1] != 9:
            raise RuntimeError(
                "Runtime GINE edge feature width must be 9."
            )


        h = self.node_projection(
            x.to(
                dtype=torch.float32
            )
        )


        for (
            conv,
            norm,
        ) in zip(
            self.convs,
            self.norms,
        ):

            update = conv(
                h,
                edge_index,
                edge_features,
            )


            h = norm(
                h
                + self.message_dropout(
                    update
                )
            )


        pooled_add = global_add_pool(
            h,
            batch,
        )


        pooled_mean = global_mean_pool(
            h,
            batch,
        )


        return torch.cat(
            (
                pooled_add,
                pooled_mean,
            ),
            dim=-1,
        )


    def forward(
        self,
        data,
    ) -> Dict[str, torch.Tensor]:

        graph_embedding = (
            self.encode_graph(
                data
            )
        )


        temperature = data.temperature


        if temperature.ndim == 1:

            temperature = (
                temperature.unsqueeze(
                    -1
                )
            )


        if (
            temperature.ndim != 2
            or temperature.shape[0]
            != graph_embedding.shape[0]
            or temperature.shape[1]
            != 1
        ):

            raise RuntimeError(
                "temperature must contain one standardized scalar per graph."
            )


        fused = torch.cat(
            (
                graph_embedding,
                temperature.to(
                    dtype=torch.float32
                ),
            ),
            dim=-1,
        )


        latent = self.shared_trunk(
            fused
        )


        return {
            "rg":
                self.rg_head(
                    latent
                ).squeeze(
                    -1
                ),

            "nu":
                self.nu_head(
                    latent
                ).squeeze(
                    -1
                ),

            "regime_logits":
                self.regime_head(
                    latent
                ),

            "graph_embedding":
                graph_embedding,

            "latent":
                latent,
        }
