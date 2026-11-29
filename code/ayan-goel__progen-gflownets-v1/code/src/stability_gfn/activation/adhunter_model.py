"""Inference-only ADhunter architecture, preserving published state-dict names.

Adapted from shih-lab/ADhunter revision
4ac749f99d8f7155f32352b5690b9f444df150e2, 01-scripts/adhunter.py and models.py.
Only the ESM-encoding branch is needed. Lightning training/metric dependencies
are omitted; convolution, normalization, pooling and forward order are unchanged.

Activation Domain Hunter (ADhunter) Copyright (c) 2025, The Regents of the
University of California, through Lawrence Berkeley National Laboratory (subject
to receipt of any required approvals from the U.S. Dept. of Energy) and University
of California, Berkeley. All rights reserved.

Redistribution and use in source and binary forms, with or without modification,
are permitted provided that the following conditions are met:
(1) Redistributions of source code must retain the above copyright notice, this
list of conditions and the following disclaimer.
(2) Redistributions in binary form must reproduce the above copyright notice,
this list of conditions and the following disclaimer in the documentation and/or
other materials provided with the distribution.
(3) Neither the name of the University of California, Lawrence Berkeley National
Laboratory, U.S. Dept. of Energy, University of California, Berkeley, nor the names
of its contributors may be used to endorse or promote products derived from this
software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND
ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT OWNER OR CONTRIBUTORS BE LIABLE FOR
ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES
(INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING
NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE,
EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

You are under no obligation whatsoever to provide any bug fixes, patches, or
upgrades to the features, functionality or performance of the source code
("Enhancements") to anyone; however, if you choose to make your Enhancements
available either publicly, or directly to Lawrence Berkeley National Laboratory,
without imposing a separate written license agreement for such Enhancements,
then you hereby grant the following license: a non-exclusive, royalty-free
perpetual license to install, use, modify, prepare derivative works, incorporate
into other computer software, distribute, and sublicense such enhancements or
derivative works thereof, in binary and source code form.
"""

from torch import nn


class ResidualBlock(nn.Module):
    """Published preactivation residual block; names match released weights."""

    def __init__(self, hidden_size, kernel_size, dilation):
        super().__init__()
        self.bn_1 = nn.BatchNorm1d(hidden_size)
        self.relu_1 = nn.ReLU()
        self.conv_res = nn.Conv1d(
            hidden_size, hidden_size, kernel_size, padding="same", dilation=dilation
        )
        self.bn_2 = nn.BatchNorm1d(hidden_size)
        self.relu_2 = nn.ReLU()
        self.conv_block = nn.Conv1d(hidden_size, hidden_size, 1, padding="same")

    def forward(self, features):
        output = self.conv_res(self.relu_1(self.bn_1(features)))
        output = self.conv_block(self.relu_2(self.bn_2(output)))
        return output + features


class AdhunterNetwork(nn.Module):
    """Map all 53 residue embeddings to one quantitative activity prediction."""

    def __init__(
        self, hidden_size, kernel_size, dilation, num_res_blocks,
        embedding_size=1280, sequence_length=53,
    ):
        super().__init__()
        self.conv_init = nn.Conv1d(
            embedding_size, hidden_size, kernel_size, padding="same"
        )
        self.res_blocks = nn.ModuleList([
            ResidualBlock(hidden_size, kernel_size, dilation)
            for _ in range(num_res_blocks)
        ])
        self.pool = nn.MaxPool1d(sequence_length)
        self.lin = nn.Linear(hidden_size, 1)

    def forward(self, embeddings):
        output = self.conv_init(embeddings.transpose(2, 1))
        for block in self.res_blocks:
            output = block(output)
        return self.lin(self.pool(output).squeeze(-1))


class AdhunterHead(nn.Module):
    """Keep the upstream Lightning wrapper's ``model.`` checkpoint prefix."""

    def __init__(self, **parameters):
        super().__init__()
        self.model = AdhunterNetwork(**parameters)

    def forward(self, embeddings):
        return self.model(embeddings)
