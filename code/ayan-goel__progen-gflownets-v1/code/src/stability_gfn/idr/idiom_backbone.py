"""Frozen IDiom and final-block policy adapters for the activation experiment."""

import copy
from collections import Counter

import torch

from ..vendor.idiom.attention import KVCache
from ..vendor.idiom.tokenizer import Tokenizer


class FrozenIDiom:
    def __init__(self, model):
        if any(p.requires_grad for p in model.parameters()) or any(
            m.training for m in model.modules()
        ):
            raise ValueError("IDiom reference must be frozen and in evaluation mode")
        self.model = model
        self.device = model.embed.weight.device
        self.hidden_size = model.cfg.d_model
        self.tokenizer = Tokenizer()
        self.work = Counter()

    def encode(self, sequences):
        tok = self.tokenizer
        return torch.tensor(
            [[tok.start_id, *tok.encode("132" + seq)] for seq in sequences],
            device=self.device,
        )

    def residue_ids(self, alphabet):
        return self.tokenizer.encode(alphabet)

    @torch.no_grad()
    def _lower(self, tokens, cache):
        model = self.model
        past = cache.length if cache is not None else 0
        positions = torch.arange(past, past + tokens.shape[1], device=self.device)
        states = model.embed(tokens)
        for index, block in enumerate(model.blocks[:-1]):
            states = block(states, model.rope, positions, cache, index)
        self.work["lower_block_token_evaluations"] += tokens.numel() * (
            model.cfg.n_layers - 1
        )
        return states, positions

    def _finish(self, states, positions, block, cache=None):
        states = block(
            states, self.model.rope, positions, cache, self.model.cfg.n_layers - 1
        )
        if cache is not None:
            cache.length += len(positions)
            states = states[:, -1]
        features = self.model.final_norm(states)
        return features, self.model.lm_head(features)

    def forward(self, sequences):
        states, positions = self._lower(self.encode(sequences), None)
        return self._finish(states, positions, self.model.blocks[-1])

    def _step(self, tokens, cache, block):
        if cache is None:
            cache = KVCache(self.model.cfg.n_layers)
        states, positions = self._lower(tokens, cache)
        features, logits = self._finish(states, positions, block, cache)
        return features, logits, cache

    def step(self, tokens, cache=None):
        return self._step(tokens, cache, self.model.blocks[-1])


class LastBlockIDiom(FrozenIDiom):
    def __init__(self, reference):
        super().__init__(reference.model)
        self.reference = reference
        self.last_block = copy.deepcopy(self.model.blocks[-1]).requires_grad_(True)

    def parameters(self):
        return self.last_block.parameters()

    def step(self, tokens, cache=None):
        return self._step(tokens, cache, self.last_block)

    def forward(self, sequences):
        states, positions = self._lower(self.encode(sequences), None)
        return self._finish(states, positions, self.last_block)

    def forward_with_reference(self, sequences):
        states, positions = self._lower(self.encode(sequences), None)
        with torch.no_grad():
            frozen = self._finish(states, positions, self.model.blocks[-1])
        return (*self._finish(states, positions, self.last_block), *frozen)
