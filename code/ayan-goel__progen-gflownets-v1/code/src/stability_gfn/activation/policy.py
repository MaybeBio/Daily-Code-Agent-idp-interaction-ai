"""Activation policy contexts and paths, without inherited charge targets.

The adapted backbone and matched update are shared with the IDR experiments.
Only position and prompt identity supplement the causal ProGen state here;
terminal activation predictions never enter intermediate policy features.
"""

import torch
from torch.nn import functional as F

from ..guidance import GuidanceHead
from ..idr.data import ALPHABET
from ..idr.idiom_backbone import LastBlockIDiom
from ..idr.lastblock_backbone import LastBlockProGen
from ..idr.lastblock_training import _residue_ids


class ActivationHead(GuidanceHead):
    """Zero-initialized token correction plus a direct position correction."""

    def __init__(self, feature_size, prompt_count, hidden_size=128):
        super().__init__(feature_size, prompt_count + 1, 20, hidden_size)
        self.task_weight = torch.nn.Parameter(torch.zeros(20, 1))

    def forward(self, features, context):
        return super().forward(features, context) + F.linear(
            context[..., :1], self.task_weight
        )


def context_features(positions, prompt_indices, prompt_count, tail_length, device):
    """Return progress and a fixed prompt one-hot, without future information."""
    positions = torch.as_tensor(positions, device=device)
    indices = torch.as_tensor(prompt_indices, dtype=torch.long, device=device)
    if positions.shape != indices.shape or tail_length < 1:
        raise ValueError("Position and prompt arrays must have the same shape")
    if ((positions < 0) | (positions >= tail_length)).any():
        raise ValueError("Context position must precede a generated residue")
    return torch.cat(
        [
            positions.float().unsqueeze(-1) / tail_length,
            F.one_hot(indices, prompt_count).float(),
        ],
        dim=-1,
    )


def make_head(reference, prompt_count, config, seed):
    """A fresh head starts exactly at the same canonical-residue prior."""
    with torch.random.fork_rng(devices=[]):
        torch.random.default_generator.manual_seed(seed)
        head = ActivationHead(
            reference.hidden_size, prompt_count, config["hidden_size"]
        )
    return head.to(reference.device)


def trajectory_terms(features, logits, head, rows, config, prompt_count):
    """Teacher-forced path log probabilities with position/prompt context.

    The final supplied prefix residue predicts the first tail residue. Account
    for each model's prepended control tokens and score 53 residue actions.
    Only the caller's original-reference logits define the immutable prior.
    """
    prefix_length, total_length = config["prefix_length"], config["length"]
    tail_length = total_length - prefix_length
    # IDiom prepends START + 132, while ProGen prepends one direction token.
    idiom = config.get("reward_formulation") == "idiom_validated_v1"
    offset = 3 if idiom else 0
    if not rows or tail_length <= 0:
        raise ValueError("Need nonempty generated paths")
    if (
        features.ndim != 3
        or logits.ndim != 3
        or features.shape[:2] != logits.shape[:2]
        or len(rows) != features.shape[0]
        or features.shape[1] < total_length + offset
    ):
        raise ValueError("Feature and logit shapes do not match paths")
    if any(
        len(row["sequence"]) != total_length
        or row["tail"] != row["sequence"][prefix_length:]
        or set(row["sequence"]) - set(ALPHABET)
        or not 0 <= row["prompt_index"] < prompt_count
        for row in rows
    ):
        raise ValueError("Invalid sequence or prompt identity")
    features = features[:, prefix_length + offset : total_length + offset]
    logits = logits[:, prefix_length + offset : total_length + offset]
    canonical_logits = logits[..., :20] if idiom else logits[..., list(_residue_ids())]
    correction = 0
    if head is not None:
        positions = torch.arange(tail_length, device=features.device)
        positions = positions.expand(len(rows), -1)
        indices = torch.tensor(
            [r["prompt_index"] for r in rows], device=features.device
        )
        indices = indices[:, None].expand(-1, tail_length)
        context = context_features(
            positions, indices, prompt_count, tail_length, features.device
        )
        correction = head(features, context)
    actions = torch.tensor(
        [[ALPHABET.index(residue) for residue in row["tail"]] for row in rows],
        device=features.device,
    )

    def path_probability(values):
        return values.log_softmax(-1).gather(-1, actions[..., None]).squeeze(-1).sum(-1)

    log_policy = path_probability(canonical_logits + correction)
    log_base = path_probability(canonical_logits)
    mass = (canonical_logits.logsumexp(-1) - logits.logsumexp(-1)).exp().mean(-1)
    if not all(torch.isfinite(value).all() for value in (log_policy, log_base, mass)):
        raise ValueError("Nonfinite path probabilities")
    return log_policy, log_base, mass


@torch.no_grad()
def sample_batch(
    backbone,
    head,
    prompts,
    prompt_indices,
    config,
    generator,
    *,
    arm,
    replicate,
    batch_id,
):
    """Sample full-support tails; adapted probabilities never replace p0."""
    prefix_length = config["prefix_length"]
    tail_length = config["length"] - prefix_length
    sequences = [prompts[i]["sequence"][:prefix_length] for i in prompt_indices]
    residue_ids = torch.tensor(backbone.residue_ids(ALPHABET), device=backbone.device)
    next_input = backbone.encode(sequences)
    cache = None
    log_base = torch.zeros(len(sequences), device=backbone.device)
    log_policy = torch.zeros_like(log_base)
    canonical_mass = torch.zeros_like(log_base)
    for position in range(tail_length):
        features, logits, cache = backbone.step(next_input, cache)
        canonical_logits = logits[:, residue_ids]
        correction = 0
        if head is not None:
            context = context_features(
                [position] * len(sequences),
                prompt_indices,
                len(prompts),
                tail_length,
                backbone.device,
            )
            correction = head(features, context)
        base_logps = canonical_logits.log_softmax(-1)
        policy_logps = (canonical_logits + correction).log_softmax(-1)
        if not torch.isfinite(policy_logps).all():
            raise ValueError("Nonfinite generation probabilities")
        actions = torch.multinomial(policy_logps.exp(), 1, generator=generator)
        log_base += base_logps.gather(1, actions).squeeze(1)
        log_policy += policy_logps.gather(1, actions).squeeze(1)
        canonical_mass += (canonical_logits.logsumexp(-1) - logits.logsumexp(-1)).exp()
        for index, action in enumerate(actions.squeeze(1).tolist()):
            sequences[index] += ALPHABET[action]
        next_input = residue_ids[actions]
    rows = []
    for index, (sequence, prompt_index) in enumerate(zip(sequences, prompt_indices)):
        rows.append(
            dict(
                id=f"{replicate}-{arm}-{batch_id}-{index}",
                replicate=replicate,
                arm=arm,
                prompt_id=prompts[prompt_index]["id"],
                prompt_index=prompt_index,
                prefix=sequence[:prefix_length],
                sequence=sequence,
                tail=sequence[prefix_length:],
                log_prior=float(log_base[index]),
                log_policy=float(log_policy[index]),
                mean_canonical_probability_mass=float(
                    canonical_mass[index] / tail_length
                ),
            )
        )
    if isinstance(backbone, (LastBlockProGen, LastBlockIDiom)):
        features, logits = backbone.reference.forward(
            [row["sequence"][:-1] for row in rows]
        )
        _, reference_logps, mass = trajectory_terms(
            features, logits, None, rows, config, len(prompts)
        )
        for index, row in enumerate(rows):
            row["adapted_base_log_probability"] = row["log_prior"]
            row["log_prior"] = float(reference_logps[index])
            row["mean_canonical_probability_mass"] = float(mass[index])
    return rows
