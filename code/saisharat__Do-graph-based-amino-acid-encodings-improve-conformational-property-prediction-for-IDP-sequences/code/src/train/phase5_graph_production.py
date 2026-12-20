
from __future__ import annotations

import hashlib
import json
import math
import os
import random
import tempfile
from pathlib import Path
from typing import Any, Mapping

import numpy as np
import torch


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def atomic_torch_save(path: Path, payload: Any) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)

    fd, temporary_name = tempfile.mkstemp(
        prefix=path.name + ".tmp.",
        dir=str(path.parent),
    )

    try:
        with os.fdopen(fd, "wb") as handle:
            torch.save(payload, handle)
            handle.flush()
            os.fsync(handle.fileno())

        os.replace(temporary_name, path)

    except Exception:
        try:
            os.unlink(temporary_name)
        except FileNotFoundError:
            pass
        raise


def atomic_write_bytes(path: Path, payload: bytes) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)

    fd, temporary_name = tempfile.mkstemp(
        prefix=path.name + ".tmp.",
        dir=str(path.parent),
    )

    try:
        with os.fdopen(fd, "wb") as handle:
            handle.write(payload)
            handle.flush()
            os.fsync(handle.fileno())

        os.replace(temporary_name, path)

    except Exception:
        try:
            os.unlink(temporary_name)
        except FileNotFoundError:
            pass
        raise


def write_once_or_identical(path: Path, payload: bytes) -> str:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)

    if path.exists():
        existing = path.read_bytes()

        if existing != payload:
            raise RuntimeError(
                "Immutable artifact already exists with different bytes: "
                f"{path}"
            )

        return hashlib.sha256(existing).hexdigest()

    atomic_write_bytes(path, payload)

    if path.read_bytes() != payload:
        raise RuntimeError(
            f"Post-write verification failed: {path}"
        )

    return hashlib.sha256(payload).hexdigest()


def cast_output_fp32(
    output: Mapping[str, Any],
) -> dict[str, Any]:

    converted = {}

    for key, value in output.items():

        if torch.is_tensor(value) and value.is_floating_point():
            converted[str(key)] = value.float()
        else:
            converted[str(key)] = value

    return converted


def set_run_seed(seed: int) -> None:

    seed = int(seed)

    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    torch.cuda.manual_seed_all(seed)


def capture_rng_state() -> dict[str, Any]:

    return {
        "python": random.getstate(),
        "numpy": np.random.get_state(),
        "torch_cpu": torch.get_rng_state(),
        "torch_cuda_all": torch.cuda.get_rng_state_all(),
    }


def restore_rng_state(state: Mapping[str, Any]) -> None:

    random.setstate(state["python"])
    np.random.set_state(state["numpy"])
    torch.set_rng_state(state["torch_cpu"])
    torch.cuda.set_rng_state_all(state["torch_cuda_all"])


def optimizer_state_to_device(
    optimizer: torch.optim.Optimizer,
    device: torch.device,
) -> None:

    for state in optimizer.state.values():

        for key, value in list(state.items()):

            if torch.is_tensor(value):
                state[key] = value.to(device)


class LinearWarmupCosineScheduler:
    """
    Optimizer-update scheduler matching the frozen Cell-12 contract.

    completed_updates means the number of optimizer.step() calls that
    have already completed.

    LR is always configured for the NEXT optimizer update.
    """

    def __init__(
        self,
        optimizer: torch.optim.Optimizer,
        *,
        total_updates: int,
        warmup_updates: int,
    ) -> None:

        self.optimizer = optimizer
        self.total_updates = int(total_updates)
        self.warmup_updates = int(warmup_updates)

        if self.total_updates < 1:
            raise ValueError("total_updates must be >= 1")

        if not (
            1
            <= self.warmup_updates
            <
            self.total_updates
        ):
            raise ValueError(
                "warmup_updates must satisfy "
                "1 <= warmup_updates < total_updates"
            )

        self.base_lrs = []

        for group in self.optimizer.param_groups:

            base_lr = float(
                group.get(
                    "initial_lr",
                    group["lr"],
                )
            )

            group["initial_lr"] = base_lr
            self.base_lrs.append(base_lr)

        self.completed_updates = 0

        self._apply_next_lr()


    def _factor(
        self,
        zero_based_update_index: int,
    ) -> float:

        index = int(
            zero_based_update_index
        )

        if index >= self.total_updates:
            return 0.0

        update_number = index + 1

        if update_number <= self.warmup_updates:

            return (
                update_number
                /
                self.warmup_updates
            )

        decay_updates = (
            self.total_updates
            -
            self.warmup_updates
        )

        progress = (
            update_number
            -
            self.warmup_updates
        ) / decay_updates

        progress = min(
            max(
                progress,
                0.0,
            ),
            1.0,
        )

        return (
            0.5
            *
            (
                1.0
                +
                math.cos(
                    math.pi
                    *
                    progress
                )
            )
        )


    def _apply_next_lr(
        self,
    ) -> None:

        factor = self._factor(
            self.completed_updates
        )

        for group, base_lr in zip(
            self.optimizer.param_groups,
            self.base_lrs,
        ):

            group["lr"] = (
                float(base_lr)
                *
                float(factor)
            )


    def step(
        self,
    ) -> None:

        self.completed_updates += 1

        self._apply_next_lr()


    def get_last_lr(
        self,
    ) -> list[float]:

        return [
            float(
                group["lr"]
            )
            for group
            in self.optimizer.param_groups
        ]


    def state_dict(
        self,
    ) -> dict[str, Any]:

        return {
            "total_updates":
                self.total_updates,

            "warmup_updates":
                self.warmup_updates,

            "completed_updates":
                self.completed_updates,

            "base_lrs":
                list(
                    self.base_lrs
                ),
        }


    def load_state_dict(
        self,
        state: Mapping[str, Any],
    ) -> None:

        if int(
            state["total_updates"]
        ) != self.total_updates:

            raise RuntimeError(
                "Scheduler total_updates mismatch."
            )

        if int(
            state["warmup_updates"]
        ) != self.warmup_updates:

            raise RuntimeError(
                "Scheduler warmup_updates mismatch."
            )

        observed_base_lrs = [
            float(v)
            for v
            in state["base_lrs"]
        ]

        if observed_base_lrs != self.base_lrs:

            raise RuntimeError(
                "Scheduler base_lrs mismatch."
            )

        self.completed_updates = int(
            state["completed_updates"]
        )

        if not (
            0
            <= self.completed_updates
            <= self.total_updates
        ):

            raise RuntimeError(
                "Invalid scheduler completed_updates."
            )

        self._apply_next_lr()


def _validate_fp32_loss(
    loss: torch.Tensor,
    *,
    context: str,
) -> None:

    if not torch.is_tensor(loss):

        raise RuntimeError(
            f"{context}: objective did not return a Tensor loss."
        )

    if loss.ndim != 0:

        raise RuntimeError(
            f"{context}: objective loss is not scalar."
        )

    if loss.dtype != torch.float32:

        raise RuntimeError(
            f"{context}: objective loss is not FP32: {loss.dtype}"
        )

    if not bool(
        torch.isfinite(loss)
    ):

        raise RuntimeError(
            f"{context}: objective loss is non-finite."
        )


def train_epoch(
    *,
    model: torch.nn.Module,
    loader,
    objective_id: str,
    objective_executor,
    optimizer: torch.optim.Optimizer,
    scheduler: LinearWarmupCosineScheduler,
    device: torch.device,
    accumulation_steps: int,
    grad_clip_max_norm: float,
    non_blocking_h2d: bool,
) -> dict[str, Any]:

    accumulation_steps = int(
        accumulation_steps
    )

    if accumulation_steps < 1:
        raise ValueError(
            "accumulation_steps must be >= 1"
        )

    model.train()

    optimizer.zero_grad(
        set_to_none=True
    )

    total_loss_sum = 0.0
    total_graphs = 0
    completed_optimizer_updates = 0
    maximum_preclip_grad_norm = 0.0

    window_graph_count = 0

    loader_batches = len(loader)


    for batch_index, batch in enumerate(loader):

        batch = batch.to(
            device,
            non_blocking=bool(
                non_blocking_h2d
            ),
        )

        batch_graphs = int(
            batch.num_graphs
        )

        if batch_graphs < 1:
            raise RuntimeError(
                "TRAIN batch contains no graphs."
            )


        with torch.autocast(
            device_type="cuda",
            dtype=torch.bfloat16,
            enabled=True,
        ):

            raw_output = model(
                batch
            )


        fp32_output = cast_output_fp32(
            raw_output
        )


        _, loss = objective_executor(
            objective_id,
            fp32_output,
            batch,
        )


        _validate_fp32_loss(
            loss,
            context="TRAIN",
        )


        # Each objective returns a batch mean.
        # Backpropagate the batch sum and normalize all gradients by the
        # exact number of graphs in the accumulation window before stepping.
        weighted_loss = (
            loss
            *
            batch_graphs
        )

        weighted_loss.backward()

        window_graph_count += (
            batch_graphs
        )

        total_loss_sum += (
            float(
                loss.detach()
                .cpu()
                .item()
            )
            *
            batch_graphs
        )

        total_graphs += (
            batch_graphs
        )


        is_accumulation_boundary = (
            (
                batch_index + 1
            )
            %
            accumulation_steps
            ==
            0
        )

        is_final_batch = (
            batch_index + 1
            ==
            loader_batches
        )


        if (
            is_accumulation_boundary
            or
            is_final_batch
        ):

            if window_graph_count < 1:

                raise RuntimeError(
                    "Gradient accumulation window is empty."
                )


            finite_gradient_tensors = 0
            nonzero_gradient_tensors = 0


            for name, parameter in model.named_parameters():

                if (
                    not parameter.requires_grad
                    or
                    parameter.grad is None
                ):
                    continue


                parameter.grad.div_(
                    float(
                        window_graph_count
                    )
                )


                if not bool(
                    torch.isfinite(
                        parameter.grad
                    ).all()
                ):

                    raise RuntimeError(
                        "Non-finite TRAIN gradient: "
                        f"{name}"
                    )


                finite_gradient_tensors += 1


                if bool(
                    (
                        parameter.grad.abs()
                        >
                        0
                    ).any()
                ):

                    nonzero_gradient_tensors += 1


            if finite_gradient_tensors == 0:

                raise RuntimeError(
                    "TRAIN produced no model gradients."
                )


            if nonzero_gradient_tensors == 0:

                raise RuntimeError(
                    "TRAIN produced only zero gradients."
                )


            preclip_norm = torch.nn.utils.clip_grad_norm_(

                model.parameters(),

                max_norm=float(
                    grad_clip_max_norm
                ),

            )


            if not bool(
                torch.isfinite(
                    preclip_norm
                )
            ):

                raise RuntimeError(
                    "TRAIN gradient norm is non-finite."
                )


            maximum_preclip_grad_norm = max(

                maximum_preclip_grad_norm,

                float(
                    preclip_norm
                    .detach()
                    .cpu()
                    .item()
                ),

            )


            optimizer.step()

            scheduler.step()

            completed_optimizer_updates += 1


            optimizer.zero_grad(
                set_to_none=True
            )


            window_graph_count = 0


        del batch
        del raw_output
        del fp32_output
        del loss
        del weighted_loss


    if total_graphs < 1:

        raise RuntimeError(
            "TRAIN epoch processed no graphs."
        )


    return {

        "loss_total":
            total_loss_sum
            /
            total_graphs,

        "graphs":
            total_graphs,

        "loader_batches":
            loader_batches,

        "optimizer_updates":
            completed_optimizer_updates,

        "maximum_preclip_grad_norm":
            maximum_preclip_grad_norm,

    }


@torch.inference_mode()
def validate_epoch(
    *,
    model: torch.nn.Module,
    loader,
    objective_id: str,
    objective_executor,
    device: torch.device,
    non_blocking_h2d: bool,
) -> dict[str, Any]:

    model.eval()

    total_loss_sum = 0.0
    total_graphs = 0

    loader_batches = len(loader)


    for batch in loader:

        batch = batch.to(
            device,
            non_blocking=bool(
                non_blocking_h2d
            ),
        )


        batch_graphs = int(
            batch.num_graphs
        )


        with torch.autocast(
            device_type="cuda",
            dtype=torch.bfloat16,
            enabled=True,
        ):

            raw_output = model(
                batch
            )


        fp32_output = cast_output_fp32(
            raw_output
        )


        _, loss = objective_executor(
            objective_id,
            fp32_output,
            batch,
        )


        _validate_fp32_loss(
            loss,
            context="VALIDATION",
        )


        total_loss_sum += (
            float(
                loss.detach()
                .cpu()
                .item()
            )
            *
            batch_graphs
        )

        total_graphs += (
            batch_graphs
        )


        del batch
        del raw_output
        del fp32_output
        del loss


    if total_graphs < 1:

        raise RuntimeError(
            "VALIDATION epoch processed no graphs."
        )


    return {

        "loss_total":
            total_loss_sum
            /
            total_graphs,

        "graphs":
            total_graphs,

        "loader_batches":
            loader_batches,

    }


def shutdown_loader(
    loader,
) -> None:

    iterator = getattr(
        loader,
        "_iterator",
        None,
    )

    if iterator is None:
        return

    shutdown = getattr(
        iterator,
        "_shutdown_workers",
        None,
    )

    if callable(shutdown):

        shutdown()
