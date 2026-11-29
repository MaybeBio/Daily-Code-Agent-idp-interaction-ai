import math
import numpy as np

from dataclasses import dataclass
from typing import Optional

# -----------------------------
# Internal helpers
# -----------------------------
def _get_rng(rng: Optional[np.random.Generator]) -> np.random.Generator:
    """Return a numpy Generator (create default if None)."""
    return rng if rng is not None else np.random.default_rng()


def _validate_positive(name: str, x: float) -> None:
    if not (x > 0):
        raise ValueError(f"{name} must be > 0, got {x!r}")

# -----------------------------
# Streaming stats helpers
# -----------------------------

@dataclass
class OnlineMoments:
    n: int = 0
    mean: float = 0.0
    m2: float = 0.0
    minv: float = math.inf
    maxv: float = -math.inf

    def update(self, x: float) -> None:
        self.n += 1
        delta = x - self.mean
        self.mean += delta / self.n
        delta2 = x - self.mean
        self.m2 += delta * delta2
        self.minv = min(self.minv, x)
        self.maxv = max(self.maxv, x)

    @property
    def var(self) -> float:
        return self.m2 / (self.n - 1) if self.n > 1 else float("nan")

    @property
    def std(self) -> float:
        return math.sqrt(self.var) if self.n > 1 else float("nan")
