"""DisProt-SpMNet: multi-task structure prediction for intrinsically disordered regions."""
from .models.network import MultiTaskNet
from .models.spm import SE1D, SpM1D

__version__ = "1.0.0"
__all__ = ["MultiTaskNet", "SpM1D", "SE1D"]
