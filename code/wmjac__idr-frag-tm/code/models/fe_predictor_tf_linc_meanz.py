#!/usr/bin/env python
# coding: utf-8

import os
import torch
import torch.nn as nn
import math
import torch.nn.functional as F
from typing import Optional
import scipy.constants as sc
from typing import Dict, Any, Tuple, Union
from torch.func import vmap, grad, hessian

kb = sc.k
T = 300
convert = 0.1*kb*T*1e27/101325

class force_field_encoder(nn.Module):
    def __init__(
        self,
        zdim: int,
        d_model: int = 16,
        num_heads: int = 2,
        ff_dim: int = 48,
        num_layers: int = 3,
        max_len: int = 50,
        dropout: float = 0.1,
        vocab_size: int = 20,   # assuming 20 unique tokens
    ):
        super().__init__()

        # 1. token embedding
        self.tok_emb = nn.Embedding(vocab_size, d_model)

        # 2. positional encoding (fixed, added to token embeddings)
        pe = torch.zeros(max_len, d_model)
        position = torch.arange(max_len, dtype=torch.float).unsqueeze(1)
        div_term = torch.exp(
            torch.arange(0, d_model, 2, dtype=torch.float) *
            (-torch.log(torch.tensor(10000.0)) / d_model)
        )
        pe[:, 0::2] = torch.sin(position * div_term)
        pe[:, 1::2] = torch.cos(position * div_term)
        self.register_buffer("pos_encoding", pe.unsqueeze(0))  # shape [1, L, D]

        # 3. Transformer encoder
        enc_layer = nn.TransformerEncoderLayer(
            d_model=d_model,
            nhead=num_heads,
            dim_feedforward=ff_dim,
            dropout=dropout,
            batch_first=True,
        )
        self.encoder = nn.TransformerEncoder(enc_layer, num_layers)

        # 4. projection head
        self.head = nn.Linear(d_model, zdim)

    @staticmethod
    def _inverse_seq(seqs: torch.Tensor) -> torch.Tensor:
        """Reverse sequences along length dimension (dim=1)."""
        if seqs is None:
            return None
        return torch.flip(seqs, dims=[1])

    def _encode(self, token_batch: torch.Tensor, padding_mask: torch.Tensor | None = None):
        """Token -> embedding space → mean-pooled latent."""
        # --- NEW: make sure inputs are on the same device as the model ---
        device = self.tok_emb.weight.device
        token_batch = token_batch.to(device)
        if padding_mask is not None:
            padding_mask = padding_mask.to(device)
        # -----------------------------------------------------------------

        x = self.tok_emb(token_batch)                               # [B, L, D]
        x = x + self.pos_encoding[:, : x.size(1)]                   # broadcast PE

        x = self.encoder(x, src_key_padding_mask=padding_mask)      # [B, L, D]

        # mean-pool while ignoring padding
        if padding_mask is not None:
            lengths = (~padding_mask).sum(dim=1, keepdim=True)      # [B, 1]
            x = (
                x.masked_fill(padding_mask.unsqueeze(-1), 0)
                 .sum(dim=1) / lengths.clamp(min=1)
            )
        else:
            x = x.mean(dim=1)

        return self.head(x)                                         # [B, zdim]

    def forward(self, token_batch: torch.Tensor, padding_mask: torch.Tensor | None = None):
        """
        token_batch : LongTensor [B, L]    — padded with an index (e.g. 0)
        padding_mask: BoolTensor [B, L]    — True where padded
        """
        out_fwd = self._encode(token_batch, padding_mask)
        out_rev = self._encode(self._inverse_seq(token_batch), self._inverse_seq(padding_mask))
        return 0.5 * (out_fwd + out_rev)

class latent_force_conc_representation(nn.Module):
    def __init__(self):
        super().__init__()
        
    def forward(self, latents, concs):
        """
        latent1: N*zdim
        latents: N*s*zdim, concs: N*s*1
        """
        zc_pairs = torch.cat((latents, concs),axis = 2) 
        return zc_pairs #N*s*(zdim+1)

class mean_field_decoder(nn.Module):
    def __init__(self, zdim):
        super().__init__()
        self.zdim = zdim
        self.net = nn.Sequential(
                nn.Linear(zdim, 128),
                nn.SiLU(),
                nn.Linear(128,64),
                nn.SiLU(),
                nn.Linear(64, zdim * (zdim + 1) // 2),
                )

        iu, ju = torch.triu_indices(zdim, zdim)
        self.register_buffer("iu", iu, persistent=False)
        self.register_buffer("ju", ju, persistent=False)

    def vector_to_sym_single(self, v):
        # v: (nTri,)
        z = self.zdim
        G = v.new_zeros((z, z))
        G[self.iu, self.ju] = v
        G = G + G.T - torch.diag(torch.diag(G))
        return G

    def _fex_from_xp_single(self, xp):
        # xp: (z,) -> scalar
        params = self.net(xp)                 # (nTri,)
        G = self.vector_to_sym_single(params) # (z, z)
        return xp @ G @ xp                    # scalar

    def forward(self, x, grad_out = True, hessian_out = False):
        # x: (B, z)
        xp = x * 10                         # (B, z)

        f_single = self._fex_from_xp_single

        fex = vmap(f_single)(xp)              # (B,)

        if grad_out:
            grad_fex = vmap(grad(f_single))(xp)   # (B, z)

            Pex = (grad_fex * xp).sum(dim=1) - fex  # (B,)

        if hessian_out:
            hess_fex = vmap(hessian(f_single))(xp)  # (B, z, z)

        if not grad_out and not hessian_out:
            return (fex[:, None])/10, None, None, None
        elif grad_out and not hessian_out:
            return (fex[:, None])/10, (Pex[:, None])/10, grad_fex, None
        elif grad_out and hessian_out:
            return (fex[:, None])/10, (Pex[:, None])/10, grad_fex, hess_fex*10

class integrated_fe_predictor(nn.Module):
    def __init__(self, zdim):
        super().__init__()
        self.model1 = force_field_encoder(zdim)
        self.model3 = mean_field_decoder(zdim)

    def forward(self, x, grad_out = True, hessian_out = False):

        b, n, lp1 = x.shape
        l = lp1-1

        tokens = x[:, :, :-1].long()          # ① cast to int (torch.int64 / torch.long)
        tokens = tokens.contiguous().view(b * n, l)
        latents = self.model1(tokens).view(b, n, -1)
        concs = x[:,:,-1:]
        ctot = concs.sum(dim = 1) #(N,1)
        x = (concs * latents).sum(dim = 1)
        out_tf = self.model3(x, grad_out = grad_out, hessian_out = hessian_out)
        
        return out_tf


# ##### UNIFIED API #####

# This module must expose a minimal interface consumed by eval_model.IDPMixtureModel.
# The intent is that eval_model.py contains no predictor-specific filesystem or
# architecture assumptions.

# Required objects / hooks (called by eval_model.py)
# --------------------------------------------------

# 1) _encoder_name : str
#    - Attribute name on each loaded model used to compute native latent vectors z.
#    - Must be a valid attribute on the model instances returned by
#      _discover_and_load_models.

# 2) _decoder_name : str
#    - Attribute name on each loaded model used to evaluate free energy and
#      related quantities.
#    - Must be a valid attribute on the model instances returned by
#      _discover_and_load_models.

# 3) _discover_and_load_models(
#        model_path: Union[str, os.PathLike[str]],
#        device: str | torch.device
#    ) -> tuple[int, list[torch.nn.Module]]
#    - Discovers all model ensemble members for this predictor using module-defined
#      on-disk conventions.
#    - Loads each checkpoint exactly once onto the provided device.
#    - Returns:
#        zdim   : inferred latent dimension shared by all model ensemble members
#        models : list of length K (the discovered model ensemble size),
#                 where each element is a torch.nn.Module that is:
#                   • fully instantiated
#                   • load_state_dict(...) applied
#                   • moved to the requested device
#                   • set to eval()
#                   • has all parameters with requires_grad = False

# Optional / internal helpers (not called by eval_model.py)
# --------------------------------------------------------

# - _infer_zdim_from_state_dict(state: Dict[str, Any], *, checkpoint_path: str) -> int
#     Helper used internally by _discover_and_load_models to infer the latent
#     dimension from a checkpoint state_dict. This function is not called
#     externally.

# - integrated_fe_predictor(zdim) -> torch.nn.Module
#     A conventional factory used internally by this module to construct model
#     instances. The specific factory name and implementation are module-defined
#     and not relied upon by eval_model.py.

# Notes
# -----
# - eval_model.py is responsible for standardized alignment handling after
#   models are loaded.
# - The model ensemble size NUM_MODELS is determined solely by this module’s discovery
#   logic. eval_model.py may optionally assert that it matches a user-specified
#   override.


_encoder_name = 'model1'   # Name of encoder method in integrated_fe_predictor
_decoder_name = 'model3'   # Name of decoder method in integrated_fe_predictor


def _infer_zdim_from_state_dict(state: Dict[str, Any], *, checkpoint_path: str) -> int:
    """
    Infer zdim from a checkpoint state_dict, using known latent-head parameter keys.

    In the checkpoint, zdim is represented by:
      - model1.head.bias: (zdim,)
      - model1.head.weight: (zdim, d_model)
      - model3.net.0.weight: (hidden, zdim)
    """
    def _shape(key: str) -> Optional[Tuple[int, ...]]:
        v = state.get(key)
        if torch.is_tensor(v):
            return tuple(int(x) for x in v.shape)
        return None

    s = _shape("model1.head.bias")
    if s is not None:
        if len(s) != 1:
            raise ModelLoadError(
                f"{checkpoint_path}: expected model1.head.bias to be 1D, got shape {s}"
            )
        return s[0]

    s = _shape("model1.head.weight")
    if s is not None:
        if len(s) != 2:
            raise ModelLoadError(
                f"{checkpoint_path}: expected model1.head.weight to be 2D, got shape {s}"
            )
        return s[0]

    s = _shape("model3.net.0.weight")
    if s is not None:
        if len(s) != 2:
            raise ModelLoadError(
                f"{checkpoint_path}: expected model3.net.0.weight to be 2D, got shape {s}"
            )
        return s[1]

    raise ModelLoadError(
        f"{checkpoint_path}: could not infer zdim. Missing keys: "
        "model1.head.bias / model1.head.weight / model3.net.0.weight"
    )


def _discover_and_load_models(
    model_path: Union[str, os.PathLike[str]],
    device: str | torch.device
) -> tuple[int, list[torch.nn.Module]]:
    """
    Discover model checkpoints for this fe_predictor module, infer (NUM_MODELS, zdim),
    and load the torch models exactly once onto the requested device.

    Returns
    -------
    zdim : int
        Inferred latent dimension shared by all checkpoints.
    models : list[torch.nn.Module]
        Instantiated, loaded, eval()'d models on the requested device with grads disabled.
    """
    import os
    import glob
    from pathlib import Path

    dev = torch.device(device)
    mp = Path(os.fspath(model_path))

    # ---- Module-defined checkpoint discovery (file-structure policy lives here) ----
    # For this module, prefer model_path/bestm if present; otherwise fall back to model_path.
    search_dir = mp / "bestm"
    if not search_dir.is_dir():
        search_dir = mp

    pths = sorted(glob.glob(str(search_dir / "*.pth")))
    if len(pths) == 0:
        raise FileNotFoundError(f"No .pth checkpoints found under: {search_dir}")

    # ---- Load each checkpoint once, infer zdim, instantiate + load model ----
    models: list[torch.nn.Module] = []
    zdim: int | None = None

    for pth in pths:
        # Load checkpoint once onto the target device
        try:
            ckpt = torch.load(pth, map_location=dev, weights_only=True)
        except TypeError:
            ckpt = torch.load(pth, map_location=dev)
        except Exception as exc:
            raise RuntimeError(f"Failed to load checkpoint {pth}: {exc}") from exc

        state = ckpt["state_dict"] if isinstance(ckpt, dict) and "state_dict" in ckpt else ckpt
        if not isinstance(state, dict):
            raise RuntimeError(f"Checkpoint {pth} did not contain a state dict.")

        # Infer zdim from the state dict
        try:
            this_zdim = int(_infer_zdim_from_state_dict(state, checkpoint_path=pth))
        except Exception as exc:
            raise RuntimeError(f"Failed to infer zdim from {pth}: {exc}") from exc

        if zdim is None:
            zdim = this_zdim
        elif this_zdim != zdim:
            raise RuntimeError(f"Inconsistent inferred zdim: got {this_zdim} from {pth}, expected {zdim}")

        # Instantiate + load the model
        model = integrated_fe_predictor(zdim).to(dev)
        try:
            model.load_state_dict(state)
        except Exception as exc:
            raise RuntimeError(f"Failed to load state dict for {pth}: {exc}") from exc

        model.eval()
        for p in model.parameters():
            p.requires_grad_(False)

        models.append(model)

    assert zdim is not None
    return zdim, models
