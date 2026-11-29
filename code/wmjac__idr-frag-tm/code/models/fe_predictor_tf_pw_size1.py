#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Jan 12 13:05:36 2026

@author: zhuangliu
"""

import torch
import torch.nn as nn
import torch.nn.functional as F
from typing import Optional
import scipy.constants as sc
from typing import Dict, Any, Tuple
from torch.func import vmap, grad, hessian

kb = sc.k # in the unit of J/mole
T = 300
convert = (1e-27)*101325/ (kb*T)  # 1/convert ~ 40.87


class force_field_encoder(nn.Module):
    def __init__(
        self,
        zdimm: int,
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
        #position = column vector of positions 0, 1, 2, …, L-1.
        #Shape before unsqueeze: [L]; after unsqueeze(1): [L, 1]
        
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
        self.zdim=zdimm
        
        head_out_dim = max(self.zdim - 1, 1)
        
        # 4. projection head
        self.head = nn.Linear(d_model, head_out_dim)


    @staticmethod
    def _inverse_seq(seqs: torch.Tensor) -> torch.Tensor:
        """Reverse sequences along length dimension (dim=1)."""
        if seqs is None:
            return None
        return torch.flip(seqs, dims=[1])

    #def _encode(self, token_batch: torch.Tensor, padding_mask: torch.Tensor | None = None):
    def _encode(self, token_batch: torch.Tensor,
                padding_mask: Optional[torch.Tensor] = None) -> torch.Tensor:
        """Token -> embedding space → mean-pooled latent."""
        x = self.tok_emb(token_batch)                               # [B, L, D]
        x = x + self.pos_encoding[:, : x.size(1)]                   # broadcast PE

        x = self.encoder(x, src_key_padding_mask=padding_mask)      # [B, L, D]

        # mean-pool while ignoring padding
        if padding_mask is not None:
            lengths = (~padding_mask).sum(dim=1, keepdim=True)      # [B, 1]
            x = (x.masked_fill(padding_mask.unsqueeze(-1), 0).sum(dim=1) /
                 lengths.clamp(min=1))
        else:
            x = x.mean(dim=1)

        return self.head(x)                                         # [B, zdim]

    def forward(self, token_batch: torch.Tensor, padding_mask: Optional[torch.Tensor] = None) -> torch.Tensor:
        """
        token_batch : LongTensor [B, L]    — padded with an index (e.g. 0)
        padding_mask: BoolTensor [B, L]    — True where padded
        """
        core = self._encode(token_batch, padding_mask)
        core_rev = self._encode(self._inverse_seq(token_batch), self._inverse_seq(padding_mask)) 
        
        core_avg = 0.5 * (core + core_rev)
        
        B = core.size(0)
        ones = torch.ones(B, 1, device=core.device, dtype=core.dtype)

        if self.zdim == 1:
            return ones
    
        core_main = core_avg[:, :self.zdim - 1]                         # [B, zdim-1]
        
        return torch.cat([core_main, ones], dim=1)                  # [B, zdim]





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


  

class P_ref(nn.Module):
    def __init__(self):
        super().__init__()
        self.max_power = 20

        # Raw coefficients for powers 3..max_power (learnable, unrestricted)
        self.raw_coeffs = nn.Parameter(torch.empty(self.max_power - 2).uniform_(-21, -20))
        
        # fixed factors 1/(p-1) for p=3..max_power, stored as a buffer
        #coeffs_f = torch.tensor([1.0 / (p - 1) for p in range(3, self.max_power + 1)], dtype=torch.float32)
        #self.register_buffer("coeffs_f", coeffs_f, persistent=True)


    def f_single(self, x1d: torch.Tensor) -> torch.Tensor:
        """
        x1d: (z,) -> scalar f_ref_ex
        """
        v = x1d[-1]  # scalar veff

        # vector of powers [v^3, v^4, ..., v^max_power] -> (P-2,)
        powers = torch.stack([v ** p for p in range(3, self.max_power + 1)], dim=0)

        coeffs = F.softplus(self.raw_coeffs).to(dtype=x1d.dtype)          # (P-2,)
        #coeffs_f = self.coeffs_f.to(device=x1d.device, dtype=x1d.dtype)   # (P-2,)
        coeffs_f = torch.tensor([1.0 / (p - 1) for p in range(3, self.max_power + 1)], dtype=x1d.dtype, device=x1d.device)


        # f_ref_ex = Σ_p a_p/(p-1) * v^p
        return (powers * coeffs * coeffs_f).sum()
        
        
    def forward(self, x):
        """
        Polynomial in veff = \\sum_i (ci * zi_last) = x_last
        but linear term remains 4.087 * ctot
        
        """
            
        # powers of S from 3 to max_power
        powers = [x[:,-1:] ** i for i in range(3, self.max_power + 1)]  # list of [N,1]
        powers_tensor = torch.cat(powers, dim=1)                 # [N, max_power-2]

        # non-negative coeffs
        coeffs = F.softplus(self.raw_coeffs)                     # [max_power-2]
        #coeffs_f = self.coeffs_f.to(device=x.device, dtype=x.dtype)
        coeffs_f = torch.tensor([1.0 / (p - 1) for p in range(3, self.max_power + 1)], dtype=x.dtype, device=x.device)


        f_ref_ex = torch.sum(powers_tensor * coeffs * coeffs_f, dim=1, keepdim=True)  # (B,1)
        
        return f_ref_ex




class P_int(nn.Module):
    def __init__(self, z,init_scale: float = 1e-2):
        super().__init__()
        self.d = int(z)

        # -------------------------------------------------
        # 2nd order: upper triangle indices and multiplicities
        # -------------------------------------------------
        idx2 = [(i, j) for i in range(self.d) for j in range(i, self.d)]
        i2 = torch.tensor([i for i, _ in idx2], dtype=torch.long)
        j2 = torch.tensor([j for _, j in idx2], dtype=torch.long)

        # multiplicity: diag -> 1, offdiag -> 2
        w2 = torch.where(
            i2 == j2,
            torch.ones_like(i2, dtype=torch.float32),
            torch.full_like(i2, 2.0, dtype=torch.float32)
        )

        self.register_buffer("i2", i2)
        self.register_buffer("j2", j2)
        self.register_buffer("w2", w2)

        # learn only independent upper-triangular entries
        self.g2 = nn.Parameter(torch.empty(len(idx2)))
        nn.init.normal_(self.g2, mean=0.0, std=init_scale)
        
    def f_single(self, x1d: torch.Tensor) -> torch.Tensor:
        """
        x1d: (z,) -> scalar f_int
        """
        si = x1d[self.i2]  # (M2,)
        sj = x1d[self.j2]  # (M2,)
        w2 = self.w2.to(device=x1d.device, dtype=x1d.dtype)
        g2 = self.g2.to(dtype=x1d.dtype)
        return 0.5 * (si * sj * (w2 * g2)).sum()

    # Optional helper to inspect dense G2
    def dense_G2(self) -> torch.Tensor:
        d = self.d
        G = torch.zeros(d, d, device=self.g2.device, dtype=self.g2.dtype)
        G[self.i2, self.j2] = self.g2
        G[self.j2, self.i2] = self.g2
        return G

    def forward(self, x):
        # ------------------
        # Quadratic term: 0.5 * x^T G2 x
        # ------------------
        s_i = x[:, self.i2]   # (B, M2)
        s_j = x[:, self.j2]   # (B, M2)
        quad = 0.5 * (s_i * s_j * (self.w2 * self.g2)).sum(dim=1, keepdim=True)  # (B,1)

        return quad




class PW_decoder(nn.Module):
    def __init__(self, zdim: int):
        super().__init__()
        self.zdim = int(zdim)
        self.pref = P_ref()
        self.pint = P_int(self.zdim)

    def f_single(self, x1d: torch.Tensor) -> torch.Tensor:
        # x1d: (z,) -> scalar
        return self.pref.f_single(x1d) + self.pint.f_single(x1d)


    def forward(self, x: torch.Tensor, grad_out: bool = True, hessian_out: bool = False):
        # x: (B,z)
        xp = x * 10                         # (B, z)

        fex = vmap(self.f_single)(xp)[:, None]  # (B,1) # in the unit of atm

        grad_fex = None; hess_fex = None; Pex = None

        if grad_out:
            grad_fex = vmap(grad(self.f_single))(xp)  # (B,z) 
            Pex = (grad_fex * xp).sum(dim=1, keepdim=True) - fex  # (B,1) in the unit of atm

        if hessian_out:
            hess_fex = vmap(hessian(self.f_single))(xp)  # (B,z,z)

    
        if not grad_out and not hessian_out:
            return fex*convert, None, None, None
        elif grad_out and not hessian_out:
            return fex*convert, Pex*convert, grad_fex*convert*10, None
        elif grad_out and hessian_out:
            return fex*convert, Pex*convert, grad_fex*convert*10, hess_fex*convert*100



class integrated_fe_predictor(nn.Module):
    def __init__(self, zdim):
        super().__init__()
        self.model1 = force_field_encoder(zdim)
        #self.model2 = P_ref()
        self.model3 = PW_decoder(zdim)

    def forward(self, x, grad_out = True, hessian_out = False):

        b, n, lp1 = x.shape
        l = lp1-1

        tokens = x[:, :, :-1].long()          # ① cast to int (torch.int64 / torch.long)
        tokens = tokens.contiguous().view(b * n, l)
        latents = self.model1(tokens).view(b, n, -1)
        concs = x[:,:,-1:] # in the unit of  (chain/nm^3)
        ctot = concs.sum(dim = 1) #(N,1)
        x = (concs * latents).sum(dim = 1) # shape (b, zdim)
        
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


_encoder_name = "model1"   # Name of encoder submodule on integrated_fe_predictor
_decoder_name = "model3"   # Name of decoder submodule on integrated_fe_predictor


def _infer_zdim_from_state_dict(state: Dict[str, Any], *, checkpoint_path: str) -> int:
    """
    Infer zdim from checkpoint tensors (internal helper; not called by eval_model.py).

    This implementation prioritizes unambiguous inference from PW quadratic parameter
    length when available, and correctly accounts for the encoder head architecture
    used in this repo (the head outputs (zdim-1) and the model appends a constant 1).

    Supports:
      - PW quadratic parameter length (preferred / unambiguous):
          model2.g2 / model3.g2 / model3.pint.g2 : (zdim*(zdim+1)//2,)
      - Encoder head output dim (fallback):
          model1.head.bias   : (head_out,)
          model1.head.weight : (head_out, d_model)
        where head_out == max(zdim-1, 1).
        If head_out > 1, then zdim = head_out + 1.
        If head_out == 1, zdim is ambiguous between 1 and 2 without additional tensors;
        in that case we default to zdim=1.
    """
    import math

    def _shape(key: str) -> Optional[Tuple[int, ...]]:
        v = state.get(key)
        if torch.is_tensor(v):
            return tuple(int(x) for x in v.shape)
        return None

    # ---------------------------------------------------------------------
    # Preferred: infer from quadratic parameter length (unambiguous)
    # ---------------------------------------------------------------------
    for key in ("model2.g2", "model3.g2", "model3.pint.g2"):
        s = _shape(key)
        if s is None:
            continue
        if len(s) != 1:
            raise RuntimeError(
                f"{checkpoint_path}: expected {key} to be 1D, got shape {s}"
            )

        m2 = s[0]  # should be zdim*(zdim+1)//2

        # Solve z(z+1)/2 = m2  =>  z^2 + z - 2m2 = 0
        # z = (-1 + sqrt(1 + 8m2)) / 2
        disc = 1 + 8 * m2
        r = int(math.isqrt(disc))
        if r * r == disc:
            z = (r - 1) // 2
            if z >= 1 and z * (z + 1) // 2 == m2:
                return z

        # If not a perfect triangular number, provide a helpful error
        raise RuntimeError(
            f"{checkpoint_path}: {key} has length {m2}, which is not zdim*(zdim+1)//2 "
            f"(discriminant 1+8*m2={disc} is not a perfect square)"
        )

    # ---------------------------------------------------------------------
    # Fallback: infer from encoder head output dim
    # NOTE: In this model, the head outputs (zdim-1) and a constant 1 is appended.
    # ---------------------------------------------------------------------
    head_out: Optional[int] = None
    for key in ("model1.head.bias", "model1.head.weight"):
        s = _shape(key)
        if s is None:
            continue

        if key.endswith(".bias"):
            if len(s) != 1:
                raise RuntimeError(
                    f"{checkpoint_path}: expected {key} to be 1D, got shape {s}"
                )
            head_out = s[0]
            break
        else:
            if len(s) != 2:
                raise RuntimeError(
                    f"{checkpoint_path}: expected {key} to be 2D, got shape {s}"
                )
            head_out = s[0]
            break

    if head_out is not None:
        # head_out == max(zdim-1, 1)
        if head_out > 1:
            return head_out + 1

        # head_out == 1 is ambiguous: could be zdim==1 (special-cased) or zdim==2.
        # Since we already checked for quadratic parameters above (which would resolve it),
        # default to zdim==1 in this ambiguous case.
        return 1

    raise RuntimeError(
        f"{checkpoint_path}: could not infer zdim. Missing keys: "
        "model2.g2 / model3.g2 / model3.pint.g2 / model1.head.bias / model1.head.weight"
    )


def _discover_and_load_models(
    model_path: "os.PathLike[str] | str",
    device: "str | torch.device",
) -> tuple[int, list[torch.nn.Module]]:
    """
    Discover ensemble members under `model_path`, infer zdim from subdirectory name
    prefixes (zd{N}_...), load each member exactly once onto `device`, and perform
    a per-model tensor-shape zdim consistency check after loading.

    Expected layout inside model_path:
      model_path/
        <member_dir_1>/
          best_val_param_int.pth
          best_val_param_nonint.pth
        <member_dir_2>/
          ...
    """
    import os
    import re
    from pathlib import Path

    dev = torch.device(device)
    mp = Path(os.fspath(model_path))

    if not mp.is_dir():
        raise FileNotFoundError(f"model_path is not a directory: {mp}")

    # ---- Discover ensemble member directories (module-defined layout) ----
    member_dirs: list[Path] = []
    for p in mp.iterdir():
        if not p.is_dir():
            continue
        int_p = p / "best_val_param_int.pth"
        nonint_p = p / "best_val_param_nonint.pth"
        if int_p.is_file() and nonint_p.is_file():
            member_dirs.append(p)

    member_dirs.sort(key=lambda x: x.name)

    if len(member_dirs) == 0:
        raise FileNotFoundError(
            f"No ensemble member subdirectories found under {mp} "
            f"(expected each to contain best_val_param_int.pth and best_val_param_nonint.pth)."
        )

    # ---- Infer zdim from subdir name prefix (must be consistent across members) ----
    zdim: int | None = None
    zpat = re.compile(r"^zd(\d+)_")
    for d in member_dirs:
        m = zpat.match(d.name)
        if m is None:
            raise RuntimeError(
                f"Cannot infer zdim: ensemble member directory does not start with 'zd{{N}}_': {d.name}"
            )
        this_z = int(m.group(1))
        if zdim is None:
            zdim = this_z
        elif this_z != zdim:
            raise RuntimeError(
                f"Inconsistent zdim inferred from directory names: "
                f"expected {zdim}, found {this_z} in {d.name}"
            )
    assert zdim is not None

    # ---- Load each ensemble member exactly once ----
    models: list[torch.nn.Module] = []

    for d in member_dirs:
        int_path = d / "best_val_param_int.pth"
        nonint_path = d / "best_val_param_nonint.pth"

        # Instantiate model
        model = integrated_fe_predictor(zdim).to(dev)

        # Load non-interacting parameters into pref
        try:
            sd_nonint = torch.load(nonint_path, weights_only=True, map_location=dev)
        except TypeError:
            sd_nonint = torch.load(nonint_path, map_location=dev)
        except Exception as exc:
            raise RuntimeError(f"Failed to load {nonint_path}: {exc}") from exc

        if not isinstance(sd_nonint, dict):
            raise RuntimeError(f"{nonint_path}: expected a state dict (dict), got {type(sd_nonint)}")

        try:
            model.model3.pref.load_state_dict(sd_nonint, strict=True)
        except Exception as exc:
            raise RuntimeError(f"Failed to load pref state from {nonint_path}: {exc}") from exc

        # Load interacting parameters; split encoder vs pint
        try:
            sd_int = torch.load(int_path, weights_only=True, map_location=dev)
        except TypeError:
            sd_int = torch.load(int_path, map_location=dev)
        except Exception as exc:
            raise RuntimeError(f"Failed to load {int_path}: {exc}") from exc

        if not isinstance(sd_int, dict):
            raise RuntimeError(f"{int_path}: expected a state dict (dict), got {type(sd_int)}")

        # Per-model zdim consistency check using checkpoint tensors
        try:
            z_ckpt = int(_infer_zdim_from_state_dict(sd_int, checkpoint_path=str(int_path)))
        except Exception as exc:
            raise RuntimeError(f"Failed to infer zdim from {int_path}: {exc}") from exc

        if z_ckpt != zdim:
            raise RuntimeError(
                f"{int_path}: inferred zdim={z_ckpt} from tensors, but directory prefix implies zdim={zdim}"
            )

        # Split keys for loading
        sd_enc: dict[str, torch.Tensor] = {}
        sd_pint: dict[str, torch.Tensor] = {}

        for k, v in sd_int.items():
            if not torch.is_tensor(v):
                continue

            if k.startswith("model1."):
                sd_enc[k.replace("model1.", "", 1)] = v
                continue

            # Historical training/saving variants: pint may be saved under model2.*
            if k.startswith("model2."):
                sd_pint[k.replace("model2.", "", 1)] = v
                continue

            # Alternate variant: pint saved under model3.pint.*
            if k.startswith("model3.pint."):
                sd_pint[k.replace("model3.pint.", "", 1)] = v
                continue

        if len(sd_enc) == 0:
            raise RuntimeError(f"{int_path}: no encoder parameters found (expected keys starting with 'model1.').")
        if len(sd_pint) == 0:
            raise RuntimeError(
                f"{int_path}: no pint parameters found (expected keys starting with 'model2.' or 'model3.pint.')."
            )

        try:
            model.model1.load_state_dict(sd_enc, strict=True)
        except Exception as exc:
            raise RuntimeError(f"Failed to load encoder state from {int_path}: {exc}") from exc

        try:
            model.model3.pint.load_state_dict(sd_pint, strict=True)
        except Exception as exc:
            raise RuntimeError(f"Failed to load pint state from {int_path}: {exc}") from exc

        model.eval()
        for p in model.parameters():
            p.requires_grad_(False)

        models.append(model)

    return zdim, models
