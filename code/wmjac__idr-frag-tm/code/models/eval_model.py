#!/usr/bin/env python3
"""
IDP Mixture Model utilities.

This module wraps an ensemble of PyTorch checkpoints that share a common latent
dimension `d` and a strict alignment policy for the latent space.
"""

from __future__ import annotations

import argparse
import glob
import importlib
import logging
import numbers
import os
import pickle
import sys
from dataclasses import dataclass
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

import numpy as np
import torch

LOGGER = logging.getLogger(__name__)

# The model modules (loaded by name with importlib) live in the same directory as this file
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))


class ModelLoadError(RuntimeError):
    """Raised when a model module or checkpoint cannot be loaded."""


class DataFormatError(ValueError):
    """Raised when user inputs have an unexpected shape or type."""


@dataclass(frozen=True)
class EvalOutputs:
    """Container for outputs of decoder.

    All quantities are in external units.
    The number of distinct mixtures (i.e., evaluation conditions) is n.
    Fields may be None depending on which outputs were requested.
    """
    fe_ex: np.ndarray                           # (NUM_MODELS, n, 1)
    grad_fe_ex: Optional[np.ndarray] = None     # (NUM_MODELS, n, d)
    P_ex: Optional[np.ndarray] = None           # (NUM_MODELS, n, 1)
    hessian_fe_ex: Optional[np.ndarray] = None  # (NUM_MODELS, n, d, d)


@dataclass(frozen=True)
class ThermoOutputs:
    """
    Container for thermodynamic outputs for a *single mixture*.

    All quantities are in external units:
      - f_ex and P_ex are scalars for the mixture
      - mu_ex is a 1D array over probe/component indices (length m for that mixture)
      - direct_corr is a 2D array over probe/component indices (shape (m, m))
    Fields may be None depending on which outputs were requested.
    """
    f_ex: np.ndarray                           # (NUM_MODELS, 1)
    P_ex: Optional[np.ndarray] = None          # (NUM_MODELS, 1)
    mu_ex: Optional[np.ndarray] = None         # (NUM_MODELS, m)
    direct_corr: Optional[np.ndarray] = None   # (NUM_MODELS, m, m)


class IDPMixtureModel:
    """
    Wrapper around an ensemble of aligned latent-space models.

    The ensemble size (NUM_MODELS) is auto-discovered from the predictor module.
    If NUM_MODELS is provided as a positive integer, it is asserted to match the
    auto-discovered value.

    Each ensemble member must share a common latent dimension `d`, inferred
    from the model checkpoints via the predictor module.

    Alignment is optional and controlled by the `require_alignment` flag.
    If enabled, alignment matrices are loaded from:

        model_path/aligned/A.npy

    If alignment is disabled, identity matrices are used instead.

    Parameters
    ----------
    module_name:
        Python module name providing the following unified API hooks:
            _encoder_name
            _decoder_name
            _discover_and_load_models(model_path, device)
    model_path:
        Path to model directory. The predictor module is responsible for discovering
        checkpoints and determining NUM_MODELS from its on-disk layout.
    NUM_MODELS:
        If None (default), use the auto-discovered ensemble size from the predictor module.
        If a positive integer is provided, it must match the auto-discovered value.
    require_alignment:
        If True (default), require and load `model_path/aligned/A.npy`.
        If False, ignore `model_path/aligned/` entirely and use identity alignment matrices.
    device:
        Optional torch device string (e.g., "cpu", "cuda", "cuda:0"). If None, choose CUDA
        when available, otherwise CPU.

    Attributes
    ----------
    models : list[torch.nn.Module]
        The instantiated ensemble models.
    A : np.ndarray
        Latent alignment matrices of shape (NUM_MODELS, d, d).
    Ainv : np.ndarray
        Inverse of A.
    AinvT : np.ndarray
        Transpose of Ainv.
    aligned : bool
        Whether alignment is active.
    """

    def __init__(
        self,
        module_name: str,
        model_path: Union[str, os.PathLike[str]],
        *,
        NUM_MODELS: int | None = None,
        require_alignment: bool = True,
        device: str | None = None
    ) -> None:
        self._script_dir = os.path.dirname(os.path.abspath(__file__))
        self._model_path = os.fspath(model_path)
        self._device = torch.device(device) if device is not None else torch.device("cuda" if torch.cuda.is_available() else "cpu")

        # Define AA index table
        self._aa_index_table = {np.str_('M'): 0, np.str_('G'): 1, np.str_('K'): 2, np.str_('T'): 3, np.str_('R'): 4, np.str_('A'): 5, np.str_('D'): 6, np.str_('E'): 7, np.str_('Y'): 8, np.str_('V'): 9, np.str_('L'): 10, np.str_('Q'): 11, np.str_('W'): 12, np.str_('F'): 13, np.str_('S'): 14, np.str_('H'): 15, np.str_('N'): 16, np.str_('P'): 17, np.str_('C'): 18, np.str_('I'): 19}

        # Import model module
        try:
            self.model_fn = importlib.import_module(module_name)
        except ImportError as exc:
            raise ModelLoadError(f"Failed to import module '{module_name}': {exc}") from exc

        # Discover and load the models
        zdim, models = self.model_fn._discover_and_load_models(self._model_path, self._device)
        if NUM_MODELS is not None and len(models) != NUM_MODELS:
            raise RuntimeError(f"Expected {NUM_MODELS} checkpoint(s), found {len(models)}")
        self.zdim = zdim
        self._models = models
        self.NUM_MODELS = len(models)

        # Strict alignment policy
        if require_alignment:
            # Alignment enabled: require aligned/ directory
            aligned_dir = os.path.join(self._model_path, "aligned")
            a_path = os.path.join(aligned_dir, "A.npy")

            if not os.path.isdir(aligned_dir):
                raise FileNotFoundError(f"Alignment required but missing directory: {aligned_dir}")
            if not os.path.isfile(a_path):
                raise FileNotFoundError(f"Alignment required but missing file: {a_path}")

            try:
                A = np.load(a_path)
            except Exception as exc:
                raise RuntimeError(f"Failed to load {a_path}: {exc}") from exc

            if A.ndim != 3 or A.shape[0] != self.NUM_MODELS:
                raise RuntimeError(f"Expected A shape (NUM_MODELS, d, d). Got {A.shape}.")
            if A.shape[1] != A.shape[2]:
                raise RuntimeError(f"A must be square in last two dims. Got {A.shape}.")
            if int(A.shape[1]) != self.zdim:
                raise RuntimeError(
                    f"A.npy d={A.shape[1]} does not match inferred d={self.zdim} from checkpoints."
                )

            self.A = A
            self.aligned = True
        else:
            # Alignment disabled: ignore aligned/ entirely
            self.A = np.stack(
                [np.eye(self.zdim, dtype=np.float64) for _ in range(self.NUM_MODELS)],
                axis=0,
            )
            self.aligned = False

        # Precompute inverse and inverse-transpose for each model
        self.Ainv = np.empty_like(self.A, dtype=np.float64)
        self.AinvT = np.empty_like(self.A, dtype=np.float64)
        for k in range(self.NUM_MODELS):
            try:
                self.Ainv[k, :, :] = np.linalg.inv(self.A[k, :, :])
                self.AinvT[k, :, :] = np.linalg.inv(self.A[k, :, :]).T
            except np.linalg.LinAlgError as exc:
                raise RuntimeError(f"A[{k}] is not invertible: {exc}") from exc

    def _coerce_sequences(self, seq: Union[str, Sequence[str], np.ndarray]) -> List[str]:
        """Normalize sequence input to a list of strings; all sequences must have the same length."""
        if isinstance(seq, str):
            seq_list = [seq]
        else:
            try:
                seq_list = [str(s) for s in list(seq)]
            except Exception as exc:
                raise DataFormatError(f"Could not interpret sequences: {exc}") from exc

        if len(seq_list) == 0:
            raise DataFormatError("No sequences provided.")

        lengths = {len(s) for s in seq_list}
        if len(lengths) != 1:
            raise DataFormatError(f"All sequences must have the same length. Got lengths: {sorted(lengths)}")

        return seq_list

    def _embed_onehot_index(self, seq: Union[str, Sequence[str], np.ndarray]) -> torch.Tensor:
        """
        Convert sequences to integer-index embedding tensor.

        Returns int64 tensor of shape (n, L), where L is sequence length.
        """
        seq_list = self._coerce_sequences(seq)
        n = len(seq_list)
        L = len(seq_list[0])

        letters = np.array(list("".join(seq_list)), dtype="<U1").reshape(n, L)

        get_idx = np.vectorize(self._aa_index_table.get)
        embed = get_idx(letters)

        if np.any(embed == None):
            bad_positions = np.argwhere(embed == None)
            i, j = bad_positions[0]
            bad_char = letters[i, j]
            raise DataFormatError(
                f"Unknown amino acid character '{bad_char}' at sequence {i}, position {j}."
            )

        embed = embed.astype(np.int64)
        return torch.tensor(embed, dtype=torch.int64, device=self._device)

    # -----------------------------
    # Public evaluation interfaces
    # -----------------------------

    def eval_aligned_latent_space_from_sequence(
        self, seq: Union[str, Sequence[str], np.ndarray]
    ) -> np.ndarray:
        """
        Map sequences into aligned latent space for each ensemble member.

        Returns array of shape (NUM_MODELS, n, d).
        """
        seq_emb = self._embed_onehot_index(seq)  # (n, L) int64
        n = seq_emb.shape[0]

        ztildes = np.zeros((self.NUM_MODELS, n, self.zdim), dtype=np.float64)

        with torch.no_grad():
            for k in range(self.NUM_MODELS):
                model = self._models[k]
                try:
                    encoder = getattr(model, self.model_fn._encoder_name)
                    z = encoder(seq_emb).detach().cpu().numpy()
                except Exception as exc:
                    raise RuntimeError(f"Model {k} failed in encoder(seq_emb): {exc}") from exc

                if z.shape[-1] != self.zdim:
                    raise RuntimeError(f"Model {k} produced zdim={z.shape[-1]}, expected {self.zdim}.")

                ztildes[k] = z @ self.A[k].T # Transform from native z-space into aligned ztilde-space

        return ztildes

    def eval_mean_aligned_latent_space_from_sequence(
        self, seq: Union[str, Sequence[str], np.ndarray]
    ) -> np.ndarray:
        """Mean over models of aligned latent space mapping; returns (n, d)."""
        return np.mean(self.eval_aligned_latent_space_from_sequence(seq), axis=0)

    def eval_ctotztildebar_from_sequence_and_concentration(self, mixtures, *, ztilde_out: bool = False) -> Union[np.ndarray, Tuple[np.ndarray, list, np.ndarray]]:
        """
        Build the canonical inputs ctotztildebar for eval_fe_from_aligned_latent_space from
        a list of mixtures (sequences + concentrations).

            For mixture j with components i=1..n_j:
                ctotztildebar[k, j, :] = sum_i c_{j,i} * ztilde_{j,i}^{(k)}
            where:
            - k indexes the model, k=0..NUM_MODELS-1
            - ztilde_{j,i}^{(k)} is the aligned latent vector for sequence i in mixture j

        mixtures : list
            A list of length n_mix. Each element describes one mixture and must provide:
              - sequences: iterable of sequences (e.g., list[str], np.ndarray of strings)
              - concentrations: iterable of numeric concentrations, same length as sequences

            Supported mixture formats:
              - tuple/list: (sequences, concentrations)
              - dict-like: {"sequences": ..., "concentrations": ...}
                           (also accepts keys "seq"/"seqs" and "conc"/"concs" as fallbacks)

            The number of components n may differ per mixture, but within a mixture
            len(sequences) must equal len(concentrations).

        Returns:
            ctotztildebar : np.ndarray
                Array of shape (NUM_MODELS, n_mix, d) in external units and canonical (aligned) basis.
                This can be fed directly to eval_fe_from_aligned_latent_space.
        """
        if mixtures is None:
            raise DataFormatError("mixtures is None; expected a list of mixture specifications.")
        if not isinstance(mixtures, (list, tuple)):
            raise DataFormatError(f"mixtures must be a list/tuple; got type {type(mixtures)}.")
        n_mix = len(mixtures)
        if n_mix == 0:
            # Return an empty array with the right leading dims.
            return np.zeros((self.NUM_MODELS, 0, self.zdim), dtype=np.float64)

        # ---------
        # Parse and validate mixtures; flatten sequences and keep offsets + concentrations
        # ---------
        flat_sequences: list = []
        conc_per_mix: list[np.ndarray] = []
        offsets: list[tuple[int, int]] = []

        cursor = 0
        for j, mix in enumerate(mixtures):
            # Extract (sequences, concentrations) from various sensible formats
            if isinstance(mix, (list, tuple)) and len(mix) == 2:
                seqs, concs = mix
            elif isinstance(mix, dict):
                if "sequences" in mix:
                    seqs = mix["sequences"]
                elif "seqs" in mix:
                    seqs = mix["seqs"]
                elif "seq" in mix:
                    seqs = mix["seq"]
                else:
                    raise DataFormatError(f"Mixture {j} dict missing sequences key.")
                if "concentrations" in mix:
                    concs = mix["concentrations"]
                elif "concs" in mix:
                    concs = mix["concs"]
                elif "conc" in mix:
                    concs = mix["conc"]
                else:
                    raise DataFormatError(f"Mixture {j} dict missing concentrations key.")
            else:
                raise DataFormatError(
                    f"Mixture {j} must be (sequences, concentrations) or a dict; got {type(mix)}."
                )

            # Normalize to 1D arrays/lists
            seqs_arr = np.array(seqs)
            concs_arr = np.array(concs, dtype=np.float64)

            if seqs_arr.ndim != 1:
                raise DataFormatError(f"Mixture {j} sequences must be 1D; got shape {seqs_arr.shape}.")
            if concs_arr.ndim != 1:
                raise DataFormatError(f"Mixture {j} concentrations must be 1D; got shape {concs_arr.shape}.")

            if len(seqs_arr) != len(concs_arr):
                raise DataFormatError(
                    f"Mixture {j} length mismatch: len(sequences)={len(seqs_arr)} "
                    f"!= len(concentrations)={len(concs_arr)}."
                )
            if len(seqs_arr) == 0:
                raise DataFormatError(f"Mixture {j} is empty (n=0). Provide at least one component.")

            # Append to flattened list
            n_j = int(len(seqs_arr))
            start = cursor
            end = cursor + n_j
            offsets.append((start, end))
            cursor = end

            flat_sequences.extend(seqs_arr.tolist())
            conc_per_mix.append(concs_arr)

        N_total = len(flat_sequences)
        K = self.NUM_MODELS
        d = self.zdim

        # ---------
        # One vectorized call to compute ztilde for all sequences (canonical aligned basis)
        # Returns: (NUM_MODELS, N_total, d)
        # ---------
        ztilde_all = self.eval_aligned_latent_space_from_sequence(np.array(flat_sequences, dtype=object))
        if not isinstance(ztilde_all, np.ndarray):
            ztilde_all = np.array(ztilde_all)
        if ztilde_all.shape != (K, N_total, d):
            raise RuntimeError(
                f"eval_aligned_latent_space_from_sequence returned shape {ztilde_all.shape}; "
                f"expected {(K, N_total, d)}."
            )

        # ---------
        # Reduce per mixture: ctotztildebar[k, j, :] = sum_i c_{j,i} * ztilde_all[k, idx_i, :]
        # ---------
        ctotztildebar = np.zeros((K, n_mix, d), dtype=np.float64)

        for j, (start, end) in enumerate(offsets):
            z_block = ztilde_all[:, start:end, :]          # (K, n_j, d)
            c_block = conc_per_mix[j].astype(np.float64)   # (n_j,)
            # Weighted sum over components axis
            ctotztildebar[:, j, :] = np.sum(z_block * c_block[None, :, None], axis=1)

        if ztilde_out:
            return ctotztildebar, offsets, ztilde_all
        else:
            return ctotztildebar

    def eval_fe_from_aligned_latent_space(self, ctotztildebar: np.ndarray, grad_out = True, hessian_out = False) -> EvalOutputs:
        """
        Evaluate excess free energy (fe), fe gradient, P_ex, and fe hessian from aligned latent inputs.

        All inputs/outputs are in *external units* and in the *canonical (aligned) basis*.

        ctotztildebar:
            shape (NUM_MODELS, n, d) or (n, d)

        Returns:
            fe_ex: (NUM_MODELS, n, 1)
            grad_fe_ex: (NUM_MODELS, n, d) in aligned ztilde-space
            P_ex: (NUM_MODELS, n, 1)
            hessian_fe_ex: (NUM_MODELS, n, d, d) in aligned ztilde-space
        """
        if hessian_out and not grad_out:
            raise RuntimeError(f"Requested hessian but not gradient, which is not allowed")

        if not isinstance(ctotztildebar, np.ndarray):
            ctotztildebar = np.array(ctotztildebar)

        if ctotztildebar.ndim not in (2, 3):
            raise DataFormatError(f"ctotztildebar must be 2D or 3D, got shape {ctotztildebar.shape}.")

        if ctotztildebar.shape[-1] != self.zdim:
            raise DataFormatError(
                f"Last dimension of ctotztildebar must be zdim={self.zdim}, got {ctotztildebar.shape[-1]}."
            )

        fexs: List[np.ndarray] = []
        if grad_out:
            Pexs: List[np.ndarray] = []
            gradfexs: List[np.ndarray] = []
        else:
            Pexs = None
            gradfexs = None
        if hessian_out:
            hessfexs: List[np.ndarray] = []
        else:
            hessfexs = None

        with torch.set_grad_enabled(grad_out):
            for k in range(self.NUM_MODELS):
                if ctotztildebar.ndim == 3:
                    if ctotztildebar.shape[0] != self.NUM_MODELS:
                        raise DataFormatError(
                            f"3D ctotztildebar must have leading dim NUM_MODELS, got {ctotztildebar.shape[0]}."
                        )
                    z_aligned_k = ctotztildebar[k, :, :]
                else:
                    z_aligned_k = ctotztildebar[:, :]

                z_native = z_aligned_k @ self.AinvT[k, :, :] # Transform into native z-space for model k
                z_native_t = torch.tensor(z_native, dtype=torch.float32, device=self._device).requires_grad_(grad_out)

                try:
                    decoder = getattr(self._models[k], self.model_fn._decoder_name)
                    fex, Pex, gradfex, hessfex = decoder(z_native_t, grad_out = grad_out, hessian_out = hessian_out)
                except Exception as exc:
                    raise RuntimeError(f"Model {k} failed in decoder(z_native): {exc}") from exc

                fex_np = fex.detach().cpu().numpy()
                fexs.append(fex_np)
                if grad_out:
                    Pex_np = Pex.detach().cpu().numpy()
                    gradfex_np = gradfex.detach().cpu().numpy()
                    gradfex_np = gradfex_np @ self.Ainv[k] # Transform into aligned ztilde space
                    Pexs.append(Pex_np)
                    gradfexs.append(gradfex_np)
                if hessian_out:
                    hessfex_np = hessfex.detach().cpu().numpy()
                    hessfex_np = np.einsum('ij,njk,kl->nil', self.AinvT[k], hessfex_np, self.Ainv[k])

                    hessfexs.append(hessfex_np)

        if not grad_out:
            return EvalOutputs(fe_ex=np.array(fexs), grad_fe_ex=None, P_ex=None, hessian_fe_ex=None)
        elif not hessian_out:
            return EvalOutputs(fe_ex=np.array(fexs), grad_fe_ex=np.array(gradfexs), P_ex=np.array(Pexs), hessian_fe_ex=None)
        else:
            return EvalOutputs(fe_ex=np.array(fexs), grad_fe_ex=np.array(gradfexs), P_ex=np.array(Pexs), hessian_fe_ex=np.array(hessfexs))

    def eval_mu_from_aligned_latent_space(self, ctotztildebar: np.ndarray, ztildeprobe: np.ndarray) -> np.ndarray:
        """
        Compute excess chemical potential
            mu_ex[k, n, m] = ztildeprobe[k, m, :] · grad_fe_ex[k, n, :]

        All inputs/outputs are in *external units* and in the *canonical (aligned) basis*.

        ctotztildebar:
            shape (NUM_MODELS, n, d) or (n, d)
        ztildeprobe : np.ndarray
            shape (NUM_MODELS, m, d) or (m, d)

        Returns:
            mu_ex: (NUM_MODELS, n, m)
        """
        K = self.NUM_MODELS
        d = self.zdim

        if not isinstance(ctotztildebar, np.ndarray):
            ctotztildebar = np.array(ctotztildebar)
        if not isinstance(ztildeprobe, np.ndarray):
            ztildeprobe = np.array(ztildeprobe)

        if ctotztildebar.ndim not in (2, 3):
            raise DataFormatError(f"ctotztildebar must be 2D or 3D, got shape {ctotztildebar.shape}.")
        if ztildeprobe.ndim not in (2, 3):
            raise DataFormatError(f"ztildeprobe must be 2D or 3D, got shape {ztildeprobe.shape}.")

        if ctotztildebar.shape[-1] != d:
            raise DataFormatError(f"Last dimension of ctotztildebar must be zdim={d}, got {ctotztildebar.shape[-1]}.")
        if ztildeprobe.shape[-1] != d:
            raise DataFormatError(f"Last dimension of ztildeprobe must be zdim={d}, got {ztildeprobe.shape[-1]}.")

        if ctotztildebar.ndim == 2:
            n = ctotztildebar.shape[0]
            ctotz_knd = np.broadcast_to(ctotztildebar[None, :, :], (K, n, d))
        else:
            if ctotztildebar.shape[0] != K:
                raise DataFormatError(f"3D ctotztildebar must have leading dim NUM_MODELS={K}, got {ctotztildebar.shape[0]}.")
            n = ctotztildebar.shape[1]
            ctotz_knd = ctotztildebar

        if ztildeprobe.ndim == 2:
            m = ztildeprobe.shape[0]
            zprobe_kmd = np.broadcast_to(ztildeprobe[None, :, :], (K, m, d))
        else:
            if ztildeprobe.shape[0] != K:
                raise DataFormatError(f"3D ztildeprobe must have leading dim NUM_MODELS={K}, got {ztildeprobe.shape[0]}.")
            m = ztildeprobe.shape[1]
            zprobe_kmd = ztildeprobe

        results = self.eval_fe_from_aligned_latent_space(ctotz_knd, grad_out=True, hessian_out=False)
        if results.grad_fe_ex is None:
            raise RuntimeError("eval_fe_from_aligned_latent_space returned grad_fe_ex=None despite grad_out=True")

        grad_knd = results.grad_fe_ex  # expected shape (K, n, d)
        if grad_knd.shape != (K, n, d):
            raise RuntimeError(f"grad_fe_ex has unexpected shape {grad_knd.shape}; expected {(K, n, d)}")

        # --- Pairwise dot products in canonical space: (K,n,d) · (K,m,d) -> (K,n,m) ---
        # mu_ex[k,n,m] = sum_d grad[k,n,d] * zprobe[k,m,d]
        mu_ex_knm = np.einsum("knd,kmd->knm", grad_knd, zprobe_kmd)

        return mu_ex_knm

    def eval_direct_correlation_from_aligned_latent_space(self, ctotztildebar: np.ndarray, ztildeprobe: np.ndarray) -> np.ndarray:
        """
        Compute direct correlation
            direct_corr[k, n, m, l] = ztildeprobe[k, m, :] · hessian_fe_ex[k, n, :, :] · ztildeprobe[k, l, :]

        All inputs/outputs are in *external units* and in the *canonical (aligned) basis*.

        ctotztildebar:
            shape (NUM_MODELS, n, d) or (n, d)
        ztildeprobe : np.ndarray
            shape (NUM_MODELS, m, d) or (m, d)

        Returns:
            direct_corr: (NUM_MODELS, n, m, m)
        """
        K = self.NUM_MODELS
        d = self.zdim

        if not isinstance(ctotztildebar, np.ndarray):
            ctotztildebar = np.array(ctotztildebar)
        if not isinstance(ztildeprobe, np.ndarray):
            ztildeprobe = np.array(ztildeprobe)

        if ctotztildebar.ndim not in (2, 3):
            raise DataFormatError(f"ctotztildebar must be 2D or 3D, got shape {ctotztildebar.shape}.")
        if ztildeprobe.ndim not in (2, 3):
            raise DataFormatError(f"ztildeprobe must be 2D or 3D, got shape {ztildeprobe.shape}.")

        if ctotztildebar.shape[-1] != d:
            raise DataFormatError(f"Last dimension of ctotztildebar must be zdim={d}, got {ctotztildebar.shape[-1]}.")
        if ztildeprobe.shape[-1] != d:
            raise DataFormatError(f"Last dimension of ztildeprobe must be zdim={d}, got {ztildeprobe.shape[-1]}.")

        if ctotztildebar.ndim == 2:
            n = ctotztildebar.shape[0]
            ctotz_knd = np.broadcast_to(ctotztildebar[None, :, :], (K, n, d))
        else:
            if ctotztildebar.shape[0] != K:
                raise DataFormatError(f"3D ctotztildebar must have leading dim NUM_MODELS={K}, got {ctotztildebar.shape[0]}.")
            n = ctotztildebar.shape[1]
            ctotz_knd = ctotztildebar

        if ztildeprobe.ndim == 2:
            m = ztildeprobe.shape[0]
            zprobe_kmd = np.broadcast_to(ztildeprobe[None, :, :], (K, m, d))
        else:
            if ztildeprobe.shape[0] != K:
                raise DataFormatError(f"3D ztildeprobe must have leading dim NUM_MODELS={K}, got {ztildeprobe.shape[0]}.")
            m = ztildeprobe.shape[1]
            zprobe_kmd = ztildeprobe

        results = self.eval_fe_from_aligned_latent_space(ctotz_knd, grad_out=True, hessian_out=True)
        if results.hessian_fe_ex is None:
            raise RuntimeError("eval_fe_from_aligned_latent_space returned hessian_fe_ex=None despite hessian_out=True")

        hessian_kndd = results.hessian_fe_ex  # expected shape (K, n, d, d)
        if hessian_kndd.shape != (K, n, d, d):
            raise RuntimeError(f"hessian_fe_ex has unexpected shape {hessian_kndd.shape}; expected {(K, n, d, d)}")

        # --- Contraction in canonical space: (K,m,d) · (K,n,d,d) · (K,m,d) -> (K,n,m,m) ---
        # direct_corr[k,n,m,m] = sum_d,e zprobe[k,m,d] * hessian[k,n,d,e] * zprobe[k,l,e]
        direct_corr_knml = np.einsum("kmd,knde,kle->knml", zprobe_kmd, hessian_kndd, zprobe_kmd)

        return direct_corr_knml

    def eval_thermo_from_sequence_and_concentration(self, mixtures, *, P_out: bool = True, mu_out: bool = True, direct_corr_out: bool = False, mask_zdim: int | None = None) -> List[ThermoOutputs]:
        """
        Evaluate thermo quantities for a list of mixtures specified by (sequences, concentrations).

        This method is fully in external units and uses the canonical/aligned basis internally.

        mixtures : list
            A list of length n_mix. Each element describes one mixture and must provide:
              - sequences: iterable of sequences (e.g., list[str], np.ndarray of strings)
              - concentrations: iterable of numeric concentrations, same length as sequences

            Supported mixture formats:
              - tuple/list: (sequences, concentrations)
              - dict-like: {"sequences": ..., "concentrations": ...}
                           (also accepts keys "seq"/"seqs" and "conc"/"concs" as fallbacks)

            The number of components n may differ per mixture, but within a mixture
            len(sequences) must equal len(concentrations).

        mask_zdim : int or None, optional (keyword-only)
            Optional aligned-space latent truncation.

            If set to an integer k, all thermodynamic quantities are evaluated as if the
            aligned latent space had only k dimensions. This is implemented by zeroing
            out aligned latent components with index >= k in:

              - the mixture evaluation point (ctotztildebar),
              - aligned-space gradients and Hessians returned by the decoder,
              - and probe vectors used to compute mu_ex and direct correlation functions.

            Shapes are unchanged; truncation is purely a runtime masking operation.
            If None (default), no truncation is applied.

        Returns:
            outputs : List[ThermoOutputs]
                Length n_mix. For mixture j with m_j components:
                  - f_ex:        (NUM_MODELS, 1)
                  - P_ex:        (NUM_MODELS, 1) or None
                  - mu_ex:       (NUM_MODELS, m_j) or None
                  - direct_corr: (NUM_MODELS, m_j, m_j) or None
        """
        if mixtures is None:
            raise DataFormatError("mixtures is None; expected a list of mixture specifications.")
        if not isinstance(mixtures, (list, tuple)):
            raise DataFormatError(f"mixtures must be a list/tuple; got type {type(mixtures)}.")
        if mask_zdim is not None and (int(mask_zdim) < 0 or int(mask_zdim) > self.zdim):
            raise ValueError(f"mask_zdim must be None or an integer in [0, {self.zdim}]; got mask_zdim={mask_zdim}")

        n_mix = len(mixtures)
        if n_mix == 0:
            return []

        # Determine what we need from the decoder.
        grad_out = bool(P_out or mu_out or direct_corr_out)
        hessian_out = bool(direct_corr_out)

        # Fast path: only f_ex requested (no grad, no Hessian, no probes needed)
        if not grad_out:
            ctotztildebar, offsets, _ = self.eval_ctotztildebar_from_sequence_and_concentration(mixtures, ztilde_out=True)

            # Optional aligned-space truncation pre-processing:
            if mask_zdim is not None:
                ctotztildebar[..., int(mask_zdim):] = 0.0

            results = self.eval_fe_from_aligned_latent_space(ctotztildebar, grad_out=False, hessian_out=False)

            K = self.NUM_MODELS
            outputs: List[ThermoOutputs] = []
            for j, _ in enumerate(offsets):
                outputs.append(ThermoOutputs(f_ex=results.fe_ex[:, j, :], P_ex=None, mu_ex=None, direct_corr=None))
            return outputs

        # 1) Compute ctotztildebar for all mixtures in one shot: (K, n_mix, d)
        ctotztildebar, offsets, ztilde_all = self.eval_ctotztildebar_from_sequence_and_concentration(mixtures, ztilde_out=True)

        # Optional aligned-space truncation pre-processing:
        if mask_zdim is not None:
            ctotztildebar[..., int(mask_zdim):] = 0.0

        # 2) Evaluate Psi_ex (and optionally grad/Hessian) at each mixture point
        results = self.eval_fe_from_aligned_latent_space(
            ctotztildebar, grad_out=grad_out, hessian_out=hessian_out
        )

        # Optional aligned-space truncation post-processing:
        # ensure returned aligned derivatives have zero contribution from truncated dims.
        if mask_zdim is not None:
            if results.grad_fe_ex is not None:
                results.grad_fe_ex[..., int(mask_zdim):] = 0.0
            if results.hessian_fe_ex is not None:
                results.hessian_fe_ex[..., int(mask_zdim):, :] = 0.0
                results.hessian_fe_ex[..., :, int(mask_zdim):] = 0.0

        # Sanity: results shapes (we rely on existing wrapper to enforce these)
        K = self.NUM_MODELS
        d = self.zdim
        if results.fe_ex is None:
            raise RuntimeError("eval_fe_from_aligned_latent_space returned fe_ex=None unexpectedly.")
        if results.fe_ex.shape != (K, n_mix, 1):
            raise RuntimeError(f"fe_ex has unexpected shape {results.fe_ex.shape}; expected {(K, n_mix, 1)}")

        if grad_out:
            if results.grad_fe_ex is None:
                raise RuntimeError("Requested grad_out=True but grad_fe_ex is None.")
            grad_knd = results.grad_fe_ex
            if grad_knd.shape != (K, n_mix, d):
                raise RuntimeError(f"grad_fe_ex has unexpected shape {grad_knd.shape}; expected {(K, n_mix, d)}")

        if hessian_out:
            if results.hessian_fe_ex is None:
                raise RuntimeError("Requested hessian_out=True but hessian_fe_ex is None.")
            hess_kndd = results.hessian_fe_ex
            if hess_kndd.shape != (K, n_mix, d, d):
                raise RuntimeError(f"hessian_fe_ex has unexpected shape {hess_kndd.shape}; expected {(K, n_mix, d, d)}")

        # 3) Construct ThermoOutputs per mixture, computing mu_ex/DC directly from grad/Hess if requested
        outputs: List[ThermoOutputs] = []

        for j, (start, end) in enumerate(offsets):
            zprobe_kmd = ztilde_all[:, start:end, :]  # (K, m_j, d)

            # Optional aligned-space truncation post-processing:
            # ensure probe vector does not reintroduce truncated dims.
            if mask_zdim is not None:
                zprobe_kmd[..., int(mask_zdim):] = 0.0

            f_ex_k1 = results.fe_ex[:, j, :]  # (K, 1)

            P_ex_k1 = None
            if P_out:
                if results.P_ex is None:
                    raise RuntimeError("Requested P_out=True but results.P_ex is None.")
                P_ex_k1 = results.P_ex[:, j, :]  # (K, 1)

            mu_ex_km = None
            if mu_out:
                # mu_ex[k, i] = zprobe[k, i, :] · grad[k, j, :]
                g_kd = grad_knd[:, j, :]  # (K, d)
                mu_ex_km = np.einsum("kmd,kd->km", zprobe_kmd, g_kd)  # (K, m_j)

            dc_kmm = None
            if direct_corr_out:
                # DC[k, i, l] = zprobe[k, i, :]^T · H[k, j, :, :] · zprobe[k, l, :]
                H_kdd = hess_kndd[:, j, :, :]  # (K, d, d)
                dc_kmm = np.einsum("kmd,kde,kle->kml", zprobe_kmd, H_kdd, zprobe_kmd)  # (K, m_j, m_j)

            outputs.append(
                ThermoOutputs(
                    f_ex=f_ex_k1,
                    P_ex=P_ex_k1,
                    mu_ex=mu_ex_km,
                    direct_corr=dc_kmm,
                )
            )

        return outputs


def _configure_logging(verbose: bool) -> None:
    level = logging.DEBUG if verbose else logging.INFO
    logging.basicConfig(level=level, format="%(levelname)s:%(name)s:%(message)s")


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="Test IDPMixtureModel on bundled test data.")
    parser.add_argument("--module-name", type=str, default="fe_predictor_tf_linc_meanz")
    parser.add_argument("--model-path", type=str, default=None, help="Model directory path")
    parser.add_argument("--test-sequences", type=str, default="test_seq_str.npy", help="Test sequences")
    parser.add_argument("--test-ztilde", type=str, default="aligned/test_ztilde.npy",
                        help="Test ztilde array")
    parser.add_argument("--verbose", action="store_true")
    args = parser.parse_args(argv)

    if args.model_path is None:
        bundle_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        args.model_path = os.path.join(bundle_root, "trained_models", args.module_name)

    _configure_logging(args.verbose)

    LOGGER.info("Using module: %s", args.module_name)
    LOGGER.info("Loading model from: %s (require_alignment=True)",
                os.path.abspath(args.model_path))

    # This harness performs the following checks:
    #   (1) Native z wrapper check:
    #       With require_alignment=False, eval_aligned_latent_space_from_sequence() should
    #       return native z (because A=I). We compare it against a "direct" encoder call.
    #
    #   (2) Canonical z wrapper check against externally precomputed ztilde:
    #       With require_alignment=True, eval_aligned_latent_space_from_sequence() should
    #       return canonical ztilde. We compare it against a reference array loaded from
    #       --test-ztilde (which MUST have shape (NUM_MODELS, n, d)).
    #
    #   (3) Consistency + invariance checks for Psi_ex and P_ex:
    #       Consistency:
    #         If eval_fe_from_aligned_latent_space accepts a (n,d) input, it should behave
    #         identically to passing a (NUM_MODELS,n,d) input with identical values for each k.
    #         We use the per-sample mean over k of canonical ztilde as the shared (n,d) values.
    #
    #       Invariance:
    #         Evaluate Psi_ex and P_ex using:
    #           - native inputs via the unaligned model (require_alignment=False)
    #           - canonical inputs via the aligned model  (require_alignment=True)
    #         and confirm they match model-by-model.
    #
    #   (4) Consistency + invariance checks for mu_ex and direct correlation:
    #       Consistency:
    #         - Verify that passing (n,d) vs (NUM_MODELS,n,d) for ctotztildebar yields identical
    #           results.
    #         - Verify that passing (m,d) vs (NUM_MODELS,m,d) for ztildeprobe yields identical results.
    #         - We do these checks for BOTH mu_ex and direct_correlation.
    #         - We choose shared (n,d) and (m,d) values by taking the mean over k in canonical space,
    #           and use the first 5 canonical ztildes as probe points (m=5).
    #
    #       Invariance:
    #         - Compute mu_ex and direct_correlation using:
    #             * model_native with native inputs (alignment disabled, so "aligned space" == native)
    #             * model_aligned with canonical inputs (alignment enabled, so "aligned space" ==
    #               canonical) and confirm they match model-by-model.
    #
    #   (5) Helper tests:
    #         eval_ctotztildebar_from_sequence_and_concentration
    #         eval_thermo_from_sequence_and_concentration
    #       Goals:
    #       - Hard-code 5 mixtures with varying counts m_j and concentrations summing to ctot=0.1
    #       - Ensure helper methods run across output option combinations
    #       - Add *correctness* checks for mu_ex and direct_correlation by comparing:
    #          (a) inline values returned by eval_thermo_from_sequence_and_concentration
    #          (b) reference values from eval_mu_from_aligned_latent_space /
    #              eval_direct_correlation_from_aligned_latent_space
    #              evaluated at the same (ctotztildebar, ztildeprobe) in canonical space.

    def _load_npy(path: str) -> np.ndarray:
        try:
            arr = np.load(path, allow_pickle=True)
        except Exception as exc:
            raise RuntimeError(f"Failed to load npy file '{path}': {exc}") from exc
        if not isinstance(arr, np.ndarray):
            arr = np.array(arr)
        return arr

    def _allclose_report(name: str, a: np.ndarray, b: np.ndarray, *, rtol: float = 1e-3, atol: float = 1e-5) -> bool:
        ok = np.allclose(a, b, rtol=rtol, atol=atol)
        if ok:
            LOGGER.info("[PASS] %s (rtol=%g, atol=%g)", name, rtol, atol)
            return True

        diff = a - b
        max_abs = float(np.max(np.abs(diff)))
        rms = float(np.sqrt(np.mean(diff * diff)))
        LOGGER.error("[FAIL] %s (rtol=%g, atol=%g): max|diff|=%g, RMS(diff)=%g", name, rtol, atol, max_abs, rms)
        LOGGER.error("        a.shape=%s, b.shape=%s", getattr(a, "shape", None), getattr(b, "shape", None))
        return False

    # -----------------------------
    # Instantiate models
    # -----------------------------
    # - model_native: alignment disabled => A=I, "aligned latent space" == native z
    # - model_aligned: alignment enabled => returns canonical ztilde
    try:
        model_native = IDPMixtureModel(args.module_name, args.model_path, require_alignment=False)
    except Exception as exc:
        LOGGER.error("Failed to initialize IDPMixtureModel(s): %s", exc)
        return 2
    LOGGER.info("[PASS] Loaded model(s) without alignment")
    try:
        model_aligned = IDPMixtureModel(args.module_name, args.model_path, require_alignment=True)
    except Exception as exc:
        LOGGER.error("Failed to initialize IDPMixtureModel(s): %s", exc)
        return 2
    LOGGER.info("[PASS] Loaded model(s) with alignment")

    if model_native.zdim != model_aligned.zdim:
        LOGGER.error("zdim mismatch between models: native=%d aligned=%d", model_native.zdim, model_aligned.zdim)
        return 2

    # -----------------------------
    # Load test inputs
    # -----------------------------
    seq_path = os.path.join(args.model_path, args.test_sequences)
    ztilde_path = os.path.join(args.model_path, args.test_ztilde)

    input_sequences = _load_npy(seq_path)
    LOGGER.info("Loaded test sequences from %s", os.path.abspath(seq_path))
    LOGGER.info("input_sequences: %s", input_sequences)

    ztilde_ref = _load_npy(ztilde_path)
    LOGGER.info("Loaded reference canonical ztilde from %s", os.path.abspath(ztilde_path))

    # The scalar c_tot used to form x = c_tot * z (external units).
    ctot = 0.1

    zdim = model_native.zdim
    NUM_MODELS = model_native.NUM_MODELS
    LOGGER.info("zdim=%d, NUM_MODELS=%d", zdim, NUM_MODELS)

    # -----------------------------
    # (1) Native z wrapper check
    # -----------------------------
    znative_wrapped = model_native.eval_aligned_latent_space_from_sequence(input_sequences)
    if znative_wrapped.shape != (NUM_MODELS, len(input_sequences), zdim):
        LOGGER.error("Unexpected znative_wrapped shape: %s", znative_wrapped.shape)
        return 2

    seq_emb = model_native._embed_onehot_index(input_sequences)  # (n, L) int64
    n = int(seq_emb.shape[0])
    znative_direct = np.zeros((NUM_MODELS, n, zdim), dtype=np.float64)

    with torch.no_grad():
        for k in range(NUM_MODELS):
            model_k = model_native._models[k]
            try:
                encoder = getattr(model_k, model_native.model_fn._encoder_name)
                z_k = encoder(seq_emb).detach().cpu().numpy()
            except Exception as exc:
                LOGGER.error("Model %d failed in direct encoder(seq_emb): %s", k, exc)
                return 2
            if z_k.shape != (n, zdim):
                LOGGER.error("Direct encoder output has unexpected shape for model %d: %s", k, z_k.shape)
                return 2
            znative_direct[k, :, :] = z_k

    ok_native = _allclose_report("native z: wrapper == direct encoder", znative_wrapped, znative_direct)

    # -----------------------------
    # (2) Canonical z wrapper check against external reference ztilde
    # -----------------------------
    ztilde_wrapped = model_aligned.eval_aligned_latent_space_from_sequence(input_sequences)
    if ztilde_wrapped.shape != (NUM_MODELS, n, zdim):
        LOGGER.error("Unexpected ztilde_wrapped shape: %s", ztilde_wrapped.shape)
        return 2

    # Require reference ztilde to be exactly (NUM_MODELS, n, zdim)
    if ztilde_ref.ndim != 3:
        LOGGER.error("Reference ztilde must be 3D with shape (NUM_MODELS,n,d); got ndim=%d shape=%s",
                     ztilde_ref.ndim, getattr(ztilde_ref, "shape", None))
        return 2
    if ztilde_ref.shape != (NUM_MODELS, n, zdim):
        LOGGER.error("Reference ztilde has shape %s; expected (NUM_MODELS,n,d)=(%d,%d,%d)",
                     ztilde_ref.shape, NUM_MODELS, n, zdim)
        return 2

    ok_ztilde = _allclose_report("canonical ztilde: wrapper == reference file", ztilde_wrapped, ztilde_ref)

    # -----------------------------
    # (3) Consistency + invariance checks: Psi_ex and P_ex
    # -----------------------------

    # --- (3a) Consistency checks for eval_fe_from_aligned_latent_space API ---
    # Use the mean across models in canonical space as a shared (n,d) input.
    ztilde_mean_nd = ztilde_wrapped.mean(axis=0)  # (n,d)
    ztilde_mean_knd = np.broadcast_to(ztilde_mean_nd[None, :, :], (NUM_MODELS, n, zdim))

    # Evaluate aligned model with (n,d) input and with broadcasted (k,n,d) input.
    results_mean_2d = model_aligned.eval_fe_from_aligned_latent_space(ctot * ztilde_mean_nd, grad_out=True, hessian_out=False)
    results_mean_3d = model_aligned.eval_fe_from_aligned_latent_space(ctot * ztilde_mean_knd, grad_out=True, hessian_out=False)

    # Check that outputs are identical.
    ok_cons_fe = _allclose_report("consistency (aligned): fe_ex 2D vs broadcast-3D",
                                  results_mean_2d.fe_ex, results_mean_3d.fe_ex)
    ok_cons_P  = _allclose_report("consistency (aligned): P_ex 2D vs broadcast-3D",
                                  results_mean_2d.P_ex, results_mean_3d.P_ex)
    ok_cons_g  = _allclose_report("consistency (aligned): grad_fe_ex 2D vs broadcast-3D",
                                  results_mean_2d.grad_fe_ex, results_mean_3d.grad_fe_ex)

    # Also confirm P_ex matches direct x·grad - Psi in both cases.
    P_mean_2d_direct = np.zeros_like(results_mean_2d.P_ex)
    for k in range(NUM_MODELS):
        xk = ctot * ztilde_mean_nd  # (n,d) shared
        gk = results_mean_2d.grad_fe_ex[k, :, :]  # wrapper returns (k,n,d)
        P_mean_2d_direct[k, :, 0] = np.sum(gk * xk, axis=1) - results_mean_2d.fe_ex[k, :, 0]
    ok_cons_P_direct_2d = _allclose_report("consistency (aligned): P_ex (2D input) == x·grad - Psi",
                                           results_mean_2d.P_ex, P_mean_2d_direct)

    P_mean_3d_direct = np.zeros_like(results_mean_3d.P_ex)
    for k in range(NUM_MODELS):
        xk = ctot * ztilde_mean_knd[k, :, :]  # (n,d) identical across k
        gk = results_mean_3d.grad_fe_ex[k, :, :]
        P_mean_3d_direct[k, :, 0] = np.sum(gk * xk, axis=1) - results_mean_3d.fe_ex[k, :, 0]
    ok_cons_P_direct_3d = _allclose_report("consistency (aligned): P_ex (3D input) == x·grad - Psi",
                                           results_mean_3d.P_ex, P_mean_3d_direct)

    # --- (3b) Invariance checks for Psi_ex and P_ex ---
    # Evaluate in native basis using model_native on native inputs:
    results_native = model_native.eval_fe_from_aligned_latent_space(ctot * znative_direct, grad_out=True, hessian_out=False)

    # Evaluate in canonical basis using model_aligned on canonical inputs:
    results_tilde = model_aligned.eval_fe_from_aligned_latent_space(ctot * ztilde_wrapped, grad_out=True, hessian_out=False)

    ok_Psi = _allclose_report("Psi_ex invariance: native vs canonical", results_native.fe_ex, results_tilde.fe_ex)
    ok_P   = _allclose_report("P_ex invariance: native vs canonical", results_native.P_ex, results_tilde.P_ex)

    # Optional internal consistency: P_ex computed directly from (Psi_ex, grad, x) in each basis.
    P_native_direct = np.zeros_like(results_native.P_ex)
    for k in range(NUM_MODELS):
        xk = ctot * znative_direct[k, :, :]  # (n,d) native basis
        gk = results_native.grad_fe_ex[k, :, :]
        P_native_direct[k, :, 0] = np.sum(gk * xk, axis=1) - results_native.fe_ex[k, :, 0]
    ok_P_native_direct = _allclose_report("P_ex internal check (native): wrapper == x·grad - Psi",
                                          results_native.P_ex, P_native_direct)

    P_tilde_direct = np.zeros_like(results_tilde.P_ex)
    for k in range(NUM_MODELS):
        xk = ctot * ztilde_wrapped[k, :, :]  # (n,d) canonical basis
        gk = results_tilde.grad_fe_ex[k, :, :]
        P_tilde_direct[k, :, 0] = np.sum(gk * xk, axis=1) - results_tilde.fe_ex[k, :, 0]
    ok_P_tilde_direct = _allclose_report("P_ex internal check (canonical): wrapper == x·grad - Psi",
                                         results_tilde.P_ex, P_tilde_direct)

    # Final outcome through step 3:
    all_ok = all([
        ok_native,
        ok_ztilde,
        ok_cons_fe, ok_cons_P, ok_cons_g, ok_cons_P_direct_2d, ok_cons_P_direct_3d,
        ok_Psi, ok_P, ok_P_native_direct, ok_P_tilde_direct
    ])
    if not all_ok:
        LOGGER.error("One or more test checks FAILED (up through step 3).")
        return 1

    # -----------------------------
    # (4) Consistency + invariance checks for mu_ex and direct_correlation
    # -----------------------------

    # Choose probe points: first 5 ztildes from the input sequences (canonical basis)
    m = 5
    ztildeprobe_kmd = ztilde_wrapped[:, :m, :]  # (K, m, d)

    # Shared (n,d) evaluation input: mean over models in canonical space
    ztilde_mean_nd = ztilde_wrapped.mean(axis=0)  # (n, d)
    ctotztilde_mean_nd = ctot * ztilde_mean_nd    # (n, d)
    ctotztilde_mean_knd = np.broadcast_to(ctotztilde_mean_nd[None, :, :], (NUM_MODELS, n, zdim))

    # Shared (m,d) probe input: mean over models for the first 5 probes
    ztildeprobe_mean_md = ztildeprobe_kmd.mean(axis=0)  # (m, d)
    ztildeprobe_mean_kmd = np.broadcast_to(ztildeprobe_mean_md[None, :, :], (NUM_MODELS, m, zdim))

    # --- (4a) Consistency checks (canonical/aligned model) for mu_ex ---
    mu_2d2d = model_aligned.eval_mu_from_aligned_latent_space(ctotztilde_mean_nd, ztildeprobe_mean_md)
    mu_3d2d = model_aligned.eval_mu_from_aligned_latent_space(ctotztilde_mean_knd, ztildeprobe_mean_md)
    mu_2d3d = model_aligned.eval_mu_from_aligned_latent_space(ctotztilde_mean_nd, ztildeprobe_mean_kmd)
    mu_3d3d = model_aligned.eval_mu_from_aligned_latent_space(ctotztilde_mean_knd, ztildeprobe_mean_kmd)

    ok_mu_cons_3d2d = _allclose_report("consistency (aligned) mu_ex: (n,d)+(m,d) vs (K,n,d)+(m,d)",
                                      mu_2d2d, mu_3d2d)
    ok_mu_cons_2d3d = _allclose_report("consistency (aligned) mu_ex: (n,d)+(m,d) vs (n,d)+(K,m,d)",
                                      mu_2d2d, mu_2d3d)
    ok_mu_cons_3d3d = _allclose_report("consistency (aligned) mu_ex: (n,d)+(m,d) vs (K,n,d)+(K,m,d)",
                                      mu_2d2d, mu_3d3d)

    # --- (4b) Consistency checks (canonical/aligned model) for direct_correlation ---
    dc_2d2d = model_aligned.eval_direct_correlation_from_aligned_latent_space(ctotztilde_mean_nd, ztildeprobe_mean_md)
    dc_3d2d = model_aligned.eval_direct_correlation_from_aligned_latent_space(ctotztilde_mean_knd, ztildeprobe_mean_md)
    dc_2d3d = model_aligned.eval_direct_correlation_from_aligned_latent_space(ctotztilde_mean_nd, ztildeprobe_mean_kmd)
    dc_3d3d = model_aligned.eval_direct_correlation_from_aligned_latent_space(ctotztilde_mean_knd, ztildeprobe_mean_kmd)

    ok_dc_cons_3d2d = _allclose_report("consistency (aligned) DC: (n,d)+(m,d) vs (K,n,d)+(m,d)",
                                      dc_2d2d, dc_3d2d)
    ok_dc_cons_2d3d = _allclose_report("consistency (aligned) DC: (n,d)+(m,d) vs (n,d)+(K,m,d)",
                                      dc_2d2d, dc_2d3d)
    ok_dc_cons_3d3d = _allclose_report("consistency (aligned) DC: (n,d)+(m,d) vs (K,n,d)+(K,m,d)",
                                      dc_2d2d, dc_3d3d)

    # --- (4c) Invariance checks (native vs canonical) for mu_ex and DC ---
    # Native path uses model_native and native basis vectors (since require_alignment=False => A=I)
    ctotznative_knd = ctot * znative_direct                      # (K, n, d)
    znativeprobe_kmd = znative_direct[:, :m, :]                  # (K, m, d)

    mu_native = model_native.eval_mu_from_aligned_latent_space(ctotznative_knd, znativeprobe_kmd)   # (K,n,m)
    mu_tilde  = model_aligned.eval_mu_from_aligned_latent_space(ctot * ztilde_wrapped, ztildeprobe_kmd)  # (K,n,m)

    ok_mu_inv = _allclose_report("mu_ex invariance: native vs canonical", mu_native, mu_tilde)

    dc_native = model_native.eval_direct_correlation_from_aligned_latent_space(ctotznative_knd, znativeprobe_kmd)  # (K,n,m,m)
    dc_tilde  = model_aligned.eval_direct_correlation_from_aligned_latent_space(ctot * ztilde_wrapped, ztildeprobe_kmd)  # (K,n,m,m)

    ok_dc_inv = _allclose_report("direct_correlation invariance: native vs canonical", dc_native, dc_tilde)

    # Integrate step (4) results into overall pass/fail
    all_ok = all([
        all_ok,
        ok_mu_cons_3d2d, ok_mu_cons_2d3d, ok_mu_cons_3d3d,
        ok_dc_cons_3d2d, ok_dc_cons_2d3d, ok_dc_cons_3d3d,
        ok_mu_inv, ok_dc_inv,
    ])
    if not all_ok:
        LOGGER.error("One or more test checks FAILED (including step 4).")
        return 1

    # -----------------------------
    # (5) Helper tests:
    # -----------------------------

    def _assert_close_scalar_sum(name: str, xs, target: float, *, atol: float = 1e-12) -> None:
        s = float(np.sum(np.array(xs, dtype=np.float64)))
        if abs(s - target) > atol:
            raise RuntimeError(f"{name}: sum={s} != target={target} (atol={atol})")

    def _assert_shape(name: str, arr: np.ndarray, shape: tuple) -> None:
        if arr.shape != shape:
            raise RuntimeError(f"{name}: got shape {arr.shape}, expected {shape}")

    # Hard-coded mixtures (use only sequences already loaded as input_sequences)
    ctot = 0.1
    seq_list = input_sequences.tolist()
    mixes = [
        ([seq_list[0]],                                   [0.1]),                             # m=1
        ([seq_list[1], seq_list[2]],                      [0.07, 0.03]),                      # m=2
        ([seq_list[3], seq_list[4], seq_list[5]],         [0.02, 0.05, 0.03]),                # m=3
        ([seq_list[6], seq_list[7], seq_list[8], seq_list[9]],
                                                          [0.01, 0.02, 0.03, 0.04]),          # m=4
        ([seq_list[0], seq_list[2], seq_list[4], seq_list[6], seq_list[8]],
                                                          [0.015, 0.015, 0.02, 0.02, 0.03]),  # m=5
    ]
    for j, (_seqs, concs) in enumerate(mixes):
        _assert_close_scalar_sum(f"mixture[{j}] concentrations", concs, ctot)

    m_per_mix = [len(mixes[j][0]) for j in range(len(mixes))]
    n_mix = len(mixes)

    # (5a) eval_ctotztildebar_from_sequence_and_concentration smoke + shape checks
    ctotztildebar, offsets5, ztilde_all = model_aligned.eval_ctotztildebar_from_sequence_and_concentration(
        mixes, ztilde_out=True
    )
    _assert_shape("(5a) ctotztildebar", ctotztildebar, (NUM_MODELS, n_mix, zdim))

    if len(offsets5) != n_mix:
        raise RuntimeError(f"(5a) offsets length {len(offsets5)} != n_mix {n_mix}")
    if ztilde_all.shape[0] != NUM_MODELS or ztilde_all.shape[2] != zdim:
        raise RuntimeError(f"(5a) ztilde_all has unexpected shape {ztilde_all.shape}")

    # Verify offsets are contiguous and cover all flattened probes
    last_end = 0
    for j, (s, e) in enumerate(offsets5):
        if s != last_end:
            raise RuntimeError(f"(5a) offsets not contiguous at mixture {j}: start={s}, expected {last_end}")
        if e <= s:
            raise RuntimeError(f"(5a) offsets invalid at mixture {j}: start={s}, end={e}")
        last_end = e
    if last_end != ztilde_all.shape[1]:
        raise RuntimeError(f"(5a) offsets end {last_end} != ztilde_all length {ztilde_all.shape[1]}")

    LOGGER.info("[PASS] (5a) eval_ctotztildebar_from_sequence_and_concentration returns expected shapes")

    # (5b) eval_thermo_from_sequence_and_concentration:
    #      run option combos + basic shape sanity, PLUS correctness checks for mu/DC
    option_sets = [
        dict(P_out=False, mu_out=False, direct_corr_out=False),  # f only (fast path)
        dict(P_out=True,  mu_out=False, direct_corr_out=False),  # f + P
        dict(P_out=False, mu_out=True,  direct_corr_out=False),  # f + mu
        dict(P_out=True,  mu_out=True,  direct_corr_out=False),  # f + P + mu
        dict(P_out=False, mu_out=False, direct_corr_out=True),   # f + DC
        dict(P_out=True,  mu_out=False, direct_corr_out=True),   # f + P + DC
        dict(P_out=False, mu_out=True,  direct_corr_out=True),   # f + mu + DC
        dict(P_out=True,  mu_out=True,  direct_corr_out=True),   # f + P + mu + DC
    ]

    # For correctness comparisons we want references computed via the dedicated methods:
    #   mu_ref[:, j, i] and dc_ref[:, j, i, l] for each mixture j, with probes = all component ztildes.
    # We can precompute these references *once* (since they don't depend on option flags),
    # but only if we will ever compare them.
    mu_ref_list = [None] * n_mix
    dc_ref_list = [None] * n_mix

    # Precompute references using the model methods (canonical/aligned space).
    # - ctotztildebar[:, j:j+1, :] is shape (K, 1, d)
    # - ztildeprobe_j is shape (K, m_j, d)
    for j, (s, e) in enumerate(offsets5):
        ztildeprobe_j = ztilde_all[:, s:e, :]  # (K, m_j, d)
        ctotz_j = ctotztildebar[:, j:j+1, :]   # (K, 1, d)

        # mu_ref: (K, 1, m_j) -> squeeze to (K, m_j)
        mu_ref = model_aligned.eval_mu_from_aligned_latent_space(ctotz_j, ztildeprobe_j)
        _assert_shape(f"(5b-ref) mu_ref mix={j}", mu_ref, (NUM_MODELS, 1, m_per_mix[j]))
        mu_ref_list[j] = mu_ref[:, 0, :]

        # dc_ref: (K, 1, m_j, m_j) -> squeeze to (K, m_j, m_j)
        dc_ref = model_aligned.eval_direct_correlation_from_aligned_latent_space(ctotz_j, ztildeprobe_j)
        _assert_shape(f"(5b-ref) dc_ref mix={j}", dc_ref, (NUM_MODELS, 1, m_per_mix[j], m_per_mix[j]))
        dc_ref_list[j] = dc_ref[:, 0, :, :]

    LOGGER.info("[PASS] (5b-ref) precomputed mu/DC references via dedicated methods")

    for opts in option_sets:
        outs = model_aligned.eval_thermo_from_sequence_and_concentration(mixes, **opts)
        if len(outs) != n_mix:
            raise RuntimeError(f"(5b) opts={opts}: got {len(outs)} outputs, expected {n_mix}")

        for j, out in enumerate(outs):
            # f_ex always present
            _assert_shape(f"(5b) opts={opts} mix={j} f_ex", out.f_ex, (NUM_MODELS, 1))

            if opts["P_out"]:
                if out.P_ex is None:
                    raise RuntimeError(f"(5b) opts={opts} mix={j}: P_ex is None but P_out=True")
                _assert_shape(f"(5b) opts={opts} mix={j} P_ex", out.P_ex, (NUM_MODELS, 1))
            else:
                if out.P_ex is not None:
                    raise RuntimeError(f"(5b) opts={opts} mix={j}: P_ex is not None but P_out=False")

            if opts["mu_out"]:
                if out.mu_ex is None:
                    raise RuntimeError(f"(5b) opts={opts} mix={j}: mu_ex is None but mu_out=True")
                _assert_shape(f"(5b) opts={opts} mix={j} mu_ex", out.mu_ex, (NUM_MODELS, m_per_mix[j]))
                # Correctness: inline mu == reference mu from eval_mu_from_aligned_latent_space
                ok_mu_inline = _allclose_report(
                    f"(5b) mu_ex correctness mix={j} opts={opts}",
                    out.mu_ex,
                    mu_ref_list[j],
                    atol=1.e-6 # Numerical errors appear to accumulate.
                )
                if not ok_mu_inline:
                    raise RuntimeError(f"(5b) mu_ex correctness FAILED for mix={j} opts={opts}")
            else:
                if out.mu_ex is not None:
                    raise RuntimeError(f"(5b) opts={opts} mix={j}: mu_ex is not None but mu_out=False")

            if opts["direct_corr_out"]:
                if out.direct_corr is None:
                    raise RuntimeError(f"(5b) opts={opts} mix={j}: direct_corr is None but direct_corr_out=True")
                _assert_shape(f"(5b) opts={opts} mix={j} direct_corr", out.direct_corr, (NUM_MODELS, m_per_mix[j], m_per_mix[j]))
                # Correctness: inline DC == reference DC from eval_direct_correlation_from_aligned_latent_space
                ok_dc_inline = _allclose_report(
                    f"(5b) direct_corr correctness mix={j} opts={opts}",
                    out.direct_corr,
                    dc_ref_list[j],
                )
                if not ok_dc_inline:
                    raise RuntimeError(f"(5b) direct_corr correctness FAILED for mix={j} opts={opts}")
            else:
                if out.direct_corr is not None:
                    raise RuntimeError(f"(5b) opts={opts} mix={j}: direct_corr is not None but direct_corr_out=False")

        LOGGER.info("[PASS] (5b) eval_thermo_from_sequence_and_concentration runs + correctness checks for opts=%s", opts)

    LOGGER.info("[PASS] (5) helper method tests complete")

    LOGGER.info("All test checks PASSED.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
