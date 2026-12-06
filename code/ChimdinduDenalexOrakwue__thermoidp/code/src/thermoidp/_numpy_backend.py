"""Optional NumPy-accelerated backend for ThermoIDP.

Provides exact machine-precision vectorized evaluation for large DMS libraries
(millions of variants in seconds on CPU). Loaded lazily only when NumPy is
available; ThermoIDP requires zero third-party dependencies at runtime.
"""

from __future__ import annotations

import math
from typing import Dict, List, Sequence, Tuple

import numpy as np

from .scales import (
    AA20,
    G_MEM_ANIONIC_KCAL,
    RT_KCAL,
    TUP_ABS_Q,
    TUP_DG_BA,
    TUP_DG_BETA,
    TUP_DG_HELIX_ABS,
    TUP_KD_KCAL,
    TUP_Q,
    TUP_WW_IF,
    TUP_WW_OCT,
    TUP_WW_SC,
    U_STACK_KCAL,
)

ARR_WW_OCT = np.array(TUP_WW_OCT, dtype=np.float64)
ARR_WW_SC = np.array(TUP_WW_SC, dtype=np.float64)
ARR_WW_IF = np.array(TUP_WW_IF, dtype=np.float64)
ARR_KD_KCAL = np.array(TUP_KD_KCAL, dtype=np.float64)
ARR_Q = np.array(TUP_Q, dtype=np.float64)
ARR_ABS_Q = np.array(TUP_ABS_Q, dtype=np.float64)
ARR_DG_BETA = np.array(TUP_DG_BETA, dtype=np.float64)
ARR_DG_BA = np.array(TUP_DG_BA, dtype=np.float64)
ARR_DG_HELIX_ABS = np.array(TUP_DG_HELIX_ABS, dtype=np.float64)


def _softplus_np(x: np.ndarray) -> np.ndarray:
    return np.where(x > 30.0, x, np.log1p(np.exp(np.clip(x, -50.0, 30.0))))


def _exp_sweep_1d_np(v: np.ndarray, a: float) -> Tuple[np.ndarray, np.ndarray]:
    L = len(v)
    f = np.empty(L, dtype=np.float64)
    b = np.empty(L, dtype=np.float64)
    val = 0.0
    for i in range(L):
        val = float(v[i]) + a * val
        f[i] = val
    val = 0.0
    for i in range(L - 1, -1, -1):
        val = float(v[i]) + a * val
        b[i] = val
    return f, b


class NumpyEngine:
    """Vectorized NumPy implementation matching the audited ProteinGym engine."""

    def __init__(
        self,
        k_b: int = 13,
        k_a: int = 11,
        hb_offset: float = RT_KCAL,
        l_s: float = 15.0,
        stack_mult: float = 1.5,
        beta_mode: str = "sqrt_k",
    ) -> None:
        self.k_b = k_b
        self.k_a = k_a
        self.hb_offset = hb_offset
        self.l_s = l_s
        self.stack_mult = stack_mult
        self.beta_mode = beta_mode

        self.g_dry_b = ARR_KD_KCAL + ARR_DG_BA + stack_mult * U_STACK_KCAL * (ARR_Q ** 2)
        self.g_int_b = (ARR_WW_OCT - hb_offset) + ARR_DG_BETA + stack_mult * U_STACK_KCAL * (ARR_Q ** 2)
        self.g_mix_b = 0.5 * (ARR_KD_KCAL + ARR_WW_SC) + ARR_DG_BETA + stack_mult * U_STACK_KCAL * (ARR_Q ** 2)
        self.g_hel_a = ARR_WW_IF + ARR_DG_HELIX_ABS

    def prepare_wt_state(self, wt_idx_seq: Sequence[int]) -> Dict[str, object]:
        wt_idx = np.asarray(wt_idx_seq, dtype=np.int32)
        L = len(wt_idx)
        k_b = min(self.k_b, L)
        k_a = min(self.k_a, L)

        idx_arange = np.arange(L)
        lo_b = np.maximum(0, idx_arange - k_b + 1)
        hi_b = np.minimum(L - k_b, idx_arange)
        cnt_b = (hi_b - lo_b + 1).astype(np.float64)
        inv_cnt_kb = 1.0 / (cnt_b * k_b)

        lo_a = np.maximum(0, idx_arange - k_a + 1)
        hi_a = np.minimum(L - k_a, idx_arange)
        cnt_a = (hi_a - lo_a + 1).astype(np.float64)
        inv_cnt_ka = 1.0 / (cnt_a * k_a)

        angles = idx_arange.astype(np.float64) * (100.0 * math.pi / 180.0)
        cos_a = np.cos(angles)
        sin_a = np.sin(angles)

        if self.beta_mode == "k":
            b_b, b_a = float(k_b) / RT_KCAL, float(k_a) / RT_KCAL
        elif self.beta_mode == "1":
            b_b, b_a = 1.0 / RT_KCAL, 1.0 / RT_KCAL
        else:
            b_b, b_a = math.sqrt(k_b) / RT_KCAL, math.sqrt(k_a) / RT_KCAL

        a_exp = math.exp(-1.0 / self.l_s)
        a_pow = a_exp ** np.arange(L, dtype=np.float64)

        q = ARR_Q[wt_idx]
        aq = ARR_ABS_Q[wt_idx]
        cs_q = np.concatenate(([0.0], np.cumsum(q)))
        cs_aq = np.concatenate(([0.0], np.cumsum(aq)))

        qf, qb = _exp_sweep_1d_np(q, a_exp)
        Q_scr = qf + qb - q

        wqb = cs_q[k_b:] - cs_q[:-k_b]
        waqb = cs_aq[k_b:] - cs_aq[:-k_b]
        q_pen_b = 0.5 * U_STACK_KCAL * (wqb ** 2) + 0.5 * U_STACK_KCAL * waqb

        def _wt_beta(g_arr: np.ndarray):
            vals = g_arr[wt_idx]
            cs = np.concatenate(([0.0], np.cumsum(vals)))
            w_raw = cs[k_b:] - cs[:-k_b]
            w = w_raw + q_pen_b
            csw = np.concatenate(([0.0], np.cumsum(w)))
            g_res = (csw[hi_b + 1] - csw[lo_b]) * inv_cnt_kb
            sp = _softplus_np(-b_b * g_res)
            phi = float(np.sum(sp) / b_b)
            return g_res, sp, phi

        gd, sp_d, phi_dry = _wt_beta(self.g_dry_b)
        gi, sp_i, phi_int = _wt_beta(self.g_int_b)
        gm, sp_m, phi_mix = _wt_beta(self.g_mix_b)

        cs_h = np.concatenate(([0.0], np.cumsum(self.g_hel_a[wt_idx])))
        hv = -ARR_WW_SC[wt_idx]
        cs_hx = np.concatenate(([0.0], np.cumsum(hv * cos_a)))
        cs_hy = np.concatenate(([0.0], np.cumsum(hv * sin_a)))
        w_h = cs_h[k_a:] - cs_h[:-k_a]
        w_hx = cs_hx[k_a:] - cs_hx[:-k_a]
        w_hy = cs_hy[k_a:] - cs_hy[:-k_a]
        mu_H = np.sqrt(w_hx ** 2 + w_hy ** 2)
        w_qa = cs_q[k_a:] - cs_q[:-k_a]
        w_a = w_h - 0.5 * mu_H + G_MEM_ANIONIC_KCAL * w_qa
        cswa = np.concatenate(([0.0], np.cumsum(w_a)))
        ga = (cswa[hi_a + 1] - cswa[lo_a]) * inv_cnt_ka
        sp_a = _softplus_np(-b_a * ga)
        phi_amph = float(np.sum(sp_a) / b_a)

        p_core = 1.0 / (1.0 + np.exp(np.clip(b_b * np.minimum(gd, gi), -40.0, 40.0)))
        A_wt = float(np.sum(p_core * (Q_scr ** 2)))
        B_wt = float(np.sum(p_core))
        g_celec_wt = A_wt / (B_wt + 1.0) * RT_KCAL

        pQ = p_core * Q_scr
        c_f, c_b = _exp_sweep_1d_np(pQ, a_exp)
        C_vec = c_f + c_b - pQ

        a2 = a_exp * a_exp
        L2_vec, R2_vec = _exp_sweep_1d_np(p_core, a2)
        cs_p = np.concatenate(([0.0], np.cumsum(p_core)))

        wt_v = np.array([phi_dry, phi_int, phi_mix, phi_amph, -g_celec_wt], dtype=np.float64)
        return {
            "L": L,
            "k_b": k_b,
            "k_a": k_a,
            "wt_idx": wt_idx,
            "wt_v": wt_v,
            "lo_b": lo_b,
            "hi_b": hi_b,
            "inv_cnt_kb": inv_cnt_kb,
            "lo_a": lo_a,
            "hi_a": hi_a,
            "inv_cnt_ka": inv_cnt_ka,
            "cos_a": cos_a,
            "sin_a": sin_a,
            "b_b": b_b,
            "b_a": b_a,
            "inv_bb": 1.0 / b_b,
            "inv_ba": 1.0 / b_a,
            "a_exp": a_exp,
            "a_pow": a_pow,
            "wqb": wqb,
            "waqb": waqb,
            "gd": gd,
            "gi": gi,
            "gm": gm,
            "sp_d": sp_d,
            "sp_i": sp_i,
            "sp_m": sp_m,
            "w_h": w_h,
            "w_hx": w_hx,
            "w_hy": w_hy,
            "w_qa": w_qa,
            "w_a": w_a,
            "ga": ga,
            "sp_a": sp_a,
            "p_core": p_core,
            "Q_scr": Q_scr,
            "A_wt": A_wt,
            "B_wt": B_wt,
            "C_vec": C_vec,
            "L2_vec": L2_vec,
            "R2_vec": R2_vec,
            "cs_p": cs_p,
        }

    def _eval_singles(self, st: Dict[str, object], pos_arr: np.ndarray, mut_arr: np.ndarray) -> np.ndarray:
        N = len(pos_arr)
        dM = np.zeros((N, 5), dtype=np.float64)
        if N == 0:
            return dM

        L: int = st["L"]  # type: ignore[assignment]
        k_b: int = st["k_b"]  # type: ignore[assignment]
        k_a: int = st["k_a"]  # type: ignore[assignment]
        b_b: float = st["b_b"]  # type: ignore[assignment]
        b_a: float = st["b_a"]  # type: ignore[assignment]
        inv_bb: float = st["inv_bb"]  # type: ignore[assignment]
        inv_ba: float = st["inv_ba"]  # type: ignore[assignment]
        wt_idx: np.ndarray = st["wt_idx"]  # type: ignore[assignment]
        wt_aa = wt_idx[pos_arr]

        n_wb = L - k_b + 1
        n_wa = L - k_a + 1
        off_wb = np.arange(-k_b + 1, 1, dtype=np.int32)
        off_rb = np.arange(-(k_b - 1), k_b, dtype=np.int32)
        off_wa = np.arange(-k_a + 1, 1, dtype=np.int32)
        off_ra = np.arange(-(k_a - 1), k_a, dtype=np.int32)

        M_b = ((off_rb[:, None] >= off_wb[None, :]) & (off_rb[:, None] <= off_wb[None, :] + (k_b - 1))).astype(np.float64)
        M_a = ((off_ra[:, None] >= off_wa[None, :]) & (off_ra[:, None] <= off_wa[None, :] + (k_a - 1))).astype(np.float64)

        wqb: np.ndarray = st["wqb"]  # type: ignore[assignment]
        w_h: np.ndarray = st["w_h"]  # type: ignore[assignment]
        w_hx: np.ndarray = st["w_hx"]  # type: ignore[assignment]
        w_hy: np.ndarray = st["w_hy"]  # type: ignore[assignment]
        w_qa: np.ndarray = st["w_qa"]  # type: ignore[assignment]
        w_a: np.ndarray = st["w_a"]  # type: ignore[assignment]
        gd: np.ndarray = st["gd"]  # type: ignore[assignment]
        gi: np.ndarray = st["gi"]  # type: ignore[assignment]
        gm: np.ndarray = st["gm"]  # type: ignore[assignment]
        ga: np.ndarray = st["ga"]  # type: ignore[assignment]
        sp_d: np.ndarray = st["sp_d"]  # type: ignore[assignment]
        sp_i: np.ndarray = st["sp_i"]  # type: ignore[assignment]
        sp_m: np.ndarray = st["sp_m"]  # type: ignore[assignment]
        sp_a: np.ndarray = st["sp_a"]  # type: ignore[assignment]
        inv_cnt_kb: np.ndarray = st["inv_cnt_kb"]  # type: ignore[assignment]
        inv_cnt_ka: np.ndarray = st["inv_cnt_ka"]  # type: ignore[assignment]
        cos_a: np.ndarray = st["cos_a"]  # type: ignore[assignment]
        sin_a: np.ndarray = st["sin_a"]  # type: ignore[assignment]
        p_core: np.ndarray = st["p_core"]  # type: ignore[assignment]
        Q_scr: np.ndarray = st["Q_scr"]  # type: ignore[assignment]
        A_wt: float = st["A_wt"]  # type: ignore[assignment]
        B_wt: float = st["B_wt"]  # type: ignore[assignment]
        C_vec: np.ndarray = st["C_vec"]  # type: ignore[assignment]
        L2_vec: np.ndarray = st["L2_vec"]  # type: ignore[assignment]
        R2_vec: np.ndarray = st["R2_vec"]  # type: ignore[assignment]
        a_pow: np.ndarray = st["a_pow"]  # type: ignore[assignment]
        neg_g_celec_wt = float(st["wt_v"][4])  # type: ignore[index]
        dhv_tbl = -ARR_WW_SC

        chunk = 8192
        for s in range(0, N, chunk):
            e = min(N, s + chunk)
            p = pos_arr[s:e]
            wa = wt_aa[s:e]
            ma = mut_arr[s:e]

            dq = ARR_Q[ma] - ARR_Q[wa]
            daq = ARR_ABS_Q[ma] - ARR_ABS_Q[wa]
            dg_dry = self.g_dry_b[ma] - self.g_dry_b[wa]
            dg_int = self.g_int_b[ma] - self.g_int_b[wa]
            dg_mix = self.g_mix_b[ma] - self.g_mix_b[wa]
            dg_hel = self.g_hel_a[ma] - self.g_hel_a[wa]
            dhv = dhv_tbl[ma] - dhv_tbl[wa]

            wb_idx = p[:, None] + off_wb[None, :]
            wb_valid = (wb_idx >= 0) & (wb_idx < n_wb)
            wb_safe = np.clip(wb_idx, 0, n_wb - 1)

            wqb_0 = wqb[wb_safe]
            dq_b = dq[:, None]
            daq_b = daq[:, None]
            dq_pen = 0.5 * U_STACK_KCAL * (2.0 * wqb_0 * dq_b + dq_b * dq_b + daq_b)
            dw_dry = np.where(wb_valid, dg_dry[:, None] + dq_pen, 0.0)
            dw_int = np.where(wb_valid, dg_int[:, None] + dq_pen, 0.0)
            dw_mix = np.where(wb_valid, dg_mix[:, None] + dq_pen, 0.0)

            rb_idx = p[:, None] + off_rb[None, :]
            rb_valid = (rb_idx >= 0) & (rb_idx < L)
            rb_safe = np.clip(rb_idx, 0, L - 1)
            scale_rb = inv_cnt_kb[rb_safe]

            gd_new = gd[rb_safe] + np.einsum("bw,rw->br", dw_dry, M_b) * scale_rb
            gi_new = gi[rb_safe] + np.einsum("bw,rw->br", dw_int, M_b) * scale_rb
            gm_new = gm[rb_safe] + np.einsum("bw,rw->br", dw_mix, M_b) * scale_rb

            dM[s:e, 0] = np.sum(np.where(rb_valid, _softplus_np(-b_b * gd_new) - sp_d[rb_safe], 0.0), axis=1) * inv_bb
            dM[s:e, 1] = np.sum(np.where(rb_valid, _softplus_np(-b_b * gi_new) - sp_i[rb_safe], 0.0), axis=1) * inv_bb
            dM[s:e, 2] = np.sum(np.where(rb_valid, _softplus_np(-b_b * gm_new) - sp_m[rb_safe], 0.0), axis=1) * inv_bb

            wa_idx = p[:, None] + off_wa[None, :]
            wa_valid = (wa_idx >= 0) & (wa_idx < n_wa)
            wa_safe = np.clip(wa_idx, 0, n_wa - 1)

            w_hx_new = w_hx[wa_safe] + (dhv * cos_a[p])[:, None]
            w_hy_new = w_hy[wa_safe] + (dhv * sin_a[p])[:, None]
            mu_new = np.sqrt(w_hx_new * w_hx_new + w_hy_new * w_hy_new)
            w_a_new = (w_h[wa_safe] + dg_hel[:, None]) - 0.5 * mu_new + G_MEM_ANIONIC_KCAL * (w_qa[wa_safe] + dq[:, None])
            dw_a = np.where(wa_valid, w_a_new - w_a[wa_safe], 0.0)

            ra_idx = p[:, None] + off_ra[None, :]
            ra_valid = (ra_idx >= 0) & (ra_idx < L)
            ra_safe = np.clip(ra_idx, 0, L - 1)
            ga_new = ga[ra_safe] + np.einsum("bw,rw->br", dw_a, M_a) * inv_cnt_ka[ra_safe]
            dM[s:e, 3] = np.sum(np.where(ra_valid, _softplus_np(-b_a * ga_new) - sp_a[ra_safe], 0.0), axis=1) * inv_ba

            p_new = 1.0 / (1.0 + np.exp(np.clip(b_b * np.minimum(gd_new, gi_new), -40.0, 40.0)))
            dp = np.where(rb_valid, p_new - p_core[rb_safe], 0.0)
            B_mut = B_wt + np.sum(dp, axis=1)

            D_pp = L2_vec[p] + R2_vec[p] - p_core[p]
            A_base = A_wt + 2.0 * dq * C_vec[p] + (dq * dq) * D_pp
            Q_loc = Q_scr[rb_safe] + dq[:, None] * a_pow[np.abs(off_rb)][None, :]
            A_mut = A_base + np.sum(dp * (Q_loc * Q_loc), axis=1)
            dM[s:e, 4] = -(A_mut / (B_mut + 1.0)) * RT_KCAL - neg_g_celec_wt

        return dM

    def _eval_multi_one(self, st: Dict[str, object], subs: Sequence[Tuple[int, int]]) -> np.ndarray:
        L: int = st["L"]  # type: ignore[assignment]
        k_b: int = st["k_b"]  # type: ignore[assignment]
        k_a: int = st["k_a"]  # type: ignore[assignment]
        b_b: float = st["b_b"]  # type: ignore[assignment]
        b_a: float = st["b_a"]  # type: ignore[assignment]
        n_wb = L - k_b + 1
        n_wa = L - k_a + 1
        wt_idx: np.ndarray = st["wt_idx"]  # type: ignore[assignment]

        pos_list: List[int] = []
        dq_list: List[float] = []
        daq_list: List[float] = []
        dg_dry_l: List[float] = []
        dg_int_l: List[float] = []
        dg_mix_l: List[float] = []
        dg_hel_l: List[float] = []
        dhv_l: List[float] = []

        for p, ma in subs:
            wa = int(wt_idx[p])
            if ma == wa:
                continue
            pos_list.append(p)
            dq_list.append(float(ARR_Q[ma] - ARR_Q[wa]))
            daq_list.append(float(ARR_ABS_Q[ma] - ARR_ABS_Q[wa]))
            dg_dry_l.append(float(self.g_dry_b[ma] - self.g_dry_b[wa]))
            dg_int_l.append(float(self.g_int_b[ma] - self.g_int_b[wa]))
            dg_mix_l.append(float(self.g_mix_b[ma] - self.g_mix_b[wa]))
            dg_hel_l.append(float(self.g_hel_a[ma] - self.g_hel_a[wa]))
            dhv_l.append(float((-ARR_WW_SC[ma]) - (-ARR_WW_SC[wa])))

        if not pos_list:
            return np.zeros(5, dtype=np.float64)

        wb_set: Dict[int, List[float]] = {}
        for p, dq, daq, dd, di, dm in zip(pos_list, dq_list, daq_list, dg_dry_l, dg_int_l, dg_mix_l):
            w0 = max(0, p - k_b + 1)
            w1 = min(n_wb - 1, p)
            for w in range(w0, w1 + 1):
                cur = wb_set.get(w)
                if cur is None:
                    wb_set[w] = [dq, daq, dd, di, dm]
                else:
                    cur[0] += dq
                    cur[1] += daq
                    cur[2] += dd
                    cur[3] += di
                    cur[4] += dm

        wqb: np.ndarray = st["wqb"]  # type: ignore[assignment]
        rb_acc: Dict[int, List[float]] = {}
        for w, (dq, daq, dd, di, dm) in wb_set.items():
            dq_pen = 0.5 * U_STACK_KCAL * (2.0 * float(wqb[w]) * dq + dq * dq + daq)
            dwd = dd + dq_pen
            dwi = di + dq_pen
            dwm = dm + dq_pen
            for r in range(w, w + k_b):
                cur = rb_acc.get(r)
                if cur is None:
                    rb_acc[r] = [dwd, dwi, dwm]
                else:
                    cur[0] += dwd
                    cur[1] += dwi
                    cur[2] += dwm

        r_keys = np.fromiter(rb_acc.keys(), dtype=np.int32, count=len(rb_acc))
        r_vals = np.array(list(rb_acc.values()), dtype=np.float64)
        scale_rb = st["inv_cnt_kb"][r_keys]  # type: ignore[index]
        gd_new = st["gd"][r_keys] + r_vals[:, 0] * scale_rb  # type: ignore[index]
        gi_new = st["gi"][r_keys] + r_vals[:, 1] * scale_rb  # type: ignore[index]
        gm_new = st["gm"][r_keys] + r_vals[:, 2] * scale_rb  # type: ignore[index]

        dphi_dry = float(np.sum(_softplus_np(-b_b * gd_new) - st["sp_d"][r_keys]) * st["inv_bb"])  # type: ignore[index,operator]
        dphi_int = float(np.sum(_softplus_np(-b_b * gi_new) - st["sp_i"][r_keys]) * st["inv_bb"])  # type: ignore[index,operator]
        dphi_mix = float(np.sum(_softplus_np(-b_b * gm_new) - st["sp_m"][r_keys]) * st["inv_bb"])  # type: ignore[index,operator]

        cos_a: np.ndarray = st["cos_a"]  # type: ignore[assignment]
        sin_a: np.ndarray = st["sin_a"]  # type: ignore[assignment]
        wa_set: Dict[int, List[float]] = {}
        for p, dq, dh, dhv in zip(pos_list, dq_list, dg_hel_l, dhv_l):
            w0 = max(0, p - k_a + 1)
            w1 = min(n_wa - 1, p)
            dhx = dhv * float(cos_a[p])
            dhy = dhv * float(sin_a[p])
            for w in range(w0, w1 + 1):
                cur = wa_set.get(w)
                if cur is None:
                    wa_set[w] = [dq, dh, dhx, dhy]
                else:
                    cur[0] += dq
                    cur[1] += dh
                    cur[2] += dhx
                    cur[3] += dhy

        ra_acc: Dict[int, float] = {}
        w_h: np.ndarray = st["w_h"]  # type: ignore[assignment]
        w_hx: np.ndarray = st["w_hx"]  # type: ignore[assignment]
        w_hy: np.ndarray = st["w_hy"]  # type: ignore[assignment]
        w_qa: np.ndarray = st["w_qa"]  # type: ignore[assignment]
        w_a: np.ndarray = st["w_a"]  # type: ignore[assignment]
        for w, (dq, dh, dhx, dhy) in wa_set.items():
            hx = float(w_hx[w]) + dhx
            hy = float(w_hy[w]) + dhy
            dwa = ((float(w_h[w]) + dh) - 0.5 * math.sqrt(hx * hx + hy * hy) + G_MEM_ANIONIC_KCAL * (float(w_qa[w]) + dq)) - float(w_a[w])
            for r in range(w, w + k_a):
                ra_acc[r] = ra_acc.get(r, 0.0) + dwa

        ra_keys = np.fromiter(ra_acc.keys(), dtype=np.int32, count=len(ra_acc))
        ra_vals = np.fromiter(ra_acc.values(), dtype=np.float64, count=len(ra_acc))
        ga_new = st["ga"][ra_keys] + ra_vals * st["inv_cnt_ka"][ra_keys]  # type: ignore[index]
        dphi_amph = float(np.sum(_softplus_np(-b_a * ga_new) - st["sp_a"][ra_keys]) * st["inv_ba"])  # type: ignore[index,operator]

        p_core: np.ndarray = st["p_core"]  # type: ignore[assignment]
        p_new = 1.0 / (1.0 + np.exp(np.clip(b_b * np.minimum(gd_new, gi_new), -40.0, 40.0)))
        dp = p_new - p_core[r_keys]
        B_mut = float(st["B_wt"]) + float(np.sum(dp))  # type: ignore[arg-type]

        a_pow: np.ndarray = st["a_pow"]  # type: ignore[assignment]
        C_vec: np.ndarray = st["C_vec"]  # type: ignore[assignment]
        L2_vec: np.ndarray = st["L2_vec"]  # type: ignore[assignment]
        R2_vec: np.ndarray = st["R2_vec"]  # type: ignore[assignment]
        cs_p: np.ndarray = st["cs_p"]  # type: ignore[assignment]

        q_pos = []
        q_dq = []
        for p, dq in zip(pos_list, dq_list):
            if dq != 0.0:
                q_pos.append(p)
                q_dq.append(dq)

        A_base = float(st["A_wt"])  # type: ignore[arg-type]
        Q_loc = st["Q_scr"][r_keys].copy()  # type: ignore[index]
        nq = len(q_pos)
        for i in range(nq):
            pi = q_pos[i]
            dqi = q_dq[i]
            A_base += 2.0 * dqi * float(C_vec[pi])
            D_ii = float(L2_vec[pi] + R2_vec[pi] - p_core[pi])
            A_base += dqi * dqi * D_ii
            Q_loc += dqi * a_pow[np.abs(r_keys - pi)]
            for j in range(i + 1, nq):
                pj = q_pos[j]
                dqj = q_dq[j]
                lo, hi = (pi, pj) if pi < pj else (pj, pi)
                D_ij = float(a_pow[hi - lo]) * float(L2_vec[lo] + (cs_p[hi] - cs_p[lo + 1]) + R2_vec[hi])
                A_base += 2.0 * dqi * dqj * D_ij

        A_mut = A_base + float(np.sum(dp * (Q_loc * Q_loc)))
        dneg_celec = -(A_mut / (B_mut + 1.0)) * RT_KCAL - float(st["wt_v"][4])  # type: ignore[index]
        return np.array([dphi_dry, dphi_int, dphi_mix, dphi_amph, dneg_celec], dtype=np.float64)

    def _eval_multi_batched(
        self,
        st: Dict[str, object],
        multi_subs: List[List[Tuple[int, int]]],
        p_min: int,
        p_max: int,
    ) -> np.ndarray:
        N = len(multi_subs)
        dM = np.zeros((N, 5), dtype=np.float64)
        if N == 0:
            return dM

        L: int = st["L"]  # type: ignore[assignment]
        k_b: int = st["k_b"]  # type: ignore[assignment]
        k_a: int = st["k_a"]  # type: ignore[assignment]
        b_b: float = st["b_b"]  # type: ignore[assignment]
        b_a: float = st["b_a"]  # type: ignore[assignment]
        inv_bb: float = st["inv_bb"]  # type: ignore[assignment]
        inv_ba: float = st["inv_ba"]  # type: ignore[assignment]
        n_wb = L - k_b + 1
        n_wa = L - k_a + 1
        wt_idx: np.ndarray = st["wt_idx"]  # type: ignore[assignment]

        wb0 = max(0, p_min - k_b + 1)
        wb1 = min(n_wb - 1, p_max)
        n_wb_loc = wb1 - wb0 + 1
        rb0 = wb0
        rb1 = min(L - 1, wb1 + k_b - 1)
        n_rb_loc = rb1 - rb0 + 1
        r_b_abs = np.arange(rb0, rb1 + 1, dtype=np.int32)
        u_lo_b = np.maximum(st["lo_b"][rb0 : rb1 + 1], wb0) - wb0  # type: ignore[index]
        u_hi_b = np.minimum(st["hi_b"][rb0 : rb1 + 1], wb1) - wb0 + 1  # type: ignore[index]
        inv_cnt_kb_loc = st["inv_cnt_kb"][rb0 : rb1 + 1]  # type: ignore[index]

        wa0 = max(0, p_min - k_a + 1)
        wa1 = min(n_wa - 1, p_max)
        n_wa_loc = wa1 - wa0 + 1
        ra0 = wa0
        ra1 = min(L - 1, wa1 + k_a - 1)
        n_ra_loc = ra1 - ra0 + 1
        u_lo_a = np.maximum(st["lo_a"][ra0 : ra1 + 1], wa0) - wa0  # type: ignore[index]
        u_hi_a = np.minimum(st["hi_a"][ra0 : ra1 + 1], wa1) - wa0 + 1  # type: ignore[index]
        inv_cnt_ka_loc = st["inv_cnt_ka"][ra0 : ra1 + 1]  # type: ignore[index]

        wqb_loc = st["wqb"][wb0 : wb1 + 1]  # type: ignore[index]
        gd_loc = st["gd"][rb0 : rb1 + 1]  # type: ignore[index]
        gi_loc = st["gi"][rb0 : rb1 + 1]  # type: ignore[index]
        gm_loc = st["gm"][rb0 : rb1 + 1]  # type: ignore[index]
        sp_d_loc = st["sp_d"][rb0 : rb1 + 1]  # type: ignore[index]
        sp_i_loc = st["sp_i"][rb0 : rb1 + 1]  # type: ignore[index]
        sp_m_loc = st["sp_m"][rb0 : rb1 + 1]  # type: ignore[index]

        w_h_loc = st["w_h"][wa0 : wa1 + 1]  # type: ignore[index]
        w_hx_loc = st["w_hx"][wa0 : wa1 + 1]  # type: ignore[index]
        w_hy_loc = st["w_hy"][wa0 : wa1 + 1]  # type: ignore[index]
        w_qa_loc = st["w_qa"][wa0 : wa1 + 1]  # type: ignore[index]
        w_a_loc = st["w_a"][wa0 : wa1 + 1]  # type: ignore[index]
        ga_loc = st["ga"][ra0 : ra1 + 1]  # type: ignore[index]
        sp_a_loc = st["sp_a"][ra0 : ra1 + 1]  # type: ignore[index]

        p_core: np.ndarray = st["p_core"]  # type: ignore[assignment]
        p_core_loc = p_core[rb0 : rb1 + 1]
        Q_scr_loc = st["Q_scr"][rb0 : rb1 + 1]  # type: ignore[index]
        cos_a: np.ndarray = st["cos_a"]  # type: ignore[assignment]
        sin_a: np.ndarray = st["sin_a"]  # type: ignore[assignment]
        a_pow: np.ndarray = st["a_pow"]  # type: ignore[assignment]
        C_vec: np.ndarray = st["C_vec"]  # type: ignore[assignment]
        L2_vec: np.ndarray = st["L2_vec"]  # type: ignore[assignment]
        R2_vec: np.ndarray = st["R2_vec"]  # type: ignore[assignment]
        cs_p: np.ndarray = st["cs_p"]  # type: ignore[assignment]
        A_wt = float(st["A_wt"])  # type: ignore[arg-type]
        B_wt = float(st["B_wt"])  # type: ignore[arg-type]
        neg_g_celec_wt = float(st["wt_v"][4])  # type: ignore[index]
        dhv_tbl = -ARR_WW_SC

        chunk = 2048
        for s in range(0, N, chunk):
            e = min(N, s + chunk)
            B = e - s
            batch = multi_subs[s:e]
            max_m = max(len(x) for x in batch)

            rows_l: List[int] = []
            pos_l: List[int] = []
            ma_l: List[int] = []
            pos_pad = np.zeros((B, max_m), dtype=np.int32)
            dq_pad = np.zeros((B, max_m), dtype=np.float64)
            for bi, subs in enumerate(batch):
                for mi, (p, ma) in enumerate(subs):
                    wa = int(wt_idx[p])
                    if ma == wa:
                        continue
                    rows_l.append(bi)
                    pos_l.append(p)
                    ma_l.append(ma)
                    pos_pad[bi, mi] = p
                    dq_pad[bi, mi] = ARR_Q[ma] - ARR_Q[wa]

            if not rows_l:
                continue

            rows_arr = np.array(rows_l, dtype=np.int32)
            pos_arr = np.array(pos_l, dtype=np.int32)
            ma_arr = np.array(ma_l, dtype=np.int32)
            wa_arr = wt_idx[pos_arr]

            dq_v = ARR_Q[ma_arr] - ARR_Q[wa_arr]
            daq_v = ARR_ABS_Q[ma_arr] - ARR_ABS_Q[wa_arr]
            dd_v = self.g_dry_b[ma_arr] - self.g_dry_b[wa_arr]
            di_v = self.g_int_b[ma_arr] - self.g_int_b[wa_arr]
            dm_v = self.g_mix_b[ma_arr] - self.g_mix_b[wa_arr]
            dh_v = self.g_hel_a[ma_arr] - self.g_hel_a[wa_arr]
            dhv_v = dhv_tbl[ma_arr] - dhv_tbl[wa_arr]

            pos_rb = pos_arr - rb0
            buf_q = np.zeros((B, n_rb_loc + 1), dtype=np.float64)
            buf_aq = np.zeros((B, n_rb_loc + 1), dtype=np.float64)
            buf_d = np.zeros((B, n_rb_loc + 1), dtype=np.float64)
            buf_i = np.zeros((B, n_rb_loc + 1), dtype=np.float64)
            buf_m = np.zeros((B, n_rb_loc + 1), dtype=np.float64)
            np.add.at(buf_q, (rows_arr, pos_rb + 1), dq_v)
            np.add.at(buf_aq, (rows_arr, pos_rb + 1), daq_v)
            np.add.at(buf_d, (rows_arr, pos_rb + 1), dd_v)
            np.add.at(buf_i, (rows_arr, pos_rb + 1), di_v)
            np.add.at(buf_m, (rows_arr, pos_rb + 1), dm_v)

            cs_q = np.cumsum(buf_q, axis=1)
            cs_aq = np.cumsum(buf_aq, axis=1)
            cs_d = np.cumsum(buf_d, axis=1)
            cs_i = np.cumsum(buf_i, axis=1)
            cs_m = np.cumsum(buf_m, axis=1)

            dwq = cs_q[:, k_b : k_b + n_wb_loc] - cs_q[:, :n_wb_loc]
            dwaq = cs_aq[:, k_b : k_b + n_wb_loc] - cs_aq[:, :n_wb_loc]
            dq_pen = 0.5 * U_STACK_KCAL * (2.0 * wqb_loc[None, :] * dwq + dwq * dwq + dwaq)

            dw_d = (cs_d[:, k_b : k_b + n_wb_loc] - cs_d[:, :n_wb_loc]) + dq_pen
            dw_i = (cs_i[:, k_b : k_b + n_wb_loc] - cs_i[:, :n_wb_loc]) + dq_pen
            dw_m = (cs_m[:, k_b : k_b + n_wb_loc] - cs_m[:, :n_wb_loc]) + dq_pen

            csw_d = np.pad(np.cumsum(dw_d, axis=1), ((0, 0), (1, 0)))
            csw_i = np.pad(np.cumsum(dw_i, axis=1), ((0, 0), (1, 0)))
            csw_m = np.pad(np.cumsum(dw_m, axis=1), ((0, 0), (1, 0)))

            gd_new = gd_loc[None, :] + (csw_d[:, u_hi_b] - csw_d[:, u_lo_b]) * inv_cnt_kb_loc[None, :]
            gi_new = gi_loc[None, :] + (csw_i[:, u_hi_b] - csw_i[:, u_lo_b]) * inv_cnt_kb_loc[None, :]
            gm_new = gm_loc[None, :] + (csw_m[:, u_hi_b] - csw_m[:, u_lo_b]) * inv_cnt_kb_loc[None, :]

            dM[s:e, 0] = np.sum(_softplus_np(-b_b * gd_new) - sp_d_loc[None, :], axis=1) * inv_bb
            dM[s:e, 1] = np.sum(_softplus_np(-b_b * gi_new) - sp_i_loc[None, :], axis=1) * inv_bb
            dM[s:e, 2] = np.sum(_softplus_np(-b_b * gm_new) - sp_m_loc[None, :], axis=1) * inv_bb

            pos_ra = pos_arr - ra0
            buf_h = np.zeros((B, n_ra_loc + 1), dtype=np.float64)
            buf_hx = np.zeros((B, n_ra_loc + 1), dtype=np.float64)
            buf_hy = np.zeros((B, n_ra_loc + 1), dtype=np.float64)
            buf_qa = np.zeros((B, n_ra_loc + 1), dtype=np.float64)
            np.add.at(buf_h, (rows_arr, pos_ra + 1), dh_v)
            np.add.at(buf_hx, (rows_arr, pos_ra + 1), dhv_v * cos_a[pos_arr])
            np.add.at(buf_hy, (rows_arr, pos_ra + 1), dhv_v * sin_a[pos_arr])
            np.add.at(buf_qa, (rows_arr, pos_ra + 1), dq_v)

            cs_h = np.cumsum(buf_h, axis=1)
            cs_hx = np.cumsum(buf_hx, axis=1)
            cs_hy = np.cumsum(buf_hy, axis=1)
            cs_qa = np.cumsum(buf_qa, axis=1)

            hx_new = w_hx_loc[None, :] + (cs_hx[:, k_a : k_a + n_wa_loc] - cs_hx[:, :n_wa_loc])
            hy_new = w_hy_loc[None, :] + (cs_hy[:, k_a : k_a + n_wa_loc] - cs_hy[:, :n_wa_loc])
            mu_new = np.sqrt(hx_new * hx_new + hy_new * hy_new)
            w_a_new = (
                (w_h_loc[None, :] + (cs_h[:, k_a : k_a + n_wa_loc] - cs_h[:, :n_wa_loc]))
                - 0.5 * mu_new
                + G_MEM_ANIONIC_KCAL * (w_qa_loc[None, :] + (cs_qa[:, k_a : k_a + n_wa_loc] - cs_qa[:, :n_wa_loc]))
            )
            dw_a = w_a_new - w_a_loc[None, :]
            csw_a = np.pad(np.cumsum(dw_a, axis=1), ((0, 0), (1, 0)))
            ga_new = ga_loc[None, :] + (csw_a[:, u_hi_a] - csw_a[:, u_lo_a]) * inv_cnt_ka_loc[None, :]
            dM[s:e, 3] = np.sum(_softplus_np(-b_a * ga_new) - sp_a_loc[None, :], axis=1) * inv_ba

            p_new = 1.0 / (1.0 + np.exp(np.clip(b_b * np.minimum(gd_new, gi_new), -40.0, 40.0)))
            dp = p_new - p_core_loc[None, :]
            B_mut = B_wt + np.sum(dp, axis=1)

            A_base = A_wt + 2.0 * np.sum(dq_pad * C_vec[pos_pad], axis=1)
            D_diag = L2_vec[pos_pad] + R2_vec[pos_pad] - p_core[pos_pad]
            A_base = A_base + np.sum((dq_pad * dq_pad) * D_diag, axis=1)
            if max_m > 1:
                for u in range(max_m):
                    pu = pos_pad[:, u]
                    dqu = dq_pad[:, u]
                    for v in range(u + 1, max_m):
                        pv = pos_pad[:, v]
                        dqv = dq_pad[:, v]
                        prod = dqu * dqv
                        if np.any(prod != 0.0):
                            lo = np.minimum(pu, pv)
                            hi = np.maximum(pu, pv)
                            same = lo == hi
                            lo_s = np.where(same, 0, lo)
                            hi_s = np.where(same, 1, hi)
                            D_uv = np.where(
                                same,
                                L2_vec[pu] + R2_vec[pu] - p_core[pu],
                                a_pow[hi_s - lo_s] * (L2_vec[lo_s] + (cs_p[hi_s] - cs_p[lo_s + 1]) + R2_vec[hi_s]),
                            )
                            A_base = A_base + 2.0 * prod * D_uv

            Q_loc = np.broadcast_to(Q_scr_loc[None, :], (B, n_rb_loc)).copy()
            for u in range(max_m):
                dqu = dq_pad[:, u]
                if np.any(dqu != 0.0):
                    dist = np.abs(r_b_abs[None, :] - pos_pad[:, u : u + 1])
                    Q_loc += dqu[:, None] * a_pow[dist]

            A_mut = A_base + np.sum(dp * (Q_loc * Q_loc), axis=1)
            dM[s:e, 4] = -(A_mut / (B_mut + 1.0)) * RT_KCAL - neg_g_celec_wt

        return dM

    def score_deltas(
        self,
        wt_idx_seq: Sequence[int],
        mut_specs_idx: Sequence[Sequence[Tuple[int, int]]],
    ) -> Tuple[List[float], List[Tuple[float, float, float, float, float]]]:
        st = self.prepare_wt_state(wt_idx_seq)
        wt_v: np.ndarray = st["wt_v"]  # type: ignore[assignment]
        n = len(mut_specs_idx)
        dM = np.zeros((n, 5), dtype=np.float64)

        single_indices: List[int] = []
        single_pos: List[int] = []
        single_aa: List[int] = []
        multi_indices: List[int] = []
        multi_subs: List[List[Tuple[int, int]]] = []
        p_min = len(wt_idx_seq)
        p_max = -1

        for i, subs in enumerate(mut_specs_idx):
            if len(subs) == 0:
                continue
            if len(subs) == 1:
                p, ma = subs[0]
                single_indices.append(i)
                single_pos.append(p)
                single_aa.append(ma)
            else:
                subs_list = list(subs)
                multi_indices.append(i)
                multi_subs.append(subs_list)
                for p, _ in subs_list:
                    if p < p_min:
                        p_min = p
                    if p > p_max:
                        p_max = p

        if single_indices:
            dM_s = self._eval_singles(
                st,
                np.array(single_pos, dtype=np.int32),
                np.array(single_aa, dtype=np.int32),
            )
            dM[np.array(single_indices, dtype=np.int32)] = dM_s

        if multi_indices:
            if len(multi_indices) >= 16 and (p_max - p_min) <= 450:
                dM_m = self._eval_multi_batched(st, multi_subs, p_min, p_max)
                dM[np.array(multi_indices, dtype=np.int32)] = dM_m
            else:
                for idx_i, subs_idx in zip(multi_indices, multi_subs):
                    dM[idx_i] = self._eval_multi_one(st, subs_idx)

        wt_list = [float(x) for x in wt_v]
        rows = [
            (float(row[0]), float(row[1]), float(row[2]), float(row[3]), float(row[4]))
            for row in dM
        ]
        return wt_list, rows
