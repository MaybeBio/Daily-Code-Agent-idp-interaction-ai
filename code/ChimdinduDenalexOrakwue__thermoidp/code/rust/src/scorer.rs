#![forbid(unsafe_code)]
//! Exact zero-parameter ThermoIDP statistical-mechanical free-energy engine.
//!
//! Implements the exact `O(L)` wild-type precomputation + `O(m*k + m^2)` incremental
//! variant update for `ZS_Additive`, `ZS_2Macro`, and `ZS_3Macro`, guaranteeing `< 1e-12`
//! numerical parity against the audited reference Python engine across single and
//! arbitrary-order multi-mutants. Supports optional `rayon` data-parallel batch scoring.

use crate::scales::{
    aa_to_idx, calvados_abs_q_ph74, calvados_q_ph74, clean_sequence, dg_ba, dg_beta, dg_beta_cf,
    dg_helix_abs, kd_kcal, u_stack_kcal, ww_sc, AA20, G_MEM_ANIONIC_KCAL, IS_AROM, IS_PRO,
    IS_PRO_GLY, PACE_HELIX, RT_KCAL, WW_IF, WW_OCT,
};

#[cfg(feature = "parallel")]
use rayon::prelude::*;

/// Inverse-temperature scaling mode for sliding window free energies.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BetaMode {
    SqrtK,
    K,
    One,
}

impl BetaMode {
    pub fn parse(s: &str) -> Result<Self, String> {
        match s.trim().to_ascii_lowercase().as_str() {
            "sqrt_k" => Ok(Self::SqrtK),
            "k" => Ok(Self::K),
            "1" | "one" => Ok(Self::One),
            _ => Err(format!(
                "Unknown beta_mode '{s}'; expected 'sqrt_k', 'k', or '1'."
            )),
        }
    }
}

/// Thermodynamic macrostate scoring tier.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ScoringMode {
    ZsAdditive,
    Zs2Macro,
    Zs3Macro,
}

impl ScoringMode {
    pub fn parse(mode: &str) -> Result<Self, String> {
        match mode.trim().to_ascii_lowercase().as_str() {
            "zs_additive" | "additive" => Ok(Self::ZsAdditive),
            "zs_2macro" | "2macro" => Ok(Self::Zs2Macro),
            "zs_3macro" | "zs_3macro_seq" | "3macro" | "3macro_seq" => Ok(Self::Zs3Macro),
            _ => Err(format!(
                "Unknown scoring mode '{mode}'. Expected one of: zs_additive, zs_2macro, zs_3macro."
            )),
        }
    }

    pub fn as_str(&self) -> &'static str {
        match self {
            Self::ZsAdditive => "zs_additive",
            Self::Zs2Macro => "zs_2macro",
            Self::Zs3Macro => "zs_3macro",
        }
    }
}

/// Hyperparameters for the zero-parameter biophysical model (all fixed from physics).
#[derive(Debug, Clone, Copy)]
pub struct ScorerConfig {
    pub k_b: usize,
    pub k_a: usize,
    pub hb_offset: f64,
    pub l_s: f64,
    pub t_macro: f64,
    pub stack_mult: f64,
    pub beta_mode: BetaMode,
}

impl Default for ScorerConfig {
    fn default() -> Self {
        Self {
            k_b: 13,
            k_a: 11,
            hb_offset: RT_KCAL,
            l_s: 15.0,
            t_macro: RT_KCAL,
            stack_mult: 1.5,
            beta_mode: BetaMode::SqrtK,
        }
    }
}

/// Wild-type equilibrium macrostate potentials and 3-state Boltzmann weights.
#[derive(Debug, Clone, Copy)]
pub struct WtMacrostates {
    pub phi_dry_beta: f64,
    pub phi_int_beta: f64,
    pub phi_mix_beta: f64,
    pub phi_amph_alpha: f64,
    pub neg_g_core_elec: f64,
    pub p_dry_wt: f64,
    pub p_int_wt: f64,
    pub p_amph_wt: f64,
    pub p_beta_wt: f64,
}

/// Exact biophysical channel shifts and underlying local residue-scale deltas (kcal/mol).
#[derive(Debug, Clone)]
pub struct VariantScore {
    pub mutant: String,
    pub score: f64,
    pub mode: &'static str,
    pub n_mutations: usize,
    pub d_phi_dry_beta: f64,
    pub d_phi_int_beta: f64,
    pub d_phi_mix_beta: f64,
    pub d_phi_amph_alpha: f64,
    pub d_neg_core_elec: f64,
    pub d_f_3macro: f64,
    pub hydropathy_kd_kcal: f64,
    pub octanol_transfer_kcal: f64,
    pub interface_transfer_kcal: f64,
    pub beta_propensity_kcal: f64,
    pub helix_propensity_kcal: f64,
    pub proline_penalty_kcal: f64,
    pub charge_stack_kcal: f64,
    pub delta_charge: f64,
    pub delta_aromatic: i32,
    pub delta_proline_glycine: i32,
}

#[inline]
fn softplus_scalar(x: f64) -> f64 {
    if x > 30.0 {
        x
    } else if x < -50.0 {
        (-50.0_f64).exp().ln_1p()
    } else {
        x.exp().ln_1p()
    }
}

#[inline]
pub fn lse2(a: f64, b: f64, temp: f64) -> f64 {
    let mx = a.max(b);
    mx + temp * (((a - mx) / temp).exp() + ((b - mx) / temp).exp()).ln()
}

#[inline]
pub fn lse3(a: f64, b: f64, c: f64, temp: f64) -> f64 {
    let mx = a.max(b).max(c);
    mx + temp * (((a - mx) / temp).exp() + ((b - mx) / temp).exp() + ((c - mx) / temp).exp()).ln()
}

fn exp_sweep_1d(v: &[f64], a: f64) -> (Vec<f64>, Vec<f64>) {
    let n = v.len();
    let mut f = vec![0.0; n];
    let mut b = vec![0.0; n];
    let mut val = 0.0;
    for i in 0..n {
        val = v[i] + a * val;
        f[i] = val;
    }
    val = 0.0;
    for i in (0..n).rev() {
        val = v[i] + a * val;
        b[i] = val;
    }
    (f, b)
}

/// Parse a mutant specification string (`"E22G"`, `"E22G:D23N"`, `"E22G+D23N"`, `"WT"`, `""`)
/// into 0-based `Vec<(pos, aa_idx)>`.
pub fn parse_mutant_string(
    mutant: &str,
    offset: i32,
    wt_cleaned: &str,
    validate_wt: bool,
) -> Result<Vec<(usize, usize)>, String> {
    let raw = mutant.trim();
    if raw.is_empty() || raw.eq_ignore_ascii_case("WT") {
        return Ok(Vec::new());
    }
    let wt_bytes = wt_cleaned.as_bytes();
    let l = wt_bytes.len();
    let mut parsed: Vec<(usize, usize)> = Vec::new();

    for tok_raw in raw.split([':', '+']) {
        let tok = tok_raw.trim();
        if tok.is_empty() {
            continue;
        }
        let tb = tok.as_bytes();
        if tb.len() < 3 {
            return Err(format!(
                "Malformed mutation token '{tok}' in '{mutant}'; expected format like 'E22G'."
            ));
        }
        let from_aa = tb[0].to_ascii_uppercase();
        let to_aa = tb[tb.len() - 1].to_ascii_uppercase();
        let pos_str = &tok[1..tok.len() - 1];
        let pos_num: i32 = pos_str
            .parse()
            .map_err(|_| format!("Invalid residue position '{pos_str}' in mutation '{tok}'."))?;
        let to_idx = aa_to_idx(to_aa)
            .ok_or_else(|| format!("Invalid target amino acid '{}' in mutation '{tok}'.", to_aa as char))?;
        let pos_i32 = pos_num - offset;
        if pos_i32 < 0 {
            return Err(format!(
                "Mutation '{tok}' maps to negative 0-based position {pos_i32} with offset={offset}."
            ));
        }
        let pos = pos_i32 as usize;
        if pos >= l {
            return Err(format!(
                "Mutation '{tok}' (0-based pos {pos}) out of range for sequence of length {l} (offset={offset})."
            ));
        }
        if validate_wt && from_aa != wt_bytes[pos] {
            return Err(format!(
                "WT residue mismatch for '{tok}': expected '{}' at position {pos_num} (0-based index {pos}, offset={offset}), got '{}'.",
                wt_bytes[pos] as char, from_aa as char
            ));
        }
        if parsed.iter().any(|&(p, _)| p == pos) {
            return Err(format!(
                "Duplicate position {pos_num} in multi-mutant '{mutant}'."
            ));
        }
        parsed.push((pos, to_idx));
    }

    Ok(parsed)
}

/// Precomputed `O(L)` wild-type state enabling `O(m*k + m^2)` exact incremental variant scoring.
#[derive(Debug, Clone)]
pub struct WtState {
    pub cfg: ScorerConfig,
    pub wt_seq: String,
    pub wt_idx: Vec<usize>,
    pub l: usize,
    pub k_b: usize,
    pub k_a: usize,
    pub n_wb: usize,
    pub n_wa: usize,
    pub u_stack: f64,

    // Precomputed residue energy lookup tables (length 20)
    pub q_tbl: [f64; 20],
    pub aq_tbl: [f64; 20],
    pub kd_kcal_tbl: [f64; 20],
    pub dg_beta_cf_tbl: [f64; 20],
    pub g_dry_b: [f64; 20],
    pub g_int_b: [f64; 20],
    pub g_mix_b: [f64; 20],
    pub g_hel_a: [f64; 20],
    pub dhv_tbl: [f64; 20],

    // Wild-type vectors (length L or n_w)
    pub wt_v: [f64; 5],
    pub wt_lse2: f64,
    pub wt_lse3: f64,
    pub lo_b: Vec<usize>,
    pub hi_b: Vec<usize>,
    pub inv_cnt_kb: Vec<f64>,
    pub lo_a: Vec<usize>,
    pub hi_a: Vec<usize>,
    pub inv_cnt_ka: Vec<f64>,
    pub cos_a: Vec<f64>,
    pub sin_a: Vec<f64>,
    pub b_b: f64,
    pub b_a: f64,
    pub inv_bb: f64,
    pub inv_ba: f64,
    pub a_pow: Vec<f64>,
    pub wqb: Vec<f64>,
    pub gd: Vec<f64>,
    pub gi: Vec<f64>,
    pub gm: Vec<f64>,
    pub sp_d: Vec<f64>,
    pub sp_i: Vec<f64>,
    pub sp_m: Vec<f64>,
    pub w_h: Vec<f64>,
    pub w_hx: Vec<f64>,
    pub w_hy: Vec<f64>,
    pub w_qa: Vec<f64>,
    pub w_a: Vec<f64>,
    pub ga: Vec<f64>,
    pub sp_a: Vec<f64>,
    pub p_core: Vec<f64>,
    pub q_scr: Vec<f64>,
    pub a_wt: f64,
    pub b_wt: f64,
    pub c_vec: Vec<f64>,
    pub l2_vec: Vec<f64>,
    pub r2_vec: Vec<f64>,
    pub cs_p: Vec<f64>,
}

impl WtState {
    /// Construct the exact `O(L)` wild-type thermodynamic state for `wt_seq`.
    pub fn new(wt_seq: &str, cfg: ScorerConfig) -> Result<Self, String> {
        let cleaned = clean_sequence(wt_seq)?;
        let wt_idx: Vec<usize> = cleaned
            .bytes()
            .map(|b| aa_to_idx(b).ok_or_else(|| format!("Invalid amino acid '{}'.", b as char)))
            .collect::<Result<Vec<_>, _>>()?;
        let l = wt_idx.len();
        if cfg.k_b == 0 || cfg.k_a == 0 {
            return Err("Window lengths k_b and k_a must be >= 1.".to_string());
        }
        if cfg.l_s <= 0.0 || cfg.t_macro <= 0.0 {
            return Err("l_s and t_macro must be strictly positive.".to_string());
        }

        let k_b = cfg.k_b.min(l);
        let k_a = cfg.k_a.min(l);
        let n_wb = l - k_b + 1;
        let n_wa = l - k_a + 1;

        let u_stack = u_stack_kcal();
        let q_tbl = calvados_q_ph74();
        let aq_tbl = calvados_abs_q_ph74();
        let ww_sc_tbl = ww_sc();
        let kd_kcal_tbl = kd_kcal();
        let dg_beta_cf_tbl = dg_beta_cf();
        let dg_beta_tbl = dg_beta();
        let dg_ba_tbl = dg_ba();
        let dg_hel_tbl = dg_helix_abs();

        let mut g_dry_b = [0.0; 20];
        let mut g_int_b = [0.0; 20];
        let mut g_mix_b = [0.0; 20];
        let mut g_hel_a = [0.0; 20];
        let mut dhv_tbl = [0.0; 20];
        for i in 0..20 {
            let stack_q2 = cfg.stack_mult * u_stack * (q_tbl[i] * q_tbl[i]);
            g_dry_b[i] = kd_kcal_tbl[i] + dg_ba_tbl[i] + stack_q2;
            g_int_b[i] = (WW_OCT[i] - cfg.hb_offset) + dg_beta_tbl[i] + stack_q2;
            g_mix_b[i] = 0.5 * (kd_kcal_tbl[i] + ww_sc_tbl[i]) + dg_beta_tbl[i] + stack_q2;
            g_hel_a[i] = WW_IF[i] + dg_hel_tbl[i];
            dhv_tbl[i] = -ww_sc_tbl[i];
        }

        let mut lo_b = Vec::with_capacity(l);
        let mut hi_b = Vec::with_capacity(l);
        let mut inv_cnt_kb = Vec::with_capacity(l);
        let mut lo_a = Vec::with_capacity(l);
        let mut hi_a = Vec::with_capacity(l);
        let mut inv_cnt_ka = Vec::with_capacity(l);
        let mut cos_a = Vec::with_capacity(l);
        let mut sin_a = Vec::with_capacity(l);
        let deg100 = 100.0 * std::f64::consts::PI / 180.0;

        for i in 0..l {
            let lb = i.saturating_sub(k_b - 1);
            let hb = (l - k_b).min(i);
            lo_b.push(lb);
            hi_b.push(hb);
            inv_cnt_kb.push(1.0 / (((hb - lb + 1) * k_b) as f64));

            let la = i.saturating_sub(k_a - 1);
            let ha = (l - k_a).min(i);
            lo_a.push(la);
            hi_a.push(ha);
            inv_cnt_ka.push(1.0 / (((ha - la + 1) * k_a) as f64));

            let ang = (i as f64) * deg100;
            cos_a.push(ang.cos());
            sin_a.push(ang.sin());
        }

        let (b_b, b_a) = match cfg.beta_mode {
            BetaMode::K => ((k_b as f64) / RT_KCAL, (k_a as f64) / RT_KCAL),
            BetaMode::One => (1.0 / RT_KCAL, 1.0 / RT_KCAL),
            BetaMode::SqrtK => ((k_b as f64).sqrt() / RT_KCAL, (k_a as f64).sqrt() / RT_KCAL),
        };
        let inv_bb = 1.0 / b_b;
        let inv_ba = 1.0 / b_a;

        let a_exp = (-1.0 / cfg.l_s).exp();
        let mut a_pow = Vec::with_capacity(l);
        for i in 0..l {
            a_pow.push(a_exp.powi(i as i32));
        }

        let mut q = Vec::with_capacity(l);
        let mut cs_q = vec![0.0; l + 1];
        let mut cs_aq = vec![0.0; l + 1];
        let mut sq = 0.0;
        let mut saq = 0.0;
        for (i, &aa) in wt_idx.iter().enumerate() {
            let qi = q_tbl[aa];
            let aqi = aq_tbl[aa];
            q.push(qi);
            sq += qi;
            saq += aqi;
            cs_q[i + 1] = sq;
            cs_aq[i + 1] = saq;
        }

        let (qf, qb) = exp_sweep_1d(&q, a_exp);
        let mut q_scr = Vec::with_capacity(l);
        for i in 0..l {
            q_scr.push(qf[i] + qb[i] - q[i]);
        }

        let mut wqb = Vec::with_capacity(n_wb);
        let mut q_pen_b = Vec::with_capacity(n_wb);
        for w in 0..n_wb {
            let wq = cs_q[w + k_b] - cs_q[w];
            let waq = cs_aq[w + k_b] - cs_aq[w];
            wqb.push(wq);
            q_pen_b.push(0.5 * u_stack * (wq * wq) + 0.5 * u_stack * waq);
        }

        let wt_beta = |g_tbl: &[f64; 20]| -> (Vec<f64>, Vec<f64>, f64) {
            let mut cs = vec![0.0; l + 1];
            let mut acc = 0.0;
            for (i, &aa) in wt_idx.iter().enumerate() {
                acc += g_tbl[aa];
                cs[i + 1] = acc;
            }
            let mut csw = vec![0.0; n_wb + 1];
            let mut acc_w = 0.0;
            for w in 0..n_wb {
                acc_w += (cs[w + k_b] - cs[w]) + q_pen_b[w];
                csw[w + 1] = acc_w;
            }
            let mut g_res = Vec::with_capacity(l);
            let mut sp = Vec::with_capacity(l);
            let mut sum_sp = 0.0;
            for i in 0..l {
                let g = (csw[hi_b[i] + 1] - csw[lo_b[i]]) * inv_cnt_kb[i];
                let s = softplus_scalar(-b_b * g);
                g_res.push(g);
                sp.push(s);
                sum_sp += s;
            }
            (g_res, sp, sum_sp * inv_bb)
        };

        let (gd, sp_d, phi_dry) = wt_beta(&g_dry_b);
        let (gi, sp_i, phi_int) = wt_beta(&g_int_b);
        let (gm, sp_m, phi_mix) = wt_beta(&g_mix_b);

        let mut cs_h = vec![0.0; l + 1];
        let mut cs_hx = vec![0.0; l + 1];
        let mut cs_hy = vec![0.0; l + 1];
        let (mut sh, mut shx, mut shy) = (0.0, 0.0, 0.0);
        for (i, &aa) in wt_idx.iter().enumerate() {
            sh += g_hel_a[aa];
            let hv = dhv_tbl[aa];
            shx += hv * cos_a[i];
            shy += hv * sin_a[i];
            cs_h[i + 1] = sh;
            cs_hx[i + 1] = shx;
            cs_hy[i + 1] = shy;
        }

        let mut w_h = Vec::with_capacity(n_wa);
        let mut w_hx = Vec::with_capacity(n_wa);
        let mut w_hy = Vec::with_capacity(n_wa);
        let mut w_qa = Vec::with_capacity(n_wa);
        let mut w_a = Vec::with_capacity(n_wa);
        let mut cswa = vec![0.0; n_wa + 1];
        let mut acc_a = 0.0;
        for w in 0..n_wa {
            let h = cs_h[w + k_a] - cs_h[w];
            let hx = cs_hx[w + k_a] - cs_hx[w];
            let hy = cs_hy[w + k_a] - cs_hy[w];
            let qa = cs_q[w + k_a] - cs_q[w];
            let wa = h - 0.5 * hx.hypot(hy) + G_MEM_ANIONIC_KCAL * qa;
            w_h.push(h);
            w_hx.push(hx);
            w_hy.push(hy);
            w_qa.push(qa);
            w_a.push(wa);
            acc_a += wa;
            cswa[w + 1] = acc_a;
        }
        let mut ga = Vec::with_capacity(l);
        let mut sp_a = Vec::with_capacity(l);
        let mut sum_sp_a = 0.0;
        for i in 0..l {
            let g = (cswa[hi_a[i] + 1] - cswa[lo_a[i]]) * inv_cnt_ka[i];
            let s = softplus_scalar(-b_a * g);
            ga.push(g);
            sp_a.push(s);
            sum_sp_a += s;
        }
        let phi_amph = sum_sp_a * inv_ba;

        let mut p_core = Vec::with_capacity(l);
        let mut a_wt = 0.0;
        let mut b_wt = 0.0;
        let mut pq = Vec::with_capacity(l);
        let mut cs_p = vec![0.0; l + 1];
        for i in 0..l {
            let z = (b_b * gd[i].min(gi[i])).clamp(-40.0, 40.0);
            let pc = 1.0 / (1.0 + z.exp());
            p_core.push(pc);
            a_wt += pc * q_scr[i] * q_scr[i];
            b_wt += pc;
            pq.push(pc * q_scr[i]);
            cs_p[i + 1] = b_wt;
        }
        let g_celec_wt = (a_wt / (b_wt + 1.0)) * RT_KCAL;

        let (c_f, c_b) = exp_sweep_1d(&pq, a_exp);
        let mut c_vec = Vec::with_capacity(l);
        for i in 0..l {
            c_vec.push(c_f[i] + c_b[i] - pq[i]);
        }

        let a2 = a_exp * a_exp;
        let (l2_vec, r2_vec) = exp_sweep_1d(&p_core, a2);

        let wt_v = [phi_dry, phi_int, phi_mix, phi_amph, -g_celec_wt];
        let wt_lse2 = lse2(wt_v[2], wt_v[3], cfg.t_macro);
        let wt_lse3 = lse3(wt_v[0], wt_v[1], wt_v[3], cfg.t_macro);

        Ok(Self {
            cfg,
            wt_seq: cleaned,
            wt_idx,
            l,
            k_b,
            k_a,
            n_wb,
            n_wa,
            u_stack,
            q_tbl,
            aq_tbl,
            kd_kcal_tbl,
            dg_beta_cf_tbl,
            g_dry_b,
            g_int_b,
            g_mix_b,
            g_hel_a,
            dhv_tbl,
            wt_v,
            wt_lse2,
            wt_lse3,
            lo_b,
            hi_b,
            inv_cnt_kb,
            lo_a,
            hi_a,
            inv_cnt_ka,
            cos_a,
            sin_a,
            b_b,
            b_a,
            inv_bb,
            inv_ba,
            a_pow,
            wqb,
            gd,
            gi,
            gm,
            sp_d,
            sp_i,
            sp_m,
            w_h,
            w_hx,
            w_hy,
            w_qa,
            w_a,
            ga,
            sp_a,
            p_core,
            q_scr,
            a_wt,
            b_wt,
            c_vec,
            l2_vec,
            r2_vec,
            cs_p,
        })
    }

    /// Wild-type macrostate potentials and equilibrium Boltzmann probabilities.
    pub fn wt_macrostates(&self) -> WtMacrostates {
        let t = self.cfg.t_macro;
        let w = [self.wt_v[0], self.wt_v[1], self.wt_v[3]];
        let mx = w[0].max(w[1]).max(w[2]);
        let e0 = ((w[0] - mx) / t).exp();
        let e1 = ((w[1] - mx) / t).exp();
        let e2 = ((w[2] - mx) / t).exp();
        let z = e0 + e1 + e2;
        let p_dry = e0 / z;
        let p_int = e1 / z;
        let p_amph = e2 / z;
        WtMacrostates {
            phi_dry_beta: self.wt_v[0],
            phi_int_beta: self.wt_v[1],
            phi_mix_beta: self.wt_v[2],
            phi_amph_alpha: self.wt_v[3],
            neg_g_core_elec: self.wt_v[4],
            p_dry_wt: p_dry,
            p_int_wt: p_int,
            p_amph_wt: p_amph,
            p_beta_wt: p_dry + p_int,
        }
    }

    /// Zero-allocation exact `O(k_b + k_a)` single-mutant delta evaluation
    /// returning `(dPhi_dry, dPhi_int, dPhi_mix, dPhi_amph, dNeg_core_elec)`.
    #[inline]
    pub fn eval_single_delta(&self, p: usize, ma: usize) -> [f64; 5] {
        let wa = self.wt_idx[p];
        if ma == wa {
            return [0.0; 5];
        }

        let k_b = self.k_b;
        let k_a = self.k_a;
        let dq = self.q_tbl[ma] - self.q_tbl[wa];
        let daq = self.aq_tbl[ma] - self.aq_tbl[wa];
        let dg_dry = self.g_dry_b[ma] - self.g_dry_b[wa];
        let dg_int = self.g_int_b[ma] - self.g_int_b[wa];
        let dg_mix = self.g_mix_b[ma] - self.g_mix_b[wa];
        let dg_hel = self.g_hel_a[ma] - self.g_hel_a[wa];
        let dhv = self.dhv_tbl[ma] - self.dhv_tbl[wa];

        // Beta channels: stack-allocated when k_b <= 31 (default k_b = 13)
        let wb0 = p.saturating_sub(k_b - 1);
        let wb1 = p.min(self.n_wb - 1);
        let n_wb_loc = wb1 - wb0 + 1;

        let mut stack_d = [0.0_f64; 32];
        let mut stack_i = [0.0_f64; 32];
        let mut stack_m = [0.0_f64; 32];
        let mut heap_d;
        let mut heap_i;
        let mut heap_m;

        let (csw_d, csw_i, csw_m): (&mut [f64], &mut [f64], &mut [f64]) = if n_wb_loc < 32 {
            (
                &mut stack_d[..=n_wb_loc],
                &mut stack_i[..=n_wb_loc],
                &mut stack_m[..=n_wb_loc],
            )
        } else {
            heap_d = vec![0.0; n_wb_loc + 1];
            heap_i = vec![0.0; n_wb_loc + 1];
            heap_m = vec![0.0; n_wb_loc + 1];
            (&mut heap_d, &mut heap_i, &mut heap_m)
        };

        let half_u = 0.5 * self.u_stack;
        let dq2_plus_daq = dq * dq + daq;
        let (mut sd, mut si, mut sm) = (0.0, 0.0, 0.0);
        for idx_w in 0..n_wb_loc {
            let w = wb0 + idx_w;
            let dq_pen = half_u * (2.0 * self.wqb[w] * dq + dq2_plus_daq);
            sd += dg_dry + dq_pen;
            si += dg_int + dq_pen;
            sm += dg_mix + dq_pen;
            csw_d[idx_w + 1] = sd;
            csw_i[idx_w + 1] = si;
            csw_m[idx_w + 1] = sm;
        }

        let rb0 = wb0;
        let rb1 = (wb1 + k_b - 1).min(self.l - 1);
        let b_b = self.b_b;
        let mut sum_dsp_d = 0.0;
        let mut sum_dsp_i = 0.0;
        let mut sum_dsp_m = 0.0;
        let mut sum_dp = 0.0;
        let mut sum_dp_q2 = 0.0;

        for r in rb0..=rb1 {
            let u_lo = self.lo_b[r].max(wb0) - wb0;
            let u_hi = self.hi_b[r].min(wb1) - wb0 + 1;
            let sc = self.inv_cnt_kb[r];
            let gd_new = self.gd[r] + (csw_d[u_hi] - csw_d[u_lo]) * sc;
            let gi_new = self.gi[r] + (csw_i[u_hi] - csw_i[u_lo]) * sc;
            let gm_new = self.gm[r] + (csw_m[u_hi] - csw_m[u_lo]) * sc;

            sum_dsp_d += softplus_scalar(-b_b * gd_new) - self.sp_d[r];
            sum_dsp_i += softplus_scalar(-b_b * gi_new) - self.sp_i[r];
            sum_dsp_m += softplus_scalar(-b_b * gm_new) - self.sp_m[r];

            let z = (b_b * gd_new.min(gi_new)).clamp(-40.0, 40.0);
            let dp = (1.0 / (1.0 + z.exp())) - self.p_core[r];
            sum_dp += dp;
            let dist = r.abs_diff(p);
            let q_loc = self.q_scr[r] + dq * self.a_pow[dist];
            sum_dp_q2 += dp * q_loc * q_loc;
        }

        let dphi_dry = sum_dsp_d * self.inv_bb;
        let dphi_int = sum_dsp_i * self.inv_bb;
        let dphi_mix = sum_dsp_m * self.inv_bb;

        // Amphipathic alpha-helix channel: stack-allocated when k_a <= 31 (default k_a = 11)
        let wa0 = p.saturating_sub(k_a - 1);
        let wa1 = p.min(self.n_wa - 1);
        let n_wa_loc = wa1 - wa0 + 1;

        let mut stack_a = [0.0_f64; 32];
        let mut heap_a;
        let csw_a: &mut [f64] = if n_wa_loc < 32 {
            &mut stack_a[..=n_wa_loc]
        } else {
            heap_a = vec![0.0; n_wa_loc + 1];
            &mut heap_a
        };

        let dhx = dhv * self.cos_a[p];
        let dhy = dhv * self.sin_a[p];
        let mut sa = 0.0;
        for idx_w in 0..n_wa_loc {
            let w = wa0 + idx_w;
            let hx = self.w_hx[w] + dhx;
            let hy = self.w_hy[w] + dhy;
            let dwa = ((self.w_h[w] + dg_hel) - 0.5 * hx.hypot(hy)
                + G_MEM_ANIONIC_KCAL * (self.w_qa[w] + dq))
                - self.w_a[w];
            sa += dwa;
            csw_a[idx_w + 1] = sa;
        }

        let ra0 = wa0;
        let ra1 = (wa1 + k_a - 1).min(self.l - 1);
        let b_a = self.b_a;
        let mut sum_dsp_a = 0.0;
        for r in ra0..=ra1 {
            let u_lo = self.lo_a[r].max(wa0) - wa0;
            let u_hi = self.hi_a[r].min(wa1) - wa0 + 1;
            let ga_new = self.ga[r] + (csw_a[u_hi] - csw_a[u_lo]) * self.inv_cnt_ka[r];
            sum_dsp_a += softplus_scalar(-b_a * ga_new) - self.sp_a[r];
        }
        let dphi_amph = sum_dsp_a * self.inv_ba;

        // O(1) exact Green's function core electrostatic update
        let b_mut = self.b_wt + sum_dp;
        let d_pp = self.l2_vec[p] + self.r2_vec[p] - self.p_core[p];
        let a_mut = self.a_wt + 2.0 * dq * self.c_vec[p] + (dq * dq) * d_pp + sum_dp_q2;
        let dneg_celec = -(a_mut / (b_mut + 1.0)) * RT_KCAL - self.wt_v[4];

        [dphi_dry, dphi_int, dphi_mix, dphi_amph, dneg_celec]
    }

    /// Exact `O(m*k + m^2)` multi-mutant delta evaluation using merged window clusters
    /// (zero HashMap allocations, cache-friendly sequential sweeps).
    pub fn eval_subs_delta(&self, subs: &[(usize, usize)]) -> [f64; 5] {
        if subs.is_empty() {
            return [0.0; 5];
        }
        if subs.len() == 1 {
            return self.eval_single_delta(subs[0].0, subs[0].1);
        }

        // Deduplicate positions (last-write-wins for parity with brute-force sequence edit)
        // and filter synonymous substitutions.
        let mut eff: Vec<(usize, usize)> = Vec::with_capacity(subs.len());
        for &(p, ma) in subs {
            if let Some(entry) = eff.iter_mut().find(|(ep, _)| *ep == p) {
                entry.1 = ma;
            } else {
                eff.push((p, ma));
            }
        }
        eff.retain(|&(p, ma)| ma != self.wt_idx[p]);
        if eff.is_empty() {
            return [0.0; 5];
        }
        if eff.len() == 1 {
            return self.eval_single_delta(eff[0].0, eff[0].1);
        }
        eff.sort_unstable_by_key(|&(p, _)| p);

        let m = eff.len();
        let mut dq_list = Vec::with_capacity(m);
        let mut daq_list = Vec::with_capacity(m);
        let mut dd_list = Vec::with_capacity(m);
        let mut di_list = Vec::with_capacity(m);
        let mut dm_list = Vec::with_capacity(m);
        let mut dh_list = Vec::with_capacity(m);
        let mut dhv_list = Vec::with_capacity(m);
        let mut q_muts: Vec<(usize, f64)> = Vec::new();

        for &(p, ma) in &eff {
            let wa = self.wt_idx[p];
            let dq = self.q_tbl[ma] - self.q_tbl[wa];
            dq_list.push(dq);
            daq_list.push(self.aq_tbl[ma] - self.aq_tbl[wa]);
            dd_list.push(self.g_dry_b[ma] - self.g_dry_b[wa]);
            di_list.push(self.g_int_b[ma] - self.g_int_b[wa]);
            dm_list.push(self.g_mix_b[ma] - self.g_mix_b[wa]);
            dh_list.push(self.g_hel_a[ma] - self.g_hel_a[wa]);
            dhv_list.push(self.dhv_tbl[ma] - self.dhv_tbl[wa]);
            if dq != 0.0 {
                q_muts.push((p, dq));
            }
        }

        // --- Beta channels: merge window intervals separated by < k_b so residue spans are disjoint ---
        let k_b = self.k_b;
        let b_b = self.b_b;
        let half_u = 0.5 * self.u_stack;
        let mut sum_dsp_d = 0.0;
        let mut sum_dsp_i = 0.0;
        let mut sum_dsp_m = 0.0;
        let mut sum_dp = 0.0;
        let mut sum_dp_q2 = 0.0;

        let mut i = 0;
        while i < m {
            let mut sw0 = eff[i].0.saturating_sub(k_b - 1);
            let mut sw1 = eff[i].0.min(self.n_wb - 1);
            let mut j = i + 1;
            while j < m {
                let nw0 = eff[j].0.saturating_sub(k_b - 1);
                let nw1 = eff[j].0.min(self.n_wb - 1);
                if nw0 < sw1 + k_b {
                    if nw0 < sw0 {
                        sw0 = nw0;
                    }
                    if nw1 > sw1 {
                        sw1 = nw1;
                    }
                    j += 1;
                } else {
                    break;
                }
            }

            let span_w = sw1 - sw0 + 1;
            let mut w_dq = vec![0.0_f64; span_w];
            let mut w_daq = vec![0.0_f64; span_w];
            let mut w_dd = vec![0.0_f64; span_w];
            let mut w_di = vec![0.0_f64; span_w];
            let mut w_dm = vec![0.0_f64; span_w];

            for idx_m in i..j {
                let p = eff[idx_m].0;
                let w0 = p.saturating_sub(k_b - 1) - sw0;
                let w1 = p.min(self.n_wb - 1) - sw0;
                let dq = dq_list[idx_m];
                let daq = daq_list[idx_m];
                let dd = dd_list[idx_m];
                let di = di_list[idx_m];
                let dm = dm_list[idx_m];
                for u in w0..=w1 {
                    w_dq[u] += dq;
                    w_daq[u] += daq;
                    w_dd[u] += dd;
                    w_di[u] += di;
                    w_dm[u] += dm;
                }
            }

            let mut csw_d = vec![0.0_f64; span_w + 1];
            let mut csw_i = vec![0.0_f64; span_w + 1];
            let mut csw_m = vec![0.0_f64; span_w + 1];
            let (mut sd, mut si, mut sm) = (0.0, 0.0, 0.0);
            for u in 0..span_w {
                let dq = w_dq[u];
                let daq = w_daq[u];
                let dq_pen = if dq != 0.0 || daq != 0.0 {
                    half_u * (2.0 * self.wqb[sw0 + u] * dq + dq * dq + daq)
                } else {
                    0.0
                };
                sd += w_dd[u] + dq_pen;
                si += w_di[u] + dq_pen;
                sm += w_dm[u] + dq_pen;
                csw_d[u + 1] = sd;
                csw_i[u + 1] = si;
                csw_m[u + 1] = sm;
            }

            let rb0 = sw0;
            let rb1 = (sw1 + k_b - 1).min(self.l - 1);
            for r in rb0..=rb1 {
                let u_lo = self.lo_b[r].max(sw0) - sw0;
                let u_hi = self.hi_b[r].min(sw1) - sw0 + 1;
                let sc = self.inv_cnt_kb[r];
                let d_gd = (csw_d[u_hi] - csw_d[u_lo]) * sc;
                let d_gi = (csw_i[u_hi] - csw_i[u_lo]) * sc;
                let d_gm = (csw_m[u_hi] - csw_m[u_lo]) * sc;
                if d_gd == 0.0 && d_gi == 0.0 && d_gm == 0.0 {
                    continue;
                }
                let gd_new = self.gd[r] + d_gd;
                let gi_new = self.gi[r] + d_gi;
                let gm_new = self.gm[r] + d_gm;

                sum_dsp_d += softplus_scalar(-b_b * gd_new) - self.sp_d[r];
                sum_dsp_i += softplus_scalar(-b_b * gi_new) - self.sp_i[r];
                sum_dsp_m += softplus_scalar(-b_b * gm_new) - self.sp_m[r];

                let z = (b_b * gd_new.min(gi_new)).clamp(-40.0, 40.0);
                let dp = (1.0 / (1.0 + z.exp())) - self.p_core[r];
                if dp != 0.0 {
                    sum_dp += dp;
                    let mut q_loc = self.q_scr[r];
                    for &(pi, dqi) in &q_muts {
                        q_loc += dqi * self.a_pow[r.abs_diff(pi)];
                    }
                    sum_dp_q2 += dp * q_loc * q_loc;
                }
            }

            i = j;
        }

        let dphi_dry = sum_dsp_d * self.inv_bb;
        let dphi_int = sum_dsp_i * self.inv_bb;
        let dphi_mix = sum_dsp_m * self.inv_bb;

        // --- Amphipathic alpha-helix channel: disjoint window clusters ---
        let k_a = self.k_a;
        let b_a = self.b_a;
        let mut sum_dsp_a = 0.0;

        let mut i = 0;
        while i < m {
            let mut sw0 = eff[i].0.saturating_sub(k_a - 1);
            let mut sw1 = eff[i].0.min(self.n_wa - 1);
            let mut j = i + 1;
            while j < m {
                let nw0 = eff[j].0.saturating_sub(k_a - 1);
                let nw1 = eff[j].0.min(self.n_wa - 1);
                if nw0 < sw1 + k_a {
                    if nw0 < sw0 {
                        sw0 = nw0;
                    }
                    if nw1 > sw1 {
                        sw1 = nw1;
                    }
                    j += 1;
                } else {
                    break;
                }
            }

            let span_w = sw1 - sw0 + 1;
            let mut w_dq = vec![0.0_f64; span_w];
            let mut w_dh = vec![0.0_f64; span_w];
            let mut w_dhx = vec![0.0_f64; span_w];
            let mut w_dhy = vec![0.0_f64; span_w];
            let mut touched = vec![false; span_w];

            for idx_m in i..j {
                let p = eff[idx_m].0;
                let w0 = p.saturating_sub(k_a - 1) - sw0;
                let w1 = p.min(self.n_wa - 1) - sw0;
                let dq = dq_list[idx_m];
                let dh = dh_list[idx_m];
                let dhx = dhv_list[idx_m] * self.cos_a[p];
                let dhy = dhv_list[idx_m] * self.sin_a[p];
                for u in w0..=w1 {
                    touched[u] = true;
                    w_dq[u] += dq;
                    w_dh[u] += dh;
                    w_dhx[u] += dhx;
                    w_dhy[u] += dhy;
                }
            }

            let mut csw_a = vec![0.0_f64; span_w + 1];
            let mut sa = 0.0;
            for u in 0..span_w {
                if touched[u] {
                    let w = sw0 + u;
                    let hx = self.w_hx[w] + w_dhx[u];
                    let hy = self.w_hy[w] + w_dhy[u];
                    let dwa = ((self.w_h[w] + w_dh[u]) - 0.5 * hx.hypot(hy)
                        + G_MEM_ANIONIC_KCAL * (self.w_qa[w] + w_dq[u]))
                        - self.w_a[w];
                    sa += dwa;
                }
                csw_a[u + 1] = sa;
            }

            let ra0 = sw0;
            let ra1 = (sw1 + k_a - 1).min(self.l - 1);
            for r in ra0..=ra1 {
                let u_lo = self.lo_a[r].max(sw0) - sw0;
                let u_hi = self.hi_a[r].min(sw1) - sw0 + 1;
                let d_ga = (csw_a[u_hi] - csw_a[u_lo]) * self.inv_cnt_ka[r];
                if d_ga == 0.0 {
                    continue;
                }
                let ga_new = self.ga[r] + d_ga;
                sum_dsp_a += softplus_scalar(-b_a * ga_new) - self.sp_a[r];
            }

            i = j;
        }
        let dphi_amph = sum_dsp_a * self.inv_ba;

        // --- Exact O(m^2) Green's function core electrostatic update ---
        let b_mut = self.b_wt + sum_dp;
        let mut a_base = self.a_wt;
        let nq = q_muts.len();
        for u in 0..nq {
            let (pi, dqi) = q_muts[u];
            a_base += 2.0 * dqi * self.c_vec[pi];
            let d_ii = self.l2_vec[pi] + self.r2_vec[pi] - self.p_core[pi];
            a_base += dqi * dqi * d_ii;
            for &(pj, dqj) in &q_muts[(u + 1)..] {
                let (lo, hi) = if pi < pj { (pi, pj) } else { (pj, pi) };
                let d_ij = self.a_pow[hi - lo]
                    * (self.l2_vec[lo] + (self.cs_p[hi] - self.cs_p[lo + 1]) + self.r2_vec[hi]);
                a_base += 2.0 * dqi * dqj * d_ij;
            }
        }
        let a_mut = a_base + sum_dp_q2;
        let dneg_celec = -(a_mut / (b_mut + 1.0)) * RT_KCAL - self.wt_v[4];

        [dphi_dry, dphi_int, dphi_mix, dphi_amph, dneg_celec]
    }

    /// Combine raw 5-channel deltas with exact local physical-chemistry scale deltas.
    pub fn build_variant_score(
        &self,
        mutant_label: String,
        subs: &[(usize, usize)],
        mode: ScoringMode,
    ) -> VariantScore {
        let [dd, di, dm, da, de] = self.eval_subs_delta(subs);
        let t = self.cfg.t_macro;
        let df3 = lse3(
            self.wt_v[0] + dd,
            self.wt_v[1] + di,
            self.wt_v[3] + da,
            t,
        ) - self.wt_lse3;

        let score = match mode {
            ScoringMode::ZsAdditive => dm + da + de,
            ScoringMode::Zs2Macro => {
                (lse2(self.wt_v[2] + dm, self.wt_v[3] + da, t) - self.wt_lse2) + de
            }
            ScoringMode::Zs3Macro => df3 + de,
        };

        let mut d_kd = 0.0;
        let mut d_oct = 0.0;
        let mut d_if = 0.0;
        let mut d_beta = 0.0;
        let mut d_hel = 0.0;
        let mut d_pro = 0.0;
        let mut d_qstack = 0.0;
        let mut d_q = 0.0;
        let mut d_arom = 0_i32;
        let mut d_pg = 0_i32;
        let u_mult = self.cfg.stack_mult * self.u_stack;

        for &(p, ma) in subs {
            let wa = self.wt_idx[p];
            if ma == wa {
                continue;
            }
            d_kd += self.kd_kcal_tbl[ma] - self.kd_kcal_tbl[wa];
            d_oct += WW_OCT[ma] - WW_OCT[wa];
            d_if += WW_IF[ma] - WW_IF[wa];
            d_beta += self.dg_beta_cf_tbl[ma] - self.dg_beta_cf_tbl[wa];
            d_hel += PACE_HELIX[ma] - PACE_HELIX[wa];
            d_pro += 3.16 * (IS_PRO[ma] - IS_PRO[wa]);
            d_qstack += u_mult * (self.q_tbl[ma] * self.q_tbl[ma] - self.q_tbl[wa] * self.q_tbl[wa]);
            d_q += self.q_tbl[ma] - self.q_tbl[wa];
            d_arom += IS_AROM[ma] - IS_AROM[wa];
            d_pg += IS_PRO_GLY[ma] - IS_PRO_GLY[wa];
        }

        VariantScore {
            mutant: mutant_label,
            score,
            mode: mode.as_str(),
            n_mutations: subs.len(),
            d_phi_dry_beta: dd,
            d_phi_int_beta: di,
            d_phi_mix_beta: dm,
            d_phi_amph_alpha: da,
            d_neg_core_elec: de,
            d_f_3macro: df3,
            hydropathy_kd_kcal: d_kd,
            octanol_transfer_kcal: d_oct,
            interface_transfer_kcal: d_if,
            beta_propensity_kcal: d_beta,
            helix_propensity_kcal: d_hel,
            proline_penalty_kcal: d_pro,
            charge_stack_kcal: d_qstack,
            delta_charge: d_q,
            delta_aromatic: d_arom,
            delta_proline_glycine: d_pg,
        }
    }

    /// Score a batch of pre-parsed substitution lists, optionally in parallel with `rayon`.
    pub fn score_deltas_batch(&self, mut_specs: &[Vec<(usize, usize)>], parallel: bool) -> Vec<[f64; 5]> {
        #[cfg(feature = "parallel")]
        if parallel && mut_specs.len() >= 256 {
            return mut_specs
                .par_iter()
                .map(|subs| self.eval_subs_delta(subs))
                .collect();
        }
        let _ = parallel;
        mut_specs.iter().map(|subs| self.eval_subs_delta(subs)).collect()
    }
}

/// High-level single-mutant scoring convenience function.
pub fn score_mutation(
    wt_seq: &str,
    mutant: &str,
    mode: ScoringMode,
    offset: i32,
    validate_wt: bool,
) -> Result<VariantScore, String> {
    let st = WtState::new(wt_seq, ScorerConfig::default())?;
    let subs = parse_mutant_string(mutant, offset, &st.wt_seq, validate_wt)?;
    let label = {
        let tr = mutant.trim();
        if tr.is_empty() {
            "WT".to_string()
        } else {
            tr.to_string()
        }
    };
    Ok(st.build_variant_score(label, &subs, mode))
}

/// High-level batch mutation scorer (single-threaded or `rayon` parallel).
pub fn score_mutations_batch(
    wt_seq: &str,
    mutations: &[String],
    mode: ScoringMode,
    offset: i32,
    validate_wt: bool,
    parallel: bool,
) -> Result<Vec<VariantScore>, String> {
    let st = WtState::new(wt_seq, ScorerConfig::default())?;
    let mut parsed: Vec<(String, Vec<(usize, usize)>)> = Vec::with_capacity(mutations.len());
    for m in mutations {
        let subs = parse_mutant_string(m, offset, &st.wt_seq, validate_wt)?;
        let label = {
            let tr = m.trim();
            if tr.is_empty() {
                "WT".to_string()
            } else {
                tr.to_string()
            }
        };
        parsed.push((label, subs));
    }

    #[cfg(feature = "parallel")]
    if parallel && parsed.len() >= 256 {
        return Ok(parsed
            .into_par_iter()
            .map(|(label, subs)| st.build_variant_score(label, &subs, mode))
            .collect());
    }

    let _ = parallel;
    Ok(parsed
        .into_iter()
        .map(|(label, subs)| st.build_variant_score(label, &subs, mode))
        .collect())
}

/// Exhaustive single-mutant scan across all `19 * L` (or `20 * L`) single substitutions.
pub fn score_all_singles(
    wt_seq: &str,
    mode: ScoringMode,
    offset: i32,
    include_synonymous: bool,
    parallel: bool,
) -> Result<Vec<VariantScore>, String> {
    let st = WtState::new(wt_seq, ScorerConfig::default())?;
    let mut tasks: Vec<(String, usize, usize)> = Vec::with_capacity(st.l * 20);
    let wt_bytes = st.wt_seq.as_bytes();
    for (p, &wt_aa) in wt_bytes.iter().enumerate() {
        let pos_1 = (p as i32) + offset;
        let wt_idx = st.wt_idx[p];
        for (ma, &to_aa) in AA20.iter().enumerate() {
            if !include_synonymous && ma == wt_idx {
                continue;
            }
            tasks.push((format!("{}{pos_1}{}", wt_aa as char, to_aa as char), p, ma));
        }
    }

    #[cfg(feature = "parallel")]
    if parallel && tasks.len() >= 256 {
        return Ok(tasks
            .into_par_iter()
            .map(|(label, p, ma)| st.build_variant_score(label, &[(p, ma)], mode))
            .collect());
    }

    let _ = parallel;
    Ok(tasks
        .into_iter()
        .map(|(label, p, ma)| st.build_variant_score(label, &[(p, ma)], mode))
        .collect())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::scales::{ALL_PRESETS, PRESET_A4, PRESET_SYUA, PRESET_TADBP};

    /// Independent unoptimized `O(L^2)` brute-force oracle for exact numerical parity verification.
    fn brute_force_eval(seq: &str, cfg: ScorerConfig) -> [f64; 5] {
        let idx: Vec<usize> = seq.bytes().map(|b| aa_to_idx(b).unwrap()).collect();
        let l = idx.len();
        let k_b = cfg.k_b.min(l);
        let k_a = cfg.k_a.min(l);
        let b_b = (k_b as f64).sqrt() / RT_KCAL;
        let b_a = (k_a as f64).sqrt() / RT_KCAL;

        let u_stack = u_stack_kcal();
        let q_tbl = calvados_q_ph74();
        let aq_tbl = calvados_abs_q_ph74();
        let ww_sc_tbl = ww_sc();
        let kd_tbl = kd_kcal();
        let dgb_tbl = dg_beta();
        let dgba_tbl = dg_ba();
        let dgh_tbl = dg_helix_abs();

        let mut g_dry = [0.0; 20];
        let mut g_int = [0.0; 20];
        let mut g_mix = [0.0; 20];
        let mut g_hel = [0.0; 20];
        for i in 0..20 {
            let sq = cfg.stack_mult * u_stack * q_tbl[i] * q_tbl[i];
            g_dry[i] = kd_tbl[i] + dgba_tbl[i] + sq;
            g_int[i] = (WW_OCT[i] - cfg.hb_offset) + dgb_tbl[i] + sq;
            g_mix[i] = 0.5 * (kd_tbl[i] + ww_sc_tbl[i]) + dgb_tbl[i] + sq;
            g_hel[i] = WW_IF[i] + dgh_tbl[i];
        }

        let q: Vec<f64> = idx.iter().map(|&a| q_tbl[a]).collect();
        let aq: Vec<f64> = idx.iter().map(|&a| aq_tbl[a]).collect();
        let q_scr: Vec<f64> = (0..l)
            .map(|i| {
                (0..l)
                    .map(|j| q[j] * (-(i.abs_diff(j) as f64) / cfg.l_s).exp())
                    .sum()
            })
            .collect();

        let n_wb = l - k_b + 1;
        let q_pen: Vec<f64> = (0..n_wb)
            .map(|w| {
                let wq: f64 = q[w..w + k_b].iter().sum();
                let waq: f64 = aq[w..w + k_b].iter().sum();
                0.5 * u_stack * (wq * wq) + 0.5 * u_stack * waq
            })
            .collect();

        let beta_phi = |tbl: &[f64; 20]| -> (f64, Vec<f64>) {
            let w_vals: Vec<f64> = (0..n_wb)
                .map(|w| {
                    idx[w..w + k_b].iter().map(|&a| tbl[a]).sum::<f64>() + q_pen[w]
                })
                .collect();
            let mut g_res = Vec::with_capacity(l);
            for i in 0..l {
                let lo = i.saturating_sub(k_b - 1);
                let hi = (n_wb - 1).min(i);
                let sum: f64 = w_vals[lo..=hi].iter().sum();
                g_res.push(sum / (((hi - lo + 1) * k_b) as f64));
            }
            let phi: f64 = g_res.iter().map(|&g| softplus_scalar(-b_b * g)).sum::<f64>() / b_b;
            (phi, g_res)
        };

        let (phi_dry, gd) = beta_phi(&g_dry);
        let (phi_int, gi) = beta_phi(&g_int);
        let (phi_mix, _) = beta_phi(&g_mix);

        let n_wa = l - k_a + 1;
        let deg100 = 100.0 * std::f64::consts::PI / 180.0;
        let w_a: Vec<f64> = (0..n_wa)
            .map(|w| {
                let wh: f64 = idx[w..w + k_a].iter().map(|&a| g_hel[a]).sum();
                let hx: f64 = (w..w + k_a)
                    .map(|j| (-ww_sc_tbl[idx[j]]) * ((j as f64) * deg100).cos())
                    .sum();
                let hy: f64 = (w..w + k_a)
                    .map(|j| (-ww_sc_tbl[idx[j]]) * ((j as f64) * deg100).sin())
                    .sum();
                let wq: f64 = q[w..w + k_a].iter().sum();
                wh - 0.5 * hx.hypot(hy) + G_MEM_ANIONIC_KCAL * wq
            })
            .collect();
        let mut ga = Vec::with_capacity(l);
        for i in 0..l {
            let lo = i.saturating_sub(k_a - 1);
            let hi = (n_wa - 1).min(i);
            let sum: f64 = w_a[lo..=hi].iter().sum();
            ga.push(sum / (((hi - lo + 1) * k_a) as f64));
        }
        let phi_amph: f64 = ga.iter().map(|&g| softplus_scalar(-b_a * g)).sum::<f64>() / b_a;

        let p_core: Vec<f64> = (0..l)
            .map(|i| 1.0 / (1.0 + (b_b * gd[i].min(gi[i])).clamp(-40.0, 40.0).exp()))
            .collect();
        let num: f64 = (0..l).map(|i| p_core[i] * q_scr[i] * q_scr[i]).sum();
        let den: f64 = p_core.iter().sum::<f64>() + 1.0;
        let g_celec = (num / den) * RT_KCAL;
        [phi_dry, phi_int, phi_mix, phi_amph, -g_celec]
    }

    #[test]
    fn test_exact_parity_against_brute_force_all_presets_and_multis() {
        let cfg = ScorerConfig::default();
        for preset in ALL_PRESETS {
            let seq = preset.sequence;
            let l = seq.len();
            let st = WtState::new(seq, cfg).unwrap();
            let wt_ref = brute_force_eval(seq, cfg);
            for (c, &ref_v) in wt_ref.iter().enumerate() {
                assert!(
                    (st.wt_v[c] - ref_v).abs() < 1e-12,
                    "{} WT channel {c} mismatch: {} vs {}",
                    preset.key,
                    st.wt_v[c],
                    ref_v
                );
            }

            let mut specs: Vec<Vec<(usize, usize)>> = vec![
                vec![],
                vec![(0, aa_to_idx(b'P').unwrap())],
                vec![(0, st.wt_idx[0])],
                vec![(l - 1, aa_to_idx(b'W').unwrap())],
                vec![(0, aa_to_idx(b'D').unwrap()), (l - 1, aa_to_idx(b'K').unwrap())],
                vec![
                    (l / 2, aa_to_idx(b'E').unwrap()),
                    (l / 2 + 1, aa_to_idx(b'R').unwrap()),
                    (l / 2 + 3, aa_to_idx(b'F').unwrap()),
                ],
                // Boundary test: two clusters exactly at separation k_b - 1, k_b, k_b + 1
                vec![(5, aa_to_idx(b'K').unwrap()), (5 + 12, aa_to_idx(b'D').unwrap())],
                vec![(5, aa_to_idx(b'K').unwrap()), (5 + 13, aa_to_idx(b'D').unwrap())],
                vec![(5, aa_to_idx(b'K').unwrap()), (5 + 14, aa_to_idx(b'D').unwrap())],
                vec![(5, aa_to_idx(b'P').unwrap()), (5 + 25, aa_to_idx(b'W').unwrap())],
            ];
            // Deterministic pseudo-random multi-mutants (depths 1..6)
            let mut state: u64 = 0xCAFE_BABE_2026_u64 ^ (l as u64);
            let mut next_u64 = || {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                state
            };
            for _ in 0..30 {
                let depth = 1 + ((next_u64() as usize) % 6);
                let mut chosen = Vec::new();
                while chosen.len() < depth {
                    let p = (next_u64() as usize) % l;
                    if !chosen.iter().any(|&(ep, _)| ep == p) {
                        let a = (next_u64() as usize) % 20;
                        chosen.push((p, a));
                    }
                }
                specs.push(chosen);
            }

            for (i, subs) in specs.iter().enumerate() {
                let dm = st.eval_subs_delta(subs);
                let mut bytes = seq.as_bytes().to_vec();
                for &(p, a) in subs {
                    bytes[p] = AA20[a];
                }
                let mut_seq = std::str::from_utf8(&bytes).unwrap();
                let m_ref = brute_force_eval(mut_seq, cfg);
                for c in 0..5 {
                    let err = (dm[c] - (m_ref[c] - wt_ref[c])).abs();
                    assert!(
                        err < 1e-12,
                        "{} case {i} ch {c} err={err:e} (inc={} vs bf={})",
                        preset.key,
                        dm[c],
                        m_ref[c] - wt_ref[c]
                    );
                }
            }
        }
    }

    #[test]
    fn test_short_sequences_and_biophysical_invariants() {
        let cfg = ScorerConfig::default();
        for seq in ["KLVFF", "DAEFRHDSGY", "KLVFFAEDVGSN"] {
            let st = WtState::new(seq, cfg).unwrap();
            let wt_ref = brute_force_eval(seq, cfg);
            let subs = vec![(0, aa_to_idx(b'W').unwrap()), (seq.len() - 1, aa_to_idx(b'K').unwrap())];
            let dm = st.eval_subs_delta(&subs);
            let mut bytes = seq.as_bytes().to_vec();
            for &(p, a) in &subs {
                bytes[p] = AA20[a];
            }
            let m_ref = brute_force_eval(std::str::from_utf8(&bytes).unwrap(), cfg);
            for c in 0..5 {
                assert!((dm[c] - (m_ref[c] - wt_ref[c])).abs() < 1e-12);
            }
        }

        // Canonical fAD (Abeta42): Arctic E22G > 0 > I31D, I32P
        let e22g = score_mutation(PRESET_A4.sequence, "E22G", ScoringMode::Zs3Macro, 1, true).unwrap();
        let i31d = score_mutation(PRESET_A4.sequence, "I31D", ScoringMode::Zs3Macro, 1, true).unwrap();
        let i32p = score_mutation(PRESET_A4.sequence, "I32P", ScoringMode::Zs3Macro, 1, true).unwrap();
        assert!(e22g.score > 0.0);
        assert!(i31d.score < -1.0);
        assert!(i32p.score < -1.0);

        // Canonical ALS (TDP-43): A321V > 0 > I318P, Q331K (offset=267)
        let a321v = score_mutation(PRESET_TADBP.sequence, "A321V", ScoringMode::Zs3Macro, 267, true).unwrap();
        let i318p = score_mutation(PRESET_TADBP.sequence, "I318P", ScoringMode::Zs3Macro, 267, true).unwrap();
        let q331k = score_mutation(PRESET_TADBP.sequence, "Q331K", ScoringMode::Zs3Macro, 267, true).unwrap();
        assert!(a321v.score > 0.0);
        assert!(i318p.score < 0.0);
        assert!(q331k.score < 0.0);

        // Canonical PD (aSyn): V70P, V71D < 0
        let v70p = score_mutation(PRESET_SYUA.sequence, "V70P", ScoringMode::Zs3Macro, 1, true).unwrap();
        let v71d = score_mutation(PRESET_SYUA.sequence, "V71D", ScoringMode::Zs3Macro, 1, true).unwrap();
        assert!(v70p.score < 0.0);
        assert!(v71d.score < 0.0);
    }

    #[test]
    fn test_parallel_vs_sequential_batch_exact_parity() {
        let seq = PRESET_SYUA.sequence;
        let par = score_all_singles(seq, ScoringMode::ZsAdditive, 1, false, true).unwrap();
        let seq_res = score_all_singles(seq, ScoringMode::ZsAdditive, 1, false, false).unwrap();
        assert_eq!(par.len(), 19 * seq.len());
        assert_eq!(par.len(), seq_res.len());
        for (a, b) in par.iter().zip(seq_res.iter()) {
            assert_eq!(a.mutant, b.mutant);
            assert_eq!(a.score.to_bits(), b.score.to_bits());
        }
    }
}
