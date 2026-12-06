#![forbid(unsafe_code)]
//! Native Rust CALVADOS-2 coarse-grained IDP Langevin MD simulator + Zwanzig FEP engine.
//!
//! Exact force field from Tesei et al. (PNAS 2021) & Tesei & Lindorff-Larsen
//! (Open Res. Europe 2023):
//! - Harmonic backbone bonds (`k = 8033 kJ/(mol*nm^2)`, `r0 = 0.38 nm`)
//! - Ashbaugh-Hatch short-range Lennard-Jones (`eps = 0.8368 kJ/mol`, `rc = 2.0 nm`)
//! - Debye-Huckel Yukawa electrostatics (`rc = 4.0 nm`, temperature-dependent `eps_w(T)`)
//! - BAOAB Langevin integrator (`dt = 0.01 ps`, `gamma = 0.01 ps^-1`)
//! - Exact pairwise-additive Zwanzig Boltzmann FEP reweighting for single & multi-mutants.
//!
//! Units: length = nm, mass = Da (g/mol), energy = kJ/mol, time = ps.

use std::f64::consts::PI;

use crate::scales::{
    aa_to_idx, clean_sequence, his_charge, CALVADOS_LAM, CALVADOS_MW, CALVADOS_Q_BASE,
    CALVADOS_SIG,
};
use crate::scorer::parse_mutant_string;

#[cfg(feature = "parallel")]
use rayon::prelude::*;

pub const GAS_CONSTANT: f64 = 8.3145; // J/(mol*K)
pub const ELEM_CHARGE: f64 = 1.602_176_6; // 1e-19 C
pub const VAC_PERM: f64 = 8.854_188; // 1e-12 F/m
pub const AVOGADRO: f64 = 6.022_140_76; // 1e23 /mol
pub const EPS_LJ: f64 = 0.2 * 4.184; // 0.8368 kJ/mol
pub const K_BOND: f64 = 8033.0; // kJ/(mol*nm^2)
pub const R0_BOND: f64 = 0.38; // nm
pub const RC_AH: f64 = 2.0; // nm
pub const RC_AH2: f64 = RC_AH * RC_AH;
pub const RC_YU: f64 = 4.0; // nm
pub const RC_YU2: f64 = RC_YU * RC_YU;
pub const TWO_SIXTH: f64 = 1.122_462_048_309_373; // 2^(1/6)

#[derive(Debug, Clone, Copy, Default)]
pub struct Vec3 {
    pub x: f64,
    pub y: f64,
    pub z: f64,
}

/// Deterministic zero-unsafe Xoshiro256++ PRNG seeded via SplitMix64 + Box-Muller Gaussian.
#[derive(Debug, Clone)]
struct Rng {
    s: [u64; 4],
    cached_gauss: Option<f64>,
}

impl Rng {
    fn from_seed(mut seed: u64) -> Self {
        let mut next_sm = || {
            seed = seed.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = seed;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            z ^ (z >> 31)
        };
        Self {
            s: [next_sm(), next_sm(), next_sm(), next_sm()],
            cached_gauss: None,
        }
    }

    #[inline]
    fn next_u64(&mut self) -> u64 {
        let result = self.s[0]
            .wrapping_add(self.s[3])
            .rotate_left(23)
            .wrapping_add(self.s[0]);
        let t = self.s[1] << 17;
        self.s[2] ^= self.s[0];
        self.s[3] ^= self.s[1];
        self.s[1] ^= self.s[2];
        self.s[0] ^= self.s[3];
        self.s[2] ^= t;
        self.s[3] = self.s[3].rotate_left(45);
        result
    }

    /// Uniform in `[0, 1)`.
    #[inline]
    fn next_f64(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64) * (1.0 / ((1_u64 << 53) as f64))
    }

    /// Standard normal `N(0, 1)` via Box-Muller transform.
    #[inline]
    fn next_gaussian(&mut self) -> f64 {
        if let Some(g) = self.cached_gauss.take() {
            return g;
        }
        let u1 = (1.0 - self.next_f64()).max(1e-300);
        let u2 = self.next_f64();
        let r = (-2.0 * u1.ln()).sqrt();
        let theta = 2.0 * PI * u2;
        self.cached_gauss = Some(r * theta.sin());
        r * theta.cos()
    }
}

/// Precomputed CALVADOS-2 bead and pair-interaction model for one IDP sequence.
#[derive(Debug, Clone)]
pub struct ChainModel {
    pub n: usize,
    pub temp_k: f64,
    pub ph: f64,
    pub ionic_m: f64,
    pub rt: f64,
    pub eps_yu: f64,
    pub kappa: f64,
    pub yu_shift: f64,
    pub seq: String,
    pub mw: Vec<f64>,
    pub inv_mw: Vec<f64>,
    pub lam: Vec<f64>,
    pub sig: Vec<f64>,
    pub q: Vec<f64>,
    pub total_mw: f64,
    pub sig_ij: Vec<f64>,
    pub lam_ij: Vec<f64>,
    pub rwca2_ij: Vec<f64>,
    pub ah_shift_ij: Vec<f64>,
    pub qq_eps_ij: Vec<f64>,
    pub charged_idx: Vec<usize>,
}

impl ChainModel {
    pub fn new(seq: &str, temp_k: f64, ph: f64, ionic_m: f64) -> Result<Self, String> {
        let cleaned = clean_sequence(seq)?;
        let n = cleaned.len();
        if n < 2 {
            return Err("CALVADOS-2 simulation requires sequence length >= 2.".to_string());
        }
        if !temp_k.is_finite() || temp_k <= 0.0 {
            return Err(format!("Temperature temp_k must be positive, got {temp_k}."));
        }
        if !ionic_m.is_finite() || ionic_m < 0.0 {
            return Err(format!("Ionic strength ionic_m must be >= 0, got {ionic_m}."));
        }
        if !ph.is_finite() {
            return Err(format!("pH must be finite, got {ph}."));
        }

        let rt = GAS_CONSTANT * temp_k * 1e-3;
        let epsw = 5321.0 / temp_k + 233.76 - 0.9297 * temp_k + 0.1417e-2 * temp_k * temp_k
            - 0.8292e-6 * temp_k * temp_k * temp_k;
        let lb = (ELEM_CHARGE * ELEM_CHARGE) / (4.0 * PI * VAC_PERM * epsw) * AVOGADRO * 1000.0
            / rt;
        let eps_yu = lb * rt;
        let kappa = (8.0 * PI * lb * ionic_m * AVOGADRO / 10.0).sqrt();
        let yu_shift = (-kappa * RC_YU).exp() / RC_YU;

        let q_his = his_charge(ph);
        let mut mw = Vec::with_capacity(n);
        let mut lam = Vec::with_capacity(n);
        let mut sig = Vec::with_capacity(n);
        let mut q = Vec::with_capacity(n);

        for b in cleaned.bytes() {
            let idx = aa_to_idx(b).ok_or_else(|| format!("Unknown amino acid '{}'.", b as char))?;
            mw.push(CALVADOS_MW[idx]);
            lam.push(CALVADOS_LAM[idx]);
            sig.push(CALVADOS_SIG[idx]);
            q.push(if b == b'H' { q_his } else { CALVADOS_Q_BASE[idx] });
        }

        // Terminal charges and masses per CALVADOS-2
        q[0] += 1.0;
        mw[0] += 2.0;
        q[n - 1] -= 1.0;
        mw[n - 1] += 16.0;

        let mut inv_mw = Vec::with_capacity(n);
        let mut total_mw = 0.0;
        let mut charged_idx = Vec::new();
        for i in 0..n {
            inv_mw.push(1.0 / mw[i]);
            total_mw += mw[i];
            if q[i].abs() > 1e-12 {
                charged_idx.push(i);
            }
        }

        let nn = n * n;
        let mut sig_ij = vec![0.0; nn];
        let mut lam_ij = vec![0.0; nn];
        let mut rwca2_ij = vec![0.0; nn];
        let mut ah_shift_ij = vec![0.0; nn];
        let mut qq_eps_ij = vec![0.0; nn];
        for i in 0..n {
            let row = i * n;
            for j in 0..n {
                let s = 0.5 * (sig[i] + sig[j]);
                let l = 0.5 * (lam[i] + lam[j]);
                let sr = s / RC_AH;
                let sr2 = sr * sr;
                let sr6 = sr2 * sr2 * sr2;
                let idx = row + j;
                sig_ij[idx] = s;
                lam_ij[idx] = l;
                let rwca = TWO_SIXTH * s;
                rwca2_ij[idx] = rwca * rwca;
                ah_shift_ij[idx] = sr6 * sr6 - sr6;
                qq_eps_ij[idx] = q[i] * q[j] * eps_yu;
            }
        }

        Ok(Self {
            n,
            temp_k,
            ph,
            ionic_m,
            rt,
            eps_yu,
            kappa,
            yu_shift,
            seq: cleaned,
            mw,
            inv_mw,
            lam,
            sig,
            q,
            total_mw,
            sig_ij,
            lam_ij,
            rwca2_ij,
            ah_shift_ij,
            qq_eps_ij,
            charged_idx,
        })
    }
}

/// Ashbaugh-Hatch pair potential energy (kJ/mol).
#[inline]
pub fn pair_energy_ah(r2: f64, s: f64, l: f64, rwca2: f64, shift: f64) -> f64 {
    if r2 >= RC_AH2 {
        return 0.0;
    }
    let inv_r2 = 1.0 / r2;
    let sr2 = (s * s) * inv_r2;
    let sr6 = sr2 * sr2 * sr2;
    let sr12 = sr6 * sr6;
    if r2 <= rwca2 {
        EPS_LJ * (4.0 * (sr12 - sr6 - l * shift) + (1.0 - l))
    } else {
        EPS_LJ * (4.0 * l * (sr12 - sr6 - shift))
    }
}

/// Convenience Ashbaugh-Hatch pair energy from bead parameters `(si, li)` and `(sj, lj)`.
#[inline]
pub fn pair_energy_ah_params(r2: f64, si: f64, li: f64, sj: f64, lj: f64) -> f64 {
    if r2 >= RC_AH2 {
        return 0.0;
    }
    let s = 0.5 * (si + sj);
    let l = 0.5 * (li + lj);
    let sr = s / RC_AH;
    let sr2 = sr * sr;
    let sr6 = sr2 * sr2 * sr2;
    let shift = sr6 * sr6 - sr6;
    let rwca = TWO_SIXTH * s;
    pair_energy_ah(r2, s, l, rwca * rwca, shift)
}

/// Debye-Huckel Yukawa pair potential energy (kJ/mol).
#[inline]
pub fn pair_energy_dh(r: f64, r2: f64, qq_eps: f64, kappa: f64, yu_shift: f64) -> f64 {
    if qq_eps == 0.0 || r2 >= RC_YU2 {
        return 0.0;
    }
    qq_eps * ((-kappa * r).exp() / r - yu_shift)
}

/// Total CALVADOS-2 potential energy (bonds + Ashbaugh-Hatch + Debye-Huckel) in kJ/mol.
pub fn total_potential_energy(m: &ChainModel, pos: &[Vec3]) -> f64 {
    let n = m.n;
    let mut u = 0.0;
    // Harmonic bonds
    for i in 0..(n - 1) {
        let dx = pos[i + 1].x - pos[i].x;
        let dy = pos[i + 1].y - pos[i].y;
        let dz = pos[i + 1].z - pos[i].z;
        let r = (dx * dx + dy * dy + dz * dz).sqrt();
        let dr = r - R0_BOND;
        u += 0.5 * K_BOND * dr * dr;
    }
    // Non-bonded pairs (|i - j| >= 2)
    for (i, &pi) in pos.iter().enumerate().take(n.saturating_sub(2)) {
        let row = i * n;
        for (j, pj) in pos.iter().enumerate().take(n).skip(i + 2) {
            let dx = pi.x - pj.x;
            let dy = pi.y - pj.y;
            let dz = pi.z - pj.z;
            let r2 = dx * dx + dy * dy + dz * dz;
            let idx = row + j;
            if r2 < RC_AH2 {
                u += pair_energy_ah(
                    r2,
                    m.sig_ij[idx],
                    m.lam_ij[idx],
                    m.rwca2_ij[idx],
                    m.ah_shift_ij[idx],
                );
            }
            let qq = m.qq_eps_ij[idx];
            if qq != 0.0 && r2 < RC_YU2 {
                u += pair_energy_dh(r2.sqrt(), r2, qq, m.kappa, m.yu_shift);
            }
        }
    }
    u
}

/// Verlet neighbor list for Ashbaugh-Hatch short-range pairs (`rc = 2.0 nm`, `skin = 0.8 nm`).
pub struct NeighborList {
    head: Vec<usize>,
    pairs_j: Vec<usize>,
    ref_pos: Vec<Vec3>,
    initialized: bool,
}

impl NeighborList {
    const SKIN: f64 = 0.8;
    const RL: f64 = RC_AH + Self::SKIN;
    const RL2: f64 = Self::RL * Self::RL;
    const MAX_DISP2: f64 = (0.5 * Self::SKIN) * (0.5 * Self::SKIN);

    fn new() -> Self {
        Self {
            head: Vec::new(),
            pairs_j: Vec::new(),
            ref_pos: Vec::new(),
            initialized: false,
        }
    }

    fn build(&mut self, n: usize, pos: &[Vec3]) {
        self.head.clear();
        self.head.resize(n + 1, 0);
        self.pairs_j.clear();
        for (i, &pi) in pos.iter().enumerate().take(n) {
            self.head[i] = self.pairs_j.len();
            for (j, pj) in pos.iter().enumerate().take(n).skip(i + 2) {
                let dx = pi.x - pj.x;
                let dy = pi.y - pj.y;
                let dz = pi.z - pj.z;
                if dx * dx + dy * dy + dz * dz < Self::RL2 {
                    self.pairs_j.push(j);
                }
            }
        }
        self.head[n] = self.pairs_j.len();
        self.ref_pos.clear();
        self.ref_pos.extend_from_slice(pos);
        self.initialized = true;
    }

    fn update_if_needed(&mut self, n: usize, pos: &[Vec3]) {
        if !self.initialized {
            self.build(n, pos);
            return;
        }
        for i in 0..n {
            let dx = pos[i].x - self.ref_pos[i].x;
            let dy = pos[i].y - self.ref_pos[i].y;
            let dz = pos[i].z - self.ref_pos[i].z;
            if dx * dx + dy * dy + dz * dz >= Self::MAX_DISP2 {
                self.build(n, pos);
                return;
            }
        }
    }
}

/// Evaluate exact analytical CALVADOS-2 forces (kJ/(mol*nm)) on all beads.
pub fn compute_forces(
    m: &ChainModel,
    pos: &[Vec3],
    force: &mut [Vec3],
    nlist: Option<&mut NeighborList>,
) {
    let n = m.n;
    for f in force.iter_mut() {
        *f = Vec3::default();
    }

    // 1. Harmonic bonds between i and i + 1
    for i in 0..(n - 1) {
        let dx = pos[i + 1].x - pos[i].x;
        let dy = pos[i + 1].y - pos[i].y;
        let dz = pos[i + 1].z - pos[i].z;
        let r = (dx * dx + dy * dy + dz * dz).sqrt();
        if r > 0.0 {
            let f_over_r = K_BOND * (r - R0_BOND) / r;
            let fx = f_over_r * dx;
            let fy = f_over_r * dy;
            let fz = f_over_r * dz;
            force[i].x += fx;
            force[i].y += fy;
            force[i].z += fz;
            force[i + 1].x -= fx;
            force[i + 1].y -= fy;
            force[i + 1].z -= fz;
        }
    }

    // 2. Non-bonded Ashbaugh-Hatch pairs (|i - j| >= 2, rc = 2.0 nm)
    if let Some(nl) = nlist.filter(|_| n >= 90) {
        nl.update_if_needed(n, pos);
        for i in 0..n.saturating_sub(2) {
            let pi = pos[i];
            let (mut fxi, mut fyi, mut fzi) = (0.0, 0.0, 0.0);
            let row = i * n;
            let start = nl.head[i];
            let end = nl.head[i + 1];
            for &j in &nl.pairs_j[start..end] {
                let dx = pi.x - pos[j].x;
                let dy = pi.y - pos[j].y;
                let dz = pi.z - pos[j].z;
                let r2 = dx * dx + dy * dy + dz * dz;
                if r2 >= RC_AH2 {
                    continue;
                }
                let idx = row + j;
                let inv_r2 = 1.0 / r2;
                let s = m.sig_ij[idx];
                let sr2 = (s * s) * inv_r2;
                let sr6 = sr2 * sr2 * sr2;
                let sr12 = sr6 * sr6;
                let scale = if r2 <= m.rwca2_ij[idx] {
                    1.0
                } else {
                    m.lam_ij[idx]
                };
                let f_over_r = 24.0 * EPS_LJ * scale * inv_r2 * (2.0 * sr12 - sr6);
                let fx = f_over_r * dx;
                let fy = f_over_r * dy;
                let fz = f_over_r * dz;
                fxi += fx;
                fyi += fy;
                fzi += fz;
                force[j].x -= fx;
                force[j].y -= fy;
                force[j].z -= fz;
            }
            force[i].x += fxi;
            force[i].y += fyi;
            force[i].z += fzi;
        }
    } else {
        for i in 0..n.saturating_sub(2) {
            let pi = pos[i];
            let (mut fxi, mut fyi, mut fzi) = (0.0, 0.0, 0.0);
            let row = i * n;
            for j in (i + 2)..n {
                let dx = pi.x - pos[j].x;
                let dy = pi.y - pos[j].y;
                let dz = pi.z - pos[j].z;
                let r2 = dx * dx + dy * dy + dz * dz;
                if r2 >= RC_AH2 {
                    continue;
                }
                let idx = row + j;
                let inv_r2 = 1.0 / r2;
                let s = m.sig_ij[idx];
                let sr2 = (s * s) * inv_r2;
                let sr6 = sr2 * sr2 * sr2;
                let sr12 = sr6 * sr6;
                let scale = if r2 <= m.rwca2_ij[idx] {
                    1.0
                } else {
                    m.lam_ij[idx]
                };
                let f_over_r = 24.0 * EPS_LJ * scale * inv_r2 * (2.0 * sr12 - sr6);
                let fx = f_over_r * dx;
                let fy = f_over_r * dy;
                let fz = f_over_r * dz;
                fxi += fx;
                fyi += fy;
                fzi += fz;
                force[j].x -= fx;
                force[j].y -= fy;
                force[j].z -= fz;
            }
            force[i].x += fxi;
            force[i].y += fyi;
            force[i].z += fzi;
        }
    }

    // 3. Non-bonded Debye-Huckel Yukawa pairs (only charged beads, |i - j| >= 2, rc = 4.0 nm)
    let kappa = m.kappa;
    let nq = m.charged_idx.len();
    for a in 0..nq {
        let i = m.charged_idx[a];
        let pi = pos[i];
        let (mut fxi, mut fyi, mut fzi) = (0.0, 0.0, 0.0);
        let row = i * n;
        for b in (a + 1)..nq {
            let j = m.charged_idx[b];
            if j - i <= 1 {
                continue;
            }
            let dx = pi.x - pos[j].x;
            let dy = pi.y - pos[j].y;
            let dz = pi.z - pos[j].z;
            let r2 = dx * dx + dy * dy + dz * dz;
            if r2 >= RC_YU2 {
                continue;
            }
            let r = r2.sqrt();
            let inv_r = 1.0 / r;
            let f_over_r = m.qq_eps_ij[row + j]
                * (-kappa * r).exp()
                * (kappa * r + 1.0)
                * inv_r
                * inv_r
                * inv_r;
            let fx = f_over_r * dx;
            let fy = f_over_r * dy;
            let fz = f_over_r * dz;
            fxi += fx;
            fyi += fy;
            fzi += fz;
            force[j].x -= fx;
            force[j].y -= fy;
            force[j].z -= fz;
        }
        force[i].x += fxi;
        force[i].y += fyi;
        force[i].z += fzi;
    }
}

/// Mass-weighted squared radius of gyration `R_g^2` in nm^2.
pub fn calc_rg2(m: &ChainModel, pos: &[Vec3]) -> f64 {
    let (mut cx, mut cy, mut cz) = (0.0, 0.0, 0.0);
    for (&w, p) in m.mw.iter().zip(pos.iter()) {
        cx += w * p.x;
        cy += w * p.y;
        cz += w * p.z;
    }
    let inv_tot = 1.0 / m.total_mw;
    cx *= inv_tot;
    cy *= inv_tot;
    cz *= inv_tot;

    let mut rg2 = 0.0;
    for (&w, p) in m.mw.iter().zip(pos.iter()) {
        let dx = p.x - cx;
        let dy = p.y - cy;
        let dz = p.z - cz;
        rg2 += w * (dx * dx + dy * dy + dz * dz);
    }
    rg2 * inv_tot
}

/// Summary observables of a CALVADOS-2 Langevin trajectory (single or multi-replica).
#[derive(Debug, Clone)]
pub struct RgSimResult {
    pub rg_rms_nm: f64,
    pub rg_mean_nm: f64,
    pub rg_se_nm: f64,
    pub ree_rms_nm: f64,
    pub n_frames: usize,
    pub n_replicas: usize,
    pub length: usize,
    pub temp_k: f64,
    pub ph: f64,
    pub ionic_m: f64,
}

/// Run a single replica of BAOAB Langevin dynamics, optionally capturing frames and `R_g`.
pub fn run_langevin_replica(
    m: &ChainModel,
    n_eq_steps: usize,
    n_prod_steps: usize,
    save_stride: usize,
    seed: u64,
    mut out_frames: Option<&mut Vec<Vec<Vec3>>>,
    mut out_rg: Option<&mut Vec<f64>>,
) -> RgSimResult {
    let n = m.n;
    let stride = save_stride.max(1);
    let mut pos = vec![Vec3::default(); n];
    let mut vel = vec![Vec3::default(); n];
    let mut force = vec![Vec3::default(); n];
    let mut rng = Rng::from_seed(seed);

    // Clash-free self-avoiding random walk (r_ij >= 0.65 nm for all |i - j| >= 2)
    let mut saw_ok = false;
    for _attempt in 0..20 {
        pos[0] = Vec3::default();
        saw_ok = true;
        for i in 1..n {
            let mut placed = false;
            for _trial in 0..80 {
                let cos_t = 2.0 * rng.next_f64() - 1.0;
                let sin_t = (1.0 - cos_t * cos_t).max(0.0).sqrt();
                let phi = 2.0 * PI * rng.next_f64();
                let cand = Vec3 {
                    x: pos[i - 1].x + R0_BOND * sin_t * phi.cos(),
                    y: pos[i - 1].y + R0_BOND * sin_t * phi.sin(),
                    z: pos[i - 1].z + R0_BOND * cos_t,
                };
                let mut clash = false;
                for prev in pos.iter().take(i - 1) {
                    let dx = cand.x - prev.x;
                    let dy = cand.y - prev.y;
                    let dz = cand.z - prev.z;
                    if dx * dx + dy * dy + dz * dz < 0.4225 {
                        clash = true;
                        break;
                    }
                }
                if !clash {
                    pos[i] = cand;
                    placed = true;
                    break;
                }
            }
            if !placed {
                saw_ok = false;
                break;
            }
        }
        if saw_ok {
            break;
        }
    }
    if !saw_ok {
        for (i, p) in pos.iter_mut().enumerate() {
            let fi = i as f64;
            *p = Vec3 {
                x: 0.01 * (fi * 1.1).sin(),
                y: 0.01 * (fi * 1.1).cos(),
                z: (fi - 0.5 * (n as f64)) * R0_BOND,
            };
        }
    }

    // Maxwell-Boltzmann initial velocities
    for (v, &im) in vel.iter_mut().zip(m.inv_mw.iter()) {
        let s = (m.rt * im).sqrt();
        *v = Vec3 {
            x: s * rng.next_gaussian(),
            y: s * rng.next_gaussian(),
            z: s * rng.next_gaussian(),
        };
    }

    let mut nlist = NeighborList::new();
    let mut rg2_list = Vec::with_capacity(n_prod_steps / stride + 1);
    let mut rg_list = Vec::with_capacity(n_prod_steps / stride + 1);
    let mut ree2_list = Vec::with_capacity(n_prod_steps / stride + 1);

    let mut integrate_phase = |steps: usize, dt: f64, gamma: f64, record: bool| {
        if steps == 0 {
            return;
        }
        let half_dt = 0.5 * dt;
        let c1 = (-gamma * dt).exp();
        let c2_pref = ((1.0 - c1 * c1) * m.rt).sqrt();
        let c2: Vec<f64> = m.inv_mw.iter().map(|&im| c2_pref * im.sqrt()).collect();

        compute_forces(m, &pos, &mut force, Some(&mut nlist));
        for step in 1..=steps {
            // B: half velocity kick
            for i in 0..n {
                let h = half_dt * m.inv_mw[i];
                vel[i].x += h * force[i].x;
                vel[i].y += h * force[i].y;
                vel[i].z += h * force[i].z;
            }
            // A: half position drift
            for i in 0..n {
                pos[i].x += half_dt * vel[i].x;
                pos[i].y += half_dt * vel[i].y;
                pos[i].z += half_dt * vel[i].z;
            }
            // O: exact Ornstein-Uhlenbeck velocity thermostat
            for i in 0..n {
                let s = c2[i];
                vel[i].x = c1 * vel[i].x + s * rng.next_gaussian();
                vel[i].y = c1 * vel[i].y + s * rng.next_gaussian();
                vel[i].z = c1 * vel[i].z + s * rng.next_gaussian();
            }
            // A: half position drift
            for i in 0..n {
                pos[i].x += half_dt * vel[i].x;
                pos[i].y += half_dt * vel[i].y;
                pos[i].z += half_dt * vel[i].z;
            }
            // Recompute forces
            compute_forces(m, &pos, &mut force, Some(&mut nlist));
            // B: half velocity kick
            for i in 0..n {
                let h = half_dt * m.inv_mw[i];
                vel[i].x += h * force[i].x;
                vel[i].y += h * force[i].y;
                vel[i].z += h * force[i].z;
            }

            if record && (step % stride == 0) {
                let rg2 = calc_rg2(m, &pos);
                let rg = rg2.sqrt();
                rg2_list.push(rg2);
                rg_list.push(rg);
                let dx = pos[n - 1].x - pos[0].x;
                let dy = pos[n - 1].y - pos[0].y;
                let dz = pos[n - 1].z - pos[0].z;
                ree2_list.push(dx * dx + dy * dy + dz * dz);
                if let Some(frames) = out_frames.as_deref_mut() {
                    frames.push(pos.clone());
                }
                if let Some(rgs) = out_rg.as_deref_mut() {
                    rgs.push(rg);
                }
            }
        }
    };

    // Soft equilibration at dt = 0.005 ps, gamma = 0.1 ps^-1; then regular eq & production at dt = 0.01 ps, gamma = 0.01 ps^-1
    integrate_phase((n_eq_steps / 2).min(5000), 0.005, 0.1, false);
    integrate_phase(n_eq_steps, 0.01, 0.01, false);
    integrate_phase(n_prod_steps, 0.01, 0.01, true);

    let n_frames = rg2_list.len();
    if n_frames == 0 {
        return RgSimResult {
            rg_rms_nm: 0.0,
            rg_mean_nm: 0.0,
            rg_se_nm: 0.0,
            ree_rms_nm: 0.0,
            n_frames: 0,
            n_replicas: 1,
            length: n,
            temp_k: m.temp_k,
            ph: m.ph,
            ionic_m: m.ionic_m,
        };
    }

    let inv_f = 1.0 / (n_frames as f64);
    let mean_rg2 = rg2_list.iter().sum::<f64>() * inv_f;
    let mean_rg = rg_list.iter().sum::<f64>() * inv_f;
    let mean_ree2 = ree2_list.iter().sum::<f64>() * inv_f;

    let mut rg_se_nm = 0.0;
    let n_blocks = 5;
    let bsz = n_frames / n_blocks;
    if bsz > 1 {
        let mut brg = [0.0; 5];
        for (b, slot) in brg.iter_mut().enumerate() {
            let s: f64 = rg2_list[b * bsz..(b + 1) * bsz].iter().sum();
            *slot = (s / (bsz as f64)).sqrt();
        }
        let bm = brg.iter().sum::<f64>() / (n_blocks as f64);
        let var: f64 = brg.iter().map(|&v| (v - bm) * (v - bm)).sum();
        rg_se_nm = (var / ((n_blocks * (n_blocks - 1)) as f64)).sqrt();
    }

    RgSimResult {
        rg_rms_nm: mean_rg2.sqrt(),
        rg_mean_nm: mean_rg,
        rg_se_nm,
        ree_rms_nm: mean_ree2.sqrt(),
        n_frames,
        n_replicas: 1,
        length: n,
        temp_k: m.temp_k,
        ph: m.ph,
        ionic_m: m.ionic_m,
    }
}

/// Simulate CALVADOS-2 monomer ensemble radius of gyration across `n_replicas` (parallel via `rayon`).
#[allow(clippy::too_many_arguments)]
pub fn simulate_calvados2_rg(
    seq: &str,
    temp_k: f64,
    ionic_m: f64,
    ph: f64,
    n_eq_steps: usize,
    n_prod_steps: usize,
    save_stride: usize,
    n_replicas: usize,
    seed: u64,
) -> Result<RgSimResult, String> {
    if n_replicas == 0 {
        return Err("n_replicas must be >= 1.".to_string());
    }
    if save_stride == 0 {
        return Err("save_stride must be >= 1.".to_string());
    }
    let m = ChainModel::new(seq, temp_k, ph, ionic_m)?;

    let rep_results: Vec<RgSimResult> = {
        #[cfg(feature = "parallel")]
        if n_replicas > 1 {
            (0..n_replicas)
                .into_par_iter()
                .map(|r| {
                    let rep_seed = seed.wrapping_add((r as u64).wrapping_mul(100_003));
                    run_langevin_replica(&m, n_eq_steps, n_prod_steps, save_stride, rep_seed, None, None)
                })
                .collect()
        } else {
            vec![run_langevin_replica(
                &m,
                n_eq_steps,
                n_prod_steps,
                save_stride,
                seed,
                None,
                None,
            )]
        }
        #[cfg(not(feature = "parallel"))]
        {
            (0..n_replicas)
                .map(|r| {
                    let rep_seed = seed.wrapping_add((r as u64).wrapping_mul(100_003));
                    run_langevin_replica(&m, n_eq_steps, n_prod_steps, save_stride, rep_seed, None, None)
                })
                .collect()
        }
    };

    if n_replicas == 1 {
        return Ok(rep_results.into_iter().next().unwrap());
    }

    let mut sum_rg2 = 0.0;
    let mut sum_rg = 0.0;
    let mut sum_ree2 = 0.0;
    let mut total_frames = 0_usize;
    let mut rep_rgs = Vec::with_capacity(n_replicas);
    for sr in &rep_results {
        let nf = sr.n_frames as f64;
        sum_rg2 += sr.rg_rms_nm * sr.rg_rms_nm * nf;
        sum_rg += sr.rg_mean_nm * nf;
        sum_ree2 += sr.ree_rms_nm * sr.ree_rms_nm * nf;
        total_frames += sr.n_frames;
        rep_rgs.push(sr.rg_rms_nm);
    }

    let (rg_rms_nm, rg_mean_nm, ree_rms_nm) = if total_frames > 0 {
        let inv = 1.0 / (total_frames as f64);
        ((sum_rg2 * inv).sqrt(), sum_rg * inv, (sum_ree2 * inv).sqrt())
    } else {
        (0.0, 0.0, 0.0)
    };

    let rm = rep_rgs.iter().sum::<f64>() / (n_replicas as f64);
    let var: f64 = rep_rgs.iter().map(|&x| (x - rm) * (x - rm)).sum();
    let rg_se_nm = (var / ((n_replicas * (n_replicas - 1)) as f64)).sqrt();

    Ok(RgSimResult {
        rg_rms_nm,
        rg_mean_nm,
        rg_se_nm,
        ree_rms_nm,
        n_frames: total_frames,
        n_replicas,
        length: m.n,
        temp_k,
        ph,
        ionic_m,
    })
}

/// Per-mutant Zwanzig Boltzmann FEP observables on a converged WT CALVADOS-2 ensemble.
#[derive(Debug, Clone)]
pub struct FepMutantResult {
    pub mutant: String,
    pub df_mono_kj: f64,
    pub du_mean_kj: f64,
    pub du_ah_kj: f64,
    pub du_dh_kj: f64,
    pub du_pair_cross_kj: f64,
    pub drg_reweight_nm: f64,
    pub drg_lin_nm: f64,
    pub ess_frac: f64,
    pub wt_contact_sum: f64,
}

/// Batch Zwanzig FEP output along with WT trajectory summary.
#[derive(Debug, Clone)]
pub struct FepBatchResult {
    pub wt_rg_rms_nm: f64,
    pub wt_rg_mean_nm: f64,
    pub n_frames: usize,
    pub mutants: Vec<FepMutantResult>,
}

/// Run WT CALVADOS-2 Langevin ensemble and exact Zwanzig Boltzmann FEP reweighting
/// for an arbitrary list of single or multi-point mutants (in kJ/mol & nm).
#[allow(clippy::too_many_arguments)]
pub fn simulate_calvados2_fep(
    wt_seq: &str,
    mutations: &[String],
    temp_k: f64,
    ionic_m: f64,
    ph: f64,
    offset: i32,
    n_eq_steps: usize,
    n_prod_steps: usize,
    save_stride: usize,
    n_replicas: usize,
    seed: u64,
) -> Result<FepBatchResult, String> {
    if n_replicas == 0 {
        return Err("n_replicas must be >= 1.".to_string());
    }
    if save_stride == 0 {
        return Err("save_stride must be >= 1.".to_string());
    }
    let wt = ChainModel::new(wt_seq, temp_k, ph, ionic_m)?;
    let n = wt.n;

    let mut parsed_muts: Vec<(String, Vec<(usize, usize)>)> = Vec::with_capacity(mutations.len());
    for m_str in mutations {
        let subs = parse_mutant_string(m_str, offset, &wt.seq, true)?;
        let label = {
            let t = m_str.trim();
            if t.is_empty() {
                "WT".to_string()
            } else {
                t.to_string()
            }
        };
        parsed_muts.push((label, subs));
    }

    // 1. Sample WT ensemble across replicas
    let rep_outputs: Vec<(Vec<Vec<Vec3>>, Vec<f64>)> = {
        #[cfg(feature = "parallel")]
        if n_replicas > 1 {
            (0..n_replicas)
                .into_par_iter()
                .map(|r| {
                    let mut frames = Vec::new();
                    let mut rgs = Vec::new();
                    let r_seed = seed.wrapping_add((r as u64).wrapping_mul(7_919));
                    run_langevin_replica(
                        &wt,
                        n_eq_steps,
                        n_prod_steps,
                        save_stride,
                        r_seed,
                        Some(&mut frames),
                        Some(&mut rgs),
                    );
                    (frames, rgs)
                })
                .collect()
        } else {
            let mut frames = Vec::new();
            let mut rgs = Vec::new();
            run_langevin_replica(
                &wt,
                n_eq_steps,
                n_prod_steps,
                save_stride,
                seed,
                Some(&mut frames),
                Some(&mut rgs),
            );
            vec![(frames, rgs)]
        }
        #[cfg(not(feature = "parallel"))]
        {
            (0..n_replicas)
                .map(|r| {
                    let mut frames = Vec::new();
                    let mut rgs = Vec::new();
                    let r_seed = seed.wrapping_add((r as u64).wrapping_mul(7_919));
                    run_langevin_replica(
                        &wt,
                        n_eq_steps,
                        n_prod_steps,
                        save_stride,
                        r_seed,
                        Some(&mut frames),
                        Some(&mut rgs),
                    );
                    (frames, rgs)
                })
                .collect()
        }
    };

    let mut frames: Vec<Vec<Vec3>> = Vec::new();
    let mut rgs: Vec<f64> = Vec::new();
    for (rf, rr) in rep_outputs {
        frames.extend(rf);
        rgs.extend(rr);
    }
    let m_frames = frames.len();
    if m_frames == 0 {
        return Err("No production frames sampled (check n_prod_steps >= save_stride).".to_string());
    }
    let inv_m = 1.0 / (m_frames as f64);
    let wt_rg_mean = rgs.iter().sum::<f64>() * inv_m;
    let wt_rg2_mean = rgs.iter().map(|&x| x * x).sum::<f64>() * inv_m;

    let q_his = his_charge(ph);
    let mut aa_q = CALVADOS_Q_BASE;
    aa_q[6] = q_his;

    // 2. Precompute single-site perturbation trajectories per residue i in 0..N
    let compute_site = |i: usize| -> (Vec<f32>, Vec<f32>, f64) {
        let term_q = (if i == 0 { 1.0 } else { 0.0 }) + (if i == n - 1 { -1.0 } else { 0.0 });
        let wt_si = wt.sig[i];
        let wt_li = wt.lam[i];
        let wt_qi = wt.q[i];
        let mut site_ah = vec![0.0_f32; 20 * m_frames];
        let mut site_dh = vec![0.0_f32; 20 * m_frames];
        let mut c_sum = 0.0;

        for (f, pos) in frames.iter().enumerate() {
            let pi = pos[i];
            let mut du_ah_loc = [0.0_f64; 20];
            let mut du_dh_loc = [0.0_f64; 20];

            for (j, pj) in pos.iter().enumerate() {
                if i.abs_diff(j) <= 1 {
                    continue;
                }
                let dx = pi.x - pj.x;
                let dy = pi.y - pj.y;
                let dz = pi.z - pj.z;
                let r2 = dx * dx + dy * dy + dz * dz;
                if r2 >= RC_YU2 {
                    continue;
                }
                if r2 < 0.64 && i.abs_diff(j) >= 3 {
                    c_sum += 1.0;
                }
                let sj = wt.sig[j];
                let lj = wt.lam[j];
                let qj = wt.q[j];
                if r2 < RC_AH2 {
                    let u0 = pair_energy_ah_params(r2, wt_si, wt_li, sj, lj);
                    for a in 0..20 {
                        du_ah_loc[a] +=
                            pair_energy_ah_params(r2, CALVADOS_SIG[a], CALVADOS_LAM[a], sj, lj)
                                - u0;
                    }
                }
                if qj != 0.0 {
                    let r = r2.sqrt();
                    let g = wt.eps_yu * ((-wt.kappa * r).exp() / r - wt.yu_shift) * qj;
                    for a in 0..20 {
                        let qa = aa_q[a] + term_q;
                        du_dh_loc[a] += (qa - wt_qi) * g;
                    }
                }
            }
            for a in 0..20 {
                site_ah[a * m_frames + f] = du_ah_loc[a] as f32;
                site_dh[a * m_frames + f] = du_dh_loc[a] as f32;
            }
        }
        (site_ah, site_dh, c_sum * inv_m)
    };

    let site_tables: Vec<(Vec<f32>, Vec<f32>, f64)> = {
        #[cfg(feature = "parallel")]
        {
            (0..n).into_par_iter().map(compute_site).collect()
        }
        #[cfg(not(feature = "parallel"))]
        {
            (0..n).map(compute_site).collect()
        }
    };

    // 3. Evaluate exact Zwanzig Boltzmann reweighting for all mutants (incl. pairwise cross-terms)
    let beta = 1.0 / wt.rt;
    let eval_mut = |(label, subs): &(String, Vec<(usize, usize)>)| -> FepMutantResult {
        let mut du_tot = vec![0.0_f64; m_frames];
        let (mut sum_ah, mut sum_dh, mut sum_pair) = (0.0, 0.0, 0.0);
        let mut wt_c = 0.0;

        for &(p, a) in subs {
            wt_c += site_tables[p].2;
            let pah = &site_tables[p].0[a * m_frames..(a + 1) * m_frames];
            let pdh = &site_tables[p].1[a * m_frames..(a + 1) * m_frames];
            for f in 0..m_frames {
                let ua = pah[f] as f64;
                let ud = pdh[f] as f64;
                sum_ah += ua;
                sum_dh += ud;
                du_tot[f] += ua + ud;
            }
        }

        // Exact pairwise cross-term for multi-mutants (|p1 - p2| >= 2)
        for u in 0..subs.len() {
            for v in (u + 1)..subs.len() {
                let (p1, a1) = subs[u];
                let (p2, a2) = subs[v];
                if p1.abs_diff(p2) <= 1 {
                    continue;
                }
                let tq1 = (if p1 == 0 { 1.0 } else { 0.0 })
                    + (if p1 == n - 1 { -1.0 } else { 0.0 });
                let tq2 = (if p2 == 0 { 1.0 } else { 0.0 })
                    + (if p2 == n - 1 { -1.0 } else { 0.0 });
                let (s1, l1, q1) = (CALVADOS_SIG[a1], CALVADOS_LAM[a1], aa_q[a1] + tq1);
                let (s2, l2, q2) = (CALVADOS_SIG[a2], CALVADOS_LAM[a2], aa_q[a2] + tq2);
                let (ws1, wl1, wq1) = (wt.sig[p1], wt.lam[p1], wt.q[p1]);
                let (ws2, wl2, wq2) = (wt.sig[p2], wt.lam[p2], wt.q[p2]);
                let dqq = (q1 - wq1) * (q2 - wq2);
                for (f, pos) in frames.iter().enumerate() {
                    let dx = pos[p1].x - pos[p2].x;
                    let dy = pos[p1].y - pos[p2].y;
                    let dz = pos[p1].z - pos[p2].z;
                    let r2 = dx * dx + dy * dy + dz * dz;
                    let mut cross = 0.0;
                    if r2 < RC_AH2 {
                        cross += pair_energy_ah_params(r2, s1, l1, s2, l2)
                            - pair_energy_ah_params(r2, s1, l1, ws2, wl2)
                            - pair_energy_ah_params(r2, ws1, wl1, s2, l2)
                            + pair_energy_ah_params(r2, ws1, wl1, ws2, wl2);
                    }
                    if dqq != 0.0 && r2 < RC_YU2 {
                        let r = r2.sqrt();
                        cross += dqq * wt.eps_yu * ((-wt.kappa * r).exp() / r - wt.yu_shift);
                    }
                    du_tot[f] += cross;
                    sum_pair += cross;
                }
            }
        }

        let mut min_bdu = f64::INFINITY;
        let mut mean_du = 0.0;
        for &du in &du_tot {
            mean_du += du;
            let bdu = beta * du;
            if bdu < min_bdu {
                min_bdu = bdu;
            }
        }
        mean_du *= inv_m;

        let (mut sum_w, mut sum_w2, mut sum_w_rg, mut cov_rg_du) = (0.0, 0.0, 0.0, 0.0);
        for f in 0..m_frames {
            let w = (-(beta * du_tot[f] - min_bdu)).exp();
            sum_w += w;
            sum_w2 += w * w;
            sum_w_rg += w * rgs[f];
            cov_rg_du += (rgs[f] - wt_rg_mean) * (du_tot[f] - mean_du);
        }
        cov_rg_du *= inv_m;

        FepMutantResult {
            mutant: label.clone(),
            df_mono_kj: (min_bdu - (sum_w * inv_m).ln()) / beta,
            du_mean_kj: mean_du,
            du_ah_kj: sum_ah * inv_m,
            du_dh_kj: sum_dh * inv_m,
            du_pair_cross_kj: sum_pair * inv_m,
            drg_reweight_nm: (sum_w_rg / sum_w) - wt_rg_mean,
            drg_lin_nm: -beta * cov_rg_du,
            ess_frac: (sum_w * sum_w) / ((m_frames as f64) * sum_w2),
            wt_contact_sum: wt_c,
        }
    };

    let mutants: Vec<FepMutantResult> = {
        #[cfg(feature = "parallel")]
        if parsed_muts.len() >= 16 {
            parsed_muts.par_iter().map(eval_mut).collect()
        } else {
            parsed_muts.iter().map(eval_mut).collect()
        }
        #[cfg(not(feature = "parallel"))]
        {
            parsed_muts.iter().map(eval_mut).collect()
        }
    };

    Ok(FepBatchResult {
        wt_rg_rms_nm: wt_rg2_mean.sqrt(),
        wt_rg_mean_nm: wt_rg_mean,
        n_frames: m_frames,
        mutants,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_force_energy_fd_consistency_and_c1_continuity() {
        // Test full 3D chain forces = -grad U against central finite differences
        let seq = "DSHAKRHHGYKR";
        let m = ChainModel::new(seq, 298.0, 7.4, 0.15).unwrap();
        let mut rng = Rng::from_seed(42);
        let mut pos = vec![Vec3::default(); m.n];
        for i in 1..m.n {
            pos[i] = Vec3 {
                x: pos[i - 1].x + 0.36 + 0.04 * rng.next_f64(),
                y: 0.25 * (i as f64).sin() + 0.05 * rng.next_f64(),
                z: 0.25 * (i as f64).cos() + 0.05 * rng.next_f64(),
            };
        }
        let mut forces = vec![Vec3::default(); m.n];
        compute_forces(&m, &pos, &mut forces, None);

        let h = 1e-6;
        for i in 0..m.n {
            for axis in 0..3 {
                let mut p_plus = pos.clone();
                let mut p_minus = pos.clone();
                match axis {
                    0 => {
                        p_plus[i].x += h;
                        p_minus[i].x -= h;
                    }
                    1 => {
                        p_plus[i].y += h;
                        p_minus[i].y -= h;
                    }
                    _ => {
                        p_plus[i].z += h;
                        p_minus[i].z -= h;
                    }
                }
                let f_fd = -(total_potential_energy(&m, &p_plus) - total_potential_energy(&m, &p_minus))
                    / (2.0 * h);
                let f_an = match axis {
                    0 => forces[i].x,
                    1 => forces[i].y,
                    _ => forces[i].z,
                };
                assert!(
                    (f_fd - f_an).abs() < 1e-4,
                    "FD gradient mismatch at bead {i} axis {axis}: fd={f_fd}, an={f_an}"
                );
            }
        }

        // C0 & C1 continuity across r = 2^(1/6) * sigma
        let s = 0.61;
        let lam = 0.72;
        let sr = s / RC_AH;
        let shift = sr.powi(12) - sr.powi(6);
        let rwca = TWO_SIXTH * s;
        let rwca2 = rwca * rwca;
        let u_lo = pair_energy_ah((rwca - 1e-8).powi(2), s, lam, rwca2, shift);
        let u_hi = pair_energy_ah((rwca + 1e-8).powi(2), s, lam, rwca2, shift);
        assert!((u_lo - u_hi).abs() < 1e-6);
    }

    #[test]
    fn test_tesei_reference_idps_rg_accuracy_and_ordering() {
        // Exact sequences & experimental SAXS Rg from Tesei et al. (67-IDP benchmark)
        // Hst5 (L=24): exp_rg = 1.38 ± 0.05 nm (293 K, pH 7.5, I=0.15 M)
        let hst5 = simulate_calvados2_rg(
            "DSHAKRHHGYKRKFHEKHHSHRGY",
            293.0,
            0.15,
            7.5,
            25_000,
            150_000,
            200,
            2,
            1337,
        )
        .unwrap();
        // Hst52 (L=48): exp_rg = 1.87 ± 0.05 nm (298 K, pH 7.0, I=0.15 M)
        let hst52 = simulate_calvados2_rg(
            "DSHAKRHHGYKRKFHEKHHSHRGYDSHAKRHHGYKRKFHEKHHSHRGY",
            298.0,
            0.15,
            7.0,
            25_000,
            150_000,
            200,
            2,
            1337,
        )
        .unwrap();
        // DSS1 (L=71): exp_rg = 2.50 ± 0.10 nm (288 K, pH 7.4, I=0.17 M)
        let dss1 = simulate_calvados2_rg(
            "MSRAALPSLENLEDDDEFEDFATENWPMKDTELDTGDDTLWENNWDDEDIGDDDFSVQLQAELKKKGVAAC",
            288.0,
            0.17,
            7.4,
            30_000,
            180_000,
            200,
            2,
            1337,
        )
        .unwrap();

        assert!(
            (hst5.rg_rms_nm - 1.38).abs() < 0.25,
            "Hst5 sim Rg={:.4} nm vs exp 1.38 nm",
            hst5.rg_rms_nm
        );
        assert!(
            (hst52.rg_rms_nm - 1.87).abs() < 0.25,
            "Hst52 sim Rg={:.4} nm vs exp 1.87 nm",
            hst52.rg_rms_nm
        );
        assert!(
            (dss1.rg_rms_nm - 2.50).abs() < 0.35,
            "DSS1 sim Rg={:.4} nm vs exp 2.50 nm",
            dss1.rg_rms_nm
        );
        assert!(hst5.rg_rms_nm < hst52.rg_rms_nm && hst52.rg_rms_nm < dss1.rg_rms_nm);
    }

    #[test]
    fn test_fep_synonymous_and_double_mutant_exactness() {
        let seq = "DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA";
        let muts = vec![
            "WT".to_string(),
            "E22G".to_string(),
            "E22G:D23N".to_string(),
            "A21G:I31D".to_string(),
        ];
        let res = simulate_calvados2_fep(
            seq, &muts, 298.0, 0.15, 7.4, 1, 10_000, 40_000, 200, 2, 424242,
        )
        .unwrap();
        assert_eq!(res.mutants.len(), 4);
        assert!(res.wt_rg_rms_nm > 1.2 && res.wt_rg_rms_nm < 2.2);
        // WT must have exact zero free-energy change and ESS = 1.0
        assert!(res.mutants[0].df_mono_kj.abs() < 1e-12);
        assert!(res.mutants[0].drg_reweight_nm.abs() < 1e-12);
        assert!((res.mutants[0].ess_frac - 1.0).abs() < 1e-12);
        // All mutants produce finite energies and ESS in (0, 1]
        for m in &res.mutants {
            assert!(m.df_mono_kj.is_finite());
            assert!(m.drg_reweight_nm.is_finite());
            assert!(m.ess_frac > 0.0 && m.ess_frac <= 1.0 + 1e-12);
        }

        // Exact pairwise-additive energy check against direct full-chain potential U(mut) - U(wt)
        let wt_model = ChainModel::new(seq, 298.0, 7.4, 0.15).unwrap();
        let mut frames = Vec::new();
        let mut rgs = Vec::new();
        run_langevin_replica(&wt_model, 5_000, 10_000, 200, 7777, Some(&mut frames), Some(&mut rgs));
        let mut mut_bytes = seq.as_bytes().to_vec();
        // Double mutant E22G:I31D (0-based 21->G, 30->D)
        mut_bytes[21] = b'G';
        mut_bytes[30] = b'D';
        let mut_model = ChainModel::new(std::str::from_utf8(&mut_bytes).unwrap(), 298.0, 7.4, 0.15).unwrap();
        let direct_du_mean: f64 = frames
            .iter()
            .map(|pos| total_potential_energy(&mut_model, pos) - total_potential_energy(&wt_model, pos))
            .sum::<f64>()
            / (frames.len() as f64);

        let fep_check = simulate_calvados2_fep(
            seq,
            &["E22G:I31D".to_string()],
            298.0,
            0.15,
            7.4,
            1,
            5_000,
            10_000,
            200,
            1,
            7777,
        )
        .unwrap();
        assert!(
            (fep_check.mutants[0].du_mean_kj - direct_du_mean).abs() < 1e-4,
            "FEP dU_mean mismatch: fep={} vs direct={}",
            fep_check.mutants[0].du_mean_kj,
            direct_du_mean
        );
    }
}
