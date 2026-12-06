#![forbid(unsafe_code)]
//! Audited pre-DMS physical-chemistry scales and CALVADOS-2 residue tables for ThermoIDP.
//!
//! All amino-acid scales are drawn strictly from published primary literature (1978-1999)
//! plus CALVADOS-2 monomeric IDP parameters (Tesei & Lindorff-Larsen, 2023) and TOP-IDP
//! disorder propensities (Campen et al., 2008). Zero DMS labels or fitted parameters are used.

/// Thermal energy R * 298 K in kcal/mol (`8.3145 * 298 / 4184`).
pub const RT_KCAL: f64 = 0.592_186_8;

/// Gouy-Chapman anionic membrane electrostatic stabilization per +1 charge (-25 mV surface potential).
pub const G_MEM_ANIONIC_KCAL: f64 = -0.58;

/// Canonical 20 amino acids in alphabetical one-letter order (index `0..20`).
pub const AA20: [u8; 20] = *b"ACDEFGHIKLMNPQRSTVWY";

/// Wimley, Creamer & White (1996, Biochemistry 35:5109; White Lab UC Irvine)
/// water -> n-octanol whole-residue transfer free energies (kcal/mol, pH 7.4).
pub const WW_OCT: [f64; 20] = [
    0.50,  // A
    -0.02, // C
    3.64,  // D
    3.63,  // E
    -1.71, // F
    1.15,  // G
    0.11,  // H
    -1.12, // I
    2.80,  // K
    -1.25, // L
    -0.67, // M
    0.85,  // N
    0.14,  // P
    0.77,  // Q
    1.81,  // R
    0.46,  // S
    0.25,  // T
    -0.46, // V
    -2.09, // W
    -0.71, // Y
];

/// Wimley & White (1996, Nat. Struct. Biol. 3:842; White Lab UC Irvine)
/// water -> POPC bilayer interface transfer free energies (kcal/mol, pH 7.4).
pub const WW_IF: [f64; 20] = [
    0.17,  // A
    -0.24, // C
    1.23,  // D
    2.02,  // E
    -1.13, // F
    0.01,  // G
    0.17,  // H
    -0.31, // I
    0.99,  // K
    -0.56, // L
    -0.23, // M
    0.42,  // N
    0.45,  // P
    0.58,  // Q
    0.81,  // R
    0.13,  // S
    0.14,  // T
    0.07,  // V
    -1.85, // W
    -0.94, // Y
];

/// Pace & Scholtz (1998, Biophys. J. 75:422) experimental alpha-helix propensity (kcal/mol; Ala=0, Pro=3.16).
pub const PACE_HELIX: [f64; 20] = [
    0.00, // A
    0.68, // C
    0.69, // D
    0.40, // E
    0.54, // F
    1.00, // G
    0.61, // H
    0.41, // I
    0.26, // K
    0.21, // L
    0.24, // M
    0.65, // N
    3.16, // P
    0.39, // Q
    0.21, // R
    0.50, // S
    0.66, // T
    0.61, // V
    0.49, // W
    0.53, // Y
];

/// Chou & Fasman (1978, Adv. Enzymol. 47:45) globular-PDB beta-sheet propensity P_beta.
pub const CF_BETA: [f64; 20] = [
    0.83, // A
    1.19, // C
    0.54, // D
    0.37, // E
    1.38, // F
    0.75, // G
    0.87, // H
    1.60, // I
    0.74, // K
    1.30, // L
    1.05, // M
    0.89, // N
    0.55, // P
    1.10, // Q
    0.93, // R
    0.75, // S
    1.19, // T
    1.70, // V
    1.37, // W
    1.47, // Y
];

/// Chou & Fasman (1978, Adv. Enzymol. 47:45) globular-PDB alpha-helix propensity P_alpha.
pub const CF_ALPHA: [f64; 20] = [
    1.42, // A
    0.70, // C
    1.01, // D
    1.51, // E
    1.13, // F
    0.57, // G
    1.00, // H
    1.08, // I
    1.14, // K
    1.21, // L
    1.45, // M
    0.67, // N
    0.57, // P
    1.11, // Q
    0.98, // R
    0.77, // S
    0.83, // T
    1.06, // V
    1.08, // W
    0.69, // Y
];

/// Kyte & Doolittle (1982, J. Mol. Biol. 157:105) hydropathy index.
pub const KD_HYDRO: [f64; 20] = [
    1.8,  // A
    2.5,  // C
    -3.5, // D
    -3.5, // E
    2.8,  // F
    -0.4, // G
    -3.2, // H
    4.5,  // I
    -3.9, // K
    3.8,  // L
    1.9,  // M
    -3.5, // N
    -1.6, // P
    -3.5, // Q
    -4.5, // R
    -0.8, // S
    -0.7, // T
    4.2,  // V
    -0.9, // W
    -1.3, // Y
];

/// CALVADOS-2 residue stickiness lambda (Tesei & Lindorff-Larsen, Open Res. Europe 2023).
pub const CALVADOS_LAM: [f64; 20] = [
    0.274_329_796_904, // A
    0.561_543_509_914, // C
    0.041_604_048_061, // D
    0.000_693_546_096, // E
    0.867_235_898_206, // F
    0.705_884_373_367, // G
    0.466_366_729_056, // H
    0.542_362_361_067, // I
    0.179_021_173_899, // K
    0.644_000_500_778, // L
    0.530_848_113_434, // M
    0.425_585_900_979, // N
    0.359_312_657_636, // P
    0.393_431_855_106, // Q
    0.730_762_476_752, // R
    0.462_541_681_161, // S
    0.371_316_297_627, // T
    0.208_376_960_817, // V
    0.989_376_474_037, // W
    0.977_461_144_934, // Y
];

/// CALVADOS-2 bead diameter sigma in nm (Tesei & Lindorff-Larsen, Open Res. Europe 2023).
pub const CALVADOS_SIG: [f64; 20] = [
    0.504, // A
    0.548, // C
    0.558, // D
    0.592, // E
    0.636, // F
    0.450, // G
    0.608, // H
    0.618, // I
    0.636, // K
    0.618, // L
    0.618, // M
    0.568, // N
    0.556, // P
    0.602, // Q
    0.656, // R
    0.518, // S
    0.562, // T
    0.586, // V
    0.678, // W
    0.646, // Y
];

/// CALVADOS-2 residue molecular weight in Da (g/mol).
pub const CALVADOS_MW: [f64; 20] = [
    71.07,  // A
    103.14, // C
    115.09, // D
    129.11, // E
    147.18, // F
    57.05,  // G
    137.14, // H
    113.16, // I
    128.17, // K
    113.16, // L
    131.20, // M
    114.10, // N
    97.12,  // P
    128.13, // Q
    156.19, // R
    87.08,  // S
    101.11, // T
    99.13,  // V
    186.22, // W
    163.18, // Y
];

/// Base residue charge (excluding pH-dependent His protonation and terminal +1/-1).
pub const CALVADOS_Q_BASE: [f64; 20] = [
    0.0,  // A
    0.0,  // C
    -1.0, // D
    -1.0, // E
    0.0,  // F
    0.0,  // G
    0.0,  // H (computed via Henderson-Hasselbalch at given pH)
    0.0,  // I
    1.0,  // K
    0.0,  // L
    0.0,  // M
    0.0,  // N
    0.0,  // P
    0.0,  // Q
    1.0,  // R
    0.0,  // S
    0.0,  // T
    0.0,  // V
    0.0,  // W
    0.0,  // Y
];

/// Campen et al. (2008, Protein Pept. Lett. 15:956) TOP-IDP disorder propensity scale.
#[allow(clippy::approx_constant)]
pub const TOP_IDP: [f64; 20] = [
    0.060,  // A
    0.020,  // C
    0.192,  // D
    0.736,  // E
    -0.697, // F
    0.166,  // G
    0.303,  // H
    -0.486, // I
    0.586,  // K
    -0.326, // L
    -0.397, // M
    0.007,  // N
    0.987,  // P
    0.318,  // Q
    0.180,  // R
    0.341,  // S
    0.059,  // T
    -0.121, // V
    -0.884, // W
    -0.510, // Y
];

/// Proline indicator (1.0 for P at index 12, else 0.0).
pub const IS_PRO: [f64; 20] = [
    0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
    0.0,
];

/// Aromatic indicator (F, W, Y).
pub const IS_AROM: [i32; 20] = [
    0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1,
];

/// Proline/Glycine breaker indicator (G, P).
pub const IS_PRO_GLY: [i32; 20] = [
    0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0,
];

/// Exact Debye-Huckel in-register parallel cross-beta stacking repulsion (kcal/mol)
/// at d_beta = 0.48 nm, l_B = 0.7155 nm, kappa = 1.274 nm^-1 (298 K, 0.15 M NaCl).
#[inline]
pub fn u_stack_kcal() -> f64 {
    2.0 * 0.7155 * RT_KCAL / 0.48 * (-1.274_f64 * 0.48).exp()
}

/// Henderson-Hasselbalch histidine protonation fraction at given pH (pKa = 6.0).
#[inline]
pub fn his_charge(ph: f64) -> f64 {
    1.0 / (1.0 + 10.0_f64.powf(ph - 6.0))
}

/// Physiological pH 7.4 charge table matching `CALVADOS_Q`.
#[inline]
pub fn calvados_q_ph74() -> [f64; 20] {
    let mut q = CALVADOS_Q_BASE;
    q[6] = his_charge(7.4); // H = index 6
    q
}

/// Absolute charge table at pH 7.4.
#[inline]
pub fn calvados_abs_q_ph74() -> [f64; 20] {
    let q = calvados_q_ph74();
    let mut aq = [0.0; 20];
    for i in 0..20 {
        aq[i] = q[i].abs();
    }
    aq
}

/// Backbone-referenced side-chain octanol transfer free energy (`WW_OCT - WW_OCT['G']`).
#[inline]
pub fn ww_sc() -> [f64; 20] {
    let g_oct = WW_OCT[5]; // G = index 5 (1.15)
    let mut out = [0.0; 20];
    for i in 0..20 {
        out[i] = WW_OCT[i] - g_oct;
    }
    out
}

/// Dry-core hydropathy in ~kcal/mol (`-0.5 * KD_HYDRO`).
#[inline]
pub fn kd_kcal() -> [f64; 20] {
    let mut out = [0.0; 20];
    for i in 0..20 {
        out[i] = -0.5 * KD_HYDRO[i];
    }
    out
}

/// Pure Chou-Fasman beta conformational free energy `-RT * ln(CF_BETA)` (without Pro penalty).
#[inline]
pub fn dg_beta_cf() -> [f64; 20] {
    let mut out = [0.0; 20];
    for i in 0..20 {
        out[i] = -RT_KCAL * CF_BETA[i].ln();
    }
    out
}

/// Conformational beta free energy `-RT * ln(CF_BETA) + 3.16 * IS_PRO`.
#[inline]
pub fn dg_beta() -> [f64; 20] {
    let mut out = [0.0; 20];
    for i in 0..20 {
        out[i] = -RT_KCAL * CF_BETA[i].ln() + 3.16 * IS_PRO[i];
    }
    out
}

/// Beta-vs-alpha conformational free energy `-RT * ln(CF_BETA / CF_ALPHA) + 3.16 * IS_PRO`.
#[inline]
pub fn dg_ba() -> [f64; 20] {
    let mut out = [0.0; 20];
    for i in 0..20 {
        out[i] = -RT_KCAL * (CF_BETA[i] / CF_ALPHA[i]).ln() + 3.16 * IS_PRO[i];
    }
    out
}

/// Zimm-Bragg poly-Ala referenced alpha-helix propensity (`PACE_HELIX - 0.40`).
#[inline]
pub fn dg_helix_abs() -> [f64; 20] {
    let mut out = [0.0; 20];
    for i in 0..20 {
        out[i] = PACE_HELIX[i] - 0.40;
    }
    out
}

/// Map an ASCII amino-acid byte (case-insensitive) to index `0..20`.
#[inline]
pub fn aa_to_idx(c: u8) -> Option<usize> {
    match c.to_ascii_uppercase() {
        b'A' => Some(0),
        b'C' => Some(1),
        b'D' => Some(2),
        b'E' => Some(3),
        b'F' => Some(4),
        b'G' => Some(5),
        b'H' => Some(6),
        b'I' => Some(7),
        b'K' => Some(8),
        b'L' => Some(9),
        b'M' => Some(10),
        b'N' => Some(11),
        b'P' => Some(12),
        b'Q' => Some(13),
        b'R' => Some(14),
        b'S' => Some(15),
        b'T' => Some(16),
        b'V' => Some(17),
        b'W' => Some(18),
        b'Y' => Some(19),
        _ => None,
    }
}

/// Strip FASTA header lines and whitespace, upper-case, and validate 20 canonical amino acids.
pub fn clean_sequence(seq: &str) -> Result<String, String> {
    let mut cleaned = String::with_capacity(seq.len());
    for line in seq.lines() {
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('>') {
            continue;
        }
        for ch in trimmed.chars() {
            if ch.is_whitespace() {
                continue;
            }
            let up = ch.to_ascii_uppercase();
            if !up.is_ascii() || aa_to_idx(up as u8).is_none() {
                return Err(format!(
                    "Sequence contains non-canonical amino acid symbol '{up}'. Expected 20 standard amino acids (ACDEFGHIKLMNPQRSTVWY)."
                ));
            }
            cleaned.push(up);
        }
    }
    if cleaned.is_empty() {
        return Err("Sequence is empty.".to_string());
    }
    Ok(cleaned)
}

/// Validate and convert an amino-acid sequence into `0..20` indices.
pub fn seq_to_idx(seq: &str) -> Result<Vec<usize>, String> {
    let cleaned = clean_sequence(seq)?;
    let mut out = Vec::with_capacity(cleaned.len());
    for b in cleaned.bytes() {
        let idx = aa_to_idx(b).ok_or_else(|| format!("Invalid amino acid '{}'.", b as char))?;
        out.push(idx);
    }
    Ok(out)
}

/// Built-in canonical amyloid / IDP benchmark presets (exact ProteinGym v1.3 target sequences).
#[derive(Debug, Clone, Copy)]
pub struct PresetProtein {
    pub key: &'static str,
    pub name: &'static str,
    pub dms_id: &'static str,
    pub sequence: &'static str,
    pub default_offset: i32,
    pub n_variants: usize,
    pub zs_additive_spearman: f64,
    pub zs_3macro_cg_spearman: f64,
}

pub const PRESET_A4: PresetProtein = PresetProtein {
    key: "A4_HUMAN",
    name: "Amyloid-beta 42 (APP 672-713)",
    dms_id: "A4_HUMAN_Seuma_2022",
    sequence: "DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA",
    default_offset: 1,
    n_variants: 14_811,
    zs_additive_spearman: 0.4055,
    zs_3macro_cg_spearman: 0.4747,
};

pub const PRESET_TADBP: PresetProtein = PresetProtein {
    key: "TADBP_HUMAN",
    name: "TDP-43 Low-Complexity Domain (267-414)",
    dms_id: "TADBP_HUMAN_Bolognesi_2019",
    sequence: "NRQLERSGRFGGNPGGFGNQGGFGNSRGGGAGLGNNQGSNMGGGMNFGAFSINPAMMAAAQAALQSSWGMMGMLASQQNQSGPSGNNQNQGNMQREPNQAFGSGNNSYSGSNSGAAIGWGSASNAGSGSGFNGGFGSSMDSKSSGWGM",
    default_offset: 267,
    n_variants: 1_196,
    zs_additive_spearman: -0.7145,
    zs_3macro_cg_spearman: -0.7241,
};

pub const PRESET_SYUA: PresetProtein = PresetProtein {
    key: "SYUA_HUMAN",
    name: "Alpha-Synuclein (1-140)",
    dms_id: "SYUA_HUMAN_Newberry_2020",
    sequence: "MDVYMKGLSKAKEGVVAAAEKTKQGVAEAAGKTKEGVLFVGSKTKEGVVHGVATVAEKTKEQVTNVGGAVVTGVTAVAQKTVEGAGSIAAATGYVKKDQLGKNEEGAPQEGILEDMPVDPDNEAFEMPSEEGFQDFEPEA",
    default_offset: 1,
    n_variants: 2_497,
    zs_additive_spearman: 0.4945,
    zs_3macro_cg_spearman: 0.5131,
};

pub const ALL_PRESETS: [PresetProtein; 3] = [PRESET_A4, PRESET_TADBP, PRESET_SYUA];

/// Resolve a preset by UniProt ID or common alias (case-insensitive).
pub fn get_preset(name: &str) -> Result<PresetProtein, String> {
    match name.trim().to_ascii_lowercase().as_str() {
        "a4" | "a4_human" | "abeta" | "abeta42" | "a4_human_seuma_2022" => Ok(PRESET_A4),
        "tadbp" | "tadbp_human" | "tdp43" | "tdp-43" | "tdp43_lcd" | "tadbp_human_bolognesi_2019" => {
            Ok(PRESET_TADBP)
        }
        "syua" | "syua_human" | "asyn" | "alpha-synuclein" | "alphasyn"
        | "syua_human_newberry_2020" => Ok(PRESET_SYUA),
        _ => Err(format!(
            "Unknown preset '{name}'. Available presets: A4_HUMAN, TADBP_HUMAN, SYUA_HUMAN."
        )),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_published_white_lab_tables() {
        assert_eq!(WW_OCT[aa_to_idx(b'F').unwrap()], -1.71);
        assert_eq!(WW_OCT[aa_to_idx(b'W').unwrap()], -2.09);
        assert_eq!(WW_OCT[aa_to_idx(b'Y').unwrap()], -0.71);
        assert_eq!(WW_OCT[aa_to_idx(b'G').unwrap()], 1.15);
        assert_eq!(WW_OCT[aa_to_idx(b'D').unwrap()], 3.64);
        assert_eq!(WW_OCT[aa_to_idx(b'E').unwrap()], 3.63);
        assert_eq!(WW_IF[aa_to_idx(b'F').unwrap()], -1.13);
        assert_eq!(WW_IF[aa_to_idx(b'W').unwrap()], -1.85);
        assert_eq!(WW_IF[aa_to_idx(b'Y').unwrap()], -0.94);
        assert_eq!(WW_IF[aa_to_idx(b'G').unwrap()], 0.01);
        assert_eq!(WW_IF[aa_to_idx(b'D').unwrap()], 1.23);
        assert_eq!(WW_IF[aa_to_idx(b'E').unwrap()], 2.02);
        assert_eq!(PACE_HELIX[aa_to_idx(b'A').unwrap()], 0.00);
        assert_eq!(PACE_HELIX[aa_to_idx(b'P').unwrap()], 3.16);
        assert!((u_stack_kcal() - 0.957_805_568_088_89).abs() < 1e-12);
    }

    #[test]
    fn test_presets_lengths() {
        assert_eq!(PRESET_A4.sequence.len(), 42);
        assert_eq!(PRESET_TADBP.sequence.len(), 148);
        assert_eq!(PRESET_SYUA.sequence.len(), 140);
    }
}
