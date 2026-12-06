#![forbid(unsafe_code)]
//! Strictly zero-shot orthogonal physics + pLM fusion utilities.
//!
//! Exact port of the ProteinGym v1.3 label-free fusion rules:
//! 1. `fuse_plm_scores`: ungated sequence-only fusion `std(plm) + weight * sign_factor * std(thermo)`.
//! 2. `fuse_af2_gated`: per-mutant AlphaFold2 pLDDT disorder-gated fusion (`AF2Mut_corr`)
//!    leaving folded core residues (`pLDDT >= plddt_cutoff`, incl. `>= 85`) bitwise untouched.

/// Fill non-finite values (`NaN`, `±inf`) with the median of finite values (or `0.0` if none).
pub fn fill_nan_with_median(values: &[f64]) -> Vec<f64> {
    let mut finite: Vec<f64> = values.iter().copied().filter(|v| v.is_finite()).collect();
    if finite.is_empty() {
        return vec![0.0; values.len()];
    }
    finite.sort_by(|a, b| a.total_cmp(b));
    let m = finite.len();
    let med = if m % 2 == 1 {
        finite[m / 2]
    } else {
        0.5 * (finite[m / 2 - 1] + finite[m / 2])
    };
    values
        .iter()
        .map(|&v| if v.is_finite() { v } else { med })
        .collect()
}

/// Population z-score `(x - mean) / std` (`ddof = 0`), returning zeros if `std <= 1e-12`.
pub fn zscore(values: &[f64]) -> Vec<f64> {
    let n = values.len();
    if n == 0 {
        return Vec::new();
    }
    let arr = fill_nan_with_median(values);
    let inv_n = 1.0 / (n as f64);
    let mean = arr.iter().sum::<f64>() * inv_n;
    let var = arr.iter().map(|&v| (v - mean) * (v - mean)).sum::<f64>() * inv_n;
    let std = var.sqrt();
    if std <= 1e-12 {
        return vec![0.0; n];
    }
    let inv_std = 1.0 / std;
    arr.into_iter().map(|v| (v - mean) * inv_std).collect()
}

/// Compute exact 1-based average ranks (identical to `scipy.stats.rankdata`).
pub fn average_ranks(values: &[f64]) -> Vec<f64> {
    let n = values.len();
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&a, &b| values[a].total_cmp(&values[b]));
    let mut ranks = vec![0.0; n];
    let mut i = 0;
    while i < n {
        let mut j = i + 1;
        let vi = values[order[i]];
        while j < n && values[order[j]] == vi {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + j - 1) as f64) + 1.0;
        for &idx in &order[i..j] {
            ranks[idx] = avg_rank;
        }
        i = j;
    }
    ranks
}

/// Exact Spearman rank correlation matching `scipy.stats.spearmanr`.
pub fn spearman_correlation(x: &[f64], y: &[f64]) -> Result<f64, String> {
    let n = x.len();
    if n != y.len() {
        return Err(format!("Length mismatch: len(x)={n} != len(y)={}", y.len()));
    }
    if n < 2 {
        return Ok(0.0);
    }
    let xf = fill_nan_with_median(x);
    let yf = fill_nan_with_median(y);
    let rx = average_ranks(&xf);
    let ry = average_ranks(&yf);
    let inv_n = 1.0 / (n as f64);
    let mx = rx.iter().sum::<f64>() * inv_n;
    let my = ry.iter().sum::<f64>() * inv_n;
    let mut num = 0.0;
    let mut dx2 = 0.0;
    let mut dy2 = 0.0;
    for i in 0..n {
        let da = rx[i] - mx;
        let db = ry[i] - my;
        num += da * db;
        dx2 += da * da;
        dy2 += db * db;
    }
    let denom = (dx2 * dy2).sqrt();
    if denom <= 0.0 {
        return Ok(0.0);
    }
    Ok((num / denom).clamp(-1.0, 1.0))
}

fn standardize_values(values: &[f64], method: &str) -> Result<Vec<f64>, String> {
    match method {
        "zscore" => Ok(zscore(values)),
        "rank" => Ok(zscore(&average_ranks(values))),
        "none" => Ok(values.to_vec()),
        _ => Err(format!(
            "Unknown standardize method '{method}'; expected 'zscore', 'rank', or 'none'."
        )),
    }
}

/// Zero-shot ungated orthogonal fusion of pLM/MSA scores with ThermoIDP scores.
pub fn fuse_plm_scores(
    plm_scores: &[f64],
    thermo_scores: &[f64],
    weight: f64,
    standardize: &str,
    sign_mode: &str,
) -> Result<Vec<f64>, String> {
    let n = plm_scores.len();
    if n != thermo_scores.len() {
        return Err(format!(
            "Length mismatch: len(plm_scores)={n} != len(thermo_scores)={}",
            thermo_scores.len()
        ));
    }
    if n == 0 {
        return Ok(Vec::new());
    }
    let plm_clean = fill_nan_with_median(plm_scores);
    let th_clean = fill_nan_with_median(thermo_scores);
    let zb = standardize_values(&plm_clean, standardize)?;
    let zt = standardize_values(&th_clean, standardize)?;

    let sign_factor = match sign_mode {
        "fixed_pos" => 1.0,
        "unsupervised_sign" => {
            let r_bt = spearman_correlation(&plm_clean, &th_clean)?;
            if r_bt >= 0.0 { 1.0 } else { -1.0 }
        }
        "unsupervised_corr" => spearman_correlation(&plm_clean, &th_clean)?,
        _ => {
            return Err(format!(
                "Unknown sign_mode '{sign_mode}'; expected 'fixed_pos', 'unsupervised_sign', or 'unsupervised_corr'."
            ));
        }
    };

    let coeff = weight * sign_factor;
    Ok(zb
        .iter()
        .zip(zt.iter())
        .map(|(&b, &t)| b + coeff * t)
        .collect())
}

/// Zero-shot AlphaFold2-pLDDT disorder-gated fusion (`AF2Mut_corr`).
#[allow(clippy::too_many_arguments)]
pub fn fuse_af2_gated(
    plm_scores: &[f64],
    thermo_scores: &[f64],
    plddt_scores: &[Option<f64>],
    alpha: f64,
    plddt_cutoff: f64,
    plddt_scale: f64,
    sign_mode: &str,
    gate_mode: &str,
    assay_plddt_cutoff: f64,
    missing_plddt_default: f64,
) -> Result<Vec<f64>, String> {
    let n = plm_scores.len();
    if n != thermo_scores.len() || n != plddt_scores.len() {
        return Err(format!(
            "Length mismatch: plm={n}, thermo={}, plddt={}",
            thermo_scores.len(),
            plddt_scores.len()
        ));
    }
    if plddt_scale <= 0.0 {
        return Err(format!("plddt_scale must be positive, got {plddt_scale}"));
    }
    if n == 0 {
        return Ok(Vec::new());
    }

    let plm_clean = fill_nan_with_median(plm_scores);
    let th_clean = fill_nan_with_median(thermo_scores);
    let zb = zscore(&plm_clean);
    let zt = zscore(&th_clean);

    let r_bt = spearman_correlation(&plm_clean, &th_clean)?;
    let sign_factor = match sign_mode {
        "unsupervised_corr" => r_bt,
        "unsupervised_sign" => {
            if r_bt >= 0.0 {
                1.0
            } else {
                -1.0
            }
        }
        "fixed_pos" => 1.0,
        _ => {
            return Err(format!(
                "Unknown sign_mode '{sign_mode}'; expected 'unsupervised_corr', 'unsupervised_sign', or 'fixed_pos'."
            ));
        }
    };

    let mut clean_plddt = Vec::with_capacity(n);
    let mut valid_count: usize = 0;
    let mut low_count: usize = 0;
    for opt_p in plddt_scores {
        match opt_p {
            Some(p) if p.is_finite() => {
                clean_plddt.push(*p);
                valid_count += 1;
                if *p < assay_plddt_cutoff {
                    low_count += 1;
                }
            }
            _ => {
                clean_plddt.push(missing_plddt_default);
            }
        }
    }

    let gates: Vec<f64> = match gate_mode {
        "per_mutant" => {
            let inv_scale = 1.0 / plddt_scale;
            clean_plddt
                .iter()
                .map(|&p| ((plddt_cutoff - p) * inv_scale).clamp(0.0, 1.0))
                .collect()
        }
        "assay" => {
            let g_val = if valid_count > 0 {
                (low_count as f64) / (valid_count as f64)
            } else {
                0.0
            };
            vec![g_val; n]
        }
        _ => {
            return Err(format!(
                "Unknown gate_mode '{gate_mode}'; expected 'per_mutant' or 'assay'."
            ));
        }
    };

    let coeff = alpha * sign_factor;
    Ok(zb
        .iter()
        .zip(zt.iter())
        .zip(gates.iter())
        .map(|((&b, &t), &g)| if g == 0.0 { b } else { b + coeff * g * t })
        .collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_zscore_and_spearman() {
        let vals = [1.0, 2.0, 3.0, 4.0, 5.0];
        let zs = zscore(&vals);
        let mean: f64 = zs.iter().sum::<f64>() / zs.len() as f64;
        let var: f64 = zs.iter().map(|v| v * v).sum::<f64>() / zs.len() as f64;
        assert!(mean.abs() < 1e-14);
        assert!((var - 1.0).abs() < 1e-14);
        assert_eq!(zscore(&[3.5, 3.5, 3.5]), vec![0.0, 0.0, 0.0]);

        let x = [1.0, 2.0, 2.0, 4.0, 5.0];
        let y = [5.0, 4.0, 4.0, 2.0, 1.0];
        assert!((spearman_correlation(&x, &x).unwrap() - 1.0).abs() < 1e-14);
        assert!((spearman_correlation(&x, &y).unwrap() + 1.0).abs() < 1e-14);
    }

    #[test]
    fn test_af2_gated_folded_noop_guarantee() {
        let plm = [1.2, -0.5, 0.8, 2.1, -1.7, 0.3];
        let thermo = [0.9, -0.3, 0.6, 1.8, -1.1, 0.1];
        let plddt = [
            Some(40.0),
            Some(62.5),
            Some(75.0),
            Some(85.0),
            None,
            Some(f64::NAN),
        ];
        let zb = zscore(&plm);
        let fused = fuse_af2_gated(
            &plm,
            &thermo,
            &plddt,
            0.70,
            75.0,
            25.0,
            "unsupervised_corr",
            "per_mutant",
            70.0,
            85.0,
        )
        .unwrap();
        // Folded (75.0, 85.0) and missing/NaN (defaults to 85.0) must be bitwise equal to z(plm)
        assert_eq!(fused[2], zb[2]);
        assert_eq!(fused[3], zb[3]);
        assert_eq!(fused[4], zb[4]);
        assert_eq!(fused[5], zb[5]);
        // Disordered sites must be modified
        assert_ne!(fused[0], zb[0]);
        assert_ne!(fused[1], zb[1]);
    }
}
