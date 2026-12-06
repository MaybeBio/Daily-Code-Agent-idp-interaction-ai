#![cfg_attr(not(feature = "python"), forbid(unsafe_code))]
//! `thermoidp-rs`: Native Rust statistical-mechanical accelerator and CALVADOS-2
//! coarse-grained Langevin MD / Zwanzig FEP engine for ThermoIDP.
//!
//! All core computational modules (`scales`, `scorer`, `calvados2`, `fusion`) enforce
//! `#![forbid(unsafe_code)]`. Optional `python` feature exposes zero-copy GIL-releasing
//! PyO3 bindings (`thermoidp_rs`) compatible with Python 3.9+ (`abi3-py39`).

pub mod calvados2;
pub mod fusion;
pub mod scales;
pub mod scorer;

#[cfg(feature = "python")]
mod py_bindings {
    use pyo3::exceptions::PyValueError;
    use pyo3::prelude::*;
    use pyo3::types::PyDict;

    use crate::calvados2;
    use crate::fusion;
    use crate::scales::{aa_to_idx, RT_KCAL};
    use crate::scorer::{self, BetaMode, ScorerConfig, ScoringMode, VariantScore, WtState};

    #[derive(FromPyObject)]
    enum AaTarget {
        Str(String),
        Idx(usize),
    }

    fn variant_score_to_pydict<'py>(
        py: Python<'py>,
        v: &VariantScore,
    ) -> PyResult<Bound<'py, PyDict>> {
        let d = PyDict::new(py);
        d.set_item("mutant", &v.mutant)?;
        d.set_item("score", v.score)?;
        d.set_item("mode", v.mode)?;
        d.set_item("n_mutations", v.n_mutations)?;
        d.set_item("d_phi_dry_beta", v.d_phi_dry_beta)?;
        d.set_item("d_phi_int_beta", v.d_phi_int_beta)?;
        d.set_item("d_phi_mix_beta", v.d_phi_mix_beta)?;
        d.set_item("d_phi_amph_alpha", v.d_phi_amph_alpha)?;
        d.set_item("d_neg_core_elec", v.d_neg_core_elec)?;
        d.set_item("d_f_3macro", v.d_f_3macro)?;
        d.set_item("hydropathy_kd_kcal", v.hydropathy_kd_kcal)?;
        d.set_item("octanol_transfer_kcal", v.octanol_transfer_kcal)?;
        d.set_item("interface_transfer_kcal", v.interface_transfer_kcal)?;
        d.set_item("beta_propensity_kcal", v.beta_propensity_kcal)?;
        d.set_item("helix_propensity_kcal", v.helix_propensity_kcal)?;
        d.set_item("proline_penalty_kcal", v.proline_penalty_kcal)?;
        d.set_item("charge_stack_kcal", v.charge_stack_kcal)?;
        d.set_item("delta_charge", v.delta_charge)?;
        d.set_item("delta_aromatic", v.delta_aromatic)?;
        d.set_item("delta_proline_glycine", v.delta_proline_glycine)?;
        Ok(d)
    }

    /// Score a single mutation string (e.g., `"E22G"` or `"E22G:D23N"`) on `wt_seq`.
    #[pyfunction]
    #[pyo3(signature = (wt_seq, mutant, mode="zs_additive", offset=1, validate_wt=true))]
    fn score_mutation<'py>(
        py: Python<'py>,
        wt_seq: &str,
        mutant: &str,
        mode: &str,
        offset: i32,
        validate_wt: bool,
    ) -> PyResult<Bound<'py, PyDict>> {
        let parsed_mode = ScoringMode::parse(mode).map_err(PyValueError::new_err)?;
        let res = scorer::score_mutation(wt_seq, mutant, parsed_mode, offset, validate_wt)
            .map_err(PyValueError::new_err)?;
        variant_score_to_pydict(py, &res)
    }

    /// Score a batch of mutation strings on `wt_seq` (uses `rayon` in parallel when enabled).
    #[pyfunction]
    #[pyo3(signature = (wt_seq, mutations, mode="zs_additive", offset=1, validate_wt=true, parallel=true))]
    fn score_mutations<'py>(
        py: Python<'py>,
        wt_seq: &str,
        mutations: Vec<String>,
        mode: &str,
        offset: i32,
        validate_wt: bool,
        parallel: bool,
    ) -> PyResult<Vec<Bound<'py, PyDict>>> {
        let parsed_mode = ScoringMode::parse(mode).map_err(PyValueError::new_err)?;
        let wt_owned = wt_seq.to_string();
        let results = py
            .detach(move || {
                scorer::score_mutations_batch(
                    &wt_owned,
                    &mutations,
                    parsed_mode,
                    offset,
                    validate_wt,
                    parallel,
                )
            })
            .map_err(PyValueError::new_err)?;
        results
            .iter()
            .map(|r| variant_score_to_pydict(py, r))
            .collect()
    }

    /// Exhaustively score all `19 * L` (or `20 * L`) single substitutions of `wt_seq`.
    #[pyfunction]
    #[pyo3(signature = (wt_seq, mode="zs_additive", offset=1, include_synonymous=false, parallel=true))]
    fn score_all_singles<'py>(
        py: Python<'py>,
        wt_seq: &str,
        mode: &str,
        offset: i32,
        include_synonymous: bool,
        parallel: bool,
    ) -> PyResult<Vec<Bound<'py, PyDict>>> {
        let parsed_mode = ScoringMode::parse(mode).map_err(PyValueError::new_err)?;
        let wt_owned = wt_seq.to_string();
        let results = py
            .detach(move || {
                scorer::score_all_singles(
                    &wt_owned,
                    parsed_mode,
                    offset,
                    include_synonymous,
                    parallel,
                )
            })
            .map_err(PyValueError::new_err)?;
        results
            .iter()
            .map(|r| variant_score_to_pydict(py, r))
            .collect()
    }

    /// Fast raw accelerator returning `(wt_v[5], dM[N][5])` for `thermoidp` backend hooks.
    #[pyfunction]
    #[pyo3(signature = (wt_seq, mut_specs, k_b=13, k_a=11, hb_offset=RT_KCAL, l_s=15.0, stack_mult=1.5, beta_mode="sqrt_k", parallel=true))]
    #[allow(clippy::too_many_arguments)]
    fn score_deltas_idx(
        py: Python<'_>,
        wt_seq: &str,
        mut_specs: Vec<Vec<(usize, AaTarget)>>,
        k_b: usize,
        k_a: usize,
        hb_offset: f64,
        l_s: f64,
        stack_mult: f64,
        beta_mode: &str,
        parallel: bool,
    ) -> PyResult<(Vec<f64>, Vec<(f64, f64, f64, f64, f64)>)> {
        let bm = BetaMode::parse(beta_mode).map_err(PyValueError::new_err)?;
        let cfg = ScorerConfig {
            k_b,
            k_a,
            hb_offset,
            l_s,
            t_macro: RT_KCAL,
            stack_mult,
            beta_mode: bm,
        };
        let st = WtState::new(wt_seq, cfg).map_err(PyValueError::new_err)?;
        let seq_len = st.l;

        let mut specs_idx: Vec<Vec<(usize, usize)>> = Vec::with_capacity(mut_specs.len());
        for subs in mut_specs {
            let mut row = Vec::with_capacity(subs.len());
            for (pos, target) in subs {
                if pos >= seq_len {
                    return Err(PyValueError::new_err(format!(
                        "Position {pos} out of range for sequence of length {seq_len}."
                    )));
                }
                let aa_idx = match target {
                    AaTarget::Str(s) => {
                        let b = s.trim().as_bytes();
                        if b.len() != 1 {
                            return Err(PyValueError::new_err(format!(
                                "Invalid amino acid '{s}'; expected single-letter code."
                            )));
                        }
                        aa_to_idx(b[0]).ok_or_else(|| {
                            PyValueError::new_err(format!("Invalid amino acid '{s}'."))
                        })?
                    }
                    AaTarget::Idx(idx) => {
                        if idx >= 20 {
                            return Err(PyValueError::new_err(format!(
                                "Amino acid index {idx} out of range 0..20."
                            )));
                        }
                        idx
                    }
                };
                row.push((pos, aa_idx));
            }
            specs_idx.push(row);
        }

        let wt_v = st.wt_v.to_vec();
        let deltas = py.detach(move || st.score_deltas_batch(&specs_idx, parallel));
        let tuples = deltas
            .into_iter()
            .map(|r| (r[0], r[1], r[2], r[3], r[4]))
            .collect();
        Ok((wt_v, tuples))
    }

    /// Evaluate wild-type macrostate potentials and 3-state Boltzmann probabilities.
    #[pyfunction]
    #[pyo3(signature = (wt_seq, k_b=13, k_a=11, hb_offset=RT_KCAL, l_s=15.0, t_macro=RT_KCAL, stack_mult=1.5, beta_mode="sqrt_k"))]
    #[allow(clippy::too_many_arguments)]
    fn evaluate_wt<'py>(
        py: Python<'py>,
        wt_seq: &str,
        k_b: usize,
        k_a: usize,
        hb_offset: f64,
        l_s: f64,
        t_macro: f64,
        stack_mult: f64,
        beta_mode: &str,
    ) -> PyResult<Bound<'py, PyDict>> {
        let bm = BetaMode::parse(beta_mode).map_err(PyValueError::new_err)?;
        let cfg = ScorerConfig {
            k_b,
            k_a,
            hb_offset,
            l_s,
            t_macro,
            stack_mult,
            beta_mode: bm,
        };
        let st = WtState::new(wt_seq, cfg).map_err(PyValueError::new_err)?;
        let wt = st.wt_macrostates();
        let d = PyDict::new(py);
        d.set_item("phi_dry_beta", wt.phi_dry_beta)?;
        d.set_item("phi_int_beta", wt.phi_int_beta)?;
        d.set_item("phi_mix_beta", wt.phi_mix_beta)?;
        d.set_item("phi_amph_alpha", wt.phi_amph_alpha)?;
        d.set_item("neg_g_core_elec", wt.neg_g_core_elec)?;
        d.set_item("P_dry_wt", wt.p_dry_wt)?;
        d.set_item("P_int_wt", wt.p_int_wt)?;
        d.set_item("P_amph_wt", wt.p_amph_wt)?;
        d.set_item("P_beta_wt", wt.p_beta_wt)?;
        Ok(d)
    }

    /// Population z-score (`ddof = 0`), median-filling non-finite entries.
    #[pyfunction]
    fn zscore(values: Vec<f64>) -> Vec<f64> {
        fusion::zscore(&values)
    }

    /// Exact Spearman rank correlation (average ranks for ties).
    #[pyfunction]
    fn spearman_correlation(x: Vec<f64>, y: Vec<f64>) -> PyResult<f64> {
        fusion::spearman_correlation(&x, &y).map_err(PyValueError::new_err)
    }

    /// Zero-shot ungated orthogonal pLM + ThermoIDP fusion.
    #[pyfunction]
    #[pyo3(signature = (plm_scores, thermo_scores, weight=0.20, standardize="zscore", sign_mode="fixed_pos"))]
    fn fuse_plm_scores(
        py: Python<'_>,
        plm_scores: Vec<f64>,
        thermo_scores: Vec<f64>,
        weight: f64,
        standardize: &str,
        sign_mode: &str,
    ) -> PyResult<Vec<f64>> {
        let std_s = standardize.to_string();
        let sign_s = sign_mode.to_string();
        py.detach(move || {
            fusion::fuse_plm_scores(&plm_scores, &thermo_scores, weight, &std_s, &sign_s)
        })
        .map_err(PyValueError::new_err)
    }

    /// Zero-shot AlphaFold2 pLDDT disorder-gated fusion (`AF2Mut_corr`).
    #[pyfunction]
    #[pyo3(signature = (plm_scores, thermo_scores, plddt_scores, alpha=0.70, plddt_cutoff=75.0, plddt_scale=25.0, sign_mode="unsupervised_corr", gate_mode="per_mutant", assay_plddt_cutoff=70.0, missing_plddt_default=85.0))]
    #[allow(clippy::too_many_arguments)]
    fn fuse_af2_gated(
        py: Python<'_>,
        plm_scores: Vec<f64>,
        thermo_scores: Vec<f64>,
        plddt_scores: Vec<Option<f64>>,
        alpha: f64,
        plddt_cutoff: f64,
        plddt_scale: f64,
        sign_mode: &str,
        gate_mode: &str,
        assay_plddt_cutoff: f64,
        missing_plddt_default: f64,
    ) -> PyResult<Vec<f64>> {
        let sign_s = sign_mode.to_string();
        let gate_s = gate_mode.to_string();
        py.detach(move || {
            fusion::fuse_af2_gated(
                &plm_scores,
                &thermo_scores,
                &plddt_scores,
                alpha,
                plddt_cutoff,
                plddt_scale,
                &sign_s,
                &gate_s,
                assay_plddt_cutoff,
                missing_plddt_default,
            )
        })
        .map_err(PyValueError::new_err)
    }

    /// Run native Rust CALVADOS-2 coarse-grained Langevin MD to compute monomer `R_g` (nm).
    #[pyfunction]
    #[pyo3(signature = (seq, temp_k=298.0, ionic_m=0.15, ph=7.4, n_eq_steps=40000, n_prod_steps=200000, save_stride=200, n_replicas=2, seed=1337))]
    #[allow(clippy::too_many_arguments)]
    fn simulate_calvados2_rg<'py>(
        py: Python<'py>,
        seq: &str,
        temp_k: f64,
        ionic_m: f64,
        ph: f64,
        n_eq_steps: usize,
        n_prod_steps: usize,
        save_stride: usize,
        n_replicas: usize,
        seed: u64,
    ) -> PyResult<Bound<'py, PyDict>> {
        let seq_owned = seq.to_string();
        let res = py
            .detach(move || {
                calvados2::simulate_calvados2_rg(
                    &seq_owned,
                    temp_k,
                    ionic_m,
                    ph,
                    n_eq_steps,
                    n_prod_steps,
                    save_stride,
                    n_replicas,
                    seed,
                )
            })
            .map_err(PyValueError::new_err)?;

        let d = PyDict::new(py);
        d.set_item("rg_rms_nm", res.rg_rms_nm)?;
        d.set_item("rg_mean_nm", res.rg_mean_nm)?;
        d.set_item("rg_se_nm", res.rg_se_nm)?;
        d.set_item("ree_rms_nm", res.ree_rms_nm)?;
        d.set_item("n_frames", res.n_frames)?;
        d.set_item("n_replicas", res.n_replicas)?;
        d.set_item("length", res.length)?;
        d.set_item("temp_k", res.temp_k)?;
        d.set_item("ph", res.ph)?;
        d.set_item("ionic_m", res.ionic_m)?;
        Ok(d)
    }

    /// Run CALVADOS-2 WT Langevin ensemble + exact Zwanzig FEP reweighting for a batch of mutants.
    #[pyfunction]
    #[pyo3(signature = (wt_seq, mutations, temp_k=298.0, ionic_m=0.15, ph=7.4, offset=1, n_eq_steps=40000, n_prod_steps=200000, save_stride=400, n_replicas=2, seed=424242))]
    #[allow(clippy::too_many_arguments)]
    fn simulate_calvados2_fep<'py>(
        py: Python<'py>,
        wt_seq: &str,
        mutations: Vec<String>,
        temp_k: f64,
        ionic_m: f64,
        ph: f64,
        offset: i32,
        n_eq_steps: usize,
        n_prod_steps: usize,
        save_stride: usize,
        n_replicas: usize,
        seed: u64,
    ) -> PyResult<Bound<'py, PyDict>> {
        let wt_owned = wt_seq.to_string();
        let res = py
            .detach(move || {
                calvados2::simulate_calvados2_fep(
                    &wt_owned,
                    &mutations,
                    temp_k,
                    ionic_m,
                    ph,
                    offset,
                    n_eq_steps,
                    n_prod_steps,
                    save_stride,
                    n_replicas,
                    seed,
                )
            })
            .map_err(PyValueError::new_err)?;

        let d = PyDict::new(py);
        d.set_item("wt_rg_rms_nm", res.wt_rg_rms_nm)?;
        d.set_item("wt_rg_mean_nm", res.wt_rg_mean_nm)?;
        d.set_item("n_frames", res.n_frames)?;
        d.set_item(
            "mutants",
            res.mutants.iter().map(|m| m.mutant.as_str()).collect::<Vec<_>>(),
        )?;
        d.set_item(
            "dF_mono",
            res.mutants.iter().map(|m| m.df_mono_kj).collect::<Vec<_>>(),
        )?;
        d.set_item(
            "dRg_reweight",
            res.mutants
                .iter()
                .map(|m| m.drg_reweight_nm)
                .collect::<Vec<_>>(),
        )?;
        d.set_item(
            "dU_mean",
            res.mutants.iter().map(|m| m.du_mean_kj).collect::<Vec<_>>(),
        )?;
        d.set_item(
            "dU_ah",
            res.mutants.iter().map(|m| m.du_ah_kj).collect::<Vec<_>>(),
        )?;
        d.set_item(
            "dU_dh",
            res.mutants.iter().map(|m| m.du_dh_kj).collect::<Vec<_>>(),
        )?;
        d.set_item(
            "dU_pair_cross",
            res.mutants
                .iter()
                .map(|m| m.du_pair_cross_kj)
                .collect::<Vec<_>>(),
        )?;
        d.set_item(
            "dRg_lin",
            res.mutants.iter().map(|m| m.drg_lin_nm).collect::<Vec<_>>(),
        )?;
        d.set_item(
            "ess_frac",
            res.mutants.iter().map(|m| m.ess_frac).collect::<Vec<_>>(),
        )?;
        d.set_item(
            "wt_contact_sum",
            res.mutants
                .iter()
                .map(|m| m.wt_contact_sum)
                .collect::<Vec<_>>(),
        )?;
        Ok(d)
    }

    #[pymodule]
    fn thermoidp_rs(m: &Bound<'_, PyModule>) -> PyResult<()> {
        m.add("__version__", env!("CARGO_PKG_VERSION"))?;
        m.add("HAS_RAYON", cfg!(feature = "parallel"))?;
        m.add_function(wrap_pyfunction!(score_mutation, m)?)?;
        m.add_function(wrap_pyfunction!(score_mutations, m)?)?;
        m.add_function(wrap_pyfunction!(score_all_singles, m)?)?;
        m.add_function(wrap_pyfunction!(score_deltas_idx, m)?)?;
        m.add_function(wrap_pyfunction!(evaluate_wt, m)?)?;
        m.add_function(wrap_pyfunction!(zscore, m)?)?;
        m.add_function(wrap_pyfunction!(spearman_correlation, m)?)?;
        m.add_function(wrap_pyfunction!(fuse_plm_scores, m)?)?;
        m.add_function(wrap_pyfunction!(fuse_af2_gated, m)?)?;
        m.add_function(wrap_pyfunction!(simulate_calvados2_rg, m)?)?;
        m.add_function(wrap_pyfunction!(simulate_calvados2_fep, m)?)?;
        Ok(())
    }
}
