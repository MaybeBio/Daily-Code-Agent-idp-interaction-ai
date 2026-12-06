#![forbid(unsafe_code)]
//! Standalone zero-Python CLI binary (`thermoidp-rs`) for ThermoIDP scoring & CALVADOS-2 MD.

use std::env;
use std::process::ExitCode;

use thermoidp_rs::calvados2::simulate_calvados2_rg;
use thermoidp_rs::scales::{get_preset, ALL_PRESETS};
use thermoidp_rs::scorer::{score_all_singles, score_mutations_batch, ScoringMode, VariantScore};

fn print_usage() {
    println!(
        "thermoidp-rs {} — Zero-parameter IDP biophysical scorer & CALVADOS-2 Langevin MD engine\n\n\
         USAGE:\n  \
           thermoidp-rs score [--seq SEQ | --preset NAME] [--mode MODE] [--offset N] [--no-validate-wt] [--format table|json|tsv] MUT1 [MUT2 ...]\n  \
           thermoidp-rs scan  [--seq SEQ | --preset NAME] [--mode MODE] [--offset N] [--top N] [--include-synonymous] [--format table|json|tsv]\n  \
           thermoidp-rs calvados2 [--seq SEQ | --preset NAME] [--temp K] [--ph PH] [--ionic M] [--eq N] [--steps N] [--stride N] [--replicas N] [--seed N] [--format table|json]\n  \
           thermoidp-rs presets [--format table|json]\n  \
           thermoidp-rs --version | --help\n\n\
         MODES: zs_additive (default), zs_2macro, zs_3macro\n\
         PRESETS: A4_HUMAN (Abeta42), TADBP_HUMAN (TDP-43 LCD), SYUA_HUMAN (alpha-Synuclein)",
        env!("CARGO_PKG_VERSION")
    );
}

fn json_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len() + 2);
    out.push('"');
    for ch in s.chars() {
        match ch {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c => out.push(c),
        }
    }
    out.push('"');
    out
}

fn print_scores(rows: &[VariantScore], fmt: &str) -> Result<(), String> {
    match fmt {
        "table" => {
            println!(
                "{:<16} {:>10} {:>10} {:>10} {:>10} {:>10}",
                "MUTANT", "SCORE", "dPhi_mix", "dPhi_amph", "dNeg_elec", "dF_3macro"
            );
            for r in rows {
                println!(
                    "{:<16} {:>10.5} {:>10.5} {:>10.5} {:>10.5} {:>10.5}",
                    r.mutant,
                    r.score,
                    r.d_phi_mix_beta,
                    r.d_phi_amph_alpha,
                    r.d_neg_core_elec,
                    r.d_f_3macro
                );
            }
            Ok(())
        }
        "tsv" => {
            println!("mutant\tscore\tmode\tn_mutations\td_phi_mix_beta\td_phi_amph_alpha\td_neg_core_elec\td_phi_dry_beta\td_phi_int_beta\td_f_3macro");
            for r in rows {
                println!(
                    "{}\t{:.8}\t{}\t{}\t{:.8}\t{:.8}\t{:.8}\t{:.8}\t{:.8}\t{:.8}",
                    r.mutant,
                    r.score,
                    r.mode,
                    r.n_mutations,
                    r.d_phi_mix_beta,
                    r.d_phi_amph_alpha,
                    r.d_neg_core_elec,
                    r.d_phi_dry_beta,
                    r.d_phi_int_beta,
                    r.d_f_3macro
                );
            }
            Ok(())
        }
        "json" => {
            println!("[");
            for (idx, r) in rows.iter().enumerate() {
                let comma = if idx + 1 < rows.len() { "," } else { "" };
                println!(
                    "  {{\"mutant\": {}, \"score\": {:.12}, \"mode\": {}, \"n_mutations\": {}, \"d_phi_dry_beta\": {:.12}, \"d_phi_int_beta\": {:.12}, \"d_phi_mix_beta\": {:.12}, \"d_phi_amph_alpha\": {:.12}, \"d_neg_core_elec\": {:.12}, \"d_f_3macro\": {:.12}}}{comma}",
                    json_escape(&r.mutant),
                    r.score,
                    json_escape(r.mode),
                    r.n_mutations,
                    r.d_phi_dry_beta,
                    r.d_phi_int_beta,
                    r.d_phi_mix_beta,
                    r.d_phi_amph_alpha,
                    r.d_neg_core_elec,
                    r.d_f_3macro
                );
            }
            println!("]");
            Ok(())
        }
        _ => Err(format!(
            "Unknown format '{fmt}'; expected 'table', 'json', or 'tsv'."
        )),
    }
}

fn next_val<'a>(args: &'a [String], i: &mut usize, flag: &str) -> Result<&'a str, String> {
    *i += 1;
    args.get(*i)
        .map(String::as_str)
        .ok_or_else(|| format!("Missing value for {flag}."))
}

fn resolve_seq_and_offset(
    seq_opt: Option<String>,
    preset_opt: Option<String>,
    offset_opt: Option<i32>,
) -> Result<(String, i32), String> {
    match (seq_opt, preset_opt) {
        (Some(s), None) => Ok((s, offset_opt.unwrap_or(1))),
        (None, Some(p)) => {
            let pr = get_preset(&p)?;
            Ok((
                pr.sequence.to_string(),
                offset_opt.unwrap_or(pr.default_offset),
            ))
        }
        (Some(_), Some(_)) => Err("Specify either --seq or --preset, not both.".to_string()),
        (None, None) => Err("Specify --seq <SEQUENCE> or --preset <A4_HUMAN|TADBP_HUMAN|SYUA_HUMAN>.".to_string()),
    }
}

fn run_cli(args: &[String]) -> Result<(), String> {
    if args.is_empty() || args[0] == "-h" || args[0] == "--help" {
        print_usage();
        return Ok(());
    }
    if args[0] == "-V" || args[0] == "--version" {
        println!("thermoidp-rs {}", env!("CARGO_PKG_VERSION"));
        return Ok(());
    }

    match args[0].as_str() {
        "presets" => {
            let mut fmt = "table".to_string();
            let mut i = 1;
            while i < args.len() {
                if args[i] == "--format" {
                    fmt = next_val(args, &mut i, "--format")?.to_string();
                } else {
                    return Err(format!("Unknown argument '{}'.", args[i]));
                }
                i += 1;
            }
            match fmt.as_str() {
                "table" => {
                    println!(
                        "{:<14} {:<38} {:>4} {:>7} {:>9} {:>9}",
                        "KEY", "NAME", "LEN", "OFFSET", "ADD_RHO", "3M_CG_RHO"
                    );
                    for p in ALL_PRESETS {
                        println!(
                            "{:<14} {:<38} {:>4} {:>7} {:>9.4} {:>9.4}",
                            p.key,
                            p.name,
                            p.sequence.len(),
                            p.default_offset,
                            p.zs_additive_spearman,
                            p.zs_3macro_cg_spearman
                        );
                    }
                    Ok(())
                }
                "json" => {
                    println!("{{");
                    for (idx, p) in ALL_PRESETS.iter().enumerate() {
                        let comma = if idx + 1 < ALL_PRESETS.len() { "," } else { "" };
                        println!(
                            "  {}: {{\"name\": {}, \"dms_id\": {}, \"length\": {}, \"default_offset\": {}, \"n_variants\": {}, \"zs_additive_spearman\": {:.4}, \"zs_3macro_cg_spearman\": {:.4}, \"sequence\": {}}}{comma}",
                            json_escape(p.key),
                            json_escape(p.name),
                            json_escape(p.dms_id),
                            p.sequence.len(),
                            p.default_offset,
                            p.n_variants,
                            p.zs_additive_spearman,
                            p.zs_3macro_cg_spearman,
                            json_escape(p.sequence)
                        );
                    }
                    println!("}}");
                    Ok(())
                }
                _ => Err(format!("Unknown format '{fmt}'; expected 'table' or 'json'.")),
            }
        }
        "score" => {
            let mut seq_opt: Option<String> = None;
            let mut preset_opt: Option<String> = None;
            let mut mode_str = "zs_additive".to_string();
            let mut offset_opt: Option<i32> = None;
            let mut validate_wt = true;
            let mut fmt = "table".to_string();
            let mut muts: Vec<String> = Vec::new();

            let mut i = 1;
            while i < args.len() {
                match args[i].as_str() {
                    "--seq" => seq_opt = Some(next_val(args, &mut i, "--seq")?.to_string()),
                    "--preset" => preset_opt = Some(next_val(args, &mut i, "--preset")?.to_string()),
                    "--mode" => mode_str = next_val(args, &mut i, "--mode")?.to_string(),
                    "--offset" => {
                        let v = next_val(args, &mut i, "--offset")?;
                        offset_opt = Some(
                            v.parse::<i32>()
                                .map_err(|_| format!("Invalid --offset '{v}'."))?,
                        );
                    }
                    "--no-validate-wt" => validate_wt = false,
                    "--format" => fmt = next_val(args, &mut i, "--format")?.to_string(),
                    s if s.starts_with('-') => return Err(format!("Unknown flag '{s}'.")),
                    s => muts.push(s.to_string()),
                }
                i += 1;
            }
            if muts.is_empty() {
                return Err("Provide at least one mutation (e.g., E22G or E22G:D23N).".to_string());
            }
            let (seq, offset) = resolve_seq_and_offset(seq_opt, preset_opt, offset_opt)?;
            let mode = ScoringMode::parse(&mode_str)?;
            let res = score_mutations_batch(&seq, &muts, mode, offset, validate_wt, true)?;
            print_scores(&res, &fmt)
        }
        "scan" => {
            let mut seq_opt: Option<String> = None;
            let mut preset_opt: Option<String> = None;
            let mut mode_str = "zs_additive".to_string();
            let mut offset_opt: Option<i32> = None;
            let mut include_syn = false;
            let mut top_opt: Option<usize> = None;
            let mut fmt = "table".to_string();

            let mut i = 1;
            while i < args.len() {
                match args[i].as_str() {
                    "--seq" => seq_opt = Some(next_val(args, &mut i, "--seq")?.to_string()),
                    "--preset" => preset_opt = Some(next_val(args, &mut i, "--preset")?.to_string()),
                    "--mode" => mode_str = next_val(args, &mut i, "--mode")?.to_string(),
                    "--offset" => {
                        let v = next_val(args, &mut i, "--offset")?;
                        offset_opt = Some(
                            v.parse::<i32>()
                                .map_err(|_| format!("Invalid --offset '{v}'."))?,
                        );
                    }
                    "--top" => {
                        let v = next_val(args, &mut i, "--top")?;
                        top_opt = Some(
                            v.parse::<usize>()
                                .map_err(|_| format!("Invalid --top '{v}'."))?,
                        );
                    }
                    "--include-synonymous" => include_syn = true,
                    "--format" => fmt = next_val(args, &mut i, "--format")?.to_string(),
                    s => return Err(format!("Unknown argument '{s}'.")),
                }
                i += 1;
            }
            let (seq, offset) = resolve_seq_and_offset(seq_opt, preset_opt, offset_opt)?;
            let mode = ScoringMode::parse(&mode_str)?;
            let mut res = score_all_singles(&seq, mode, offset, include_syn, true)?;
            if let Some(top) = top_opt {
                res.sort_by(|a, b| b.score.total_cmp(&a.score));
                res.truncate(top);
            }
            print_scores(&res, &fmt)
        }
        "calvados2" => {
            let mut seq_opt: Option<String> = None;
            let mut preset_opt: Option<String> = None;
            let mut temp_k = 298.0_f64;
            let mut ph = 7.4_f64;
            let mut ionic_m = 0.15_f64;
            let mut eq_steps = 40_000_usize;
            let mut prod_steps = 200_000_usize;
            let mut stride = 200_usize;
            let mut replicas = 2_usize;
            let mut seed = 1337_u64;
            let mut fmt = "table".to_string();

            let mut i = 1;
            while i < args.len() {
                match args[i].as_str() {
                    "--seq" => seq_opt = Some(next_val(args, &mut i, "--seq")?.to_string()),
                    "--preset" => preset_opt = Some(next_val(args, &mut i, "--preset")?.to_string()),
                    "--temp" => {
                        let v = next_val(args, &mut i, "--temp")?;
                        temp_k = v.parse().map_err(|_| format!("Invalid --temp '{v}'."))?;
                    }
                    "--ph" => {
                        let v = next_val(args, &mut i, "--ph")?;
                        ph = v.parse().map_err(|_| format!("Invalid --ph '{v}'."))?;
                    }
                    "--ionic" => {
                        let v = next_val(args, &mut i, "--ionic")?;
                        ionic_m = v.parse().map_err(|_| format!("Invalid --ionic '{v}'."))?;
                    }
                    "--eq" => {
                        let v = next_val(args, &mut i, "--eq")?;
                        eq_steps = v.parse().map_err(|_| format!("Invalid --eq '{v}'."))?;
                    }
                    "--steps" => {
                        let v = next_val(args, &mut i, "--steps")?;
                        prod_steps = v.parse().map_err(|_| format!("Invalid --steps '{v}'."))?;
                    }
                    "--stride" => {
                        let v = next_val(args, &mut i, "--stride")?;
                        stride = v.parse().map_err(|_| format!("Invalid --stride '{v}'."))?;
                    }
                    "--replicas" => {
                        let v = next_val(args, &mut i, "--replicas")?;
                        replicas = v.parse().map_err(|_| format!("Invalid --replicas '{v}'."))?;
                    }
                    "--seed" => {
                        let v = next_val(args, &mut i, "--seed")?;
                        seed = v.parse().map_err(|_| format!("Invalid --seed '{v}'."))?;
                    }
                    "--format" => fmt = next_val(args, &mut i, "--format")?.to_string(),
                    s => return Err(format!("Unknown argument '{s}'.")),
                }
                i += 1;
            }
            let (seq, _) = resolve_seq_and_offset(seq_opt, preset_opt, None)?;
            let res = simulate_calvados2_rg(
                &seq, temp_k, ionic_m, ph, eq_steps, prod_steps, stride, replicas, seed,
            )?;
            match fmt.as_str() {
                "table" => {
                    println!(
                        "CALVADOS-2 Langevin MD (L={}, T={:.1} K, pH={:.2}, I={:.3} M, replicas={}, frames={})",
                        res.length, res.temp_k, res.ph, res.ionic_m, res.n_replicas, res.n_frames
                    );
                    println!("  Rg_rms  : {:.4} ± {:.4} nm", res.rg_rms_nm, res.rg_se_nm);
                    println!("  Rg_mean : {:.4} nm", res.rg_mean_nm);
                    println!("  Ree_rms : {:.4} nm", res.ree_rms_nm);
                    Ok(())
                }
                "json" => {
                    println!(
                        "{{\"length\": {}, \"temp_k\": {:.4}, \"ph\": {:.4}, \"ionic_m\": {:.4}, \"n_replicas\": {}, \"n_frames\": {}, \"rg_rms_nm\": {:.6}, \"rg_mean_nm\": {:.6}, \"rg_se_nm\": {:.6}, \"ree_rms_nm\": {:.6}}}",
                        res.length,
                        res.temp_k,
                        res.ph,
                        res.ionic_m,
                        res.n_replicas,
                        res.n_frames,
                        res.rg_rms_nm,
                        res.rg_mean_nm,
                        res.rg_se_nm,
                        res.ree_rms_nm
                    );
                    Ok(())
                }
                _ => Err(format!("Unknown format '{fmt}'; expected 'table' or 'json'.")),
            }
        }
        other => Err(format!(
            "Unknown subcommand '{other}'. Run `thermoidp-rs --help` for usage."
        )),
    }
}

fn main() -> ExitCode {
    let args: Vec<String> = env::args().skip(1).collect();
    match run_cli(&args) {
        Ok(()) => ExitCode::SUCCESS,
        Err(msg) => {
            eprintln!("error: {msg}");
            ExitCode::FAILURE
        }
    }
}
