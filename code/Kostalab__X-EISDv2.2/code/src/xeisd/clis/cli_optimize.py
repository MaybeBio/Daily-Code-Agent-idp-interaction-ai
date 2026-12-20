"""
Main interface for optimization module of X-EISD.

Please note that if you provide a path to PDB structures AND
back-calculated files, X-EISD will attempt to parse the back-calculated
files first and if they're not in the right format, we will back-calculate
the information for you using SPyCi-PDB.

For `--data-files`, please name all your experimental files
ending with the extension(s) corresponding to the experiment
of interest and starting with `exp_`.
    
    For example:
    exp_*.saxs, exp_*.cs, exp_*.fret, exp_*.jc,
    exp_*.noe, exp_*.pre, exp_*.rdc, exp_*.rh
    
For back-calculated files (if they're already in the correct format),
please start them with the `bc_` prefix, ending with the same file
extensions as seen above.
The internal formatting can be .JSON however.
    
    For example:
    bc_*.saxs, bc_*.cs, bc_*.fret, etc.

USAGE:
    $ xeisd optimize \
        [--data-files] \
        [--pdb-structures] \
        [--nconfs] \
        [--nres] \
        [--custom-error] \
        [--epochs] \
        [--random-seed] \
        [--mode] \
        [--num-exchange] \
        [--mc-beta] \
        [--output-folder] \
        [--ncores]

OUTPUT:

Please provide an output directory for the 3 .CSV files to be saved.
The three files will include final optimized results, indicies, and
best J-coupling scores.
"""
import json
import shutil
from functools import partial
from math import isfinite

import numpy as np
import pandas as pd
from idpconfgen.libs.libio import (
    extract_from_tar,
    make_folder_or_cwd,
    read_path_bundle,
    )
from idpconfgen.libs.libmulticore import pool_function
from idpconfgen.libs.libstructure import Structure
from natsort import os_sorted

from xeisd import Path, log
from xeisd.clis.optimize_args import TMPDIR, ap
from xeisd.components import (
    DEFAULT_RW_COMBINATORIAL_WEIGHTS,
    DEFAULT_RW_SIMPLEX_WEIGHTS,
    DEFAULT_RW_SINGLE_WEIGHTS,
    cs_name,
    default_bc_errors,
    exp_idx,
    jc_name,
    meta_data,
    opt_max,
    parse_mode_back,
    parse_mode_exp,
    saxs_name,
    )
from xeisd.components.helper import (
    filter_saxs_frame,
    interpolate_saxs_profiles,
    parse_cs_json_to_frame,
    parse_saxs_json_to_stack,
    selective_calculator,
    )
from xeisd.components.optimizer import (
    DEFAULT_SAMPLED_SIMPLEX_COUNT,
    REWEIGHT_MODE_COMBINATORIAL,
    REWEIGHT_MODE_SAMPLED_SIMPLEX,
    REWEIGHT_MODE_SIMPLEX,
    REWEIGHT_MODE_SINGLE,
    XEISD,
    build_unique_candidate_specs,
    count_reweight_candidates,
    generate_reweight_candidates,
    )
from xeisd.components.parser import parse_bc_errors, parse_data
from xeisd.components.scorers import calc_gamma, saxs_profile_score
from xeisd.libs import libcli
from xeisd.logger import S, T, init_files, logfilesonly, report_on_crash


LOGFILESNAME = '.xeisd_optimize'
DEFAULT_RW_SAMPLED_RELATIVE_WEIGHTS = [0.5, 1.0, 1.5, 2.0, 2.5, 3.0]

RANDOMSEEDS = []


def parse_reweight_values(raw_values):
    """Parse and validate a comma-separated reweight anchor list."""
    if raw_values is None:
        return None

    values = []
    for item in raw_values.split(','):
        item = item.strip()
        if not item:
            continue
        values.append(float(item))

    if not values:
        raise ValueError('No reweight values were provided.')

    deduped = []
    seen = set()
    for value in values:
        if not isfinite(value) or value <= 0:
            raise ValueError('All reweight values must be finite and greater than zero.')
        if value not in seen:
            deduped.append(value)
            seen.add(value)

    return deduped


SYNERGY_ATOL = 1e-12


def _best_result_position(results, indices, score_column):
    """Return a deterministic best row position for one score column."""
    scores = pd.to_numeric(results[score_column], errors='coerce').to_numpy()
    finite = np.isfinite(scores)
    if not np.any(finite):
        raise ValueError(f'No finite values are available in {score_column}.')
    best_score = float(np.max(scores[finite]))
    tied = np.flatnonzero(
        finite
        & np.isclose(scores, best_score, rtol=0.0, atol=SYNERGY_ATOL)
        )
    return min(
        tied,
        key=lambda position: (
            int(results.iloc[position]['index']),
            tuple(int(value) for value in indices.iloc[position].tolist()),
            ),
        )


def _log_value(value):
    """Format machine-readable log values without presentation rounding."""
    if isinstance(value, (bool, np.bool_)):
        return str(bool(value)).lower()
    if isinstance(value, (float, np.floating)):
        return format(float(value), '.17g')
    if isinstance(value, (int, np.integer)):
        return str(int(value))
    return str(value)


def _score_likelihood_ratio(delta_score):
    """Exponentiate a log-score difference without overflow."""
    if delta_score > np.log(np.finfo(float).max):
        return np.inf
    return float(np.exp(delta_score))


def _write_log_section(handle, name, values):
    handle.write(f'[{name}]\n')
    for key, value in values.items():
        handle.write(f'{key}={_log_value(value)}\n')
    handle.write('\n')


def write_saxs_synergy_log(
        output_path,
        results,
        indices,
        exp_data,
        back_data,
        nres,
        final_confs,
        saxs_backend,
        saxs_scale_factor,
        saxs_dmax,
        saxs_pointwise_correction,
        pdb_names=None,
        reweight=False,
        ):
    """Write a compact matched-reference synergy report for LS-aligned SAXS."""
    exp_frame = exp_data[saxs_name].data
    exp_saxs = exp_frame['value'].to_numpy(dtype=float)
    exp_sigma = exp_frame['error'].to_numpy(dtype=float)
    exp_q = exp_frame['index'].to_numpy(dtype=float)
    profiles = back_data[saxs_name].data.to_numpy(dtype=float)
    sigma_bc = float(back_data[saxs_name].sigma)
    gamma = calc_gamma(
        len(exp_q),
        nres,
        float(np.max(exp_q)),
        float(np.min(exp_q)),
        dmax=saxs_dmax,
        )

    monad_result = saxs_profile_score(
        profiles,
        exp_saxs,
        exp_sigma,
        sigma_bc,
        gamma=gamma,
        amplitude_mode='ls-aligned',
        pointwise_correction=saxs_pointwise_correction,
    )
    monad_scores = np.asarray(monad_result[1], dtype=float)
    finite_monads = np.isfinite(monad_scores)
    if not np.any(finite_monads):
        raise ValueError('No loaded monad has a finite LS-aligned SAXS score.')
    reference_score = float(np.max(monad_scores[finite_monads]))
    reference_ties = np.flatnonzero(
        finite_monads & np.isclose(
            monad_scores,
            reference_score,
            rtol=0.0,
            atol=SYNERGY_ATOL,
            )
        )
    reference_index = int(reference_ties[0])

    names = list(pdb_names or [])

    def member_name(index):
        if index < len(names):
            return str(names[index])
        return f'TES_{index}'

    def ensemble_identity(position):
        member_indices = [int(value) for value in indices.iloc[position].tolist()]
        return {
            'tes_indices_zero_based': ','.join(map(str, member_indices)),
            'pdb_names': ','.join(member_name(index) for index in member_indices),
            }

    equal_position = _best_result_position(results, indices, 'saxs_score')
    equal_row = results.iloc[equal_position]
    equal_score = float(equal_row['saxs_score'])
    equal_delta = equal_score - reference_score
    equal_values = {
        'status': 'not_applicable_fc1' if final_confs == 1 else 'evaluated',
        'epoch': int(equal_row['index']),
        'accepted_exchanges': int(equal_row['accepts']),
        **ensemble_identity(equal_position),
        'weights': ','.join(
            format(1.0 / final_confs, '.17g')
            for _ in range(final_confs)
            ),
        'saxs_neff': float(final_confs),
        'saxs_score': equal_score,
        'saxs_ls_scale': float(equal_row['saxs_ls_scale']),
        'saxs_ls_chi2': float(equal_row['saxs_ls_chi2']),
        'delta_score_vs_exact_es1': equal_delta,
        'relative_score_likelihood_vs_exact_es1': _score_likelihood_ratio(
            equal_delta
            ),
        'synergy_detected': (
            final_confs > 1 and equal_delta > SYNERGY_ATOL
            ),
        }

    method_values = {
        'saxs_amplitude_mode': 'ls-aligned',
        'saxs_pointwise_correction': saxs_pointwise_correction,
        'saxs_backend': saxs_backend,
        'q_min_A^-1': float(np.min(exp_q)),
        'q_max_A^-1': float(np.max(exp_q)),
        'q_point_count': len(exp_q),
        'saxs_dmax_A': 'not_provided' if saxs_dmax is None else saxs_dmax,
        'shannon_gamma': gamma,
        'sigma_bc': (
            sigma_bc if saxs_pointwise_correction == 'on' else 'not_used'
            ),
        'saxs_preprocessing_scale_factor': saxs_scale_factor,
        'reference_scope': 'exact_all_loaded_monads',
        'score_comparison_rule': 'compare_only_identically_configured_runs',
        }
    reference_values = {
        'tes_index_zero_based': reference_index,
        'pdb_name': member_name(reference_index),
        'saxs_score': reference_score,
        'saxs_ls_scale': float(np.asarray(monad_result[4])[reference_index]),
        'saxs_ls_chi2': float(np.asarray(monad_result[5])[reference_index]),
        }

    with open(output_path, mode='w') as handle:
        handle.write('# LS-aligned X-EISD SAXS synergy report\n')
        handle.write('# Score differences are valid only within this configuration.\n')
        handle.write('# This report compares SAXS scores against a SAXS-only monad reference.\n\n')
        _write_log_section(handle, 'method', method_values)
        _write_log_section(handle, 'exact_es1_reference', reference_values)
        _write_log_section(handle, 'best_equal_weight_ensemble', equal_values)

        if reweight:
            rw_position = _best_result_position(results, indices, 'saxs_rw_score')
            rw_row = results.iloc[rw_position]
            rw_score = float(rw_row['saxs_rw_score'])
            rw_delta = rw_score - reference_score
            rw_neff = float(rw_row['saxs_neff'])
            weight_columns = sorted(
                (
                    column
                    for column in results.columns
                    if column.startswith('w_')
                    ),
                key=lambda column: int(column.split('_', 1)[1]),
                )
            rw_values = {
                'status': 'not_applicable_fc1' if final_confs == 1 else 'evaluated',
                'epoch': int(rw_row['index']),
                'accepted_exchanges': int(rw_row['accepts']),
                **ensemble_identity(rw_position),
                'weights': ','.join(
                    format(float(rw_row[column]), '.17g')
                    for column in weight_columns
                    ),
                'saxs_neff': rw_neff,
                'saxs_rw_score': rw_score,
                'saxs_rw_ls_scale': float(rw_row['saxs_rw_ls_scale']),
                'saxs_rw_ls_chi2': float(rw_row['saxs_rw_ls_chi2']),
                'delta_score_vs_exact_es1': rw_delta,
                'relative_score_likelihood_vs_exact_es1': (
                    _score_likelihood_ratio(rw_delta)
                    ),
                'synergy_detected': (
                    final_confs > 1
                    and rw_delta > SYNERGY_ATOL
                    and rw_neff > 1.0 + SYNERGY_ATOL
                    ),
                }
            equal_same_row = float(rw_row['saxs_score'])
            reweight_delta = rw_score - equal_same_row
            gain_values = {
                'epoch': int(rw_row['index']),
                'equal_weight_saxs_score_same_ensemble': equal_same_row,
                'reweighted_saxs_score': rw_score,
                'delta_score_reweighted_vs_equal': reweight_delta,
                'relative_score_likelihood_reweighted_vs_equal': (
                    _score_likelihood_ratio(reweight_delta)
                    ),
                }
            _write_log_section(handle, 'best_reweighted_ensemble', rw_values)
            _write_log_section(handle, 'reweight_gain', gain_values)
            if 'rw_total_score' in results and 'cs_rw_score' in results:
                joint_position = _best_result_position(results, indices, 'rw_total_score')
                joint = results.iloc[joint_position]
                joint_uniform = float(joint['saxs_score'] + joint['cs_score'])
                _write_log_section(handle, 'best_reweighted_joint_ensemble', {
                    'epoch': int(joint['index']),
                    **ensemble_identity(joint_position),
                    'weights': ','.join(format(float(joint[column]), '.17g')
                                        for column in weight_columns),
                    'saxs_rw_score': float(joint['saxs_rw_score']),
                    'cs_rw_score': float(joint['cs_rw_score']),
                    'rw_total_score': float(joint['rw_total_score']),
                    'delta_total_reweighted_vs_equal': float(joint['rw_total_score']) - joint_uniform,
                    })


def main(
        data_files,
        nconfs=None,
        nres=None,
        final_confs=None,
        epochs=None,
        pre_ratios=False,
        random_seed=0,
        output_folder=None,
        mode=opt_max,
        num_exchange=100,
        mc_beta=0.1,
        custom_error=None,
        pdb_files=None,
        saxs_scale_factor=1.0,
        saxs_amplitude_mode='fixed',
        saxs_pointwise_correction='on',
        rg=None,
        saxs_qrg_max=None,
        ncores=1,
        cs_ph=5,
        cs_chain_mode='first',
        lm=20,
        ns=None,
        smax=None,
        shell='water',
        dns=0.334,
        dro=0.03,
        fb=17,
        saxs_backend='crysol',
        pepsi_dro_percent=None,
        pepsi_bulk_sld=None,
        pepsi_ncoeff=None,
        pepsi_esmodel=0,
        saxs_qmax=None,
        saxs_dmax=None,
        tmpdir=TMPDIR,
        func=None,
        reweight=False,
        reweight_combinatorial=False,
        reweight_simplex=False,
        reweight_simplex_sampled=False,
        reweight_values=None,
        reweight_simplex_samples=DEFAULT_SAMPLED_SIMPLEX_COUNT,
        reweight_max_combos=5000,
        reweight_driven_swaps=False,
        residual_plots=False,
        residual_label=None,
        monads_only=False,
        save_saxs_profiles=None,
        ):
    """
    Process and optimizes ensembles.
    
    Parameters
    ----------
    data_files : str or Path, required
        Path to the folder containing experimental and back-calc
        data files.
    
    pre_ratios : Bool
            Whether or not to treat PRE data as intensity ratios.
            Or defaults to distances.
    
    nconfs : int, required
        Number of conformations in ensemble.
    
    nres : int, required
        Number of residues in protein.
        
    final_confs : int, required
        Final number of desired conformers after reweighting.
    
    pdb_files : str or Path, optional
        Path to PDB files on the disk. Accepts TAR file.

    saxs_scale_factor : float, optional
        Scale factor applied to back-calculated SAXS intensities after
        interpolation onto the experimental q-grid.

    saxs_amplitude_mode : str, optional
        ``fixed`` for native scoring or ``ls-aligned`` to fit one global
        amplitude after constructing each ensemble profile.

    saxs_pointwise_correction : str, optional
        Apply (``on``) or omit (``off``) the X-EISD SAXS nuisance correction.
        Disabling it is supported only with ``ls-aligned``.

    rg : float, optional
        Radius of gyration used for optional SAXS qRg filtering.

    saxs_qrg_max : float, optional
        Optional qRg cutoff for SAXS. Experimental q-points with q * Rg
        above this value are removed before interpolation/scoring.
    
    custom_error : str or Path, optional
        Path to the file containing custom back-calculator errors.
    
    output_folder : str or Path, optional
        Path to the folder to store eisd outputs.
        
    ncores : int, optional
        Number of workers to use for multiprocessing.
        Defaults to 1.

    cs_ph : int, optional
        pH passed to live UCBShift prediction. Defaults to 5.

    cs_chain_mode : str, optional
        Chemical-shift alignment mode for equivalent chains.
    
    random_seed : int, optional
        Random seed for multiprocessing and reproducibility.
        Defaults to 0.
    
    num_exchange : int, optional
        Number of conformer exchange attempts.
        Defaults to 100.
    
    epochs : int, required
        Number of times to run main optimization.
        Recommended at lesat the size of your ensemble.
    
    mc_beta : float, optional
        Temperature parameter for the Metropolis Monte Carlo
        optimization mode.

    reweight : bool, optional
        Enable inter-swap conformer reweighting (X-EISDv2.2).
        Defaults to False.

    reweight_combinatorial : bool, optional
        Enable combinatorial inter-swap conformer reweighting.

    reweight_simplex : bool, optional
        Enable positive discrete weight vectors that already sum to one.

    reweight_simplex_sampled : bool, optional
        Enable a deterministic capped sample of positive relative-grid simplex
        vectors.

    reweight_values : str or None, optional
        Comma-separated anchor weights used by the active reweight mode.

    reweight_simplex_samples : int, optional
        Total sampled-simplex candidates per scan, including uniform baseline.

    reweight_max_combos : int, optional
        Maximum allowed number of combinatorial candidates per scan.

    reweight_driven_swaps : bool, optional
        Use the best weighted SAXS, CS, or joint SAXS + CS score from the
        selected reweight mode as the swap acceptance objective.

    """
    if residual_plots:
        from xeisd.components.saxs_residuals import check_residual_output, optimization_reports
        check_residual_output(Path(output_folder or '.', 'residuals'))
    back_data = None
    pdb_names = []

    active_reweight_modes = sum((
        bool(reweight),
        bool(reweight_combinatorial),
        bool(reweight_simplex),
        bool(reweight_simplex_sampled),
        ))
    reweight_active = active_reweight_modes == 1
    if active_reweight_modes > 1:
        log.info(
            'Warning, --reweight, --reweight-combinatorial, and '
            '--reweight-simplex, and --reweight-simplex-sampled are mutually '
            'exclusive; choose one '
            'candidate-generation mode.'
            )
        return
    if (
        (reweight_combinatorial or reweight_simplex or reweight_simplex_sampled)
        and reweight_max_combos <= 0
        ):
        log.info('Warning, --reweight-max-combos must be greater than zero.')
        return

    if reweight_simplex_sampled:
        reweight_mode = REWEIGHT_MODE_SAMPLED_SIMPLEX
        default_reweight_values = DEFAULT_RW_SAMPLED_RELATIVE_WEIGHTS
    elif reweight_simplex:
        reweight_mode = REWEIGHT_MODE_SIMPLEX
        default_reweight_values = DEFAULT_RW_SIMPLEX_WEIGHTS
    elif reweight_combinatorial:
        reweight_mode = REWEIGHT_MODE_COMBINATORIAL
        default_reweight_values = DEFAULT_RW_COMBINATORIAL_WEIGHTS
    else:
        reweight_mode = REWEIGHT_MODE_SINGLE
        default_reweight_values = DEFAULT_RW_SINGLE_WEIGHTS

    try:
        parsed_reweight_values = parse_reweight_values(reweight_values)
    except ValueError as error:
        log.info(f'Warning, {error}')
        return

    if parsed_reweight_values is None:
        parsed_reweight_values = list(default_reweight_values)
    if (
        reweight_mode in (REWEIGHT_MODE_SINGLE, REWEIGHT_MODE_SIMPLEX)
        and any(value > 1.0 for value in parsed_reweight_values)
        ):
        log.info(
            'Warning, direct --reweight-values used by single-heavy and '
            'simplex modes must not exceed 1.0.'
            )
        return

    if reweight_simplex_sampled and reweight_simplex_samples < 1:
        log.info('Warning, --reweight-simplex-samples must be at least 1.')
        return

    if reweight_driven_swaps and not reweight_active:
        log.info(
            'Warning, --reweight-driven-swaps requires --reweight, '
            '--reweight-combinatorial, --reweight-simplex, or '
            '--reweight-simplex-sampled.'
            )
        return

    # Validate that nconfs/nres are available either directly or via PDBs
    if pdb_files is None and (nconfs is None or nres is None):
        log.info(
            "Error: -nc/--nconfs and -nr/--nres are required "
            "when -pdbs/--pdb-files is not provided."
            )
        return

    if saxs_qrg_max is not None and rg is None:
        log.info(
            'Warning, --rg is required when using --saxs-qrg-max.'
            )
        return
    if rg is not None and rg <= 0:
        log.info('Warning, --rg must be greater than zero.')
        return
    if saxs_qrg_max is not None and saxs_qrg_max <= 0:
        log.info('Warning, --saxs-qrg-max must be greater than zero.')
        return
    if saxs_qmax is not None and (
            not isfinite(saxs_qmax) or saxs_qmax <= 0
            ):
        log.info('Warning, --saxs-qmax must be greater than zero.')
        return
    if saxs_dmax is not None and (
            not isfinite(saxs_dmax) or saxs_dmax <= 0
            ):
        log.info('Warning, --saxs-dmax must be greater than zero.')
        return
    if pepsi_dro_percent is not None and (
            not isfinite(pepsi_dro_percent) or pepsi_dro_percent < 0
            ):
        log.info('Warning, --pepsi-dro-percent cannot be negative.')
        return
    if pepsi_bulk_sld is not None and (
            not isfinite(pepsi_bulk_sld) or pepsi_bulk_sld <= 0
            ):
        log.info('Warning, --pepsi-bulk-sld must be greater than zero.')
        return
    if pepsi_ncoeff is not None and pepsi_ncoeff <= 0:
        log.info('Warning, --pepsi-ncoeff must be greater than zero.')
        return
    if pepsi_esmodel not in (0, 1):
        log.info('Warning, --pepsi-esmodel must be 0 or 1.')
        return

    # create different random seeds for the different cores
    # seeds created to the cores based on main seed are predictable
    RANDOMSEEDS.clear()
    for i in range(epochs):
        RANDOMSEEDS.append((i, random_seed + i))
    
    output_folder = make_folder_or_cwd(output_folder)
    init_files(log, Path(output_folder, LOGFILESNAME))
    log.info(T('Command'))
    log.info(S(libcli.get_cli_command()))

    # Sets back-calculator errors
    if custom_error:
        bc_errors = parse_bc_errors(custom_error)
    else:
        bc_errors = default_bc_errors
    if (
            saxs_amplitude_mode == 'ls-aligned'
            and saxs_pointwise_correction == 'on'
            and (
                not isfinite(bc_errors[saxs_name])
                or bc_errors[saxs_name] <= 0
                )
            ):
        log.info(
            'Warning, SAXS back-calculator uncertainty must be finite and '
            'positive when pointwise correction is enabled.'
            )
        return
    
    # Processes PDB files if given
    _istarfile = False
    if pdb_files:
        log.info(T('Reading conformer ensemble paths'))
        try:
            pdbs2operate = extract_from_tar(pdb_files, output=tmpdir, ext='.pdb')  # noqa: E501
            _istarfile = True
        except (OSError, TypeError):
            pdbs2operate = list(read_path_bundle(pdb_files, ext='pdb'))
            _istarfile = False
        log.info(S('done'))
        
        nconfs = len(pdbs2operate)
        pdbs2operate = os_sorted(pdbs2operate)
        pdb_names = [Path(path).name for path in pdbs2operate]
        s = Structure(pdbs2operate[0])
        s.build()
        nres = len(s.residues)
    
    if monads_only and (final_confs != 1 or reweight_active or residual_plots):
        raise ValueError('--monads-only uses -fc 1 without reweighting or residual plots.')
    if not monads_only and final_confs >= nconfs:
        log.info(
            "Warning, final number of conformations must be less than "
            "the total number of conformers in your ensemble."
            )
        return

    reweight_candidate_specs = None
    if reweight_combinatorial:
        raw_candidate_count = count_reweight_candidates(
            final_confs,
            parsed_reweight_values,
            reweight_mode,
            )
        if raw_candidate_count > reweight_max_combos:
            log.info(
                'Warning, combinatorial reweighting would test '
                f'{raw_candidate_count} candidate weight vectors '
                'during a single fixed-ensemble scan, which exceeds '
                f'--reweight-max-combos={reweight_max_combos}. '
                'Reduce --final-confs, reduce --reweight-values, or raise '
                '--reweight-max-combos explicitly.'
                )
            return

    if reweight_simplex or reweight_simplex_sampled:
        generated_candidates = list(generate_reweight_candidates(
            final_confs,
            parsed_reweight_values,
            reweight_mode,
            sample_count=reweight_simplex_samples,
            sample_seed=random_seed,
            ))
        if (reweight_simplex or reweight_simplex_sampled) and not generated_candidates:
            log.info(
                'Warning, the requested --reweight-values cannot form a '
                f'strictly positive {final_confs}-member vector that sums to 1.'
                )
            return
        reweight_candidate_specs = build_unique_candidate_specs(
            final_confs,
            generated_candidates,
            )
        if (
            (reweight_simplex or reweight_simplex_sampled)
            and len(reweight_candidate_specs) > reweight_max_combos
            ):
            log.info(
                'Warning, simplex reweighting would test '
                f'{len(reweight_candidate_specs)} candidate weight vectors '
                'during a single fixed-ensemble scan, which exceeds '
                f'--reweight-max-combos={reweight_max_combos}.'
                )
            return

    # Check to see experimental and back-calc files match
    log.info(T('Checking experimental and back-calculation data files'))
    filenames, tobc, _meta_errs = meta_data(data_files)
    if _meta_errs:
        for e in _meta_errs:
            log.info(S(str(e)))
        if filenames == {}:
            log.info(S('done'))
            return
    log.info(S('done'))

    # Parse experimental and given back-calculated files
    log.info(T('Parsing experimental and back-calculated files'))
    exp_data, _parse_errs = parse_data(
        filenames[parse_mode_exp],
        mode=parse_mode_exp
        )
    if _parse_errs:
        for e in _parse_errs:
            log.info(S(str(e)))

    if saxs_name in exp_data and (
            saxs_qrg_max is not None or saxs_qmax is not None
            ):
        exp_data[saxs_name].data = filter_saxs_frame(
            exp_data[saxs_name].data,
            qmax=saxs_qmax,
            rg=rg,
            qrg_max=saxs_qrg_max,
            )
        if exp_data[saxs_name].data.empty:
            log.info('Warning, SAXS q filtering removed every experimental point.')
            return

    # Auto-detect --ns and --smax from experimental SAXS q-grid
    if saxs_name in exp_data:
        exp_q = exp_data[saxs_name].data[exp_idx].astype(float).values
        n_exp_pts = len(exp_q)
        q_max_exp = float(exp_q.max())
        if ns is None:
            ns = max(n_exp_pts + 20, 101)
            log.info(S(f'Auto-detected --ns={ns} from {n_exp_pts} experimental SAXS points'))
        if smax is None:
            smax = round(q_max_exp * 1.05, 3)
            log.info(S(f'Auto-detected --smax={smax} from experimental q_max={q_max_exp:.4f}'))
    else:
        if ns is None:
            ns = 101
        if smax is None:
            smax = 0.5

    if reweight_active:
        weighted_modules = set(exp_data)
        if not weighted_modules.intersection((saxs_name, cs_name)):
            raise ValueError('Reweighting requires active SAXS or CS data')
        if reweight_driven_swaps and weighted_modules - {saxs_name, cs_name}:
            raise ValueError('Reweight-driven swaps support SAXS and CS objectives')

    if saxs_amplitude_mode == 'ls-aligned' and saxs_name not in exp_data:
        log.info(
            'Warning, --saxs-amplitude-mode ls-aligned requires SAXS '
            'experimental data.'
            )
        return

    if filenames[parse_mode_back]:
        back_data, _parse_errs = parse_data(
            filenames[parse_mode_back],
            parse_mode_back,
            bc_errors,
            )
        if _parse_errs:
            for e in _parse_errs:
                log.info(S(str(e)))
    log.info(S('done'))
    
    # START----CHECKS SPECIFIC MODULES------

    # Rebuild and align SAXS back-calculations onto the experimental q-grid.
    if saxs_name in filenames[parse_mode_back]:
        exp_indices = exp_data[saxs_name].data[exp_idx].values.tolist()
        back_data[saxs_name] = parse_saxs_json_to_stack(
            filenames[parse_mode_back][saxs_name],
            bc_errors[saxs_name],
            )
        back_data[saxs_name].data, back_data[saxs_name].mu = interpolate_saxs_profiles(
            exp_indices,
            back_data[saxs_name].mu,
            back_data[saxs_name].data.values,
            scale_factor=saxs_scale_factor,
            )

    # Checks if back-calculated CS data contains more atom names than exp.
    # Also aligns back-calc data to residues and atoms from exp
    if cs_name in filenames[parse_mode_back]:
        back_data[cs_name].data = parse_cs_json_to_frame(
            filenames[parse_mode_back][cs_name],
            exp_data[cs_name].data,
            chain_mode=cs_chain_mode,
            )
    
    # END-----CHECKS SPECIFIC MODULES-------
    
    if tobc:
        try:
            new_back_data = selective_calculator(
                pdbs2operate,
                filenames[parse_mode_exp],
                tobc,
                bc_errors,
                ncores,
                crysol_lm=lm,
                crysol_ns=ns,
                crysol_smax=smax,
                crysol_shell=shell,
                crysol_dns=dns,
                crysol_dro=dro,
                crysol_fb=fb,
                saxs_backend=saxs_backend,
                pepsi_dro_percent=pepsi_dro_percent,
                pepsi_bulk_sld=pepsi_bulk_sld,
                pepsi_ncoeff=pepsi_ncoeff,
                pepsi_esmodel=pepsi_esmodel,
                cs_ph=cs_ph,
                cs_chain_mode=cs_chain_mode,
                )
            
            if saxs_name in new_back_data:
                if save_saxs_profiles is not None:
                    stack = new_back_data[saxs_name]
                    profiles = {'format': stack.mu}
                    profiles.update(zip(pdb_names, stack.data.to_numpy().tolist()))
                    with Path(save_saxs_profiles).open('x') as handle:
                        json.dump(profiles, handle, allow_nan=False)
                exp_indices = exp_data[saxs_name].data[exp_idx].values.tolist()
                new_back_data[saxs_name].data, new_back_data[saxs_name].mu = interpolate_saxs_profiles(
                    exp_indices,
                    new_back_data[saxs_name].mu,
                    new_back_data[saxs_name].data.values,
                    scale_factor=saxs_scale_factor,
                    )
            
            if back_data:
                back_data = {**back_data, **new_back_data}
            else:
                back_data = new_back_data
        except UnboundLocalError:
            log.info(S('You must provide an ensemble of PDBs to perform back-calculations.'))  # noqa: E501
            return
    
    eisd_ens = XEISD(
        exp_data,
        back_data,
        nres,
        nconfs,
        saxs_dmax=saxs_dmax,
        saxs_amplitude_mode=saxs_amplitude_mode,
        saxs_pointwise_correction=saxs_pointwise_correction,
        )
    if monads_only:
        rows = []
        for index in range(nconfs):
            row = {'index': index, 'accepts': 0}
            for module in exp_data:
                _, metrics = eisd_ens.calc_scores(
                    module, 1, pre_ratios=pre_ratios, indices=[index],
                    )
                row[f'{module}_rmse'], row[f'{module}_score'] = metrics[:2]
                if module == saxs_name and saxs_amplitude_mode == 'ls-aligned':
                    row['saxs_ls_scale'], row['saxs_ls_chi2'] = metrics[3:5]
            rows.append(row)
        pd.DataFrame(rows).to_csv(Path(output_folder, 'results.csv'), index=False)
        pd.DataFrame(range(nconfs)).to_csv(
            Path(output_folder, 'indices.csv'), index=False, header=False,
            )
        if _istarfile:
            shutil.rmtree(tmpdir)
        return

    log.info(T('Starting Optimization Function'))
    if reweight_active:
        reweight_candidates_per_scan = (
            len(reweight_candidate_specs)
            if reweight_candidate_specs is not None
            else count_reweight_candidates(
                final_confs,
                parsed_reweight_values,
                reweight_mode,
                )
            )
        reweight_scans_per_epoch = num_exchange + 1 if reweight_driven_swaps else num_exchange
        total_reweight_scans = epochs * reweight_scans_per_epoch
        reweight_states_per_epoch = (
            reweight_candidates_per_scan * reweight_scans_per_epoch
            )
        total_reweight_states = epochs * reweight_states_per_epoch
        logfilesonly(S(
            'reweight workload: '
            f'{reweight_candidates_per_scan} candidate weights per fixed ensemble, '
            f'{reweight_scans_per_epoch} scans per epoch, '
            f'{reweight_states_per_epoch} weighted ensemble states per epoch, '
            f'{total_reweight_states} weighted ensemble states across {epochs} epochs'
            ))
        logfilesonly(S(
            f'total requested reweight scans across run: {total_reweight_scans}'
            ))
    if reweight_driven_swaps:
        logfilesonly(S(
            f'swap objective: best {reweight_mode} reweighted SAXS and/or CS score '
            f'using {len(parsed_reweight_values)} anchors '
            f'({parsed_reweight_values})'
            ))

    final_results = []
    final_indices = []
    final_best_jcoups = []

    execute = partial(
        report_on_crash,
        eisd_ens.optimize,
        final_size=final_confs,
        opt_type=mode,
        beta=mc_beta,
        iters=num_exchange,
        pre_ratios=pre_ratios,
        reweight=reweight_active,
        reweight_mode=reweight_mode,
        reweight_values=parsed_reweight_values,
        reweight_driven_swaps=reweight_driven_swaps,
        reweight_candidate_specs=reweight_candidate_specs,
        )
    execute_pool = pool_function(execute, RANDOMSEEDS, method='imap', ncores=ncores)  # noqa: E501
    
    for result in execute_pool:
        header = result[0]
        final_results.append(result[1])
        final_indices.append(result[2])
        if jc_name in filenames[parse_mode_exp]:
            final_best_jcoups.append(result[3])

    results_frame = pd.DataFrame(final_results, columns=header)
    indices_frame = pd.DataFrame(final_indices)
    results_frame.to_csv(
        Path(output_folder, 'results.csv'),
        index=False,
        )
    indices_frame.to_csv(
        Path(output_folder, 'indices.csv'),
        index=False,
        header=False
        )

    if residual_plots:
        if saxs_name not in exp_data:
            raise ValueError('--residual-plots requires SAXS observations.')
        optimization_reports(
            Path(output_folder, 'residuals'), exp_data, back_data,
            filenames[parse_mode_exp][saxs_name], nres, results_frame,
            indices_frame, num_exchange, mode, saxs_amplitude_mode,
            saxs_pointwise_correction, dmax=saxs_dmax, names=pdb_names,
            label=residual_label, reweight=reweight_active and saxs_name in weighted_modules,
            reweight_driven=reweight_driven_swaps,
            settings={'backend': saxs_backend, 'profile_scale': saxs_scale_factor,
                      'dmax': saxs_dmax, 'qmax_filter': saxs_qmax,
                      'qrg_filter': saxs_qrg_max, 'random_seed': random_seed},
            )

    if saxs_amplitude_mode == 'ls-aligned' and saxs_name in exp_data:
        write_saxs_synergy_log(
            Path(output_folder, '.saxs_synergy.log'),
            results_frame,
            indices_frame,
            exp_data,
            back_data,
            nres,
            final_confs,
            saxs_backend,
            saxs_scale_factor,
            saxs_dmax,
            saxs_pointwise_correction,
            pdb_names=pdb_names,
            reweight=reweight_active and saxs_name in weighted_modules,
            )

    if jc_name in filenames[parse_mode_exp]:
        pd.DataFrame(final_best_jcoups).to_csv(
            Path(output_folder, 'best_jcoups.csv'),
            index=False,
            header=False
            )
    
    if _istarfile:
        shutil.rmtree(tmpdir)

    log.info(T('Finished'))
    log.info(S(f'command: {libcli.get_cli_command()}'))
    return


if __name__ == '__main__':
    libcli.maincli(ap, main)
