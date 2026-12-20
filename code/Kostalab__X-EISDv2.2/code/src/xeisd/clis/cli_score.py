r"""
Main interface for scoring module of X-EISD.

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
    $ xeisd score \
        [--data-files] \
        [--pdb-structures] \
        [--nconfs] \
        [--nres] \
        [--custom-error] \
        [--output] \
        [--ncores]

OUTPUT:

"""
import csv
import gzip
import heapq
import json
import math
import os
import shutil
from functools import partial

import numpy as np
import pandas as pd
from idpconfgen.libs.libio import extract_from_tar, read_path_bundle
from idpconfgen.libs.libmulticore import pool_function
from idpconfgen.libs.libstructure import Structure
from natsort import os_sorted

from xeisd import Path, log
from xeisd.clis.score_args import TMPDIR, ap
from xeisd.components import (
    XEISD_TITLE,
    avg_bc_idx,
    cs_name,
    default_bc_errors,
    exp_atmID,
    exp_err,
    exp_idx,
    exp_val,
    eisd_modules,
    meta_data,
    parse_mode_back,
    parse_mode_exp,
    rmse_idx,
    saxs_name,
    score_idx,
    )
from xeisd.components.helper import (
    filter_saxs_frame,
    interpolate_saxs_profiles,
    parse_cs_json_to_frame,
    parse_saxs_json_to_stack,
    plot_saxs_overlay,
    selective_calculator,
    )
from xeisd.components.optimizer import REWEIGHT_MODE_SINGLE, XEISD
from xeisd.components import DEFAULT_RW_SINGLE_WEIGHTS
from xeisd.components.saxs_grid_plots import (
    SAXS_BACKENDS, grid_output_stem, write_ls_extreme_figures,
    )
from xeisd.components.parser import Stack, parse_bc_errors, parse_data
from xeisd.components.scorers import (
    calc_chi2_red,
    calc_gamma,
    calc_opt_params,
    calc_score,
    cs_optimization_ensemble,
    cs_profile_score,
    fit_saxs_amplitude,
    saxs_profile_score,
    saxs_optimization_ensemble,
    )
from xeisd.libs import libcli
from xeisd.logger import S, T, init_files, report_on_crash


LOGFILESNAME = '.xeisd_score'
PAIR_SCAN_CHUNK_SIZE = 100_000
PAIR_SCAN_PROGRESS_INTERVAL = 1_000_000
SAXS_METRIC_SUFFIXES = (
    'saxs_rmse',
    'saxs_score',
    'saxs_chi2',
    'saxs_ls_scale',
    'saxs_ls_chi2',
    )
def _weighted_least_squares_saxs(bc_saxs, exp_saxs, exp_sigma):
    """Fit a nonnegative SAXS amplitude and return scale and mean chi-square.

    Only experimental uncertainties define the weights. This diagnostic does
    not modify the profile supplied to the existing X-EISD equations.
    """
    return fit_saxs_amplitude(bc_saxs, exp_saxs, exp_sigma)


def _score_single_conformer(args):
    """Score one TES conformer for SAXS and optional chemical shifts."""
    tes_index, exp_data, bc_data, nres, saxs_dmax, *options = args
    saxs_amplitude_mode = options[0] if options else 'fixed'
    saxs_pointwise_correction = options[1] if len(options) > 1 else 'on'
    include_cs = options[2] if len(options) > 2 else False
    saxs_result = saxs_optimization_ensemble(
        exp_data,
        bc_data,
        [tes_index],
        1,
        nres,
        saxs_dmax=saxs_dmax,
        saxs_amplitude_mode=saxs_amplitude_mode,
        saxs_pointwise_correction=saxs_pointwise_correction,
        )
    rmse, score, bc_saxs, _error = saxs_result[:4]
    exp_saxs = exp_data[saxs_name].data[exp_val].values
    exp_sigma = exp_data[saxs_name].data['error'].values
    ls_scale, ls_chi2 = _weighted_least_squares_saxs(
        bc_saxs,
        exp_saxs,
        exp_sigma,
        )
    chi2_red = (
        calc_chi2_red(bc_saxs, exp_saxs, exp_sigma)
        if saxs_amplitude_mode == 'fixed'
        else saxs_result[5]
        )
    row = {
        'tes_index': tes_index,
        'saxs_rmse': rmse,
        'saxs_score': score,
        'saxs_chi2': chi2_red,
        'saxs_ls_scale': ls_scale,
        'saxs_ls_chi2': ls_chi2,
        }
    if include_cs:
        cs_result = cs_optimization_ensemble(
            exp_data,
            bc_data,
            1,
            [tes_index],
            )
        row['cs_rmse'] = cs_result[0]
        row['cs_score'] = cs_result[1]
        row['total_score'] = score + cs_result[1]
    return row


def _score_saxs_profile_batch(
        bc_saxs,
        exp_data,
        bc_data,
        nres,
        saxs_dmax=None,
        saxs_amplitude_mode='fixed',
        saxs_pointwise_correction='on',
        ):
    """Score a batch of SAXS profiles with the same equations as SAXS scoring."""
    exp_saxs = exp_data[saxs_name].data[exp_val].values
    exp_sigma = exp_data[saxs_name].data[exp_err].values

    if (
            saxs_amplitude_mode != 'fixed'
            or saxs_pointwise_correction != 'on'
            ):
        g = calc_gamma(
            exp_data[saxs_name].data.shape[0],
            nres,
            np.max(exp_data[saxs_name].data[exp_idx]),
            np.min(exp_data[saxs_name].data[exp_idx]),
            dmax=saxs_dmax,
            )
        result = saxs_profile_score(
            bc_saxs,
            exp_saxs,
            exp_sigma,
            bc_data[saxs_name].sigma,
            gamma=g,
            amplitude_mode=saxs_amplitude_mode,
            pointwise_correction=saxs_pointwise_correction,
            )
        return result[0], result[1], result[5]

    opt_params = calc_opt_params(
        bc_saxs,
        exp_saxs,
        exp_sigma,
        bc_data[saxs_name].sigma,
        )

    g = calc_gamma(
        exp_data[saxs_name].data.shape[0],
        nres,
        np.max(exp_data[saxs_name].data[exp_idx]),
        np.min(exp_data[saxs_name].data[exp_idx]),
        dmax=saxs_dmax,
        )

    f, _f_comps = calc_score(
        bc_saxs,
        exp_saxs,
        exp_sigma,
        bc_data[saxs_name].sigma,
        opt_params,
        gamma=g,
        )

    error = (exp_saxs - bc_saxs) ** 2
    rmse = np.nanmean(error, axis=1) ** 0.5
    score = np.nansum(f, axis=1)
    chi2_red = np.nanmean(((exp_saxs - bc_saxs) / exp_sigma) ** 2, axis=1)

    return rmse, score, chi2_red


def _score_cs_profile_batch(bc_cs, exp_data, bc_data):
    """Score a batch of merged chemical-shift profiles."""
    exp_cs = exp_data[cs_name].data[exp_val].values
    exp_sigma = exp_data[cs_name].data[exp_err].values
    atom_types = exp_data[cs_name].data[exp_atmID].values
    bc_sigma = np.asarray([
        bc_data[cs_name].sigma[atom_type]
        for atom_type in atom_types
        ])

    rmse, score, _, _ = cs_profile_score(bc_cs, exp_cs, exp_sigma, bc_sigma)
    return rmse, score


def _score_backend_profile_batch(
        backend,
        profiles,
        exp_data,
        backend_stack,
        nres,
        saxs_dmax=None,
        saxs_amplitude_mode='fixed',
        saxs_pointwise_correction='on',
        ):
    """Return one backend's prefixed SAXS metrics for a profile batch."""
    backend_data = {saxs_name: backend_stack}
    rmse, score, chi2_red = _score_saxs_profile_batch(
        profiles,
        exp_data,
        backend_data,
        nres,
        saxs_dmax=saxs_dmax,
        saxs_amplitude_mode=saxs_amplitude_mode,
        saxs_pointwise_correction=saxs_pointwise_correction,
        )
    ls_scale, ls_chi2 = _weighted_least_squares_saxs(
        profiles,
        exp_data[saxs_name].data[exp_val].values,
        exp_data[saxs_name].data[exp_err].values,
        )
    return {
        f'{backend}_saxs_rmse': np.asarray(rmse),
        f'{backend}_saxs_score': np.asarray(score),
        f'{backend}_saxs_chi2': np.asarray(chi2_red),
        f'{backend}_saxs_ls_scale': np.asarray(ls_scale),
        f'{backend}_saxs_ls_chi2': np.asarray(ls_chi2),
        }


def _score_dual_single_conformers(
        exp_data,
        backend_stacks,
        nres,
        nconfs,
        indices=None,
        pdbs2operate=None,
        saxs_dmax=None,
        saxs_amplitude_mode='fixed',
        saxs_pointwise_correction='on',
        ):
    """Build the backend-explicit single-conformer score table."""
    if indices is None:
        indices = np.arange(nconfs, dtype=int)
    else:
        indices = np.asarray(indices, dtype=int)
    data = {'tes_index': indices}
    for backend in SAXS_BACKENDS:
        profiles = backend_stacks[backend].data.values[indices]
        data.update(_score_backend_profile_batch(
            backend,
            profiles,
            exp_data,
            backend_stacks[backend],
            nres,
            saxs_dmax=saxs_dmax,
            saxs_amplitude_mode=saxs_amplitude_mode,
            saxs_pointwise_correction=saxs_pointwise_correction,
            ))
    frame = pd.DataFrame(data)

    if pdbs2operate is not None:
        frame['pdb_name'] = [
            os.path.basename(pdbs2operate[index]) for index in indices
            ]
    return frame


def _select_dual_ls_extremes(frame, pair_mode=False):
    """Return deterministic lowest/highest LS-chi2 rows per backend."""
    index_columns = (
        ['tes_index_1', 'tes_index_2'] if pair_mode else ['tes_index']
        )
    selections = {}
    for backend in SAXS_BACKENDS:
        metric = f'{backend}_saxs_ls_chi2'
        required = [metric, *index_columns]
        missing = sorted(set(required).difference(frame.columns))
        if missing:
            raise ValueError(f'Cannot select {backend} LS extremes; missing {missing}.')
        finite = frame.loc[np.isfinite(frame[metric].to_numpy(dtype=float))]
        if finite.empty:
            raise ValueError(f'No finite {metric} values are available for plotting.')
        best = finite.sort_values(
            [metric, *index_columns],
            ascending=[True, *([True] * len(index_columns))],
            ).iloc[0]
        worst = finite.sort_values(
            [metric, *index_columns],
            ascending=[False, *([True] * len(index_columns))],
            ).iloc[0]
        selections[backend] = {
            'best': best.to_dict(),
            'worst': worst.to_dict(),
            }
    return selections


def _dual_pair_output_fields(
        include_pdb_names,
        ):
    """Return the combined dual-backend pair output schema."""
    fields = ['tes_index_1', 'tes_index_2']
    for backend in SAXS_BACKENDS:
        fields.extend(f'{backend}_{suffix}' for suffix in SAXS_METRIC_SUFFIXES)
    if include_pdb_names:
        fields.extend(['pdb_name_1', 'pdb_name_2'])
    return fields


def _make_dual_pair_row(
        idx_1,
        idx_2,
        backend_metrics,
        row_index,
        pdb_names,
        ):
    """Build one combined dual-backend pair row."""
    first = int(idx_1)
    second = int(idx_2)
    row = {'tes_index_1': first, 'tes_index_2': second}
    for metrics in backend_metrics.values():
        for column, values in metrics.items():
            row[column] = float(values[row_index])
    if pdb_names is not None:
        row['pdb_name_1'] = pdb_names[first]
        row['pdb_name_2'] = pdb_names[second]
    return row


def _update_metric_top_heap(heap, row, metric_column, top_n, ascending):
    """Retain deterministic top rows for one backend metric."""
    if top_n <= 0:
        return
    value = float(row[metric_column])
    primary = -value if ascending else value
    key = (primary, -row['tes_index_1'], -row['tes_index_2'])
    item = (key, row.copy())
    if len(heap) < top_n:
        heapq.heappush(heap, item)
    elif key > heap[0][0]:
        heapq.heapreplace(heap, item)


def _update_ls_extreme_rows(extremes, backend, row):
    """Track deterministic minimum and maximum LS-chi2 pair rows."""
    metric = f'{backend}_saxs_ls_chi2'
    value = float(row[metric])
    if not math.isfinite(value):
        return
    indices = (int(row['tes_index_1']), int(row['tes_index_2']))
    best = extremes[backend]['best']
    worst = extremes[backend]['worst']
    if (
            best is None
            or value < float(best[metric])
            or (value == float(best[metric]) and indices < (
                int(best['tes_index_1']), int(best['tes_index_2'])
                ))
            ):
        extremes[backend]['best'] = row.copy()
    if (
            worst is None
            or value > float(worst[metric])
            or (value == float(worst[metric]) and indices < (
                int(worst['tes_index_1']), int(worst['tes_index_2'])
                ))
            ):
        extremes[backend]['worst'] = row.copy()


def _open_pair_output(output_path):
    """Open pair-scan output as text, gzip-compressed when requested."""
    if str(output_path).endswith('.gz'):
        return gzip.open(output_path, mode='wt', newline='')
    return open(output_path, mode='w', newline='')


def _pair_output_fields(
        include_pdb_names,
        include_cs=False,
        ):
    """Return pair-scan output columns."""
    fields = [
        'tes_index_1',
        'tes_index_2',
        'saxs_rmse',
        'saxs_score',
        'saxs_chi2',
        'saxs_ls_scale',
        'saxs_ls_chi2',
        ]
    if include_cs:
        fields.extend(['cs_rmse', 'cs_score', 'total_score'])
    if include_pdb_names:
        fields.extend(['pdb_name_1', 'pdb_name_2'])
    return fields


def _make_pair_row(
        idx_1,
        idx_2,
        rmse,
        score,
        chi2_red,
        ls_scale,
        ls_chi2,
        pdb_names,
        cs_rmse=None,
        cs_score=None,
        ):
    """Build one pair-scan row dictionary."""
    row = {
        'tes_index_1': int(idx_1),
        'tes_index_2': int(idx_2),
        'saxs_rmse': float(rmse),
        'saxs_score': float(score),
        'saxs_chi2': float(chi2_red),
        'saxs_ls_scale': float(ls_scale),
        'saxs_ls_chi2': float(ls_chi2),
        }
    if cs_score is not None:
        row['cs_rmse'] = float(cs_rmse)
        row['cs_score'] = float(cs_score)
        row['total_score'] = float(score + cs_score)
    if pdb_names is not None:
        row['pdb_name_1'] = pdb_names[int(idx_1)]
        row['pdb_name_2'] = pdb_names[int(idx_2)]
    return row


def _update_pair_top_heaps(score_heap, rmse_heap, ls_heap, row, top_n):
    """Track top score, RMSE, and least-squares rows without storing all."""
    if top_n <= 0:
        return

    score_key = (
        row['saxs_score'],
        -row['tes_index_1'],
        -row['tes_index_2'],
        )
    score_item = (score_key, row.copy())
    if len(score_heap) < top_n:
        heapq.heappush(score_heap, score_item)
    elif score_key > score_heap[0][0]:
        heapq.heapreplace(score_heap, score_item)

    rmse_key = (
        -row['saxs_rmse'],
        -row['tes_index_1'],
        -row['tes_index_2'],
        )
    rmse_item = (rmse_key, row.copy())
    if len(rmse_heap) < top_n:
        heapq.heappush(rmse_heap, rmse_item)
    elif rmse_key > rmse_heap[0][0]:
        heapq.heapreplace(rmse_heap, rmse_item)

    ls_key = (
        -row['saxs_ls_chi2'],
        -row['tes_index_1'],
        -row['tes_index_2'],
        )
    ls_item = (ls_key, row.copy())
    if len(ls_heap) < top_n:
        heapq.heappush(ls_heap, ls_item)
    elif ls_key > ls_heap[0][0]:
        heapq.heapreplace(ls_heap, ls_item)


def _write_pair_summary_csv(rows, output_path, sort_by, ascending, fields=None):
    """Write a small sorted pair-scan summary CSV."""
    df = pd.DataFrame(rows) if rows else pd.DataFrame(columns=fields)
    if not df.empty:
        df = df.sort_values(
            [sort_by, 'tes_index_1', 'tes_index_2'],
            ascending=[ascending, True, True],
            )
    df.to_csv(output_path, index=False)


def _best_single_reference(ref_df):
    """Load the best one-conformer reference row by highest SAXS score."""
    best = ref_df.sort_values(
        ['saxs_score'],
        ascending=[False],
        ).iloc[0]

    reference = {
        'best_single_saxs_score': float(best['saxs_score']),
        'best_single_saxs_rmse': float(best['saxs_rmse']),
        }
    if 'tes_index' in ref_df.columns:
        reference['best_single_tes_index'] = int(best['tes_index'])
    if 'pdb_name' in ref_df.columns:
        reference['best_single_pdb_name'] = best['pdb_name']
    return reference


def _safe_exp(value):
    """Return exp(value), using inf when the difference is too large."""
    try:
        return math.exp(value)
    except OverflowError:
        return float('inf')


def _write_pair_comparison_csv(best_pair, singles, output_path):
    """Write best-pair versus best-single comparison CSV."""
    row = {
        'best_single_tes_index': '',
        'best_single_pdb_name': '',
        'best_single_saxs_score': '',
        'best_single_saxs_rmse': '',
        'best_pair_tes_index_1': best_pair.get('tes_index_1', ''),
        'best_pair_tes_index_2': best_pair.get('tes_index_2', ''),
        'best_pair_pdb_name_1': best_pair.get('pdb_name_1', ''),
        'best_pair_pdb_name_2': best_pair.get('pdb_name_2', ''),
        'best_pair_saxs_score': best_pair.get('saxs_score', ''),
        'best_pair_saxs_rmse': best_pair.get('saxs_rmse', ''),
        'best_pair_saxs_chi2': best_pair.get('saxs_chi2', ''),
        'log_score_delta': '',
        'likelihood_ratio': '',
        'likelihood_percent': '',
        'pair_exceeds_best_single': '',
        }

    if best_pair:
        reference = _best_single_reference(singles)
        row.update(reference)
        delta = (
            float(best_pair['saxs_score'])
            - float(reference['best_single_saxs_score'])
            )
        likelihood_ratio = _safe_exp(delta)
        row['log_score_delta'] = delta
        row['likelihood_ratio'] = likelihood_ratio
        row['likelihood_percent'] = (likelihood_ratio - 1.0) * 100.0
        row['pair_exceeds_best_single'] = delta > 0.0

    pd.DataFrame([row]).to_csv(output_path, index=False)


def _write_combined_pair_comparison_csv(best_pair, singles, output_path):
    """Compare the best SAXS+CS pair with its matched best monad."""
    row = {
        'best_single_tes_index': '',
        'best_single_pdb_name': '',
        'best_single_saxs_score': '',
        'best_single_cs_score': '',
        'best_single_total_score': '',
        'best_pair_tes_index_1': best_pair.get('tes_index_1', ''),
        'best_pair_tes_index_2': best_pair.get('tes_index_2', ''),
        'best_pair_pdb_name_1': best_pair.get('pdb_name_1', ''),
        'best_pair_pdb_name_2': best_pair.get('pdb_name_2', ''),
        'best_pair_saxs_score': best_pair.get('saxs_score', ''),
        'best_pair_cs_score': best_pair.get('cs_score', ''),
        'best_pair_total_score': best_pair.get('total_score', ''),
        'total_log_score_delta': '',
        'likelihood_ratio': '',
        'likelihood_percent': '',
        'pair_exceeds_best_single': '',
        }

    if best_pair:
        sort_columns = ['total_score']
        ascending = [False]
        if 'tes_index' in singles.columns:
            sort_columns.append('tes_index')
            ascending.append(True)
        best_single = singles.sort_values(
            sort_columns,
            ascending=ascending,
            ).iloc[0]
        if 'tes_index' in singles.columns:
            row['best_single_tes_index'] = int(best_single['tes_index'])
        if 'pdb_name' in singles.columns:
            row['best_single_pdb_name'] = best_single['pdb_name']
        row['best_single_saxs_score'] = float(best_single['saxs_score'])
        row['best_single_cs_score'] = float(best_single['cs_score'])
        row['best_single_total_score'] = float(best_single['total_score'])
        delta = (
            float(best_pair['total_score'])
            - float(best_single['total_score'])
            )
        likelihood_ratio = _safe_exp(delta)
        row['total_log_score_delta'] = delta
        row['likelihood_ratio'] = likelihood_ratio
        row['likelihood_percent'] = (likelihood_ratio - 1.0) * 100.0
        row['pair_exceeds_best_single'] = delta > 1e-12

    pd.DataFrame([row]).to_csv(output_path, index=False)


def _iter_pair_index_chunks(nconfs, chunk_size, candidate_indices=None):
    """Yield unordered TES index-pair chunks."""
    if candidate_indices is None:
        candidate_indices = np.arange(nconfs, dtype=int)
    else:
        candidate_indices = np.asarray(candidate_indices, dtype=int)
    idx_1 = []
    idx_2 = []
    for first_position, first_idx in enumerate(candidate_indices[:-1]):
        for second_idx in candidate_indices[first_position + 1:]:
            idx_1.append(first_idx)
            idx_2.append(second_idx)
            if len(idx_1) >= chunk_size:
                yield (
                    np.asarray(idx_1, dtype=np.int64),
                    np.asarray(idx_2, dtype=np.int64),
                    )
                idx_1 = []
                idx_2 = []
    if idx_1:
        yield (
            np.asarray(idx_1, dtype=np.int64),
            np.asarray(idx_2, dtype=np.int64),
            )


def _score_conformer_pairs(
        exp_data,
        bc_data,
        nres,
        nconfs,
        output_path,
        top_n,
        singles=None,
        pdbs2operate=None,
        saxs_dmax=None,
        saxs_amplitude_mode='fixed',
        saxs_pointwise_correction='on',
        include_cs=False,
        candidate_indices=None,
        chunk_size=PAIR_SCAN_CHUNK_SIZE,
        progress_interval=PAIR_SCAN_PROGRESS_INTERVAL,
        ):
    """Exhaustively score every unordered two-conformer SAXS ensemble."""
    if top_n <= 0:
        raise ValueError('--grid-search-2-top-n must be greater than 0.')

    output_dir = os.path.dirname(str(output_path))
    if output_dir:
        os.makedirs(output_dir, exist_ok=True)

    pdb_names = None
    if pdbs2operate is not None:
        pdb_names = [os.path.basename(pdb_path) for pdb_path in pdbs2operate]

    fields = _pair_output_fields(
        pdb_names is not None,
        include_cs=include_cs,
        )
    base_path = grid_output_stem(output_path)
    top_score_path = f'{base_path}_top_score.csv'
    top_rmse_path = f'{base_path}_top_rmse.csv'
    top_ls_path = f'{base_path}_top_ls.csv'
    comparison_path = f'{base_path}_comparison_to_per_conformer.csv' if singles is not None else None
    top_total_path = f'{base_path}_top_total.csv' if include_cs else None
    combined_comparison_path = (
        f'{base_path}_combined_comparison_to_per_conformer.csv'
        if include_cs and singles is not None else None
        )

    score_heap = []
    rmse_heap = []
    ls_heap = []
    total_heap = []
    if candidate_indices is None:
        candidate_indices = np.arange(nconfs, dtype=int)
    else:
        candidate_indices = np.asarray(candidate_indices, dtype=int)
    total_pairs = candidate_indices.size * (candidate_indices.size - 1) // 2
    scored_pairs = 0
    processed = 0
    next_progress = progress_interval
    best_score_seen = float('-inf')
    bc_values = bc_data[saxs_name].data.values
    cs_values = bc_data[cs_name].data.values if include_cs else None

    with _open_pair_output(output_path) as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()

        for idx_1, idx_2 in _iter_pair_index_chunks(
                nconfs, chunk_size, candidate_indices
                ):
            pair_profiles = (bc_values[idx_1, :] + bc_values[idx_2, :]) / 2.0
            rmse, score, chi2_red = _score_saxs_profile_batch(
                pair_profiles,
                exp_data,
                bc_data,
                nres,
                saxs_dmax=saxs_dmax,
                saxs_amplitude_mode=saxs_amplitude_mode,
                saxs_pointwise_correction=saxs_pointwise_correction,
                )
            ls_scale, ls_chi2 = _weighted_least_squares_saxs(
                pair_profiles,
                exp_data[saxs_name].data[exp_val].values,
                exp_data[saxs_name].data[exp_err].values,
                )
            if include_cs:
                pair_cs = (cs_values[idx_1, :] + cs_values[idx_2, :]) / 2.0
                cs_rmse, cs_score = _score_cs_profile_batch(
                    pair_cs,
                    exp_data,
                    bc_data,
                    )
            else:
                cs_rmse = cs_score = None

            for row_idx, first_idx in enumerate(idx_1):
                row = _make_pair_row(
                    first_idx,
                    idx_2[row_idx],
                    rmse[row_idx],
                    score[row_idx],
                    chi2_red[row_idx],
                    ls_scale[row_idx],
                    ls_chi2[row_idx],
                    pdb_names,
                    cs_rmse=None if cs_rmse is None else cs_rmse[row_idx],
                    cs_score=None if cs_score is None else cs_score[row_idx],
                    )
                writer.writerow(row)
                _update_pair_top_heaps(
                    score_heap,
                    rmse_heap,
                    ls_heap,
                    row,
                    top_n,
                    )
                if include_cs:
                    _update_metric_top_heap(
                        total_heap,
                        row,
                        'total_score',
                        top_n,
                        ascending=False,
                        )
                if row['saxs_score'] > best_score_seen:
                    best_score_seen = row['saxs_score']

            processed += len(idx_1)
            scored_pairs += len(idx_1)
            if processed >= next_progress:
                log.info(S(
                    f'pair scan progress: {processed} pairs; '
                    f'current best saxs_score={best_score_seen}'
                    ))
                while next_progress <= processed:
                    next_progress += progress_interval

    top_score_rows = [
        item[1]
        for item in sorted(
            score_heap,
            key=lambda item: (
                item[1]['saxs_score'],
                -item[1]['tes_index_1'],
                -item[1]['tes_index_2'],
                ),
            reverse=True,
            )
        ]
    top_rmse_rows = [
        item[1]
        for item in sorted(
            rmse_heap,
            key=lambda item: (
                item[1]['saxs_rmse'],
                item[1]['tes_index_1'],
                item[1]['tes_index_2'],
                ),
            )
        ]
    top_ls_rows = [
        item[1]
        for item in sorted(
            ls_heap,
            key=lambda item: (
                item[1]['saxs_ls_chi2'],
                item[1]['tes_index_1'],
                item[1]['tes_index_2'],
                ),
            )
        ]

    _write_pair_summary_csv(
        top_score_rows,
        top_score_path,
        sort_by='saxs_score',
        ascending=False,
        fields=fields,
        )
    _write_pair_summary_csv(
        top_rmse_rows,
        top_rmse_path,
        sort_by='saxs_rmse',
        ascending=True,
        fields=fields,
        )
    _write_pair_summary_csv(
        top_ls_rows,
        top_ls_path,
        sort_by='saxs_ls_chi2',
        ascending=True,
        fields=fields,
        )

    if include_cs:
        top_total_rows = [item[1] for item in total_heap]
        _write_pair_summary_csv(
            top_total_rows,
            top_total_path,
            sort_by='total_score',
            ascending=False,
            fields=fields,
            )
    else:
        top_total_rows = []

    best_pair = top_score_rows[0] if top_score_rows else {}
    if singles is not None:
        _write_pair_comparison_csv(best_pair, singles, comparison_path)
    if include_cs:
        best_total_pair = sorted(
            top_total_rows,
            key=lambda row: (
                -row['total_score'],
                row['tes_index_1'],
                row['tes_index_2'],
                ),
            )[0]
        if singles is not None:
            _write_combined_pair_comparison_csv(
                best_total_pair, singles, combined_comparison_path,
                )
    else:
        best_total_pair = {}

    return {
        'output_path': output_path,
        'total_pairs': scored_pairs,
        'top_score_path': top_score_path,
        'top_rmse_path': top_rmse_path,
        'top_ls_path': top_ls_path,
        'comparison_path': comparison_path,
        'top_total_path': top_total_path,
        'combined_comparison_path': combined_comparison_path,
        'best_pair': best_pair,
        'best_total_pair': best_total_pair,
        }


def _write_backend_pair_comparison_csv(
        backend,
        best_pair,
        singles,
        output_path,
        ):
    """Write one backend's best-diad versus best-single comparison."""
    score_column = f'{backend}_saxs_score'
    rmse_column = f'{backend}_saxs_rmse'
    chi2_column = f'{backend}_saxs_chi2'
    row = {
        'backend': backend,
        'best_single_tes_index': '',
        'best_single_pdb_name': '',
        'best_single_saxs_score': '',
        'best_single_saxs_rmse': '',
        'best_pair_tes_index_1': best_pair.get('tes_index_1', ''),
        'best_pair_tes_index_2': best_pair.get('tes_index_2', ''),
        'best_pair_pdb_name_1': best_pair.get('pdb_name_1', ''),
        'best_pair_pdb_name_2': best_pair.get('pdb_name_2', ''),
        'best_pair_saxs_score': best_pair.get(score_column, ''),
        'best_pair_saxs_rmse': best_pair.get(rmse_column, ''),
        'best_pair_saxs_chi2': best_pair.get(chi2_column, ''),
        'log_score_delta': '',
        'likelihood_ratio': '',
        'likelihood_percent': '',
        'pair_exceeds_best_single': '',
        }
    if best_pair:
        best_single = singles.sort_values(
            [score_column, 'tes_index'],
            ascending=[False, True],
            ).iloc[0]
        row['best_single_saxs_score'] = float(best_single[score_column])
        row['best_single_saxs_rmse'] = float(best_single[rmse_column])
        if 'tes_index' in singles.columns:
            row['best_single_tes_index'] = int(best_single['tes_index'])
        if 'pdb_name' in singles.columns:
            row['best_single_pdb_name'] = best_single['pdb_name']
        delta = float(best_pair[score_column]) - float(best_single[score_column])
        likelihood_ratio = _safe_exp(delta)
        row['log_score_delta'] = delta
        row['likelihood_ratio'] = likelihood_ratio
        row['likelihood_percent'] = (likelihood_ratio - 1.0) * 100.0
        row['pair_exceeds_best_single'] = delta > 0.0
    pd.DataFrame([row]).to_csv(output_path, index=False)


def _score_conformer_pairs_dual(
        exp_data,
        backend_stacks,
        nres,
        nconfs,
        output_path,
        top_n,
        singles=None,
        pdbs2operate=None,
        saxs_dmax=None,
        candidate_indices=None,
        saxs_amplitude_mode='fixed',
        saxs_pointwise_correction='on',
        chunk_size=PAIR_SCAN_CHUNK_SIZE,
        progress_interval=PAIR_SCAN_PROGRESS_INTERVAL,
        ):
    """Stream every unordered pair with independent backend metrics."""
    if top_n <= 0:
        raise ValueError('--grid-search-2-top-n must be greater than 0.')
    output_dir = os.path.dirname(str(output_path))
    if output_dir:
        os.makedirs(output_dir, exist_ok=True)

    pdb_names = None
    if pdbs2operate is not None:
        pdb_names = [os.path.basename(path) for path in pdbs2operate]
    fields = _dual_pair_output_fields(
        pdb_names is not None,
        )
    base_path = grid_output_stem(output_path)
    top_paths = {}
    comparison_paths = {}
    heaps = {}
    for backend in SAXS_BACKENDS:
        for metric, ascending in (('score', False), ('rmse', True), ('ls', True)):
            top_paths[(backend, metric)] = f'{base_path}_top_{backend}_{metric}.csv'
            heaps[(backend, metric)] = []
        if singles is not None:
            comparison_paths[backend] = f'{base_path}_{backend}_comparison_to_per_conformer.csv'

    if candidate_indices is None:
        candidate_indices = np.arange(nconfs, dtype=int)
    else:
        candidate_indices = np.asarray(candidate_indices, dtype=int)
    total_pairs = candidate_indices.size * (candidate_indices.size - 1) // 2
    scored_pairs = 0
    processed = 0
    next_progress = progress_interval
    best_scores = {backend: float('-inf') for backend in SAXS_BACKENDS}
    ls_extremes = {
        backend: {'best': None, 'worst': None}
        for backend in SAXS_BACKENDS
        }
    values_by_backend = {
        backend: backend_stacks[backend].data.values
        for backend in SAXS_BACKENDS
        }

    with _open_pair_output(output_path) as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for idx_1, idx_2 in _iter_pair_index_chunks(
                nconfs, chunk_size, candidate_indices
                ):
            backend_metrics = {}
            for backend in SAXS_BACKENDS:
                values = values_by_backend[backend]
                pair_profiles = (values[idx_1, :] + values[idx_2, :]) / 2.0
                backend_metrics[backend] = _score_backend_profile_batch(
                    backend,
                    pair_profiles,
                    exp_data,
                    backend_stacks[backend],
                    nres,
                    saxs_dmax=saxs_dmax,
                    saxs_amplitude_mode=saxs_amplitude_mode,
                    saxs_pointwise_correction=saxs_pointwise_correction,
                    )

            for row_index, first_idx in enumerate(idx_1):
                row = _make_dual_pair_row(
                    first_idx,
                    idx_2[row_index],
                    backend_metrics,
                    row_index,
                    pdb_names,
                    )
                writer.writerow(row)
                for backend in SAXS_BACKENDS:
                    _update_metric_top_heap(
                        heaps[(backend, 'score')], row,
                        f'{backend}_saxs_score', top_n, ascending=False,
                        )
                    _update_metric_top_heap(
                        heaps[(backend, 'rmse')], row,
                        f'{backend}_saxs_rmse', top_n, ascending=True,
                        )
                    _update_metric_top_heap(
                        heaps[(backend, 'ls')], row,
                        f'{backend}_saxs_ls_chi2', top_n, ascending=True,
                        )
                    _update_ls_extreme_rows(ls_extremes, backend, row)
                    best_scores[backend] = max(
                        best_scores[backend], row[f'{backend}_saxs_score']
                        )

            processed += len(idx_1)
            scored_pairs += len(idx_1)
            if processed >= next_progress:
                best_text = ', '.join(
                    f'{backend}={best_scores[backend]}' for backend in SAXS_BACKENDS
                    )
                log.info(S(
                    f'dual pair scan progress: {processed} pairs; '
                    f'best scores: {best_text}'
                    ))
                while next_progress <= processed:
                    next_progress += progress_interval

    best_pairs = {}
    for backend in SAXS_BACKENDS:
        metric_specs = {
            'score': (f'{backend}_saxs_score', False),
            'rmse': (f'{backend}_saxs_rmse', True),
            'ls': (f'{backend}_saxs_ls_chi2', True),
            }
        for metric, (column, ascending) in metric_specs.items():
            rows = [item[1] for item in heaps[(backend, metric)]]
            _write_pair_summary_csv(
                rows,
                top_paths[(backend, metric)],
                sort_by=column,
                ascending=ascending,
                fields=fields,
                )
            if metric == 'score':
                ordered = sorted(
                    rows,
                    key=lambda row: (
                        -row[column], row['tes_index_1'], row['tes_index_2']
                        ),
                    )
                best_pairs[backend] = ordered[0] if ordered else {}
        if singles is not None:
            _write_backend_pair_comparison_csv(
                backend, best_pairs[backend], singles, comparison_paths[backend],
                )

    summary = {
        'output_path': output_path,
        'total_pairs': scored_pairs,
        'top_paths': top_paths,
        'comparison_paths': comparison_paths,
        'best_pairs': best_pairs,
        'ls_extremes': ls_extremes,
        }
    return summary


def _run_dual_saxs_outputs(
        exp_data,
        backend_stacks,
        nres,
        nconfs,
        output,
        per_conformer=False,
        per_conformer_output='per_conformer_scores.csv',
        per_conformer_pairs=False,
        per_conformer_pairs_output='per_conformer_pairs.csv.gz',
        per_conformer_pairs_top_n=100,
        pdbs2operate=None,
        saxs_dmax=None,
        plot=False,
        plot_saxs_ls_extremes=False,
        candidate_indices=None,
        saxs_amplitude_mode='fixed',
        saxs_pointwise_correction='on',
        residual_plots=False,
        residual_label=None,
        residual_source=None,
        residual_settings=None,
        ):
    """Score and report two backend SAXS stacks without combining them."""
    output_payload = {}
    if candidate_indices is None:
        indices = np.arange(nconfs, dtype=int)
    else:
        indices = np.asarray(candidate_indices, dtype=int)
    ensemble_size = indices.size
    residual_report = None
    if residual_plots:
        from xeisd.components.saxs_residuals import add_legacy_candidate, legacy_reports
        residual_report, residual_gamma = legacy_reports(
            f'{os.path.splitext(str(output))[0]}_residuals', exp_data, None,
            residual_source, nres, saxs_dmax, residual_label, residual_settings,
            )
        residual_names = ([os.path.basename(path) for path in pdbs2operate]
                          if pdbs2operate is not None else None)
        residual_options = dict(names=residual_names, amplitude=saxs_amplitude_mode,
                                pointwise=saxs_pointwise_correction)
    log.info(T('Starting dual-backend SAXS scoring function'))
    for backend in SAXS_BACKENDS:
        backend_data = {saxs_name: backend_stacks[backend]}
        saxs_result = saxs_optimization_ensemble(
            exp_data,
            backend_data,
            indices,
            ensemble_size,
            nres,
            saxs_dmax=saxs_dmax,
            saxs_amplitude_mode=saxs_amplitude_mode,
            saxs_pointwise_correction=saxs_pointwise_correction,
            )
        rmse, score, average, _error = saxs_result[:4]
        output_payload[f'saxs_{backend}'] = {
            'rmse': float(rmse),
            'score': float(score),
            'avg_bc_value': np.asarray(average).tolist(),
            }
        if residual_report is not None:
            add_legacy_candidate(
                residual_report, residual_gamma, backend_data, indices, score,
                f'{backend}_scored_ensemble', group=f'{backend}_scored_ensemble',
                **residual_options,
                )
    log.info(S('done'))

    output_dir = os.path.dirname(str(output))
    if output_dir:
        os.makedirs(output_dir, exist_ok=True)
    with open(output, mode='w') as fout:
        fout.write(json.dumps(output_payload, indent=4))
    for backend in SAXS_BACKENDS:
        values = output_payload[f'saxs_{backend}']
        log.info(S(
            f'{backend.upper()} SAXS Score = {values["score"]}; '
            f'RMSE = {values["rmse"]}'
            ))

    singles = None
    if per_conformer:
        log.info(T('Dual-backend grid search 1 SAXS scoring'))
        singles = _score_dual_single_conformers(
            exp_data,
            backend_stacks,
            nres,
            nconfs,
            indices=indices,
            pdbs2operate=pdbs2operate,
            saxs_dmax=saxs_dmax,
            saxs_amplitude_mode=saxs_amplitude_mode,
            saxs_pointwise_correction=saxs_pointwise_correction,
            )
        single_dir = os.path.dirname(str(per_conformer_output))
        if single_dir:
            os.makedirs(single_dir, exist_ok=True)
        singles.to_csv(per_conformer_output, index=False)
        log.info(S(f'Grid search 1 CSV written to {per_conformer_output}'))
        if residual_report is not None:
            for _, row in singles.iterrows():
                for backend in SAXS_BACKENDS:
                    add_legacy_candidate(
                        residual_report, residual_gamma, {saxs_name: backend_stacks[backend]},
                        [int(row['tes_index'])], row[f'{backend}_saxs_score'],
                        f"{backend}_single_{int(row['tes_index'])}",
                        group=f'{backend}_single_conformers', **residual_options,
                        )
        if plot_saxs_ls_extremes:
            plot_paths = write_ls_extreme_figures(
                exp_data,
                backend_stacks,
                _select_dual_ls_extremes(singles, pair_mode=False),
                nres,
                per_conformer_output,
                saxs_dmax=saxs_dmax,
                saxs_amplitude_mode=saxs_amplitude_mode,
                saxs_pointwise_correction=saxs_pointwise_correction,
                )
            log.info(S(
                'Single-conformer LS-extreme figures written to '
                f'{plot_paths["ls_png"]} and {plot_paths["nuisance_png"]}'
                ))

    if per_conformer_pairs:
        log.info(T('Dual-backend grid search 2 SAXS scoring'))
        summary = _score_conformer_pairs_dual(
            exp_data,
            backend_stacks,
            nres,
            nconfs,
            output_path=per_conformer_pairs_output,
            top_n=per_conformer_pairs_top_n,
            singles=singles,
            pdbs2operate=pdbs2operate,
            saxs_dmax=saxs_dmax,
            candidate_indices=indices,
            saxs_amplitude_mode=saxs_amplitude_mode,
            saxs_pointwise_correction=saxs_pointwise_correction,
            )
        log.info(S(
            f'Grid search 2 CSV written to {summary["output_path"]} '
            f'({summary["total_pairs"]} pairs)'
            ))
        for backend in SAXS_BACKENDS:
            paths = [
                summary['top_paths'][(backend, metric)]
                for metric in ('score', 'rmse', 'ls')
                ]
            log.info(S(
                f'{backend.upper()} top score/RMSE/LS summaries: '
                + '; '.join(paths)
                ))
            if singles is not None:
                log.info(S(f'{backend.upper()} matched comparison: {summary["comparison_paths"][backend]}'))
            if residual_report is not None and summary['best_pairs'][backend]:
                row = summary['best_pairs'][backend]
                add_legacy_candidate(
                    residual_report, residual_gamma, {saxs_name: backend_stacks[backend]},
                    [row['tes_index_1'], row['tes_index_2']], row[f'{backend}_saxs_score'],
                    f'{backend}_best_pair', group=f'{backend}_best_pair', **residual_options,
                    )
        if plot_saxs_ls_extremes:
            plot_paths = write_ls_extreme_figures(
                exp_data,
                backend_stacks,
                summary['ls_extremes'],
                nres,
                per_conformer_pairs_output,
                saxs_dmax=saxs_dmax,
                saxs_amplitude_mode=saxs_amplitude_mode,
                saxs_pointwise_correction=saxs_pointwise_correction,
                )
            log.info(S(
                'Diad LS-extreme figures written to '
                f'{plot_paths["ls_png"]} and {plot_paths["nuisance_png"]}'
                ))

    if plot:
        exp_q_values = exp_data[saxs_name].data[exp_idx].astype(float).values
        exp_i_values = exp_data[saxs_name].data[exp_val].astype(float).values
        output_stem = os.path.splitext(str(output))[0]
        for backend in SAXS_BACKENDS:
            plot_saxs_overlay(
                exp_q_values,
                exp_i_values,
                backend_stacks[backend].data,
                output_payload[f'saxs_{backend}']['avg_bc_value'],
                f'{output_stem}_{backend}',
                title=f'Experimental vs. {backend.upper()} SAXS Profiles',
                )
    if residual_report is not None:
        residual_report.finish()
    return output_payload


def main(
        data_files,
        nconfs,
        nres,
        output,
        pre_ratios=False,
        custom_error=None,
        pdb_files=None,
        saxs_scale_factor=1.0,
        saxs_amplitude_mode='fixed',
        saxs_pointwise_correction='on',
        rg=None,
        saxs_qrg_max=None,
        plot=False,
        plot_saxs_ls_extremes=False,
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
        modules=None,
        per_conformer=False,
        per_conformer_output='per_conformer_scores.csv',
        per_conformer_pairs=False,
        per_conformer_pairs_output='per_conformer_pairs.csv.gz',
        per_conformer_pairs_top_n=100,
        residual_plots=False,
        residual_label=None,
        reweight=False,
        reweight_values=None,
        func=None,
        ):
    """
    Process and score ensembles.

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
    
    nres : int required
        Number of residues in protein.
    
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

    plot : bool, optional
        If True, generate a SAXS overlay plot (PNG + PDF) showing
        experimental data, all conformer profiles, and the average
        ensemble. Defaults to False.
    
    custom_error : str or Path, optional
        Path to the file containing custom back-calculator errors.
    
    output : str or Path, optional
        Path to the folder to store eisd outputs.
        
    ncores : int, optional
        Number of workers to use for multiprocessing.
        Defaults to 1.

    cs_ph : int, optional
        pH passed to live UCBShift prediction. Defaults to 5.

    cs_chain_mode : str, optional
        Chemical-shift alignment mode for equivalent chains.
    """
    if residual_plots:
        from xeisd.components.saxs_residuals import (
            add_legacy_candidate, check_residual_output, legacy_reports, score_with_indices,
            )
        check_residual_output(f'{os.path.splitext(str(output))[0]}_residuals')
    init_files(log, LOGFILESNAME)
    log.info(T('Command'))
    log.info(S(libcli.get_cli_command()))
    back_data = None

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
            not math.isfinite(saxs_qmax) or saxs_qmax <= 0
            ):
        log.info('Warning, --saxs-qmax must be greater than zero.')
        return
    if saxs_dmax is not None and (
            not math.isfinite(saxs_dmax) or saxs_dmax <= 0
            ):
        log.info('Warning, --saxs-dmax must be greater than zero.')
        return
    if pepsi_dro_percent is not None and (
            not math.isfinite(pepsi_dro_percent) or pepsi_dro_percent < 0
            ):
        log.info('Warning, --pepsi-dro-percent cannot be negative.')
        return
    if pepsi_bulk_sld is not None and (
            not math.isfinite(pepsi_bulk_sld) or pepsi_bulk_sld <= 0
            ):
        log.info('Warning, --pepsi-bulk-sld must be greater than zero.')
        return
    if pepsi_ncoeff is not None and pepsi_ncoeff <= 0:
        log.info('Warning, --pepsi-ncoeff must be greater than zero.')
        return
    if pepsi_esmodel not in (0, 1):
        log.info('Warning, --pepsi-esmodel must be 0 or 1.')
        return

    if not math.isfinite(saxs_scale_factor) or saxs_scale_factor <= 0:
        log.info('Warning, --saxs-scale-factor must be greater than zero.')
        return


    if reweight and (per_conformer or per_conformer_pairs or saxs_backend == 'both'):
        raise ValueError(
            '--reweight scores one supplied ensemble with one backend. '
            'Run the equal-weight grids or the dual-backend comparison separately.'
            )

    if modules is not None and len(modules) == 0:
        log.info('Warning, --modules was provided but no modules were selected.')
        return

    if per_conformer or per_conformer_pairs:
        if modules is None:
            modules = [saxs_name]
        elif (
                saxs_name not in modules
                or not set(modules).issubset({saxs_name, cs_name})
                ):
            log.info(
                'Warning, --grid-search-1 and --grid-search-2 '
                'support `--modules saxs` or `--modules saxs cs`.'
                )
            return

    output_paths = [output]
    if per_conformer:
        output_paths.append(per_conformer_output)
    if per_conformer_pairs:
        output_paths.append(per_conformer_pairs_output)
    if len({os.path.realpath(path) for path in output_paths}) != len(output_paths):
        raise ValueError('The score JSON and grid tables require distinct output paths.')

    if per_conformer_pairs and per_conformer_pairs_top_n <= 0:
        log.info('Warning, --grid-search-2-top-n must be greater than 0.')
        return

    if saxs_backend == 'both' and modules not in (None, [saxs_name]):
        log.info(
            'Warning, combined SAXS+CS grid scoring uses one SAXS backend '
            'per run; select either Pepsi or CRYSOL.'
            )
        return

    if saxs_backend == 'both' and not pdb_files:
        log.info('Warning, --saxs-backend both requires -pdbs / --pdb-files.')
        return

    if plot_saxs_ls_extremes and saxs_backend != 'both':
        log.info('Warning, --plot-saxs-ls-extremes requires --saxs-backend both.')
        return

    if plot_saxs_ls_extremes and not (per_conformer or per_conformer_pairs):
        log.info(
            'Warning, --plot-saxs-ls-extremes requires --grid-search-1 or '
            '--grid-search-2.'
            )
        return


    # Sets back-calculator errors
    if custom_error:
        bc_errors = parse_bc_errors(custom_error)
    else:
        bc_errors = default_bc_errors
    if (
            saxs_amplitude_mode == 'ls-aligned'
            and saxs_pointwise_correction == 'on'
            and (
                not math.isfinite(bc_errors[saxs_name])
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
        s = Structure(pdbs2operate[0])
        s.build()
        nres = len(s.residues)

    if per_conformer_pairs and (nconfs is None or nconfs < 2):
        log.info('Warning, --grid-search-2 requires at least 2 conformers.')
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
    if (per_conformer or per_conformer_pairs or saxs_backend == 'both') and saxs_name not in exp_data:
        raise ValueError('Grid searches and dual-backend scoring require experimental SAXS data.')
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

    if saxs_backend == 'both':
        backend_stacks = {}
        for backend in SAXS_BACKENDS:
            log.info(T(f'Back-calculating {backend.upper()} SAXS profiles'))
            calculated = selective_calculator(
                pdbs2operate,
                filenames[parse_mode_exp],
                [saxs_name],
                bc_errors,
                ncores,
                crysol_lm=lm,
                crysol_ns=ns,
                crysol_smax=smax,
                crysol_shell=shell,
                crysol_dns=dns,
                crysol_dro=dro,
                crysol_fb=fb,
                saxs_backend=backend,
                pepsi_dro_percent=pepsi_dro_percent,
                pepsi_bulk_sld=pepsi_bulk_sld,
                pepsi_ncoeff=pepsi_ncoeff,
                pepsi_esmodel=pepsi_esmodel,
                )
            stack = calculated[saxs_name]
            stack.data, stack.mu = interpolate_saxs_profiles(
                exp_data[saxs_name].data[exp_idx].values,
                stack.mu,
                stack.data.values,
                scale_factor=saxs_scale_factor,
                )
            backend_stacks[backend] = stack
            log.info(S('done'))

    if saxs_backend == 'both':
        _run_dual_saxs_outputs(
            exp_data,
            backend_stacks,
            nres,
            nconfs,
            output,
            per_conformer=per_conformer,
            per_conformer_output=per_conformer_output,
            per_conformer_pairs=per_conformer_pairs,
            per_conformer_pairs_output=per_conformer_pairs_output,
            per_conformer_pairs_top_n=per_conformer_pairs_top_n,
            pdbs2operate=pdbs2operate,
            saxs_dmax=saxs_dmax,
            plot=plot,
            plot_saxs_ls_extremes=plot_saxs_ls_extremes,
            saxs_amplitude_mode=saxs_amplitude_mode,
            saxs_pointwise_correction=saxs_pointwise_correction,
            residual_plots=residual_plots,
            residual_label=residual_label,
            residual_source=filenames[parse_mode_exp][saxs_name],
            residual_settings={'backends': list(SAXS_BACKENDS),
                               'profile_scale': saxs_scale_factor, 'dmax': saxs_dmax,
                               'qmax_filter': saxs_qmax, 'qrg_filter': saxs_qrg_max},
            )
        if _istarfile:
            shutil.rmtree(tmpdir)
        log.info(T('Finished'))
        log.info(S(f'command: {libcli.get_cli_command()}'))
        return

    back_filenames = filenames[parse_mode_back]
    if back_filenames:
        back_data, _parse_errs = parse_data(
            back_filenames,
            parse_mode_back,
            bc_errors,
            )
        if _parse_errs:
            for e in _parse_errs:
                log.info(S(str(e)))
    log.info(S('done'))
    
    # START----CHECKS SPECIFIC MODULES------

    # Rebuild and align SAXS back-calculations onto the experimental q-grid.
    if saxs_name in back_filenames:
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
    
    dtypes = [module for module in exp_data]
    if modules is not None:
        dtypes = [module for module in dtypes if module in modules]

    if not dtypes:
        log.info('Warning, no scoreable modules remain after applying --modules.')
        if _istarfile:
            shutil.rmtree(tmpdir)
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
    log.info(T('Starting Scoring Function'))
    score_function = (partial(score_with_indices, eisd_ens)
                      if residual_plots else eisd_ens.calc_scores)
    execute = partial(
        report_on_crash,
        score_function,
        ens_size=nconfs,
        pre_ratios=pre_ratios,
        )
    execute_pool = pool_function(execute, dtypes, ncores=ncores)
    _output = {}
    residual_indices = {}
    for result in execute_pool:
        if residual_plots:
            residual_indices[result[0]] = result[2]
        _output[result[0]] = {
            "rmse": result[1][rmse_idx],
            "score": result[1][score_idx],
            "avg_bc_value": result[1][avg_bc_idx],
            }
        if type(_output[result[0]]["avg_bc_value"]) is not list:
            _output[result[0]]["avg_bc_value"] = \
                _output[result[0]]["avg_bc_value"].tolist()
    log.info(S('done'))
    
    log.info(T('Writing output onto disk'))
    payload = dict(_output)
    if reweight:
        from xeisd.clis.cli_optimize import parse_reweight_values
        values = parse_reweight_values(reweight_values) or DEFAULT_RW_SINGLE_WEIGHTS
        if any(value > 1.0 for value in values):
            raise ValueError('Simple anchor weights cannot exceed one')
        use_cs, use_saxs = cs_name in dtypes, saxs_name in dtypes
        if not (use_cs or use_saxs):
            raise ValueError('Reweighting requires selected SAXS or CS data')
        members = np.arange(nconfs)
        uniform = {name: eisd_ens.calc_scores(name, nconfs, indices=members)[1]
                   for name in (cs_name, saxs_name) if name in dtypes}
        rw = eisd_ens._compute_best_reweight_state(
            members, nconfs, values, REWEIGHT_MODE_SINGLE,
            cs_scores=uniform if use_cs else None, include_saxs=use_saxs)
        result = dict(rw_total_score=rw['score'], rw_neff=rw['neff'], weights=rw['weights'],
                      member_indices=members.tolist(), mode='simple', anchors=values)
        if use_cs:
            result.update(cs_rw_score=rw['cs_score'], cs_rw_rmse=rw['cs_rmse'])
        if use_saxs:
            result.update(saxs_rw_score=rw.get('saxs_score',rw['score']),
                          saxs_rw_rmse=rw['rmse'], saxs_rw_ls_scale=rw['ls_scale'])
        payload['reweight'] = result
    with open(output, mode='w') as fout:
        fout.write(json.dumps(payload, indent=4))
    log.info(S('done'))
    
    std_out = XEISD_TITLE + "\n\n"
    for module in _output:
        std_out += f"{module.upper()} Score = {_output[module]['score']}\n"
        std_out += f"{module.upper()} RMSE  = {_output[module]['rmse']}\n"
        std_out += "---\n"
    
    log.info(S(std_out))

    residual_report = None
    if residual_plots:
        if saxs_name not in _output:
            raise ValueError('--residual-plots requires SAXS observations.')
        residual_report, residual_gamma = legacy_reports(
            f'{os.path.splitext(str(output))[0]}_residuals', exp_data, back_data,
            filenames[parse_mode_exp][saxs_name], nres, saxs_dmax, residual_label,
            {'backend': saxs_backend, 'profile_scale': saxs_scale_factor,
             'dmax': saxs_dmax, 'qmax_filter': saxs_qmax, 'qrg_filter': saxs_qrg_max},
            )
        residual_names = [os.path.basename(path) for path in pdbs2operate] if pdb_files else None
        residual_options = dict(names=residual_names, amplitude=saxs_amplitude_mode,
                                pointwise=saxs_pointwise_correction)
        add_legacy_candidate(
            residual_report, residual_gamma, back_data, residual_indices[saxs_name],
            _output[saxs_name]['score'], 'scored_ensemble', group='scored_ensemble',
            objective=sum(item['score'] for item in _output.values()), **residual_options,
            )
        if reweight:
            add_legacy_candidate(
                residual_report, residual_gamma, back_data, result['member_indices'],
                result['saxs_rw_score'], 'reweighted_ensemble', weights=result['weights'],
                group='reweighted_ensemble', objective=result['rw_total_score'],
                **residual_options,
                )

    per_conf_df = None
    if per_conformer:
        if saxs_name not in dtypes:
            log.info('Warning, --grid-search-1 requires SAXS data to be selected.')
            if _istarfile:
                shutil.rmtree(tmpdir)
            return

        log.info(T('Grid search 1 scoring'))
        score_jobs = [
            (
                idx,
                exp_data,
                back_data,
                nres,
                saxs_dmax,
                saxs_amplitude_mode,
                saxs_pointwise_correction,
                cs_name in dtypes,
                )
            for idx in range(nconfs)
            ]

        if ncores > 1:
            per_conf_rows = pool_function(_score_single_conformer, score_jobs, ncores=ncores)
        else:
            per_conf_rows = [_score_single_conformer(job) for job in score_jobs]

        per_conf_df = pd.DataFrame(per_conf_rows).sort_values('tes_index').reset_index(drop=True)


        if pdb_files:
            per_conf_df['pdb_name'] = [os.path.basename(pdbs2operate[idx]) for idx in per_conf_df['tes_index']]


        Path(per_conformer_output).parent.mkdir(parents=True, exist_ok=True)
        per_conf_df.to_csv(per_conformer_output, index=False)
        log.info(S(f'Grid search 1 CSV written to {per_conformer_output}'))

        if residual_report is not None:
            for _, row in per_conf_df.iterrows():
                add_legacy_candidate(
                    residual_report, residual_gamma, back_data, [int(row['tes_index'])],
                    row['saxs_score'], f"single_{int(row['tes_index'])}",
                    objective=row.get('total_score', row['saxs_score']),
                    group='single_conformers', **residual_options,
                    )

    if per_conformer_pairs:
        if saxs_name not in dtypes:
            log.info('Warning, --grid-search-2 requires SAXS data to be selected.')
            if _istarfile:
                shutil.rmtree(tmpdir)
            return

        log.info(T('Grid search 2 SAXS scoring'))
        pair_summary = _score_conformer_pairs(
            exp_data,
            back_data,
            nres,
            nconfs,
            output_path=per_conformer_pairs_output,
            top_n=per_conformer_pairs_top_n,
            singles=per_conf_df,
            pdbs2operate=pdbs2operate if pdb_files else None,
            saxs_dmax=saxs_dmax,
            saxs_amplitude_mode=saxs_amplitude_mode,
            saxs_pointwise_correction=saxs_pointwise_correction,
            include_cs=cs_name in dtypes,
            )
        log.info(S(
            f"Grid search 2 CSV written to {pair_summary['output_path']} "
            f"({pair_summary['total_pairs']} pairs)"
            ))
        if residual_report is not None:
            for key in ('best_pair', 'best_total_pair'):
                row = pair_summary[key]
                if row:
                    add_legacy_candidate(
                        residual_report, residual_gamma, back_data,
                        [row['tes_index_1'], row['tes_index_2']], row['saxs_score'],
                        key, objective=row['total_score' if key == 'best_total_pair' else 'saxs_score'],
                        group=key, **residual_options,
                        )
        log.info(S(
            f"Top-score summary written to {pair_summary['top_score_path']}; "
            f"top-RMSE summary written to {pair_summary['top_rmse_path']}; "
            f"top-LS summary written to {pair_summary['top_ls_path']}"
            ))
        if per_conf_df is not None:
            log.info(S(f"Matched SAXS comparison: {pair_summary['comparison_path']}"))
        if cs_name in dtypes:
            log.info(S(f"Top combined-score summary: {pair_summary['top_total_path']}"))
            if per_conf_df is not None:
                log.info(S(f"Matched combined comparison: {pair_summary['combined_comparison_path']}"))

    if residual_report is not None:
        residual_report.finish()

    # Generate SAXS overlay plot if requested
    if plot and saxs_name in _output and back_data and saxs_name in back_data:
        log.info(T('Generating SAXS overlay plot'))
        try:
            from pathlib import Path as _Path
            out_stem = str(_Path(output).with_suffix(''))
            exp_q_vals = exp_data[saxs_name].data[exp_idx].astype(float).values
            exp_I_vals = exp_data[saxs_name].data[exp_val].astype(float).values
            avg_bc_vals = _output[saxs_name]['avg_bc_value']
            png_p, pdf_p = plot_saxs_overlay(
                exp_q_vals,
                exp_I_vals,
                back_data[saxs_name].data,
                avg_bc_vals,
                out_stem,
                )
            log.info(S(f'Saved SAXS overlay plot to {png_p} and {pdf_p}'))
        except Exception as e:
            log.info(S(f'Warning: could not generate plot: {e}'))
    elif plot and saxs_name not in _output:
        log.info(S('Warning: --plot requested but no SAXS data was scored.'))
    
    if _istarfile:
        shutil.rmtree(tmpdir)

    log.info(T('Finished'))
    log.info(S(f'command: {libcli.get_cli_command()}'))
    return


if __name__ == '__main__':
    libcli.maincli(ap, main)
