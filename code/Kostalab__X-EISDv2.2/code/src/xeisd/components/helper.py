"""
Help X-EISD perform calculations with third-party programs.

Initial creation made with integrated SPyCi-PDB calculators in mind.
"""
from functools import partial
from pathlib import Path
from shutil import copyfile
from tempfile import TemporaryDirectory

import json
import os
import numpy as np
import pandas as pd
import subprocess
from idpconfgen.libs.libmulticore import pool_function

from xeisd import log
from xeisd.components import (
    cs_name,
    default_bc_errors,
    exp_atmID,
    exp_idx,
    exp_resnum,
    exp_val,
    fret_name,
    jc_bc_mu,
    jc_name,
    noe_name,
    pre_name,
    saxs_name,
    )
from xeisd.components.parser import Stack, parse_cs_data
from xeisd.logger import S, T, init_files, report_on_crash


def crysol_helper(
        pdb_path,
        lm,
        ns=101,
        smax=0.5,
        shell='water',
        dns=0.334,
        dro=0.03,
        fb=17,
        ):
    """Run CRYSOL and read its absolute-scale SAXS curve."""
    pdb_path = Path(pdb_path)
    env = os.environ.copy()
    if env.get('ATSAS'):
        env['PATH'] = os.pathsep.join((str(Path(env['ATSAS']) / 'bin'),
                                      env.get('PATH', os.defpath)))
    with TemporaryDirectory(prefix='xeisd-crysol-') as workdir:
        copyfile(pdb_path, Path(workdir) / 'model.pdb')
        command = [
            'crysol', 'model.pdb', f'--lm={lm}', f'--ns={ns}',
            f'--smax={smax}', f'--shell={shell}', f'--dns={dns}',
            f'--dro={dro}', f'--fb={fb}',
            ]
        subprocess.run(command, cwd=workdir, env=env, check=True,
                       stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                       text=True)
        with (Path(workdir) / 'model.abs').open() as stream:
            next(stream, None)
            rows = [line.split() for line in stream if line.strip()]
        if not rows:
            raise ValueError(f'CRYSOL produced no absolute-scale data for {pdb_path}.')
        return pdb_path.name, {
            'index': [float(row[0]) for row in rows],
            'value': [float(row[1]) for row in rows],
            }


def calc_sing_pdb(pdb_path, **kwargs):
    """Load the optional UCBShift predictor when requested."""
    try:
        from spycipdb.components.helpers import calc_sing_pdb as calculate
    except ImportError as error:
        raise ImportError(
            'Live chemical shifts require UCBShift/CSpred on PYTHONPATH. '
            'See the SPyCi-PDB installation guide or supply bc_*.cs.'
            ) from error
    return calculate(pdb_path, **kwargs)


def build_pepsi_saxs_command(
        pdb_path,
        output_path,
        ns=101,
        smax=0.5,
        dro_percent=None,
        bulk_sld=None,
        ncoeff=None,
        esmodel=0,
        ):
    """Build a Pepsi-SAXS prediction command with backend-native units."""
    command = [
        'Pepsi-SAXS',
        str(pdb_path),
        '-o', str(output_path),
        '-ns', str(ns),
        '-ms', str(smax),
        '--esmodel', str(esmodel),
        ]
    if dro_percent is not None:
        command.extend(['--dro', str(dro_percent)])
    if bulk_sld is not None:
        command.extend(['--bulkSLD', str(bulk_sld)])
    if ncoeff is not None:
        command.extend(['-n', str(ncoeff)])
    return command


def pepsi_saxs_helper(
        pdb_path,
        ns=101,
        ms=0.5,
        dro_percent=None,
        bulk_sld=None,
        ncoeff=None,
        esmodel=0,
        ):
    """Predict one SAXS profile with Pepsi-SAXS."""
    pdb_name_ext = os.path.basename(str(pdb_path))
    pdb_name = os.path.splitext(pdb_name_ext)[0]
    output_stem = f'{pdb_name}_pepsi_{os.getpid()}'
    output_path = os.path.join(os.getcwd(), f'{output_stem}.dat')
    log_path = os.path.join(os.getcwd(), f'{output_stem}.log')
    command = build_pepsi_saxs_command(
        pdb_path,
        output_path,
        ns=ns,
        smax=ms,
        dro_percent=dro_percent,
        bulk_sld=bulk_sld,
        ncoeff=ncoeff,
        esmodel=esmodel,
        )

    try:
        subprocess.run(
            command,
            check=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            )

        index = []
        value = []
        with open(output_path, mode='r') as pepsi_out:
            for line in pepsi_out:
                if line.startswith('#'):
                    continue
                fields = line.split()
                if len(fields) >= 2:
                    index.append(float(fields[0]))
                    value.append(float(fields[1]))

        if not index:
            raise ValueError(f'Pepsi-SAXS produced no data for {pdb_path}.')

        return pdb_name_ext, {'index': index, 'value': value}
    finally:
        for generated_path in (output_path, log_path):
            if os.path.exists(generated_path):
                os.remove(generated_path)


def _linear_interp_with_extrapolation(x_data, y_data, new_x):
    """Linearly interpolate a 1D SAXS curve and extrapolate at the ends."""
    x_data = np.asarray(x_data, dtype=float)
    y_data = np.asarray(y_data, dtype=float)
    new_x = np.asarray(new_x, dtype=float)

    order = np.argsort(x_data)
    x_sorted = x_data[order]
    y_sorted = y_data[order]

    interp_y = np.interp(new_x, x_sorted, y_sorted)

    if x_sorted.size >= 2:
        left_mask = new_x < x_sorted[0]
        if np.any(left_mask):
            left_slope = (y_sorted[1] - y_sorted[0]) / (x_sorted[1] - x_sorted[0])
            interp_y[left_mask] = y_sorted[0] + (new_x[left_mask] - x_sorted[0]) * left_slope

        right_mask = new_x > x_sorted[-1]
        if np.any(right_mask):
            right_slope = (y_sorted[-1] - y_sorted[-2]) / (x_sorted[-1] - x_sorted[-2])
            interp_y[right_mask] = y_sorted[-1] + (new_x[right_mask] - x_sorted[-1]) * right_slope

    return interp_y


def interpolate_saxs_profiles(exp_idx, bc_idx, bc_values, scale_factor=1.0):
    """Interpolate back-calculated SAXS profiles onto the experimental q-grid."""
    exp_q = np.asarray(exp_idx, dtype=float)
    bc_q = np.asarray(bc_idx, dtype=float)
    bc_array = np.asarray(bc_values, dtype=float)

    if bc_array.ndim == 1:
        bc_array = bc_array[np.newaxis, :]

    if bc_array.shape[1] != bc_q.size:
        raise ValueError(
            'Back-calculated SAXS data shape does not match its q-grid length.'
            )

    interpolated = [
        _linear_interp_with_extrapolation(bc_q, curve, exp_q) * scale_factor
        for curve in bc_array
        ]

    return pd.DataFrame(interpolated), exp_q.tolist()


def filter_saxs_frame(frame, qmax=None, rg=None, qrg_max=None):
    """Return experimental SAXS rows that satisfy active q cutoffs."""
    q_values = frame[exp_idx].astype(float).values
    mask = np.ones(len(frame), dtype=bool)
    if qmax is not None:
        mask &= q_values <= qmax
    if qrg_max is not None:
        mask &= (q_values * rg) <= qrg_max
    return frame.loc[mask].reset_index(drop=True)


def parse_saxs_json_to_stack(fpath, sigma):
    """Parse a SAXS JSON file into a Stack without keeping the `format` row."""
    with open(fpath, 'r') as f:
        raw = json.load(f)

    bc_idx = raw['format']
    series = []
    for key, values in raw.items():
        if key == 'format' or not isinstance(values, list):
            continue
        series.append(values)

    data = pd.DataFrame(series, dtype=float)
    return Stack(saxs_name, data, sigma, bc_idx)


def align_cs_predictions(res_list, predictions, exp_data, chain_mode='first'):
    """Align predicted shifts to experimental residue/atom rows."""
    if chain_mode not in ('first', 'mean-equivalent'):
        raise ValueError(
            "cs_chain_mode must be 'first' or 'mean-equivalent'."
            )

    residue_positions = {}
    for position, residue in enumerate(res_list):
        residue_positions.setdefault(int(residue), []).append(position)

    prediction_arrays = {}
    for atom, values in predictions.items():
        array = np.asarray(values, dtype=float)
        if array.size != len(res_list):
            raise ValueError(
                f'Chemical-shift prediction length for {atom} does not '
                'match the residue-index length.'
                )
        prediction_arrays[atom] = array

    aligned = []
    for _idx, row in exp_data.iterrows():
        residue = int(row[exp_resnum])
        atom = str(row[exp_atmID]).strip()
        if atom not in prediction_arrays:
            raise ValueError(
                f'Chemical-shift predictions do not contain atom {atom!r}.'
                )
        positions = residue_positions.get(residue, [])
        if not positions:
            raise ValueError(
                f'Chemical-shift predictions do not contain residue {residue}.'
                )
        if chain_mode == 'mean-equivalent':
            if len(positions) < 2:
                raise ValueError(
                    'mean-equivalent chemical-shift mode requires at least '
                    f'two predictions for residue {residue}.'
                    )
            value = np.mean(prediction_arrays[atom][positions])
        else:
            value = prediction_arrays[atom][positions[0]]
        if not np.isfinite(value):
            raise ValueError(
                f'Chemical-shift prediction is nonfinite for residue '
                f'{residue}, atom {atom}.'
                )
        aligned.append(float(value))

    return aligned


def parse_cs_json_to_frame(fpath, exp_data, chain_mode='first'):
    """Parse and align precomputed SPyCi-PDB chemical shifts."""
    with open(fpath, 'r') as f:
        raw = json.load(f)

    try:
        res_list = raw['format']['res']
    except (KeyError, TypeError):
        raise ValueError(
            "Back-calculated CS JSON requires a 'format.res' list."
            )

    aligned = []
    for conformer, predictions in raw.items():
        if conformer == 'format':
            continue
        aligned.append(
            align_cs_predictions(
                res_list,
                predictions,
                exp_data,
                chain_mode=chain_mode,
                )
            )

    return pd.DataFrame(aligned)


def return_indices_of_bc_saxs(exp_idx, bc_idx):
    """
    Truncate indexes from back-calculated data to match exp data.
    
    Assumes back-calculated list of indicies are longer

    Parameters
    ----------
    exp_idx : list
        List of indicies from experiment.
    
    bc_idx : list
        List of indices from back-calculator.
    
    Returns
    -------
    to_keep : list of int
        List of positions of indices to keep
        to match experiment data.
    """
    exp_set = set(exp_idx)
    
    return [i for i, v in enumerate(bc_idx) if v in exp_set]


def selective_calculator(
        pdbfilepaths,
        exp_fp,
        modules,
        bc_errors=default_bc_errors,
        ncores=1,
        crysol_lm=20,
        crysol_ns=101,
        crysol_smax=0.5,
        crysol_shell='water',
        crysol_dns=0.334,
        crysol_dro=0.03,
        crysol_fb=17,
        saxs_backend='crysol',
        pepsi_dro_percent=None,
        pepsi_bulk_sld=None,
        pepsi_ncoeff=None,
        pepsi_esmodel=0,
        cs_ph=5,
        cs_chain_mode='first',
        ):
    """
    Back-calculate experimental data with no pre-existing back-calculations.
    
    Output of SPyCi-PDB is matched to that of `Stack` objects.
    
    Parameters
    ----------
    pdbfilepaths : list
        List of paths that point to PDBs to perform BC on
    
    exp_fp : list
        List of experimental files to use as reference
    
    modules : list
        List of experimental modules to perform BC on
    
    bc_errors : dict
        Dictionary of prescribed back-calculator errors
    
    ncores : int
        Number of workers to initialize multiprocessing for

    cs_ph : int
        pH passed to UCBShift chemical-shift prediction.

    cs_chain_mode : str
        Use the first residue-number match or average equivalent chains.
    
    Returns
    -------
    new_bc : dict
        Dictionary of `Stack` objects associated with back-calculated
        data for each missing module
    """
    new_bc = {}
    
    init_files(log, ".xeisd_bc")
    log.info(T(f"Starting back-calculation of necessary modules using {ncores} workers"))  # noqa: E501
    
    # make a list of strings of paths
    # some functions cannot take a `Path` obj
    str_pdbfp = []
    for path in pdbfilepaths:
        str_pdbfp.append(str(path))
    
    for exp in modules:
        log.info(S(f"back-calculating {exp} datatypes..."))
        lists = []
        saxs_bc_idx = None
        if exp == noe_name:
            from spycipdb.core.calculators import calc_noe
            execute = partial(
                report_on_crash,
                calc_noe,
                exp_fp[noe_name],
                )
        elif exp == pre_name:
            from spycipdb.core.calculators import calc_pre
            execute = partial(
                report_on_crash,
                calc_pre,
                exp_fp[pre_name],
                )
        elif exp == jc_name:
            from spycipdb.core.calculators import calc_jc
            execute = partial(
                report_on_crash,
                calc_jc,
                exp_fp[jc_name],
                )
        elif exp == fret_name:
            from spycipdb.core.calculators import calc_smfret
            execute = partial(
                report_on_crash,
                calc_smfret,
                exp_fp[fret_name],
                )
        elif exp == saxs_name:
            if saxs_backend == 'pepsi':
                contrast = (
                    'native default'
                    if pepsi_dro_percent is None
                    else f'{pepsi_dro_percent}% of bulk'
                    )
                expansion = (
                    'adaptive'
                    if pepsi_ncoeff is None
                    else str(pepsi_ncoeff)
                    )
                log.info(S(
                    'using Pepsi-SAXS backend: '
                    f'hydration contrast={contrast}, '
                    f'bulk SLD={pepsi_bulk_sld or "native default"}, '
                    f'expansion order={expansion}, '
                    f'excluded-solvent model={pepsi_esmodel}'
                    ))
                execute = partial(
                    report_on_crash,
                    pepsi_saxs_helper,
                    ns=crysol_ns,
                    ms=crysol_smax,
                    dro_percent=pepsi_dro_percent,
                    bulk_sld=pepsi_bulk_sld,
                    ncoeff=pepsi_ncoeff,
                    esmodel=pepsi_esmodel,
                    )
            else:
                execute = partial(
                    report_on_crash,
                    crysol_helper,
                    lm=crysol_lm,
                    ns=crysol_ns,
                    smax=crysol_smax,
                    shell=crysol_shell,
                    dns=crysol_dns,
                    dro=crysol_dro,
                    fb=crysol_fb,
                    )
        elif exp == cs_name:
            if ncores >= 10:
                log.info(S("Warning: UCBShift is RAM hungry, consider running with less CPUs."))  # noqa: E501
            execute = partial(
                report_on_crash,
                calc_sing_pdb,
                pH=cs_ph,
                )
        # add more `elif` statements as we test more modules
        
        if exp == saxs_name or exp == cs_name:
            execute_pool = pool_function(execute, str_pdbfp, method='imap', ncores=ncores)  # noqa: E501
        else:
            execute_pool = pool_function(execute, pdbfilepaths, method='imap', ncores=ncores)  # noqa: E501
        
        for result in execute_pool:
            if exp == saxs_name:
                q = result[1][exp_idx]
                if saxs_bc_idx is not None and not np.array_equal(saxs_bc_idx, q):
                    raise ValueError('Back-calculated SAXS profiles have different q grids.')
                saxs_bc_idx = q
                lists.append(result[1][exp_val])
            # Parsing currently configured for UCBShift
            elif exp == cs_name:
                raw_bc = {}
                res_list = result[1].RESNUM.values.astype(int).tolist()
                raw_bc['H'] = result[1].H_UCBShift.values.astype(float).tolist()  # noqa: E501
                raw_bc['HA'] = result[1].HA_UCBShift.values.astype(float).tolist()  # noqa: E501
                raw_bc['C'] = result[1].C_UCBShift.values.astype(float).tolist()  # noqa: E501
                raw_bc['CA'] = result[1].CA_UCBShift.values.astype(float).tolist()  # noqa: E501
                raw_bc['CB'] = result[1].CB_UCBShift.values.astype(float).tolist()  # noqa: E501
                raw_bc['N'] = result[1].N_UCBShift.values.astype(float).tolist()  # noqa: E501

                try:
                    exp_data = parse_cs_data(exp_fp[cs_name])
                except TypeError:
                    exp_data = pd.read_csv(exp_fp[cs_name], delimiter=',')

                per_conf = align_cs_predictions(
                    res_list,
                    raw_bc,
                    exp_data,
                    chain_mode=cs_chain_mode,
                    )
                    
                lists.append(per_conf)
            else:
                lists.append(result[1])
        data = pd.DataFrame(lists)
        
        if exp == jc_name:
            new_bc[exp] = Stack(exp, data, bc_errors[exp], jc_bc_mu)
        # saving saxs indexes to mu variable in stack
        elif exp == saxs_name:
            new_bc[exp] = Stack(exp, data, bc_errors[exp], saxs_bc_idx)
        # Chemical shifts do not use the Stack mu field.
        elif exp == cs_name:
            new_bc[exp] = Stack(exp, data, bc_errors[exp], None)
        else:
            new_bc[exp] = Stack(exp, data, bc_errors[exp], None)
        
        log.info(S("done"))
            
    return new_bc


def plot_saxs_overlay(
        exp_q,
        exp_I,
        bc_data_df,
        avg_bc,
        output_stem,
        title='Experimental vs. Back-Calculated SAXS Profiles',
        ):
    """
    Overlay experimental SAXS, all back-calculated conformer profiles,
    and the average ensemble profile on a single log-scale plot.

    Saves both PNG (300 dpi) and PDF.

    Parameters
    ----------
    exp_q : array-like
        Experimental q values (x-axis).

    exp_I : array-like
        Experimental intensity values.

    bc_data_df : pandas.DataFrame
        Back-calculated SAXS data. Each row is one conformer,
        columns correspond to `exp_q`.

    avg_bc : array-like
        Average ensemble back-calculated intensity values.

    output_stem : str or Path
        Base path for the saved figures.  `_saxs_overlay.png` and
        `_saxs_overlay.pdf` will be appended.

    title : str, optional
        Plot title.
    """
    import matplotlib
    matplotlib.use('Agg')  # non-interactive backend for HPC
    import matplotlib.pyplot as plt

    exp_q = np.asarray(exp_q, dtype=float)
    exp_I = np.asarray(exp_I, dtype=float)
    avg_bc = np.asarray(avg_bc, dtype=float)

    fig, ax = plt.subplots(figsize=(10, 6))

    # Individual conformer profiles (semi-transparent)
    bc_values = bc_data_df.values
    for i in range(bc_values.shape[0]):
        label = 'Back-calculated conformers' if i == 0 else None
        ax.plot(exp_q, bc_values[i], alpha=0.25, linewidth=0.8, color='cornflowerblue', label=label)

    # Experimental
    ax.plot(exp_q, exp_I, 'k-', linewidth=2.2, label='Experimental I(q)')

    # Average ensemble
    ax.plot(exp_q, avg_bc, color='firebrick', linestyle='--', linewidth=2.5, label='Average Ensemble')

    ax.set_yscale('log')
    ax.set_xlabel(r'q ($\AA^{-1}$)', fontsize=13)
    ax.set_ylabel('I(q)', fontsize=13)
    ax.set_title(title, fontsize=14)
    ax.legend(fontsize='small', loc='upper right')
    fig.tight_layout()

    png_path = f"{output_stem}_saxs_overlay.png"
    pdf_path = f"{output_stem}_saxs_overlay.pdf"
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path)
    plt.close(fig)

    return png_path, pdf_path
