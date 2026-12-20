"""Plot backend-specific SAXS least-squares extrema and their X-EISD residuals."""
import os

import numpy as np
import pandas as pd

from xeisd.components import exp_err, exp_idx, exp_val, saxs_name
from xeisd.components.scorers import calc_gamma, fit_saxs_amplitude, saxs_profile_score


SAXS_BACKENDS = ('crysol', 'pepsi')


def grid_output_stem(output_path):
    """Return an output stem for companion pair-scan CSV files."""
    output_path = str(output_path)
    if output_path.endswith('.csv.gz'):
        return output_path[:-7]
    if output_path.endswith('.gz'):
        return output_path[:-3]
    return os.path.splitext(output_path)[0]


def _profile_for_ls_extreme(stack, row):
    """Return the exact single or 50:50 pair B(q) represented by a row."""
    values = stack.data.values
    if 'tes_index' in row:
        return np.asarray(values[int(row['tes_index'])], dtype=float)
    first = int(row['tes_index_1'])
    second = int(row['tes_index_2'])
    return np.asarray((values[first] + values[second]) / 2.0, dtype=float)


def _ls_extreme_members(row):
    """Return the PDB names or grid indices shown in the plot."""
    if 'tes_index' in row:
        return str(row.get('pdb_name', row['tes_index']))
    return ' + '.join(str(row.get(f'pdb_name_{i}', row[f'tes_index_{i}']))
                      for i in (1, 2))


def write_ls_extreme_figures(
        exp_data,
        backend_stacks,
        selections,
        nres,
        output_source,
        saxs_dmax=None,
        saxs_amplitude_mode='fixed',
        saxs_pointwise_correction='on',
        ):
    """Write LS-aligned and exact X-EISD nuisance figures for LS extremes."""
    import matplotlib
    matplotlib.use('Agg', force=True)
    import matplotlib.pyplot as plt

    q_values = exp_data[saxs_name].data[exp_idx].to_numpy(dtype=float)
    exp_values = exp_data[saxs_name].data[exp_val].to_numpy(dtype=float)
    exp_sigma = exp_data[saxs_name].data[exp_err].to_numpy(dtype=float)
    if not (
            q_values.size == exp_values.size == exp_sigma.size
            and q_values.size > 0
            ):
        raise ValueError('Experimental q, intensity, and sigma arrays do not align.')
    if not np.all(np.isfinite(exp_sigma) & (exp_sigma > 0.0)):
        raise ValueError('Experimental SAXS sigma must be finite and positive.')

    base_path = grid_output_stem(output_source)
    output_dir = os.path.dirname(base_path)
    if output_dir:
        os.makedirs(output_dir, exist_ok=True)
    ls_stem = f'{base_path}_saxs_ls_extremes'
    nuisance_stem = f'{base_path}_saxs_xeisd_nuisance_extremes'
    selection_path = f'{base_path}_saxs_ls_extremes_selected.csv'

    colors = {'best': '#6A3D9A', 'worst': '#E66101'}
    line_styles = {'best': '-', 'worst': '--'}
    markers = {'best': 'o', 'worst': 's'}
    marker_offsets = {'best': 0, 'worst': 9}
    display_names = {'best': 'BEST (lowest LS chi-square)',
                     'worst': 'WORST (highest LS chi-square)'}
    positive_exp = exp_values[exp_values > 0.0]
    if positive_exp.size == 0:
        raise ValueError('A log-scale SAXS plot requires positive experimental values.')
    positive_floor = max(
        float(positive_exp.min()) * 0.1,
        np.finfo(float).tiny,
        )
    lower = np.maximum(exp_values - exp_sigma, positive_floor)
    upper = exp_values + exp_sigma

    prepared = {}
    selection_rows = []
    for backend in SAXS_BACKENDS:
        prepared[backend] = {}
        stack = backend_stacks[backend]
        gamma = calc_gamma(
            q_values.size,
            nres,
            float(q_values.max()),
            float(q_values.min()),
            dmax=saxs_dmax,
            )
        for rank_label in ('best', 'worst'):
            row = dict(selections[backend][rank_label])
            profile = _profile_for_ls_extreme(stack, row)
            ls_scale, ls_chi2 = fit_saxs_amplitude(
                profile, exp_values, exp_sigma,
                )
            expected_scale = float(row[f'{backend}_saxs_ls_scale'])
            expected_chi2 = float(row[f'{backend}_saxs_ls_chi2'])
            if not np.isclose(ls_scale, expected_scale, rtol=1e-10, atol=1e-12):
                raise ValueError(
                    f'{backend} {rank_label} plotted LS scale {ls_scale} does '
                    f'not match scored value {expected_scale}.'
                    )
            if not np.isclose(ls_chi2, expected_chi2, rtol=1e-10, atol=1e-12):
                raise ValueError(
                    f'{backend} {rank_label} plotted LS chi-square {ls_chi2} '
                    f'does not match scored value {expected_chi2}.'
                    )

            _, recomputed_score, active_profile, _, _, _, delta = saxs_profile_score(
                profile, exp_values, exp_sigma, stack.sigma, gamma=gamma,
                amplitude_mode=saxs_amplitude_mode,
                pointwise_correction=saxs_pointwise_correction,
                )
            remaining = exp_values - active_profile - delta
            expected_score = float(row[f'{backend}_saxs_score'])
            if not np.isclose(
                    recomputed_score, expected_score, rtol=1e-10, atol=1e-8
                    ):
                raise ValueError(
                    f'{backend} {rank_label} plotted X-EISD score '
                    f'{recomputed_score} does not match {expected_score}.'
                    )

            active = _ls_extreme_members(row)
            prepared[backend][rank_label] = {
                'row': row,
                'profile': profile,
                'aligned': ls_scale * profile,
                'delta': delta,
                'adjusted': active_profile + delta,
                'remaining': remaining,
                'delta_z': (delta / float(stack.sigma)
                            if saxs_pointwise_correction == 'on' else None),
                'remaining_z': remaining / exp_sigma,
                'ls_scale': ls_scale,
                'ls_chi2': ls_chi2,
                'active': active,
                }
            selection_rows.append({
                'backend': backend,
                'ls_extreme': rank_label,
                **row,
                })

    pd.DataFrame(selection_rows).to_csv(selection_path, index=False)

    # Figure 1: this is the curve actually minimized by the LS diagnostic.
    fig_ls, axes_ls = plt.subplots(
        1, len(SAXS_BACKENDS),
        figsize=(7.4 * len(SAXS_BACKENDS), 6.2),
        squeeze=False,
        constrained_layout=True,
        )
    for ax, backend in zip(axes_ls.ravel(), SAXS_BACKENDS):
        ax.fill_between(
            q_values, lower, upper,
            color='0.78', alpha=0.34, lw=0, zorder=1,
            label=r'Experimental $\pm\sigma_{exp}$',
            )
        ax.plot(
            q_values, exp_values,
            color='black', lw=1.05, zorder=5, label='Experiment',
            )
        for rank_label in ('best', 'worst'):
            item = prepared[backend][rank_label]
            label = (
                f"{display_names[rank_label]}\n"
                f"Conformer(s): {item['active']}\n"
                f"a={item['ls_scale']:.6g}; LS $\\chi^2$={item['ls_chi2']:.6g}"
                )
            ax.plot(
                q_values, item['aligned'],
                color=colors[rank_label], ls=line_styles[rank_label],
                lw=1.9, zorder=4, label=label,
                )
        ax.set_xlim(float(q_values.min()), float(q_values.max()))
        ax.set_yscale('log')
        ax.set_xlabel(r'$q$ ($\mathrm{\AA}^{-1}$)')
        ax.set_ylabel(r'LS-aligned intensity $aB(q)$')
        ax.set_title(f'{backend.upper()} — backend-specific LS ranking')
        ax.tick_params(direction='out', length=4, width=0.8)
        ax.legend(
            frameon=True, fancybox=False, edgecolor='black',
            framealpha=1.0, fontsize=6.8,
            )
    fig_ls.suptitle(
        'SAXS least-squares extremes — curves are the exact aB(q) arrays '
        'used by the LS diagnostic\n'
        f'{q_values.size} experimental points; '
        f'q={q_values.min():.7g}–{q_values.max():.7g} '
        r'$\mathrm{\AA}^{-1}$; gray band is experimental $\pm\sigma_{exp}$'
        )
    ls_png = f'{ls_stem}.png'
    ls_pdf = f'{ls_stem}.pdf'
    fig_ls.savefig(ls_png, dpi=300, bbox_inches='tight')
    fig_ls.savefig(ls_pdf, bbox_inches='tight')
    plt.close(fig_ls)

    # Figure 2: show the actual profile and residuals used by the scorer.
    fig_nuisance, axes_nuisance = plt.subplots(
        2, len(SAXS_BACKENDS),
        figsize=(7.4 * len(SAXS_BACKENDS), 10.2),
        sharex='col', constrained_layout=True,
        )
    for column, backend in enumerate(SAXS_BACKENDS):
        ax_curve = axes_nuisance[0, column]
        ax_terms = axes_nuisance[1, column]
        ax_curve.fill_between(
            q_values, lower, upper,
            color='0.82', alpha=0.14, lw=0, zorder=0,
            label=r'Experimental $\pm\sigma_{exp}$ (faded)',
            )
        ax_curve.plot(
            q_values, exp_values,
            color='0.10', lw=0.75, alpha=0.90, zorder=9,
            label='Experiment',
            )
        for rank_label in ('best', 'worst'):
            item = prepared[backend][rank_label]
            markevery = (marker_offsets[rank_label], 18)
            short_label = (
                f"{display_names[rank_label]} — {item['active']}"
                )
            ax_curve.plot(
                q_values, item['profile'],
                color=colors[rank_label], ls=line_styles[rank_label],
                lw=1.15, alpha=0.24, zorder=2,
                label=f'{short_label} — raw B(q), faded',
                )
            ax_curve.plot(
                q_values, item['adjusted'],
                color=colors[rank_label], ls=(0, (1.0, 1.65)), lw=2.2,
                marker=markers[rank_label], markevery=markevery, ms=4.0,
                mfc='white', mec=colors[rank_label], mew=1.05,
                alpha=1.0, zorder=8, dash_capstyle='round',
                label=f'{short_label} — profile used in the experimental error term',
                )
            if item['delta_z'] is not None:
                ax_terms.plot(
                    q_values, item['delta_z'],
                    color=colors[rank_label], ls='-.', lw=1.25,
                    alpha=0.52, zorder=2,
                    label=rf'{short_label} — $\delta/\sigma_{{bc}}$',
                    )
            ax_terms.plot(
                q_values, item['remaining_z'],
                color=colors[rank_label], ls=(0, (1.0, 1.65)), lw=2.35,
                marker=markers[rank_label], markevery=markevery, ms=3.7,
                mfc='white', mec=colors[rank_label], mew=1.0,
                alpha=1.0, zorder=5, dash_capstyle='round',
                label=(
                    rf'{short_label} — '
                    r'$(I_{exp}-I_{pred})/\sigma_{exp}$'
                    ),
                )
        ax_curve.set_xlim(float(q_values.min()), float(q_values.max()))
        ax_curve.set_yscale('log')
        ax_curve.set_ylabel(r'$I(q)$ (scoring units)')
        ax_curve.set_title(backend.upper())
        ax_curve.tick_params(direction='out', length=4, width=0.8)
        ax_curve.legend(
            frameon=True, fancybox=False, edgecolor='black',
            framealpha=0.96, fontsize=6.6,
            )
        ax_terms.axhline(0.0, color='0.20', lw=0.8, zorder=1)
        ax_terms.axhline(1.0, color='0.72', ls='--', lw=0.7, zorder=0)
        ax_terms.axhline(-1.0, color='0.72', ls='--', lw=0.7, zorder=0)
        ax_terms.set_xlim(float(q_values.min()), float(q_values.max()))
        ax_terms.set_xlabel(r'$q$ ($\mathrm{\AA}^{-1}$)')
        ax_terms.set_ylabel('Standardized X-EISD score component')
        ax_terms.tick_params(direction='out', length=4, width=0.8)
        ax_terms.legend(
            frameon=True, fancybox=False, edgecolor='black',
            framealpha=0.96, fontsize=6.3,
            )
    fig_nuisance.suptitle(
        'X-EISD scoring diagnostics for the lowest and highest SAXS LS chi-square\n'
        f'Raw and fitted curves with standardized residuals. Amplitude: '
        f'{saxs_amplitude_mode}. Pointwise correction: {saxs_pointwise_correction}.'
        )
    nuisance_png = f'{nuisance_stem}.png'
    nuisance_pdf = f'{nuisance_stem}.pdf'
    fig_nuisance.savefig(nuisance_png, dpi=300, bbox_inches='tight')
    fig_nuisance.savefig(nuisance_pdf, bbox_inches='tight')
    plt.close(fig_nuisance)

    return {
        'ls_png': ls_png,
        'ls_pdf': ls_pdf,
        'nuisance_png': nuisance_png,
        'nuisance_pdf': nuisance_pdf,
        'selection_csv': selection_path,
        }
