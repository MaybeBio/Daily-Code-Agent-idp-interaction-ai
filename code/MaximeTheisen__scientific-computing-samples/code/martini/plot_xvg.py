#!/usr/bin/env python3
"""
Plot GROMACS diagnostics from .xvg files.

Usage:
  python3 plot_xvg.py --prefix em --time-unit step                  # minimisation
  python3 plot_xvg.py --prefix nvt --output nvt_analysis.png        # NVT equilibration
  python3 plot_xvg.py --prefix npt --output npt_analysis.png        # NPT equilibration
  python3 plot_xvg.py --prefix prod --output prod_analysis.png      # production MD

Expects files named: {prefix}_{property}.xvg
Recognised properties:
  potential, energy, temperature, pressure, density,
  box, rmsd_backbone, rmsd_ligand, rg, hbonds

Generate them with gmx energy / gmx rms / gmx gyrate / gmx hbond, e.g.:
  echo "Potential" | gmx energy -f em.edr -o em_potential.xvg
  echo "Temperature" | gmx energy -f nvt.edr -o nvt_temperature.xvg
  echo "Pressure" | gmx energy -f npt.edr -o npt_pressure.xvg
  echo "Density" | gmx energy -f npt.edr -o npt_density.xvg
  echo "Box-X Box-Y Box-Z" | gmx energy -f npt.edr -o npt_box.xvg
  echo "Potential" | gmx energy -f npt.edr -o npt_potential.xvg
  echo "Backbone Backbone" | gmx rms -f prod.xtc -s prod.tpr -o prod_rmsd_backbone.xvg -tu ns
  echo "Ligand Ligand" | gmx rms -f prod.xtc -s prod.tpr -o prod_rmsd_ligand.xvg -tu ns
  echo "Protein" | gmx gyrate -f prod.xtc -s prod.tpr -o prod_rg.xvg
  echo "Receptor Ligand" | gmx hbond -f prod.xtc -s prod.tpr -num prod_hbonds.xvg
"""

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator
from pathlib import Path
import argparse
import re

# ── Style ────────────────────────────────────────────────────
plt.rcParams.update({
    'font.family': 'serif',
    'font.size': 11,
    'axes.linewidth': 0.8,
    'axes.spines.top': False,
    'axes.spines.right': False,
    'xtick.direction': 'out',
    'ytick.direction': 'out',
    'xtick.major.width': 0.8,
    'ytick.major.width': 0.8,
    'xtick.minor.width': 0.5,
    'ytick.minor.width': 0.5,
    'figure.dpi': 150,
})

COLORS = {
    'potential':      '#2D5F8A',
    'energy':         '#2D5F8A',
    'temperature':    '#DD8452',
    'pressure':       '#8172B2',
    'density':        '#937860',
    'box_x':          '#C44E52',
    'box_y':          '#4C72B0',
    'box_z':          '#55A868',
    'rmsd_backbone':  '#C44E52',
    'rmsd_ligand':    '#4C72B0',
    'rg':             '#55A868',
    'hbonds':         '#8172B2',
}

# One data column per property, except for the multi-column box file.
PANEL_CONFIG = {
    'potential':     ('Potential Energy (kJ/mol)', 'Potential Energy'),
    'energy':        ('Total Energy (kJ/mol)', 'Total Energy'),
    'temperature':   ('Temperature (K)', 'Temperature'),
    'pressure':      ('Pressure (bar)', 'Pressure'),
    'density':       ('Density (kg/m3)', 'Density'),
    'rmsd_backbone': ('Backbone RMSD (nm)', 'Backbone RMSD'),
    'rmsd_ligand':   ('Ligand RMSD (nm)', 'Ligand RMSD'),
    'rg':            ('Radius of Gyration (nm)', 'Radius of Gyration'),
    'hbonds':        ('Number of H-bonds', 'Receptor-Ligand H-bonds'),
}


def load_xvg(filename):
    """Read a single XVG dataset with a time/step column and at least one value."""
    data = np.loadtxt(filename, comments=['#', '@'], ndmin=2)
    if data.shape[0] < 2 or data.shape[1] < 2:
        raise ValueError(f'{filename}: expected at least two rows and two columns')
    return data


def x_axis(filename, data, unit=None):
    """Use explicit units, then the XVG axis label, then the GROMACS default (ps)."""
    if unit is None:
        with open(filename, encoding='utf-8', errors='replace') as handle:
            for line in handle:
                if re.match(r'@\s*xaxis\s+label\b', line.strip(), re.I):
                    match = re.search(r'\b(fs|ps|ns|us|ms|s|steps?)\b', line, re.I)
                    if match is None:
                        raise ValueError(f'{filename}: unknown x-axis, specify --time-unit')
                    unit = match.group(1).lower()
                    break
                if line.strip() and not line.lstrip().startswith(('#', '@')):
                    break
    if unit in ('step', 'steps'):
        return data[:, 0], 'Step'
    scale = {'fs': 1e-6, 'ps': 1e-3, 'ns': 1, 'us': 1e3, 'ms': 1e6, 's': 1e9}
    return data[:, 0] * scale[unit or 'ps'], 'Time (ns)'


def running_average(time, values, window):
    """Return centred times, moving means and the effective width for short traces."""
    width = min(window, max(1, len(values) // 4))
    if width == 1:
        return time, values, width
    total = np.cumsum(np.insert(values, 0, 0), dtype=float)
    centres = (time[:len(time) - width + 1] + time[width - 1:]) / 2
    return centres, (total[width:] - total[:-width]) / width, width


def clip_to_percentile(data, pct=0.5):
    """Return ylim that clips extreme outliers based on percentile."""
    lo = np.percentile(data, pct)
    hi = np.percentile(data, 100 - pct)
    margin = (hi - lo) * 0.15
    return lo - margin, hi + margin


def plot_panel(ax, time, data, color, ylabel, title, xlabel,
               window=50, hline=None, clip_outliers=True):
    """Plot a single panel with running average and sensible axis limits."""

    if clip_outliers and len(data) > 10:
        ylo, yhi = clip_to_percentile(data, pct=0.5)
        if hline is not None:
            ylo, yhi = min(ylo, hline), max(yhi, hline)
        if ylo < yhi:
            ax.set_ylim(ylo, yhi)

    # Raw data — adapt opacity to number of points
    n = len(data)
    if n > 1000:
        alpha, lw = 0.10, 0.3
    elif n > 100:
        alpha, lw = 0.25, 0.5
    else:
        alpha, lw = 0.6, 1.0

    ax.plot(time, data, color=color, alpha=alpha, linewidth=lw, rasterized=True)

    # Running average
    t_avg, avg, width = running_average(time, data, window)
    if width > 1:
        ax.plot(t_avg, avg, color=color, linewidth=1.8,
                label=f'Running avg ({width} pts)')
        ax.legend(fontsize=8, frameon=False, loc='upper right')

    # Reference line
    if hline is not None:
        ax.axhline(hline, color='grey', linestyle='--', linewidth=0.6, alpha=0.5)

    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.set_title(title, fontsize=12, fontweight='bold', pad=10)
    ax.xaxis.set_minor_locator(AutoMinorLocator())
    ax.yaxis.set_minor_locator(AutoMinorLocator())

    # Shade last 25% for the summary statistics
    if len(time) > 4:
        t_start = time[int(len(time) * 0.75)]
        ax.axvspan(t_start, time[-1], alpha=0.06, color='green')

    # Stats for last 25%
    last_quarter = data[int(len(data) * 0.75):]
    mean_v = np.mean(last_quarter)
    std_v = np.std(last_quarter)

    # Format annotation based on magnitude
    if abs(mean_v) > 1e4:
        stat_text = f'Last 25%: {mean_v:.4e} ± {std_v:.2e}'
    elif abs(mean_v) > 10:
        stat_text = f'Last 25%: {mean_v:.1f} ± {std_v:.1f}'
    else:
        stat_text = f'Last 25%: {mean_v:.3f} ± {std_v:.3f}'

    if hline is not None:
        stat_text += f' (target: {hline})'

    ax.annotate(stat_text,
                xy=(0.02, 0.08), xycoords='axes fraction', fontsize=8, color='grey',
                bbox=dict(boxstyle='round,pad=0.3', fc='white', ec='lightgrey', alpha=0.9))

    return mean_v, std_v


def plot_box_panel(ax, time, data, window, xlabel):
    """Special handler for box dimensions (multiple columns)."""
    n_cols = min(data.shape[1] - 1, 3)
    labels = ['Box-X', 'Box-Y', 'Box-Z'][:n_cols]
    colors = [COLORS['box_x'], COLORS['box_y'], COLORS['box_z']][:n_cols]

    n = len(time)
    if n > 1000:
        alpha, lw = 0.10, 0.3
    elif n > 100:
        alpha, lw = 0.25, 0.5
    else:
        alpha, lw = 0.6, 1.0

    all_box_data = []
    for i, (label, color) in enumerate(zip(labels, colors)):
        col = data[:, i + 1]
        all_box_data.append(col)
        t_avg, avg, width = running_average(time, col, window)
        ax.plot(time, col, color=color, alpha=alpha, linewidth=lw, rasterized=True,
                label=label if width == 1 else None)
        if width > 1:
            ax.plot(t_avg, avg, color=color, linewidth=1.8, label=label)

    # Auto-scale
    all_vals = np.concatenate(all_box_data)
    ylo, yhi = clip_to_percentile(all_vals, pct=0.5)
    ymean = np.mean(all_vals)
    if (yhi - ylo) < 0.5:
        ylo = ymean - 0.25
        yhi = ymean + 0.25
    ax.set_ylim(ylo, yhi)

    ax.set_xlabel(xlabel)
    ax.set_ylabel('Box dimension (nm)')
    ax.set_title('Box Dimensions', fontsize=12, fontweight='bold', pad=10)
    ax.legend(fontsize=9, frameon=False, ncol=3, loc='upper right')
    ax.xaxis.set_minor_locator(AutoMinorLocator())
    ax.yaxis.set_minor_locator(AutoMinorLocator())

    if len(time) > 4:
        t_start = time[int(len(time) * 0.75)]
        ax.axvspan(t_start, time[-1], alpha=0.06, color='green')

    last_q = int(len(time) * 0.75)
    dims = [f'{np.mean(data[last_q:, i + 1]):.3f}' for i in range(n_cols)]
    ax.annotate(
        f'Last 25% avg: {" × ".join(dims)} nm',
        xy=(0.02, 0.08), xycoords='axes fraction', fontsize=8, color='grey',
        bbox=dict(boxstyle='round,pad=0.3', fc='white', ec='lightgrey', alpha=0.9))


def main():
    parser = argparse.ArgumentParser(
        description='Plot GROMACS diagnostics from .xvg files',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  python3 plot_xvg.py --prefix em --time-unit step         # minimisation
  python3 plot_xvg.py --prefix nvt                         # NVT equilibration
  python3 plot_xvg.py --prefix npt --window 10             # NPT (short run)
  python3 plot_xvg.py --prefix prod --window 50            # production MD
        """)
    parser.add_argument('--prefix', default='npt',
                        help='File prefix (default: npt)')
    parser.add_argument('--output', default=None,
                        help='Output filename (default: {prefix}_analysis.png)')
    parser.add_argument('--window', type=int, default=None,
                        help='Running average window in data points (auto if omitted)')
    parser.add_argument('--temperature-target', type=float, help='Reference temperature (K)')
    parser.add_argument('--pressure-target', type=float, help='Reference pressure (bar)')
    parser.add_argument('--time-unit', choices=['fs', 'ps', 'ns', 'us', 'ms', 's', 'step'],
                        help='Override XVG time labels for all panels (unlabelled files use ps)')
    args = parser.parse_args()
    if args.window is not None and args.window < 1:
        parser.error('--window must be positive')
    targets = {'temperature': args.temperature_target, 'pressure': args.pressure_target}

    prefix = args.prefix
    output = args.output or f'{prefix}_analysis.png'

    # ── Detect available files ───────────────────────────────
    all_properties = list(PANEL_CONFIG.keys()) + ['box']
    files = {}
    for name in all_properties:
        fname = f'{prefix}_{name}.xvg'
        if Path(fname).exists():
            files[name] = fname
            print(f'  Found: {fname}')

    if not files:
        parser.error(f'No recognised XVG files found. Expected e.g. {prefix}_potential.xvg')

    if args.window is None:
        # Read first file to estimate appropriate window
        first_file = list(files.values())[0]
        first_data = load_xvg(first_file)
        n_points = len(first_data)
        window = max(3, n_points // 20)
        print(f'  Auto window: {window} points (from {n_points} data points)')
    else:
        window = args.window

    n_panels = len(files)

    # ── Create figure ────────────────────────────────────────
    fig, axes = plt.subplots(n_panels, 1, figsize=(10, 3.2 * n_panels),
                             constrained_layout=True)
    if n_panels == 1:
        axes = [axes]

    panel_idx = 0

    # ── Plot each property ───────────────────────────────────
    # Plot in a sensible order
    plot_order = ['potential', 'energy', 'temperature', 'pressure',
                  'density', 'box', 'rmsd_backbone', 'rmsd_ligand',
                  'rg', 'hbonds']

    for prop in plot_order:
        if prop not in files:
            continue

        data = load_xvg(files[prop])

        time, xlabel = x_axis(files[prop], data, args.time_unit)
        if prop == 'box':
            plot_box_panel(axes[panel_idx], time, data, window, xlabel)
        else:
            ylabel, title = PANEL_CONFIG[prop]
            hline = targets.get(prop)

            # Use column 1 (first data column after time)
            values = data[:, 1]

            color = COLORS.get(prop, '#2D5F8A')
            plot_panel(axes[panel_idx], time, values, color,
                       ylabel, title, xlabel,
                       window=window, hline=hline)

        panel_idx += 1

    # ── Title and save ───────────────────────────────────────
    stage_names = {
        'em': 'Energy Minimisation',
        'equil': 'Equilibration',
        'nvt': 'NVT Equilibration',
        'npt': 'NPT Equilibration',
        'prod': 'Production MD',
    }
    stage = stage_names.get(prefix, prefix.replace('_', ' ').title())

    fig.suptitle(f'{stage} — Diagnostics',
                 fontsize=14, fontweight='bold', y=1.04)
    fig.savefig(output, dpi=200, bbox_inches='tight',
                facecolor='white', edgecolor='none')
    plt.close(fig)
    print(f'\nSaved: {output}')


if __name__ == '__main__':
    main()