#!/usr/bin/env python3
"""
RMSD plots for 250 ns MD — OmpK36 + Procteicin
Generates individual + combined overlay RMSD plot
"""

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import rcParams
import os

# Publication-quality style
rcParams['font.family'] = 'sans-serif'
rcParams['font.sans-serif'] = ['Arial', 'Helvetica', 'DejaVu Sans']
rcParams['font.size'] = 12
rcParams['axes.linewidth'] = 1.5
rcParams['xtick.major.width'] = 1.2
rcParams['ytick.major.width'] = 1.2
rcParams['xtick.major.size'] = 6
rcParams['ytick.major.size'] = 6
rcParams['xtick.direction'] = 'in'
rcParams['ytick.direction'] = 'in'
rcParams['axes.labelweight'] = 'bold'
rcParams['figure.dpi'] = 300

COLORS = {
    'backbone': '#2563EB',   # Deep blue
    'ompk36': '#059669',     # Emerald
    'ligand': '#DC2626',     # Red
    'accent': '#7C3AED',     # Purple
}

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.environ.get('MD_ANALYSIS_DIR', os.path.join(BASE_DIR, 'analysis'))
OUT_DIR = os.environ.get('MD_PLOTS_DIR', os.path.join(BASE_DIR, 'plots'))
os.makedirs(OUT_DIR, exist_ok=True)


def parse_xvg(filepath):
    data = []
    with open(filepath, 'r') as f:
        for line in f:
            if line.startswith(('#', '@')):
                continue
            parts = line.split()
            if len(parts) >= 2:
                data.append([float(x) for x in parts])
    return np.array(data)


def running_average(data, window=50):
    if len(data) < window:
        return data
    kernel = np.ones(window) / window
    return np.convolve(data, kernel, mode='same')


# Load all RMSD data
print("Loading RMSD data...")
rmsd_bb = parse_xvg(os.path.join(DATA_DIR, 'rmsd_backbone.xvg'))
rmsd_ompk36 = parse_xvg(os.path.join(DATA_DIR, 'rmsd_ompk36.xvg'))
rmsd_lig = parse_xvg(os.path.join(DATA_DIR, 'rmsd_ligand.xvg'))

datasets = {
    'Complex Backbone': (rmsd_bb, COLORS['backbone']),
    'OmpK36 Backbone': (rmsd_ompk36, COLORS['ompk36']),
    'Procteicin (Ligand)': (rmsd_lig, COLORS['ligand']),
}


# ============================================================
# 1. Individual RMSD plots
# ============================================================
filenames = {
    'Complex Backbone': 'rmsd_backbone.png',
    'OmpK36 Backbone': 'rmsd_ompk36.png',
    'Procteicin (Ligand)': 'rmsd_ligand.png',
}

for name, (data, color) in datasets.items():
    print(f"Plotting {name} RMSD...")
    time_ns = data[:, 0]
    rmsd_nm = data[:, 1]

    fig, ax = plt.subplots(figsize=(8, 4.5))
    ax.plot(time_ns, rmsd_nm * 10, color=color, alpha=0.3, linewidth=0.5, label='Raw')
    ax.plot(time_ns, running_average(rmsd_nm * 10, window=50), color=color,
            linewidth=2.0, label='Running avg (5 ns)')

    # Mean line (skip first 20% for equilibration)
    skip = len(rmsd_nm) // 5
    mean_rmsd = np.mean(rmsd_nm[skip:]) * 10
    ax.axhline(y=mean_rmsd, color='#DC2626', linestyle='--', alpha=0.6, linewidth=1.2)
    ax.text(time_ns[-1] * 0.65, mean_rmsd + 0.3, f'Mean = {mean_rmsd:.2f} Å',
            color='#DC2626', fontsize=11, fontweight='bold')

    ax.set_xlabel('Time (ns)', fontsize=14)
    ax.set_ylabel('RMSD (Å)', fontsize=14)
    ax.set_title(f'{name} RMSD — OmpK36–Procteicin (250 ns)',
                 fontsize=15, fontweight='bold', pad=12)
    ax.set_xlim(0, time_ns[-1])
    ax.set_ylim(bottom=0)
    ax.legend(loc='lower right', frameon=True, framealpha=0.9, edgecolor='gray', fontsize=11)
    ax.grid(True, alpha=0.3, linestyle='--')
    ax.tick_params(labelsize=12)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, filenames[name]), dpi=300, bbox_inches='tight')
    plt.close()
    print(f"  Mean (post-equil): {mean_rmsd:.2f} Å")


# ============================================================
# 2. Combined overlay RMSD plot
# ============================================================
print("\nPlotting combined RMSD overlay...")
fig, ax = plt.subplots(figsize=(10, 5.5))

for name, (data, color) in datasets.items():
    time_ns = data[:, 0]
    rmsd_nm = data[:, 1]
    ax.plot(time_ns, running_average(rmsd_nm * 10, window=50), color=color,
            linewidth=2.0, label=name, alpha=0.9)
    # Light raw trace
    ax.plot(time_ns, rmsd_nm * 10, color=color, alpha=0.1, linewidth=0.3)

ax.set_xlabel('Time (ns)', fontsize=14)
ax.set_ylabel('RMSD (Å)', fontsize=14)
ax.set_title('RMSD Comparison — OmpK36–Procteicin Complex (250 ns)',
             fontsize=15, fontweight='bold', pad=12)
ax.set_xlim(0, time_ns[-1])
ax.set_ylim(bottom=0)
ax.legend(loc='upper left', frameon=True, framealpha=0.95, edgecolor='gray',
          fontsize=12, fancybox=True, shadow=True)
ax.grid(True, alpha=0.3, linestyle='--')
ax.tick_params(labelsize=12)
fig.tight_layout()
fig.savefig(os.path.join(OUT_DIR, 'rmsd_combined.png'), dpi=300, bbox_inches='tight')
plt.close()


# ============================================================
# 3. Three-panel RMSD figure
# ============================================================
print("Plotting 3-panel RMSD figure...")
fig, axes = plt.subplots(1, 3, figsize=(18, 5))

panel_labels = ['A', 'B', 'C']
for idx, (name, (data, color)) in enumerate(datasets.items()):
    ax = axes[idx]
    time_ns = data[:, 0]
    rmsd_nm = data[:, 1]

    ax.plot(time_ns, rmsd_nm * 10, color=color, alpha=0.2, linewidth=0.4)
    ax.plot(time_ns, running_average(rmsd_nm * 10, window=50), color=color, linewidth=2.0)

    skip = len(rmsd_nm) // 5
    mean_rmsd = np.mean(rmsd_nm[skip:]) * 10
    ax.axhline(y=mean_rmsd, color='gray', linestyle='--', alpha=0.7, linewidth=1.0)
    ax.text(time_ns[-1] * 0.55, mean_rmsd + 0.3, f'Mean = {mean_rmsd:.2f} Å',
            color='gray', fontsize=10, fontweight='bold')

    ax.set_xlabel('Time (ns)', fontsize=12)
    ax.set_ylabel('RMSD (Å)', fontsize=12)
    ax.set_title(f'{panel_labels[idx]}. {name}', fontsize=13, fontweight='bold', loc='left')
    ax.set_xlim(0, time_ns[-1])
    ax.set_ylim(bottom=0)
    ax.grid(True, alpha=0.3, linestyle='--')
    ax.tick_params(labelsize=11)

fig.suptitle('RMSD Analysis — OmpK36–Procteicin Complex (250 ns MD)',
             fontsize=16, fontweight='bold', y=1.02)
fig.tight_layout()
fig.savefig(os.path.join(OUT_DIR, 'rmsd_three_panel.png'), dpi=300, bbox_inches='tight')
plt.close()

# Print summary
print("\n" + "="*60)
print("RMSD Summary (post-equilibration means)")
print("="*60)
for name, (data, _) in datasets.items():
    skip = len(data) // 5
    mean = np.mean(data[skip:, 1]) * 10
    std = np.std(data[skip:, 1]) * 10
    print(f"  {name:25s}: {mean:.2f} ± {std:.2f} Å")
print("="*60)

print(f"\n✅ All RMSD plots saved to: {OUT_DIR}/")
print("Files generated:")
for f in sorted(os.listdir(OUT_DIR)):
    if 'rmsd' in f:
        print(f"  - {f}")
