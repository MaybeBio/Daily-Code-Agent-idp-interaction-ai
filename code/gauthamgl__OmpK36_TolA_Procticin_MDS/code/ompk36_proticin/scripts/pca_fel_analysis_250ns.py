#!/usr/bin/env python3
"""
PCA and Free Energy Landscape (FEL) Analysis
System: OmpK36–Procteicin Complex (250 ns Production MD)

Performs:
1. PCA on Cα atoms of the protein complex
2. Projection of trajectory onto PC1 and PC2
3. Free Energy Landscape (FEL) as -kT*ln(P(PC1,PC2))
4. Publication-quality plots at 600 DPI (PNG + TIFF)
"""

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import rcParams
from matplotlib.colors import LinearSegmentedColormap
import matplotlib.ticker as ticker
from sklearn.decomposition import PCA
import MDAnalysis as mda
from MDAnalysis.analysis import align
import os
import sys
import time

# ============================================================
# Publication-quality style settings (600 DPI)
# ============================================================
DPI = 600

rcParams['font.family'] = 'sans-serif'
rcParams['font.sans-serif'] = ['Arial', 'Helvetica', 'DejaVu Sans']
rcParams['font.size'] = 12
rcParams['axes.linewidth'] = 1.5
rcParams['xtick.major.width'] = 1.2
rcParams['ytick.major.width'] = 1.2
rcParams['xtick.major.size'] = 6
rcParams['ytick.major.size'] = 6
rcParams['xtick.minor.size'] = 3
rcParams['ytick.minor.size'] = 3
rcParams['xtick.direction'] = 'in'
rcParams['ytick.direction'] = 'in'
rcParams['axes.labelweight'] = 'bold'
rcParams['figure.dpi'] = DPI
rcParams['savefig.dpi'] = DPI
rcParams['pdf.fonttype'] = 42
rcParams['ps.fonttype'] = 42
rcParams['mathtext.default'] = 'regular'

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT_DIR = os.environ.get('MD_PLOTS_DIR', os.path.join(BASE_DIR, 'plots'))
os.makedirs(OUT_DIR, exist_ok=True)

SIM_LENGTH = "250 ns"
SYSTEM_NAME = "OmpK36–Procteicin"

# Boltzmann constant in kJ/(mol·K)
kB = 8.314e-3  # kJ/(mol·K)
T = 300.0       # Temperature in K
kT = kB * T     # ~2.494 kJ/mol


def save_publication(fig, basename):
    """Save figure in PNG (600 DPI) and TIFF (600 DPI, LZW compressed)."""
    png_path = os.path.join(OUT_DIR, f'{basename}.png')
    tiff_path = os.path.join(OUT_DIR, f'{basename}.tiff')
    fig.savefig(png_path, dpi=DPI, bbox_inches='tight',
                facecolor='white', edgecolor='none')
    fig.savefig(tiff_path, dpi=DPI, bbox_inches='tight',
                facecolor='white', edgecolor='none',
                pil_kwargs={'compression': 'tiff_lzw'})
    print(f"  Saved: {basename}.png + .tiff ({DPI} DPI)")


# ============================================================
# 1. Load trajectory and perform alignment
# ============================================================
print("=" * 65)
print("  PCA & Free Energy Landscape Analysis")
print(f"  System: {SYSTEM_NAME} ({SIM_LENGTH})")
print("=" * 65)

DATA_DIR = os.environ.get('MD_ANALYSIS_DIR', os.path.join(BASE_DIR, 'analysis'))
traj_pdb = os.environ.get('MD_TRAJ_PDB', os.path.join(BASE_DIR, 'protein_traj_250ns.pdb'))
ref_pdb = os.environ.get('MD_REF_PDB', os.path.join(DATA_DIR, 'snapshot_0ps.pdb'))

print(f"\nLoading trajectory: {traj_pdb}")
print("  (This may take a few minutes for a 439 MB PDB trajectory...)")

t0 = time.time()
u = mda.Universe(traj_pdb)
print(f"  Loaded in {time.time()-t0:.1f}s")
print(f"  Atoms: {u.atoms.n_atoms}")
print(f"  Frames: {u.trajectory.n_frames}")

# Select Cα atoms for PCA (standard practice for protein PCA)
ca_atoms = u.select_atoms("name CA")
print(f"  Cα atoms selected: {ca_atoms.n_atoms}")

# Separate chains for per-chain analysis
ca_chainA = u.select_atoms("name CA and segid A")
ca_chainD = u.select_atoms("name CA and segid D")
print(f"  Chain A (OmpK36) Cα: {ca_chainA.n_atoms}")
print(f"  Chain D (Procteicin) Cα: {ca_chainD.n_atoms}")

# ============================================================
# 2. Align trajectory to first frame using Cα atoms
# ============================================================
print("\nAligning trajectory to first frame (Cα atoms)...")
t0 = time.time()

# Use the first frame as reference
ref = mda.Universe(traj_pdb)
align.AlignTraj(u, ref, select='name CA', in_memory=True).run()
print(f"  Alignment done in {time.time()-t0:.1f}s")

# ============================================================
# 3. Extract Cα coordinates for PCA
# ============================================================
print("\nExtracting Cα coordinates for PCA...")
n_frames = u.trajectory.n_frames
n_ca = ca_atoms.n_atoms
coords = np.zeros((n_frames, n_ca * 3))

for i, ts in enumerate(u.trajectory):
    coords[i] = ca_atoms.positions.flatten()

# Time array (ns)
# 251 frames over 250 ns → 1 ns per frame
time_ns = np.linspace(0, 250, n_frames)

print(f"  Coordinate matrix: {coords.shape} (frames × 3N)")

# ============================================================
# 4. Perform PCA
# ============================================================
print("\nPerforming PCA...")
pca = PCA()
projections = pca.fit_transform(coords)

# Variance explained
var_explained = pca.explained_variance_ratio_ * 100
cumvar = np.cumsum(var_explained)

print(f"  PC1: {var_explained[0]:.1f}% variance")
print(f"  PC2: {var_explained[1]:.1f}% variance")
print(f"  PC3: {var_explained[2]:.1f}% variance")
print(f"  PC1+PC2: {var_explained[0]+var_explained[1]:.1f}% variance")
print(f"  First 10 PCs: {cumvar[9]:.1f}% cumulative variance")

pc1 = projections[:, 0]
pc2 = projections[:, 1]
pc3 = projections[:, 2]

# ============================================================
# 5. Plot: Eigenvalue Spectrum (Scree Plot)
# ============================================================
print("\n--- Plotting Scree Plot ---")
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5))

# Bar plot of top 20 eigenvalues
n_show = 20
ax1.bar(range(1, n_show+1), var_explained[:n_show], color='#2563EB',
        edgecolor='#1e40af', alpha=0.85, linewidth=0.8)
ax1.set_xlabel('Principal Component', fontsize=14)
ax1.set_ylabel('Variance Explained (%)', fontsize=14)
ax1.set_title('A. Eigenvalue Spectrum', fontsize=15, fontweight='bold', loc='left', pad=12)
ax1.set_xlim(0.4, n_show + 0.6)
ax1.set_xticks(range(1, n_show+1, 2))
ax1.grid(True, alpha=0.3, linestyle='--', axis='y')
ax1.tick_params(labelsize=12)

# Annotate PC1 and PC2
ax1.annotate(f'{var_explained[0]:.1f}%', (1, var_explained[0]),
             textcoords="offset points", xytext=(10, 5),
             fontsize=11, fontweight='bold', color='#DC2626')
ax1.annotate(f'{var_explained[1]:.1f}%', (2, var_explained[1]),
             textcoords="offset points", xytext=(10, 5),
             fontsize=11, fontweight='bold', color='#DC2626')

# Cumulative variance
ax2.plot(range(1, n_show+1), cumvar[:n_show], 'o-', color='#059669',
         linewidth=2.0, markersize=6, markerfacecolor='white',
         markeredgecolor='#059669', markeredgewidth=2)
ax2.axhline(y=80, color='#DC2626', linestyle='--', alpha=0.6, linewidth=1.2,
            label='80% threshold')
ax2.axhline(y=90, color='#7C3AED', linestyle='--', alpha=0.6, linewidth=1.2,
            label='90% threshold')
ax2.set_xlabel('Principal Component', fontsize=14)
ax2.set_ylabel('Cumulative Variance (%)', fontsize=14)
ax2.set_title('B. Cumulative Variance', fontsize=15, fontweight='bold', loc='left', pad=12)
ax2.set_xlim(0.5, n_show + 0.5)
ax2.set_ylim(0, 105)
ax2.set_xticks(range(1, n_show+1, 2))
ax2.legend(loc='lower right', frameon=True, framealpha=0.9, fontsize=11)
ax2.grid(True, alpha=0.3, linestyle='--')
ax2.tick_params(labelsize=12)

fig.suptitle(f'PCA Eigenvalue Analysis — {SYSTEM_NAME} ({SIM_LENGTH})',
             fontsize=16, fontweight='bold', y=1.02)
fig.tight_layout()
save_publication(fig, 'pca_scree_plot')
plt.close()

# ============================================================
# 6. Plot: PC1 vs PC2 Scatter (colored by time)
# ============================================================
print("\n--- Plotting PC1 vs PC2 Projection ---")
fig, ax = plt.subplots(figsize=(8, 7))

scatter = ax.scatter(pc1, pc2, c=time_ns, cmap='coolwarm', s=30,
                     alpha=0.8, edgecolors='none', zorder=2)
cbar = plt.colorbar(scatter, ax=ax, pad=0.02, shrink=0.85)
cbar.set_label('Time (ns)', fontsize=13, fontweight='bold')
cbar.ax.tick_params(labelsize=11)

# Mark start and end
ax.scatter(pc1[0], pc2[0], c='lime', s=200, marker='*', edgecolors='black',
           linewidths=1.5, zorder=5, label='Start (0 ns)')
ax.scatter(pc1[-1], pc2[-1], c='red', s=200, marker='*', edgecolors='black',
           linewidths=1.5, zorder=5, label=f'End ({SIM_LENGTH})')

ax.set_xlabel(f'PC1 ({var_explained[0]:.1f}%)', fontsize=14)
ax.set_ylabel(f'PC2 ({var_explained[1]:.1f}%)', fontsize=14)
ax.set_title(f'PCA Projection — {SYSTEM_NAME} ({SIM_LENGTH})',
             fontsize=15, fontweight='bold', pad=12)
ax.legend(loc='upper right', frameon=True, framealpha=0.95, edgecolor='gray',
          fontsize=11, fancybox=True)
ax.grid(True, alpha=0.3, linestyle='--')
ax.tick_params(labelsize=12)
ax.set_aspect('equal', adjustable='datalim')
fig.tight_layout()
save_publication(fig, 'pca_pc1_vs_pc2')
plt.close()

# ============================================================
# 7. Plot: PC1 and PC2 time series
# ============================================================
print("\n--- Plotting PC Time Series ---")
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10, 7), sharex=True)

ax1.plot(time_ns, pc1, color='#2563EB', alpha=0.6, linewidth=1.0)
ax1.set_ylabel(f'PC1 ({var_explained[0]:.1f}%)', fontsize=13)
ax1.set_title(f'Principal Component Projections — {SYSTEM_NAME} ({SIM_LENGTH})',
              fontsize=15, fontweight='bold', pad=12)
ax1.axhline(y=0, color='gray', linestyle='-', alpha=0.3, linewidth=0.8)
ax1.grid(True, alpha=0.3, linestyle='--')
ax1.tick_params(labelsize=12)

ax2.plot(time_ns, pc2, color='#DC2626', alpha=0.6, linewidth=1.0)
ax2.set_xlabel('Time (ns)', fontsize=14)
ax2.set_ylabel(f'PC2 ({var_explained[1]:.1f}%)', fontsize=13)
ax2.axhline(y=0, color='gray', linestyle='-', alpha=0.3, linewidth=0.8)
ax2.grid(True, alpha=0.3, linestyle='--')
ax2.tick_params(labelsize=12)
ax2.set_xlim(0, time_ns[-1])

fig.tight_layout()
save_publication(fig, 'pca_time_series')
plt.close()

# ============================================================
# 8. Free Energy Landscape (FEL) — PC1 vs PC2
# ============================================================
print("\n--- Computing Free Energy Landscape ---")

# 2D histogram for probability density
n_bins = 80
H, xedges, yedges = np.histogram2d(pc1, pc2, bins=n_bins, density=True)

# Convert to free energy: ΔG = -kT * ln(P/Pmax)
# Set zero-population bins to NaN
H_masked = np.where(H > 0, H, np.nan)
G = -kT * np.log(H_masked / np.nanmax(H_masked))

# Cap maximum energy for visualization
G_max = np.nanpercentile(G[np.isfinite(G)], 98)
G_plot = np.clip(G, 0, G_max)

# Create custom colormap (deep blue → cyan → green → yellow → red → dark red)
colors_fel = ['#0d47a1', '#1976d2', '#00acc1', '#00c853',
              '#ffeb3b', '#ff9800', '#f44336', '#b71c1c']
fel_cmap = LinearSegmentedColormap.from_list('FEL', colors_fel, N=256)

# ---- Main FEL Plot ----
print("  Plotting FEL contour map...")
fig, ax = plt.subplots(figsize=(9, 7.5))

# Use bin centers
xcenters = (xedges[:-1] + xedges[1:]) / 2
ycenters = (yedges[:-1] + yedges[1:]) / 2
X, Y = np.meshgrid(xcenters, ycenters)

# Contour fill
cf = ax.contourf(X, Y, G_plot.T, levels=25, cmap=fel_cmap, alpha=0.95)
cbar = plt.colorbar(cf, ax=ax, pad=0.02, shrink=0.85)
cbar.set_label('ΔG (kJ/mol)', fontsize=13, fontweight='bold')
cbar.ax.tick_params(labelsize=11)

# Contour lines
cs = ax.contour(X, Y, G_plot.T, levels=12, colors='black', alpha=0.3,
                linewidths=0.5)

# Mark the global minimum
min_idx = np.unravel_index(np.nanargmin(G), G.shape)
ax.scatter(xcenters[min_idx[0]], ycenters[min_idx[1]], c='white', s=150,
           marker='*', edgecolors='black', linewidths=1.5, zorder=5,
           label='Global minimum')

ax.set_xlabel(f'PC1 ({var_explained[0]:.1f}%)', fontsize=14)
ax.set_ylabel(f'PC2 ({var_explained[1]:.1f}%)', fontsize=14)
ax.set_title(f'Free Energy Landscape — {SYSTEM_NAME} ({SIM_LENGTH})',
             fontsize=15, fontweight='bold', pad=12)
ax.legend(loc='upper right', frameon=True, framealpha=0.95, edgecolor='gray',
          fontsize=11, fancybox=True)
ax.tick_params(labelsize=12)
fig.tight_layout()
save_publication(fig, 'fel_pc1_pc2')
plt.close()

# ---- FEL with trajectory overlay ----
print("  Plotting FEL with trajectory overlay...")
fig, ax = plt.subplots(figsize=(9, 7.5))

cf = ax.contourf(X, Y, G_plot.T, levels=25, cmap=fel_cmap, alpha=0.85)
cbar = plt.colorbar(cf, ax=ax, pad=0.02, shrink=0.85)
cbar.set_label('ΔG (kJ/mol)', fontsize=13, fontweight='bold')
cbar.ax.tick_params(labelsize=11)

# Overlay trajectory path
ax.plot(pc1, pc2, color='white', alpha=0.4, linewidth=0.5, zorder=3)
ax.scatter(pc1, pc2, c=time_ns, cmap='coolwarm', s=15, alpha=0.7,
           edgecolors='none', zorder=4)

# Mark start/end
ax.scatter(pc1[0], pc2[0], c='lime', s=200, marker='*', edgecolors='black',
           linewidths=1.5, zorder=6, label='Start (0 ns)')
ax.scatter(pc1[-1], pc2[-1], c='red', s=200, marker='*', edgecolors='black',
           linewidths=1.5, zorder=6, label=f'End ({SIM_LENGTH})')

ax.set_xlabel(f'PC1 ({var_explained[0]:.1f}%)', fontsize=14)
ax.set_ylabel(f'PC2 ({var_explained[1]:.1f}%)', fontsize=14)
ax.set_title(f'FEL with Trajectory — {SYSTEM_NAME} ({SIM_LENGTH})',
             fontsize=15, fontweight='bold', pad=12)
ax.legend(loc='upper right', frameon=True, framealpha=0.95, edgecolor='gray',
          fontsize=11, fancybox=True)
ax.tick_params(labelsize=12)
fig.tight_layout()
save_publication(fig, 'fel_with_trajectory')
plt.close()

# ============================================================
# 9. 1D Free Energy Profiles along PC1 and PC2
# ============================================================
print("\n--- Plotting 1D Free Energy Profiles ---")
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5))

for ax, pc_data, pc_label, pc_var, color in [
    (ax1, pc1, 'PC1', var_explained[0], '#2563EB'),
    (ax2, pc2, 'PC2', var_explained[1], '#DC2626')
]:
    hist, edges = np.histogram(pc_data, bins=60, density=True)
    centers = (edges[:-1] + edges[1:]) / 2
    # Free energy
    hist_masked = np.where(hist > 0, hist, np.nan)
    G_1d = -kT * np.log(hist_masked / np.nanmax(hist_masked))
    G_1d_plot = np.where(np.isfinite(G_1d), G_1d, np.nan)

    ax.plot(centers, G_1d_plot, color=color, linewidth=2.0)
    ax.fill_between(centers, 0, G_1d_plot, alpha=0.2, color=color,
                    where=np.isfinite(G_1d_plot))

    # Mark minimum
    valid = np.isfinite(G_1d_plot)
    if np.any(valid):
        min_i = np.nanargmin(G_1d_plot)
        ax.scatter(centers[min_i], G_1d_plot[min_i], c='red', s=80, zorder=5,
                   marker='v', edgecolors='black', linewidths=1.2)
        ax.annotate(f'Min at {centers[min_i]:.1f}',
                    (centers[min_i], G_1d_plot[min_i]),
                    textcoords="offset points", xytext=(15, 10),
                    fontsize=10, fontweight='bold', color='#DC2626')

    ax.set_xlabel(f'{pc_label} ({pc_var:.1f}%)', fontsize=14)
    ax.set_ylabel('ΔG (kJ/mol)', fontsize=14)
    ax.set_ylim(bottom=0)
    ax.grid(True, alpha=0.3, linestyle='--')
    ax.tick_params(labelsize=12)

ax1.set_title(f'A. Free Energy along PC1', fontsize=13, fontweight='bold', loc='left')
ax2.set_title(f'B. Free Energy along PC2', fontsize=13, fontweight='bold', loc='left')

fig.suptitle(f'1D Free Energy Profiles — {SYSTEM_NAME} ({SIM_LENGTH})',
             fontsize=16, fontweight='bold', y=1.02)
fig.tight_layout()
save_publication(fig, 'fel_1d_profiles')
plt.close()

# ============================================================
# 10. Combined 2×2 Panel (PCA + FEL overview)
# ============================================================
print("\n--- Plotting Combined 2×2 Panel ---")
fig, axes = plt.subplots(2, 2, figsize=(14, 12))

# Panel A: Scree plot
ax = axes[0, 0]
ax.bar(range(1, n_show+1), var_explained[:n_show], color='#2563EB',
       edgecolor='#1e40af', alpha=0.85, linewidth=0.8)
ax.set_xlabel('Principal Component', fontsize=12)
ax.set_ylabel('Variance Explained (%)', fontsize=12)
ax.set_title('A. Eigenvalue Spectrum', fontsize=13, fontweight='bold', loc='left')
ax.set_xlim(0.4, n_show + 0.6)
ax.set_xticks(range(1, n_show+1, 2))
ax.grid(True, alpha=0.3, linestyle='--', axis='y')
ax.tick_params(labelsize=11)

# Panel B: PC1 vs PC2 scatter
ax = axes[0, 1]
scatter = ax.scatter(pc1, pc2, c=time_ns, cmap='coolwarm', s=20,
                     alpha=0.8, edgecolors='none')
cbar = plt.colorbar(scatter, ax=ax, pad=0.02, shrink=0.85)
cbar.set_label('Time (ns)', fontsize=11)
cbar.ax.tick_params(labelsize=10)
ax.scatter(pc1[0], pc2[0], c='lime', s=120, marker='*', edgecolors='black',
           linewidths=1.2, zorder=5)
ax.scatter(pc1[-1], pc2[-1], c='red', s=120, marker='*', edgecolors='black',
           linewidths=1.2, zorder=5)
ax.set_xlabel(f'PC1 ({var_explained[0]:.1f}%)', fontsize=12)
ax.set_ylabel(f'PC2 ({var_explained[1]:.1f}%)', fontsize=12)
ax.set_title('B. PCA Projection', fontsize=13, fontweight='bold', loc='left')
ax.grid(True, alpha=0.3, linestyle='--')
ax.tick_params(labelsize=11)

# Panel C: FEL contour
ax = axes[1, 0]
cf = ax.contourf(X, Y, G_plot.T, levels=20, cmap=fel_cmap, alpha=0.95)
cbar = plt.colorbar(cf, ax=ax, pad=0.02, shrink=0.85)
cbar.set_label('ΔG (kJ/mol)', fontsize=11)
cbar.ax.tick_params(labelsize=10)
ax.contour(X, Y, G_plot.T, levels=10, colors='black', alpha=0.2, linewidths=0.4)
ax.scatter(xcenters[min_idx[0]], ycenters[min_idx[1]], c='white', s=100,
           marker='*', edgecolors='black', linewidths=1.2, zorder=5)
ax.set_xlabel(f'PC1 ({var_explained[0]:.1f}%)', fontsize=12)
ax.set_ylabel(f'PC2 ({var_explained[1]:.1f}%)', fontsize=12)
ax.set_title('C. Free Energy Landscape', fontsize=13, fontweight='bold', loc='left')
ax.tick_params(labelsize=11)

# Panel D: 1D FEL profiles
ax = axes[1, 1]
for pc_data, pc_label, pc_var, color in [
    (pc1, 'PC1', var_explained[0], '#2563EB'),
    (pc2, 'PC2', var_explained[1], '#DC2626')
]:
    hist, edges = np.histogram(pc_data, bins=60, density=True)
    centers = (edges[:-1] + edges[1:]) / 2
    hist_m = np.where(hist > 0, hist, np.nan)
    G_1d = -kT * np.log(hist_m / np.nanmax(hist_m))
    G_1d = np.where(np.isfinite(G_1d), G_1d, np.nan)
    ax.plot(centers, G_1d, color=color, linewidth=2.0,
            label=f'{pc_label} ({pc_var:.1f}%)')
    ax.fill_between(centers, 0, G_1d, alpha=0.15, color=color,
                    where=np.isfinite(G_1d))
ax.set_xlabel('PC Projection (Å)', fontsize=12)
ax.set_ylabel('ΔG (kJ/mol)', fontsize=12)
ax.set_title('D. 1D Free Energy Profiles', fontsize=13, fontweight='bold', loc='left')
ax.set_ylim(bottom=0)
ax.legend(loc='upper right', frameon=True, framealpha=0.9, fontsize=10)
ax.grid(True, alpha=0.3, linestyle='--')
ax.tick_params(labelsize=11)

fig.suptitle(f'PCA & Free Energy Landscape — {SYSTEM_NAME} ({SIM_LENGTH})',
             fontsize=16, fontweight='bold', y=1.01)
fig.tight_layout()
save_publication(fig, 'pca_fel_combined_panel')
plt.close()

# ============================================================
# 11. Save numerical data
# ============================================================
print("\n--- Saving numerical data ---")
np.savetxt(os.path.join(OUT_DIR, 'pca_projections.dat'),
           np.column_stack([time_ns, pc1, pc2, pc3]),
           header='Time(ns)  PC1  PC2  PC3', fmt='%.4f')
np.savetxt(os.path.join(OUT_DIR, 'pca_variance_explained.dat'),
           np.column_stack([np.arange(1, len(var_explained)+1),
                            var_explained, cumvar]),
           header='PC  Variance(%)  Cumulative(%)', fmt='%d  %.4f  %.4f')
print("  Saved: pca_projections.dat, pca_variance_explained.dat")

# ============================================================
# Summary
# ============================================================
print("\n" + "=" * 65)
print("  PCA & FEL SUMMARY")
print("=" * 65)
print(f"\n  PC1: {var_explained[0]:.1f}% variance")
print(f"  PC2: {var_explained[1]:.1f}% variance")
print(f"  PC3: {var_explained[2]:.1f}% variance")
print(f"  PC1+PC2: {var_explained[0]+var_explained[1]:.1f}% total")

# Count basins in FEL
# Find local minima in 2D (simple approach)
from scipy.ndimage import minimum_filter, label
G_finite = np.where(np.isfinite(G), G, 999)
local_min = (minimum_filter(G_finite, size=5) == G_finite) & (G_finite < G_max * 0.5)
labeled, n_basins = label(local_min)
print(f"\n  FEL basins detected: {n_basins}")
print(f"  Global minimum: PC1={xcenters[min_idx[0]]:.1f}, PC2={ycenters[min_idx[1]]:.1f}")
print(f"  kT at 300K: {kT:.3f} kJ/mol")

# PC1 range
print(f"\n  PC1 range: {pc1.min():.1f} to {pc1.max():.1f} Å")
print(f"  PC2 range: {pc2.min():.1f} to {pc2.max():.1f} Å")

print(f"\n{'=' * 65}")
print(f"  ✅ All PCA & FEL plots saved to:")
print(f"     {OUT_DIR}")
print(f"{'=' * 65}")

# List PCA/FEL files
print(f"\n  Generated files:")
for f in sorted(os.listdir(OUT_DIR)):
    if 'pca' in f or 'fel' in f:
        fpath = os.path.join(OUT_DIR, f)
        size = os.path.getsize(fpath)
        print(f"    {f:45s}  {size / (1024*1024):.1f} MB")
