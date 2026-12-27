#!/usr/bin/env python3
"""
18_analyze_afflecto.py — Conformational-ensemble analysis of AFflecto results
==========================================================================
AFflecto (https://moma.laas.fr/) was run on the most
ORDERED TNTome proteins (PPIDR < 0.5%; tnt_disorder_extremes.csv) to generate conformational ensembles around their
AlphaFold models. AlphaFold gives a single static "ordered" structure; AFflecto
reveals the residual flexibility (breathing motions / flexible regions).

This script quantifies each ensemble from the downloaded conformer PDBs:
  1. Radius of gyration (Rg, Cα) per conformer  -> global compactness spread
  2. Per-residue Cα RMSF (after Kabsch superposition) -> WHICH regions flex
  3. Cα RMSD of each conformer to the ensemble mean -> overall heterogeneity

Inputs : AFflecto/<UniProt>_AFflecto_results/<UniProt>PDBs/*.pdb   (one folder per protein of the list)
Outputs: outputs/afflecto_rg.json          (full per-protein metrics)
         outputs/afflecto_summary.tsv       (one row per protein)
         figures/afflecto_ensembles.png      (Figure 10 of the paper)
Note   : UBL5 (Q9BZL1) and ANXA3 (P12429) returned NO ensemble: AFflecto found no flexible region. They are reported as such.
         Folders of proteins that are not in the list are not read.
"""
import glob, os, json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

AF   = 'AFflecto'
if not glob.glob(f'{AF}/*_AFflecto_results/*PDBs/*.pdb'):
    raise SystemExit(f'Missing input: {AF}/<UniProt>_AFflecto_results/<UniProt>PDBs/*.pdb (run this script from inside 01_protein_table/)\n'
                     '  The AFflecto ensembles are part of the raw-output archive of the Zenodo record: unpack that archive '
                     'over this folder (see README.md).\n  Nothing was written.')
OUTD = 'outputs'; os.makedirs(OUTD, exist_ok=True)
FIGD = 'figures'; os.makedirs(FIGD, exist_ok=True)
C_BLUE = '#3465A4'
FLEX_THRESH = 1.0     # Cα RMSF (Å) above which a residue is called "flexible"

RIGID = {'Q9BZL1': 'UBL5', 'P12429': 'ANXA3'}  # AFflecto classified the whole chain as rigid and returned no ensemble
_ext = pd.read_csv('tnt_disorder_extremes.csv')
LISTED = _ext[_ext['Category'] == 'Most_Ordered']['Protein_ID'].tolist()   # the most ordered proteins (PPIDR < 0.5%)

# gene names from the master table (fallback to UniProt)
try:
    m = pd.read_csv('tables_results/master_integration_table.tsv', sep='\t')
    GENE = dict(zip(m['UniProt_ID'], m['Gene_Name_Primary']))
except Exception:
    GENE = {}

def ca_coords(pdb):
    xs = []
    for l in open(pdb):
        if l.startswith('ATOM') and l[12:16].strip() == 'CA':
            xs.append((float(l[30:38]), float(l[38:46]), float(l[46:54])))
    return np.asarray(xs, float)

def rg(coords):
    c = coords - coords.mean(0)
    return float(np.sqrt((c**2).sum(1).mean()))

def kabsch(P, Q):
    """rotate centered P onto centered Q."""
    H = P.T @ Q
    V, S, Wt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(V @ Wt))
    R = V @ np.diag([1, 1, d]) @ Wt
    return P @ R

results = {}
for d in sorted(glob.glob(f'{AF}/*_AFflecto_results')):
    uid = os.path.basename(d).split('_')[0]
    if uid not in LISTED:
        continue
    pdbs = sorted(glob.glob(f'{d}/{uid}PDBs/*.pdb'))
    if not pdbs:
        continue
    confs = [ca_coords(p) for p in pdbs]
    n0 = confs[0].shape[0]
    confs = [c for c in confs if c.shape[0] == n0]          # keep consistent-length conformers
    X = np.stack(confs)                                     # (n_conf, n_res, 3)
    rgs = np.array([rg(c) for c in X])

    # superpose all to conformer 0, then to the mean (one refinement)
    ref = X[0] - X[0].mean(0)
    aligned = np.stack([kabsch(c - c.mean(0), ref) for c in X])
    mean_struct = aligned.mean(0)
    aligned = np.stack([kabsch(c - c.mean(0), mean_struct) for c in X])
    mean_struct = aligned.mean(0)
    rmsf = np.sqrt(((aligned - mean_struct)**2).sum(2).mean(0))          # per-residue (n_res,)
    rmsd_to_mean = np.sqrt(((aligned - mean_struct)**2).sum(2).mean(1))  # per-conformer

    results[uid] = {
        'gene': GENE.get(uid, uid), 'n_conf': int(X.shape[0]), 'n_res': int(n0),
        'rg': rgs.round(3).tolist(),
        'rg_mean': float(rgs.mean()), 'rg_min': float(rgs.min()), 'rg_max': float(rgs.max()),
        'rg_std': float(rgs.std()), 'rg_cv_pct': float(rgs.std()/rgs.mean()*100),
        'rmsf': rmsf.round(3).tolist(),
        'rmsf_mean': float(rmsf.mean()), 'rmsf_max': float(rmsf.max()),
        'frac_flexible': float((rmsf > FLEX_THRESH).mean()),
        'rmsd_to_mean_mean': float(rmsd_to_mean.mean()),
    }
    print(f"  {results[uid]['gene']:9s} ({uid}) n={X.shape[0]:3d} res={n0:4d} "
          f"Rg {rgs.mean():5.1f}±{rgs.std():.2f} Å  RMSFmax {rmsf.max():4.1f} Å  "
          f"flex {(rmsf>FLEX_THRESH).mean()*100:4.1f}%")

missing = [u for u in LISTED if u not in results and u not in RIGID]
if missing:
    print('  NO AFflecto RESULT YET for: ' + ', '.join(f'{GENE.get(u, u)} ({u})' for u in missing))
# add the rigid (no-ensemble) proteins for completeness
for uid, g in RIGID.items():
    results[uid] = {'gene': g, 'n_conf': 0, 'n_res': None, 'note': 'no ensemble (AFflecto found no flexible region)'}

# ---- save metrics ----
with open(f'{OUTD}/afflecto_rg.json', 'w') as f:
    json.dump(results, f, indent=2)
rows = [{'UniProt_ID': u, 'Gene': r['gene'], 'n_conformers': r['n_conf'], 'n_residues': r.get('n_res'),
         'Rg_mean_A': round(r.get('rg_mean', float('nan')), 2) if r['n_conf'] else None,
         'Rg_min_A': round(r.get('rg_min', float('nan')), 2) if r['n_conf'] else None,
         'Rg_max_A': round(r.get('rg_max', float('nan')), 2) if r['n_conf'] else None,
         'Rg_CV_pct': round(r.get('rg_cv_pct', float('nan')), 2) if r['n_conf'] else None,
         'RMSF_mean_A': round(r.get('rmsf_mean', float('nan')), 2) if r['n_conf'] else None,
         'RMSF_max_A': round(r.get('rmsf_max', float('nan')), 2) if r['n_conf'] else None,
         'frac_flexible_RMSF_gt_1A': round(r.get('frac_flexible', float('nan')), 3) if r['n_conf'] else None,
         'note': r.get('note', '')} for u, r in results.items()]
pd.DataFrame(rows).to_csv(f'{OUTD}/afflecto_summary.tsv', sep='\t', index=False)
print(f"\n  wrote {OUTD}/afflecto_rg.json and {OUTD}/afflecto_summary.tsv")

# ======================= FIGURE 12 =======================
ens = {u: r for u, r in results.items() if r['n_conf'] > 0}
order = sorted(ens, key=lambda u: ens[u]['rg_std'])          # least→most spread (bottom→top)
labels = [ens[u]['gene'] for u in order]
rg_data = [ens[u]['rg'] for u in order]
rmsf_max = [ens[u]['rmsf_max'] for u in order]

fig, (axA, axB) = plt.subplots(1, 2, figsize=(13, 7), gridspec_kw={'width_ratios': [1.25, 1.0]})
fig.subplots_adjust(left=0.10, wspace=0.32, right=0.98)

# Panel A: Rg ensemble spread (box + conformer points)
ypos = np.arange(len(order))
bp = axA.boxplot(rg_data, vert=False, positions=ypos, widths=0.6, patch_artist=True,
                 showfliers=False, medianprops=dict(color='white', lw=1.4))
for box in bp['boxes']:
    box.set(facecolor=C_BLUE, edgecolor='#20406e', alpha=0.9)
for w in bp['whiskers'] + bp['caps']:
    w.set(color='#20406e')
rng = np.random.default_rng(0)
for yi, vals in zip(ypos, rg_data):
    axA.scatter(vals, yi + (rng.random(len(vals)) - 0.5) * 0.35, s=6, color='#1b2f52',
                alpha=0.25, edgecolors='none', zorder=3)
axA.set_yticks(ypos); axA.set_yticklabels(labels, fontsize=9)
axA.set_xlabel('Radius of gyration, Cα (Å)')
axA.set_title('A', fontweight='bold', loc='left', fontsize=14)
axA.grid(True, axis='x', color='#EEEEEE', lw=0.7); axA.set_axisbelow(True)

# Panel B: amplitude of the most flexible region (max Cα RMSF)
axB.barh(ypos, rmsf_max, color=C_BLUE, edgecolor='white', height=0.6)
for yi, v in zip(ypos, rmsf_max):
    axB.text(v + 0.1, yi, f'{v:.1f}', va='center', fontsize=8, color='#222')
axB.set_yticks(ypos); axB.set_yticklabels(labels, fontsize=9)
axB.set_xlabel('Max per-residue Cα RMSF (Å)')
axB.set_title('B', fontweight='bold', loc='left', fontsize=14)
axB.grid(True, axis='x', color='#EEEEEE', lw=0.7); axB.set_axisbelow(True)
axB.set_xlim(0, max(rmsf_max) * 1.18)

# note the rigid proteins
rigid_txt = 'No ensemble (rigid): ' + ', '.join(RIGID.values())
fig.text(0.99, 0.01, rigid_txt, ha='right', va='bottom', fontsize=8, style='italic', color='#555')

fig.savefig(f'{FIGD}/afflecto_ensembles.png', dpi=300, bbox_inches='tight')
plt.close(fig)
print(f"  saved {FIGD}/afflecto_ensembles.png")
