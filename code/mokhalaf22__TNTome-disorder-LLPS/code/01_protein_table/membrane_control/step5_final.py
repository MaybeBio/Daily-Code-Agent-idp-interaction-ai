#!/usr/bin/env python3
"""Membrane reference set, step 5: comparison of the TNTome with the reference set.

Membrane proteins are scored from the RIDAO run of this study
(membrane_control/membrane_control_ridao/MDP-MODE/*.dat), i.e. the SAME predictor
pipeline used for the TNTome. PPIDR = % residues with predictor score >= 0.5.
Four-group thresholds (identical to TNTome): <10 MostlyOrdered, 10-30 Partially,
30-50 Moderately, >=50 Highly.

Predictors reported: VSL2B (paper's named predictor), MDP (the meta-consensus that
gives the classes of the paper, 358/364/194/260), IUPred-L (extra). No standalone / no API.
"""
import pandas as pd, numpy as np
from pathlib import Path
from scipy import stats
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

CLASS_ORDER = ['Mostly Ordered','Partially Disordered','Moderately Disordered','Highly Disordered']
THRESH = 0.5
RCOLS = ['resnum','aa','vlxt','vsl2b','vl3','iupred_s','iupred_l','pondrfit','fiterror','mdp','mdperror','anchor2']

def classify(p):
    if p is None or (isinstance(p,float) and np.isnan(p)): return None
    return ('Highly Disordered' if p>=50 else 'Moderately Disordered' if p>=30
            else 'Partially Disordered' if p>=10 else 'Mostly Ordered')
def dist(series):
    vc = series.value_counts(); return np.array([int(vc.get(c,0)) for c in CLASS_ORDER])

def parse_ridao_dir(folder):
    """Return DataFrame acc, Length, PPIDR_MDP/VSL2B/IUPL from a RIDAO MDP-MODE folder."""
    folder = Path(folder)
    mapping = {}
    with open(folder/'seq.dat') as f:
        for line in f:
            p = line.split()
            if len(p) >= 2: mapping[p[0]] = p[1]
    rows = []
    for fp in folder.glob('*.dat'):
        if fp.name in ('seq.dat','fasta.dat'): continue
        try:
            d = pd.read_csv(fp, sep=r'\s+', comment='#', header=None, names=RCOLS)
        except Exception:
            continue
        if d.empty: continue
        L = len(d)
        # consensus = mean of the six predictors, to four decimals (the server's MDP column is not used; see 03_parse_ridao.py)
        d['mdp'] = np.round(d[['vlxt','vsl2b','vl3','iupred_s','iupred_l','pondrfit']].values.mean(axis=1) + 1e-9, 4)
        rows.append({'acc': mapping.get(fp.stem, fp.stem), 'Length': L,
                     'PPIDR_MDP':   (d['mdp']     >= THRESH).sum()/L*100,
                     'PPIDR_VSL2B': (d['vsl2b']   >= THRESH).sum()/L*100,
                     'PPIDR_IUPL':  (d['iupred_l']>= THRESH).sum()/L*100})
    return pd.DataFrame(rows)

# =========================================================== load membrane RIDAO
_p = Path('membrane_control/membrane_control_ridao/MDP-MODE/seq.dat')
if not _p.exists():
    raise SystemExit(f'Missing input: {_p} (run this script from inside 01_protein_table/)\n'
                     '  The per-residue RIDAO output of the membrane reference set is part of the raw-output archive of the '
                     'Zenodo record: unpack that archive over this folder (see README.md).\n  Nothing was written.')
print("="*78); print("MEMBRANE DISORDER CONTROL — predictor source: user's membrane RIDAO run"); print("="*78)
mem = parse_ridao_dir('membrane_control/membrane_control_ridao/MDP-MODE')
ids = pd.read_csv('membrane_control/membrane_ids.tsv', sep='\t')
mem = mem.merge(ids[['acc','Gene','in_cleaned']], on='acc', how='left')
# 1 TrEMBL acc (A0A087WWS6) present in RIDAO but not the gene table -> keep as full+cleaned member
unmatched = mem['Gene'].isna()
mem.loc[unmatched,'in_cleaned'] = True
mem.loc[unmatched,'Gene'] = mem.loc[unmatched,'acc']
for k in ['MDP','VSL2B','IUPL']:
    mem[f'Class_{k}'] = mem[f'PPIDR_{k}'].apply(classify)

n_target = len(ids)
print(f"\nMembrane accessions in atlas set : {n_target}")
print(f"Membrane proteins RIDAO-scored   : {len(mem)}  (dropped {n_target-len(mem)}: RIDAO-unscored/unmapped)")
print(f"  unmatched-to-gene-table acc kept: {unmatched.sum()} ({mem.loc[unmatched,'acc'].tolist()})")

full    = mem
cleaned = mem[mem['in_cleaned']==True]
print(f"Membrane FULL N={len(full)} | CLEANED N={len(cleaned)} "
      f"(dropped {len(full)-len(cleaned)} olfactory/antibody)")

# =========================================================== TNTome baselines (RIDAO)
tnt = pd.read_csv('membrane_control/tntome_ppidr_by_predictor.tsv', sep='\t')
tnt_dist = {k: dist(tnt[f'Class_{k}']) for k in ['MDP','VSL2B','IUPL']}
N_tnt = len(tnt)
assert list(tnt_dist['MDP']) == [358,364,194,260], f"consensus anchor broken: {tnt_dist['MDP']}"
print(f"\nTNTome baselines (N={N_tnt}) — consensus anchor 358/364/194/260 CONFIRMED")

# whole human proteome, PONDR VSL2 (20,317 proteins; Mohammed & Uversky, Biology 2022, 11, 1704) — reference numbers
PROT_VSL2 = np.array([5.5,33.7,21.0,39.8]); N_PROT = 20317

# =========================================================== distributions
mem_dist = {'full':{}, 'cleaned':{}}
for setn, sub in [('full',full),('cleaned',cleaned)]:
    for k in ['MDP','VSL2B','IUPL']:
        mem_dist[setn][k] = dist(sub[f'Class_{k}'])

def pct(c):
    c=np.asarray(c,float); s=c.sum(); return c/s*100 if s else c

# =========================================================== chi-square
def chisq(mem_counts, tnt_counts, label):
    tbl = np.array([mem_counts, tnt_counts])
    chi2,p,dof,_ = stats.chi2_contingency(tbl)
    mp, tp = pct(mem_counts), pct(tnt_counts)
    direction = ("TNTome MORE disordered than membrane" if tp[3] > mp[3]
                 else "TNTome LESS disordered than membrane")
    print(f"  {label:34s} chi2={chi2:8.1f}  df={dof}  p={p:.3e}")
    print(f"       highly-dis: TNTome {tp[3]:.1f}% vs membrane {mp[3]:.1f}% | "
          f"mostly-ordered: TNTome {tp[0]:.1f}% vs membrane {mp[0]:.1f}%  -> {direction}")
    return dict(label=label, chi2=chi2, df=dof, p=p, direction=direction)

print("\n"+"="*78); print("CHI-SQUARE — membrane vs TNTome (four-group counts, same predictor)"); print("="*78)
stat_rows=[]
for k in ['VSL2B','MDP']:
    for setn in ['full','cleaned']:
        stat_rows.append(chisq(mem_dist[setn][k], tnt_dist[k], f"{k}  membrane-{setn} vs TNTome"))

# =========================================================== optional IUPred2A-API cross-check
print("\n"+"="*78); print("CROSS-CHECK — RIDAO IUPred-L vs authoritative IUPred2A REST-API"); print("="*78)
def corr_report(api_path, ridao_df, acc_col, label):
    p = Path(api_path)
    if not p.exists():
        print(f"  [{label}] IUPred2A-API output not ready yet ({api_path}) — skipped."); return
    api = pd.read_csv(p, sep='\t').dropna(subset=['PPIDR_IUPL_api'])
    m = ridao_df.merge(api, left_on=acc_col, right_on='acc', how='inner')
    if len(m)==0: print(f"  [{label}] no overlap"); return
    r = stats.pearsonr(m['PPIDR_IUPL'], m['PPIDR_IUPL_api'])[0]
    d = (m['PPIDR_IUPL']-m['PPIDR_IUPL_api']).abs().mean()
    ag = (m['PPIDR_IUPL'].apply(classify)==m['PPIDR_IUPL_api'].apply(classify)).mean()*100
    print(f"  [{label}] n={len(m)}  Pearson r={r:.4f}  mean|dPPIDR|={d:.2f}pp  4-class agreement={ag:.1f}%")
corr_report('membrane_control/tntome_iupred_api.tsv',
            tnt.rename(columns={'UniProt_ID':'acc'})[['acc','PPIDR_IUPL']], 'acc', 'TNTome')
corr_report('membrane_control/membrane_iupred.tsv',
            mem[['acc','PPIDR_IUPL']], 'acc', 'Membrane')

# =========================================================== comparison table
def cell(counts, N=None):
    counts=np.asarray(counts); N=counts.sum() if N is None else N
    return [f"{int(c)} ({c/N*100:.1f}%)" for c in counts]
def pcell(pcts):  # percent-only (proteome ref)
    return [f"— ({p:.1f}%)" for p in pcts]

comp = pd.DataFrame({'Disorder_class': CLASS_ORDER})
# MDP block (identical to paper)
comp['TNTome_MDP (published)']      = cell(tnt_dist['MDP'])
comp['Membrane_full_MDP']          = cell(mem_dist['full']['MDP'])
comp['Membrane_cleaned_MDP']       = cell(mem_dist['cleaned']['MDP'])
# VSL2 block (three-way control)
comp['TNTome_VSL2B']               = cell(tnt_dist['VSL2B'])
comp['WholeProteome_VSL2 (Mohammed & Uversky 2022)'] = pcell(PROT_VSL2)
comp['Membrane_full_VSL2B']        = cell(mem_dist['full']['VSL2B'])
comp['Membrane_cleaned_VSL2B']     = cell(mem_dist['cleaned']['VSL2B'])
# IUPred-L block (completeness)
comp['TNTome_IUPredL']             = cell(tnt_dist['IUPL'])
comp['Membrane_full_IUPredL']      = cell(mem_dist['full']['IUPL'])
comp['Membrane_cleaned_IUPredL']   = cell(mem_dist['cleaned']['IUPL'])
# N row
ncounts = {'TNTome_MDP (published)':N_tnt,'Membrane_full_MDP':len(full),'Membrane_cleaned_MDP':len(cleaned),
           'TNTome_VSL2B':N_tnt,'WholeProteome_VSL2 (Mohammed & Uversky 2022)':N_PROT,
           'Membrane_full_VSL2B':len(full),'Membrane_cleaned_VSL2B':len(cleaned),
           'TNTome_IUPredL':N_tnt,'Membrane_full_IUPredL':len(full),'Membrane_cleaned_IUPredL':len(cleaned)}
comp = pd.concat([comp, pd.DataFrame([{'Disorder_class':'N', **ncounts}])], ignore_index=True)
comp.to_csv('membrane_control_comparison.tsv', sep='\t', index=False)
try: comp.to_excel('membrane_control_comparison.xlsx', index=False)
except Exception as e: print("  (xlsx skipped:", e, ")")

# stats sheet appended context
stat_df = pd.DataFrame(stat_rows)
stat_df.to_csv('membrane_control_chisquare.tsv', sep='\t', index=False)

print("\n"+"="*78); print("COMPARISON TABLE  (membrane_control_comparison.tsv / .xlsx)"); print("="*78)
with pd.option_context('display.max_columns',None,'display.width',240):
    print(comp.to_string(index=False))

# =========================================================== per-protein output
perprot = full[['acc','Gene','Length','PPIDR_VSL2B','PPIDR_MDP','PPIDR_IUPL',
                'Class_VSL2B','Class_MDP','Class_IUPL','in_cleaned']].rename(columns={'acc':'UniProt'})
perprot = perprot.sort_values('PPIDR_VSL2B', ascending=False)
perprot.to_csv('membrane_disorder_classified.tsv', sep='\t', index=False)
print(f"\nwrote membrane_disorder_classified.tsv ({len(perprot)} proteins)")

# =========================================================== figure (2 panels)
C_TNT='#3465A4'; C_PROT='#9E9E9E'; C_MEM='#CC2A2A'
fig, axes = plt.subplots(1, 2, figsize=(15,5.6))
x = np.arange(4)

# Panel A: VSL2 three-way
w=0.26
A=[('TNTome (VSL2)', pct(tnt_dist['VSL2B']), C_TNT),
   ('Whole proteome (VSL2, Mohammed & Uversky 2022)', PROT_VSL2, C_PROT),
   ('Membrane, cleaned (VSL2)', pct(mem_dist['cleaned']['VSL2B']), C_MEM)]
for i,(lab,vals,col) in enumerate(A):
    axes[0].bar(x+(i-1)*w, vals, w, label=lab, color=col, edgecolor='white')
    for xi,v in zip(x+(i-1)*w, vals): axes[0].text(xi, v+0.6, f"{v:.0f}", ha='center', fontsize=7)
axes[0].set_title('A  Same-predictor control (PONDR VSL2)', fontsize=11, loc='left')
axes[0].set_ylabel('Proportion of proteins (%)'); axes[0].legend(fontsize=8)

# Panel B: MDP identical-to-paper (no proteome-MDP available)
w=0.36
B=[('TNTome (MDP, published)', pct(tnt_dist['MDP']), C_TNT),
   ('Membrane, cleaned (MDP)', pct(mem_dist['cleaned']['MDP']), C_MEM)]
for i,(lab,vals,col) in enumerate(B):
    axes[1].bar(x+(i-0.5)*w, vals, w, label=lab, color=col, edgecolor='white')
    for xi,v in zip(x+(i-0.5)*w, vals): axes[1].text(xi, v+0.6, f"{v:.0f}", ha='center', fontsize=7)
axes[1].set_title("B  Paper's actual metric (MDP consensus)", fontsize=11, loc='left')
axes[1].set_ylabel('Proportion of proteins (%)'); axes[1].legend(fontsize=8)

for ax in axes:
    ax.set_xticks(x); ax.set_xticklabels(CLASS_ORDER, rotation=15, ha='right')
    ax.spines[['top','right']].set_visible(False)
fig.suptitle('Intrinsic-disorder distribution: TNTome vs whole proteome vs membrane-protein control',
             fontsize=13, y=1.02)
fig.text(0.01,-0.02,'Membrane proteins scored with RIDAO (same pipeline as TNTome). '
         'Whole-proteome VSL2 = Mohammed & Uversky 2022 (N=20,317). PPIDR>=0.5; four-group thresholds '
         '<10/10-30/30-50/>=50%.', fontsize=7, color='#555')
plt.tight_layout()
fig.savefig('figures/membrane_disorder_control.png', dpi=300, bbox_inches='tight')
print("wrote figures/membrane_disorder_control.png")
print("\nDONE.")
