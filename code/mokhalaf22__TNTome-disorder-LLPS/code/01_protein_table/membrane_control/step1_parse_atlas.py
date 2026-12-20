#!/usr/bin/env python3
"""Membrane reference set, step 1: parse atlas.tsv -> full & cleaned membrane UniProt sets."""
import pandas as pd, re, json, sys, urllib.parse, urllib.request, time

df = pd.read_csv('atlas/atlas.tsv', sep='\t', dtype=str, keep_default_na=False)
print(f"raw atlas rows: {len(df)}")
g   = df['Gene'].str.strip()
uni = df['Uniprot'].str.strip()
ens = df['Ensembl'].str.strip()
desc= df['Gene description'].fillna('').str.lower()
mf  = df['Molecular function'].fillna('').str.lower()
pc  = df['Protein class'].fillna('').str.lower()

# --- primary accession per row (first of multi) ---
def primary(acc):
    acc = acc.strip()
    if not acc: return ''
    return re.split(r'[ ,;]+', acc)[0]
df['acc'] = uni.apply(primary)
n_missing = (df['acc']=='').sum()
n_multi   = uni.str.contains('[ ,;]').sum()
print(f"rows with UniProt: {(df['acc']!='').sum()} | multi-accession rows: {n_multi} | missing UniProt: {n_missing}")

# --- map missing via UniProt gene-symbol search (human, reviewed) ---
missing_rows = df[df['acc']==''].copy()
print(f"\nAttempting to map {len(missing_rows)} rows lacking UniProt (gene -> reviewed human accession)...")
def map_gene(sym):
    if not sym: return ''
    q = f'(gene_exact:{sym}) AND (organism_id:9606) AND (reviewed:true)'
    url = 'https://rest.uniprot.org/uniprotkb/search?query=' + urllib.parse.quote(q) + '&fields=accession&format=tsv&size=1'
    try:
        with urllib.request.urlopen(url, timeout=30) as r:
            lines = r.read().decode().splitlines()
        return lines[1].strip() if len(lines)>1 else ''
    except Exception as e:
        return ''
mapped = {}
for i,row in missing_rows.iterrows():
    a = map_gene(row['Gene'].strip())
    mapped[i] = a
    print(f"  {row['Gene'].strip():15s} Ensembl={row['Ensembl'].strip():18s} -> {a or 'UNMAPPED'}")
    time.sleep(0.1)
for i,a in mapped.items():
    df.at[i,'acc'] = a
n_still = (df['acc']=='').sum()
print(f"mapped {sum(1 for a in mapped.values() if a)}/{len(missing_rows)}; still unmapped (dropped): {n_still}")

# --- dedup on accession ---
full = df[df['acc']!=''].drop_duplicates(subset='acc').copy()
print(f"\n=== FULL membrane set (unique accessions): N = {len(full)} ===")

# --- cleaned filters ---
gg = full['Gene'].str.strip()
dd = full['Gene description'].fillna('').str.lower()
mff= full['Molecular function'].fillna('').str.lower()
pcc= full['Protein class'].fillna('').str.lower()
# Olfactory receptors (7TM, ordered): OR-family genes or 'olfactory' keyword.
olf = gg.str.match(r'^OR\d') | dd.str.contains('olfact') | mff.str.contains('olfact') | pcc.str.contains('olfact')
# Antibody / TCR VARIABLE-REGION FRAGMENTS & chains ONLY. Precise gene patterns so we do NOT drop
# legitimate Ig-superfamily membrane RECEPTORS (IGSF*, ILDR*, KIR*, LILR*, TMIGD*) or non-TCR genes
# (TRADD, TRAT1, TRAF*). NOT using the 'immunoglobulin' description keyword (too broad).
AB  = r'^IGH[VDJ]|^IGK[VJ]|^IGL[VJ]|^IGHG|^IGHA|^IGHE|^IGHM(\d|$)|^IGHD(\d|$)|^IGKC|^IGLC|^IGLL'
TCR = r'^TR[ABGD][VDJ]\d|^TR[ABGD]C$'
ig  = gg.str.contains(AB, regex=True) | gg.str.contains(TCR, regex=True)
drop = olf | ig
full['drop_olf'] = olf; full['drop_ig'] = ig
cleaned = full[~drop].copy()
print(f"\nDropped for cleaned set: olfactory={olf.sum()}, Ig/TCR={ig.sum()}, total unique dropped={drop.sum()}")
print("  olfactory genes:", sorted(gg[olf].tolist()))
print("  Ig/TCR genes:", sorted(gg[ig].tolist()))
print(f"=== CLEANED membrane set: N = {len(cleaned)} ===")

full['in_cleaned'] = ~drop
full[['acc','Gene','Ensembl','Gene description','in_cleaned','drop_olf','drop_ig']].to_csv(
    'membrane_control/membrane_ids.tsv', sep='\t', index=False)
print("\nwrote membrane_control/membrane_ids.tsv")
