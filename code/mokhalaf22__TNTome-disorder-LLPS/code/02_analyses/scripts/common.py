"""Shared paths and loaders for the scripts of this folder.
Run every script from anywhere: paths are resolved from this file's location."""
import re
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]            # the top folder of the archive
PART1 = ROOT / '01_protein_table'
EXTERNAL = ROOT / 'external_data'
PART2 = ROOT / '02_analyses'
RES = PART2 / 'results'
SERVER = PART2 / 'server_inputs'
for d in (RES, SERVER):
    d.mkdir(parents=True, exist_ok=True)

RAW_NOTE = 'It is part of the raw-output archive of the Zenodo record: unpack that archive over this folder (see README.md).'


def need(path, what, how=RAW_NOTE):
    """Stop with a short message, before anything is written, when an input that is not in the repository is missing."""
    if not Path(path).exists():
        raise SystemExit(f'Missing input: {path}\n  {what}. {how}\n  Nothing was written.')

CLASS_ORDER = ['Mostly Ordered', 'Partially Disordered', 'Moderately Disordered', 'Highly Disordered']


def consensus(six):
    """Per-residue consensus disorder score: arithmetic mean of the six predictor scores returned by RIDAO
    (PONDR VL-XT, VSL2B, VL3, IUPred-short, IUPred-long, PONDR-FIT), to four decimals. The MDP column of the server
    output is not used: for part of the proteins it is the sum of five predictors (without VL3) divided by six."""
    return np.round(np.asarray(six, dtype=float).mean(axis=1) + 1e-9, 4)


def classify(ppidr):
    """Four disorder classes used in the manuscript (<10, 10-30, 30-50, >=50 %)."""
    if pd.isna(ppidr):
        return None
    if ppidr < 10:
        return CLASS_ORDER[0]
    if ppidr < 30:
        return CLASS_ORDER[1]
    if ppidr < 50:
        return CLASS_ORDER[2]
    return CLASS_ORDER[3]


def master():
    return pd.read_csv(PART1 / 'tables_results' / 'master_integration_table.tsv', sep='\t', low_memory=False)


def protein_table():
    return pd.read_csv(RES / 'S1_protein_table.tsv', sep='\t', low_memory=False)


def bh(p):
    """Benjamini-Hochberg FDR."""
    from scipy.stats import false_discovery_control
    return false_discovery_control(p, method='bh')


# ---- one cellular location per protein from the curated UniProt subcellular-location text ----
NUC = r'nucleus|chromosome|nucleolus|nucleoplasm'
CYT = r'cytoplasm|cytosol'
SKEL = r'cytoskeleton|cell cortex|stress fiber'
MEM = r'cell membrane|cell junction|cell projection|cell surface|^membrane|apical|basolateral|lateral cell membrane'
MITO = r'mitochondri'
ORG = r'endoplasmic reticulum|golgi|endosome|lysosome|vesicle|melanosome|sarcoplasmic|peroxisome'


def uniprot_primary(txt):
    """Exclusive label from the curated UniProt text: the first-listed location decides,
    except that nucleus plus cytoplasm is kept as its own shuttling class."""
    if not isinstance(txt, str) or not txt.strip():
        return 'No curated location'
    txt = re.sub(r'\[[^\]]*\]:', ' ', txt)
    txt = re.split(r'Note=', txt)[0].lower()
    st = [x.strip() for x in re.split(r'\.\s', txt + ' ') if x.strip()]
    if not st:
        return 'No curated location'
    first = st[0]
    idx = lambda pat: next((i for i, x in enumerate(st) if re.search(pat, x)), 99)
    if re.search(MITO, first):
        return 'Mitochondrion'
    if re.search(MEM, first):
        return 'Cell membrane / junction'
    if re.search(ORG, first):
        return 'ER / Golgi / endo-lysosomal'
    if first.startswith('secreted'):
        return 'Secreted'
    if re.search(SKEL, first) or (re.search(CYT, first) and idx(SKEL) < idx(NUC)):
        return 'Cytoskeleton'
    if idx(NUC) < 99 and idx(CYT) < 99:
        return 'Nucleus and cytoplasm'
    if re.search(NUC, first):
        return 'Nucleus only'
    if re.search(CYT, first):
        return 'Cytoplasm'
    return 'Other'


def clean_location(col):
    """UniProt 'Subcellular location [CC]' column without its prefix and evidence tags."""
    return (col.astype(str).str.replace('SUBCELLULAR LOCATION: ', '', regex=False)
            .str.replace(r'\s*\{[^}]*\}', '', regex=True).replace('nan', np.nan))
