##########
# Script for calculating Delta LLPS mutation score.
#
# Usage: 
# cd LLPS_Predict
# python -m src.scripts.predict_delta_llps [--config c] [--data_path d] 
#   [--score_path s] [--dropout p]
#
# Use default parameters if config and command line arguments are not provided.
# Use config parameters if config is provided.
# Override config parameters with command line arguments.
##########


# torch
import torch
from src.models.model_ensemble import EnsembleClassifier
# moving window helper function
from src.utils.window import compute_llps, compute_llps_window, compute_llps_mean
from tqdm import tqdm
# config parameters
import yaml
import argparse
# results
import pandas as pd


# default parameters
DEFAULTS = {
    'ref_column1': 'RefSequence',
    'ref_column2': 'RefSaProtSeq',
    'alt_column1': 'AltSequence',
    'alt_column2': 'AltSaProtSeq',
    'position_column': 'Position',
    'sqn_embed_model1': 'esm2_650m',
    'sqn_embed_model2': 'saprot_650m',
    'sqn_embed_load_local': True,
    'sqn_embed_dim': 1280,
    'n_layer': 1,
    'n_head': 4,
    'feedforward_dim': 1280,
    'dropout': 0.6,
    'mode': 'protein_level',
    'checkpoint_path': 'checkpoints/trained_models/ensemble_baseline_h4_l1.pth'
}

# command line parameters
parser = argparse.ArgumentParser()
parser.add_argument('--config', type=str)
parser.add_argument('--data_path', type=str)
parser.add_argument('--score_path', type=str)
parser.add_argument('--dropout', type=float)
args = parser.parse_args()

config = dict(DEFAULTS)
# override with config parameters if provided
if args.config is not None:
    with open(args.config, 'r') as f:
        loaded = yaml.safe_load(f) or {}
    config.update(loaded)
# override with command line arguments if provided
args_dict = {
    k: v for k, v in vars(args).items()
    if v is not None and k != "config"
}
config.update(args_dict)

# datasets
TEST_DATA_PATH = config['data_path']
SCORE_PATH = config['score_path']
REF_COLUMN1 = config['ref_column1']
REF_COLUMN2 = config['ref_column2']
ALT_COLUMN1 = config['alt_column1']
ALT_COLUMN2 = config['alt_column2']
POSITION_COLUMN = config['position_column']

# model
SQN_EMBED_MODEL1 = config['sqn_embed_model1']
SQN_EMBED_MODEL2 = config['sqn_embed_model2']
SQN_EMBED_LOAD_LOCAL = config['sqn_embed_load_local']
SQN_EMBED_DIM = config['sqn_embed_dim']
N_LAYER = config['n_layer']
N_HEAD = config['n_head']
FEEDFORWARD_DIM = config['feedforward_dim']
CHECKPOINT_PATH = config['checkpoint_path']

# configuration
DEVICE = torch.device("cuda" if torch.cuda.is_available() else "cpu")
DROPOUT = config['dropout']
MODE = config['mode']
CALIBRATE_SCALE = 96.0


# input
df = pd.read_csv(TEST_DATA_PATH)

# model
classifier = EnsembleClassifier(
    embed_model1=SQN_EMBED_MODEL1,
    embed_model2=SQN_EMBED_MODEL2,
    embedding_dim=SQN_EMBED_DIM,
    num_layers=N_LAYER,
    num_heads=N_HEAD,
    dim_feedforward=FEEDFORWARD_DIM,
    dropout=DROPOUT,
    local_files_only=SQN_EMBED_LOAD_LOCAL
)
classifier = classifier.to(DEVICE)

# checkpoint path
checkpoint = torch.load(CHECKPOINT_PATH, weights_only=False)
classifier.load_state_dict(checkpoint['model'], strict=False)

# compute LLPS scores for ClinVar wild types vs. disease-related mutations
for i in tqdm(range(len(df))):
    ref_seq = df.loc[i, REF_COLUMN1]
    ref_saprot_seq = df.loc[i, REF_COLUMN2]
    alt_seq = df.loc[i, ALT_COLUMN1]
    alt_saprot_seq = df.loc[i, ALT_COLUMN2]
    pos_aa = [i for i, (ref, alt) in enumerate(zip(ref_seq, alt_seq)) if ref != alt]
    if MODE == "protein_level":
        ref_prob = compute_llps(classifier, ref_seq, ref_saprot_seq) * CALIBRATE_SCALE
        alt_prob = compute_llps(classifier, alt_seq, alt_saprot_seq) * CALIBRATE_SCALE
    elif MODE == "region_level_fast":
        ref_prob = compute_llps_window(classifier, ref_seq, ref_saprot_seq, pos_aa)
        alt_prob = compute_llps_window(classifier, alt_seq, alt_saprot_seq, pos_aa)
    else: # MODE == "region_level"
        scale = len(ref_seq)
        ref_prob = compute_llps_mean(classifier, ref_seq, ref_saprot_seq) * scale
        alt_prob = compute_llps_mean(classifier, alt_seq, alt_saprot_seq) * scale
    # mutation score = LLPS(mutation) - LLPS(wild type)
    score = alt_prob - ref_prob
    df.loc[i, 'MutationScore'] = score
    df.loc[i, 'RefScore'] = ref_prob
    df.loc[i, 'AltScore'] = alt_prob

df2 = df[['MutationScore', 'RefScore', 'AltScore']]
df2.to_csv(SCORE_PATH, index=False)
