##########
# Script for predicting protein-level LLPS propensity scores.
#
# Usage: 
# cd LLPS_Predict
# python -m src.scripts.predict_llps_score [--config c] 
#   --model_name m {ensemble,ensemble_driver,ensemble_partner}
#   [--data_path d] [--score_path s] [--batch_size n] [--dropout p]
#
# Use default parameters if config and command line arguments are not provided.
# Use config parameters if config is provided.
# Override config parameters with command line arguments.
##########


# torch
import torch
from torch.utils.data import DataLoader
from src.loaders.dataset_pair_inference import LLPSDatasetPair
from src.models.model_ensemble import EnsembleClassifier
# config parameters
import yaml
import argparse
# predict loop
from tqdm import tqdm
from torch.nn.functional import sigmoid
# results
import pandas as pd


# default parameters
DEFAULTS_DICT = {
    'ensemble': {
        'sqn_column1': 'Sequence',
        'sqn_column2': 'SaProtSeq',
        'sqn_embed_model1': 'esm2_650m', 
        'sqn_embed_model2': 'saprot_650m', 
        'sqn_embed_load_local': False,
        'sqn_embed_dim': 1280, 
        'n_layer': 1,
        'n_head': 4,
        'feedforward_dim': 1280,
        'dropout': 0.6,
        'checkpoint_path': 'checkpoints/trained_models/ensemble_baseline_h4_l1.pth',
        'batch_size': 16
    },
    'ensemble_driver': {
        'sqn_column1': 'Sequence',
        'sqn_column2': 'SaProtSeq',
        'sqn_embed_model1': 'esm2_650m', 
        'sqn_embed_model2': 'saprot_650m', 
        'sqn_embed_load_local': False,
        'sqn_embed_dim': 1280, 
        'n_layer': 1,
        'n_head': 4,
        'feedforward_dim': 1280,
        'dropout': 0.6,
        'checkpoint_path': 'checkpoints/trained_models/ensemble_driver_baseline_h4_l1.pth',
        'batch_size': 16
    },
    'ensemble_partner': {
        'sqn_column1': 'Sequence',
        'sqn_column2': 'SaProtSeq',
        'sqn_embed_model1': 'esm2_650m', 
        'sqn_embed_model2': 'saprot_650m',
        'sqn_embed_load_local': False, 
        'sqn_embed_dim': 1280, 
        'n_layer': 1,
        'n_head': 4,
        'feedforward_dim': 1280,
        'dropout': 0.6,
        'checkpoint_path': 'checkpoints/trained_models/ensemble_partner_baseline_h4_l1.pth',
        'batch_size': 16
    }
}

# command line parameters
parser = argparse.ArgumentParser()
parser.add_argument('--config', type=str)
parser.add_argument(
    '--model_name', 
    type=str, 
    choices=["ensemble", "ensemble_driver", "ensemble_partner"], 
    required=True
)
parser.add_argument('--data_path', type=str)
parser.add_argument('--score_path', type=str)
parser.add_argument('--batch_size', type=int)
parser.add_argument('--dropout', type=float)
args = parser.parse_args()

config = dict(DEFAULTS_DICT[args.model_name])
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
SQN_COLUMN1 = config['sqn_column1']
SQN_COLUMN2 = config['sqn_column2']
SCORE_PATH = config['score_path']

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
BATCH_SIZE = config['batch_size']
DROPOUT = config['dropout']

print('Data path:', TEST_DATA_PATH)

# Dataloader
dataset = LLPSDatasetPair(
    TEST_DATA_PATH, SQN_COLUMN1, SQN_COLUMN2
)
dataloader = DataLoader(
    dataset, batch_size=BATCH_SIZE, shuffle=False
)

# Testing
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

# get predictions
classifier.eval()
output = []
with torch.no_grad():
    for batch in tqdm(dataloader):
        for i in range(len(batch)):
            if not isinstance(batch[i][0], str):
                batch[i] = batch[i].to(DEVICE).float()
        logits = classifier(*batch)
        prob = sigmoid(logits)
        output.append(prob.detach())
output = torch.cat(output, dim=0)
output = output.detach().cpu().numpy()
sequences1 = dataset.sequences1
sequences2 = dataset.sequences2
df_pred = pd.DataFrame({
    SQN_COLUMN1: sequences1, SQN_COLUMN2: sequences2, 'Prediction': output
})
df_pred.to_csv(SCORE_PATH, index=False)
