##########
# Script for generating SaProt model input from protein sequences.
# SaProt pairs residues and 3Di tokens, e.g., EvVyQdYaKv.
#
# Usage: 
# cd LLPS_Predict
# python -m src.scripts.get_saprotseq [--config c] [--data_path d]
#   [--output_path o] [--input_column i] [--output_column u]
#
# Use default parameters if config and command line arguments are not provided.
# Use config parameters if config is provided.
# Override config parameters with command line arguments.
##########


# helper functions
from src.utils.saprotseq import get_saprotseq
from tqdm import tqdm
# config parameters
import yaml
import argparse
# results
import pandas as pd


# default parameters
DEFAULTS = {
    'input_column': 'Sequence',
    'output_column': 'SaProtSeq'
}

# command line parameters
parser = argparse.ArgumentParser()
parser.add_argument('--config', type=str)
parser.add_argument('--data_path', type=str)
parser.add_argument('--output_path', type=str)
parser.add_argument('--input_column', type=str)
parser.add_argument('--output_column', type=str)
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
DATA_PATH = config['data_path']
OUTPUT_PATH = config['output_path']
INPUT_COLUMN = config['input_column']
OUTPUT_COLUMN = config['output_column']

# input
df = pd.read_csv(DATA_PATH)

# get SaProtSeq input sequence
for i in tqdm(range(len(df))):
    sequence = df.loc[i, INPUT_COLUMN]
    saprot_sequence = get_saprotseq(sequence)
    df.loc[i, OUTPUT_COLUMN] = saprot_sequence

# save output
df.to_csv(OUTPUT_PATH, index=False)
