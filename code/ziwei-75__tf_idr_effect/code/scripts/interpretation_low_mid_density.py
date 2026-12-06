import os
import sys
import argparse
import numpy as np
import pandas as pd
import tensorflow as tf
import tensorflow
from tensorflow.keras.models import load_model
import shap
import deepdish as dd
from deeplift.dinuc_shuffle import dinuc_shuffle
sys.path.append("../notebooks/")
import one_hot
tensorflow.compat.v1.disable_v2_behavior()

FL_TASKS = [
    'ddG_Msn2-FL_0-75nano_1_ran231109',
    'ddG_Msn2-FL_16nano_1_ran231109',
    'ddG_Msn2-FL_100nano_1_ran230726',
]

DBD_TASKS = [
    'ddG_Msn2-sDBD_100nano_2_ran230726',
    'ddG_Msn2-sDBD_16nano_1_ran231109',
    'ddG_Msn2-sDBD_3nano_1_ran231102',
    'ddG_Msn2-sDBD_2nano_1_ran231102',
    'ddG_Msn2-sDBD_1nano_1_ran231102',
]


def save_shap_score(output_prefix, total_seqs, counts_shap_scores, task_name):
    shap_dict = {
        'raw':            {'seq': np.transpose(total_seqs,            (0, 2, 1))},
        'shap':           {'seq': np.transpose(counts_shap_scores,    (0, 2, 1))},
        'projected_shap': {'seq': np.transpose(total_seqs * counts_shap_scores, (0, 2, 1))},
    }
    out_path = "%s/%s_scores.h5" % (output_prefix, task_name)
    dd.io.save(out_path, shap_dict, compression='blosc')
    print("Saved:", out_path)


def combine_mult_and_diffref(mult, orig_inp, bg_data):
    to_return = []

    for l in [0]:
        projected_hypothetical_contribs = \
            np.zeros_like(bg_data[l]).astype("float")
        assert len(orig_inp[l].shape) == 2

        for i in range(orig_inp[l].shape[-1]):
            hypothetical_input = np.zeros_like(orig_inp[l]).astype("float")
            hypothetical_input[:, i] = 1.0
            hypothetical_difference_from_reference = \
                (hypothetical_input[None, :, :] - bg_data[l])
            hypothetical_contribs = hypothetical_difference_from_reference * \
                                    mult[l]
            projected_hypothetical_contribs[:, :, i] = \
                np.sum(hypothetical_contribs, axis=-1)

        to_return.append(np.mean(projected_hypothetical_contribs, axis=0))

    if len(orig_inp) > 1:
        to_return.append(np.zeros_like(orig_inp[1]))

    return to_return


def shuffle_several_times(s):
    numshuffles = 20
    if len(s) == 2:
        return [np.array([dinuc_shuffle(s[0]) for i in range(numshuffles)]),
                np.array([s[1] for i in range(numshuffles)])]
    else:
        return [np.array([dinuc_shuffle(s[0]) for i in range(numshuffles)])]


def get_weightedsum_meannormed_logits(model):
    meannormed_logits = (model.outputs[0] -
                         tf.reduce_mean(model.outputs[0], axis=1)[:, None])
    stopgrad_meannormed_logits = tf.stop_gradient(meannormed_logits)
    softmax_out = tf.nn.softmax(stopgrad_meannormed_logits, axis=1)
    weightedsum_meannormed_logits = tf.reduce_sum(
        softmax_out * meannormed_logits, axis=1)
    return weightedsum_meannormed_logits


def get_shap_for_single_task(model, input_seq, task_idx):
    """Compute SHAP scores for a single output head (no aggregation)."""
    counts_model_input = model.input

    model_counts_explainer = shap.explainers.deep.TFDeepExplainer(
        (counts_model_input, model.outputs[0][:, task_idx]),
        shuffle_several_times,
        combine_mult_and_diffref=combine_mult_and_diffref)

    counts_shap_scores = model_counts_explainer.shap_values(
        input_seq, progress_message=100)

    return counts_shap_scores


def pad_seq(sequences, seq_len=129):
    new_sequences = []
    for seq in sequences:
        assert len(seq) <= seq_len
        if len(seq) < seq_len:
            seq = seq + 'N' * (seq_len - len(seq))
        new_sequences += [seq]
    return new_sequences


# ── Argument parsing ──────────────────────────────────────────────────────────
parser = argparse.ArgumentParser()
parser.add_argument('--exp_type', '-et', required=True,
                    help="fl or dbd")
parser.add_argument('--shap_idx', '-si', required=True, type=int,
                    help="Index of the single task head to compute SHAP for")
parser.add_argument('--fold_num', '-fn', required=True,
                    help="Fold number (e.g. 0, 1, 2 ...)")

args = parser.parse_args()
exp_type  = args.exp_type
shap_idx  = args.shap_idx
fold_num  = args.fold_num

assert exp_type in ('fl', 'dbd'), "exp_type must be 'fl' or 'dbd'"

# ── Task list for this model ───────────────────────────────────────────────────
all_tasks = FL_TASKS if exp_type == 'fl' else DBD_TASKS
assert shap_idx < len(all_tasks), \
    "shap_idx %d out of range (model has %d tasks)" % (shap_idx, len(all_tasks))

task_col  = all_tasks[shap_idx]          # e.g. 'ddG_Msn2-FL_16nano_1_ran231109'
print("exp_type=%s  shap_idx=%d  task=%s  fold=%s" % (exp_type, shap_idx, task_col, fold_num))

# ── Paths ─────────────────────────────────────────────────────────────────────
save_dir      = '../models/2025_8_2'
output_prefix = '../interpretation/2025_8_2/low_mid_interpretation/'
os.makedirs(output_prefix, exist_ok=True)

model_name = 'cnn_low_mid_pattern_density_promoter_library_msn2_%s_fold%s' % (exp_type, fold_num)
model_path = os.path.join(save_dir, model_name + '.h5')

# ── Data ──────────────────────────────────────────────────────────────────────
library   = pd.read_csv(
    "../data/2025_7_29/promlib_ddGs_u_centered_nonnorm_2024_and_2025_samples.csv",
    index_col=0)
sequences = library['seq'].values
sequences = pad_seq(sequences, seq_len=129)
sequences = one_hot.dna_to_one_hot(sequences)
sequences = np.array(sequences)
print('sequences.shape:', sequences.shape)

# ── Model ─────────────────────────────────────────────────────────────────────
model = load_model(model_path, compile=False)
print(model.summary())

# ── SHAP ──────────────────────────────────────────────────────────────────────
counts_shap_scores = get_shap_for_single_task(model, sequences, shap_idx)

# flip sign (ddG convention: more negative = stronger binding)
counts_shap_scores = -np.array(counts_shap_scores)

# ── Save ──────────────────────────────────────────────────────────────────────
# Output filename encodes model + task column name, e.g.:
#   cnn_low_mid_pattern_density_promoter_library_msn2_fl_fold0__ddG_Msn2-FL_16nano_1_ran231109_scores.h5
safe_task_col = task_col.replace("/", "-")   # guard against any path separators
out_task_name = "%s__%s" % (model_name, safe_task_col)
save_shap_score(output_prefix, sequences, counts_shap_scores, out_task_name)