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

def save_shap_score(output_prefix,total_seqs,counts_shap_scores,task_name):
    shap_dict = {
            'raw': {'seq': np.transpose(total_seqs, (0, 2, 1))},
            'shap': {'seq': np.transpose(counts_shap_scores, (0, 2, 1))},
            'projected_shap': {'seq': np.transpose(total_seqs*counts_shap_scores, (0, 2, 1))}
        }

    dd.io.save("%s/%s_scores.h5"%(output_prefix,task_name),
                shap_dict,
                compression='blosc')

    
def combine_mult_and_diffref(mult, orig_inp, bg_data):
    to_return = []
    
    for l in [0]:
        projected_hypothetical_contribs = \
            np.zeros_like(bg_data[l]).astype("float")
        assert len(orig_inp[l].shape)==2
        
        # At each position in the input sequence, we iterate over the
        # one-hot encoding possibilities (eg: for genomic sequence, 
        # this is ACGT i.e. 1000, 0100, 0010 and 0001) and compute the
        # hypothetical difference-from-reference in each case. We then 
        # multiply the hypothetical differences-from-reference with 
        # the multipliers to get the hypothetical contributions. For 
        # each of the one-hot encoding possibilities, the hypothetical
        # contributions are then summed across the ACGT axis to 
        # estimate the total hypothetical contribution of each 
        # position. This per-position hypothetical contribution is then
        # assigned ("projected") onto whichever base was present in the
        # hypothetical sequence. The reason this is a fast estimate of
        # what the importance scores *would* look like if different 
        # bases were present in the underlying sequence is that the
        # multipliers are computed once using the original sequence, 
        # and are not computed again for each hypothetical sequence.
        for i in range(orig_inp[l].shape[-1]):
            hypothetical_input = np.zeros_like(orig_inp[l]).astype("float")
            hypothetical_input[:, i] = 1.0
            hypothetical_difference_from_reference = \
                (hypothetical_input[None, :, :] - bg_data[l])
            hypothetical_contribs = hypothetical_difference_from_reference * \
                                    mult[l]
            projected_hypothetical_contribs[:, :, i] = \
                np.sum(hypothetical_contribs, axis=-1) 
            
        to_return.append(np.mean(projected_hypothetical_contribs,axis=0))

    if len(orig_inp)>1:
        to_return.append(np.zeros_like(orig_inp[1]))
    
    return to_return


def shuffle_several_times(s):
    numshuffles=20
    if len(s)==2:
        return [np.array([dinuc_shuffle(s[0]) for i in range(numshuffles)]),
                np.array([s[1] for i in range(numshuffles)])]
    else:
        return [np.array([dinuc_shuffle(s[0]) for i in range(numshuffles)])]


def get_weightedsum_meannormed_logits(model):
    # See Google slide deck for explanations
    # We meannorm as per section titled 
    # "Adjustments for Softmax Layers" in the DeepLIFT paper
    meannormed_logits = (model.outputs[0] - \
                         tf.reduce_mean(model.outputs[0], axis=1)[:, None])

    # 'stop_gradient' will prevent importance from being propagated
    # through this operation; we do this because we just want to treat
    # the post-softmax probabilities as 'weights' on the different 
    # logits, without having the network explain how the probabilities
    # themselves were derived. Could be worth contrasting explanations
    # derived with and without stop_gradient enabled...
    stopgrad_meannormed_logits = tf.stop_gradient(meannormed_logits)
    softmax_out = tf.nn.softmax(stopgrad_meannormed_logits, axis=1)
    
    # Weight the logits according to the softmax probabilities, take
    # the sum for each example. This mirrors what was done for the
    # bpnet paper.
    weightedsum_meannormed_logits = tf.reduce_sum(softmax_out * \
                                                  meannormed_logits,
                                                  axis=1)
    
    return weightedsum_meannormed_logits

import shap
def get_shap_with_idx(model,input_seq,idx):
    predictions = model.predict((input_seq))
    counts_model_input = model.input
    counts_input = input_seq

    model_counts_explainer = shap.explainers.deep.TFDeepExplainer(
        (counts_model_input, tensorflow.math.reduce_mean([model.outputs[0][:,i] for i in idx],axis=0)),
        shuffle_several_times,
        combine_mult_and_diffref=combine_mult_and_diffref)

    counts_shap_scores = model_counts_explainer.shap_values(
        counts_input, progress_message=100)
    
    return counts_shap_scores

def pad_seq(sequences,seq_len=129):
    new_sequences = []
    for seq in sequences:
        assert len(seq) <= seq_len
        if len(seq) < seq_len:
            seq = seq + 'N' * (seq_len - len(seq))
        new_sequences += [seq]
    return new_sequences

parser = argparse.ArgumentParser()
parser.add_argument('--tf_name', '-tn',help="com2, msn2 or msn4")
parser.add_argument('--library_type', '-lt',help="degenerate or promoter")
parser.add_argument('--exp_type', '-et',help="fl, dbd or chimera")
parser.add_argument('--shap_idx', '-si',help="idx of the tasks to compute shap for, comma separated")
parser.add_argument('--fold_num', '-fn')

args = parser.parse_args()
tf_name = args.tf_name
library_type = args.library_type
exp_type = args.exp_type
shap_idx = args.shap_idx
fold_num = args.fold_num
shap_idx = [int(s) for s in shap_idx.split(",")]

print(tf_name,library_type,exp_type,shap_idx,fold_num)
save_dir = '../models/2025_8_2'

if library_type == "degenerate":
    model_name = 'cnn_multitask_degenerate_library_%s_fold%s'%(tf_name,fold_num)
    library = pd.read_csv("../data/2025_7_29/240229_degenlib_median_centered_ddGs_input_all_samples.csv",index_col=0)
    sequences = library['seq'].values
    sequences = pad_seq(sequences,seq_len=89)
    columns = list(library.columns)
    com2_tasks =[]
    msn2_tasks =[]
    msn4_tasks =[]
    for c in columns:
        if c == "seq" or c =='chr':
            continue
        if c[:4] == 'diff':
            continue
        else:
            c_split = c.split("_")[1].split("-")[0]
        if "Com2" in c_split:
            com2_tasks += [c]
        if "Msn2" in c_split:
            msn2_tasks += [c]
        if "Msn4" in c_split:
            msn4_tasks += [c]

else:
    assert library_type == "promoter"
    model_name = 'cnn_multitask_promoter_library_%s_fold%s'%(tf_name,fold_num)
    library = pd.read_csv("../data/2025_7_29/promlib_ddGs_u_centered_nonnorm_2024_and_2025_samples.csv",index_col=0)
    sequences = library['seq'].values
    sequences = pad_seq(sequences,seq_len=129)

    columns = list(library.columns)
    com2_tasks =[]
    msn2_tasks =[]
    msn4_tasks =[]
    for c in columns:
        if 'nonDBD-null' in c:
            continue
        if c == "seq" or c =='chr':
            continue
        else:
            c_split = c.split("_")[1].split("-")[0]
        if "Com2" in c_split:
            com2_tasks += [c]
        if "Msn2" in c_split:
            msn2_tasks += [c]
        if "Msn4" in c_split:
            msn4_tasks += [c]
    com2_tasks = com2_tasks[:4] + com2_tasks[6:]
    msn2_tasks = msn2_tasks[:4] + msn2_tasks[8:]
    msn4_tasks = msn4_tasks[:5] + msn4_tasks[7:]
    len(com2_tasks), len(msn2_tasks), len(msn4_tasks)

if tf_name == 'com2':
    all_tasks = com2_tasks
elif tf_name == 'msn2':
    all_tasks = msn2_tasks
else:
    assert tf_name == 'msn4'
    all_tasks = msn4_tasks

print("Tasks: ", [all_tasks[i] for i in shap_idx])
model_path = os.path.join(save_dir, model_name + '.h5')
model = load_model(model_path,compile=False)
print(model.summary())
columns = list(library.columns)
sequences = one_hot.dna_to_one_hot(sequences)
sequences = np.array(sequences)
print('sequences.shape:', sequences.shape) 
counts_shap_scores = get_shap_with_idx(model,sequences,shap_idx)
### flip the sign of the scores
counts_shap_scores = - np.array(counts_shap_scores)
task_name="%s_%s_shap"%(model_name,exp_type)
output_prefix="../interpretation/2025_8_2/interpretation/"
#save_shap_score(output_prefix,sequences,counts_shap_scores,task_name)
