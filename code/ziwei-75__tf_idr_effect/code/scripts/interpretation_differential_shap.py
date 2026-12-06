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

def get_differentail_shap_with_idx(model,input_seq,idx1,idx2):
    predictions = model.predict((input_seq))
    counts_model_input = model.input
    counts_input = input_seq

    model_counts_explainer = shap.explainers.deep.TFDeepExplainer(
        (counts_model_input, tensorflow.math.reduce_mean([model.outputs[0][:,i] for i in idx1],axis=0)-tensorflow.math.reduce_mean([model.outputs[0][:,i] for i in idx2],axis=0)),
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
parser.add_argument('--tf_name', '-tn')
parser.add_argument('--library_type', '-lt')
parser.add_argument('--exp_type1', '-et1')
parser.add_argument('--exp_type2', '-et2')
parser.add_argument('--shap_idx1', '-si1')
parser.add_argument('--shap_idx2', '-si2')
parser.add_argument('--fold_num', '-fn')

args = parser.parse_args()
tf_name = args.tf_name
library_type = args.library_type
exp_type1 = args.exp_type1
exp_type2 = args.exp_type2
shap_idx1 = args.shap_idx1
shap_idx2 = args.shap_idx2
fold_num = args.fold_num
shap_idx1 = [int(s) for s in shap_idx1.split(",")]
shap_idx2 = [int(s) for s in shap_idx2.split(",")]
save_dir = '../models/2025_8_2'

if library_type == "degenerate":
    model_name = 'cnn_multitask_degenerate_library_%s_fold%s'%(tf_name,fold_num)
    library = pd.read_csv("../data/2025_7_29/240229_degenlib_median_centered_ddGs_input_all_samples.csv",index_col=0)
    sequences = library['seq'].values
    sequences = pad_seq(sequences,seq_len=89)

else:
    assert library_type == "promoter"
    model_name = 'cnn_multitask_promoter_library_%s_fold%s'%(tf_name,fold_num)
    library = pd.read_csv("../data/2025_7_29/promlib_ddGs_u_centered_nonnorm_2024_and_2025_samples.csv",index_col=0)
    sequences = library['seq'].values
    sequences = pad_seq(sequences,seq_len=129)

model_path = os.path.join(save_dir, model_name + '.h5')
print(model_path)
model = load_model(model_path,compile=False)
sequences = one_hot.dna_to_one_hot(sequences)
sequences = np.array(sequences)
counts_shap_scores = get_differentail_shap_with_idx(model,sequences,shap_idx1,shap_idx2)
task_name = "%s_%s_%s_differential_shap"%(model_name,exp_type1,exp_type2)
output_prefix="../interpretation/2025_8_2/differential_interpretation/"
#save_shap_score(output_prefix,sequences,counts_shap_scores,task_name)
