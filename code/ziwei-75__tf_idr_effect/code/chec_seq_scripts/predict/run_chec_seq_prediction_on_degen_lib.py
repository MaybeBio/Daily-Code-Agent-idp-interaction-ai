import pyfaidx
import sys
import os
import scipy
from tqdm import tqdm
from bpnet.generators.sequtils import one_hot_encode
from tensorflow.keras.models import load_model
import tensorflow as tf
from tensorflow.keras.utils import CustomObjectScope
from bpnet.utils.shaputils import dinuc_shuffle
import pandas as pd
import numpy as np
from bpnet.model.custommodel \
	import CustomModel

split = sys.argv[1]
chunk = sys.argv[2]
exp_name = sys.argv[3]
model_name = sys.argv[4]
os.makedirs("../../intermedaite_outputs/chec_seq_prediction/predict_degen_lib/%s/%s"%(exp_name,model_name),exist_ok=True)


genome="../../data/ref_data/saccer3/sacCer3.fa"
genome = pyfaidx.Fasta(genome)
background_coords = ('chrIV' ,1341000, 1341596)
background_seq = genome[background_coords[0]][background_coords[1]:background_coords[2]].seq
shuffled_seqs = dinuc_shuffle(background_seq,num_shufs=20)

degen_lib = pd.read_csv("../../data/2025_7_29/degenlib_split%s.csv"%chunk,index_col=0)
sequences = []
for i, row in degen_lib.iterrows():
	seq = row['seq']
	sequences += [seq]

print("total sequences:",len(sequences))

left_flank_size=(596-89)//2
right_flank_size=(596-89)//2+1
total_padded_sequences = []
for j in range(len(shuffled_seqs)):
	padded_sequences = []
	for sequence in tqdm(sequences):
		shuffled_s = shuffled_seqs[j]
		up_shuffled = shuffled_s[:left_flank_size]
		down_shuffled = shuffled_s[-right_flank_size:]
		new_sequence = up_shuffled + sequence + down_shuffled
		if len(new_sequence) < 596:
			new_sequence = new_sequence + "N"*(596-len(new_sequence))
		padded_sequences += [new_sequence]
	padded_sequences = one_hot_encode(padded_sequences,seq_length=596)
	total_padded_sequences += [padded_sequences]

total_padded_sequences=np.concatenate(total_padded_sequences)
rev_padded_sequences = total_padded_sequences[::,::-1,::-1]
batch_size=256
num_batches = len(total_padded_sequences)//batch_size + 1
total_predictions = []
with CustomObjectScope({'tf': tf,
							'CustomModel': CustomModel}):
	model = load_model("../../chec_seq_models/v1/%s/%s/model_%s/"%(exp_name,model_name,split))
	print(model.summary())
	forward_pred = []
	reverse_pred = []
	for i in tqdm(range(num_batches)):
		if (i+1)*batch_size > len(total_padded_sequences):
			seq = total_padded_sequences[i*batch_size:]
			rev_seq = rev_padded_sequences[i*batch_size:]
		else:
			seq = total_padded_sequences[i*batch_size:(i+1)*batch_size]
			rev_seq = rev_padded_sequences[i*batch_size:(i+1)*batch_size]

		bias_profile_placeholder = np.zeros((seq.shape[0],250,2))
		bias_count_placeholder = np.zeros((seq.shape[0],2))
		if exp_name == 'brodsky_2020':
			pred = model.predict(seq)
			rev_pred = model.predict(rev_seq)
		else:
			assert exp_name == 'mahendrawada_et_al_2025'
			pred = model.predict((seq,bias_profile_placeholder,bias_count_placeholder))
			rev_pred = model.predict((rev_seq,bias_profile_placeholder,bias_count_placeholder))
		forward_pred += [pred[1]]
		reverse_pred += [rev_pred[1]]
	forward_pred = np.concatenate(forward_pred)
	reverse_pred = np.concatenate(reverse_pred)
	total_predictions += [forward_pred]
	total_predictions += [reverse_pred]
total_predictions = np.array(total_predictions)
np.save("../../intermedaite_outputs/chec_seq_prediction/predict_degen_lib/%s/%s/chec_seq_prediction_on_degen_lib_%s_chunk%s.npy"%(exp_name,model_name,split,chunk),total_predictions)

