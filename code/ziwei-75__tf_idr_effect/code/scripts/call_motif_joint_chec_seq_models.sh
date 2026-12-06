peak=../intermedaite_outputs/finemo_calling/promoter_lib_padded_formatted.bed
# shap_dir=../intermedaite_outputs/finemo_calling/chec_seq_lib/mahendrawada_et_al_2025/
shap_dir=../intermedaite_outputs/finemo_calling/chec_seq_lib/brodsky_2020/

for tp in com2 msn2_DBD_60s msn2_FL msn2_IDR msn2_IDR_90s msn2_DBD msn2_DBD_90s msn2_FL_60s msn2_IDR_60s msn4
# for tp in com2 msn2-30C msn2-37C msn4
do
echo $tp
	finemo extract-regions-chrombpnet-h5 -c $shap_dir/${tp}_padded_shap_scores.h5 -o $shap_dir/${tp}_padded_shap_scores.npz -w 76 -p $peak


	finemo call-hits --global-lambda 0.6 \
					-r $shap_dir/${tp}_padded_shap_scores.npz  \
					-m ..//intermedaite_outputs/finemo_calling/motifs_to_call.h5 \
					-o $shap_dir/${tp}_call/ \
					-p $peak

	finemo report -r $shap_dir/${tp}_padded_shap_scores.npz  \
					-H $shap_dir/${tp}_call/ \
					-o  $shap_dir/${tp}_call/ \
					-m ../intermedaite_outputs/finemo_calling/motifs_to_call.h5 \
					-W 76

	finemo collapse-hits -i $shap_dir/${tp}_call/hits_unique.tsv \
							-o  $shap_dir/${tp}_call/hits_unique_collapsed.tsv \

done