shap_dir=../intermedaite_outputs/finemo_calling/promoter_lib/
peak=../intermedaite_outputs/finemo_calling/promoter_lib_padded_formatted.bed
for tf in msn2 msn4 com2
do
	for tp in wt chimera1 chimera2 dbd nondbd
	do 
		echo $tf $tp
		finemo extract-regions-chrombpnet-h5 -c $shap_dir/${tf}_${tp}/${tf}_${tp}_padded_shap_scores.h5 -o $shap_dir/${tf}_${tp}/${tf}_${tp}_padded_shap_scores.npz -w 76 -p $peak
	
		
		finemo call-hits --global-lambda 0.6 \
						-r $shap_dir/${tf}_${tp}/${tf}_${tp}_padded_shap_scores.npz  \
						-m ../intermedaite_outputs/finemo_calling/motifs_to_call.h5 \
						-o $shap_dir/${tf}_${tp}/promoter_${tf}_${tp}_call/ \
						-p $peak

		finemo report -r $shap_dir/${tf}_${tp}/${tf}_${tp}_padded_shap_scores.npz  \
					  -H $shap_dir/${tf}_${tp}/promoter_${tf}_${tp}_call/ \
					  -o  $shap_dir/${tf}_${tp}/promoter_${tf}_${tp}_call/ \
					  -m ../intermedaite_outputs/finemo_calling/motifs_to_call.h5 \
					  -W 76

		finemo collapse-hits -i $shap_dir/${tf}_${tp}/promoter_${tf}_${tp}_call/hits_unique.tsv \
							 -o  $shap_dir/${tf}_${tp}/promoter_${tf}_${tp}_call/hits_unique_collapsed.tsv
		
	done
done
