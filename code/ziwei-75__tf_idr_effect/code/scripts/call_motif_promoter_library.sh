# for tf in msn2 com2 msn4
# do
# 	for tp in wt dbd
# 	do 
# 		finemo extract-regions-chrombpnet-h5 -c ../interpretation/2025_8_2/interpretation/cnn_multitask_promoter_library_${tf}_${tp}_merged_shap_scores.h5  -o ../motif_calls/2025_8_2/promoter_${tf}_${tp}_scores.npz -w 128
# 		echo $tf $tp
# 		finemo call-hits --global-lambda 0.6 \
# 						-r ../motif_calls/2025_8_2/promoter_${tf}_${tp}_scores.npz \
# 		                -m ../interpretation/2025_8_2/interpretation/modisco_results/promoter_library_${tf}_${tp}_modisco_results.h5 \
# 						-o ../motif_calls/2025_8_2/motif_calls/promoter_${tf}_${tp}_call_using_${tp}/ \
# 						--motifs-include  ../motif_calls/2025_8_2/motifs_to_include/promoter_${tf}_${tp}_motif_include.txt

# 		finemo collapse-hits -i ../motif_calls/2025_8_2/motif_calls/promoter_${tf}_${tp}_call_using_${tp}/hits.tsv \
# 							 -o  ../motif_calls/2025_8_2/motif_calls/promoter_${tf}_${tp}_call_using_${tp}//hits_collapsed.tsv
# 	done
# done



tf=msn2
tp=nondbd
finemo extract-regions-chrombpnet-h5 -c ../interpretation/2025_8_2/interpretation/cnn_promoter_library_${tf}_${tp}_merged_shap_scores.h5  -o ../motif_calls/2025_8_2/promoter_${tf}_${tp}_scores.npz -w 128
finemo call-hits --global-lambda 0.6 \
				-r ../motif_calls/2025_8_2/promoter_${tf}_${tp}_scores.npz \
				-m ../interpretation/2025_8_2/interpretation/modisco_results/promoter_library_${tf}_${tp}_modisco_results.h5 \
				-o ../motif_calls/2025_8_2/motif_calls/promoter_${tf}_${tp}_call_using_${tp}/ \
				--motifs-include  ../motif_calls/2025_8_2/motifs_to_include/promoter_${tf}_${tp}_motif_include.txt

finemo collapse-hits -i ../motif_calls/2025_8_2/motif_calls/promoter_${tf}_${tp}_call_using_${tp}/hits.tsv \
						-o  ../motif_calls/2025_8_2/motif_calls/promoter_${tf}_${tp}_call_using_${tp}//hits_collapsed.tsv
