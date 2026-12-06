#!/bin/bash
fold_number=$1
echo "Processing fold: $fold_number"

TARGET_DIR="../interpretation/2025_8_2/chec_seq_bet_seq_joint_interpretation/promoter_lib_interpretation"

while IFS= read -r line; do
    read -ra words <<< "$line"
    
    if [ "${words[0]}" == 'promoter' ]; then
        tf_name=${words[1]} 
        construct=${words[2]} 
        
        FILE_NAME="cnn_multitask_promoter_library_${tf_name}_fold${fold_number}_${construct}_shap_scores.h5"
        FULL_PATH="${TARGET_DIR}/${FILE_NAME}"
        
        if [ ! -e "$FULL_PATH" ]; then
            echo "File not found. Submitting job for ${tf_name} ${construct}..."
            sbatch ./run_interpretation_joint_regions.sh "${words[0]}" "${words[1]}" "${words[2]}" "${words[3]}" "$fold_number"
        else
            echo "Skipping ${tf_name} ${construct}: File already exists."
        fi
    fi
done < ./interpretation_tasks.txt