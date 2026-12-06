shap_dir=../interpretation/2025_8_2/differential_interpretation/
while IFS= read -r line; do
    read -ra words <<< "$line"
    if [ ${words[0]} == promoter ]; then
        name=${words[0]}_library_${words[1]}_${words[2]}_${words[4]}
        modisco_object=${shap_dir}/modisco_results/${name}_modisco_results.h5
        
        if [ ! -f $modisco_object ]; then
            echo "sbatch ./run_modisco.sh ${words[0]} ${words[1]} ${words[2]} ${words[4]}"
            sbatch ./run_modisco.sh ${words[0]} ${words[1]} ${words[2]} ${words[4]}
        fi
    fi
done < ./differential_interpretation_tasks.txt
