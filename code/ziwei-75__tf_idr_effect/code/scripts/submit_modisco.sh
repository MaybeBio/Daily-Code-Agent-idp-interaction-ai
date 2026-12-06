shap_dir=../interpretation/2025_8_2/interpretation/
while IFS= read -r line; do
    read -ra words <<< "$line"
    if [ ${words[0]} == promoter ]; then
        name=${words[0]}_library_${words[1]}_${words[2]}
        modisco_object=${shap_dir}/modisco_results/${name}_modisco_results.h5

        if [ ! -f $modisco_object ]; then
            echo "sbatch ./run_modisco.sh ${words[0]} ${words[1]} ${words[2]}"
            sbatch ./run_modisco.sh ${words[0]} ${words[1]} ${words[2]}
        fi
    fi
done < ./interpretation_tasks.txt
