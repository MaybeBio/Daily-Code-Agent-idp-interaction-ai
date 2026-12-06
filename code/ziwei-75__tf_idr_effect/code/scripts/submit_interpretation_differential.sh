for fold_number in {0..4}; do
    while IFS= read -r line; do
        read -ra words <<< "$line"
        echo sbatch ./run_differential_interpretation.sh ${words[0]} ${words[1]} ${words[2]} ${words[3]} ${words[4]} ${words[5]} $fold_number
        sbatch ./run_differential_interpretation.sh ${words[0]} ${words[1]} ${words[2]} ${words[3]} ${words[4]} ${words[5]} $fold_number
    done < ./differential_interpretation_tasks.txt
done