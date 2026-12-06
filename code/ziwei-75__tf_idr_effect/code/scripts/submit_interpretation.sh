for fold_number in {0..4}; do
    while IFS= read -r line; do
        read -ra words <<< "$line"
        sbatch ./run_interpretation.sh ${words[0]} ${words[1]} ${words[2]} ${words[3]} $fold_number
    done < ./interpretation_tasks.txt
done
