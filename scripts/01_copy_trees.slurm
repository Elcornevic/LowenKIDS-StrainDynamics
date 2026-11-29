#!/bin/bash
#SBATCH --job-name=copy_trees
#SBATCH --output=copy_trees_%j.log
#SBATCH --error=copy_trees_%j.err
#SBATCH --time=10:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G

for i in $(< /vol/projects/khuang/downstream_analysis/loewen_kids/whole_cohort_analysis/species_wise_strainphlan_analys$
    cp -r "/vol/projects/khuang/downstream_analysis/loewen_kids/whole_cohort_analysis/species_wise_strainphlan_analysis$
    echo "Copied: ${i}_tree"
done

echo "Process completed!"