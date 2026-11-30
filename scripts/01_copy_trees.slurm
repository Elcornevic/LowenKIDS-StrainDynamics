#!/bin/bash
#SBATCH --job-name=copy_trees
#SBATCH --output=copy_trees_%j.log
#SBATCH --error=copy_trees_%j.err
#SBATCH --time=10:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G

for i in $(< /vol/projects/khuang/downstream_analysis/loewen_kids/whole_cohort_analysis/species_wise_strainphlan_analysis_all_SGBs/sgbs_completed_successfully.txt); do
    cp -r "/vol/projects/khuang/downstream_analysis/loewen_kids/whole_cohort_analysis/species_wise_strainphlan_analysis_all_SGBs/strainphlan_trees/${i}_tree" /vol/projects/vcornejo/original_data/strainphlan_trees/
    echo "Copied: ${i}_tree"
done

echo "Process completed!"
