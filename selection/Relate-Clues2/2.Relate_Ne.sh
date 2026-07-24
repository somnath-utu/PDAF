#!/bin/bash
#SBATCH --job-name=relate_Ne_estimation
#SBATCH --account=project_2011445
#SBATCH --time=12:00:00
#SBATCH --mem=72G
#SBATCH --cpus-per-task=32
#SBATCH --output=logs/relate_Ne_%A_%a.out
#SBATCH --mail-type=BEGIN,FAIL,END          # Uncomment to enable mail

#chr=$SLURM_ARRAY_TASK_ID
home=$(pwd)
module load r-env
poplabels_file=/projappl/project_2011445/1000_genome/data/input_data/FIN_modified.poplabels
input_dir=/scratch/project_2011445/1000_genome/results/relate_Feb25/trees
output_dir=/scratch/project_2011445/Finngen_GWAS_06-25/relate_151025/

mkdir -p ${output_dir}

/scratch/project_2011445/tools/relate_v1.1.9_x86_64_static/scripts/EstimatePopulationSize/EstimatePopulationSize.sh \
    -i ${input_dir}/FIN_b38 \
    --first_chr 1 \
    --last_chr 22 \
    --poplabels ${poplabels_file} \
    --output ${output_dir}/FIN_b38_popsize \
    --mu 1.25e-8 \
    --Ne 30000 \
    --threads 32 \
    --bins 3,7,0.1 \
    --years_per_gen 28 \
    --num_iter 5 \
    --threshold 0.5 
