#!/bin/bash
#Chindhe, Somnath
#SBATCH --job-name=relate_selection
#SBATCH --account=project_2011348
#SBATCH --time=24:00:00
#SBATCH --mem=128G
#SBATCH --nodes=1          # Request 2 nodes per job (change to 1 if needed)
#SBATCH --ntasks=1 
#SBATCH --partition=large
#SBATCH --cpus-per-task=8
#SBATCH --output=logs/relate_selection_%A_%a.out
#SBATCH --array=7-22%3  # Chromosome array from 1 to 22


echo "Job started at: $(date)"
# Set chromosome based on SLURM job array index
#chr=3
chr=$SLURM_ARRAY_TASK_ID

#rm -r /projappl/project_2011445/1000_genome/results/relate_Feb25/*
# Define directories
hapdir=/projappl/project_2011445/1000_genome/results/relate/haps/chr$chr
dir=/scratch/project_2011445/1000_genome/results/relate_Feb25/haps
trees=/scratch/project_2011445/1000_genome/results/relate_Feb25/trees/
input=/scratch/project_2011445/1000_genome/data/input_data/
output_dir=/scratch/project_2011445/1000_genome/results/relate_Feb25/trees/
selection_output_dir=/scratch/project_2011445/1000_genome/results/relate_Feb25/selection/
popsize_output_dir=${output_dir}/popsize
vcf=/scratch/project_2011445/1000_genome/data/input_data/vcfs/


# Ensure output directories exist
mkdir -p "$dir"
mkdir -p "$output_dir"
mkdir -p $trees
mkdir -p "${popsize_output_dir}"
mkdir -p "${selection_output_dir}"
module load r-env
module load parallel

# Convert VCF files to haps/sample format for Relate
/projappl/project_2011445/tools/relate_v1.1.9_x86_64_static/bin/RelateFileFormats \
 --mode ConvertFromVcf \
 --haps "${dir}/FIN_b38_chr${chr}.haps" \
 --sample "${dir}/FIN_b38_chr${chr}.sample" \
 -i "$vcf/FIN_b38_chr${chr}" \
 --chr "$chr"

# Compress haps and sample files
#gzip -f "${dir}/FIN_b38_chr${chr}.haps"
#gzip -f "${dir}/FIN_b38_chr${chr}.sample"

# Prepare input files for Relate
/projappl/project_2011445/tools/relate_v1.1.9_x86_64_static//scripts/PrepareInputFiles/PrepareInputFiles.sh \
  --haps "${dir}/FIN_b38_chr${chr}.haps" \
  --sample "${dir}/FIN_b38_chr${chr}.sample" \
  --ancestor "${input}/human_ancestor_GRCh38/homo_sapiens_ancestor_${chr}.fa" \
  --poplabels "${input}/FIN_modified.poplabels" \
  --mask ${input}/pilot_mask/20160622.chr${chr}.pilot_mask.fasta.gz \
  -o "${dir}/FIN_b38_chr${chr}_prep"

# Run Relate to build genealogical trees
#Heavy process #write file in work directory
home=$(pwd)
cd $trees 
#rm -r /projappl/project_2011445/1000_genome/results/relate_Feb25/*
#/projappl/project_2011445/tools/relate_v1.1.9_x86_64_static//scripts/RelateParallel/RelateParallel.sh 
/projappl/project_2011445/tools/relate/scripts/RelateParallel/RelateParallel.sh \
    --haps "${dir}/FIN_b38_chr${chr}_prep.haps.gz" \
    --sample "${dir}/FIN_b38_chr${chr}_prep.sample.gz" \
    --annot "${dir}/FIN_b38_chr${chr}_prep.annot" \
    --dist "${dir}/FIN_b38_chr${chr}_prep.dist.gz" \
    --map "${input}/recomb_map/genetic_map_chr${chr}.txt" \
    --mu 1.25e-8 \
    --Ne 30000 \
    --threads 16 \
    --memory 30 \
    --output "FIN_b38_chr${chr}" 

## --dist ### ${dir}/FIN_b38_chr${chr}_prep.dist.gz
 
# Compress output files
gzip -f "FIN_b38_chr${chr}"*.anc
gzip -f "FIN_b38_chr${chr}"*.mut

echo "Job ended at: $(date)"
