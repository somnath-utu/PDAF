#!/bin/bash
#SBATCH --job-name=AI_clues2
#SBATCH --array=1-12
#SBATCH --time=4:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=10
#SBATCH --account=project_2011445
#SBATCH --output=logs_n/relclu_%A_%a.out
#SBATCH --mail-type=BEGIN,FAIL,END          # Uncomment to enable mail

module load biopythontools
#Script to calculate selection evidence from 'top effect autoimmune disease GWAS variants'

# Load variant
###ai_top='//projappl/project_2011445//Finngen_GWAS_06-25/selection/xpnsl/Autoimmune_Diseases_top10pct_xpnsl_stat.tsv'
ai_top='/projappl/project_2011445/Finngen_GWAS_06-25/selection/flipped_ai_ht.txt'
variant=$(grep -v '#chr' $ai_top | sed -n "${SLURM_ARRAY_TASK_ID}p")
chr=$(echo "$variant" | cut -f1)
pos=$(echo "$variant" | cut -f2)
af=$(echo "$variant" | cut -f8)
rs=$(echo "$variant" | cut -f7)
echo $chr $pos $af $rs


#1.  Config and to sample 200 trees from each SNP in newick format and extract Derived.txt file 
format="n"
samples=200
pop="FIN"
#base_dir="/projappl/project_2011445/1000_genome/results/relate"
haps=/scratch/project_2011445/1000_genome/results/relate_Feb25/haps/FIN_b38_chr${chr}_prep.haps.gz
trees_dir="/scratch/project_2011445/Finngen_GWAS_06-25/relate/"
outdir=/projappl/project_2011445/Finngen_GWAS_06-25/selection/clues_ralate/flipped
clues_o=/projappl/project_2011445/Finngen_GWAS_06-25/selection/clues_ralate/flipped/out
mkdir -p "$outdir"
mkdir -p "$clues_o"


#2. Convert Relate output to CLUES2 input :):):):):):):)
export PYTHONUSERBASE=/projappl/project_2011445/clues2env
export PYTHONPATH=$PYTHONUSERBASE/lib/python3.10/site-packages:$PYTHONPATH

#python3 /scratch/project_2011445/tools/CLUES2/RelateToCLUES.py  --RelateSamples $outdir/FIN_b38_chr${chr}_pos${pos}_samples${samples}.newick --DerivedFile $derivedfile --out $clues_o/${chr}_${pos}
#inferance of allele freqeuncy

python3 /scratch/project_2011445/tools/CLUES2/inference.py --times $clues_o/${chr}_${pos}_times.txt --popFreq $af --coal ${trees_dir}/FIN_b38_popsize.coal --tCutoff 270 --out $clues_o/chr${chr}_${pos} 

#python3 /scratch/project_2011445/tools/CLUES2/inference.py --times $clues_o/${chr}_${pos}_times.txt --popFreq $af --coal ${trees_dir}/FIN_b38_popsize.coal --tCutoff 270 --out $clues_o/chr${chr}_${pos}_3_epoch --timeBins 90 180 --noAlleleTraj

python3 /scratch/project_2011445/tools/CLUES2/plot_traj.py --freqs  $clues_o/chr${chr}_${pos}_freqs.txt --post $clues_o/chr${chr}_${pos}_post.txt --figure $clues_o/chr${chr}_${pos}_afc  --generation_time 28
