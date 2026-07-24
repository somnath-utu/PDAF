cd #!/bin/bash
#SBATCH --job-name=AI_clues2
#SBATCH --array=1-26
#SBATCH --time=24:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=10
#SBATCH --account=project_2011445
#SBATCH --output=logs_n/relclu_%A_%a.out
#SBATCH --mail-type=BEGIN,FAIL,END          # Uncomment to enable mail

module load biopythontools
#Script to calculate selection evidence from 'top effect autoimmune disease GWAS variants'

# Load variant
###ai_top='//projappl/project_2011445//Finngen_GWAS_06-25/selection/xpnsl/Autoimmune_Diseases_top10pct_xpnsl_stat.tsv'
ai_top='/projappl/project_2011445/Finngen_GWAS_06-25/selection/AI_toppct_gwas_xpnsl_proxyupdated.txt'
variant=$(grep -v '#chr' $ai_top | sed -n "${SLURM_ARRAY_TASK_ID}p")
chr=$(echo "$variant" | cut -f1)
pos=$(echo "$variant" | cut -f2)
af=$(echo "$variant" | cut -f21)
rs=$(echo "$variant" | cut -f6)
echo $chr $pos $af $rs


#1.  Config and to sample 200 trees from each SNP in newick format and extract Derived.txt file 

format="n"
samples=200
pop="FIN"
#base_dir="/projappl/project_2011445/1000_genome/results/relate"
haps=/scratch/project_2011445/1000_genome/results/relate_Feb25/haps/FIN_b38_chr${chr}_prep.haps.gz
trees_dir="/scratch/project_2011445/Finngen_GWAS_06-25/relate/"
outdir=/projappl/project_2011445/Finngen_GWAS_06-25/selection/clues_ralate/ai_top/
clues_o=/projappl/project_2011445/Finngen_GWAS_06-25/selection/clues_ralate/ai_top/out/
mkdir -p "$outdir"
mkdir -p "$clues_o"


# Run SampleBranchLengths  ##################commented since already have run this part of code

/scratch/project_2011445/tools/relate_v1.1.9_x86_64_static/scripts/SampleBranchLengths/SampleBranchLengths.sh \
 -i ${trees_dir}/FIN_b38_popsize_chr${chr} \
 -o ${outdir}/FIN_b38_chr${chr}_pos${pos}_samples${samples} \
 -m 1.25e-8 \
 --coal ${trees_dir}/FIN_b38_popsize.coal \
 --format $format \
 --first_bp $pos \
 --last_bp $pos \
 --num_samples $samples \
 --dist ${trees_dir}/FIN_b38_popsize_chr${chr}.dist 

#  extract Derived.txt file 

derivedfile="${outdir}/${chr}_${pos}_derivedfile.txt"
zgrep "${pos}" "${haps}" | cut -f6-206 -d ' '|tail -1 |sed -e 's/ /\n/g' > "$derivedfile"

#sed -i -e 's/ /\n/g' "$derivedfile"
#sed -i -e 1,5d "$derivedfile"

ls "$derivedfile"



#2. Convert Relate output to CLUES2 input :):):):):):):)

export PYTHONUSERBASE=/projappl/project_2011445/clues2env
export PYTHONPATH=$PYTHONUSERBASE/lib/python3.10/site-packages:$PYTHONPATH

python3 /scratch/project_2011445/tools/CLUES2/RelateToCLUES.py  --RelateSamples $outdir/FIN_b38_chr${chr}_pos${pos}_samples${samples}.newick --DerivedFile $derivedfile --out $clues_o/${chr}_${pos}


#inferance of allele freqeuncy

python3 /scratch/project_2011445/tools/CLUES2/inference.py --times $clues_o/${chr}_${pos}_times.txt --popFreq $af --coal ${trees_dir}/FIN_b38_popsize.coal --tCutoff 270 --out $clues_o/chr${chr}_${pos} 

python3 /scratch/project_2011445/tools/CLUES2/inference.py --times $clues_o/${chr}_${pos}_times.txt --popFreq $af --coal ${trees_dir}/FIN_b38_popsize.coal --tCutoff 270 --out $clues_o/chr${chr}_${pos}_3_epoch --timeBins 90 180 --noAlleleTraj

python3 /scratch/project_2011445/tools/CLUES2/plot_traj.py --freqs  $clues_o/chr${chr}_${pos}_freqs.txt --post $clues_o/chr${chr}_${pos}_post.txt --figure $clues_o/chr${chr}_${pos}_afc  --generation_time 28
