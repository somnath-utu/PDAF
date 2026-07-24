#!/bin/bash

SELSCAN=/projappl/project_2011445/Finngen_GWAS_06-25/selection/selscan/src/selscan

VCF_DIR=/scratch/project_2011445/1000_genome/data/input_data/vcfs
MAP_DIR=/scratch/project_2011445/1000_genome/data/input_data/PredGMAP

OUTDIR=ehh_results
mkdir -p $OUTDIR

# Input: CHR POS RSID GENE
while read chr pos rs gene rest
do
    echo "Running EHH for $gene ($chr:$pos)"

    vcf=${VCF_DIR}/FIN_b38_chr${chr}.vcf.gz
    map=${MAP_DIR}/FIN_b38_chr${chr}.predicted.map

    # clean gene name (remove commas etc.)
    gene_clean=$(echo $gene | tr ',' '_')

    $SELSCAN --ehh $pos \
        --vcf $vcf \
        --map $map \
        --ehh-win 200000 \
        --out ${OUTDIR}/${gene_clean}_chr${chr}

done <<EOF
17 7337072 rs61759532 ACAP1
10 62020112 rs71508903 ARID5B
6 90279406 rs7754251 BACH2
6 25186284 rs10498722 CMAHP
1 64989794 rs573741 JAK1_LINC01359
20 22605190 rs1203923 LNCNEF
6 31481199 rs3099844 MICB-DT
9 124267351 rs10116520 NEK6
5 77234524 rs6885099 PDE8B
9 97790277 rs10739496 PTCSC2
15 38558129 rs7173565 RASGRP1
2 201972435 rs17385875 RNU6-440P
13 24212218 rs7333647 RP11-307N16.6_SPATA13
12 112153882 rs17630235 TRAFD1
11 118392339 rs73613959 UBE4A
EOF
