#!/bin/bash
#SBATCH --job-name=s01.classify
#SBATCH --error=s01.classify.err
#SBATCH --output=s01.classify.out
#SBATCH --mem=128gb
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=1
#SBATCH --constraint="tmp01"
#SBATCH --export=NONE
#SBATCH --get-user-env=L

## Refer to: https://github.com/EBI-Metagenomics/genomes-catalogue-pipeline/blob/master/modules/gtdbtk.nf#L38

wd=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNP/gtdbtk
gtdbtk=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/opt/Anaconda3/envs/gtdbtk/bin/gtdbtk
jobPre=s01.classify
refDir=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNP/data/database/ref

mkdir -p $wd/$jobPre.tmp
mkdir -p $wd/$jobPre.res

source activate /groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/opt/Anaconda3/envs/gtdbtk
$gtdbtk classify_wf \
    --cpus 1 \
    --pplacer_cpus 1 \
    --genome_dir $refDir \
    --extension fasta \
    --skip_ani_screen \
    --out_dir $wd/$jobPre.res 
#    --tmpdir $wd/$jobPre.tmp


