#!/bin/bash
#SBATCH --job-name=s02.annoVcf
#SBATCH --error=s02.annoVcf.err
#SBATCH --output=s02.annoVcf.out
#SBATCH --mem=20gb
#SBATCH --time=48:00:00
#SBATCH --cpus-per-task=1
#SBATCH --export=NONE
#SBATCH --get-user-env=L

wd=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNV_MWAS/snpAnno
data=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNV_MWAS/data
jobPre=s02.annoVcf
label=7cohorts.9datasets
snpEffDir=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/software/snpEff
snpEffDbName=UHGG_909species
snpEffConfig=$wd/input/snpEff.UHGG_909species.config

module load snpEff/4.3t-Java-11-LTS

mkdir -p $wd/$jobPre.res
java -Xmx16g -jar $snpEffDir/snpEff.jar ann -c $snpEffConfig -v $snpEffDbName -no-downstream -no-upstream -no-utr -no-intergenic  -no 'SPLICE_SITE_REGION' -no 'SPLICE_SITE_BRANCH' -no 'SPLICE_SITE_BRANCH_U12' $wd/input/$label.2samples.vcf.gz -csvStats $wd/$jobPre.res/$label.snpEff.summary.csv -s $wd/$jobPre.res/$label.snpEff.summary.html > $wd/$jobPre.res/$label.anno.vcf

