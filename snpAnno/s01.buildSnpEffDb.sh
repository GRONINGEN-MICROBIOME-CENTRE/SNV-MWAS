#!/bin/bash
#SBATCH --job-name=s01.buildSnpEffDb
#SBATCH --error=s01.buildSnpEffDb.err
#SBATCH --output=s01.buildSnpEffDb.out
#SBATCH --mem=16gb
#SBATCH --time=2:00:00
#SBATCH --cpus-per-task=1
#SBATCH --export=NONE
#SBATCH --get-user-env=L

wd=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNV_MWAS/snpAnno
data=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNV_MWAS/data
bin=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNV_MWAS/bin
snpEffDir=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/software/snpEff
ref=$data/database/UHGG_909species.fasta
origGff=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNV_MWAS/geneAnno/s02.merge.res/UHGG_909species.CDS.gff3
snpEffDbName=UHGG_909species
snpEffConfig=$wd/input/snpEff.UHGG_909species.config

mkdir -p $wd/snpEff_db
mkdir -p $wd/snpEff_db/data
mkdir -p $wd/snpEff_db/data/$snpEffDbName

cp $ref $wd/snpEff_db/data/$snpEffDbName/sequences.fa
perl $bin/completeGFF3.v1.0.pl $origGff > $wd/snpEff_db/data/$snpEffDbName/genes.gff

module load Java/11-LTS
java -Xmx16g -jar $snpEffDir/snpEff.jar build -gff3 -v $snpEffDbName -c $snpEffConfig -noCheckProtein -noCheckCds

