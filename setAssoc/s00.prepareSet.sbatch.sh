#!/bin/bash
#SBATCH --job-name=s00.prepareSet.sbatch
#SBATCH --error=s00.prepareSet.sbatch.err
#SBATCH --output=s00.prepareSet.sbatch.out
#SBATCH --mem=30gb
#SBATCH --time=3-00:00:00
#SBATCH --cpus-per-task=2
#SBATCH --export=NONE
#SBATCH --get-user-env=L

Rscript=/scratch/p290416/opt/miniforge3/envs/R/bin/Rscript

wd=/scratch/p290416/project/SNV_MWAS/setAssoc
data=/scratch/p290416/project/SNV_MWAS/data
bin=/scratch/p290416/project/SNV_MWAS/bin
jobPre=s00.prepareSet.sbatch
label=dmp.lld1.lld2.300ob.500fg.ibd.tzfg.base1.perCohort.geno0.9.maf0.05.snpN1000
bfile=$data/cleanGenotype/dmp.lld1.lld2.300ob.500fg.ibd.tzfg.base1.perCohort.geno0.9.maf0.05.snpN1000
pfile=$data/cleanGenotype/dmp.lld1.lld2.300ob.500fg.ibd.tzfg.base1.perCohort.geno0.9.maf0.05.snpN1000
cohortList=$data/cohortList/cohorts
cohortCleanGtDir=/scratch/p290416/project/SNV_MWAS/qc/s00.filteringPerCohort.res
geneRangeDir=/scratch/p290416/project/SNV_MWAS/geneAnno/s03.geneInfo.res/rangeList

source activate /scratch/p290416/opt/miniforge3/envs/R
mkdir -p $wd/$jobPre.tmp

# Prepare gene information table: gene,chr,start,end
awk '{print $4,"\t", $1,"\t", $2,"\t",$3}' $geneRangeDir/UHGG_909species.gene.list.tsv > $wd/$jobPre.tmp/UHGG_909species.geneInfo.tsv

# Prepare snp infomation table (rsid,chr,pos) and snp list (rsid)
grep -v "#" $data/cleanGenotype/$label.pvar | awk '{print $3,"\t",$1,"\t",$2}' > $wd/$jobPre.tmp/$label.snpInfo.tsv
grep -v "#" $data/cleanGenotype/$label.pvar | awk '{print $3}' > $wd/$jobPre.tmp/$label.snp.list
cat $cohortList | while read cohort
do
       grep -v "#" $cohortCleanGtDir/$cohort.geno0.9.maf0.05.snpN1000.pvar | awk '{print $3,"\t",$1,"\t",$2}' > $wd/$jobPre.tmp/$cohort.geno0.9.maf0.05.snpN1000.snpInfo.tsv
       grep -v "#" $cohortCleanGtDir/$cohort.geno0.9.maf0.05.snpN1000.pvar | awk '{print $3}' > $wd/$jobPre.tmp/$cohort.geno0.9.maf0.05.snpN1000.snp.list
done

# Make plink set file
mkdir -p $wd/$jobPre.res

# Gene set
$Rscript $bin/makeGeneSet.R $wd/$jobPre.tmp/UHGG_909species.geneInfo.tsv $wd/$jobPre.tmp/$label.snp.list $wd/$jobPre.tmp/$label.snpInfo.tsv $wd/$jobPre.res $label.gene
cat $cohortList | while read cohort
do
        $Rscript $bin/makeGeneSet.R $wd/$jobPre.tmp/UHGG_909species.geneInfo.tsv $wd/$jobPre.tmp/$cohort.geno0.9.maf0.05.snpN1000.snp.list $wd/$jobPre.tmp/$cohort.geno0.9.maf0.05.snpN1000.snpInfo.tsv $wd/$jobPre.res $cohort.geno0.9.maf0.05.snpN1000.gene
done

# Function set
$Rscript $bin/makeFunctionSet.R $geneRangeDir/UHGG_909species.PANTHER.list.tsv $wd/$jobPre.res/$label.gene.RData $wd/$jobPre.res $label.PANTHER
$Rscript $bin/makeFunctionSet.R $geneRangeDir/UHGG_909species.Go.list.tsv $wd/$jobPre.res/$label.gene.RData $wd/$jobPre.res $label.Go

cat $cohortList | while read cohort
do
       $Rscript $bin/makeFunctionSet.R $geneRangeDir/UHGG_909species.PANTHER.list.tsv $wd/$jobPre.res/$cohort.geno0.9.maf0.05.snpN1000.gene.RData $wd/$jobPre.res $cohort.geno0.9.maf0.05.snpN1000.PANTHER
       $Rscript $bin/makeFunctionSet.R $geneRangeDir/UHGG_909species.Go.list.tsv $wd/$jobPre.res/$cohort.geno0.9.maf0.05.snpN1000.gene.RData $wd/$jobPre.res $cohort.geno0.9.maf0.05.snpN1000.Go
done
