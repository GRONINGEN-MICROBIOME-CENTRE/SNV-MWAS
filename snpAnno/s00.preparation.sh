wd=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNV_MWAS/snpAnno
data=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNP/data
inVcf=$data/rawGenotype/7cohorts.9datasets.base1.vcf.gz

## Use 1-based genotype file
mkdir -p $wd/input
zcat $inVcf | awk -F'\t' 'BEGIN{OFS="\t"} {print $1,$2,$3,$4,$5,$6,$7,$8,$9,$10,$11}'|gzip > $wd/input/7cohorts.9datasets.2samples.vcf.gz

