wd=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNV_MWAS/prepareMWAS
prepareDir=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNV_MWAS/prepareMWAS/s01.prepareGenotype.res
data=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNV_MWAS/data
jobPre=s02.snvList

mkdir -p $wd/$jobPre.res
cat $data/cohortList/cohorts|while read line
do
        cohort=$line
        cat $prepareDir/$cohort/*/*snv.list > $wd/$jobPre.res/$cohort.snv.list
done

