wd=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNV_MWAS/mwas
scratch=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNV_MWAS/mwas
data=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNV_MWAS/data

jobPre=s02.summMwas
cohortPhen=$data/phenotype/phenCohort.tsv
gwasDir=$wd/s01.mwas.res
cohortList=$data/cohortList/cohorts

mkdir -p $scratch/$jobPre.res

# Get combined summary table of MWAS results
cat $cohortList | while read line
do
	cohort=$line
	for i in $gwasDir/$cohort/*/*/EMMAX/*.EMMAX.summ.tsv; do cat $i >> $wd/$jobPre.res/$cohort.EMMAX.summ.tsv.raw; #done
	head -1 $wd/$jobPre.res/$cohort.EMMAX.summ.tsv.raw     > $wd/$jobPre.res/$cohort.EMMAX.summ.tsv.head
	grep -v Parameter $wd/$jobPre.res/$cohort.EMMAX.summ.tsv.raw > $wd/$jobPre.res/$cohort.EMMAX.summ.tsv.body
	cat $wd/$jobPre.res/$cohort.EMMAX.summ.tsv.head $wd/$jobPre.res/$cohort.EMMAX.summ.tsv.body > $wd/$jobPre.res/$cohort.EMMAX.summ.tsv

	for i in $gwasDir/$cohort/*/*/GCTA/*.GCTA.summ.tsv; do cat $i >> $wd/$jobPre.res/$cohort.GCTA.summ.tsv.raw; done
	head -1 $wd/$jobPre.res/$cohort.GCTA.summ.tsv.raw     > $wd/$jobPre.res/$cohort.GCTA.summ.tsv.head
	grep -v Parameter $wd/$jobPre.res/$cohort.GCTA.summ.tsv.raw > $wd/$jobPre.res/$cohort.GCTA.summ.tsv.body
	cat $wd/$jobPre.res/$cohort.GCTA.summ.tsv.head $wd/$jobPre.res/$cohort.GCTA.summ.tsv.body > $wd/$jobPre.res/$cohort.GCTA.summ.tsv

	for i in $gwasDir/$cohort/*/*/Regenie/*.Regenie.summ.tsv; do cat $i >> $wd/$jobPre.res/$cohort.Regenie.summ.tsv.raw; done
	head -1 $wd/$jobPre.res/$cohort.Regenie.summ.tsv.raw     > $wd/$jobPre.res/$cohort.Regenie.summ.tsv.head
	grep -v Parameter $wd/$jobPre.res/$cohort.Regenie.summ.tsv.raw > $wd/$jobPre.res/$cohort.Regenie.summ.tsv.body
	cat $wd/$jobPre.res/$cohort.Regenie.summ.tsv.head $wd/$jobPre.res/$cohort.Regenie.summ.tsv.body > $wd/$jobPre.res/$cohort.Regenie.summ.tsv
	rm $wd/$jobPre.res/*.summ.tsv.raw $wd/$jobPre.res/*.summ.tsv.head $wd/$jobPre.res/*.summ.tsv.body
done


mkdir -p $scratch/$jobPre.res/all

cat $wd/$jobPre.res/*.EMMAX.summ.tsv > $wd/$jobPre.res/all/EMMAX.summ.tsv.raw
head -1 $wd/$jobPre.res/all/EMMAX.summ.tsv.raw > $wd/$jobPre.res/all/EMMAX.summ.tsv.head
grep -v Parameter $wd/$jobPre.res/all/EMMAX.summ.tsv.raw > $wd/$jobPre.res/all/EMMAX.summ.tsv.body
cat $wd/$jobPre.res/all/EMMAX.summ.tsv.head $wd/$jobPre.res/all/EMMAX.summ.tsv.body > $wd/$jobPre.res/all/EMMAX.summ.tsv

cat $wd/$jobPre.res/*.GCTA.summ.tsv > $wd/$jobPre.res/all/GCTA.summ.tsv.raw
head -1 $wd/$jobPre.res/all/GCTA.summ.tsv.raw > $wd/$jobPre.res/all/GCTA.summ.tsv.head
grep -v Parameter $wd/$jobPre.res/all/GCTA.summ.tsv.raw > $wd/$jobPre.res/all/GCTA.summ.tsv.body
cat $wd/$jobPre.res/all/GCTA.summ.tsv.head $wd/$jobPre.res/all/GCTA.summ.tsv.body > $wd/$jobPre.res/all/GCTA.summ.tsv

cat $wd/$jobPre.res/*.Regenie.summ.tsv > $wd/$jobPre.res/all/Regenie.summ.tsv.raw
head -1 $wd/$jobPre.res/all/Regenie.summ.tsv.raw > $wd/$jobPre.res/all/Regenie.summ.tsv.head
grep -v Parameter $wd/$jobPre.res/all/Regenie.summ.tsv.raw > $wd/$jobPre.res/all/Regenie.summ.tsv.body
cat $wd/$jobPre.res/all/Regenie.summ.tsv.head $wd/$jobPre.res/all/Regenie.summ.tsv.body > $wd/$jobPre.res/all/Regenie.summ.tsv

rm $wd/$jobPre.res/all/*.raw $wd/$jobPre.res/all/*.head $wd/$jobPre.res/all/*.body
