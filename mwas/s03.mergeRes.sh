wd=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNV_MWAS/mwas
#scratch=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNV_MWAS/mwas
#data=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNV_MWAS/data

jobPre=s03.mergeRes
cohortPhen=$wd/s02.summMwas.res/mwasSumm.qc.list.tsv
mwasSummQc=$wd/s02.summMwas.res/mwasSumm.qc.tsv
gwasDir=$wd/s01.mwas.res

# mkdir -p $wd/$jobPre.sbatch
mkdir -p $wd/$jobPre.res

grep -v Phenotype $cohortPhen| cat | while read line0
do
	IFS=$'\t' read -r -a array0 <<< "$line0"
        cohort=${array0[0]}
        phen=${array0[1]}
	tool=${array0[2]}

        oo="$wd/$jobPre.sbatch/$cohort/$jobPre.$cohort.$phen.sh"
        if [ -f $oo ]; then
                rm $oo
        fi

	mkdir -p $wd/$jobPre.res/$cohort
	awk -F"\t" -v v1=$cohort -v v2=$phen -v v3=$tool '{OFS=FS}{if($1 == v1 && $3 == v2 && $20 == v3){print $0}}' $mwasSummQc|awk -F"\t" '{OFS=FS}{printf "s01.mwas.res/%s/%s/%s/%s/%s.%s.%s.%s.mwas ", $1, $2, $3, $20, $1, $2, $3, $20}'|xargs cat > $wd/$jobPre.res/$cohort/$cohort.$phen.$tool.mwas.raw
	head -1 $wd/$jobPre.res/$cohort/$cohort.$phen.$tool.mwas.raw > $wd/$jobPre.res/$cohort/$cohort.$phen.$tool.mwas.head
	grep -v Algorithm $wd/$jobPre.res/$cohort/$cohort.$phen.$tool.mwas.raw > $wd/$jobPre.res/$cohort/$cohort.$phen.$tool.mwas.body
	cat $wd/$jobPre.res/$cohort/$cohort.$phen.$tool.mwas.head $wd/$jobPre.res/$cohort/$cohort.$phen.$tool.mwas.body > $wd/$jobPre.res/$cohort/$cohort.$phen.$tool.mwas
	rm $wd/$jobPre.res/$cohort/$cohort.$phen.$tool.mwas.raw $wd/$jobPre.res/$cohort/$cohort.$phen.$tool.mwas.head $wd/$jobPre.res/$cohort/$cohort.$phen.$tool.mwas.body
done


