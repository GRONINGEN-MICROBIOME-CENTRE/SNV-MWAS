plink=/groups/umcg-tifn/tmp01/users/umcg-dwang/software/plink1.9/plink
plink2=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/software/plink2/plink2
tabix=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/opt/bin/tabix

wd=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNP/qc
data=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNP/data
jobPre=s02.summary
rawVcf=$data/rawGenotype/7cohorts.9datasets.base1.vcf.gz
rawPfile=$data/rawGenotype/dmp.lld1.lld2.300ob.500fg.ibd.tzfg.base1
# inPfile=$data/cleanGenotype/dmp.lld1.lld2.300ob.500fg.ibd.perCohort.geno0.9.maf0.05.snpN1000
label=dmp.lld1.lld2.300ob.500fg.ibd.tzfg
cohortList=$data/cohortList/cohorts
# taxList=$wd/$jobPre.res/$label.list
geno=0.9
maf=0.05
snpN=1000

mkdir -p $wd/$jobPre.res

## Get list of species detected with SNPs
mkdir -p $wd/$jobPre.res/rawSnpSpecies
grep -v "#" $rawPfile.pvar | awk '{print $1}'|sort|uniq > $wd/$jobPre.res/rawSnpSpecies/$label.species.list # All cohorts
cat $cohortList | while read cohort # Per cohort
do
	sed "s#_.*##g" $wd/s00.filteringPerCohort.res/$cohort.vlist|sort|uniq > $wd/$jobPre.res/rawSnpSpecies/$cohort.species.list
done

## Count raw SNP number per species per cohort
mkdir -p $wd/$jobPre.res/rawSnpN
grep -v "#" $rawPfile.pvar | awk '{print $1}'|sort|uniq -c|awk 'BEGIN{FS=" ";OFS="\t"}{$1=$1;print}' > $wd/$jobPre.res/rawSnpN/$label.SNP.N.txt # All cohorts
cat $cohortList | while read cohort # Per cohort
do
	sed "s#_.*##g" $wd/s00.filteringPerCohort.res/$cohort.vlist|sort|uniq -c|awk 'BEGIN{FS=" ";OFS="\t"}{$1=$1;print}' > $wd/$jobPre.res/rawSnpN/$cohort.SNP.N.txt
done


## Count common SNP number per species per cohort (before selection)
mkdir -p $wd/$jobPre.res/commonSnpNbs
cat $wd/s00.filteringPerCohort.res/*.geno$geno.maf$maf.pvar| grep -v "#" |awk '{print $3}'|sort|uniq|sed "s#_.*##g"|sort|uniq -c|awk 'BEGIN{FS=" ";OFS="\t"}{$1=$1;print}' > $wd/$jobPre.res/commonSnpNbs/$label.perCohort.geno$geno.maf$maf.commonSNP.N.txt # All cohorts
cat $cohortList | while read cohort # Per cohort
do
	grep -v "#" $wd/s00.filteringPerCohort.res/$cohort.geno$geno.maf$maf.pvar | awk '{print $1}'|sort|uniq -c|awk 'BEGIN{FS=" ";OFS="\t"}{$1=$1;print}' > $wd/$jobPre.res/commonSnpNbs/$cohort.geno$geno.maf$maf.commonSNP.N.txt
done


## Get list of selected species
grep -v "#" $inPfile.pvar |awk '{print $1}'|sort|uniq > $taxList
keepChr=$(cat $taxList| sed '/^$/d'|awk 'BEGIN { ORS = ","} { print }' |sed 's/.$//')
## Extract selected species
$plink2 --allow-extra-chr --pfile $rawPfile --chr $keepChr --make-pgen --out $wd/$jobPre.res/$label.snpN$snpN

## Count common SNP number of selected species per cohort
mkdir -p $wd/$jobPre.res/commonSnpN
grep -v "#" $data/cleanGenotype/$label.base1.perCohort.geno$geno.maf$maf.snpN$snpN.pvar |awk '{print $1}'|sort|uniq -c|awk 'BEGIN{FS=" ";OFS="\t"}{$1=$1;print}' > $wd/$jobPre.res/commonSnpN/$label.base1.perCohort.geno$geno.maf$maf.snpN$snpN.commonSNP.N.txt
cat $cohortList | while read cohort
do
	grep -v "#" $wd/s00.filteringPerCohort.res/$cohort.geno$geno.maf$maf.snpN$snpN.pvar|awk '{print $1}'|sort|uniq -c|awk 'BEGIN{FS=" ";OFS="\t"}{$1=$1;print}' > $wd/$jobPre.res/commonSnpN/$cohort.geno$geno.maf$maf.snpN$snpN.commonSNP.N.txt
done

## Get common SNP list of each cohrot
mkdir -p $wd/$jobPre.res/commonSnp
grep -v "#" $data/cleanGenotype/$label.base1.perCohort.geno$geno.maf$maf.snpN$snpN.pvar |awk '{print $3}' > $wd/$jobPre.res/commonSnp/$label.base1.perCohort.geno$geno.maf$maf.snpN$snpN.commonSNP.list
cat $cohortList | while read cohort # Per cohort
do
	grep -v "#" $data/cleanGenotype/$cohort.geno$geno.maf$maf.snpN$snpN.pvar |awk '{print $3}' > $wd/$jobPre.res/commonSnp/$cohort.geno$geno.maf$maf.snpN$snpN.commonSNP.list
done

