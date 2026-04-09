plink=/groups/umcg-tifn/tmp01/users/umcg-dwang/software/plink1.9/plink
plink2=/groups/umcg-tifn/tmp01/users/umcg-dwang/software/plink2/plink2
tabix=/groups/umcg-tifn/tmp01/users/umcg-dwang/opt/Anaconda3/bin/tabix

wd=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNP/qc
data=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNP/data
jobPre=s00.filteringPerCohort
rawVcf=$data/rawGenotype/7cohorts.9datasets.base1.vcf.gz # dmp.lld1.lld2.300ob.500fg.ibd.base0.vcf.gz
label=dmp.lld1.lld2.300ob.500fg.ibd.tzfg.base1
cohortList=$data/cohortList/cohorts
geno=0.9
maf=0.05
snpN=1000

# VCF to plink
$plink2 --allow-extra-chr --vcf $rawVcf --out $data/rawGenotype/$lab

# Base-0 to Base-1
grep "#" $data/rawGenotype/$label.base0.pvar > $data/rawGenotype/$label.base0.pvar.header
awk -F'\t' 'BEGIN { OFS="\t" } {if ($1~/\#/){}else{$2+=1;$3=$1"_"$2};print $0}' $data/rawGenotype/$label.base0.pvar > $data/rawGenotype/$label.base1.pvar
cp $data/rawGenotype/$label.base0.psam $data/rawGenotype/$label.base1.psam
cp $data/rawGenotype/$label.base0.pgen $data/rawGenotype/$label.base1.pgen

# Summary before filtering
mkdir -p $wd/$jobPre.res
$plink2 --pfile $data/rawGenotype/$label --allow-extra-chr --missing scols=nmiss,nmisshh,hethap,nobs,fmiss,fmisshh vcols=chrom,pos,ref,alt,nmiss,nmisshh,hethap,nobs,fmiss,fmisshh,fhethap --out $wd/$jobPre.res/$label # missing rate
$plink2 --pfile $data/rawGenotype/$label --allow-extra-chr --freq cols=chrom,pos,ref,alt1,reffreq,alt1freq,nobs --out $wd/$jobPre.res/$label # allele frequency
$plink2 --pfile $data/rawGenotype/$label --allow-extra-chr --geno-counts cols=chrom,pos,ref,alt1,homref,refalt1,homalt1,hapref,hapalt1,missing,nobs --out $wd/$jobPre.res/$label # missing rate


# Split by cohort
cat $cohortList | while read cohort
do
	$plink2 --pfile $data/rawGenotype/$label --allow-extra-chr --keep $data/cohortList/$cohort.list --make-pgen --out $wd/$jobPre.res/$cohort
done

# extract not all-missing SNPs per cohort, and summary before filtering by cohort
cat $cohortList | while read cohort
do
	plink2 --allow-extra-chr --pfile $wd/$jobPre.res/$cohort --geno 0.99999 --missing scols=nmiss,nmisshh,hethap,nobs,fmiss,fmisshh vcols=chrom,pos,ref,alt,nmiss,nmisshh,hethap,nobs,fmiss,fmisshh,fhethap --out $wd/$jobPre.res/$cohort.pre
	awk '{if($10<1){print $3}}' $wd/$jobPre.res/$cohort.pre.vmiss > $wd/$jobPre.res/$cohort.vlist
	plink2 --allow-extra-chr --pfile $wd/$jobPre.res/$cohort --extract $wd/$jobPre.res/$cohort.vlist --missing scols=nmiss,nmisshh,hethap,nobs,fmiss,fmisshh vcols=chrom,pos,ref,alt,nmiss,nmisshh,hethap,nobs,fmiss,fmisshh,fhethap --out $wd/$jobPre.res/$cohort
	plink2 --allow-extra-chr --pfile $wd/$jobPre.res/$cohort --extract $wd/$jobPre.res/$cohort.vlist --freq cols=chrom,pos,ref,alt1,reffreq,alt1freq,nobs --out $wd/$jobPre.res/$cohort
	plink2 --allow-extra-chr --pfile $wd/$jobPre.res/$cohort --extract $wd/$jobPre.res/$cohort.vlist --geno-counts cols=chrom,pos,ref,alt1,homref,refalt1,homalt1,hapref,hapalt1,missing,nobs --out $wd/$jobPre.res/$cohort
done

#### Filtering 1st round
# Filter out SNPs per cohort
cat $cohortList | while read cohort
do
	$plink2 --pfile $wd/$jobPre.res/$cohort           --allow-extra-chr --geno $geno      --make-pgen --out $wd/$jobPre.res/$cohort.geno$geno
	$plink2 --pfile $wd/$jobPre.res/$cohort.geno$geno --allow-extra-chr --maf  $maf minor --make-pgen --out $wd/$jobPre.res/$cohort.geno$geno.maf$maf
	echo $wd/$jobPre.res/$cohort.geno$geno.maf$maf >> $wd/$jobPre.res/$label.pfile.list
done

# Summary after filtering
cat $cohortList | while read cohort
do
	$plink2 --pfile $wd/$jobPre.res/$cohort.geno$geno.maf$maf --allow-extra-chr --missing scols=nmiss,nmisshh,hethap,nobs,fmiss,fmisshh vcols=chrom,pos,ref,alt,nmiss,nmisshh,hethap,nobs,fmiss,fmisshh,fhethap --out $wd/$jobPre.res/$cohort.geno$geno.maf$maf
	$plink2 --pfile $wd/$jobPre.res/$cohort.geno$geno.maf$maf --allow-extra-chr --freq cols=chrom,pos,ref,alt1,reffreq,alt1freq,nobs --out $wd/$jobPre.res/$cohort.geno$geno.maf$maf
	$plink2 --pfile $wd/$jobPre.res/$cohort.geno$geno.maf$maf --allow-extra-chr --geno-counts cols=chrom,pos,ref,alt1,homref,refalt1,homalt1,hapref,hapalt1,missing,nobs --out $wd/$jobPre.res/$cohort.geno$geno.maf$maf
done

#### Filtering 2rd round
cat $cohortList | while read cohort
do
 	keepChr="$(grep -v '#' $wd/$jobPre.res/$cohort.geno$geno.maf$maf.pvar|awk '{print $1}'|uniq -c|awk 'BEGIN{FS=" ";OFS="\t"}{$1=$1;print}'|awk '{if($1>$snpN){print $2}}'|sed '/^$/d'|awk 'BEGIN { ORS = ","} { print }' |sed 's/.$//')"
 	keepChr=$(grep -v '#' $wd/$jobPre.res/$cohort.geno$geno.maf$maf.pvar|awk '{print $1}'|uniq -c|awk 'BEGIN{FS=" ";OFS="\t"}{if($1>1000){print $2}}'|sed '/^$/d'|awk 'BEGIN { ORS = ","} { print }' |sed 's/.$//')
	echo "$cohort $keepChr "
	$plink2 --allow-extra-chr --pfile $wd/$jobPre.res/$cohort.geno$geno.maf$maf --chr $keepChr --make-pgen --out $wd/$jobPre.res/$cohort.geno$geno.maf$maf.snpN$snpN
 	echo $wd/$jobPre.res/$cohort.geno$geno.maf$maf.snpN$snpN >> $wd/$jobPre.res/$label.geno$geno.maf$maf.snpN$snpN.pfile.list
done

cat $cohortList | while read cohort
do
	plink2 --allow-extra-chr --pfile $wd/$jobPre.res/$cohort.geno$geno.maf$maf.snpN$snpN --missing scols=nmiss,nmisshh,hethap,nobs,fmiss,fmisshh vcols=chrom,pos,ref,alt,nmiss,nmisshh,hethap,nobs,fmiss,fmisshh,fhethap --out $wd/$jobPre.res/$cohort.geno$geno.maf$maf.snpN$snpN
	plink2 --allow-extra-chr --pfile $wd/$jobPre.res/$cohort.geno$geno.maf$maf.snpN$snpN --freq cols=chrom,pos,ref,alt1,reffreq,alt1freq,nobs --out $wd/$jobPre.res/$cohort.geno$geno.maf$maf.snpN$snpN
	plink2 --allow-extra-chr --pfile $wd/$jobPre.res/$cohort.geno$geno.maf$maf.snpN$snpN --geno-counts cols=chrom,pos,ref,alt1,homref,refalt1,homalt1,hapref,hapalt1,missing,nobs --out $wd/$jobPre.res/$cohort.geno$geno.maf$maf.snpN$snpN
done

# Merge all cohorts
$plink2 --pmerge-list $wd/$jobPre.res/$label.pfile.list --allow-extra-chr --make-pgen --out $wd/$jobPre.res/$label.perCohort.geno$geno.maf$maf.snpN$snpN

