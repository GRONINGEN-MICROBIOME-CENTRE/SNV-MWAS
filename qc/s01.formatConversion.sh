plink2=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/software/plink2/plink2
tabix=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/opt/bin/tabix
gatk=/groups/umcg-tifn/tmp01/users/umcg-dwang/software/GATK/gatk-4.2.4.1/gatk

wd=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNP/qc
data=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNP/data
jobPre=s01.formatConversion
label=dmp.lld1.lld2.300ob.500fg.ibd.tzfg.base1.perCohort.geno0.9.maf0.05.snpN1000
rawVcf=$data/rawGenotype/7cohorts.9datasets.base1.vcf.gz
cohortList=$data/cohortList/cohorts

# Get filtered VCF file with full information
mkdir -p $wd/$jobPre.sbatch
mkdir -p $wd/$jobPre.tmp
mkdir -p $wd/$jobPre.res
mkdir -p $wd/$jobPre.res/vcf
mkdir -p $wd/$jobPre.res/bfile

cat $data/cohortList/cohorts | while read cohort
do
	oo="$wd/$jobPre.sbatch/$jobPre.$cohort.sh"
    echo "#!/bin/bash" > $oo
    echo "#SBATCH --job-name=$jobPre.$cohort" >> $oo
    echo "#SBATCH --error=$jobPre.$cohort.err" >> $oo
    echo "#SBATCH --output=$jobPre.$cohort.out" >> $oo
    echo "#SBATCH --mem=5gb" >> $oo
    echo "#SBATCH --time=72:00:00" >> $oo
    echo "#SBATCH --cpus-per-task=1" >> $oo
    echo "#SBATCH --export=NONE" >> $oo
    echo "#SBATCH --get-user-env=L" >> $oo

    echo "grep -v \"#\" $data/cleanGenotype/$cohort.geno0.9.maf0.05.snpN1000.pvar | awk '{print \$3}' > $wd/$jobPre.tmp/$cohort.geno0.9.maf0.05.snpN1000.snplist" >> $oo
    echo "vcftools --gzvcf $rawVcf --snps $wd/$jobPre.tmp/$cohort.geno0.9.maf0.05.snpN1000.snplist --keep $data/cohortList/$cohort.list --recode --recode-INFO-all --out $wd/$jobPre.tmp/$cohort.geno0.9.maf0.05.snpN1000.fullInfo" >> $oo
    echo "bgzip -c $wd/$jobPre.tmp/$cohort.geno0.9.maf0.05.snpN1000.fullInfo.recode.vcf > $wd/$jobPre.res/vcf/$cohort.geno0.9.maf0.05.snpN1000.fullInfo.vcf.gz" >> $oo
    echo "$tabix -p vcf $wd/$jobPre.res/vcf/$cohort.geno0.9.maf0.05.snpN1000.fullInfo.vcf.gz" >> $oo
    echo "$gatk IndexFeatureFile -I $wd/$jobPre.res/vcf/$cohort.geno0.9.maf0.05.snpN1000.fullInfo.vcf.gz" >> $oo
done

cat $data/cohortList/cohorts | while read cohort
do
	/groups/umcg-tifn/tmp01/users/umcg-dwang/software/plink2/plink2 --allow-extra-chr --pfile /groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNP/qc/s00.filteringPerCohort.res/$cohort.geno0.9.maf0.05.snpN1000 --make-bed --out $wd/$jobPre.res/bfile/$cohort.geno0.9.maf0.05.snpN1000
done

for i in $wd/$jobPre.res/vcf/*.geno0.9.maf0.05.snpN1000.fullInfo.vcf.gz;do echo $i;done > $wd/$jobPre.tmp/filtered.fullInfo.vcf.list

oo="$wd/$jobPre.sbatch/$jobPre.merge.sh"
echo "#!/bin/bash" > $oo
echo "#SBATCH --job-name=$jobPre.merge" >> $oo
echo "#SBATCH --error=$jobPre.merge.err" >> $oo
echo "#SBATCH --output=$jobPre.merge.out" >> $oo
echo "#SBATCH --mem=20gb" >> $oo
echo "#SBATCH --time=20:00:00" >> $oo
echo "#SBATCH --cpus-per-task=8" >> $oo
echo "#SBATCH --export=NONE" >> $oo
echo "#SBATCH --get-user-env=L" >> $oo

echo "module load BCFtools/1.16-GCCcore-7.3.0" >> $oo
echo "bcftools merge -Oz -Fx -l $wd/$jobPre.tmp/filtered.fullInfo.vcf.list --threads 8 > $wd/$jobPre.res/vcf/$label.fullInfo.vcf.gz" >> $oo
echo "$tabix -p vcf $wd/$jobPre.res/vcf/$label.fullInfo.vcf.gz" >> $oo
echo "$gatk IndexFeatureFile -I $wd/$jobPre.res/vcf/$label.fullInfo.vcf.gz" >> $oo

inVcf=$wd/$jobPre.res/vcf/$label.fullInfo.vcf.gz

# VCF to plink2 pfile
$plink2 --allow-extra-chr --vcf $inVcf --out $wd/$jobPre.res/$label

# VCF to plink bfile
$plink2 --allow-extra-chr --pfile $wd/$jobPre.res/$label --make-bed --out $wd/$jobPre.res/$label

# Summary of whole dataset
$plink2 --pfile $wd/$jobPre.res/$label --allow-extra-chr --missing scols=nmiss,nmisshh,hethap,nobs,fmiss,fmisshh vcols=chrom,pos,ref,alt,nmiss,nmisshh,hethap,nobs,fmiss,fmisshh,fhethap --out $wd/$jobPre.res/$label # missing rate
$plink2 --pfile $wd/$jobPre.res/$label --allow-extra-chr --freq cols=chrom,pos,ref,alt1,reffreq,alt1freq,nobs --out $wd/$jobPre.res/$label # allele frequency
$plink2 --pfile $wd/$jobPre.res/$label --allow-extra-chr --geno-counts cols=chrom,pos,ref,alt1,homref,refalt1,homalt1,hapref,hapalt1,missing,nobs --out $wd/$jobPre.res/$label # missing rate
