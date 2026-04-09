plink=/groups/umcg-tifn/tmp01/users/umcg-dwang/software/plink1.9/plink
plink2=/groups/umcg-tifn/tmp01/users/umcg-dwang/software/plink2/plink2
Rscript=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/opt/miniforge3/envs/R/bin/Rscript
REnv=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/opt/miniforge3/envs/R

wd=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNV_MWAS/popStruct
data=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNV_MWAS/data
bin=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNV_MWAS/bin
jobPre=s01.pca
inVcf=$data/cleanGenotype/dmp.lld1.lld2.300ob.500fg.ibd.tzfg.base1.perCohort.geno0.9.maf0.05.snpN1000.fullInfo.vcf.gz
label=dmp.lld1.lld2.300ob.500fg.ibd.tzfg
taxList=$data/speciesList/dmp.lld1.lld2.300ob.500fg.ibd.tzfg.geno0.9.maf0.05.snpN1000.species.list
sampleCohort=$data/cohortList/sampleCohorts.tsv
sampleList=$data/cohortList/dmp.lld1.lld2.300ob.500fg.ibd.tzfg.list
speInfo=$data/info/GT_Pro.909species.info.v2.0.tsv

mkdir -p $wd/$jobPre.sbatch
mkdir -p $wd/$jobPre.res

cat $taxList | while read line
do
	tax=$line
	oo="$wd/$jobPre.sbatch/$jobPre.$tax.sh"
	if [ -f $oo ]; then
		rm $oo
	fi

	echo "#!/bin/bash" >> $oo
        echo "#SBATCH --job-name=$jobPre.$tax" >> $oo
        echo "#SBATCH --error=$jobPre.$tax.err" >> $oo
        echo "#SBATCH --output=$jobPre.$tax.out" >> $oo
        echo "#SBATCH --mem=50gb" >> $oo
        echo "#SBATCH --time=20:00:00" >> $oo
        echo "#SBATCH --cpus-per-task=4" >> $oo
        echo "#SBATCH --constraint=\"tmp01\"" >> $oo
        echo "#SBATCH --export=NONE" >> $oo
        echo "#SBATCH --get-user-env=L60" >> $oo

	if [ ! -d $wd/$jobPre.res/$tax ]; then
		echo "mkdir -p $wd/$jobPre.res/$tax" >> $oo
	fi

	echo "source activate $REnv" >> $oo
	echo "module load BCFtools/1.17-GCCcore-11.3.0" >> $oo

#	>> step 1: Prepare table <<
	# subset
	echo "bcftools view -r $tax -S $sampleList $inVcf -Oz -o $wd/$jobPre.res/$tax/$tax.vcf.gz" >> $oo
	# dosage table
	echo "bcftools query -H -f '%CHROM\_%POS[\t%DS]\n' $wd/$jobPre.res/$tax/$tax.vcf.gz -o $wd/$jobPre.res/$tax/$tax.DS.tsv" >> $oo
	# Reformat
	echo "$Rscript $bin/reformatBcftoolQuery.v1.0.R $wd/$jobPre.res/$tax/$tax.DS.tsv $wd/$jobPre.res/$tax $tax.DS" >> $oo

#       >> step 1: PCoA <<
	if [ ! -f $wd/$jobPre.res/$tax/$label.$tax.indep.PCs.tsv ]; then
	        echo "echo Step 1 - PCA started on \`date\`" >> $oo
		echo "$Rscript $bin/SNP_PCA.v5.0.R $wd/$jobPre.res/$tax/$tax.DS.reformat.tsv 1000 $wd/$jobPre.res/$tax $tax" >> $oo
		echo "$Rscript $bin/PCA_visualization.v2.0.R $wd/$jobPre.res/$tax/$tax.PCs.tsv $wd/$jobPre.res/$tax/$tax.Eigs.tsv $sampleCohort $speInfo $tax $wd/$jobPre.res/$tax $tax" >> $oo
		echo "echo Step 1 - PCA finished on \`date\`" >> $oo
	fi

#       >> step 2: removing intermediate files <<
	echo "echo Step 2 - Removing intermediate files started on \`date\`" >> $oo
	echo "rm -rf $wd/$jobPre.res/$tax/$tax.vcf.gz $wd/$jobPre.res/$tax/$tax.DS.tsv $wd/$jobPre.res/$tax/$tax.DS.reformat.tsv" >> $oo
	echo "echo Step 2 - Removing intermediate files finished on \`date\`" >> $oo
done


