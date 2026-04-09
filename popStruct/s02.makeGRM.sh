Rscript=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/opt/miniforge3/envs/R/bin/Rscript
gcta=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/software/gcta-1.94.1-linux-kernel-3-x86_64/gcta-1.94.1

wd=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNV_MWAS/popStruct
data=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNV_MWAS/data
bin=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNV_MWAS/bin
jobPre=s02.makeGRM
distDir=$wd/s01.pca.res
taxList=$data/speciesList/dmp.lld1.lld2.300ob.500fg.ibd.tzfg.geno0.9.maf0.05.snpN1000.species.list
sampleCohort=$data/cohortList/sampleCohorts.tsv
speInfo=$data/info/GT_Pro.909species.info.tsv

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
        echo "#SBATCH --mem=10gb" >> $oo
        echo "#SBATCH --time=5:00:00" >> $oo
        echo "#SBATCH --cpus-per-task=1" >> $oo
        echo "#SBATCH --constraint=\"tmp01\"" >> $oo
        echo "#SBATCH --export=NONE" >> $oo
        echo "#SBATCH --get-user-env=L" >> $oo

	echo "source activate /groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/opt/miniforge3/envs/R" >> $oo

	if [ ! -d $wd/$jobPre.res/$tax ]; then
		echo "mkdir -p $wd/$jobPre.res/$tax" >> $oo
	fi

#       >> step 1: making GRM <<
	if [ ! -f $wd/$jobPre.res/$tax/$tax.grm.gz ]; then
	        echo "echo Step 1 - making GRM started on \`date\`"  >> $oo
		echo "$Rscript $bin/makeGRM.v2.0.R $distDir/$tax/$tax.distance.RData $distDir/$tax/$tax.N.RData $wd/$jobPre.res/$tax $tax"  >> $oo
		echo "gzip -c $wd/$jobPre.res/$tax/$tax.grm > $wd/$jobPre.res/$tax/$tax.grm.gz" >> $oo
		echo "$gcta --grm-gz $wd/$jobPre.res/$tax/$tax --make-grm --out $wd/$jobPre.res/$tax/$tax" >> $oo
		echo "$gcta --grm $wd/$jobPre.res/$tax/$tax --make-bK-sparse 0 --out $wd/$jobPre.res/$tax/$tax" >> $oo
		echo "echo Step 1 - making GRM finished on \`date\`"  >> $oo
	fi

#       >> step 2: removing intermediate files <<
	echo "echo Step 2 - Removing intermediate files started on \`date\`" >> $oo
	echo "rm -rf $wd/$jobPre.res/$tax/$label.$tax.indep.raw" >> $oo
	echo "echo Step 2 - Removing intermediate files finished on \`date\`" >> $oo
done


