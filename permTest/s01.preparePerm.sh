plink=/scratch/p290416/software/software/plink1.9/plink
plink2=/scratch/p290416/software/plink2/plink2
Rscript=/scratch/p290416/opt/miniforge3/envs/R/bin/Rscript
emmax=/scratch/p290416/software/software/emmax-intel64
gcta=/scratch/p290416/software/software/gcta-1.94.1-linux-kernel-3-x86_64/gcta-1.94.1
csvtk=/scratch/p290416/opt/miniforge3/envs/misc/bin/csvtk
bgenix=/scratch/p290416/opt/miniforge3/envs/misc/bin/bgenix
python=/scratch/p290416/opt/miniforge3/bin/python
rEnv=/scratch/p290416/opt/miniforge3/envs/R
miscEnv=/scratch/p290416/opt/miniforge3/envs/misc

wd=/scratch/p290416/project/SNV_MWAS/permTest
data=/scratch/p290416/project/SNV_MWAS/data
bin=/scratch/p290416/project/SNV_MWAS/bin
grmDir=/scratch/p290416/project/SNV_MWAS/popStruct/s02.makeGRM.res
prepareDir=/scratch/p290416/project/SNV_MWAS/prepareMWAS/s01.prepareGenotype.res
jobPre=s01.preparePerm

inVcf=$data/cleanGenotype/dmp.lld1.lld2.300ob.500fg.ibd.tzfg.base1.perCohort.geno0.9.maf0.05.snpN1000.fullInfo.vcf.gz
snpAnno=/scratch/p290416/project/SNV_MWAS/snpAnno/s03.annoOther.res/reformat/SNV.impact.simple.tsv
speCohort=$wd/input/cohort.spe.tsv
speCohortSnv=$wd/input/cohort.spe.snv.tsv
mafFile=$data/info/MAF.433species.tsv
permN=999

mkdir -p $wd/$jobPre.sbatch
mkdir -p $wd/$jobPre.res

cat $speCohort | while read line0
do
        IFS=$'\t' read -r -a array0 <<< "$line0"
        cohort=${array0[0]}
        spe=${array0[1]}

        mkdir -p $wd/$jobPre.sbatch/$cohort
        oo="$wd/$jobPre.sbatch/$cohort/$jobPre.$cohort.$spe.sh"
        if [ -f $oo ]; then
                rm $oo
        fi

        echo "#!/bin/bash" >> $oo
        echo "#SBATCH --job-name=$jobPre.$cohort.$spe" >> $oo
        echo "#SBATCH --error=$wd/$jobPre.sbatch/$cohort/$jobPre.$cohort.$spe.err" >> $oo
        echo "#SBATCH --output=$wd/$jobPre.sbatch/$cohort/$jobPre.$cohort.$spe.out" >> $oo
        if [ $cohort == 'dmp' ]; then
                echo "#SBATCH --mem=20gb" >> $oo
                echo "#SBATCH --time=23:00:00" >> $oo
        else
                echo "#SBATCH --mem=20gb" >> $oo
                echo "#SBATCH --time=23:00:00" >> $oo
        fi
        echo "#SBATCH --cpus-per-task=1" >> $oo
#        echo "#SBATCH --constraint=\"tmp01\"" >> $oo
        echo "#SBATCH --export=NONE" >> $oo
        echo "#SBATCH --get-user-env=L" >> $oo

        echo "source activate $rEnv" >> $oo
        echo "module load BCFtools/1.15.1-GCC-11.3.0" >> $oo

        echo "echo Species $spe started on \`date\`" >> $oo
        echo "mkdir -p $wd/$jobPre.res/$cohort" >> $oo
        echo "mkdir -p $wd/$jobPre.res/$cohort/$spe" >> $oo
        
#       >> Prepare permutated genotype dataset <<
        echo "grep -v Median_MAF $mafFile | awk '{if(\$9==\"$spe\" && \$2>0.8){print \$8}}' > $wd/$jobPre.res/$cohort/$spe/$spe.oneStrain.sample.list" >> $oo
        echo "grep -Fxf $wd/$jobPre.res/$cohort/$spe/$spe.oneStrain.sample.list $data/cohortList/$cohort.list > $wd/$jobPre.res/$cohort/$spe/$cohort.$spe.oneStrain.sample.list" >> $oo
        echo "grep $cohort $speCohortSnv| grep ${spe}_ | awk '{print \$3}' > $wd/$jobPre.res/$cohort/$spe/$cohort.$spe.permTest.snv.list" >> $oo
	if [ -f $wd/$jobPre.res/$cohort/$spe/$cohort.$spe.geno0.9.maf0.05.vcf.gz ]; then
		rm $wd/$jobPre.res/$cohort/$spe/$cohort.$spe.geno0.9.maf0.05.vcf.gz
	fi
        echo "$python $bin/permVCF.v6.0.py -i $prepareDir/$cohort/$spe/$cohort.$spe.geno0.9.maf0.05.vcf.gz -s $wd/$jobPre.res/$cohort/$spe/$cohort.$spe.permTest.snv.list -n $permN | gzip > $wd/$jobPre.res/$cohort/$spe/$cohort.$spe.geno0.9.maf0.05.vcf.gz" >> $oo
        echo "$plink2 --allow-extra-chr --vcf $wd/$jobPre.res/$cohort/$spe/$cohort.$spe.geno0.9.maf0.05.vcf.gz --make-bed --out $wd/$jobPre.res/$cohort/$spe/$cohort.$spe.geno0.9.maf0.05" >> $oo

#       >> Conversion for EMMAX<<
        echo "mkdir -p $wd/$jobPre.res/$cohort/$spe/EMMAX" >> $oo
        echo "bcftools query -H -f '%ID[\t%AF_ALT]\n' $wd/$jobPre.res/$cohort/$spe/$cohort.$spe.geno0.9.maf0.05.vcf.gz -o $wd/$jobPre.res/$cohort/$spe/EMMAX/$cohort.$spe.geno0.9.maf0.05.AF_ALT.tsv" >> $oo
        echo "$Rscript $bin/af2tped.v1.0.R $wd/$jobPre.res/$cohort/$spe/EMMAX/$cohort.$spe.geno0.9.maf0.05.AF_ALT.tsv $wd/$jobPre.res/$cohort/$spe/EMMAX/ $cohort.$spe.geno0.9.maf0.05" >> $oo # for EMMAX

#       >> Conversion for GCTA-fastGWA <<
        echo "mkdir -p $wd/$jobPre.res/$cohort/$spe/GCTA" >> $oo
        echo "echo \"$spe 1\" > $wd/$jobPre.res/$cohort/$spe/GCTA/chr.tsv" >> $oo 
        echo "bcftools annotate --rename-chrs $wd/$jobPre.res/$cohort/$spe/GCTA/chr.tsv $wd/$jobPre.res/$cohort/$spe/$cohort.$spe.geno0.9.maf0.05.vcf.gz -Oz -o $wd/$jobPre.res/$cohort/$spe/GCTA/$cohort.$spe.geno0.9.maf0.05.modified.vcf.gz" >> $oo 
        echo "$plink2 --allow-extra-chr --vcf $wd/$jobPre.res/$cohort/$spe/GCTA/$cohort.$spe.geno0.9.maf0.05.modified.vcf.gz dosage=DS --export bgen-1.2 --out $wd/$jobPre.res/$cohort/$spe/GCTA/$cohort.$spe.geno0.9.maf0.05" >> $oo # for GCTA-fastGWA
        echo "$bgenix -g $wd/$jobPre.res/$cohort/$spe/GCTA/$cohort.$spe.geno0.9.maf0.05.bgen -index" >> $oo 
        echo "awk '{OFS=FS}{\$1 = \$2; print}' $wd/$jobPre.res/$cohort/$spe/GCTA/$cohort.$spe.geno0.9.maf0.05.sample > $wd/$jobPre.res/$cohort/$spe/GCTA/$cohort.$spe.geno0.9.maf0.05.sample.modefied" >> $oo
        echo "rm $wd/$jobPre.res/$cohort/$spe/GCTA/$cohort.$spe.geno0.9.maf0.05.sample" >> $oo
        echo "mv $wd/$jobPre.res/$cohort/$spe/GCTA/$cohort.$spe.geno0.9.maf0.05.sample.modefied $wd/$jobPre.res/$cohort/$spe/GCTA/$cohort.$spe.geno0.9.maf0.05.sample" >> $oo
        echo "sed -i \"s#ID_2 ID_2#ID_1 ID_2#g\" $wd/$jobPre.res/$cohort/$spe/GCTA/$cohort.$spe.geno0.9.maf0.05.sample" >> $oo
        
#       >> Conversion for Regenie <<
        echo "mkdir -p $wd/$jobPre.res/$cohort/$spe/Regenie" >> $oo
        echo "cp $wd/$jobPre.res/$cohort/$spe/$cohort.$spe.geno0.9.maf0.05.bim $wd/$jobPre.res/$cohort/$spe/Regenie/$cohort.$spe.geno0.9.maf0.05.regenie.bim" >> $oo         
        echo "sed -i \"s#^$spe#1#g\" $wd/$jobPre.res/$cohort/$spe/Regenie/$cohort.$spe.geno0.9.maf0.05.regenie.bim" >> $oo               
        echo "awk -F'\t' 'BEGIN {OFS=\"\t\"} {print \$2,\$2,\$3,\$4,\$5,\$6}' $wd/$jobPre.res/$cohort/$spe/$cohort.$spe.geno0.9.maf0.05.fam > $wd/$jobPre.res/$cohort/$spe/Regenie/$cohort.$spe.geno0.9.maf0.05.regenie.fam" >> $oo
        echo "cp $wd/$jobPre.res/$cohort/$spe/$cohort.$spe.geno0.9.maf0.05.bed $wd/$jobPre.res/$cohort/$spe/Regenie/$cohort.$spe.geno0.9.maf0.05.regenie.bed" >> $oo         

#       >> Modify *.fam file, copy IID to FID <<
        echo "awk -F\"\\t\" '{OFS=FS}{\$1 = \$2; print}' $wd/$jobPre.res/$cohort/$spe/$cohort.$spe.geno0.9.maf0.05.fam > $wd/$jobPre.res/$cohort/$spe/$cohort.$spe.geno0.9.maf0.05.fam.modified" >> $oo
        echo "rm $wd/$jobPre.res/$cohort/$spe/$cohort.$spe.geno0.9.maf0.05.fam" >> $oo
        echo "mv $wd/$jobPre.res/$cohort/$spe/$cohort.$spe.geno0.9.maf0.05.fam.modified $wd/$jobPre.res/$cohort/$spe/$cohort.$spe.geno0.9.maf0.05.fam" >> $oo

#       >> Get kinship <<
        echo "$Rscript $bin/getKinship.v1.0.R $grmDir/$spe/$spe.similarity.RData $prepareDir/$cohort/$spe/$cohort.$spe.oneStrain.sample.list $wd/$jobPre.res/$cohort/$spe/ $cohort.$spe" >> $oo
#        echo "$gcta --grm $grmDir/$spe/$spe --make-bK-sparse 0 --out $wd/$jobPre.res/$cohort/$spe/$spe" >> $oo

#       >> MAF information <<
        echo "$csvtk filter -t -f "Taxa=$spe" $mafFile > $wd/$jobPre.res/$cohort/$spe/MAF.$spe.tsv" >> $oo

#       >> SNP annotation <<
        echo "grep ${spe}_ $snpAnno > $wd/$jobPre.res/$cohort/$spe/anno.$spe.tsv" >> $oo
        
#       >> SNP list <<
        echo "sed \"s#^$spe#$cohort#g\" $wd/$jobPre.res/$cohort/$spe/$cohort.$spe.geno0.9.maf0.05.bim | awk -F\"\\t\" '{OFS=FS}{print \$1,\$2}' > $wd/$jobPre.res/$cohort/$spe/$cohort.$spe.geno0.9.maf0.05.snv.list" >> $oo

        echo "echo Species $spe finished on \`date\`" >> $oo
done
