plink1=/scratch/p290416/software/plink1.9/plink
plink2=/scratch/p290416/software/plink2/plink2
Rscript=/scratch/p290416/opt/miniforge3/envs/R/bin/Rscript

wd=/scratch/p290416/project/SNV_MWAS/fineMapping
mwasResDir=/scratch/p290416/project/SNV_MWAS/mwas/s01.mwas.res
data=/scratch/p290416/project/SNV_MWAS/data
bin=/scratch/p290416/project/SNV_MWAS/bin
jobPre=s01.fineMapping
inVcf=$data/cleanGenotype/dmp.lld1.lld2.300ob.500fg.ibd.tzfg.base1.perCohort.geno0.9.maf0.05.snpN1000.fullInfo.vcf.gz
inPfile=$data/cleanGenotype/dmp.lld1.lld2.300ob.500fg.ibd.tzfg.base1.perCohort.geno0.9.maf0.05.snpN1000
inBfile=$data/cleanGenotype/dmp.lld1.lld2.300ob.500fg.ibd.tzfg.base1.perCohort.geno0.9.maf0.05.snpN1000
inList=$wd/input/signal.tsv

mkdir -p $wd/$jobPre.res
mkdir -p $wd/$jobPre.sbatch

cat $inList | while read line
do
        IFS=$'\t' read -r -a array <<< "$line"
        spe=${array[3]}
        phen=${array[1]}
        tagSNV=${array[2]}   
        
        oo="$wd/$jobPre.sbatch/$jobPre.$phen.$tagSNV.sh"
        echo "#!/bin/bash" >> $oo
        echo "#SBATCH --job-name=$jobPre.$phen.$tagSNV" >> $oo
        echo "#SBATCH --error=$wd/$jobPre.sbatch/$jobPre.$phen.$tagSNV.err" >> $oo
        echo "#SBATCH --output=$wd/$jobPre.sbatch/$jobPre.$phen.$tagSNV.out" >> $oo
        echo "#SBATCH --mem=20gb" >> $oo
        echo "#SBATCH --time=02:00:00" >> $oo
        echo "#SBATCH --cpus-per-task=4" >> $oo
#        echo "#SBATCH --constraint=\"tmp01\"" >> $oo
        echo "#SBATCH --export=NONE" >> $oo
        echo "#SBATCH --get-user-env=L" >> $oo
        
        echo "mkdir -p $wd/$jobPre.res/$phen.$tagSNV" >> $oo
        echo "$Rscript $bin/prepareFineMappingInput.v1.0.R $wd/input/meta.EMMAX.metaAnalySig.qc.tsv $phen $tagSNV $wd/$jobPre.res/$phen.$tagSNV" >> $oo
        
        # Prepare lists
        echo "cp $mwasResDir/*/$spe/$phen/EMMAX/*.sample.keep $wd/$jobPre.res/$phen.$tagSNV/" >> $oo
        echo "cat $wd/$jobPre.res/$phen.$tagSNV/*.sample.keep > $wd/$jobPre.res/$phen.$tagSNV/$spe.$phen.sample.keep.raw" >> $oo
        echo "rm $wd/$jobPre.res/$phen.$tagSNV/*.sample.keep" >> $oo
        echo "head -1 $wd/$jobPre.res/$phen.$tagSNV/$spe.$phen.sample.keep.raw > $wd/$jobPre.res/$phen.$tagSNV/$spe.$phen.sample.keep.head" >> $oo
        echo "grep -v \"FID\" $wd/$jobPre.res/$phen.$tagSNV/$spe.$phen.sample.keep.raw > $wd/$jobPre.res/$phen.$tagSNV/$spe.$phen.sample.keep.body" >> $oo
        echo "cat $wd/$jobPre.res/$phen.$tagSNV/$spe.$phen.sample.keep.head $wd/$jobPre.res/$phen.$tagSNV/$spe.$phen.sample.keep.body > $wd/$jobPre.res/$phen.$tagSNV/$spe.$phen.sample.keep" >> $oo
        echo "rm $wd/$jobPre.res/$phen.$tagSNV/$spe.$phen.sample.keep.raw $wd/$jobPre.res/$phen.$tagSNV/$spe.$phen.sample.keep.head $wd/$jobPre.res/$phen.$tagSNV/$spe.$phen.sample.keep.body" >> $oo
        
        echo "grep -v FID $wd/$jobPre.res/$phen.$tagSNV/$spe.$phen.sample.keep | awk '{print \$1}' > $wd/$jobPre.res/$phen.$tagSNV/$spe.$phen.sample.list" >> $oo
        
        # Extract SNVs
        echo "module load BCFtools/1.19-GCC-13.2.0" >> $oo
        echo "bcftools view -R $wd/$jobPre.res/$phen.$tagSNV/$phen.$tagSNV.tsv -S $wd/$jobPre.res/$phen.$tagSNV/$spe.$phen.sample.list $inVcf -Oz -o $wd/$jobPre.res/$phen.$tagSNV/$phen.$tagSNV.vcf.gz" >> $oo
        # VCF to Plink format
        echo "$plink2 --allow-extra-chr --vcf $wd/$jobPre.res/$phen.$tagSNV/$phen.$tagSNV.vcf.gz --out $wd/$jobPre.res/$phen.$tagSNV/$phen.$tagSNV" >> $oo
        
        # LD
        echo "$plink2 --allow-extra-chr --pfile $wd/$jobPre.res/$phen.$tagSNV/$phen.$tagSNV --r-unphased inter-chr yes-really --ld-window-r2 0 --out $wd/$jobPre.res/$phen.$tagSNV/$phen.$tagSNV" >> $oo
        
        # Fine mapping by susieR
        echo "$Rscript $bin/susieR.v1.0.R $data/phenotype/full_phen.RData $wd/$jobPre.res/$phen.$tagSNV/$phen.$tagSNV.rss.tsv $wd/$jobPre.res/$phen.$tagSNV/$spe.$phen.sample.list $phen $tagSNV $wd/$jobPre.res/$phen.$tagSNV/$phen.$tagSNV.vcor $wd/$jobPre.res/$phen.$tagSNV $phen.$tagSNV" >> $oo
done

