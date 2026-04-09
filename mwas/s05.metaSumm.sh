Rscript=/scratch/p290416/opt/miniforge3/envs/R/bin/Rscript
rEnv=/scratch/p290416/opt/miniforge3/envs/R

wd=/scratch/p290416/project/SNV_MWAS/mwas
data=/scratch/p290416/project/SNV_MWAS/data
bin=/scratch/p290416/project/SNV_MWAS/bin
gwasDir=$wd/s03.mergeRes.res
metaDir=$wd/s04.metaAnalysis.res
snvAnno=/scratch/p290416/project/SNV_MWAS/snpAnno/s03.annoOther.res/reformat/SNV.impact.simple.name.tsv
snvInfo=$data/cleanGenotype/dmp.lld1.lld2.300ob.500fg.ibd.tzfg.base1.perCohort.geno0.9.maf0.05.snpN1000.bim
speP=/scratch/p290416/project/SNV_MWAS/prepareMWAS/input/speciesWideSigP.tsv
speInfo=$data/info/GT_Pro.909species.info.v2.0.tsv

jobPre=s05.metaSumm
phenList=$wd/s02.summMwas.res/phen.tool.list.tsv # $data/phenotype/phen.list

mkdir -p $wd/$jobPre.sbatch
mkdir -p $wd/$jobPre.res

cat $phenList | while read line
do
	IFS=$'\t' read -r -a array1 <<< "$line"
	phen="${array1[0]}"
	tool="${array1[1]}"

	oo="$jobPre.sbatch/$jobPre.$phen.$tool.sh"

        echo "#!/bin/bash" > $oo
        echo "#SBATCH --job-name=$jobPre.$phen.$tool" >> $oo
        echo "#SBATCH --error=$jobPre.sbatch/$jobPre.$phen.$tool.err" >> $oo
        echo "#SBATCH --output=$jobPre.sbatch/$jobPre.$phen.$tool.out" >> $oo
        echo "#SBATCH --mem=50gb" >> $oo
        echo "#SBATCH --time=8:00:00" >> $oo
        echo "#SBATCH --cpus-per-task=1" >> $oo
#        echo "#SBATCH --constraint=\"tmp01\"" >> $oo
        echo "#SBATCH --export=NONE" >> $oo
        echo "#SBATCH --get-user-env=L" >> $oo

	echo "mkdir -p $wd/$jobPre.res/$phen" >> $oo

#	Summary
	echo "source activate $rEnv" >> $oo
	echo "$Rscript $bin/mwasMetaSumm.v8.0.R $phen $tool $gwasDir $metaDir/$phen.$tool.STDERR1.meta $snvAnno $snvInfo $speP $speInfo $wd/$jobPre.res $phen.$tool" >> $oo
done
