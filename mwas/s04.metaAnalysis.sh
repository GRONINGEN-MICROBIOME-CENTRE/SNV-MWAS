metal=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/software/generic-metal/metal
Rscript=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/opt/miniforge3/envs/R/bin/Rscript
# annoFile=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNP/snpAnno/s03.reformat.res/dmp.lld1.lld2.300ob.500fg.ibd.tzfg.base1.perCohort.geno0.9.maf0.05.snpN1000.annotation.tsv

wd=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNV_MWAS/mwas
data=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNV_MWAS/data
bin=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNV_MWAS/bin
gwasDir=$wd/s03.mergeRes.res

jobPre=s04.metaAnalysis
phenList=$wd/s02.summMwas.res/phen.tool.list.tsv # $data/phenotype/phen.list

mkdir -p $wd/$jobPre.sbatch
mkdir -p $wd/$jobPre.metal
mkdir -p $wd/$jobPre.res

cat $phenList | while read line
do
	IFS=$'\t' read -r -a array1 <<< "$line"
	phen="${array1[0]}"
	tool="${array1[1]}"

	oo="$jobPre.sbatch/$jobPre.$phen.$tool.sh"
	mm="$wd/$jobPre.metal/$phen.$tool.metal"

        echo "#!/bin/bash" > $oo
        echo "#SBATCH --job-name=$jobPre.$phen.$tool" >> $oo
        echo "#SBATCH --error=$jobPre.$phen.$tool.err" >> $oo
        echo "#SBATCH --output=$jobPre.$phen.$tool.out" >> $oo
        echo "#SBATCH --mem=30gb" >> $oo
        echo "#SBATCH --time=4:00:00" >> $oo
        echo "#SBATCH --cpus-per-task=1" >> $oo
        echo "#SBATCH --constraint=\"tmp01\"" >> $oo
        echo "#SBATCH --export=NONE" >> $oo
        echo "#SBATCH --get-user-env=L" >> $oo

	echo "mkdir -p $scratch/$jobPre.res" >> $oo

#	meta-analysis
	echo "SCHEME STDERR"       >> $mm
	echo "STDERRLABEL SE"        >> $mm
	echo "# Define columns"    >> $mm
	echo -e "SEPARATOR\tTAB"   >> $mm
	echo -e "MARKERLABEL\tSNP" >> $mm
	echo -e "ALLELE\tA2 A1"    >> $mm
	echo -e "EFFECT\tBETA"     >> $mm
	echo -e "STDERR\tSE"       >> $mm
	echo -e "PVALUE\tP"        >> $mm

#	echo -e "ADDFILTER P < 0.05"        >> $mm
	
	echo "PROCESS $gwasDir/dmp/dmp.$phen.$tool.mwas" >> $mm
	echo "PROCESS $gwasDir/lld1/lld1.$phen.$tool.mwas" >> $mm
	echo "PROCESS $gwasDir/300ob/300ob.$phen.$tool.mwas" >> $mm
	echo "PROCESS $gwasDir/500fg_fsk/500fg_fsk.$phen.$tool.mwas" >> $mm
	echo "PROCESS $gwasDir/ibd/ibd.$phen.$tool.mwas" >> $mm
	echo "PROCESS $gwasDir/300tzfg/300tzfg.$phen.$tool.mwas" >> $mm
	echo "OUTFILE $wd/$jobPre.res/$phen.$tool.STDERR .meta" >> $mm

	
	echo "VERBOSE ON" >> $mm
	echo "ANALYZE HETEROGENEITY" >> $mm
	echo "# Quit METAL" >> $mm
	echo "QUIT" >> $mm

	echo "$metal $mm" >> $oo

#	Summary
	echo "$Rscript $bin/mwasMetaSumm.v6.0.R $phen.$tool $gwasDir $scratch/$jobPre.res/$phen.$tool.STDERR1.meta $annoFile $scratch/$jobPre.res $phen.$tool" >> $oo
done


