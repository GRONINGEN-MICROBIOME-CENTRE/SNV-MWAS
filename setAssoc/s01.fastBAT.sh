gcta=/scratch/p290416/software/gcta_v1.94.0Beta_linux_kernel_3_x86_64/gcta_v1.94.0Beta_linux_kernel_3_x86_64_static

wd=/scratch/p290416/project/SNV_MWAS/setAssoc
data=/scratch/p290416/project/SNV_MWAS/data
bin=/scratch/p290416/project/SNV_MWAS/bin
jobPre=s01.fastBAT
label=dmp.lld1.lld2.300ob.500fg.ibd.tzfg.base1.perCohort.geno0.9.maf0.05.snpN1000
procNum=4
setDir=$wd/s00.prepareSet.res
gwasDir=/scratch/p290416/project/SNV_MWAS/mwas/s03.mergeRes.res
mwasList=$wd/input/mwas.list

# Get input list
for i in /scratch/p290416/project/SNV_MWAS/mwas/s05.metaSumm.res/*/EMMAX/meta.*.EMMAX.mwas;do echo $i;done > $mwasList

mkdir -p $wd/$jobPre.sbatch
mkdir -p $wd/$jobPre.res

cat $mwasList | while read line
do
        gwas=$(basename $line .EMMAX.mwas)
        phen=${gwas#meta.}
        oo="$jobPre.sbatch/$jobPre.$phen.sh"

        echo "#!/bin/bash" > $oo
        echo "#SBATCH --job-name=$jobPre.$phen" >> $oo
        echo "#SBATCH --error=$jobPre.$phen.err" >> $oo
        echo "#SBATCH --output=$jobPre.$phen.out" >> $oo
        echo "#SBATCH --mem=50gb" >> $oo
        echo "#SBATCH --time=9:59:00" >> $oo
        echo "#SBATCH --cpus-per-task=$procNum" >> $oo
#        echo "#SBATCH --constraint=\"tmp01\"" >> $oo
        echo "#SBATCH --export=NONE" >> $oo
        echo "#SBATCH --get-user-env=L" >> $oo

        echo "mkdir -p $wd/$jobPre.res/" >> $oo
        echo "mkdir -p $wd/$jobPre.res/$phen" >> $oo
        echo "mkdir -p $wd/$jobPre.res/$phen/meta" >> $oo

        echo "awk '{print \$4, \$14}' $line > $wd/$jobPre.res/$phen/meta/meta.$phen.p" >> $oo
        echo "awk '{print \$4}' $line |grep -v SNP > $wd/$jobPre.res/$phen/meta/meta.$phen.SNP" >> $oo
        
        # Meta-analysis set-based association
        echo "python $bin/filterSets.v4.0.py -s $wd/$jobPre.res/$phen/meta/meta.$phen.SNP -i $setDir/$label.gene.set -o $wd/$jobPre.res/$phen/meta/meta.$phen.gene.set -n 5 -m 20000" >> $oo
        echo "$gcta --bfile $data/cleanGenotype/$label --fastBAT $wd/$jobPre.res/$phen/meta/meta.$phen.p --fastBAT-set-list $wd/$jobPre.res/$phen/meta/meta.$phen.gene.set --out $wd/$jobPre.res/$phen/meta/meta.$phen.gene --thread-num $procNum" >> $oo
           
        echo "python $bin/filterSets.v4.0.py -s $wd/$jobPre.res/$phen/meta/meta.$phen.SNP -i $setDir/$label.PANTHER.set -o $wd/$jobPre.res/$phen/meta/meta.$phen.PANTHER.set -n 5 -m 20000" >> $oo
        echo "$gcta --bfile $data/cleanGenotype/$label --fastBAT $wd/$jobPre.res/$phen/meta/meta.$phen.p --fastBAT-set-list $wd/$jobPre.res/$phen/meta/meta.$phen.PANTHER.set --out $wd/$jobPre.res/$phen/meta/meta.$phen.PANTHER --thread-num $procNum" >> $oo

        echo "python $bin/filterSets.v4.0.py -s $wd/$jobPre.res/$phen/meta/meta.$phen.SNP -i $setDir/$label.Go.set -o $wd/$jobPre.res/$phen/meta/meta.$phen.Go.set -n 5 -m 20000" >> $oo
        echo "$gcta --bfile $data/cleanGenotype/$label --fastBAT $wd/$jobPre.res/$phen/meta/meta.$phen.p --fastBAT-set-list $wd/$jobPre.res/$phen/meta/meta.$phen.Go.set --out $wd/$jobPre.res/$phen/meta/meta.$phen.Go --thread-num $procNum" >> $oo

        # remove intermediate files
        echo "rm -rf $wd/$jobPre.res/$phen/meta/meta.$phen.p $wd/$jobPre.res/$phen/meta/*.set $wd/$jobPre.res/$phen/meta/meta.$phen.SNP" >> $oo
done
