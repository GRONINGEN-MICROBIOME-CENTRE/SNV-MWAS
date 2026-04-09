#!/bin/bash
#SBATCH --job-name=s01.clump
#SBATCH --error=s01.clump.err
#SBATCH --output=s01.clump.out
#SBATCH --mem=120gb
#SBATCH --time=20:00:00
#SBATCH --cpus-per-task=8
#SBATCH --export=NONE
#SBATCH --get-user-env=L

plink2=/scratch/p290416/software/plink2/plink2

wd=/scratch/p290416/project/SNV_MWAS/clump
data=/scratch/p290416/project/SNV_MWAS/data
metaSummDir=/scratch/p290416/project/SNV_MWAS/mwas/s05.metaSumm.res
inlist=$wd/input/clumpInput.tsv
jobPre=s01.clump

# mkdir -p $wd/$jobPre.sbatch
mkdir -p $wd/$jobPre.res

cat $inlist | grep -v meanN.sample | while read line0
do
        IFS=$'\t' read -r -a array0 <<< "$line0"
        study=${array0[0]}
        spe=${array0[1]}
        phen=${array0[2]}
        tool=${array0[19]}
        p1=${array0[6]}
        p2=${array0[7]}
        mwasFile=${array0[22]}
        pfile=${array0[23]}
        
        mkdir -p $wd/$jobPre.res/$tool
        mkdir -p $wd/$jobPre.res/$tool/$study
        mkdir -p $wd/$jobPre.res/$tool/$study/$phen
        mkdir -p $wd/$jobPre.res/$tool/$study/$phen/$spe
        
        $plink2 --pfile $pfile --allow-extra-chr --clump $mwasFile --clump-p1 $p2 --clump-p2 0.05 --clump-r2 0.01 --clump-kb 10000 --clump-bins $p1 $p2 0.0001 0.001 0.01 0.05 --clump-unphased --clump-id-field SNP --out $wd/$jobPre.res/$tool/$study/$phen/$spe/${study}__${spe}__${phen}__${tool}
done
