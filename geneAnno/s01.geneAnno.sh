baktaEnv=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/opt/miniforge3/envs/bakta

wd=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNV_MWAS/geneAnno
data=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNV_MWAS/data
baktaDB=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/database/bakta.v5.1/db
genome=$data/database/UHGG_909species.fasta
procNum=1
inList=$data/speciesList/UHGG_909species.list
jobPre=s01.geneAnno

mkdir -p $wd/$jobPre.res
mkdir -p $wd/$jobPre.sbatch

cat $inList | while read tax
do
        oo="$wd/$jobPre.sbatch/$jobPre.$tax.sh"
        echo "#!/bin/bash" > $oo
        echo "#SBATCH --job-name=$jobPre.$tax" >> $oo
        echo "#SBATCH --error=$jobPre.$tax.err" >> $oo
        echo "#SBATCH --output=$jobPre.$tax.out" >> $oo
        echo "#SBATCH --mem=10gb" >> $oo
        echo "#SBATCH --time=04:00:00" >> $oo
        echo "#SBATCH --cpus-per-task=$procNum" >> $oo
        echo "#SBATCH --export=NONE" >> $oo
        echo "#SBATCH --get-user-env=L" >> $oo
        
        echo "source activate $baktaEnv" >> $oo
        echo "mkdir -p $wd/$jobPre.res/$tax" >> $oo
        echo "grep -A1 $tax $genome > $wd/$jobPre.res/$tax/$tax.fasta" >> $oo
        echo "bakta --db $baktaDB --verbose --force --output $wd/$jobPre.res/$tax --prefix $tax --keep-contig-headers --locus-tag $tax --threads $procNum $wd/$jobPre.res/$tax/$tax.fasta" >> $oo
done
