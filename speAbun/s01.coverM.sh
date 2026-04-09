kneaddataEnv=/scratch/hb-tifn/condas/conda_biobakery3
keanddataDB=/scratch/hb-tifn/DBs/human_genomes/hg37dec_v0.1
covermEnv=/scratch/p290416/opt/miniforge3/envs/coverm
trimDir=/scratch/p290416/software/Trimmomatic-0.39
procNum=16

wd=/scratch/p290416/project/SNP/speAbun
jobPre=s01.coverM
batch=500fg_fsk
inList=$wd/input/$batch.list
refGenomes=/scratch/p290416/database/GT_Pro/ref/*fasta

mkdir -p  $wd/$jobPre.sbatch
mkdir -p  $wd/$jobPre.sbatch/$batch
mkdir -p  $wd/$jobPre.res

cat $inList | while read line
do
        sample=$(basename $line _1.fastq.gz) # _pe_1.fastq.gz _1.fq.gz _1.fastq.gz .bam
        fq1=$line # For MGS data in *.fq.gz format
        fq2="${fq1/_1.fastq.gz/_2.fastq.gz}" # For MGS data in *.fq.gz format
#        fq2="${fq1/_1.fq.gz/_2.fq.gz}" # For MGS data in *.fq.gz format

        oo="$wd/$jobPre.sbatch/$batch/$jobPre.$sample.sh"

        echo "#!/bin/bash" > $oo
        echo "#SBATCH --job-name=$jobPre.$sample" >> $oo
        echo "#SBATCH --error=$wd/$jobPre.sbatch/$batch/$jobPre.$sample.err" >> $oo
        echo "#SBATCH --output=$wd/$jobPre.sbatch/$batch/$jobPre.$sample.out" >> $oo
        echo "#SBATCH --mem=40gb" >> $oo
        echo "#SBATCH --time=4:00:00" >> $oo
        echo "#SBATCH --cpus-per-task=$procNum" >> $oo
#       echo "#SBATCH --constraint=\"tmp04\"" >> $oo
        echo "#SBATCH --export=NONE" >> $oo
        echo "#SBATCH --get-user-env=L" >> $oo

        echo "mkdir -p  $wd/$jobPre.res/$sample" >> $oo

#       >> step 1: Kneaddata: Clean reads <<
        echo "echo 1 - kneaddata started on \`date\`" >> $oo
        echo "module load Anaconda3/2022.05" >> $oo
        echo "source activate $kneaddataEnv" >> $oo
        echo "mkdir -p  $wd/$jobPre.res/$sample/clean" >> $oo
        ## For MGS data in *.bam format
#        echo "module load picard/3.0.0-Java-17" >> $oo
#        echo "java -jar \${EBROOTPICARD}/picard.jar SamToFastq I=$line F=$wd/$jobPre.res/$sample/clean/${sample}_1.fq F2=$wd/$jobPre.res/$sample/clean/${sample}_2.fq" >> $oo
        ## For MGS data in *.fq.gz format
        echo "gzip -dc $fq1 > $wd/$jobPre.res/$sample/clean/${sample}_nosuff_1.fq" >> $oo
        echo "gzip -dc $fq2 > $wd/$jobPre.res/$sample/clean/${sample}_nosuff_2.fq" >> $oo
        echo "awk '(NR-1)%4==0 {print \$0\"/1\"} (NR-1)%4!=0 {print \$0}' $wd/$jobPre.res/$sample/clean/${sample}_nosuff_1.fq > $wd/$jobPre.res/$sample/clean/${sample}_1.fq" >> $oo
        echo "awk '(NR-1)%4==0 {print \$0\"/2\"} (NR-1)%4!=0 {print \$0}' $wd/$jobPre.res/$sample/clean/${sample}_nosuff_2.fq > $wd/$jobPre.res/$sample/clean/${sample}_2.fq" >> $oo
        echo "kneaddata --input $wd/$jobPre.res/$sample/clean/${sample}_1.fq --input $wd/$jobPre.res/$sample/clean/${sample}_2.fq -db $keanddataDB --trimmomatic $trimDir --sequencer-source none --trimmomatic-options \"LEADING:20 TRAILING:20 SLIDINGWINDOW:4:20 MINLEN:50\" --bypass-trf --reorder -t $procNum -p $procNum -o $wd/$jobPre.res/$sample/clean --log $wd/$jobPre.res/$sample/clean/$sample.log" >> $oo
        echo "mv $wd/$jobPre.res/$sample/clean/${sample}_1_kneaddata_paired_1.fastq $wd/$jobPre.res/$sample/clean/${sample}_kneaddata_paired_1.fastq" >> $oo 
        echo "mv $wd/$jobPre.res/$sample/clean/${sample}_1_kneaddata_paired_2.fastq $wd/$jobPre.res/$sample/clean/${sample}_kneaddata_paired_2.fastq" >> $oo 
        echo "echo 1 - kneaddata finished on \`date\`" >> $oo

 #       >> step 2: CoverM: Estimate species abundance  <<
        echo "echo 2 - CoverM started on \`date\`" >> $oo
        echo "source activate $covermEnv" >> $oo
        echo "mkdir -p  $wd/$jobPre.res/$sample/abundance" >> $oo
#       echo "samtools sort -o $wd/$jobPre.res/$sample/icra/${sample}_kneaddata_paired.sorted.bam $wd/$jobPre.res/$sample/icra/${sample}_kneaddata_paired.bam" >> $oo
        echo "coverm genome -1 $wd/$jobPre.res/$sample/clean/${sample}_kneaddata_paired_1.fastq -2 $wd/$jobPre.res/$sample/clean/${sample}_kneaddata_paired_2.fastq -f $refGenomes -m count -o $wd/$jobPre.res/$sample/abundance/$sample.coverM.count.tsv -t $procNum -v --min-covered-fraction 0" >> $oo
        echo "coverm genome -1 $wd/$jobPre.res/$sample/clean/${sample}_kneaddata_paired_1.fastq -2 $wd/$jobPre.res/$sample/clean/${sample}_kneaddata_paired_2.fastq -f $refGenomes -m relative_abundance -o $wd/$jobPre.res/$sample/abundance/$sample.coverM.relaAbun.tsv -t $procNum -v" >> $oo
        echo "echo 2 - CoverM finished on \`date\`" >> $oo

#       >> step 3: Remove intermediate files <<
        echo "rm -rf $wd/$jobPre.res/$sample/clean/*fq $wd/$jobPre.res/$sample/clean/*fastq" >> $oo
done
