transeq=/scratch/p290416/opt/miniforge3/envs/misc/bin/transeq
famsa=/scratch/p290416/opt/miniforge3/envs/misc/bin/famsa
Rscript=/scratch/p290416/opt/miniforge3/envs/R/bin/Rscript
gffread=/scratch/p290416/opt/miniforge3/envs/misc/bin/gffread

wd=/scratch/p290416/project/SNV_MWAS/crossSpe
data=/scratch/p290416/project/SNV_MWAS/data
bin=/scratch/p290416/project/SNV_MWAS/bin
speInfo=$data/info/GT_Pro.909species.info.v2.0.tsv
gpCohortDir=/scratch/p290416/project/SNV_MWAS/qc/s00.filteringPerCohort.res
jobPre=s01.msa
proc_num=1
geneInfo=/scratch/p290416/project/SNV_MWAS/geneAnno/s03.geneInfo.res/UHGG_909species.CDS.info.UniProt.tsv
gff=/scratch/p290416/project/SNV_MWAS/geneAnno/s02.merge.res/UHGG_909species.gff3
orList=$wd/input/crossSpe.test.list


mkdir -p $wd/$jobPre.tmp
mkdir -p $wd/$jobPre.res
mkdir -p $wd/$jobPre.sbatch

grep -v "#" $data/cleanGenotype/dmp.lld1.lld2.300ob.500fg.ibd.tzfg.base1.perCohort.geno0.9.maf0.05.snpN1000.pvar | awk '{print $1}'|sort|uniq > $wd/$jobPre.tmp/meta.species.list

cat $orList | while read line0
do
	IFS=$'\t' read -r -a array0 <<< "$line0"
	gwasRes="${array0[0]}"
	ortho="${array0[1]}"
	orthoName="${array0[2]}"
	speciesList="${array0[3]}"
	gwas=$(basename $gwasRes)

	oo="$wd/$jobPre.sbatch/$jobPre.$gwas.$orthoName.sh"

	echo "#!/bin/bash" > "$oo"
    echo "#SBATCH --job-name=$jobPre.$gwas.$orthoName" >> "$oo"
    echo "#SBATCH --error=$jobPre.$gwas.$orthoName.err" >> "$oo"
    echo "#SBATCH --output=$jobPre.$gwas.$orthoName.out" >> "$oo"
    echo "#SBATCH --mem=10gb" >> "$oo"
    echo "#SBATCH --time=5:00:00" >> "$oo"
    echo "#SBATCH --cpus-per-task=$proc_num" >> "$oo"
#        echo "#SBATCH --constraint=\"tmp01\"" >> "$oo"
    echo "#SBATCH --export=NONE" >> "$oo"
    echo "#SBATCH --get-user-env=L" >> "$oo" 

	echo "source activate /scratch/p290416/opt/miniforge3/envs/misc" >> "$oo"

	echo "mkdir -p $wd/$jobPre.res/$gwas" >> "$oo"
	echo "mkdir -p $wd/$jobPre.res/$gwas/$orthoName" >> "$oo"

	echo "grep \"$ortho\" $geneInfo | awk '{print \$2}' > $wd/$jobPre.res/$gwas/$orthoName/$orthoName.info.tsv" >> "$oo"
	echo "grep -i -f $wd/$jobPre.res/$gwas/$orthoName/$orthoName.info.tsv $gff > $wd/$jobPre.res/$gwas/$orthoName/$orthoName.full.gff" >> "$oo"
#	echo "" >> "$oo"
#	echo "grep \"$ortho\" $gff > $wd/$jobPre.res/$gwas/$orthoName/$orthoName.full.gff" >> "$oo"
	echo "cp $wd/$jobPre.res/$gwas/$orthoName/$orthoName.full.gff $wd/$jobPre.res/$gwas/$orthoName/$orthoName.gff" >> "$oo"  # copy full gff file
	echo "if [ \"$speciesList\" = \"All\" ]; then" >> "$oo"
	echo "  cp $wd/$jobPre.tmp/meta.species.list $wd/$jobPre.res/$gwas/$orthoName/$orthoName.species.list" >> "$oo"
	echo "else" >> "$oo"
	echo "  echo \"$speciesList\" | tr ';' '\\n' > $wd/$jobPre.res/$gwas/$orthoName/$orthoName.species.list" >> "$oo"
	echo "fi" >> "$oo"
	echo "awk 'NR==FNR{c[\$1]++;next};c[\$1] > 0' $wd/$jobPre.res/$gwas/$orthoName/$orthoName.species.list $wd/$jobPre.res/$gwas/$orthoName/$orthoName.gff > $wd/$jobPre.res/$gwas/$orthoName/meta.$orthoName.gff" >> "$oo" # keep orthologs of specified species
	echo "$gffread -w $wd/$jobPre.res/$gwas/$orthoName/meta.$orthoName.fasta -g $data/database/UHGG_909species.fasta $wd/$jobPre.res/$gwas/$orthoName/meta.$orthoName.gff" >> "$oo" # extract gene sequences by gff #file
	echo "$transeq -sequence $wd/$jobPre.res/$gwas/$orthoName/meta.$orthoName.fasta -outseq $wd/$jobPre.res/$gwas/$orthoName/meta.$orthoName.faa" >> "$oo" # convert DNA sequence to protein sequence
	echo "$famsa $wd/$jobPre.res/$gwas/$orthoName/meta.$orthoName.faa $wd/$jobPre.res/$gwas/$orthoName/meta.$orthoName.afa" >> "$oo" # multiple sequence alignment

	# extract and combine GWAS results of SNPs located in ortholog genes
	echo "echo \"GeneID	GeneStartPos	GeneEndPos	Strand	CHR	SnpPosOrig	SnpID	SnpRef	SnpAlt	N	Beta	SE	P\" >> $wd/$jobPre.res/$gwas/$orthoName/$gwas.$orthoName.tsv" >> "$oo"
	echo "awk 'NR==FNR{c[\$1]++;next};c[\$1] > 0' $wd/$jobPre.res/$gwas/$orthoName/$orthoName.species.list $wd/$jobPre.res/$gwas/$orthoName/$orthoName.gff | while read line1" >> "$oo"
	echo "do" >> "$oo"
	echo "	IFS=\$'\\t' read -r -a array1 <<< \"\$line1\"" >> "$oo"
	echo "	taxaID=\"\${array1[0]}\"" >> "$oo"
	echo "	startPos=\"\${array1[3]}\"" >> "$oo"
	echo "	endPos=\"\${array1[4]}\"" >> "$oo"
	echo "	strand=\"\${array1[6]}\"" >> "$oo"
	echo "	anno=\"\${array1[8]}\"" >> "$oo"
	echo "	grep -v \"#\" $gwasRes | awk -v OFS='\\t' -v var1=\"\$taxaID\" -v var2=\"\$startPos\" -v var3=\"\$endPos\" -v var4=\"\$anno\" -v var5=\"\$strand\" '{if(\$3==var1 && \$5>=var2 && \$5<=var3){gsub(/ID=/, \"\", var4); gsub(/;.*/, \"\", var4); print var4,var2,var3,var5,var1,\$4,\$5,\$6,\$7,\$11,\$12,\$13,\$14}}' >> $wd/$jobPre.res/$gwas/$orthoName/$gwas.$orthoName.tsv" >> "$oo"
	echo "done" >> "$oo"
	# Combine MSA result and GWAS result in amino acid level
	echo "source /scratch/p290416/opt/miniforge3/etc/profile.d/conda.sh" >> "$oo"
	echo "conda activate /scratch/p290416/opt/miniforge3/envs/R" >> "$oo"
	echo "$Rscript $bin/msa_signal.v3.0.R $wd/$jobPre.res/$gwas/$orthoName/meta.$orthoName.afa $wd/$jobPre.res/$gwas/$orthoName/$gwas.$orthoName.tsv $orthoName $wd/$jobPre.res/$gwas/$gwas.$orthoName $speInfo" >> "$oo"
done

