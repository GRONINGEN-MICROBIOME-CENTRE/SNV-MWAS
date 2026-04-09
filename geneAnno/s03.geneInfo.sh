#!/bin/bash
#SBATCH --job-name=s03.geneInfo
#SBATCH --error=s03.geneInfo.err
#SBATCH --output=s03.geneInfo.out
#SBATCH --mem=30gb
#SBATCH --time=2-00:00:00
#SBATCH --cpus-per-task=1
#SBATCH --export=NONE
#SBATCH --get-user-env=L

Rscript=/scratch/p290416/opt/miniforge3/envs/R/bin/Rscript

wd=/scratch/p290416/project/SNV_MWAS/geneAnno
bin=/scratch/p290416/project/SNV_MWAS/bin
jobPre=s03.geneInfo

mkdir -p $wd/$jobPre.res

python $bin/gff2tsv.v2.0.py --input $wd/s02.merge.res/UHGG_909species.CDS.gff3 --output $wd/$jobPre.res/UHGG_909species.CDS.info.tsv

$Rscript $bin/annoUniProt.v6.0.R -i $wd/$jobPre.res/UHGG_909species.CDS.info.tsv -o $wd/$jobPre.res/UHGG_909species.CDS.info.UniProt.tsv -b 5000

mkdir -p $wd/$jobPre.res/rangeList
awk -F"\t" 'BEGIN{OFS="\t"}{print $1,$4,$5,$9}' s02.merge.res/UHGG_909species.CDS.gff3|sed "s#ID=##g"|sed "s#;.*##g" > $wd/$jobPre.res/rangeList/UHGG_909species.gene.list.tsv
python $bin/getRange.v1.0.py $wd/s02.merge.res/UHGG_909species.CDS.gff3 $wd/$jobPre.res/UHGG_909species.CDS.info.UniProt.tsv PANTHER $wd/$jobPre.res/rangeList/UHGG_909species.PANTHER.list.tsv
python $bin/getRange.v1.0.py $wd/s02.merge.res/UHGG_909species.CDS.gff3 $wd/$jobPre.res/UHGG_909species.CDS.info.UniProt.tsv Gene.Ontology.IDs $wd/$jobPre.res/rangeList/UHGG_909species.Go.list.tsv

python $bin/getRange.v1.0.py $wd/s02.merge.res/UHGG_909species.CDS.gff3 $wd/$jobPre.res/UHGG_909species.CDS.info.UniProt.tsv Gene.Ontology..biological.process. $wd/$jobPre.res/rangeList/UHGG_909species.GoBp.list.tsv
python $bin/getRange.v1.0.py $wd/s02.merge.res/UHGG_909species.CDS.gff3 $wd/$jobPre.res/UHGG_909species.CDS.info.UniProt.tsv Gene.Ontology..molecular.function. $wd/$jobPre.res/rangeList/UHGG_909species.GoMf.list.tsv
python $bin/getRange.v1.0.py $wd/s02.merge.res/UHGG_909species.CDS.gff3 $wd/$jobPre.res/UHGG_909species.CDS.info.UniProt.tsv Gene.Ontology..cellular.component. $wd/$jobPre.res/rangeList/UHGG_909species.GoCc.list.tsv
