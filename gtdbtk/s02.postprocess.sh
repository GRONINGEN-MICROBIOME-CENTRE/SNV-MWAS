wd=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNP/gtdbtk
bin=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNP/bin
refDir=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNP/data/database/ref
gtdbtkRes=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNP/gtdbtk/s01.classify.res
jobPre=s02.postprocess
krakenDB=GT_Pro_909genomes

mkdir -p $wd/$jobPre.tmp
mkdir -p $wd/$jobPre.res

python $bin/process_gtdb_unknowns.py -i $gtdbtkRes -p $wd/$jobPre.tmp

cat $gtdbtkRes/*.summary.tsv |grep -v "user_genome" | cut -f1-2 > $wd/$jobPre.tmp/kraken_taxonomy_temp.tsv
cat $wd/$jobPre.tmp/kraken_taxonomy_temp.tsv | while read line
do
        NAME=$(echo $line | cut -d ' ' -f1 | cut -d '.' -f1)
        echo $line | sed "s/__\;/__$NAME\;/g" | sed "s/s__\$/s__$NAME/g"
done > $wd/$jobPre.res/kraken_taxonomy.tsv

sed -i "s/ /\t/" $wd/$jobPre.res/kraken_taxonomy.tsv

mkdir -p $wd/$jobPre.tmp/kraken_intermediate
perl $bin/gtdbToTaxonomy.pl \
    --infile $wd/$jobPre.res/kraken_taxonomy.tsv \
    --sequence-dir $refDir/ \
    --output-dir $wd/$jobPre.tmp/kraken_intermediate

mkdir -p $wd/$jobPre.res/$krakenDB
cp -r $wd/$jobPre.tmp/kraken_intermediate/taxonomy $wd/$jobPre.res/$krakenDB
