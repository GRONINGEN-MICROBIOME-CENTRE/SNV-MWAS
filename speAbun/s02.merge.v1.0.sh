wd=/scratch/p290416/project/SNP/speAbun
jobPre=s02.merge
covermDir=$wd/s01.coverM.res.batch

mkdir -p $wd/$jobPre.tmp
mkdir -p $wd/$jobPre.res

# Merge coverM count tables
for i in $covermDir/*/*/abundance/*.coverM.count.tsv
do
     sample=$(basename $i .coverM.count.tsv)
     sed -z "s#${sample}_kneaddata_paired_1.fastq Read Count#$sample#g" $i | awk -F "\t" '{for(i=1;i<=NF;i++){a[FNR,i]=$i}}END{for(i=1;i<=NF;i++){for(j=1;j<=FNR;j++){printf a[j,i]" "}print ""}}' | awk 'BEGIN{FS=" ";OFS="\t"}{$1=$1;print}' > $wd/$jobPre.tmp/$sample.coverM.count.tmp.tsv
done

cat $wd/$jobPre.tmp/*.coverM.count.tmp.tsv > $wd/$jobPre.tmp/dag3.coverM.count.tsv.raw
head -1 $wd/$jobPre.tmp/dag3.coverM.count.tsv.raw > $wd/$jobPre.tmp/dag3.coverM.count.tsv.head
grep -v Genome $wd/$jobPre.tmp/dag3.coverM.count.tsv.raw > $wd/$jobPre.tmp/dag3.coverM.count.tsv.body
cat $wd/$jobPre.tmp/dag3.coverM.count.tsv.head $wd/$jobPre.tmp/dag3.coverM.count.tsv.body > $wd/$jobPre.res/dag3.coverM.count.tsv
rm -rf $wd/$jobPre.tmp/*.tsv $wd/$jobPre.tmp/dag3.*

# Merge coverM relative abundance tables
for i in $covermDir/*/*/abundance/*.coverM.relaAbun.tsv
do
     sample=$(basename $i .coverM.relaAbun.tsv)
     sed -z "s#${sample}_kneaddata_paired_1.fastq Relative Abundance (%)#$sample#g" $i | awk -F "\t" '{for(i=1;i<=NF;i++){a[FNR,i]=$i}}END{for(i=1;i<=NF;i++){for(j=1;j<=FNR;j++){printf a[j,i]" "}print ""}}' | awk 'BEGIN{FS=" ";OFS="\t"}{$1=$1;print}' > $wd/$jobPre.tmp/$sample.coverM.relaAbun.tmp.tsv
done

cat $wd/$jobPre.tmp/*.coverM.relaAbun.tmp.tsv > $wd/$jobPre.tmp/dag3.coverM.relaAbun.tsv.raw
head -1 $wd/$jobPre.tmp/dag3.coverM.relaAbun.tsv.raw > $wd/$jobPre.tmp/dag3.coverM.relaAbun.tsv.head
grep -v Genome $wd/$jobPre.tmp/dag3.coverM.relaAbun.tsv.raw > $wd/$jobPre.tmp/dag3.coverM.relaAbun.tsv.body
cat $wd/$jobPre.tmp/dag3.coverM.relaAbun.tsv.head $wd/$jobPre.tmp/dag3.coverM.relaAbun.tsv.body > $wd/$jobPre.res/dag3.coverM.relaAbun.tsv
rm -rf $wd/$jobPre.tmp/*.tsv $wd/$jobPre.tmp/dag3.*

