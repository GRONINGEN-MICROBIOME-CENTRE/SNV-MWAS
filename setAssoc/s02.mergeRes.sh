wd=/scratch/p290416/project/SNV_MWAS/setAssoc
setAssocResDir=$wd/s01.fastBAT.res
jobPre=s02.mergeRes

mkdir -p $wd/$jobPre.res

awk '{print FILENAME "\t" $0}' $setAssocResDir/*/meta/*.fastbat > $wd/$jobPre.res/meta.fastbat.raw
head -1 $wd/$jobPre.res/meta.fastbat.raw > $wd/$jobPre.res/meta.fastbat.head
grep -v TopSNP.Pvalue $wd/$jobPre.res/meta.fastbat.raw > $wd/$jobPre.res/meta.fastbat.body
cat $wd/$jobPre.res/meta.fastbat.head $wd/$jobPre.res/meta.fastbat.body > $wd/$jobPre.res/meta.fastbat.tsv
rm $wd/$jobPre.res/meta.fastbat.raw $wd/$jobPre.res/meta.fastbat.head $wd/$jobPre.res/meta.fastbat.body

awk '{print FILENAME "\t" $0}' $setAssocResDir/*/meta/*.set.chr_count > $wd/$jobPre.res/set.chr_count.raw
head -1 $wd/$jobPre.res/set.chr_count.raw > $wd/$jobPre.res/set.chr_count.head
grep -v Total_SNPs $wd/$jobPre.res/set.chr_count.raw > $wd/$jobPre.res/set.chr_count.body
cat $wd/$jobPre.res/set.chr_count.head $wd/$jobPre.res/set.chr_count.body > $wd/$jobPre.res/set.chr_count.tsv
rm $wd/$jobPre.res/set.chr_count.raw $wd/$jobPre.res/set.chr_count.head $wd/$jobPre.res/set.chr_count.body

awk '{print FILENAME "\t" $0}' $setAssocResDir/*/meta/*.set.chr_details > $wd/$jobPre.res/set.chr_details.raw
head -1 $wd/$jobPre.res/set.chr_details.raw > $wd/$jobPre.res/set.chr_details.head
grep -v SNP_number $wd/$jobPre.res/set.chr_details.raw > $wd/$jobPre.res/set.chr_details.body
cat $wd/$jobPre.res/set.chr_details.head $wd/$jobPre.res/set.chr_details.body > $wd/$jobPre.res/set.chr_details.tsv
rm $wd/$jobPre.res/set.chr_details.raw $wd/$jobPre.res/set.chr_details.head $wd/$jobPre.res/set.chr_details.body
