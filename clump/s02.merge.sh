wd=/scratch/p290416/project/SNV_MWAS/clump
jobPre=s02.merge
clumpDir=/scratch/p290416/project/SNV_MWAS/clump/s01.clump.res

mkdir -p $wd/$jobPre.res
awk '{print FILENAME "\t" $0}' $clumpDir/*/*/*/*/*.clumps > $wd/$jobPre.res/clumps.tsv.raw
head -1 $wd/$jobPre.res/clumps.tsv.raw > $wd/$jobPre.res/clumps.tsv.head
grep -v NONSIG $wd/$jobPre.res/clumps.tsv.raw > $wd/$jobPre.res/clumps.tsv.body
cat $wd/$jobPre.res/clumps.tsv.head $wd/$jobPre.res/clumps.tsv.body > $wd/$jobPre.res/clumps.tsv
rm $wd/$jobPre.res/clumps.tsv.raw $wd/$jobPre.res/clumps.tsv.head $wd/$jobPre.res/clumps.tsv.body
