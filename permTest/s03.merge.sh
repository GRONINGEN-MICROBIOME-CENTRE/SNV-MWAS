wd=/scratch/p290416/project/SNV_MWAS/permTest
jobPre=s03.merge
mkdir -p $wd/$jobPre.res

cat $wd/s02.permTest.res/*/*/*/*/*.*.*.*.perm > $wd/$jobPre.res/all.perm.raw
head -1 $wd/$jobPre.res/all.perm.raw > $wd/$jobPre.res/all.perm.head
grep -v Algorithm $wd/$jobPre.res/all.perm.raw > $wd/$jobPre.res/all.perm.body
cat $wd/$jobPre.res/all.perm.head $wd/$jobPre.res/all.perm.body > $wd/$jobPre.res/all.perm.tsv
rm $wd/$jobPre.res/all.perm.raw $wd/$jobPre.res/all.perm.head $wd/$jobPre.res/all.perm.body
