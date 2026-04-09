wd=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNV_MWAS/snpAnno
bin=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNV_MWAS/bin
data=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNV_MWAS/data
jobPre=s03.annoOther

mkdir -p $wd/$jobPre.res
perl $bin/snvInNonCds.v1.0.pl /groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNV_MWAS/geneAnno/s02.merge.res/UHGG_909species.nonCDS.gff3 $data/cleanGenotype/dmp.lld1.lld2.300ob.500fg.ibd.tzfg.base1.perCohort.geno0.9.maf0.05.snpN1000.bim | awk '{if($7!="NA"){print $0}}' > $wd/$jobPre.res/dmp.lld1.lld2.300ob.500fg.ibd.tzfg.base1.perCohort.geno0.9.maf0.05.snpN1000.nonCDS.snvAnno.tsv
perl $bin/snvInter.v1.0.pl /groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNV_MWAS/geneAnno/s02.merge.res/UHGG_909species.nonRegion.gff3 $data/cleanGenotype/dmp.lld1.lld2.300ob.500fg.ibd.tzfg.base1.perCohort.geno0.9.maf0.05.snpN1000.bim | awk '{if($7!="NA"){print $0}}' > $wd/$jobPre.res/dmp.lld1.lld2.300ob.500fg.ibd.tzfg.base1.perCohort.geno0.9.maf0.05.snpN1000.interRegion.snvAnno.tsv
perl $bin/snvInter.v2.0.pl /groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNV_MWAS/geneAnno/s02.merge.res/UHGG_909species.nonRegion.gff3 ../data/cleanGenotype/dmp.lld1.lld2.300ob.500fg.ibd.tzfg.base1.perCohort.geno0.9.maf0.05.snpN1000.bim > s02.annoVcf.res/dmp.lld1.lld2.300ob.500fg.ibd.tzfg.base1.perCohort.geno0.9.maf0.05.snpN1000.interRegion.snvAnno.v2.0.tsv 

mkdir -p $wd/$jobPre.res/reformat
perl $bin/vcf2anno.v1.0.pl $data/cleanGenotype/dmp.lld1.lld2.300ob.500fg.ibd.tzfg.base1.perCohort.geno0.9.maf0.05.snpN1000.bim s02.annoVcf.res/7cohorts.9datasets.anno.full.vcf /groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNV_MWAS/geneAnno/s02.merge.res/UHGG_909species.CDS.gff3 > $wd/$jobPre.res/reformat/CDS.reformat.tsv
perl $bin/inter2Anno.v1.0.pl s03.annoOther.res/reformat/CDS.reformat.tsv $wd/s03.annoOther.res/dmp.lld1.lld2.300ob.500fg.ibd.tzfg.base1.perCohort.geno0.9.maf0.05.snpN1000.interRegion.snvAnno.v2.0.tsv /groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNV_MWAS/geneAnno/s02.merge.res/UHGG_909species.CDS.gff3 > $wd/$jobPre.res/reformat/CDS.intergenic.reformat.tsv
perl $bin/other2Anno.v1.0.pl s03.annoOther.res/reformat/CDS.intergenic.reformat.tsv $wd/s03.annoOther.res/dmp.lld1.lld2.300ob.500fg.ibd.tzfg.base1.perCohort.geno0.9.maf0.05.snpN1000.nonCDS.snvAnno.tsv /groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNV_MWAS/geneAnno/s02.merge.res/UHGG_909species.CDS.gff3 > $wd/$jobPre.res/reformat/CDS.intergenic.other.reformat.tsv
