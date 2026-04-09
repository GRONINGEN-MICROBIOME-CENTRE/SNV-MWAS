wd=/scratch/p290416/project/SNV_MWAS/mwas
data=/scratch/p290416/project/SNV_MWAS/data
jobPre=s06.mergeMetaSumm
metaSummDir=$wd/s05.metaSumm.res
toolList=$data/tool/tool.list

mkdir -p $wd/$jobPre.res
cat $toolList|while read line
do
        tool=$line
        mkdir -p $wd/$jobPre.res/$tool
        
        # Meta-analysis
        mkdir -p $wd/$jobPre.res/$tool/meta
        
        cat $metaSummDir/*/$tool/meta.*.$tool.mwas | sed '/^$/d' > $wd/$jobPre.res/$tool/meta/meta.$tool.mwas.raw
        head -1 $wd/$jobPre.res/$tool/meta/meta.$tool.mwas.raw > $wd/$jobPre.res/$tool/meta/meta.$tool.mwas.head
        grep -v MISSING_CT $wd/$jobPre.res/$tool/meta/meta.$tool.mwas.raw > $wd/$jobPre.res/$tool/meta/meta.$tool.mwas.body
        cat $wd/$jobPre.res/$tool/meta/meta.$tool.mwas.head $wd/$jobPre.res/$tool/meta/meta.$tool.mwas.body > $wd/$jobPre.res/$tool/meta/meta.$tool.mwas
        rm $wd/$jobPre.res/$tool/meta/meta.$tool.mwas.raw $wd/$jobPre.res/$tool/meta/meta.$tool.mwas.head $wd/$jobPre.res/$tool/meta/meta.$tool.mwas.body
        
        cat $metaSummDir/*/$tool/meta.*.$tool.forClump.mwas | sed '/^$/d' > $wd/$jobPre.res/$tool/meta/meta.$tool.forClump.mwas.raw
        head -1 $wd/$jobPre.res/$tool/meta/meta.$tool.forClump.mwas.raw > $wd/$jobPre.res/$tool/meta/meta.$tool.forClump.mwas.head
        grep -v MISSING_CT $wd/$jobPre.res/$tool/meta/meta.$tool.forClump.mwas.raw > $wd/$jobPre.res/$tool/meta/meta.$tool.forClump.mwas.body
        cat $wd/$jobPre.res/$tool/meta/meta.$tool.forClump.mwas.head $wd/$jobPre.res/$tool/meta/meta.$tool.forClump.mwas.body > $wd/$jobPre.res/$tool/meta/meta.$tool.forClump.mwas
        rm $wd/$jobPre.res/$tool/meta/meta.$tool.forClump.mwas.raw $wd/$jobPre.res/$tool/meta/meta.$tool.forClump.mwas.head $wd/$jobPre.res/$tool/meta/meta.$tool.forClump.mwas.body
        
        cat $metaSummDir/*/$tool/meta.*.$tool.metaAnalySig.mwas.full | sed '/^$/d' > $wd/$jobPre.res/$tool/meta/meta.$tool.metaAnalySig.mwas.full.raw
        head -1 $wd/$jobPre.res/$tool/meta/meta.$tool.metaAnalySig.mwas.full.raw > $wd/$jobPre.res/$tool/meta/meta.$tool.metaAnalySig.mwas.full.head
        grep -v MISSING_CT.dmp $wd/$jobPre.res/$tool/meta/meta.$tool.metaAnalySig.mwas.full.raw > $wd/$jobPre.res/$tool/meta/meta.$tool.metaAnalySig.mwas.full.body
        cat $wd/$jobPre.res/$tool/meta/meta.$tool.metaAnalySig.mwas.full.head $wd/$jobPre.res/$tool/meta/meta.$tool.metaAnalySig.mwas.full.body > $wd/$jobPre.res/$tool/meta/meta.$tool.metaAnalySig.mwas.full
        rm $wd/$jobPre.res/$tool/meta/meta.$tool.metaAnalySig.mwas.full.raw $wd/$jobPre.res/$tool/meta/meta.$tool.metaAnalySig.mwas.full.head $wd/$jobPre.res/$tool/meta/meta.$tool.metaAnalySig.mwas.full.body
        
        cat $metaSummDir/*/$tool/meta.*.$tool.metaAnalySig.mwas.full.long| sed '/^$/d' > $wd/$jobPre.res/$tool/meta/meta.$tool.metaAnalySig.mwas.full.long.raw
        head -1 $wd/$jobPre.res/$tool/meta/meta.$tool.metaAnalySig.mwas.full.long.raw > $wd/$jobPre.res/$tool/meta/meta.$tool.metaAnalySig.mwas.full.long.head
        grep -v MISSING_CT $wd/$jobPre.res/$tool/meta/meta.$tool.metaAnalySig.mwas.full.long.raw > $wd/$jobPre.res/$tool/meta/meta.$tool.metaAnalySig.mwas.full.long.body
        cat $wd/$jobPre.res/$tool/meta/meta.$tool.metaAnalySig.mwas.full.long.head $wd/$jobPre.res/$tool/meta/meta.$tool.metaAnalySig.mwas.full.long.body > $wd/$jobPre.res/$tool/meta/meta.$tool.metaAnalySig.mwas.full.long
        rm $wd/$jobPre.res/$tool/meta/meta.$tool.metaAnalySig.mwas.full.long.raw $wd/$jobPre.res/$tool/meta/meta.$tool.metaAnalySig.mwas.full.long.head $wd/$jobPre.res/$tool/meta/meta.$tool.metaAnalySig.mwas.full.long.body
        
        cat $metaSummDir/*/$tool/meta.*.$tool.allSumm.tsv | sed '/^$/d' > $wd/$jobPre.res/$tool/meta/meta.$tool.allSumm.tsv.raw
        head -1 $wd/$jobPre.res/$tool/meta/meta.$tool.allSumm.tsv.raw > $wd/$jobPre.res/$tool/meta/meta.$tool.allSumm.tsv.head
        grep -v Parameter $wd/$jobPre.res/$tool/meta/meta.$tool.allSumm.tsv.raw > $wd/$jobPre.res/$tool/meta/meta.$tool.allSumm.tsv.body
        cat $wd/$jobPre.res/$tool/meta/meta.$tool.allSumm.tsv.head $wd/$jobPre.res/$tool/meta/meta.$tool.allSumm.tsv.body > $wd/$jobPre.res/$tool/meta/meta.$tool.allSumm.tsv
        rm $wd/$jobPre.res/$tool/meta/meta.$tool.allSumm.tsv.raw $wd/$jobPre.res/$tool/meta/meta.$tool.allSumm.tsv.head $wd/$jobPre.res/$tool/meta/meta.$tool.allSumm.tsv.body
        
        cat $metaSummDir/*/$tool/meta.*.$tool.summ.action.tsv | sed '/^$/d' > $wd/$jobPre.res/$tool/meta/meta.$tool.summ.action.tsv.raw
        head -1 $wd/$jobPre.res/$tool/meta/meta.$tool.summ.action.tsv.raw > $wd/$jobPre.res/$tool/meta/meta.$tool.summ.action.tsv.head
        grep -v Parameter $wd/$jobPre.res/$tool/meta/meta.$tool.summ.action.tsv.raw > $wd/$jobPre.res/$tool/meta/meta.$tool.summ.action.tsv.body
        cat $wd/$jobPre.res/$tool/meta/meta.$tool.summ.action.tsv.head $wd/$jobPre.res/$tool/meta/meta.$tool.summ.action.tsv.body > $wd/$jobPre.res/$tool/meta/meta.$tool.summ.action.tsv
        rm $wd/$jobPre.res/$tool/meta/meta.$tool.summ.action.tsv.raw $wd/$jobPre.res/$tool/meta/meta.$tool.summ.action.tsv.head $wd/$jobPre.res/$tool/meta/meta.$tool.summ.action.tsv.body
        
        # Single-cohort (DMP) analysis
        mkdir -p $wd/$jobPre.res/$tool/dmp
        
        cat $metaSummDir/*/$tool/dmp.*.$tool.mwas | sed '/^$/d' > $wd/$jobPre.res/$tool/dmp/dmp.$tool.mwas.raw
        head -1 $wd/$jobPre.res/$tool/dmp/dmp.$tool.mwas.raw > $wd/$jobPre.res/$tool/dmp/dmp.$tool.mwas.head
        grep -v MISSING_CT $wd/$jobPre.res/$tool/dmp/dmp.$tool.mwas.raw > $wd/$jobPre.res/$tool/dmp/dmp.$tool.mwas.body
        cat $wd/$jobPre.res/$tool/dmp/dmp.$tool.mwas.head $wd/$jobPre.res/$tool/dmp/dmp.$tool.mwas.body > $wd/$jobPre.res/$tool/dmp/dmp.$tool.mwas
        rm $wd/$jobPre.res/$tool/dmp/dmp.$tool.mwas.raw $wd/$jobPre.res/$tool/dmp/dmp.$tool.mwas.head $wd/$jobPre.res/$tool/dmp/dmp.$tool.mwas.body
        
        cat $metaSummDir/*/$tool/dmp.*.$tool.forClump.mwas | sed '/^$/d' > $wd/$jobPre.res/$tool/dmp/dmp.$tool.forClump.mwas.raw
        head -1 $wd/$jobPre.res/$tool/dmp/dmp.$tool.forClump.mwas.raw > $wd/$jobPre.res/$tool/dmp/dmp.$tool.forClump.mwas.head
        grep -v MISSING_CT $wd/$jobPre.res/$tool/dmp/dmp.$tool.forClump.mwas.raw > $wd/$jobPre.res/$tool/dmp/dmp.$tool.forClump.mwas.body
        cat $wd/$jobPre.res/$tool/dmp/dmp.$tool.forClump.mwas.head $wd/$jobPre.res/$tool/dmp/dmp.$tool.forClump.mwas.body > $wd/$jobPre.res/$tool/dmp/dmp.$tool.forClump.mwas
        rm $wd/$jobPre.res/$tool/dmp/dmp.$tool.forClump.mwas.raw $wd/$jobPre.res/$tool/dmp/dmp.$tool.forClump.mwas.head $wd/$jobPre.res/$tool/dmp/dmp.$tool.forClump.mwas.body
        
        cat $metaSummDir/*/$tool/dmp.*.$tool.sglAnalySig.mwas.full | sed '/^$/d' > $wd/$jobPre.res/$tool/dmp/dmp.$tool.sglAnalySig.mwas.full.raw
        head -1 $wd/$jobPre.res/$tool/dmp/dmp.$tool.sglAnalySig.mwas.full.raw > $wd/$jobPre.res/$tool/dmp/dmp.$tool.sglAnalySig.mwas.full.head
        grep -v MISSING_CT.dmp $wd/$jobPre.res/$tool/dmp/dmp.$tool.sglAnalySig.mwas.full.raw > $wd/$jobPre.res/$tool/dmp/dmp.$tool.sglAnalySig.mwas.full.body
        cat $wd/$jobPre.res/$tool/dmp/dmp.$tool.sglAnalySig.mwas.full.head $wd/$jobPre.res/$tool/dmp/dmp.$tool.sglAnalySig.mwas.full.body > $wd/$jobPre.res/$tool/dmp/dmp.$tool.sglAnalySig.mwas.full
        rm $wd/$jobPre.res/$tool/dmp/dmp.$tool.sglAnalySig.mwas.full.raw $wd/$jobPre.res/$tool/dmp/dmp.$tool.sglAnalySig.mwas.full.head $wd/$jobPre.res/$tool/dmp/dmp.$tool.sglAnalySig.mwas.full.body
        
        cat $metaSummDir/*/$tool/dmp.*.$tool.summ.action.tsv | sed '/^$/d' > $wd/$jobPre.res/$tool/dmp/dmp.$tool.summ.action.tsv.raw
        head -1 $wd/$jobPre.res/$tool/dmp/dmp.$tool.summ.action.tsv.raw > $wd/$jobPre.res/$tool/dmp/dmp.$tool.summ.action.tsv.head
        grep -v Parameter $wd/$jobPre.res/$tool/dmp/dmp.$tool.summ.action.tsv.raw > $wd/$jobPre.res/$tool/dmp/dmp.$tool.summ.action.tsv.body
        cat $wd/$jobPre.res/$tool/dmp/dmp.$tool.summ.action.tsv.head $wd/$jobPre.res/$tool/dmp/dmp.$tool.summ.action.tsv.body > $wd/$jobPre.res/$tool/dmp/dmp.$tool.summ.action.tsv
        rm $wd/$jobPre.res/$tool/dmp/dmp.$tool.summ.action.tsv.raw $wd/$jobPre.res/$tool/dmp/dmp.$tool.summ.action.tsv.head $wd/$jobPre.res/$tool/dmp/dmp.$tool.summ.action.tsv.body
done
