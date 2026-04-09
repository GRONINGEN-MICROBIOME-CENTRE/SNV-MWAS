.libPaths("/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/opt/miniforge3/envs/R/lib/R/library")
library(tidyverse)
library(data.table)
library(cowplot)

args      <- commandArgs(trailingOnly=TRUE)
phenName  <- as.character(args[1])
Tool      <- as.character(args[2])
gwasDir   <- as.character(args[3])
metalFile <- fread(args[4])
speAnno   <- fread(args[5],sep = "\t")
snvInfo   <- fread(args[6],sep = "\t")
speP      <- fread(args[7],sep = "\t")
speInfo  <- read.table(args[8], sep = "\t", header = T)
outDir    <- as.character(args[9])
outPre    <- as.character(args[10])

### test 1
# phenName  <- "Age"
# Tool      <- "EMMAX"
# gwasDir   <- "input/meta"
# metalFile <- fread("input/meta/Age.EMMAX.STDERR1.meta")
# speAnno   <- fread("output/SNV.impact.simple.name.tsv",sep = "\t")
# snvInfo   <- fread("input/meta/dmp.lld1.lld2.300ob.500fg.ibd.tzfg.base1.perCohort.geno0.9.maf0.05.snpN1000.bim",sep = "\t")
# speP      <- fread("input/meta/speciesWideSigP.tsv",sep = "\t")
# speInfo  <- read.table("input/mwas/GT_Pro.909species.info.v2.0.tsv", sep = "\t", header = T)
# outDir    <- "output/meta"
# outPre    <- "Age.EMMAX"
###

### test 2
# phenName  <- "AcetateLCMS"
# Tool      <- "EMMAX"
# gwasDir   <- "input/meta"
# metalFile <- fread("input/meta/AcetateLCMS.EMMAX.STDERR1.meta")
# speAnno   <- fread("output/SNV.impact.simple.name.tsv",sep = "\t")
# snvInfo   <- fread("input/meta/dmp.lld1.lld2.300ob.500fg.ibd.tzfg.base1.perCohort.geno0.9.maf0.05.snpN1000.bim",sep = "\t")
# speP      <- fread("input/meta/speciesWideSigP.tsv",sep = "\t")
# speInfo  <- read.table("input/mwas/GT_Pro.909species.info.v2.0.tsv", sep = "\t", header = T)
# outDir    <- "output/meta"
# outPre    <- "AcetateLCMS.EMMAX"
###

colnames(snvInfo) <- c("Species", "SNP", "V3", "BP", "Ref", "Alt")
studyWideP <- 5.42E-11

metalFile$`P-value`<-as.numeric(metalFile$`P-value`)
metalFile$StdErr<-as.numeric(metalFile$StdErr)
metalFile$HetPVal<-as.numeric(metalFile$HetPVal)
metalFile$`P-value`[metalFile$`P-value` < 1.0000000001e-310] <- 1.0000000001e-310
metalFile$Allele1<-metalFile$Allele1 %>% toupper()
metalFile$Allele2<-metalFile$Allele2 %>% toupper()

gwas.colname <- c("Algorithm", "Phenotype", "CHR", "SNP", "BP","A1","A2","AF1", "AF2","MISSING_CT", "OBS_CT","BETA","SE","P")

# dmp
gwas.file.dmp <- paste(gwasDir,"/dmp/dmp.",phenName,".",Tool,".mwas",sep = "")
if(file.exists(gwas.file.dmp)){
  gwas.dmp <- fread(gwas.file.dmp)[,c(1, 3, 4:15)]
}else{
  gwas.dmp <- matrix(ncol = 14) %>% as.data.frame
  colnames(gwas.dmp) <- gwas.colname
}

# lld1
gwas.file.lld1 <- paste(gwasDir,"/lld1/lld1.",phenName,".",Tool,".mwas",sep = "")
if(file.exists(gwas.file.lld1)){
  gwas.lld1 <- fread(gwas.file.lld1)[,c(1, 3, 4:15)]
}else{
  gwas.lld1 <- matrix(ncol = 14) %>% as.data.frame
  colnames(gwas.lld1) <- gwas.colname
}

# 500fg_fsk
gwas.file.500fg_fsk <- paste(gwasDir,"/500fg_fsk/500fg_fsk.",phenName,".",Tool,".mwas",sep = "")
if(file.exists(gwas.file.500fg_fsk)){
  gwas.500fg_fsk <- fread(gwas.file.500fg_fsk)[,c(1, 3, 4:15)]
}else{
  gwas.500fg_fsk <- matrix(ncol = 14) %>% as.data.frame
  colnames(gwas.500fg_fsk) <- gwas.colname
}

# 300ob
gwas.file.300ob <- paste(gwasDir,"/300ob/300ob.",phenName,".",Tool,".mwas",sep = "")
if(file.exists(gwas.file.300ob)){
  gwas.300ob <- fread(gwas.file.300ob)[,c(1, 3, 4:15)]
}else{
  gwas.300ob <- matrix(ncol = 14) %>% as.data.frame
  colnames(gwas.300ob) <- gwas.colname
}

# ibd
gwas.file.ibd <- paste(gwasDir,"/ibd/ibd.",phenName,".",Tool,".mwas",sep = "")
if(file.exists(gwas.file.ibd)){
  gwas.ibd <- fread(gwas.file.ibd)[,c(1, 3, 4:15)]
}else{
  gwas.ibd <- matrix(ncol = 14) %>% as.data.frame
  colnames(gwas.ibd) <- gwas.colname
}

# 300tzfg
gwas.file.300tzfg <- paste(gwasDir,"/300tzfg/300tzfg.",phenName,".",Tool,".mwas",sep = "")
if(file.exists(gwas.file.300tzfg)){
  gwas.300tzfg <- fread(gwas.file.300tzfg)[,c(1, 3, 4:15)]
}else{
  gwas.300tzfg <- matrix(ncol = 14) %>% as.data.frame
  colnames(gwas.300tzfg) <- gwas.colname
}

# Merge
colnames(gwas.dmp)[8:14]       <- gwas.colname[8:14] %>% paste(".dmp", sep = "")
colnames(gwas.lld1)[8:14]      <- gwas.colname[8:14] %>% paste(".lld1", sep = "")
colnames(gwas.300ob)[8:14]     <- gwas.colname[8:14] %>% paste(".300ob", sep = "")
colnames(gwas.500fg_fsk)[8:14] <- gwas.colname[8:14] %>% paste(".500fg_fsk", sep = "")
colnames(gwas.ibd)[8:14]       <- gwas.colname[8:14] %>% paste(".ibd", sep = "")
colnames(gwas.300tzfg)[8:14]   <- gwas.colname[8:14] %>% paste(".300tzfg", sep = "")

gwas.all <- full_join(gwas.dmp, gwas.lld1[,c(4,8:14)], by = "SNP") %>% dplyr::filter(!is.na(SNP)) %>%
  full_join(., gwas.300ob[,c(4,8:14)], by = "SNP") %>% dplyr::filter(!is.na(SNP)) %>%
  full_join(., gwas.500fg_fsk[,c(4,8:14)], by = "SNP") %>% dplyr::filter(!is.na(SNP)) %>%
  full_join(., gwas.ibd[,c(4,8:14)], by = "SNP") %>% dplyr::filter(!is.na(SNP)) %>%
  full_join(., gwas.300tzfg[,c(4,8:14)], by = "SNP") %>% dplyr::filter(!is.na(SNP))

gwas.alg <- ifelse(Tool=="EMMAX", "LMM-REML", ifelse(Tool=="GCTA", "HE", "WGR"))

#gwas.all$Algorithm <- unique(na.omit(gwas.all$Algorithm))[1]
gwas.all$Algorithm <-gwas.alg
gwas.all$Phenotype <- phenName
gwas.all$CHR <- gwas.all$SNP %>% str_replace_all("_.*", "")

gwas.all$Available_cohort_N <- (!is.na(gwas.all[,c("P.dmp", "P.lld1","P.300ob", "P.500fg_fsk", "P.ibd", "P.300tzfg")])) %>% rowSums 
gwas.all$Available_cohort <- paste(ifelse(!is.na(gwas.all$P.dmp), "dmp", "NA"),
                                   ifelse(!is.na(gwas.all$P.lld1), "lld1", "NA"),
                                   ifelse(!is.na(gwas.all$P.300ob), "300ob", "NA"),
                                   ifelse(!is.na(gwas.all$P.500fg_fsk), "500fg_fsk", "NA"),
                                   ifelse(!is.na(gwas.all$P.ibd), "ibd", "NA"),
                                   ifelse(!is.na(gwas.all$P.300tzfg), "300tzfg", "NA"),
                                   sep = ",")

gwas.all$Nominal_sig_cohort_N <- ((gwas.all[,c("P.dmp", "P.lld1","P.300ob", "P.500fg_fsk", "P.ibd", "P.300tzfg")] < 0.05)) %>% rowSums(na.rm = T) 

gwas.all$Nominal_sig_cohort_direction <- paste(ifelse((gwas.all$P.dmp       < 0.05), ifelse(gwas.all$BETA.dmp       > 0, "+", "-"), "0"),
                                               ifelse((gwas.all$P.lld1      < 0.05), ifelse(gwas.all$BETA.lld1      > 0, "+", "-"), "0"),
                                               ifelse((gwas.all$P.300ob     < 0.05), ifelse(gwas.all$BETA.300ob     > 0, "+", "-"), "0"),
                                               ifelse((gwas.all$P.500fg_fsk < 0.05), ifelse(gwas.all$BETA.500fg_fsk > 0, "+", "-"), "0"),
                                               ifelse((gwas.all$P.ibd       < 0.05), ifelse(gwas.all$BETA.ibd       > 0, "+", "-"), "0"),
                                               ifelse((gwas.all$P.300tzfg   < 0.05), ifelse(gwas.all$BETA.300tzfg   > 0, "+", "-"), "0"),
                                               sep = ",")

gwas.all$Cohort_specific_SNP_studySigCohort <-paste(ifelse((gwas.all$Available_cohort_N == 1) & (!is.na(gwas.all$P.dmp))       & gwas.all$P.dmp       < studyWideP, "dmp", ""),
                                                    ifelse((gwas.all$Available_cohort_N == 1) & (!is.na(gwas.all$P.lld1))      & gwas.all$P.lld1      < studyWideP, "lld1", ""),
                                                    ifelse((gwas.all$Available_cohort_N == 1) & (!is.na(gwas.all$P.300ob))     & gwas.all$P.300ob     < studyWideP, "300ob", ""),
                                                    ifelse((gwas.all$Available_cohort_N == 1) & (!is.na(gwas.all$P.500fg_fsk)) & gwas.all$P.500fg_fsk < studyWideP, "500fg_fsk", ""),
                                                    ifelse((gwas.all$Available_cohort_N == 1) & (!is.na(gwas.all$P.ibd))       & gwas.all$P.ibd       < studyWideP, "ibd", ""),
                                                    ifelse((gwas.all$Available_cohort_N == 1) & (!is.na(gwas.all$P.300tzfg))   & gwas.all$P.300tzfg   < studyWideP, "300tzfg", ""),
                                                    sep = "")


gwas.all$SNP <- as.character(gwas.all$SNP)
metalFile$MarkerName <- as.character(metalFile$MarkerName)
speAnno$SNP <- as.character(speAnno$SNP)

################# Get full MWAS table  #####################
mwas.all <- left_join(gwas.all, metalFile, by = c("SNP" = "MarkerName"))
mwas.all <- left_join(mwas.all, speAnno, by = "SNP")

mwas.all$A2 <- match(mwas.all$SNP, snvInfo$SNP) %>% snvInfo$Ref[.]
mwas.all$A1 <- match(mwas.all$SNP, snvInfo$SNP) %>% snvInfo$Alt[.]
mwas.all$BP <- match(mwas.all$SNP, snvInfo$SNP) %>% snvInfo$BP[.] %>% as.integer()
mwas.all.sign <- ifelse(mwas.all$A1 == mwas.all$Allele2, 1, -1)
mwas.all$Effect <- mwas.all$Effect * mwas.all.sign

# Support by how many cohorts (how many cohorts have the same direction to meta-analysis effect size)
count_matches <- function(a, b) {
  mapply(function(str_a, str_b) {
    elements <- unlist(strsplit(str_a, split = ","))
    sum(elements == str_b, na.rm = TRUE)
  }, a, b)
}
totalDirect<-ifelse(mwas.all$Effect>0, "+", "-")
mwas.all$CohortSupportN <- count_matches(mwas.all$Nominal_sig_cohort_direction, totalDirect)

# Supported by multiple cohorts or not?
mwas.all$MultiCohortSupport<- mwas.all$CohortSupportN>=2
mwas.all$MultiCohortSupport<-as.logical(mwas.all$MultiCohortSupport)

# tmp test
mwas.all$MultiCohortSupport.tmp<-purrr::map_chr(gwas.all$Nominal_sig_cohort_direction,
                                                function(a){
                                                  # a<-"-,-,NA,NA,0"
                                                  b<-str_split(a,",") %>% unlist;
                                                  pos_n<-sum(b=="+",na.rm = T);
                                                  neg_n<-sum(b=="-",na.rm = T);
                                                  pos_n >1 | neg_n > 1}
)

mwas.all$MISSING_CT.dmp[is.na(mwas.all$MISSING_CT.dmp)] <- 0;
mwas.all$MISSING_CT.lld1[is.na(mwas.all$MISSING_CT.lld1)] <- 0;
mwas.all$MISSING_CT.300ob[is.na(mwas.all$MISSING_CT.300ob)] <- 0;
mwas.all$MISSING_CT.500fg_fsk[is.na(mwas.all$MISSING_CT.500fg_fsk)] <- 0;
mwas.all$MISSING_CT.ibd[is.na(mwas.all$MISSING_CT.ibd)] <- 0;
mwas.all$MISSING_CT.300tzfg[is.na(mwas.all$MISSING_CT.300tzfg)] <- 0;

mwas.all$OBS_CT.dmp[is.na(mwas.all$OBS_CT.dmp)] <- 0;
mwas.all$OBS_CT.lld1[is.na(mwas.all$OBS_CT.lld1)] <- 0;
mwas.all$OBS_CT.300ob[is.na(mwas.all$OBS_CT.300ob)] <- 0;
mwas.all$OBS_CT.500fg_fsk[is.na(mwas.all$OBS_CT.500fg_fsk)] <- 0;
mwas.all$OBS_CT.ibd[is.na(mwas.all$OBS_CT.ibd)] <- 0;
mwas.all$OBS_CT.300tzfg[is.na(mwas.all$OBS_CT.300tzfg)] <- 0;

mwas.all$AF1.dmp[is.na(mwas.all$AF1.dmp)] <- 0;
mwas.all$AF1.lld1[is.na(mwas.all$AF1.lld1)] <- 0;
mwas.all$AF1.300ob[is.na(mwas.all$AF1.300ob)] <- 0;
mwas.all$AF1.500fg_fsk[is.na(mwas.all$AF1.500fg_fsk)] <- 0;
mwas.all$AF1.ibd[is.na(mwas.all$AF1.ibd)] <- 0;
mwas.all$AF1.300tzfg[is.na(mwas.all$AF1.300tzfg)] <- 0;

mwas.all$AF2.dmp[is.na(mwas.all$AF2.dmp)] <- 0;
mwas.all$AF2.lld1[is.na(mwas.all$AF2.lld1)] <- 0;
mwas.all$AF2.300ob[is.na(mwas.all$AF2.300ob)] <- 0;
mwas.all$AF2.500fg_fsk[is.na(mwas.all$AF2.500fg_fsk)] <- 0;
mwas.all$AF2.ibd[is.na(mwas.all$AF2.ibd)] <- 0;
mwas.all$AF2.300tzfg[is.na(mwas.all$AF2.300tzfg)] <- 0;

mwas.all$MISSING_CT <- mwas.all$MISSING_CT.dmp+mwas.all$MISSING_CT.lld1+mwas.all$MISSING_CT.300ob+mwas.all$MISSING_CT.500fg_fsk+mwas.all$MISSING_CT.ibd+mwas.all$MISSING_CT.300tzfg
mwas.all$OBS_CT <- mwas.all$OBS_CT.dmp+mwas.all$OBS_CT.lld1+mwas.all$OBS_CT.300ob+mwas.all$OBS_CT.500fg_fsk+mwas.all$OBS_CT.ibd+mwas.all$OBS_CT.300tzfg
mwas.all$AF1 <- (mwas.all$OBS_CT.dmp*mwas.all$AF1.dmp + mwas.all$OBS_CT.lld1*mwas.all$AF1.lld1 + mwas.all$OBS_CT.300ob*mwas.all$AF1.300ob + mwas.all$OBS_CT.500fg_fsk*mwas.all$AF1.500fg_fsk + mwas.all$OBS_CT.ibd*mwas.all$AF1.ibd+mwas.all$OBS_CT.300tzfg*mwas.all$AF1.300tzfg)/mwas.all$OBS_CT
mwas.all$AF2 <- 1 - mwas.all$AF1
mwas.all$LOG10P <- -log10(mwas.all$`P-value`)

stdMwasMeta.tmp <- mwas.all %>% 
  dplyr::filter(Available_cohort_N>=2) %>% 
  dplyr::select(Algorithm, Phenotype, CHR, SNP, BP, A1, A2, AF1, AF2, MISSING_CT, OBS_CT, Effect, StdErr, `P-value`, LOG10P)
colnames(stdMwasMeta.tmp) <- c("Algorithm", "Phenotype", "CHR", "SNP", "BP", "A1", "A2", "AF1", "AF2", "MISSING_CT", "OBS_CT",
                           "BETA", "SE", "P", "LOG10P")

stdMwasSgl.tmp <-  mwas.all %>% 
  dplyr::filter(Available_cohort_N == 1 & (!is.na(BETA.dmp))) %>% 
  dplyr::select(Algorithm, Phenotype, CHR, SNP, BP, A1, A2, AF1.dmp, AF2.dmp, MISSING_CT.dmp, OBS_CT.dmp, BETA.dmp, SE.dmp, P.dmp)
colnames(stdMwasSgl.tmp) <- c("Algorithm", "Phenotype", "CHR", "SNP", "BP", "A1", "A2", "AF1", "AF2", "MISSING_CT", "OBS_CT", "BETA", "SE", "P")
stdMwasSgl.tmp$LOG10P <- -log10(stdMwasSgl.tmp$P)

if(!dir.exists(paste(outDir,sep = "/"))){dir.create(paste(outDir,sep = "/"))}
if(!dir.exists(paste(outDir,phenName,sep = "/"))){dir.create(paste(outDir,phenName,sep = "/"))}
if(!dir.exists(paste(outDir,phenName,Tool,sep = "/"))){dir.create(paste(outDir,phenName,Tool,sep = "/"))}
write.table(mwas.all, paste(paste(outDir,phenName,Tool,sep = "/"), "/", phenName, ".", Tool, ".mwas.full", sep = ""), sep = "\t", row.names = F, col.names = T, quote = F)

################# Get MWAS summary  #####################
metaSumm <- data.frame(
  N.SNP    = nrow(mwas.all),
  N.SNP.detectedInMultiCohort = sum(mwas.all$Available_cohort_N >= 2, na.rm = T),
  studyWideSigP = studyWideP,
  
  N.SNP.multiCohortSupport = sum(mwas.all$MultiCohortSupport, na.rm = T),
  N.SNP.multiCohortSupport.metaAnalysisStudyWideSig       = sum(mwas.all$MultiCohortSupport & mwas.all$`P-value`<studyWideP, na.rm = T),
  N.SNP.multiCohortSupport.metaAnalysisStudyWideSig.nohet = sum(mwas.all$MultiCohortSupport & mwas.all$`P-value`<studyWideP & mwas.all$HetPVal>0.05, na.rm = T),
  Lowest.P.meta            = min(mwas.all$`P-value`[mwas.all$MultiCohortSupport=="TRUE"], na.rm = T),
  Lowest.P.meta.nohet      = min(mwas.all$`P-value`[mwas.all$MultiCohortSupport=="TRUE" & mwas.all$HetPVal>0.05], na.rm = T),
  TopSNV.meta             = dplyr::arrange(mwas.all[mwas.all$MultiCohortSupport=="TRUE",], `P-value`)$SNP[1:5]       %>% paste(collapse = ";"),
  TopGene.meta             = dplyr::arrange(mwas.all[mwas.all$MultiCohortSupport=="TRUE",], `P-value`)$Gene[1:5]       %>% paste(collapse = ";"),
  TopAnnotation.meta       = dplyr::arrange(mwas.all[mwas.all$MultiCohortSupport=="TRUE",], `P-value`)$Annotation[1:5] %>% paste(collapse = ";"),
  TopImpact.meta             = dplyr::arrange(mwas.all[mwas.all$MultiCohortSupport=="TRUE",], `P-value`)$Imact[1:5]   %>% paste(collapse = ";"),
  
  N.SNP.detectedIn1Cohort.DMP    = sum(mwas.all$Available_cohort_N == 1 & (!is.na(mwas.all$BETA.dmp)), na.rm = T),
  N.SNP.detectedIn1Cohort.DMP.studyWideSig = sum(mwas.all$Available_cohort_N == 1 & (!is.na(mwas.all$BETA.dmp)) & (mwas.all$P.dmp < studyWideP), na.rm = T),
  Lowest.P.singleCohort.DMP      = min(mwas.all$P.dmp[mwas.all$Available_cohort_N == 1 & (!is.na(mwas.all$BETA.dmp)) ], na.rm = T),
  Lowest.P.singleCohort.nohet    = min(mwas.all$P.dmp[mwas.all$Available_cohort_N == 1 & (!is.na(mwas.all$BETA.dmp)) & mwas.all$HetPVal>0.05], na.rm = T),
  TopSNV.singleCohort.DMP       = dplyr::arrange(mwas.all[mwas.all$Available_cohort_N == 1 & (!is.na(mwas.all$BETA.dmp)),], P.dmp)$SNP[1:5]       %>% paste(collapse = ";"),
  TopGene.singleCohort.DMP       = dplyr::arrange(mwas.all[mwas.all$Available_cohort_N == 1 & (!is.na(mwas.all$BETA.dmp)),], P.dmp)$Gene[1:5]       %>% paste(collapse = ";"),
  TopAnnotation.singleCohort.DMP = dplyr::arrange(mwas.all[mwas.all$Available_cohort_N == 1 & (!is.na(mwas.all$BETA.dmp)),], P.dmp)$Annotation[1:5] %>% paste(collapse = ";"),
  TopImpact.singleCohort.DMP     = dplyr::arrange(mwas.all[mwas.all$Available_cohort_N == 1 & (!is.na(mwas.all$BETA.dmp)),], P.dmp)$Imact[1:5]     %>% paste(collapse = ";")
) %>% t %>% as.data.frame()

metaSumm<- data.frame(Phenotype = phenName,
                      Tool = Tool,
                      Parameter = rownames(metaSumm),
                      Value = metaSumm$V1)
write.table(metaSumm, paste(paste(outDir,phenName,Tool,sep = "/"), "/", "meta.",phenName, ".", Tool, ".allSumm.tsv", sep = ""), sep = "\t", row.names = F, col.names = T, quote = F)

################# Get per-species meta-analysis summary  #####################
metaSpeList <- unique(stdMwasMeta.tmp$CHR) %>% sort
stdMwasMeta    <- NULL
stdMwasMetaClump <- NULL
stdMetaSumm    <- NULL
metaSummAction    <- NULL
mwasMetaSigDetail <- NULL
for (i in metaSpeList) {
  #  i <- metaSpeList[140]
  cat("Summarizing meta-analysis for", phenName, "in",i,"\n")
  if(!dir.exists(paste(outDir,phenName,sep = "/"))){dir.create(paste(outDir,phenName,sep = "/"))}
  if(!dir.exists(paste(outDir,phenName,Tool,sep = "/"))){dir.create(paste(outDir,phenName,Tool,sep = "/"))}
  if(!dir.exists(paste(outDir,phenName,Tool,i,sep = "/"))){dir.create(paste(outDir,phenName,Tool,i,sep = "/"))}
  
  speWideSigP <- speP %>% dplyr::filter(Chromosome == i & Phenotype == phenName) %>% dplyr::select(P_cutoff) %>% as.numeric()
  stdMwasMeta_i <- stdMwasMeta.tmp %>% dplyr::filter(CHR == i)
  mwasMetaDetail_i    <- mwas.all %>% dplyr::filter(CHR == i & MultiCohortSupport == TRUE & `P-value` < 0.05)
  mwasMetaSigDetail_i <- mwas.all %>% dplyr::filter(CHR == i & MultiCohortSupport == TRUE & `P-value` < studyWideP)
  write.table(mwasMetaSigDetail_i, paste(paste(outDir,phenName,Tool, i,sep = "/"), "/", "meta.",i, ".", phenName, ".", Tool, ".metaAnalySig.mwas.full", sep = ""),
              sep = "\t", row.names = F, col.names = T, quote = F)
  mwasMetaSigDetail <- rbind(mwasMetaSigDetail, mwasMetaSigDetail_i)
  
  # genomic inflation factor
  gwasChisq_i <- qchisq(stdMwasMeta_i$P, 1, lower.tail = F)
  gwasLambda_i <- median(gwasChisq_i) / qchisq(0.5,1)
  
  # Genomic control correction
  adjustedChisq_i <- gwasChisq_i / gwasLambda_i
  adjustedP_i <- 1 - pchisq(adjustedChisq_i, df = 1)
  adjustedP_i[adjustedP_i < 1.0000000001e-310] <- 1.0000000001e-310
  
  stdMwasMeta_i <- data.frame(stdMwasMeta_i,
                              correctedP = adjustedP_i,
                              correctedLOG10P = -log10(adjustedP_i),
                              Gene       = stdMwasMeta_i$SNP %>% match(speAnno$SNP) %>% speAnno$Gene[.], 
                              Annotation = stdMwasMeta_i$SNP %>% match(speAnno$SNP) %>% speAnno$Annotation[.], 
                              Impact     = stdMwasMeta_i$SNP %>% match(speAnno$SNP) %>% speAnno$Imact[.]
  )
  
  stdMwasMeta <- rbind(stdMwasMeta, stdMwasMeta_i)

  write.table(stdMwasMeta_i,      paste(paste(outDir,phenName,Tool, i,sep = "/"), "/", "meta.",i, ".", phenName, ".", Tool, ".mwas", sep = ""),
              sep = "\t", row.names = F, col.names = T, quote = F)
  # SNVs for clumping
  stdMwasMetaClump_i <- match(mwasMetaDetail_i$SNP, stdMwasMeta_i$SNP) %>% stdMwasMeta_i[.,]
  stdMwasMetaClump <- rbind(stdMwasMetaClump, stdMwasMetaClump_i)
  
  write.table(stdMwasMetaClump_i, paste(paste(outDir,phenName,Tool, i,sep = "/"), "/", "meta.",i, ".", phenName, ".", Tool, ".forClump.mwas", sep = ""),
              sep = "\t", row.names = F, col.names = T, quote = F)
  
  ## Summary
  stdMetaSumm_i <- data.frame(
    meanN.sample = mean(stdMwasMeta_i$OBS_CT, na.rm = T),
    N.SNP    = nrow(stdMwasMeta_i),
    Lambda   = gwasLambda_i,
    StudyWideSigP = studyWideP,
    SpeciesWideSigP = speWideSigP,
    Lowest.P           = min(stdMwasMeta_i$P, na.rm = T),
    N.SNP.studyWideSig = sum(stdMwasMeta_i$P < studyWideP, na.rm = T),
    N.SNP.speWideSig  = sum(stdMwasMeta_i$P < speWideSigP, na.rm = T),
    Lowest.P.corrected           = min(stdMwasMeta_i$correctedP, na.rm = T),
    N.SNP.studyWideSig.corrected = sum(stdMwasMeta_i$correctedP < studyWideP, na.rm = T),
    N.SNP.speWideSig.corrected  = sum(stdMwasMeta_i$correctedP < speWideSigP, na.rm = T),
    TopGene = dplyr::arrange(stdMwasMeta_i, P)$Gene[1:5] %>% paste(collapse = ";"),
    TopAnnotation = dplyr::arrange(stdMwasMeta_i, P)$Annotation[1:5] %>% paste(collapse = ";"),
    TopImpact = dplyr::arrange(stdMwasMeta_i, P)$Impact[1:5] %>% paste(collapse = ";"),
    Algorithm = Tool
  ) %>% t %>% as.data.frame()
  
  stdMetaSumm_i<- data.frame(Study = "meta-analysis",
                             Species = i,
                             Phenotype = phenName,
                             Parameter = rownames(stdMetaSumm_i),
                             Value = stdMetaSumm_i$V1)
  stdMetaSumm <- rbind(stdMetaSumm, stdMetaSumm_i)
  
  # iniMetaSummSpe[Initial species-level meta-analysis summary **.species.meta.summ.tsv**]
  write.table(stdMetaSumm_i,      paste(paste(outDir,phenName,Tool, i,sep = "/"), "/", "meta.",i, ".", phenName, ".", Tool, ".summ.tsv", sep = ""), sep = "\t", row.names = F, col.names = T, quote = F)
  
  
  #### Visualization ####
  annotationType <- c("Start_or_stop_codon","Missense_variant","Synonymous_variant", "Non_protein_coding")
  annotationCol <- c("#E64B35", "#00A087", "#3C5488","#71361d") # "#00A087" "#3C5488"
  
  #### Visualization based on original P-values ####
  ## Manhattan plot
  p_manhattan_i <- ggplot(stdMwasMeta_i, aes(BP, LOG10P))+
    geom_hline(yintercept=-log10(studyWideP), linetype="dashed", color = "red")+
    geom_hline(yintercept=-log10(speWideSigP), linetype="dashed", color = "orange")+
    geom_point(aes(color = Impact), alpha = 0.5)+ #aes(size = ifelse(AF1 < 1-AF1, AF1, 1-AF1) ),color = "#235789"
    xlim(0, as.numeric(speInfo$Reference.Genome.Size[match(i, speInfo$Species.ID)]))+
    scale_y_continuous(expand = c(0,0.2))+
    scale_color_manual(breaks = annotationType,
                       values = annotationCol)+
    labs(x = "Genomic position (bp)",
         y = expression(paste("-log"[10],"(", italic(P),")"))) +
    ggtitle(paste("Meta-analysis", phenName, speInfo$NameID[match(i, speInfo$Species.ID)], sep = ", "))+
    theme_classic()+
    theme(legend.position = "none")
  
  ## Q-Q plot
  ci <- 0.95
  nSNPs <- nrow(stdMwasMeta_i)
  
  plotdata <- data.frame(
    observed = -log10(sort(stdMwasMeta_i$P)),
    expected = -log10(ppoints(nSNPs)),
    clower   = -log10(qbeta(p = (1 - ci) / 2, shape1 = seq(nSNPs), shape2 = rev(seq(nSNPs)))),
    cupper   = -log10(qbeta(p = (1 + ci) / 2, shape1 = seq(nSNPs), shape2 = rev(seq(nSNPs))))
  )
  
  p_qq_i <-ggplot(plotdata, aes(x = expected, y = observed)) +
    geom_ribbon(aes(ymax = cupper, ymin = clower), fill = "#e5446d", alpha = 0.2) +
    geom_point(color = "#4dbbd5", alpha = 0.7)+
    geom_segment(data = . %>% filter(expected == max(expected)), 
                 aes(x = 0, xend = expected, y = 0, yend = expected),
                 linewidth = 1.25, alpha = 0.5, color = "#e5446d", lineend = "round") +
    labs(x = expression(paste("Expected -log"[10],"(", italic(P),")")),
         y = expression(paste("Observed -log"[10],"(", italic(P),")"))) +
    ggtitle(paste("Lambda = ", round(gwasLambda_i, digits = 3), sep = ""))+
    theme_linedraw()
  
  p_manhattan_qq_i <- plot_grid(p_manhattan_i,p_qq_i,align = "hv",
                                rel_widths = c(1, 0.5),
                                ncol = 2,label_size = 8,vjust = 0)
  
  #### Visualization based on corrected P-values ####
  ## Manhattan plot
  p_manhattan_corrected_i <- ggplot(stdMwasMeta_i, aes(BP, correctedLOG10P))+
    geom_hline(yintercept=-log10(studyWideP), linetype="dashed", color = "red")+
    geom_hline(yintercept=-log10(speWideSigP), linetype="dashed", color = "orange")+
    geom_point(aes(color = Impact), alpha = 0.5)+ #aes(size = ifelse(AF1 < 1-AF1, AF1, 1-AF1) ),color = "#235789"
    xlim(0, as.numeric(speInfo$Reference.Genome.Size[match(i, speInfo$Species.ID)]))+
    scale_y_continuous(expand = c(0,0.2))+
    scale_color_manual(breaks = annotationType,
                       values = annotationCol)+
    labs(x = "Genomic position (bp)",
         y = expression(paste("-log"[10],"(", italic(P),")"))) +
    ggtitle(paste("Meta-analysis", phenName, speInfo$NameID[match(i, speInfo$Species.ID)], sep = ", "))+
    theme_classic()+
    theme(legend.position = "none")
  
  ## Q-Q plot
  ci <- 0.95
  nSNPs <- nrow(stdMwasMeta_i)
  
  plotdata_corrected <- data.frame(
    observed = -log10(sort(stdMwasMeta_i$correctedP)),
    expected = -log10(ppoints(nSNPs)),
    clower   = -log10(qbeta(p = (1 - ci) / 2, shape1 = seq(nSNPs), shape2 = rev(seq(nSNPs)))),
    cupper   = -log10(qbeta(p = (1 + ci) / 2, shape1 = seq(nSNPs), shape2 = rev(seq(nSNPs))))
  )
  
  p_qq_corrected_i <-ggplot(plotdata_corrected, aes(x = expected, y = observed)) +
    geom_ribbon(aes(ymax = cupper, ymin = clower), fill = "#e5446d", alpha = 0.2) +
    geom_point(color = "#4dbbd5", alpha = 0.7)+
    geom_segment(data = . %>% filter(expected == max(expected)), 
                 aes(x = 0, xend = expected, y = 0, yend = expected),
                 linewidth = 1.25, alpha = 0.5, color = "#e5446d", lineend = "round") +
    labs(x = expression(paste("Expected -log"[10],"(", italic(P),")")),
         y = expression(paste("Observed -log"[10],"(", italic(P),")"))) +
    ggtitle(paste("Lambda = ", round(1, digits = 3), sep = ""))+
    theme_linedraw()
  
  p_manhattan_qq_corrected <- plot_grid(
    p_manhattan_i,p_qq_i,
    p_manhattan_corrected_i, p_qq_corrected_i,
    align = "hv",rel_widths = c(1, 0.5),ncol = 2,nrow = 2,label_size      = 8,vjust = 0)
  
  options(bitmapType='cairo')
  png(paste(paste(outDir,phenName,Tool, i,sep = "/"), "/", "meta.", i,".", phenName, ".", Tool, ".manhattan.qq.png", sep = ""), width = 10, height = 7, units = "in",res = 600)
  print(p_manhattan_qq_corrected)
  dev.off()
  
  pdf(paste(paste(outDir,phenName,Tool, i,sep = "/"), "/", "meta.", i,".", phenName, ".", Tool, ".manhattan.qq.pdf", sep = ""), width = 10, height = 7)
  print(p_manhattan_qq_corrected)
  dev.off()
  
  # Next action mark file
  clumpSign <- ifelse(sum(stdMwasMetaClump_i$P < studyWideP, na.rm = T)>0, TRUE, FALSE)
  metaSummAction_i <- rbind(stdMetaSumm_i, c("meta-analysis", i, phenName, "DoClumping", clumpSign))
  metaSummAction <- rbind(metaSummAction, metaSummAction_i)
  
  write.table(metaSummAction_i,   paste(paste(outDir,phenName,Tool, i,sep = "/"), "/", "meta.",i, ".", phenName, ".", Tool, ".summ.action.tsv", sep = ""), sep = "\t", row.names = F, col.names = T, quote = F)
}

# stdMwasMeta[Meta-analysis results **.mwas**]
write.table(stdMwasMeta,      paste(paste(outDir,phenName,Tool,sep = "/"), "/", "meta.", phenName, ".", Tool, ".mwas", sep = ""),
            sep = "\t", row.names = F, col.names = T, quote = F)

# detailedSigMeta[Detailed meta-analysis significant results **.detailed.meta**]
write.table(stdMwasMetaClump, paste(paste(outDir,phenName,Tool,sep = "/"), "/", "meta.", phenName, ".", Tool, ".forClump.mwas", sep = ""),
            sep = "\t", row.names = F, col.names = T, quote = F)

# iniMetaSumm[Initial Meta-analysis summary **.meta.summ.tsv**]
write.table(stdMetaSumm,      paste(paste(outDir,phenName,Tool,sep = "/"), "/", "meta.", phenName, ".", Tool, ".summ.tsv", sep = ""), sep = "\t", row.names = F, col.names = T, quote = F)
write.table(metaSummAction,   paste(paste(outDir,phenName,Tool,sep = "/"), "/", "meta.", phenName, ".", Tool, ".summ.action.tsv", sep = ""), sep = "\t", row.names = F, col.names = T, quote = F)

#mwasMetaSigDetail
write.table(mwasMetaSigDetail, paste(paste(outDir,phenName,Tool,sep = "/"), "/", "meta.", phenName, ".", Tool, ".metaAnalySig.mwas.full", sep = ""),
            sep = "\t", row.names = F, col.names = T, quote = F)

# Prepare for permutation test
df.dmp <- mwasMetaSigDetail %>% dplyr::select(1:7,ends_with("dmp"),"Effect");
colnames(df.dmp) <- colnames(df.dmp) %>% str_replace_all(".dmp", "")
if(nrow(df.dmp)>0){df.dmp$Cohort<-"dmp"}
if(nrow(df.dmp)>0){df.dmp$Tool<-Tool;}

df.lld1 <- mwasMetaSigDetail %>% dplyr::select(1:7,ends_with("lld1"),"Effect");
colnames(df.lld1) <- colnames(df.lld1) %>% str_replace_all(".lld1", "")
if(nrow(df.lld1)>0){df.lld1$Cohort<-"lld1"}
if(nrow(df.lld1)>0){df.lld1$Tool<-Tool;}

df.300ob <- mwasMetaSigDetail %>% dplyr::select(1:7,ends_with("300ob"),"Effect");
colnames(df.300ob) <- colnames(df.300ob) %>% str_replace_all(".300ob", "")
if(nrow(df.300ob)>0){df.300ob$Cohort<-"300ob"}
if(nrow(df.300ob)>0){df.300ob$Tool<-Tool;}

df.500fg_fsk <- mwasMetaSigDetail %>% dplyr::select(1:7,ends_with("500fg_fsk"),"Effect");
colnames(df.500fg_fsk) <- colnames(df.500fg_fsk) %>% str_replace_all(".500fg_fsk", "")
if(nrow(df.500fg_fsk)>0){df.500fg_fsk$Cohort<-"500fg_fsk"}
if(nrow(df.500fg_fsk)>0){df.500fg_fsk$Tool<-Tool;}

df.ibd <- mwasMetaSigDetail %>% dplyr::select(1:7,ends_with("ibd"),"Effect");
colnames(df.ibd) <- colnames(df.ibd) %>% str_replace_all(".ibd", "")
if(nrow(df.ibd)>0){df.ibd$Cohort<-"ibd"}
if(nrow(df.ibd)>0){df.ibd$Tool<-Tool;}

df.300tzfg <- mwasMetaSigDetail %>% dplyr::select(1:7,ends_with("300tzfg"),"Effect");
colnames(df.300tzfg) <- colnames(df.300tzfg) %>% str_replace_all(".300tzfg", "")
if(nrow(df.300tzfg)>0){df.300tzfg$Cohort<-"300tzfg"}
if(nrow(df.300tzfg)>0){df.300tzfg$Tool<-Tool;}

df.all <- rbind(df.dmp, df.lld1,  df.300ob,df.500fg_fsk, df.ibd,   df.300tzfg) %>%
  dplyr::filter(BETA*Effect >0 & P < 0.05)

write.table(df.all, paste(paste(outDir,phenName,Tool,sep = "/"), "/", "meta.", phenName, ".", Tool, ".metaAnalySig.mwas.full.long", sep = ""),
            sep = "\t", row.names = F, col.names = T, quote = F)

################# Get per-species single-cohort (DMP) summary  #####################
sglSpeList <- unique(stdMwasSgl.tmp$CHR) %>% sort
stdMwasSgl    <- NULL
stdMwasSglClump <- NULL
stdSglSumm    <- NULL
sglSummAction    <- NULL
mwasSglSigDetail <- NULL

for (i in sglSpeList) {
  #  i <- sglSpeList[1]
  cat("Summarizing sgl-analysis for", phenName, "in",i,"\n")
  if(!dir.exists(paste(outDir,phenName,sep = "/"))){dir.create(paste(outDir,phenName,sep = "/"))}
  if(!dir.exists(paste(outDir,phenName,Tool,sep = "/"))){dir.create(paste(outDir,phenName,Tool,sep = "/"))}
  if(!dir.exists(paste(outDir,phenName,Tool,i,sep = "/"))){dir.create(paste(outDir,phenName,Tool,i,sep = "/"))}
  
  speWideSigP <- speP %>% dplyr::filter(Chromosome == i & Phenotype == phenName) %>% dplyr::select(P_cutoff) %>% as.numeric()
  stdMwasSgl_i <- stdMwasSgl.tmp %>% dplyr::filter(CHR == i)
  mwasSglDetail_i    <- mwas.all %>% dplyr::filter(CHR == i & P.dmp < 0.05       & Available_cohort_N == 1) # sgl.
  mwasSglSigDetail_i <- mwas.all %>% dplyr::filter(CHR == i & P.dmp < studyWideP & Available_cohort_N == 1)
  write.table(mwasSglSigDetail_i, paste(paste(outDir,phenName,Tool, i,sep = "/"), "/", "dmp.",i, ".", phenName, ".", Tool, ".sglAnalySig.mwas.full", sep = ""),
              sep = "\t", row.names = F, col.names = T, quote = F)
  mwasSglSigDetail <- rbind(mwasSglSigDetail, mwasSglSigDetail_i)
  
  
  # genomic inflation factor
  gwasChisq_i <- qchisq(stdMwasSgl_i$P, 1, lower.tail = F)
  gwasLambda_i <- median(gwasChisq_i) / qchisq(0.5,1)
  
  # Genomic control correction
  adjustedChisq_i <- gwasChisq_i / gwasLambda_i
  adjustedP_i <- 1 - pchisq(adjustedChisq_i, df = 1)
  adjustedP_i[adjustedP_i < 1.0000000001e-310] <- 1.0000000001e-310
  
  stdMwasSgl_i <- data.frame(stdMwasSgl_i,
                             correctedP = adjustedP_i,
                             correctedLOG10P = -log10(adjustedP_i),
                             Gene       = stdMwasSgl_i$SNP %>% match(speAnno$SNP) %>% speAnno$Gene[.], 
                             Annotation = stdMwasSgl_i$SNP %>% match(speAnno$SNP) %>% speAnno$Annotation[.], 
                             Impact     = stdMwasSgl_i$SNP %>% match(speAnno$SNP) %>% speAnno$Imact[.]
  )
  
  stdMwasSgl <- rbind(stdMwasSgl, stdMwasSgl_i)

  write.table(stdMwasSgl_i,      paste(paste(outDir,phenName,Tool, i,sep = "/"), "/", "dmp.",i, ".", phenName, ".", Tool, ".mwas", sep = ""), # sgl.
              sep = "\t", row.names = F, col.names = T, quote = F)
  # SNVs for clumping
  stdMwasSglClump_i <- match(mwasSglDetail_i$SNP, stdMwasSgl_i$SNP) %>% stdMwasSgl_i[.,]
  stdMwasSglClump <- rbind(stdMwasSglClump, stdMwasSglClump_i)
  
  write.table(stdMwasSglClump_i, paste(paste(outDir,phenName,Tool, i,sep = "/"), "/", "dmp.",i, ".", phenName, ".", Tool, ".forClump.mwas", sep = ""), # sgl.
              sep = "\t", row.names = F, col.names = T, quote = F)
  
  ## Summary
  stdSglSumm_i <- data.frame(
    meanN.sample = mean(stdMwasSgl_i$OBS_CT, na.rm = T),
    N.SNP    = nrow(stdMwasSgl_i),
    Lambda   = gwasLambda_i,
    StudyWideSigP = studyWideP,
    SpeciesWideSigP = speWideSigP,
    Lowest.P           = min(stdMwasSgl_i$P, na.rm = T),
    N.SNP.studyWideSig = sum(stdMwasSgl_i$P < studyWideP, na.rm = T),
    N.SNP.speWideSig  = sum(stdMwasSgl_i$P < speWideSigP, na.rm = T),
    Lowest.P.corrected           = min(stdMwasSgl_i$correctedP, na.rm = T),
    N.SNP.studyWideSig.corrected = sum(stdMwasSgl_i$correctedP < studyWideP, na.rm = T),
    N.SNP.speWideSig.corrected  = sum(stdMwasSgl_i$correctedP < speWideSigP, na.rm = T),
    TopGene = dplyr::arrange(stdMwasSgl_i, P)$Gene[1:5] %>% paste(collapse = ";"),
    TopAnnotation = dplyr::arrange(stdMwasSgl_i, P)$Annotation[1:5] %>% paste(collapse = ";"),
    TopImpact = dplyr::arrange(stdMwasSgl_i, P)$Impact[1:5] %>% paste(collapse = ";"),
    Algorithm = Tool
  ) %>% t %>% as.data.frame()
  
  stdSglSumm_i<- data.frame(Study = "dmp",
                            Species = i,
                            Phenotype = phenName,
                            Parameter = rownames(stdSglSumm_i),
                            Value = stdSglSumm_i$V1)
  stdSglSumm <- rbind(stdSglSumm, stdSglSumm_i)
  
  # iniSglSummSpe[Initial species-level singel-cohort summary species.summ.tsv]
  write.table(stdSglSumm_i,      paste(paste(outDir,phenName,Tool, i,sep = "/"), "/", "dmp.",i, ".", phenName, ".", Tool, ".summ.tsv", sep = ""), sep = "\t", row.names = F, col.names = T, quote = F)
  
  
  #### Visualization ####
  annotationType <- c("Start_or_stop_codon","Missense_variant","Synonymous_variant", "Non_protein_coding")
  annotationCol <- c("#E64B35", "#00A087", "#3C5488","#71361d") # "#00A087" "#3C5488"
  
  #### Visualization based on original P-values ####
  ## Manhattan plot
  p_manhattan_i <- ggplot(stdMwasSgl_i, aes(BP, LOG10P))+
    geom_hline(yintercept=-log10(studyWideP), linetype="dashed", color = "red")+
    geom_hline(yintercept=-log10(speWideSigP), linetype="dashed", color = "orange")+
    geom_point(aes(color = Impact), alpha = 0.5)+ #aes(size = ifelse(AF1 < 1-AF1, AF1, 1-AF1) ),color = "#235789"
    xlim(0, as.numeric(speInfo$Reference.Genome.Size[match(i, speInfo$Species.ID)]))+
    scale_y_continuous(expand = c(0,0.2))+
    scale_color_manual(breaks = annotationType,
                       values = annotationCol)+
    labs(x = "Genomic position (bp)",
         y = expression(paste("-log"[10],"(", italic(P),")"))) +
    ggtitle(paste("dmp", phenName, speInfo$NameID[match(i, speInfo$Species.ID)], sep = ", "))+
    theme_classic()+
    theme(legend.position = "none")
  
  ## Q-Q plot
  ci <- 0.95
  nSNPs <- nrow(stdMwasSgl_i)
  
  plotdata <- data.frame(
    observed = -log10(sort(stdMwasSgl_i$P)),
    expected = -log10(ppoints(nSNPs)),
    clower   = -log10(qbeta(p = (1 - ci) / 2, shape1 = seq(nSNPs), shape2 = rev(seq(nSNPs)))),
    cupper   = -log10(qbeta(p = (1 + ci) / 2, shape1 = seq(nSNPs), shape2 = rev(seq(nSNPs))))
  )
  
  p_qq_i <-ggplot(plotdata, aes(x = expected, y = observed)) +
    geom_ribbon(aes(ymax = cupper, ymin = clower), fill = "#e5446d", alpha = 0.2) +
    geom_point(color = "#4dbbd5", alpha = 0.7)+
    geom_segment(data = . %>% filter(expected == max(expected)), 
                 aes(x = 0, xend = expected, y = 0, yend = expected),
                 linewidth = 1.25, alpha = 0.5, color = "#e5446d", lineend = "round") +
    labs(x = expression(paste("Expected -log"[10],"(", italic(P),")")),
         y = expression(paste("Observed -log"[10],"(", italic(P),")"))) +
    ggtitle(paste("Lambda = ", round(gwasLambda_i, digits = 3), sep = ""))+
    theme_linedraw()
  
  p_manhattan_qq_i <- plot_grid(p_manhattan_i,p_qq_i,align = "hv",
                                rel_widths = c(1, 0.5),
                                ncol = 2,label_size = 8,vjust = 0)
  
  #### Visualization based on corrected P-values ####
  ## Manhattan plot
  p_manhattan_corrected_i <- ggplot(stdMwasSgl_i, aes(BP, correctedLOG10P))+
    geom_hline(yintercept=-log10(studyWideP), linetype="dashed", color = "red")+
    geom_hline(yintercept=-log10(speWideSigP), linetype="dashed", color = "orange")+
    geom_point(aes(color = Impact), alpha = 0.5)+ #aes(size = ifelse(AF1 < 1-AF1, AF1, 1-AF1) ),color = "#235789"
    xlim(0, as.numeric(speInfo$Reference.Genome.Size[match(i, speInfo$Species.ID)]))+
    scale_y_continuous(expand = c(0,0.2))+
    scale_color_manual(breaks = annotationType,
                       values = annotationCol)+
    labs(x = "Genomic position (bp)",
         y = expression(paste("-log"[10],"(", italic(P),")"))) +
    ggtitle(paste("dmp", phenName, speInfo$NameID[match(i, speInfo$Species.ID)], sep = ", "))+
    theme_classic()+
    theme(legend.position = "none")
  
  ## Q-Q plot
  ci <- 0.95
  nSNPs <- nrow(stdMwasSgl_i)
  
  plotdata_corrected <- data.frame(
    observed = -log10(sort(stdMwasSgl_i$correctedP)),
    expected = -log10(ppoints(nSNPs)),
    clower   = -log10(qbeta(p = (1 - ci) / 2, shape1 = seq(nSNPs), shape2 = rev(seq(nSNPs)))),
    cupper   = -log10(qbeta(p = (1 + ci) / 2, shape1 = seq(nSNPs), shape2 = rev(seq(nSNPs))))
  )
  
  p_qq_corrected_i <-ggplot(plotdata_corrected, aes(x = expected, y = observed)) +
    geom_ribbon(aes(ymax = cupper, ymin = clower), fill = "#e5446d", alpha = 0.2) +
    geom_point(color = "#4dbbd5", alpha = 0.7)+
    geom_segment(data = . %>% filter(expected == max(expected)), 
                 aes(x = 0, xend = expected, y = 0, yend = expected),
                 linewidth = 1.25, alpha = 0.5, color = "#e5446d", lineend = "round") +
    labs(x = expression(paste("Expected -log"[10],"(", italic(P),")")),
         y = expression(paste("Observed -log"[10],"(", italic(P),")"))) +
    ggtitle(paste("Lambda = ", round(1, digits = 3), sep = ""))+
    theme_linedraw()
  
  p_manhattan_qq_corrected <- plot_grid(
    p_manhattan_i,p_qq_i,
    p_manhattan_corrected_i, p_qq_corrected_i,
    align = "hv",rel_widths = c(1, 0.5),ncol = 2,nrow = 2,label_size      = 8,vjust = 0)
  
  options(bitmapType='cairo')
  png(paste(paste(outDir,phenName,Tool, i,sep = "/"), "/", "dmp.",i,".", phenName, ".", Tool, ".manhattan.qq.png", sep = ""), width = 10, height = 7, units = "in",res = 600)
  print(p_manhattan_qq_corrected)
  dev.off()
  
  pdf(paste(paste(outDir,phenName,Tool, i,sep = "/"), "/", "dmp.",i,".", phenName, ".", Tool, ".manhattan.qq.pdf", sep = ""), width = 10, height = 7)
  print(p_manhattan_qq_corrected)
  dev.off()
  
  # Next action mark file
  clumpSign <- ifelse(sum(stdMwasSglClump_i$P < studyWideP, na.rm = T)>0, TRUE, FALSE)
  sglSummAction_i <- rbind(stdSglSumm_i, c("dmp", i, phenName, "DoClumping", clumpSign))
  sglSummAction <- rbind(sglSummAction, sglSummAction_i)
  
  write.table(sglSummAction_i,   paste(paste(outDir,phenName,Tool, i,sep = "/"), "/", "dmp.",i, ".", phenName, ".", Tool, ".summ.action.tsv", sep = ""), sep = "\t", row.names = F, col.names = T, quote = F)
}

# sglMwasB[Single-cohort mwas results partB **.mwas**]
write.table(stdMwasSgl,      paste(paste(outDir,phenName,Tool,sep = "/"), "/", "dmp.", phenName, ".", Tool, ".mwas", sep = ""),
            sep = "\t", row.names = F, col.names = T, quote = F)

# detailedSigSgl[Detailed single-cohort significant results **.detailed.sgl**]
write.table(stdMwasSglClump, paste(paste(outDir,phenName,Tool,sep = "/"), "/", "dmp.", phenName, ".", Tool, ".forClump.mwas", sep = ""),
            sep = "\t", row.names = F, col.names = T, quote = F)

# iniSglSumm[Initial single-cohort summary **.sgl.summ.tsv**]
write.table(stdSglSumm,      paste(paste(outDir,phenName,Tool,sep = "/"), "/", "dmp.", phenName, ".", Tool, ".summ.tsv", sep = ""), sep = "\t", row.names = F, col.names = T, quote = F)
write.table(sglSummAction,   paste(paste(outDir,phenName,Tool,sep = "/"), "/", "dmp.", phenName, ".", Tool, ".summ.action.tsv", sep = ""), sep = "\t", row.names = F, col.names = T, quote = F)

# mwasSglSigDetail
write.table(mwasSglSigDetail, paste(paste(outDir,phenName,Tool,sep = "/"), "/", "dmp.", phenName, ".", Tool, ".sglAnalySig.mwas.full", sep = ""),
            sep = "\t", row.names = F, col.names = T, quote = F)
