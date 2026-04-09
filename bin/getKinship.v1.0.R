.libPaths("/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/opt/Anaconda3/envs/R/lib/R/library")
library(data.table)
library(tidyverse)

args        <- commandArgs(trailingOnly=TRUE)
load(args[1])
sample.list <- read.table(args[2])
outDir  <- args[3]
outPre  <- args[4]

## test
# load("input/101429.similarity.RData")
# sample.list <- read.table("../../../202112_SNP_MWAS/SNP_MWAS/00.rawData/cohortList/lld2_fsk.list")
# outDir  <- "output"
# outPre  <- "lld2_fsk.101429"
## test

# Kinship tables for EMMAX input
kinship <- snp.relat[match(sample.list$V1, rownames(snp.relat)),
                     match(sample.list$V1, colnames(snp.relat))]
rownames(kinship) <- sample.list$V1
colnames(kinship) <- sample.list$V1
write.table(kinship, paste(outDir,"/",outPre,".kinf", sep = ""), sep = "\t", row.names = F, col.names = F,quote = F)
