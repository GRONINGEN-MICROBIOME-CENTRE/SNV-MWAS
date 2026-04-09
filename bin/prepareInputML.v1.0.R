library(tidyverse)
library(data.table)

##
args        <- commandArgs(trailingOnly=TRUE)
load(args[1])
inRaw   <- as.matrix(fread(args[2], na.strings = "."),rownames = 1) %>% t
target  <- args[3]
outDir  <- args[4]
outPre  <- args[5]
##

##
# load("../../../202112_SNP_MWAS/SNP_MWAS/01.cleanData/phenotype/full_phen.RData")
# inRaw<-as.matrix(fread("input/dmp.lld1.lld2.300ob.500fg.ibd.tzfg.Age.sig.AF.tsv", na.strings = "."),rownames = 1) %>% t
# target  <- "Age"
# outDir  <- "output"
# outPre  <- "Age.phen.SNP"
##

rownames(inRaw) <- rownames(inRaw) %>% str_replace_all(".*]", "") %>% str_replace_all(":.*", "") 
colnames(inRaw) <- paste("X", colnames(inRaw), sep = "")

inRaw <- rownames(full_phen) %>% match(rownames(inRaw)) %>% inRaw[.,]
rownames(inRaw) <- rownames(full_phen) 
inRaw <- as.data.frame(inRaw)

full_data <- cbind(full_phen, inRaw)
if(!dir.exists(outDir)){dir.create(outDir)}
saveRDS(full_data, paste(outDir,"/",outPre,".rds",sep = ""))
