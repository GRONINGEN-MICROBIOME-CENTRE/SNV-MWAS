library(data.table)
library(tidyverse)

args   <- commandArgs(trailingOnly=TRUE)
meta.EMMAX.metaAnalySig.qc <- fread(args[1],sep = "\t", header = T, check.names = F)
phen   <- args[2]
tagSnv <- args[3]
outDir <- args[4]

#phen   <- signal.df$Phenotype[1]
#tagSnv <- signal.df$TagSNV[1]
#outDir <- "test"

signal.snv     <- meta.EMMAX.metaAnalySig.qc %>% dplyr::filter(Phenotype==phen & TagSnv == tagSnv) %>% dplyr::select(SNP)
signal.snv$Chr <- signal.snv$SNP %>% str_replace_all("_.*", "") 
signal.snv$Pos <- signal.snv$SNP %>% str_replace_all(".*_", "") %>% as.integer()

signal.snv.df   <- signal.snv %>% dplyr::arrange(Pos) %>% dplyr::select(Chr, Pos)
signal.snv.list <- signal.snv %>% dplyr::arrange(Pos) %>% dplyr::select(SNP)

write.table(signal.snv.df, 
            paste(outDir, "/", phen, ".", tagSnv, ".tsv", sep = ""), sep = "\t", row.names = F, col.names = F, quote = F)
write.table(signal.snv.list, 
            paste(outDir, "/", phen, ".", tagSnv, ".list", sep = ""), sep = "\t", row.names = F, col.names = F, quote = F)

signal.effect <- paste(phen, signal.snv.list$SNP) %>% match(paste(meta.EMMAX.metaAnalySig.qc$Phenotype, meta.EMMAX.metaAnalySig.qc$SNP)) %>% meta.EMMAX.metaAnalySig.qc[.,] %>% dplyr::select(Phenotype, SNP,CHR, BP, A1, A2, Effect, StdErr, P.value, OBS_CT)
write.table(signal.effect, 
            paste(outDir, "/", phen, ".", tagSnv, ".rss.tsv", sep = ""), sep = "\t", row.names = F, col.names = T, quote = F)

