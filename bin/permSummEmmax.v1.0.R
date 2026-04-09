.libPaths("/scratch/p290416/opt/miniforge3/envs/R/lib/R/library")
library(tidyverse)
library(cowplot)

args     <- commandArgs(trailingOnly=TRUE)
cohort   <- as.character(args[1])
speId    <- as.character(args[2])
phenName <- as.character(args[3])
emmaxRes <- read.table(args[4], header = F)
outDir   <- as.character(args[5])
outPre   <- as.character(args[6])

## test
# cohort   <- "dmp"
# speId    <- "102274"
# phenName <- "NO2"
# emmaxRes  <- read.table("input/permRes/NO2/EMMAX/dmp.102274.NO2.EMMAX.ps", header = F)
# outDir   <- "output/mwas"
# outPre   <- "dmp.102274.NO2"
## test

## Clean result
colnames(emmaxRes) <- c("SNP", "b", "se", "p")
emmaxRes <- na.omit(emmaxRes)
emmaxRes$p[emmaxRes$p < 1.0000000001e-310] <- 1.0000000001e-310

gwasP.long <- data.frame(Algorithm = 'LMM-REML',
                         Study     = cohort,
                         Phenotype = phenName,
                         CHR       = speId,
                         SNP       = emmaxRes$SNP %>% sub("_[^_]+$", "", .),
                         PermOrder = emmaxRes$SNP %>% sub(".*_([^_]*)$", "\\1", .) %>% as.numeric(),
                         Beta      = emmaxRes$b
) 

gwasP <- gwasP.long %>% pivot_wider(names_from = PermOrder, values_from = Beta)
gwasP$Perm.P <- NA
for (i in 1:nrow(gwasP)) {
  #  i<-1
  extreme_count_i <- sum(abs(as.numeric(gwasP[i,6:1005])) >= abs(as.numeric(gwasP[i,6])))
  gwasP$Perm.P[i] <- extreme_count_i / 1000
}
gwasP <- gwasP %>% dplyr::select(Algorithm, Study, Phenotype, CHR, SNP, Perm.P)
gwasP$Tool <- "EMMAX"
write.table(gwasP, paste(outDir,"/",outPre,".perm",sep = ""), sep = "\t", row.names = F, col.names = T, quote = F)

