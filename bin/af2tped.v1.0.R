# .libPaths("/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/opt/Anaconda3/envs/R/lib/R/library")
library(data.table)
library(tidyverse)

args   <- commandArgs(trailingOnly=TRUE)
af     <- as.matrix(fread(args[1], na.strings = "."), rownames=1)
outDir <- as.character(args[2])
outPre <- as.character(args[3])


## test
# af <- as.matrix(fread("input/lld2_fsk.101429.geno0.9.maf0.05.AF_ALT.tsv", na.strings = "."), rownames=1)
# outDir <- "output"
# outPre <- "lld2_fsk_101429.geno0.9.maf0.05.AF_ALT"
## test

colnames(af) <- colnames(af) %>% str_replace_all(".*]", "") %>% str_replace_all(":.*", "")
# af <- t(af)

# Get tfam file
tfam <- data.frame(FID = colnames(af),
                        IID = colnames(af),
                        ID1 = NA,
                        ID2 = NA,
                        Sex = NA,
                        Phenotype = NA,
                        check.names = F)

# Get .tped file
tped <- data.table(CHR = rownames(af) %>% str_replace_all("_.*", ""),
                   SNP = rownames(af),
                   Filter  = ".",
                   Pos = rownames(af) %>% str_replace_all(".*_", ""),
                   af
                   )

if(!dir.exists(outDir)){dir.create(outDir)}
write.table(tfam, paste(outDir,"/",outPre,".tfam",sep = ""), sep = "\t", row.names = F, col.names = F, quote = F)
write.table(tped, paste(outDir,"/",outPre,".tped",sep = ""), sep = "\t", row.names = F, col.names = F, quote = F)

# save(ds, file = paste(outDir,"/",outPre,".reformat.RData",sep = ""))

