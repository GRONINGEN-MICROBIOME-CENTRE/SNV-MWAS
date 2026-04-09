library(data.table)
library(tidyverse)

args   <- commandArgs(trailingOnly=TRUE)
ds     <- as.matrix(fread(args[1], na.strings = "."), rownames=1)
outDir <- as.character(args[2])
outPre <- as.character(args[3])

colnames(ds) <- colnames(ds) %>% str_replace_all(".*]", "") %>% str_replace_all(":.*", "")
ds <- t(ds)

if(!dir.exists(outDir)){dir.create(outDir)}
write.table(ds, paste(outDir,"/",outPre,".reformat.tsv",sep = ""), sep = "\t", row.names = T, col.names = T, quote = F)
# save(ds, file = paste(outDir,"/",outPre,".reformat.RData",sep = ""))

