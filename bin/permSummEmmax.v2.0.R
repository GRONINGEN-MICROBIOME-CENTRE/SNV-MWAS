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
# Only filter out rows where beta (effect size) is NA, not all NAs
emmaxRes <- emmaxRes[!is.na(emmaxRes$b), ]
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

# Dynamic calculation of permutation columns
# Find the actual number of permutation columns (excluding the first 5 metadata columns)
n_perm_cols <- ncol(gwasP) - 5
perm_start_col <- 6
perm_end_col <- perm_start_col + n_perm_cols - 1

cat("Number of permutation columns:", n_perm_cols, "\n")
cat("Permutation column range:", perm_start_col, "to", perm_end_col, "\n")

gwasP$Perm.P <- NA
for (i in 1:nrow(gwasP)) {
  #  i<-1
  # Use dynamic column range instead of hardcoded 6:1005
  # Get permutation data for this SNP, excluding NAs
  perm_data <- as.numeric(gwasP[i, perm_start_col:perm_end_col])
  perm_data <- perm_data[!is.na(perm_data)]
  
  if (length(perm_data) > 0) {
    # Compare with the first permutation (original data)
    original_beta <- perm_data[1]
    if (!is.na(original_beta)) {
      extreme_count_i <- sum(abs(perm_data) >= abs(original_beta))
      gwasP$Perm.P[i] <- extreme_count_i / length(perm_data)
    }
  }
}
gwasP <- gwasP %>% dplyr::select(Algorithm, Study, Phenotype, CHR, SNP, Perm.P)
gwasP$Tool <- "EMMAX"
write.table(gwasP, paste(outDir,"/",outPre,".perm",sep = ""), sep = "\t", row.names = F, col.names = T, quote = F)
