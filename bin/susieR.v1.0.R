library(data.table)
library(tidyverse)
library(susieR)

long_to_kinship_matrix <- function(rel_df, id_col1 = "id1", id_col2 = "id2", kin_col = "kinship", diag_value = 1) {
  # Check if specified columns exist in the dataframe
  if (!all(c(id_col1, id_col2, kin_col) %in% colnames(rel_df))) {
    stop("Specified column names do not exist in the dataframe.")
  }
  
  # Get all unique sample IDs
  all_ids <- unique(c(rel_df[[id_col1]], rel_df[[id_col2]]))
  
  # Initialize the kinship matrix
  kin_mat <- matrix(0, nrow = length(all_ids), ncol = length(all_ids),
                    dimnames = list(all_ids, all_ids))
  
  # Fill in the matrix
  for (i in seq_len(nrow(rel_df))) {
    id1 <- rel_df[[id_col1]][i]
    id2 <- rel_df[[id_col2]][i]
    kin_val <- rel_df[[kin_col]][i]
    
    kin_mat[id1, id2] <- kin_val
    kin_mat[id2, id1] <- kin_val  # Fill symmetrically
  }
  
  # Set the diagonal values (usually 1)
  diag(kin_mat) <- diag_value
  
  return(kin_mat)
}

args   <- commandArgs(trailingOnly=TRUE)
load(args[1])
ssr <- read.table(args[2], sep = "\t", header = T)
sampleList <- read.table(args[3], header = F)
phen <- args[4]
tagSnv <- args[5]
vcor <- fread(args[6])
outDir <- args[7]
outPre <- args[8]

## test start
#load("01.cleanData/phenotype/full_phen.RData")
#ssr <- read.table("test/Sex.102287_617532.rss.tsv", sep = "\t", header = T)
#sampleList <- read.table("test/102287.Sex.sample.list", header = F)
#phen <- "Sex"
#tagSnv <- tagSnv
#vcor <- fread("test/Sex.102287_617532.vcor")
#outDir <- "test"
#outPre <- "Sex.102287_617532"
## test end

phenVar <- sampleList$V1 %>% match(rownames(full_phen)) %>% full_phen[.,phen] %>% var(na.rm = T)

vcor.wide <- vcor %>% dplyr::select(ID_A, ID_B, UNPHASED_R) %>% long_to_kinship_matrix(id_col1 = "ID_A", id_col2 = "ID_B", kin_col = "UNPHASED_R",diag_value = 1)
vcor.wide[is.na(vcor.wide)]<-0
vcor.wide<-vcor.wide[ssr$SNP,ssr$SNP]

fitted_rss1 <- NULL
for (L_val in 10:1) {
  message(sprintf("Trying susie_rss with L = %d...", L_val))
  try({
    fit_tmp <- susie_rss(
      bhat = ssr$Effect,
      shat = ssr$StdErr,
      n = round(mean(ssr$OBS_CT)),
      R = vcor.wide,
      var_y = phenVar,
      L = L_val,
      estimate_residual_variance = FALSE
    )
    
    fitted_rss1 <- fit_tmp
    message(sprintf("Success with L = %d", L_val))
    break
  }, silent = TRUE)
}

if (is.null(fitted_rss1)) {
  stop("Failed to fit susie_rss for any L from 10 down to 1.")
}else{
  
  pdf(paste(outDir,"/",outPre, ".susie.pdf", sep = ""))
  susie_plot(fitted_rss1, y="PIP",add_legend = TRUE)
  dev.off()
  
  susieRes <- ssr
  susieRes <- data.frame(TagSNV = tagSnv,
                         susieRes,
                         PIP = fitted_rss1$pip)
  
  write.table(susieRes, paste(outDir,"/",outPre, ".susie.tsv", sep = ""), sep = "\t", row.names = F, col.names = T, quote = F)
}
