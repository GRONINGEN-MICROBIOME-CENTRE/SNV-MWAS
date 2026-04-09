.libPaths("/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/opt/Anaconda3/envs/R/lib/R/library")
library(data.table)
library(tidyverse)

qtrans<-function(x){
  k<-!is.na(x)
  k<-which(x!="-999")
  ran<-rank(as.numeric(x[k]))
  y<-qnorm((1:length(k)-0.5)/length(k))
  x[k]<-y[ran]
  x
}

args        <- commandArgs(trailingOnly=TRUE)
sample.list <- read.table(args[1])
maf         <- read.table(args[2], header = T)
grmId       <- read.table(args[3])
load(args[4])
phenInfo    <- read.table(args[5],header = T)
maf.cutoff  <- as.numeric(args[6])
pheno       <- as.character(args[7])
qcov        <- as.character(args[8])
cov         <- as.character(args[9])
outDir      <- as.character(args[10])
outPre      <- as.character(args[11])

## Test
# sample.list <- read.table("../../../202112_SNP_MWAS/SNP_MWAS/00.rawData/cohortList/lld2_fsk.list")
# maf <- read.table("../../20230810_prepareMWAS/prepareMWAS/input/MAF.101429.tsv", header = T)
# grmId <- read.table("../../20230810_prepareMWAS/prepareMWAS/input/101429.grm.id")
# load("../../../202112_SNP_MWAS/SNP_MWAS/01.cleanData/phenotype/full_phen.emmax.RData")
# phenInfo <- read.table("input/phenInfoSumm.tsv",header = T)
# maf.cutoff <- 0.9
# pheno <- "BMI"
# qcov   <- "Age,CleanReadCount"
# cov   <- "None" # Sex
# outDir  <- "output"
# outPre  <- "lld2_fsk.101429.BMI"
## Test

phenType <- "Continuous"  # match(pheno, phenInfo$UnifiedName) %>% phenInfo$ValueType[.]
full_phen <- full_phen.emmax
# Select samples dominated by 1 strain
id.1strain <- maf %>% dplyr::filter(Quantile_0.2 > maf.cutoff) %>% dplyr::select(ID) 

# Phenotype
if(cov != "None"){
  covList <- cov %>% str_split(",") %>% unlist
}else{
  covList <- NULL
}

if(qcov != "None"){
  qcovList <- qcov %>% str_split(",") %>% unlist
}else{
  qcovList <- NULL
}
pheno.cov <- c(covList,qcovList, pheno)
pheno.cov.df <- full_phen[sample.list$V1, pheno.cov] %>% na.omit()

# Intersect samples
id.1strain.grm <- intersect(grmId$V1, id.1strain$ID)
id.1strain.grm.cohort <- intersect(id.1strain.grm, sample.list$V1)
id.1strain.grm.cohort.phen <- intersect(id.1strain.grm.cohort, rownames(pheno.cov.df))
id.1strain.grm.cohort.phen.df <- data.frame(`#FID` = id.1strain.grm.cohort.phen,
                                            IID = id.1strain.grm.cohort.phen, check.names = F)

if(!dir.exists(outDir)){dir.create(outDir)}
write.table(id.1strain.grm.cohort.phen.df, paste(outDir,"/",outPre,".intersect.sample.keep", sep = ""), sep = "\t", row.names = F, col.names = T,quote = F)

# Phenotype table for EMMAX input
pheno.final <- data.frame(FID = sample.list$V1,
                          IID = sample.list$V1,
                          Phenotype = pheno.cov.df[sample.list$V1,pheno])
pheno.final$Phenotype[! pheno.final$IID %in% id.1strain.grm.cohort.phen] <- NA

# Normalization
# if(phenType == "Continuous" | phenType == "Order"){
#  pheno.final$Phenotype <- qtrans(pheno.final$Phenotype) 
# }

write.table(pheno.final, paste(outDir,"/",outPre,".phen.tsv", sep = ""), sep = "\t", row.names = F, col.names = F,quote = F)

# Covar tables for EMMAX input
if(cov != "None"){
  covar.final <- data.frame(FID = sample.list$V1,
                            IID = sample.list$V1,
                            pheno.cov.df[sample.list$V1, covList])
}else{
  covar.final <- data.frame(FID = sample.list$V1,
                            IID = sample.list$V1)
}

if(qcov != "None"){
  qcovar.final <- data.frame(FID = sample.list$V1,
                             IID = sample.list$V1,
                             pheno.cov.df[sample.list$V1, qcovList])
  for (i in 3:ncol(qcovar.final)) {
    qcovar.final[,i] <- qcovar.final[,i]  # qtrans(qcovar.final[,i]) 
  }}else{
    qcovar.final <- data.frame(FID = sample.list$V1,
                               IID = sample.list$V1)
  }

alcovar <- data.frame(covar.final, qcovar.final[,-c(1:2)])
# alcovar[!(alcovar$IID %in% id.1strain.grm.cohort.phen),3:ncol(alcovar)]<-NA
alcovar[is.na(alcovar)]<-0 # Emmax doesn't allow missing in covar table

write.table(alcovar, paste(outDir,"/",outPre,".covar.tsv", sep = ""), sep = "\t", row.names = F, col.names = F,quote = F)
