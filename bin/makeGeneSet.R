library(tidyverse)
library(snplist)
library(data.table)

args    <- commandArgs(trailingOnly=TRUE)

gene_info<-fread(args[1])
colnames(gene_info)<-c("gene", "chr", "start", "end")
gene_info<-gene_info[!duplicated(gene_info$gene),]

snp_list<-fread(args[2])
colnames(snp_list)<-c("rsid")

snp_info<-fread(args[3])
colnames(snp_info)<-c("rsid", "chr", "pos")

outDir  <-args[4]
outPre  <-args[5]

setGeneTable(gene_info)
setSNPTable(snp_info)
geneset <- makeGeneSet(as.data.frame(snp_list))

save(geneset, file = paste(outDir,"/",outPre,".RData",sep = ""))
exportPLINKSet(geneset,paste(outDir,"/",outPre,".set",sep = ""))

