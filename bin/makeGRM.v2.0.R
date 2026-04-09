library(tidyverse)

## convert distance matrix to GCTA grm file
make_grm<-function(inMat,marker_n){
  grm.bin<-data.frame(matrix(NA, nrow = nrow(inMat)*(nrow(inMat)+1)/2, ncol = 4))
  grm.bin[1,]<-c(1, 1, marker_n[1,1], inMat[1,1]) # corrected in v2.0
  for (i in c(2:nrow(inMat))) {
    grm_start<-i*(i-1)/2+1
    grm_end  <-i*(i+1)/2
    grm.bin[c(grm_start:grm_end),1]<-i
    grm.bin[c(grm_start:grm_end),2]<-c(1:i)
    grm.bin[c(grm_start:grm_end),3]<-marker_n[i, 1:i]
    grm.bin[c(grm_start:grm_end),4]<-inMat[i,1:i]
  }
  return(grm.bin)
}


args   <- commandArgs(trailingOnly=TRUE)
inDist <- args[1]
inN    <- args[2]
outDir <- args[3]
outPre <- args[4]

load(inDist)
load(inN)

n.dist<-n.dist[match(rownames(snp.dist), rownames(n.dist)), match(colnames(snp.dist), colnames(n.dist))]

snp.relat<-1-snp.dist
save(snp.relat, file = paste(outDir,"/",outPre,".similarity.RData",sep = ""))
write.table(snp.relat, paste(outDir,"/",outPre,".similarity.tsv",sep = ""), sep = "\t", row.names = T, col.names = T, quote = F)

grmBin<-make_grm(snp.relat, n.dist) # convert dissimilarity to similarity, and make grm
grmId<-data.frame(fid=rownames(snp.dist),
                  iid=rownames(snp.dist))
write.table(grmId, paste(outDir,"/",outPre,".grm.id",sep = ""),sep = "\t",row.names = F,col.names = F,quote = F)
write.table(grmBin, paste(outDir,"/",outPre,".grm",sep = ""), sep = "\t",row.names = F,col.names = F,quote = F)


