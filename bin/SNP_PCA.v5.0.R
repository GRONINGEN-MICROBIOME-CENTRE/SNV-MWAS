library(tidyverse)
library(data.table)
library(vegan)
library(ape)
library(parallelDist)
library(RcppArmadillo)
library(RcppXPtrUtils)

# Enocode missing values as -9.0 (any value except for 0,1,2)
scaledDistFuncPtr <- cppXPtr( 
  "double customDist(const arma::mat &A, const arma::mat &B) {
    auto C = (A!=-9) + (B!=-9); // Sum of shared non-missing element will be 2
    arma::uvec index = arma::find(C > 1.0); // Get indices of non-missing element shared by A and B
    if(index.n_elem>0) { // 0 can be changed to other cutoffs
      // return sqrt(arma::accu(arma::square(A.elem(index) - B.elem(index)))/(4*index.n_elem)); // scaled euclidean distance
      return arma::accu(arma::abs(A.elem(index) - B.elem(index)))/(2*index.n_elem); // scaled manhattan distance 
    } else {
      return -9.0;
    }
  }",
  depends = c("RcppArmadillo"))

sharedNumFuncPtr <- cppXPtr(
 "double customDist(const arma::mat &A, const arma::mat &B) {
  auto C = (A!=-9) + (B!=-9);
  arma::uvec index = arma::find(C > 1.0);
  return index.n_elem;
 }",
 depends = c("RcppArmadillo"))

## Remove samples with NA in distance matrix
dist_rmna<-function(inDist){
  while(sort(colSums(is.na(inDist)),decreasing = T)[1] > 0){
    rmid<-names(sort(colSums(is.na(inDist)),decreasing = T)[1])
    inDist<-inDist[-match(rmid, rownames(inDist)),-match(rmid, colnames(inDist))]
  }
  return(inDist)
}

args    <- commandArgs(trailingOnly=TRUE)
inFile  <- args[1]
cutoffN <- as.numeric(args[2])
outDir  <- args[3]
outPre  <- args[4]

inRaw<-as.matrix(fread(inFile),rownames = 1) # change in v3.0
inRaw.filtered <-inRaw %>% .[rowSums(!is.na(.))>cutoffN,]
inRaw.filtered[is.na(inRaw.filtered)] <- -9

cat("[SLOW] Matrix calculation started on", date(),"\n")

## Shared SNP number
cat("Calculating shared SNP number", date(),"\n")
n.dist<-parallelDist(inRaw.filtered, method="custom", func = sharedNumFuncPtr) %>% as.matrix
rownames(n.dist)<-rownames(inRaw.filtered);colnames(n.dist)<-rownames(inRaw.filtered)
for (i in 1:nrow(n.dist)){
  n.dist[i, i] <- sum(!is.na(inRaw[match(rownames(n.dist)[i], rownames(inRaw)),]))
}
n.dist[n.dist<cutoffN]<-NA
n.dist<-dist_rmna(n.dist)
inRaw.filtered <- inRaw.filtered[rownames(n.dist), ]

## Scaled distance
cat("Calculating distance", date(),"\n")
snp.dist<- parallelDist(inRaw.filtered, method="custom", func = scaledDistFuncPtr) %>% as.matrix 
#rownames(snp.dist)<-rownames(inRaw.filtered[c(1:100), ]);colnames(snp.dist)<-rownames(inRaw.filtered[c(1:100), ])
rownames(snp.dist)<-rownames(inRaw.filtered);colnames(snp.dist)<-rownames(inRaw.filtered)
snp.dist[snp.dist==-9.0]<-NA
snp.dist<-dist_rmna(snp.dist)
n.dist <- n.dist[rownames(snp.dist), colnames(snp.dist)]

if (!dir.exists(outDir)) {dir.create(outDir)}
save(n.dist, file = paste(outDir,"/",outPre,".N.RData",sep = ""))
write.table(n.dist, paste(outDir,"/",outPre,".N.tsv",sep = ""),sep = "\t",quote = F )
save(snp.dist, file = paste(outDir,"/",outPre,".distance.RData",sep = ""))
write.table(snp.dist, paste(outDir,"/",outPre,".distance.tsv",sep = ""),sep = "\t",quote = F )
cat("Matrix calculation finished on", date(),"\n")

## PCA
cat("PCA started on", date(),"\n")
pcoaRes<-pcoa(snp.dist, correction="cailliez")
save(pcoaRes, file = paste(outDir,"/",outPre,".pcoaRes.RData",sep = ""))
cat("PCA finished on", date(),"\n")

## Extract PCA result
if(is.null(pcoaRes$vectors.cor)){
  pcoaDf <- data.frame(pcoaRes$vectors[,c(1:20)])
  pcoaValue<-pcoaRes$values
  pcoaEig <-pcoaRes$values$Relative_eig[1:20]
}else{
  pcoaDf <- data.frame(pcoaRes$vectors.cor[,c(1:20)])
  pcoaValue<-pcoaRes$values
  pcoaEig <-pcoaRes$values$Rel_corr_eig[1:20]
}
pcoaDf<-pcoaDf[match(rownames(inRaw),rownames(pcoaDf)),]
rownames(pcoaDf)<-rownames(inRaw)
colnames(pcoaDf)<-paste("X.",outPre,".",colnames(pcoaDf),sep = "")
pcoaDf<-data.frame(IID=rownames(pcoaDf), pcoaDf)

if (!dir.exists(outDir)) {dir.create(outDir)}
write.table(pcoaDf, paste(outDir,"/",outPre,".PCs.tsv",sep = ""),sep = "\t",row.names = F,quote = F )
write.table(pcoaValue, paste(outDir,"/",outPre,".Values.tsv",sep = ""),sep = "\t",row.names = F,quote = F )
write.table(pcoaEig, paste(outDir,"/",outPre,".Eigs.tsv",sep = ""),sep = "\t",row.names = F,col.names = F,quote = F )
