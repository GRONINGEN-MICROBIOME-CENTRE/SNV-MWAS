library(tidyverse)
library(snplist)
library(data.table)

args    <- commandArgs(trailingOnly=TRUE)
funcInfo<-fread(args[1])
load(args[2])
outDir  <-args[3]
outPre  <-args[4]

colnames(funcInfo)<-c("Chr", "Start", "End", "Gene", "Function")
funcInfo<-funcInfo[funcInfo$Gene %in% names(geneset)]

func_list<-unique(funcInfo$Function)
func_name<-NULL
function_info<-NULL

j<-1
for (i in func_list) {
  snp <- funcInfo$Gene[funcInfo$Function == i] %>% match(names(geneset)) %>% geneset[.] %>% unlist %>% as.vector %>% unique 
  if(!is.null(snp) & length(snp)>0){
    function_info[[j]]<-snp
    func_name[j]<-i
    j<-j+1
  }
}
names(function_info)<-func_name
exportPLINKSet(function_info,paste(outDir,"/",outPre,".set",sep = ""))

