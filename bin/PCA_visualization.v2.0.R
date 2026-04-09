library(tidyverse)
library(ggsci)

args    <- commandArgs(trailingOnly=TRUE)
pca     <- read.table(args[1],sep = "\t",header = T, row.names = "IID")
eig     <- read.table(args[2])
cohort  <- read.table(args[3],header = F)
speInfo <- read.table(args[4],sep = "\t",header = T, check.names = F)
species <- args[5]
outDir  <- args[6]
outPre  <- args[7]

colnames(pca)<-colnames(pca)%>%str_replace_all(".*Axis", "Axis")
cohort<-cohort[match(rownames(pca), cohort$V1),]
cohort_order<-c("dmp", "lld1", "lld2_apk","lld2_fsk", "500fg_apk", "500fg_fsk", "300ob","ibd",  "300tzfg")
cohort_label<-c("DMP", "LLD1", "LLD2-APK","LLD2-FSK", "500FG-APK", "500FG-FSK", "300OB", "IBD", "300TZFG")
cohort_color<-c(pal_material("grey")(6)[c(6)],                 # 300TZFG
                pal_material("red")(6)[c(5)],                  # IBD
                pal_material("amber")(6)[c(5)],                # 300OOB
                pal_material("indigo")(6)[c(3,5)],             # 500FG-FSK 500FG-APK
                pal_material("cyan")(6)[c(5)],                 # LLD2-FSK
                pal_material("light-blue")(6)[c(3,5)],         # LLD2-APK LLD1
                pal_material("light-green")(6)[c(5)]) %>% rev  # DMP


cohort$V2<-factor(cohort$V2,levels = cohort_order)

p_pcoa<-ggplot(pca,aes(Axis.1, Axis.2,fill = cohort$V2, color = cohort$V2))+
  geom_point(size = 1,alpha = 0.5)+
  stat_ellipse(aes(group = cohort$V2, fill = cohort$V2, color = cohort$V2),
               type = "norm",linetype = 2,geom = "polygon",alpha = 0.05,show.legend = F)+
  ggtitle(match(species, speInfo$`Species ID`) %>% speInfo$NameID[.])+
  xlab(paste("PC1=",round(100*eig$V1[1],digits = 2),"%",sep = ""))+
  ylab(paste("PC2=",round(100*eig$V1[2],digits = 2),"%",sep = ""))+
  scale_color_manual(name=NULL, 
                     breaks = cohort_order,
                     labels = cohort_label,
                     values = cohort_color)+
  scale_fill_manual(name=NULL, 
                    breaks = cohort_order,
                    labels = cohort_label,
                    values = cohort_color)+
  theme(plot.title = element_text(size=10, face="italic"),
        plot.subtitle = element_text(vjust = 1), 
        plot.caption = element_text(vjust = 1), 
        axis.line.x =  element_line(),
        axis.line.y = element_line(),
        legend.position = 'bottom',
        legend.title = element_blank(),
        legend.key = element_rect(fill = NA), 
        panel.grid.major = element_line(colour = NA),
        panel.grid.minor = element_line(colour = NA),
        panel.background = element_rect(fill = NA))
p_pcoa<-ggExtra::ggMarginal(p_pcoa, type = "histogram", groupColour = F, groupFill = TRUE,
                            xparams = list(bins = 50, alpha = 0.5,position = 'identity', color = 'white'),
                            yparams = list(bins = 50, alpha = 0.5,position = 'identity', color = 'white'))

pdf(paste(outDir,"/",outPre,".PCA.pdf",sep = ""), height = 5, width = 4.5)
print(p_pcoa)
dev.off()

