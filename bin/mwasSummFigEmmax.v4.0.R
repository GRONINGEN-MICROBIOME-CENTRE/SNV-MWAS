.libPaths("/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/opt/miniforge3/envs/R/lib/R/library")
library(tidyverse)
library(cowplot)

args     <- commandArgs(trailingOnly=TRUE)
speInfo  <- read.table(args[1], sep = "\t", header = T)
cohort   <- as.character(args[2])
speId    <- as.character(args[3])
phenName <- as.character(args[4])
emmaxRes     <- read.table(args[5], header = F)
emmaxGcount  <- read.csv2(args[6], sep = "\t", header = T, check.names = F)
emmaxAfreq   <- read.csv2(args[7], sep = "\t", header = T, check.names = F)
speAnno  <- read.csv2(args[8],sep = "\t", header = F)
geneAnno <- read.csv2(args[9],sep = "\t", header = F)
outDir   <- as.character(args[10])
outPre   <- as.character(args[11])

## test
# speInfo  <- read.table("input/mwas/GT_Pro.909species.info.v2.0.tsv", sep = "\t", header = T)
# cohort   <- "300ob"
# speId    <- "100002"
# phenName <- "BetaBlockers"
# emmaxRes  <- read.table("input/mwas/300ob.100002.BetaBlockers.EMMAX.ps", header = F)
# emmaxGcount  <- read.csv2("input/mwas/300ob.100002.BetaBlockers.EMMAX.geno0.9.maf0.05.inter.gcount", sep = "\t", header = T, check.names = F)
# emmaxAfreq  <- read.csv2("input/mwas/300ob.100002.BetaBlockers.EMMAX.geno0.9.maf0.05.inter.afreq", sep = "\t", header = T, check.names = F)
# speAnno  <- read.csv2("input/mwas/anno.100002.tsv",sep = "\t", header = F)
# geneAnno <- read.csv2("input/mwas/100002.gff3",sep = "\t", header = F)
# outDir   <- "output/mwas"
# outPre   <- "300ob.100002.BetaBlockers"
## test



## Clean gff3 file
geneAnno$ID <- geneAnno$V9 %>% str_replace_all(";.*", "") %>% str_replace_all("ID=", "")
geneAnno$Name <- geneAnno$V9 %>% str_replace_all(".*Name=", "") %>% str_replace_all(";.*", "") %>% str_replace_all("ID=", "")


## Clean result
colnames(emmaxRes) <- c("SNP", "b", "se", "p")
emmaxRes <- na.omit(emmaxRes)
emmaxRes$p[emmaxRes$p < 1.0000000001e-310] <- 1.0000000001e-310
studyWideSigP <- 5.42E-11
speWideSigP <- 0.05/length(emmaxRes$p)

## Convert to plink1.9 format GWAS output
emmaxRes$p <- as.numeric(emmaxRes$p)

# genomic inflation factor
gwasChisq <- qchisq(emmaxRes$p, 1, lower.tail = F)
gwasLambda <- median(gwasChisq) / qchisq(0.5,1)

# Genomic control correction
adjustedChisq <- gwasChisq / gwasLambda
adjustedP <- 1 - pchisq(adjustedChisq, df = 1)
adjustedP[adjustedP < 1.0000000001e-310] <- 1.0000000001e-310

gwasResPlink <- data.frame(Algorithm = 'LMM-REML',
                           Study     = cohort,
                           Phenotype = phenName, 
                           CHR = speId,
                           SNP = emmaxRes$SNP,
                           BP  = emmaxRes$SNP %>% str_replace_all(".*_", "") %>% as.integer(),
                           A1  = emmaxRes$SNP %>% match(emmaxGcount$`#ID`) %>% emmaxGcount$REF[.],
                           A2  = emmaxRes$SNP %>% match(emmaxGcount$`#ID`) %>% emmaxGcount$ALT[.],
                           AF1 = emmaxRes$SNP %>% match(emmaxAfreq$`#ID`) %>% emmaxAfreq$REF_FREQ[.] %>% as.numeric,
                           AF2 = emmaxRes$SNP %>% match(emmaxAfreq$`#ID`) %>% emmaxAfreq$ALT_FREQS[.] %>% as.numeric,
                           MISSING_CT = emmaxRes$SNP %>% match(emmaxGcount$`#ID`) %>% emmaxGcount$MISSING_CT[.],
                           OBS_CT     = emmaxRes$SNP %>% match(emmaxGcount$`#ID`) %>% emmaxGcount$OBS_CT[.],
                           BETA = emmaxRes$b,
                           SE   = emmaxRes$se,
                           P        = emmaxRes$p,
                           LOG10P   = -log10(emmaxRes$p),
                           correctedP      = adjustedP,
                           correctedLOG10P = -log10(adjustedP),
                           Gene       = emmaxRes$SNP %>% match(speAnno$V2) %>% speAnno$V3[.], 
                           Annotation = emmaxRes$SNP %>% match(speAnno$V2) %>% speAnno$V3[.] %>% match(geneAnno$ID) %>% geneAnno$Name[.], 
                           Impact     = emmaxRes$SNP %>% match(speAnno$V2) %>% speAnno$V4[.] 
                           ) %>% dplyr::filter(AF2 > 0.05 & AF2 < 0.95 & OBS_CT > 30 )

write.table(gwasResPlink, paste(outDir,"/",outPre,".mwas",sep = ""), sep = "\t", row.names = F, col.names = T, quote = F)

# genomic inflation factor
gwasChisq <- qchisq(gwasResPlink$P, 1, lower.tail = F)
gwasLambda <- median(gwasChisq) / qchisq(0.5,1)

# Genomic control correction
adjustedChisq <- gwasChisq / gwasLambda
gwasResPlink$correctedP <- 1 - pchisq(adjustedChisq, df = 1)
gwasResPlink$correctedP[gwasResPlink$correctedP < 1.0000000001e-310] <- 1.0000000001e-310
gwasResPlink$correctedLOG10P = -log10(gwasResPlink$correctedP)

## Summary
gwasSumm <- data.frame(
  meanN.sample = mean(gwasResPlink$OBS_CT, na.rm = T),
  N.SNP    = nrow(gwasResPlink),
  Lambda   = gwasLambda,
  StudyWideSigP = studyWideSigP,
  SpeciesWideSigP = speWideSigP,
  Lowest.P           = min(gwasResPlink$P, na.rm = T),
  N.SNP.studyWideSig = sum(gwasResPlink$P < studyWideSigP, na.rm = T),
  N.SNP.speWideSig  = sum(gwasResPlink$P < speWideSigP, na.rm = T),
  Lowest.P.corrected           = min(gwasResPlink$correctedP, na.rm = T),
  N.SNP.studyWideSig.corrected = sum(gwasResPlink$correctedP < studyWideSigP, na.rm = T),
  N.SNP.speWideSig.corrected  = sum(gwasResPlink$correctedP < speWideSigP, na.rm = T),
  TopGene = dplyr::arrange(gwasResPlink, P)$Gene[1:5] %>% paste(collapse = ";"),
  TopAnnotation = dplyr::arrange(gwasResPlink, P)$Annotation[1:5] %>% paste(collapse = ";"),
  TopImpact = dplyr::arrange(gwasResPlink, P)$Impact[1:5] %>% paste(collapse = ";"),
  Algorithm = "LMM-REML"
  ) %>% t %>% as.data.frame()

gwasSumm<- data.frame(Study = cohort,
                      Species = speId,
                      Phenotype = phenName,
                      Parameter = rownames(gwasSumm),
                      Value = gwasSumm$V1)
write.table(gwasSumm, paste(outDir,"/",outPre,".summ.tsv",sep = ""), sep = "\t", row.names = F, col.names = T, quote = F)


#### Visualization ####
annotationType <- c("Start_or_stop_codon","Missense_variant","Synonymous_variant", "Non_protein_coding")
annotationCol <- c("#E64B35", "#00A087", "#3C5488","#71361d") # "#00A087" "#3C5488"

#### Visualization based on original P-values ####
## Manhattan plot
p_manhattan <- ggplot(gwasResPlink, aes(BP, LOG10P))+
  geom_hline(yintercept=-log10(studyWideSigP), linetype="dashed", color = "red")+
  geom_hline(yintercept=-log10(speWideSigP), linetype="dashed", color = "orange")+
  geom_point(aes(color = Impact), alpha = 0.5)+ #aes(size = ifelse(AF1 < 1-AF1, AF1, 1-AF1) ),color = "#235789"
  xlim(0, as.numeric(speInfo$Reference.Genome.Size[match(speId, speInfo$Species.ID)]))+
  scale_y_continuous(expand = c(0,0.2))+
  scale_color_manual(breaks = annotationType,
                     values = annotationCol)+
  labs(x = "Genomic position (bp)",
       y = expression(paste("-log"[10],"(", italic(P),")"))) +
  ggtitle(paste(cohort, phenName, speInfo$NameID[match(speId, speInfo$Species.ID)], sep = ", "))+
  theme_classic()+
  theme(legend.position = "none")

## Q-Q plot
ci <- 0.95
nSNPs <- nrow(gwasResPlink)

plotdata <- data.frame(
  observed = -log10(sort(gwasResPlink$P)),
  expected = -log10(ppoints(nSNPs)),
  clower   = -log10(qbeta(p = (1 - ci) / 2, shape1 = seq(nSNPs), shape2 = rev(seq(nSNPs)))),
  cupper   = -log10(qbeta(p = (1 + ci) / 2, shape1 = seq(nSNPs), shape2 = rev(seq(nSNPs))))
)

p_qq <-ggplot(plotdata, aes(x = expected, y = observed)) +
  geom_ribbon(aes(ymax = cupper, ymin = clower), fill = "#e5446d", alpha = 0.2) +
  geom_point(color = "#4dbbd5", alpha = 0.7)+
  geom_segment(data = . %>% filter(expected == max(expected)), 
               aes(x = 0, xend = expected, y = 0, yend = expected),
               linewidth = 1.25, alpha = 0.5, color = "#e5446d", lineend = "round") +
  labs(x = expression(paste("Expected -log"[10],"(", italic(P),")")),
       y = expression(paste("Observed -log"[10],"(", italic(P),")"))) +
  ggtitle(paste("Lambda = ", round(gwasLambda, digits = 3), sep = ""))+
  theme_linedraw()

p_manhattan_qq <- plot_grid(p_manhattan,p_qq,align = "hv",
                            rel_widths = c(1, 0.5),
                            ncol = 2,label_size = 8,vjust = 0)

#### Visualization based on corrected P-values ####
## Manhattan plot
p_manhattan_corrected <- ggplot(gwasResPlink, aes(BP, correctedLOG10P))+
  geom_hline(yintercept=-log10(studyWideSigP), linetype="dashed", color = "red")+
  geom_hline(yintercept=-log10(speWideSigP), linetype="dashed", color = "orange")+
  geom_point(aes(color = Impact), alpha = 0.5)+ #aes(size = ifelse(AF1 < 1-AF1, AF1, 1-AF1) ),color = "#235789"
  xlim(0, as.numeric(speInfo$Reference.Genome.Size[match(speId, speInfo$Species.ID)]))+
  scale_y_continuous(expand = c(0,0.2))+
  scale_color_manual(breaks = annotationType,
                     values = annotationCol)+
  labs(x = "Genomic position (bp)",
       y = expression(paste("-log"[10],"(", italic(P),")"))) +
  ggtitle(paste(cohort, phenName, speInfo$NameID[match(speId, speInfo$Species.ID)], sep = ", "))+
  theme_classic()+
  theme(legend.position = "none")

## Q-Q plot
ci <- 0.95
nSNPs <- nrow(gwasResPlink)

plotdata_corrected <- data.frame(
  observed = -log10(sort(gwasResPlink$correctedP)),
  expected = -log10(ppoints(nSNPs)),
  clower   = -log10(qbeta(p = (1 - ci) / 2, shape1 = seq(nSNPs), shape2 = rev(seq(nSNPs)))),
  cupper   = -log10(qbeta(p = (1 + ci) / 2, shape1 = seq(nSNPs), shape2 = rev(seq(nSNPs))))
)

p_qq_corrected <-ggplot(plotdata_corrected, aes(x = expected, y = observed)) +
  geom_ribbon(aes(ymax = cupper, ymin = clower), fill = "#e5446d", alpha = 0.2) +
  geom_point(color = "#4dbbd5", alpha = 0.7)+
  geom_segment(data = . %>% filter(expected == max(expected)), 
               aes(x = 0, xend = expected, y = 0, yend = expected),
               linewidth = 1.25, alpha = 0.5, color = "#e5446d", lineend = "round") +
  labs(x = expression(paste("Expected -log"[10],"(", italic(P),")")),
       y = expression(paste("Observed -log"[10],"(", italic(P),")"))) +
  ggtitle(paste("Lambda = ", round(1, digits = 3), sep = ""))+
  theme_linedraw()

p_manhattan_qq_corrected <- plot_grid(
  p_manhattan,p_qq,
  p_manhattan_corrected, p_qq_corrected,
  align = "hv",rel_widths = c(1, 0.5),ncol = 2,nrow = 2,label_size      = 8,vjust = 0)

options(bitmapType='cairo')
png(paste(outDir,"/",outPre,".manhattan.qq.png",sep = ""), width = 10, height = 7, units = "in",res = 600)
print(p_manhattan_qq_corrected)
dev.off()

pdf(paste(outDir,"/",outPre,".manhattan.qq.pdf",sep = ""), width = 10, height = 7)
print(p_manhattan_qq_corrected)
dev.off()
