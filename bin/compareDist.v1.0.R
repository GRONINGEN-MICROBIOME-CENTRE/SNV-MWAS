library(tidyverse)
library(vegan)

args          <- commandArgs(trailingOnly=TRUE)
load(args[1]);snp.dist.noprune <- snp.dist
load(args[2]);snp.dist.prune   <- snp.dist
outDir <- args[3]
outPre <- args[4]

## test
#outDir        <- "output"
#outPre        <- "104639"
##

inter.id <- intersect(rownames(snp.dist.noprune), rownames(snp.dist.prune))
snp.dist.noprune <- snp.dist.noprune[inter.id, inter.id]
snp.dist.prune   <- snp.dist.prune[inter.id, inter.id]

# Mantel test 
mantel.res <- mantel(snp.dist.noprune, snp.dist.prune, permutations = 9999, na.rm = TRUE)
mantel.summ <- data.frame(
  IntersectN  = length(inter.id),
  Mantel.R    = mantel.res$statistic,
  Mantel.P    = mantel.res$signif,
  Permutation = mantel.res$permutations
) %>% t %>% as.data.frame()
mantel.summ<- data.frame(SpeciesID   = outPre,
                     Parameter = rownames(mantel.summ),
                     Value = mantel.summ$V1)
write.table(mantel.summ, paste(outDir,"/",outPre,".compare.summ.tsv",sep = ""), sep = "\t", row.names = F, col.names = T, quote = F)

# Visualization
dist.compare <- data.frame(Dist.noprune = snp.dist.noprune[lower.tri(snp.dist.noprune, diag = FALSE)],
                           Dist.prune   =   snp.dist.prune[lower.tri(snp.dist.prune,   diag = FALSE)])

pdf(paste(outDir,"/",outPre,".compare.pdf",sep = ""), width = 5, height = 5)
ggplot(dist.compare, aes(x=Dist.noprune, y=Dist.prune) ) +
  stat_density_2d(aes(fill = ..density..), geom = "raster", contour = FALSE) +
  scale_fill_distiller(palette=4, direction=1) +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_continuous(expand = c(0, 0)) +
  theme(legend.position='none') +
  annotation_custom(grid::linesGrob(gp = grid::gpar(col = 'red', lty = 2, lwd = 3)))+
  xlab("Distance without pruning")+
  ylab("Distance with pruning")+
  ggtitle(paste(outPre, ", R=", signif(mantel.res$statistic, digits = 4),", P=",mantel.res$signif,sep = ""))
dev.off()