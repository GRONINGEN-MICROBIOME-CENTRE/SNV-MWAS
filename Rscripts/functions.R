# =============================================================================
# Library Dependencies for SNV MWAS Analysis
# =============================================================================
# Load essential R packages for data manipulation, statistical analysis, 
# and visualization
library(tidyverse)
library(haven)
library(readxl)
library(scales)
library(caret)
library(data.table)
library(pROC)
library(car)
library(tidymodels)
library(bonsai)
library(lightgbm)
library(plyr)
library(magrittr)
library(coin)
library(permute)
library(beepr)
library(basicPlotteR)
library(psych)
library(ppcor)
library(mediation)
library(robustbase)
library(parallelDist)
library(ape)
library(metafor)

library(tidyplots)
library(wesanderson)
library(ggsci)
library(ggridges)
library(ggpubr)
library(ggrepel)
library(ggpie)
library(ggalluvial)
library(ggseqlogo)
library(ggbeeswarm)
library(ggtree)
library(ggtreeExtra)
library(ggnewscale)
library(ggdist)
library(scatterpie)
library(cowplot)
library(ComplexHeatmap)
library(ggbreak)
library(ComplexUpset)
library(viridis)
library(circlize)
library(RColorBrewer)
library(gridBase)
library(stringr)
library(purrr)
library(plot3D)
library(corrplot)


# =============================================================================
# Visualization Theme and Color Settings
# =============================================================================
# Define color palettes and visualization themes for consistent plotting

# Custom color palettes for two-color schemes
mycolor2_blue_red    <- c("#05B2DC", "#F9627D")        # Blue-red two-color palette
mycolor2_green_blue  <- c("#2EC4B6", "#235789")        # Green-blue two-color palette
# Viridis color palette (reversed) with additional white for better visualization
viridis <- c("#440154", "#3b528b", "#21918c", "#5ec962", "#fde725", "white") %>% rev

# =============================================================================
# Statistical Significance Thresholds
# =============================================================================
# Define multiple testing correction thresholds for different analysis types

studyWideP <- 3.01E-11    # Study-wide significance threshold (Bonferroni correction)
metaWideP  <- 7.34E-9     # Meta-analysis wide significance threshold
speWideP   <- 6.47E-6     # Species-level significance threshold

# Significance level labels and corresponding colors
sigLevel <- c("StudyWideSig", "MetaWideSig", "SpeWideSig")
sigCol   <- c("red", "orange", "grey50")   # Colors for different significance levels

# =============================================================================
# Variant Annotation Classifications
# =============================================================================
# Define variant annotation types according to VEP (Variant Effect Predictor) standards

# Variant annotation types in order of functional impact
annotationType <- c("stop_gained", "start_lost", "stop_lost&splice_region_variant",
                    "missense_variant", "splice_region_variant&stop_retained_variant", 
                    "start_retained_variant", "initiator_codon_variant",
                    "upstream_gene_variant", "downstream_gene_variant", "synonymous_variant")

# Corresponding impact levels for each annotation type
annotationLevel <- c("High", "High", "High",
                     "Moderate", "Moderate", "Moderate", "Moderate",
                     "Low", "Low", "Low")

# Impact classification (same as annotationLevel but kept for compatibility)
annotationImpact <- c("High", "High", "High",
                      "Moderate", "Moderate", "Moderate", "Moderate",
                      "Low", "Low", "Low") 

# Colors for each annotation type (High=red, Moderate=green, Low=blue)
annotationCol <- c("#E64B35", "#E64B35", "#E64B35",        # High impact: red
                   "#00A087", "#00A087", "#00A087", "#00A087",  # Moderate impact: green
                   "#3C5488", "#3C5488", "#3C5488")        # Low impact: blue

# Colors for impact level categories
impactLevelCol <- c("#E64B35", "#00A087", "#3C5488")  # High, Moderate, Low

# =============================================================================
# Phenotype Classifications and Color Schemes
# =============================================================================
# Define phenotype categories and associated colors for visualization

# Phenotype class categories in desired order
phenClassOrder <- c("Anthropology", "CurrentExposure", "Diet", "EarlyLifeExposure",
                    "Stool", "GeographySocioeconomics", "HealthDisease", 
                    "MedicalMeasurement", "MedicationUse", "Metabolite")

# Corresponding colors for each phenotype class
phenClassColor <- c("#257CB2", "#E93E3F", "#4F9F3B", "#FE8B15",
                    "#10aec2", "#A6CEE3", "#F68181", "#A5D981", "#F7F599", "#73489F")

# =============================================================================
# Cohort Information and Color Schemes
# =============================================================================
# Define cohort ordering, labels, and color schemes for multi-cohort analysis

# Full 9-cohort configuration (includes all cohorts with separate FSK/APK)
cohort_order      <- c("dmp", "lld1", "lld2_apk", "lld2_fsk", "500fg_apk", "500fg_fsk", "300ob", "ibd", "300tzfg")
cohort_label      <- c("DMP", "LLD1", "LLD2-APK", "LLD2-FSK", "500FG-APK", "500FG-FSK", "300OB", "IBD", "300TZFG")
cohort_title_label <- c("DMP", "LLD1", "LLD2_APK", "LLD2_FSK", "500FG_APK", "500FG_FSK", "300OB", "IBD", "300TZFG")

# Color scheme for 9-cohort configuration using material design colors
cohort_color <- c(pal_material("grey")(6)[c(6)],                 # 300TZFG: grey
                  pal_material("red")(6)[c(5)],                  # IBD: red
                  pal_material("amber")(6)[c(5)],                # 300OB: amber
                  pal_material("indigo")(6)[c(3,5)],             # 500FG-FSK, 500FG-APK: indigo variants
                  pal_material("cyan")(6)[c(5)],                 # LLD2-FSK: cyan
                  pal_material("light-blue")(6)[c(3,5)],         # LLD2-APK, LLD1: light-blue variants
                  pal_material("light-green")(6)[c(5)]) %>% rev  # DMP: light-green (reversed order)

# Simplified 6-cohort configuration (combines FSK and APK for some cohorts)
cohort_order_6       <- c("dmp", "lld1", "500fg", "300ob", "ibd", "300tzfg")
cohort_label_6       <- c("DMP", "LLD1", "500FG", "300OB", "IBD", "300TZFG")
cohort_title_label_6 <- c("DMP", "LLD1", "500FG", "300OB", "IBD", "300TZFG")

# Color scheme for 6-cohort configuration
cohort_color_6 <- c(pal_material("grey")(6)[c(6)],                 # 300TZFG: grey
                    pal_material("red")(6)[c(5)],                  # IBD: red
                    pal_material("amber")(6)[c(5)],                # 300OB: amber
                    pal_material("indigo")(6)[c(5)],               # 500FG: indigo
                    pal_material("light-blue")(6)[c(5)],           # LLD1: light-blue
                    pal_material("light-green")(6)[c(5)]) %>% rev  # DMP: light-green (reversed order)


# =============================================================================
# Statistical Utility Functions
# =============================================================================

## Calculate Standard Error
## Computes the standard error of the mean for a numeric vector
## Args:
##   x: numeric vector
## Returns: standard error value
se <- function(x) {
  x <- na.omit(x)
  sqrt(var(x) / length(x))
}

## Normal Quantile Transformation (Rank-based Inverse Normal Transformation)
## Transforms data to follow normal distribution using rank-based quantile transformation
## Commonly used in GWAS to normalize phenotype distributions
## Args:
##   x: numeric vector to transform
## Returns: transformed vector with normal distribution
qtrans <- function(x) {
  # Find valid observations (non-NA and not equal to "-999")
  k <- !is.na(x)
  k <- which(x != "-999")
  
  # Perform rank-based transformation
  ran <- rank(as.numeric(x[k]))
  y <- qnorm((1:length(k) - 0.5) / length(k))  # Generate normal quantiles
  x[k] <- y[ran]  # Assign transformed values based on ranks
  
  return(x)
}

## Remove Missing Data from Distance Matrix
## Iteratively removes rows/columns with most missing values from distance matrix
## Useful for maintaining matrix structure while removing problematic samples
## Args:
##   inDist: distance matrix with potential missing values
## Returns: cleaned distance matrix with no missing values
dist_rmna <- function(inDist) {
  # Iterate until no missing values remain
  while (sort(colSums(is.na(inDist)), decreasing = TRUE)[1] > 0) {
    # Find the row/column with most missing values
    rmid <- names(sort(colSums(is.na(inDist)), decreasing = TRUE)[1])
    
    # Remove corresponding row and column
    inDist <- inDist[-match(rmid, rownames(inDist)), 
                     -match(rmid, colnames(inDist))]
  }
  return(inDist)
}

# =============================================================================
# Meta-Analysis Function
# =============================================================================

## Perform Meta-Analysis for Multi-Cohort Association Results
## Conducts meta-analysis using random-effects models for combining results across cohorts
## Handles various meta-analysis methods with fallback options for convergence issues
## Args:
##   data: data frame containing columns: Cohort, Phenotype, Species, Beta, SE, P, N
## Returns: data frame with meta-analysis results including heterogeneity statistics
perform_meta_analysis <- function(data) {
  require(metafor)
  
  # Validate input data structure
  required_cols <- c("Cohort", "Phenotype", "Species", "Beta", "SE", "P", "N")
  if (!all(required_cols %in% colnames(data))) {
    stop("Input data missing required columns")
  }
  
  # Get all unique combinations of Phenotype and Species for meta-analysis
  unique_combinations <- unique(data[, c("Phenotype", "Species")])
  total_combinations <- nrow(unique_combinations)
  
  # Initialize results data frame structure
  results <- data.frame(
    Phenotype = character(),      # Phenotype name
    Species = character(),        # Species name
    meta_beta = numeric(),        # Meta-analysis beta coefficient
    meta_se = numeric(),          # Meta-analysis standard error
    meta_p = numeric(),           # Meta-analysis p-value
    meta_ci_lower = numeric(),    # Lower confidence interval
    meta_ci_upper = numeric(),    # Upper confidence interval
    n_cohorts = numeric(),        # Number of cohorts included
    i2 = numeric(),               # I-squared heterogeneity statistic
    q_stat = numeric(),           # Q statistic for heterogeneity
    q_p = numeric(),              # Q test p-value
    converged = logical(),        # Whether the analysis converged
    stringsAsFactors = FALSE
  )
  
  # Initialize progress tracking
  cat(sprintf("Starting meta-analysis for %d Phenotype-Species combinations\n", total_combinations))
  pb <- txtProgressBar(min = 0, max = total_combinations, style = 3)
  
  # Perform meta-analysis for each Phenotype-Species combination
  for (i in 1:nrow(unique_combinations)) {
    pheno <- unique_combinations$Phenotype[i]
    spec <- unique_combinations$Species[i]
    
    # Extract data for current combination
    current_data <- data[data$Phenotype == pheno & data$Species == spec, ]
    
    # Handle single-cohort case (no meta-analysis needed)
    if (nrow(current_data) == 1) {
      results <- rbind(results, data.frame(
        Phenotype = pheno,
        Species = spec,
        meta_beta = current_data$Beta,
        meta_se = current_data$SE,
        meta_p = current_data$P,
        meta_ci_lower = current_data$Beta - 1.96 * current_data$SE,
        meta_ci_upper = current_data$Beta + 1.96 * current_data$SE,
        n_cohorts = 1,
        i2 = 0,                    # No heterogeneity for single study
        q_stat = NA,
        q_p = NA,
        converged = TRUE,
        stringsAsFactors = FALSE
      ))
      setTxtProgressBar(pb, i)
      next
    }
    
    # Try multiple meta-analysis methods for robustness
    converged <- FALSE
    methods <- c("REML", "ML", "EB", "DL")  # Different estimation methods
    
    # Attempt meta-analysis with different methods
    for (method in methods) {
      tryCatch({
        meta_result <- rma(yi = Beta, sei = SE, data = current_data, method = method)
        converged <- TRUE
        break
      }, error = function(e) {
        # Continue to next method if current method fails
      })
    }
    
    # Fallback strategy if all methods fail
    if (!converged) {
      tryCatch({
        # Try fixed-effects model as fallback
        meta_result <- rma(yi = Beta, sei = SE, data = current_data, method = "FE")
        converged <- TRUE
      }, error = function(e) {
        # Last resort: simple average with manual calculations
        meta_result <- list(
          b = mean(current_data$Beta),
          se = sd(current_data$Beta) / sqrt(nrow(current_data)),
          pval = 2 * (1 - pnorm(abs(mean(current_data$Beta) / (sd(current_data$Beta) / sqrt(nrow(current_data)))))),
          ci.lb = mean(current_data$Beta) - 1.96 * sd(current_data$Beta) / sqrt(nrow(current_data)),
          ci.ub = mean(current_data$Beta) + 1.96 * sd(current_data$Beta) / sqrt(nrow(current_data)),
          I2 = 100,    # Set to 100% if no proper meta-analysis
          QE = NA,
          QEp = NA
        )
      })
    }
    
    # Extract and store meta-analysis results
    results <- rbind(results, data.frame(
      Phenotype = pheno,
      Species = spec,
      meta_beta = meta_result$b[1],
      meta_se = meta_result$se,
      meta_p = meta_result$pval,
      meta_ci_lower = meta_result$ci.lb,
      meta_ci_upper = meta_result$ci.ub,
      n_cohorts = nrow(current_data),
      i2 = meta_result$I2,
      q_stat = meta_result$QE,
      q_p = meta_result$QEp,
      converged = converged,
      stringsAsFactors = FALSE
    ))
    
    setTxtProgressBar(pb, i)
  }
  
  # Complete progress tracking and report results
  close(pb)
  cat("\nMeta-analysis completed!\n")
  
  # Report any convergence issues
  n_not_converged <- sum(!results$converged)
  if (n_not_converged > 0) {
    cat(sprintf("\nWarning: %d combinations did not converge with standard methods.\n", n_not_converged))
    cat("These were handled using alternative methods or simple averaging.\n")
  }
  
  return(results)
}

# =============================================================================
# Visualization Functions
# =============================================================================

## Create Custom Pie Chart with Labels
## Creates a publication-ready pie chart with automatic label positioning
## Args:
##   in1: data frame with columns 'items', 'categories', and 'value'
##   item: character string specifying which item to plot
##   mycol: vector of colors for the pie slices
## Returns: ggplot object for the pie chart
my_pie <- function(in1, item, mycol = c("#F24D4D", "#4D7EAE")) {
  require(tibble)
  require(ggsci)
  require(scales)
  require(ggrepel)
  require(forcats)
  require(scatterpie)
  
  # Filter data for the specified item and prepare for plotting
  in1.tibble <- as_tibble(subset(in1, in1$items %in% item))
  in1.tibble$categories <- fct_reorder(in1.tibble$categories, in1.tibble$value)
  in1.tibble <- in1.tibble[order(in1.tibble$value, decreasing = TRUE), ]
  
  # Calculate percentages for each category
  piepercent <- round(100 * in1.tibble$value / sum(in1.tibble$value), 2)
  
  # Create label positioning data for text annotations
  my_labels <- tibble(
    x.breaks = seq(1.3, 1.3, length.out = length(piepercent)),
    y.breaks = cumsum(in1.tibble$value) - in1.tibble$value/2,
    labels = paste(in1.tibble$categories, "\n", round(in1.tibble$value, 2), ", ", piepercent, "%", sep = ""),
    categories = in1.tibble$categories
  )
  
  # Generate pie chart with custom styling
  pdfName <- paste(item, ".pie.pdf", sep = "")
  ggplot(in1.tibble, aes(x = 1, y = value, fill = categories)) +
    ggtitle(paste(item)) +
    geom_bar(stat = "identity", color = 'white') + 
    coord_polar(theta = 'y') + 
    theme(
      legend.position = "None",
      axis.ticks = element_blank(),    # Remove axis ticks
      axis.title = element_blank(),    # Remove axis labels
      axis.text.y = element_blank(),   # Remove y-axis text
      axis.text.x = element_blank(),   # Remove x-axis text
      panel.background = element_blank(),
      panel.grid = element_blank(),
      plot.title = element_text(hjust = 0.5)
    ) +
    scale_fill_manual(values = mycol) +  # Apply custom colors
    # Add text labels with automatic positioning to avoid overlap
    geom_text_repel(
      data = my_labels, 
      aes(x = x.breaks, y = y.breaks, label = labels),
      size = 7,              # Label text size
      show.legend = FALSE,
      inherit.aes = FALSE,
      arrow = arrow(length = unit(0.01, "npc")),
      force = 1,
      segment.color = 'grey50'
    )
}

## Create Simple Pie Chart from Vector Data
## Simplified pie chart function that works directly with categorical data
## Args:
##   data_column: vector containing categorical data
##   title: chart title (default: "Pie Chart")
##   mycol: vector of colors for pie slices (optional)
## Returns: ggplot object for the pie chart
simple_pie <- function(data_column, title = "Pie Chart", mycol = NULL) {
  require(tibble)
  require(ggsci)
  require(scales)
  require(ggrepel)
  require(forcats)
  
  # Calculate frequency table from input data
  freq_table <- table(data_column)
  
  # Convert to data frame format suitable for plotting
  df <- as.data.frame(freq_table)
  colnames(df) <- c("categories", "value")
  
  # Calculate percentages for each category
  piepercent <- round(100 * df$value / sum(df$value), 2)
  
  # Set default color palette if none provided
  if (is.null(mycol)) {
    mycol <- colorRampPalette(c("#F24D4D", "#4D7EAE"))(length(df$categories))
  }
  
  # Create label positioning data for annotations
  my_labels <- tibble(
    x.breaks = rep(1.3, length(piepercent)),
    y.breaks = cumsum(df$value) - df$value/2,
    labels = paste(df$categories, "\n", df$value, ", ", piepercent, "%", sep = ""),
    categories = df$categories
  )
  
  # Create and customize pie chart
  ggplot(df, aes(x = 1, y = value, fill = categories)) +
    ggtitle(title) +
    geom_bar(stat = "identity", color = 'white') + 
    coord_polar(theta = 'y') + 
    theme(
      legend.position = "None",
      axis.ticks = element_blank(),
      axis.title = element_blank(),
      axis.text.y = element_blank(),
      axis.text.x = element_blank(),
      panel.background = element_blank(),
      panel.grid = element_blank(),
      plot.title = element_text(hjust = 0.5)
    ) +
    scale_fill_manual(values = mycol) +
    geom_text_repel(
      data = my_labels,
      aes(x = x.breaks, y = y.breaks, label = labels),
      size = 7,
      show.legend = FALSE,
      inherit.aes = FALSE,
      arrow = arrow(length = unit(0.01, "npc")),
      force = 1,
      segment.color = 'grey50'
    )
}

# =============================================================================
# Statistical Calculation Functions
# =============================================================================

## Calculate Phenotype Variance Explained by Genetic Variants
## Estimates the proportion of phenotypic variance explained by a genetic variant
## Uses formula for heritability calculation based on effect size and minor allele frequency
## Args:
##   beta: effect size (regression coefficient)
##   se: standard error of the effect size
##   N: sample size
##   maf: minor allele frequency
## Returns: heritability estimate (hsq)
pheno_var_explained <- function(beta, se, N, maf) {
  num <- 2 * (beta^2) * maf * (1 - maf)
  den <- num + 2 * N * (se^2) * maf * (1 - maf)
  hsq <- num / den
  return(hsq)
}

## Convert Long-Format Data to Symmetric Matrix
## Transforms pairwise data from long format to symmetric matrix format
## Useful for correlation matrices, distance matrices, or similarity matrices
## Args:
##   df: data frame with columns 'Phenotype1', 'Phenotype2', and 'JaccardIndex'
## Returns: symmetric matrix with phenotype names as row/column names
long_to_matrix <- function(df) {
  # Get unique phenotype names and create ordered list
  phenotypes <- unique(c(df$Phenotype1, df$Phenotype2))
  phenotypes <- sort(phenotypes)
  
  # Initialize matrix with appropriate dimensions
  n <- length(phenotypes)
  matrix_data <- matrix(NA, nrow = n, ncol = n)
  rownames(matrix_data) <- phenotypes
  colnames(matrix_data) <- phenotypes
  
  # Fill matrix with pairwise values from long format
  for(i in 1:nrow(df)) {
    row <- df[i,]
    matrix_data[row$Phenotype1, row$Phenotype2] <- row$JaccardIndex
    matrix_data[row$Phenotype2, row$Phenotype1] <- row$JaccardIndex  # Ensure symmetry
  }
  
  # Set diagonal elements to 1 (self-similarity)
  diag(matrix_data) <- 1
  
  return(matrix_data)
}


# =============================================================================
# Mediation Analysis Functions
# =============================================================================

## Linear Model Mediation Analysis
## Performs causal mediation analysis using linear models for continuous variables
## Tests whether mediator variable statistically mediates the relationship between
## independent and dependent variables
## Args:
##   input.inv: independent variable (exposure)
##   input.med: mediator variable
##   input.dv: dependent variable (outcome)
##   covDf: data frame containing covariates
##   simN: number of bootstrap simulations (default: 1000)
## Returns: list containing mediation analysis results including ACME, ADE, and proportions
my_lm_mediation <- function(input.inv, input.med, input.dv, covDf, simN = 1000) {
  # Example usage:
  # input.inv <- lld_exp$melatonine
  # input.med <- lld_vsv$`Faecalibacterium cf. prausnitzii KLE1255:1373_1377`
  # input.dv <- lld_ba$CA_dehydro_deconju_ratio
  # covDf <- lld_covar[,c('Gender','Age','BMI','Reads_number','s__Faecalibacterium_prausnitzii')]
  
  input.df<-data.frame(input.inv,input.dv,input.med,covDf)
  input.df.rmna<-na.omit(input.df)
  
  input.df.rmna<-apply(input.df.rmna, 2, qtrans) %>% as.data.frame
  
  if(length(table(input.df.rmna$input.inv))>1 &
     length(table(input.df.rmna$input.dv))>1 &
     length(table(input.df.rmna$input.med))>1
  ){
    
    if(length(table(input.df.rmna$input.inv)) < 3 &
       sort(table(input.df.rmna$input.inv),decreasing = T)[2] <= 10){
      res_list <- list(N = nrow(input.df.rmna),
                       inv_med.beta=NA,    inv_med.p=NA,
                       med_dv.beta=NA,     med_dv.p=NA,
                       inv_dv.beta=NA,     inv_dv.p=NA,
                       ACME.beta=NA,       ACME.p=NA,
                       ADE.beta=NA,        AED.p = NA,
                       Total.effect=NA,    Total.effet.p=NA,
                       Prop.mediated = NA, Prop.mediated.p = NA)
      
    }else{
      fit.totaleffect=lm(input.dv~.,input.df.rmna[,-3])
      fit.totaleffect.res<-summary(fit.totaleffect)
      
      fit.mediator=lm(input.med~., input.df.rmna[,-2]) # input.inv
      fit.mediator.res<-summary(fit.mediator)
      
      fit.dv=lm(input.dv~.,input.df.rmna)
      fit.dv.res<-summary(fit.dv)
      
      results <- mediate(fit.mediator, fit.dv, covariates = colnames(covDf),
                         treat='input.inv', mediator='input.med', boot=T, sims = simN)
      res<-summary(results)
      res_list <- list(N = nrow(input.df.rmna),
                       inv_med.beta=fit.mediator.res$coefficients[2,1],   inv_med.p=fit.mediator.res$coefficients[2,4],
                       med_dv.beta=fit.dv.res$coefficients[3,1],          med_dv.p=fit.dv.res$coefficients[3,4],
                       inv_dv.beta=fit.totaleffect.res$coefficients[2,1], inv_dv.p=fit.totaleffect.res$coefficients[2,4],
                       ACME.beta=res$d0,                                  ACME.p=res$d0.p,
                       ADE.beta=res$z0,                                   AED.p = res$z0.p,
                       Total.effect=res$tau.coef,                         Total.effet.p=res$tau.p,
                       Prop.mediated = res$n0,                            Prop.mediated.p = res$n0.p)
    }
  }else{
    res_list <- list(N = nrow(input.df.rmna),
                     inv_med.beta=NA,    inv_med.p=NA,
                     med_dv.beta=NA,     med_dv.p=NA,
                     inv_dv.beta=NA,     inv_dv.p=NA,
                     ACME.beta=NA,       ACME.p=NA,
                     ADE.beta=NA,        AED.p = NA,
                     Total.effect=NA,    Total.effet.p=NA,
                     Prop.mediated = NA, Prop.mediated.p = NA)
  }
  
  return(res_list)
}

## Bidirectional Mediation Analysis for Linear Model
## Performs mediation analysis in both directions to test which variable acts as mediator
## Tests X->M->Y and X->Y->M pathways to determine causal direction
## Args:
##   inVec: vector containing variable names [independent, mediator1, mediator2]
##   indvDf: data frame containing independent variable
##   dvDf1: data frame containing first dependent variable
##   dvDf2: data frame containing second dependent variable
##   covDf: data frame containing covariates
##   covar: vector of covariate column names
##   simN: number of bootstrap simulations (default: 1000)
## Returns: list with bidirectional mediation results and direction determination
lm_bimediation <- function(inVec, indvDf, dvDf1, dvDf2, covDf, covar, simN = 1000) {
  ## test block
  # inVec<-as.character(exp_snp_intrin_df[1,])
  # indvDf<-coh.ptDS.dmp
  # dvDf1<-phen.dmp
  # dvDf2<-phen.dmp
  # covDf<-phen.dmp
  covar<-c('Age','Sex')
  # test block
  
  # if(is.na(inVec[4])){
  #   covar<-covar
  # }else{
  #   covar<-c(covar, colnames(covDf)[grep(inVec[4],colnames(covDf))])
  # }
  
  indv<-indvDf[,match(inVec[1], colnames(indvDf))]
  dv1<-dvDf1[,match(inVec[2], colnames(dvDf1))]
  dv2<-dvDf2[,match(inVec[3], colnames(dvDf2))]
  
  dir1_res <- my_lm_mediation(indv, dv1, dv2, covDf[,covar], simN = simN) # dv1 is mediator
  dir2_res <- my_lm_mediation(indv, dv2, dv1, covDf[,covar], simN = simN) # dv2 is mediator
  
  names(dir1_res)<-paste("dir1.",names(dir1_res),sep = "")
  names(dir2_res)<-paste("dir2.",names(dir2_res),sep = "")
  
  MediationDirection<-"none"
  if(!is.na(dir1_res$dir1.Prop.mediated.p) & !is.na(dir2_res$dir2.Prop.mediated.p)){
    if( dir1_res$dir1.Prop.mediated.p<0.05 &  dir2_res$dir2.Prop.mediated.p<0.05){MediationDirection <- "both"}
    if( dir1_res$dir1.Prop.mediated.p<0.05 &  dir2_res$dir2.Prop.mediated.p>0.05){MediationDirection <- "indv_dv1_dv2"}
    if( dir1_res$dir1.Prop.mediated.p>0.05 &  dir2_res$dir2.Prop.mediated.p<0.05){MediationDirection <- "indv_dv2_dv1"}
  }
  
  bires<-list(indv=inVec[1], dv1=inVec[2], dv2=inVec[3],MediationDirection = MediationDirection)
  
  res<-c(bires,dir1_res,dir2_res)
  
  return(res)
}

## Mediation analysis for logistic model
my_lr_mediation_2<-function(input.inv, input.dv, input.med, covDf, simN = 1000){
  #input.inv<-indv
  #input.med<-dv2
  #input.dv <-dv1
  #covDf<- covDf[,covar]
  
  input.df<-data.frame(input.inv,input.dv,input.med,covDf)
  input.df.rmna<-na.omit(input.df)
  med<-input.df.rmna$input.med
  input.df.rmna<-apply(input.df.rmna, 2, qtrans) %>% as.data.frame
  input.df.rmna$input.med<-med
  #input.df.rmna$input.med <- factor(input.df.rmna$input.med, levels = c(0,1))
  
  if(length(table(input.df.rmna$input.inv))>1 &
     length(table(input.df.rmna$input.dv))>1 &
     length(table(input.df.rmna$input.med))>1
  ){
    if(length(table(input.df.rmna$input.inv)) < 3 &
       sort(table(input.df.rmna$input.inv),decreasing = T)[2] <= 10){
      res_list <- list(N = nrow(input.df.rmna),
                       inv_med.beta=NA,    inv_med.p=NA,
                       med_dv.beta=NA,     med_dv.p=NA,
                       inv_dv.beta=NA,     inv_dv.p=NA,
                       ACME.beta=NA,       ACME.p=NA,
                       ADE.beta=NA,        AED.p = NA,
                       Total.effect=NA,    Total.effet.p=NA,
                       Prop.mediated = NA, Prop.mediated.p = NA)
      
    }else{
      fit.totaleffect=lm(input.dv~.,input.df.rmna[,-3])
      fit.totaleffect.res<-summary(fit.totaleffect)
      
      fit.mediator=glm(input.med~., input.df.rmna[,-2], family = "binomial")
      fit.mediator.res<-summary(fit.mediator)
      
      fit.dv=lm(input.dv~.,input.df.rmna) 
      fit.dv.res<-summary(fit.dv)
      
      results <- mediate(fit.mediator, fit.dv, covariates = colnames(covDf),
                         treat='input.inv', mediator='input.med', boot=T, sims = simN)
      res<-summary(results)
      
      res_list <- list(N = nrow(input.df.rmna),
                       inv_med.beta=fit.mediator.res$coefficients[2,1],   inv_med.p=fit.mediator.res$coefficients[2,4],
                       med_dv.beta=fit.dv.res$coefficients[3,1],          med_dv.p=fit.dv.res$coefficients[3,4],
                       inv_dv.beta=fit.totaleffect.res$coefficients[2,1], inv_dv.p=fit.totaleffect.res$coefficients[2,4],
                       ACME.beta=res$d0,                                  ACME.p=res$d0.p,
                       ADE.beta=res$z0,                                   AED.p = res$z0.p,
                       Total.effect=res$tau.coef,                         Total.effet.p=res$tau.p,
                       Prop.mediated = res$n0,                            Prop.mediated.p = res$n0.p)
      
    }
    
  }else{
    res_list <- list(N = nrow(input.df.rmna),
                     inv_med.beta=NA,    inv_med.p=NA,
                     med_dv.beta=NA,     med_dv.p=NA,
                     inv_dv.beta=NA,     inv_dv.p=NA,
                     ACME.beta=NA,       ACME.p=NA,
                     ADE.beta=NA,        AED.p = NA,
                     Total.effect=NA,    Total.effet.p=NA,
                     Prop.mediated = NA, Prop.mediated.p = NA)
    
  }
  
  return(res_list)
}


my_lr_mediation_1<-function(input.inv, input.dv, input.med, covDf, simN = 1000){
  #input.inv<-lld_exp$cereals
  #input.med<-lld_ba$GDCA
  #input.dv <-lld_dsv$`[Eubacterium] hallii DSM 3353:2969_2983`
  #covDf<-lld_covar[,c('Gender','Age','BMI','Reads_number','s__Eubacterium_hallii')]
  
  input.df<-data.frame(input.inv,input.dv,input.med,covDf)
  input.df.rmna<-na.omit(input.df)
  dv<-input.df.rmna$input.dv
  input.df.rmna<-apply(input.df.rmna, 2, qtrans) %>% as.data.frame
  input.df.rmna$input.dv<-dv
  #input.df.rmna$input.dv <- factor(input.df.rmna$input.dv, levels = c(0,1))
  
  if(length(table(input.df.rmna$input.inv))>1 &
     length(table(input.df.rmna$input.dv))>1 &
     length(table(input.df.rmna$input.med))>1
  ){
    if(length(table(input.df.rmna$input.inv)) < 3 &
       sort(table(input.df.rmna$input.inv),decreasing = T)[2] <= 10){
      res_list <- list(N = nrow(input.df.rmna),
                       inv_med.beta=NA,    inv_med.p=NA,
                       med_dv.beta=NA,     med_dv.p=NA,
                       inv_dv.beta=NA,     inv_dv.p=NA,
                       ACME.beta=NA,       ACME.p=NA,
                       ADE.beta=NA,        AED.p = NA,
                       Total.effect=NA,    Total.effet.p=NA,
                       Prop.mediated = NA, Prop.mediated.p = NA)
      
    }else{
      fit.totaleffect=glm(input.dv~.,input.df.rmna[,-3], family = "binomial")
      fit.totaleffect.res<-summary(fit.totaleffect)
      
      fit.mediator=lm(input.med~., input.df.rmna[,-2])
      fit.mediator.res<-summary(fit.mediator)
      
      fit.dv=glm(input.dv~.,input.df.rmna, family = "binomial") 
      fit.dv.res<-summary(fit.dv)
      
      results <- mediate(fit.mediator, fit.dv, covariates = colnames(covDf),
                         treat='input.inv', mediator='input.med', boot=T, sims = simN)
      res<-summary(results)
      
      res_list <- list(N = nrow(input.df.rmna),
                       inv_med.beta=fit.mediator.res$coefficients[2,1],   inv_med.p=fit.mediator.res$coefficients[2,4],
                       med_dv.beta=fit.dv.res$coefficients[3,1],          med_dv.p=fit.dv.res$coefficients[3,4],
                       inv_dv.beta=fit.totaleffect.res$coefficients[2,1], inv_dv.p=fit.totaleffect.res$coefficients[2,4],
                       ACME.beta=res$d0,                                  ACME.p=res$d0.p,
                       ADE.beta=res$z0,                                   AED.p = res$z0.p,
                       Total.effect=res$tau.coef,                         Total.effet.p=res$tau.p,
                       Prop.mediated = res$n0,                            Prop.mediated.p = res$n0.p)
      
    }
    
  }else{
    res_list <- list(N = nrow(input.df.rmna),
                     inv_med.beta=NA,    inv_med.p=NA,
                     med_dv.beta=NA,     med_dv.p=NA,
                     inv_dv.beta=NA,     inv_dv.p=NA,
                     ACME.beta=NA,       ACME.p=NA,
                     ADE.beta=NA,        AED.p = NA,
                     Total.effect=NA,    Total.effet.p=NA,
                     Prop.mediated = NA, Prop.mediated.p = NA)
    
  }
  
  return(res_list)
}


lr_bimediation<-function(inVec, indvDf, dvDf1, dvDf2, covDf, covar, simN = 1000 ){
  ## test block
  # inVec<-as.character(exp_snp_intrin_df.binary[i,])
  # indvDf<-phen.dmp
  # dvDf1<-ptDS.dmp
  # dvDf2<-phen.dmp
  # covDf<-phen.dmp
  # covar<-c('Age','Sex')
  # test block
  
  if(is.na(inVec[4])){
    covar<-covar
  }else{
    covar<-c(covar, inVec[4])
  }
  
  indv<-indvDf[,match(inVec[1], colnames(indvDf))]
  dv1<-dvDf1[,match(inVec[2], colnames(dvDf1))]
  dv2<-dvDf2[,match(inVec[3], colnames(dvDf2))]
  
  dir1_res <- my_lr_mediation_1(indv, dv2, dv1, covDf[,covar], simN = simN) # dv1 is mediator, dv2 is a binary outcome
  dir2_res <- my_lr_mediation_2(indv, dv1, dv2, covDf[,covar], simN = simN) # dv2 is mediator, dv1 is a binary outcome
  
  names(dir1_res)<-paste("dir1.",names(dir1_res),sep = "")
  names(dir2_res)<-paste("dir2.",names(dir2_res),sep = "")
  
  MediationDirection<-"none"
  if(!is.na(dir1_res$dir1.Prop.mediated.p) & !is.na(dir2_res$dir2.Prop.mediated.p)){
    if( dir1_res$dir1.Prop.mediated.p<0.05 &  dir2_res$dir2.Prop.mediated.p<0.05){MediationDirection <- "both"}
    if( dir1_res$dir1.Prop.mediated.p<0.05 &  dir2_res$dir2.Prop.mediated.p>0.05){MediationDirection <- "indv_dv1_dv2"}
    if( dir1_res$dir1.Prop.mediated.p>0.05 &  dir2_res$dir2.Prop.mediated.p<0.05){MediationDirection <- "indv_dv2_dv1"}
  }
  
  bires<-list(indv=inVec[1], dv1=inVec[2], dv2=inVec[3],MediationDirection = MediationDirection)
  
  res<-c(bires,dir1_res,dir2_res)
  
  return(res)
}


# =============================================================================
# Microbiome Data Transformation Functions
# =============================================================================

## Transform and Filter Microbiome Data
## Applies various transformations and filtering steps to microbiome abundance data
## Commonly used for preparing compositional microbiome data for statistical analysis
## Args:
##   x: microbiome abundance matrix (samples x species)
##   samples_row: logical, whether samples are in rows (TRUE) or columns (FALSE)
##   method: transformation method ("asin", "log", or "clr")
##   missing_filter: percentage threshold for removing species with high missingness
## Returns: transformed and filtered data frame
transform_and_filter_mtb <- function(x, samples_row = TRUE, method = "asin", missing_filter = 0) {
  # Handle matrix orientation if needed
  if (!samples_row) {
    x <- as.data.frame(t(x))
    print("transposing matrix!")
  } 
  
  # Validate missing filter parameter
  if (missing_filter > 100) {
    stop("\n Hey! \n Values should be a proportion of missing values allowed per column: a value from 0 to 100") 
  }
  
  # Filter species based on missing data threshold
  x_filt <- x[, ((colSums(!is.na(x)) / nrow(x)) * 100) > missing_filter]
  my_num_removed <- ncol(x) - ncol(x_filt)
  print(paste(my_num_removed, "species removed due to many missing values"))
  
  # Apply specified transformation method
  if (method == "asin") {
    print("ASIN")
    # Arcsin square root transformation (common for proportion data)
    x_filt <- x_filt / 100
    x_filt <- asin(sqrt(x_filt))
    
  } else if (method == "log") {
    print("LOG10")
    # Log10 transformation with pseudo-count addition for zeros
    my_min <- min(x_filt[x_filt > 0]) / 2  # Half of minimum non-zero value
    x_filt <- x_filt + my_min
    x_filt <- log10(x_filt)
    
  } else if (method == "clr") {
    print("CLR")
    # Centered Log-Ratio transformation (adapted from Alexander Kurilshikov)
    # This transformation accounts for compositional nature of microbiome data
    
    # Helper function to calculate geometric mean
    gm_mean <- function(x, na.rm = TRUE) {
      exp(mean(log(x), na.rm = TRUE))
    }
    
    # Calculate geometric mean for each sample and perform CLR transformation
    Gmean_core <- apply(x, 1, gm_mean)
    x <- cbind(Gmean_core, x)
    
    # Apply CLR transformation: log(xi / geometric_mean)
    d <- t(apply(x, 1, function(b) {
      log(b / b[1])[-1]  # Remove geometric mean column from result
    }))
    
    x <- d
    # Keep only species that passed the missing filter
    x_filt <- x[, colnames(x) %in% colnames(x_filt)]
  }
  
  return(as.data.frame(x_filt))
}
