#!/usr/bin/env Rscript

# Simulate host phenotypes associated with bacterial genotypes
# Version: 1.0

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(plink2R)
  library(optparse)
})

# Parse command line arguments
option_list <- list(
  make_option(c("-i", "--input"), type="character", default=NULL,
              help="Input configuration file path [required]"),
  make_option(c("-g", "--genotype"), type="character", default=NULL,
              help="Genotype file path (plink2 format) [required]"),
  make_option(c("-o", "--output"), type="character", default="simulated_phenotype",
              help="Output file prefix [default: simulated_phenotype]"),
  make_option(c("-s", "--seed"), type="integer", default=12345,
              help="Random seed [default: 12345]"),
  make_option(c("-v", "--verbose"), action="store_true", default=FALSE,
              help="Show verbose output")
)

opt_parser <- OptionParser(option_list=option_list)
opt <- parse_args(opt_parser)

# Check required parameters
if (is.null(opt$input) || is.null(opt$genotype)) {
  print_help(opt_parser)
  stop("Input configuration file and genotype file paths must be provided")
}

# Set random seed
set.seed(opt$seed)

# Read configuration file
read_config <- function(config_file) {
  if (!file.exists(config_file)) {
    stop(paste("Configuration file does not exist:", config_file))
  }
  
  config <- fread(config_file, header=TRUE)
  
  # Validate required columns
  required_cols <- c("genome_id", "species_name", "snv_count", "variance_proportion", "cohort_id")
  missing_cols <- setdiff(required_cols, colnames(config))
  if (length(missing_cols) > 0) {
    stop(paste("Configuration file missing required columns:", paste(missing_cols, collapse=", ")))
  }
  
  # Validate variance proportion is between 0-1
  if (any(config$variance_proportion < 0 | config$variance_proportion > 1)) {
    stop("Variance proportion must be between 0-1")
  }
  
  # Validate variance proportion sum does not exceed 1
  if (sum(config$variance_proportion) > 1) {
    warning("Variance proportion sum exceeds 1, will normalize")
    config$variance_proportion <- config$variance_proportion / sum(config$variance_proportion)
  }
  
  return(config)
}

# Read genotype data
read_genotype <- function(genotype_file) {
  if (opt$verbose) cat("Reading genotype data...\n")
  
  # Check if files exist
  pgen_file <- paste0(genotype_file, ".pgen")
  pvar_file <- paste0(genotype_file, ".pvar")
  psam_file <- paste0(genotype_file, ".psam")
  
  if (!all(file.exists(c(pgen_file, pvar_file, psam_file)))) {
    stop("Genotype files do not exist or format is incorrect")
  }
  
  # Read genotype data
  geno <- read_plink(genotype_file)
  
  if (opt$verbose) {
    cat("Genotype data dimensions:", nrow(geno$bed), "samples x", ncol(geno$bed), "SNVs\n")
  }
  
  return(geno)
}

# Randomly select SNVs for each species
select_snvs_for_species <- function(geno, snv_count, species_name) {
  total_snvs <- ncol(geno$bed)
  
  if (snv_count > total_snvs) {
    warning(paste("Species", species_name, "requested SNV count (", snv_count, 
                  ") exceeds total SNV count (", total_snvs, "), using all available SNVs"))
    snv_count <- total_snvs
  }
  
  # Randomly select SNVs
  selected_indices <- sample(1:total_snvs, snv_count, replace=FALSE)
  selected_snvs <- geno$bed[, selected_indices, drop=FALSE]
  
  # Get SNV information
  snv_info <- data.frame(
    species = species_name,
    snv_index = selected_indices,
    snv_id = colnames(geno$bed)[selected_indices],
    stringsAsFactors = FALSE
  )
  
  return(list(snvs = selected_snvs, info = snv_info))
}

# Calculate genetic effects
calculate_genetic_effects <- function(geno, config) {
  if (opt$verbose) cat("Calculating genetic effects...\n")
  
  all_effects <- matrix(0, nrow=nrow(geno$bed), ncol=nrow(config))
  snv_info_list <- list()
  
  for (i in 1:nrow(config)) {
    species_config <- config[i, ]
    
    # Select SNVs for current species
    species_snvs <- select_snvs_for_species(
      geno, 
      species_config$snv_count, 
      species_config$species_name
    )
    
    # Calculate genetic effects for this species
    # Use simple additive model: each SNV effect is a random value
    snv_effects <- rnorm(ncol(species_snvs$snvs), mean=0, sd=1)
    
    # Calculate total effect of this species on each sample
    species_effect <- species_snvs$snvs %*% snv_effects
    
    # Standardize effect size
    species_effect <- scale(species_effect)[, 1]
    
    # Adjust effect size based on variance proportion
    adjusted_effect <- species_effect * sqrt(species_config$variance_proportion)
    
    all_effects[, i] <- adjusted_effect
    snv_info_list[[i]] <- species_snvs$info
  }
  
  # Combine all SNV information
  all_snv_info <- do.call(rbind, snv_info_list)
  
  return(list(effects = all_effects, snv_info = all_snv_info))
}

# Generate environmental noise
generate_environmental_noise <- function(n_samples, total_variance_explained) {
  # Environmental noise variance = 1 - total genetic variance
  environmental_variance <- 1 - total_variance_explained
  
  if (environmental_variance <= 0) {
    warning("Total genetic variance is 1, environmental noise set to 0")
    environmental_variance <- 0.01  # Set a small environmental noise
  }
  
  environmental_noise <- rnorm(n_samples, mean=0, sd=sqrt(environmental_variance))
  return(environmental_noise)
}

# Generate simulated phenotype
simulate_phenotype <- function(geno, config) {
  if (opt$verbose) cat("Generating simulated phenotype...\n")
  
  # Calculate genetic effects
  genetic_result <- calculate_genetic_effects(geno, config)
  genetic_effects <- genetic_result$effects
  snv_info <- genetic_result$snv_info
  
  # Calculate total genetic effect
  total_genetic_effect <- rowSums(genetic_effects)
  
  # Calculate total variance explained proportion
  total_variance_explained <- sum(config$variance_proportion)
  
  # Generate environmental noise
  environmental_noise <- generate_environmental_noise(
    nrow(geno$bed), 
    total_variance_explained
  )
  
  # Generate final phenotype
  phenotype <- total_genetic_effect + environmental_noise
  
  # Standardize phenotype to standard normal distribution
  phenotype <- scale(phenotype)[, 1]
  
  return(list(
    phenotype = phenotype,
    genetic_effects = genetic_effects,
    environmental_noise = environmental_noise,
    snv_info = snv_info,
    total_variance_explained = total_variance_explained
  ))
}

# Save results
save_results <- function(results, geno, config, output_prefix) {
  if (opt$verbose) cat("Saving results...\n")
  
  # Create sample information table
  sample_info <- data.frame(
    sample_id = rownames(geno$bed),
    simulated_phenotype = results$phenotype,
    stringsAsFactors = FALSE
  )
  
  # Save phenotype file
  phenotype_file <- paste0(output_prefix, ".phenotype.txt")
  fwrite(sample_info, phenotype_file, sep="\t", quote=FALSE)
  
  # Save genetic effects file
  genetic_effects_file <- paste0(output_prefix, ".genetic_effects.txt")
  genetic_effects_df <- data.frame(
    sample_id = rownames(geno$bed),
    results$genetic_effects
  )
  colnames(genetic_effects_df)[-1] <- config$species_name
  fwrite(genetic_effects_df, genetic_effects_file, sep="\t", quote=FALSE)
  
  # Save SNV information file
  snv_info_file <- paste0(output_prefix, ".snv_info.txt")
  fwrite(results$snv_info, snv_info_file, sep="\t", quote=FALSE)
  
  # Save configuration file copy
  config_file <- paste0(output_prefix, ".config_used.txt")
  fwrite(config, config_file, sep="\t", quote=FALSE)
  
  # Save summary information
  summary_file <- paste0(output_prefix, ".summary.txt")
  summary_info <- data.frame(
    metric = c("Sample count", "Total SNV count", "Participating species count", "Total variance explained proportion", "Environmental noise variance"),
    value = c(
      nrow(geno$bed),
      ncol(geno$bed),
      nrow(config),
      round(results$total_variance_explained, 4),
      round(var(results$environmental_noise), 4)
    ),
    stringsAsFactors = FALSE
  )
  fwrite(summary_info, summary_file, sep="\t", quote=FALSE)
  
  if (opt$verbose) {
    cat("Results saved to the following files:\n")
    cat("- Phenotype file:", phenotype_file, "\n")
    cat("- Genetic effects file:", genetic_effects_file, "\n")
    cat("- SNV information file:", snv_info_file, "\n")
    cat("- Configuration file:", config_file, "\n")
    cat("- Summary file:", summary_file, "\n")
  }
}

# Main function
main <- function() {
  if (opt$verbose) {
    cat("=== Bacterial Genotype-Associated Host Phenotype Simulation Pipeline ===\n")
    cat("Input configuration file:", opt$input, "\n")
    cat("Genotype file:", opt$genotype, "\n")
    cat("Output prefix:", opt$output, "\n")
    cat("Random seed:", opt$seed, "\n\n")
  }
  
  # Read configuration file
  config <- read_config(opt$input)
  
  # Read genotype data
  geno <- read_genotype(opt$genotype)
  
  # Simulate phenotype
  results <- simulate_phenotype(geno, config)
  
  # Save results
  save_results(results, geno, config, opt$output)
  
  if (opt$verbose) {
    cat("\n=== Simulation completed ===\n")
    cat("Phenotype variance:", round(var(results$phenotype), 4), "\n")
    cat("Genetic variance:", round(var(rowSums(results$genetic_effects)), 4), "\n")
    cat("Environmental variance:", round(var(results$environmental_noise), 4), "\n")
  }
}

# Run main function
main()
