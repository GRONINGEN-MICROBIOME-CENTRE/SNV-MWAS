library(tidyverse)
library(ggmsa)
library(Biostrings)
library(cowplot)
library(ggsci)

mycolor3_red_yellow_blue <- c("#EE5250","#F7B538","#28B6F6")
complement_nt<-data.frame(Original = c("A", "T", "C", "G"),
                          Complementary = c("T", "A", "G", "C"))

args    <- commandArgs(trailingOnly=TRUE)
aaMsaFile <- args[1]
gwas  <- read.table(args[2],sep = "\t", header = F) 
colnames(gwas) <- c("GeneID", "GeneStartPos", "GeneEndPos", "Strand", "CHR", "SnpID", "SnpPosOrig", "SnpRef", "SnpAlt", "N", "Beta", "SE", "P")

# Convert numeric columns
gwas$GeneStartPos <- as.numeric(gwas$GeneStartPos)
gwas$GeneEndPos <- as.numeric(gwas$GeneEndPos)
gwas$SnpPosOrig <- as.numeric(gwas$SnpPosOrig)
gwas$N <- as.numeric(gwas$N)
gwas$Beta <- as.numeric(gwas$Beta)
gwas$SE <- as.numeric(gwas$SE)
gwas$P <- as.numeric(gwas$P)
geneName<- args[3] 
outDir <- args[4] 
speInfo<-read.table(args[5], sep = "\t", header = T, check.names = F)

## test start
#aaMsaFile <- "dmp.pgk.afa"
#gwas  <- read.table("dag3.BMI.glm.linear.pgk.tsv",sep = "\t", header = T) 
#geneName<- "pgk"
#outDir <- "test"
#speInfo<-read.table("GT_Pro.909species.info.tsv", sep = "\t", header = T, check.names = F)
## test end

# Read MSA using Biostrings
aaMsa <- readAAStringSet(aaMsaFile)
aaMsa_names <- names(aaMsa)

# Extract clean GeneIDs from MSA names (remove everything after first space and _number suffix)
aaMsa_clean_names <- str_replace(aaMsa_names, "\\s.*$", "") %>% str_replace("_\\d+$", "")

# Filter MSA by GeneID
aaMsa_filtered <- aaMsa_names[aaMsa_clean_names %in% gwas$GeneID]

# Debug information
cat("MSA names (first 5):", head(aaMsa_names, 5), "\n")
cat("Clean names (first 5):", head(aaMsa_clean_names, 5), "\n")
cat("GWAS GeneIDs (first 5):", head(unique(gwas$GeneID), 5), "\n")
cat("Number of MSA sequences:", length(aaMsa_names), "\n")
cat("Number of GWAS GeneIDs:", length(unique(gwas$GeneID)), "\n")
cat("Number of matches:", length(aaMsa_filtered), "\n")

if(length(aaMsa_filtered) == 0) {
  stop("No matching GeneIDs found in MSA and GWAS data")
}

# Create filtered MSA
aaMsa <- aaMsa[aaMsa_filtered]

# Get clean names for filtered sequences
aaMsa_filtered_clean_names <- aaMsa_clean_names[aaMsa_clean_names %in% gwas$GeneID]

msaLen<- width(aaMsa)[1]
geneID <- aaMsa_filtered_clean_names
speciesID <- str_replace_all(aaMsa_filtered_clean_names, "_.*", "") %>% 
             match(speInfo[,1]) %>% 
             speInfo$NameID[.] %>% 
             str_replace_all(":.*", "")

# Create new names for the MSA
new_names <- paste(speciesID, ":", geneID, sep = "")
names(aaMsa) <- new_names

if (!dir.exists(outDir)) {dir.create(outDir)}

# Write filtered MSA
writeXStringSet(aaMsa, filepath = paste(outDir,"/",geneName,".clean.faa",sep = ""))

# Use ggmsa to process the MSA
aaMsaDf <- tidy_msa(msa = aaMsa, start = 1, end = msaLen)
aaMsaDf$AA_position_original<-0
aaMsaDf$AA_position_original[aaMsaDf$character != "-"]<-1

aaMsaDf_info<-NULL
for(i in unique(aaMsaDf$name)){
  aaMsaDf_i<- aaMsaDf[grep(i, aaMsaDf$name),]
  aaMsaDf_i$AA_position_original<-cumsum(aaMsaDf_i$AA_position_original)
  aaMsaDf_info<-rbind(aaMsaDf_info, aaMsaDf_i)
}
aaMsaDf_info$AA_position_original[aaMsaDf_info$character == "-"] <- NA
aaMsaDf_info$AA_label <- aaMsaDf_info$name %>% str_replace_all(".*\\:", "") %>% paste(aaMsaDf_info$AA_position_original, sep = "_")

aaMsaDf_info$AA_label[aaMsaDf_info$character=="-"]<-NA

gwas$PosInCodon<-NA
gwas$AA_position_original<-NA

for (i in 1:nrow(gwas)) {
  if(gwas$Strand[i]=="+"){
    # Calculate relative position within gene
    relative_pos <- gwas$SnpPosOrig[i] - gwas$GeneStartPos[i] + 1
    gwas$PosInCodon[i]            <- ((relative_pos - 1) %% 3) + 1
    gwas$AA_position_original[i]  <- (relative_pos - 1) %/% 3 + 1
  }else{
    # For negative strand, reverse the calculation
    relative_pos <- gwas$GeneEndPos[i] - gwas$SnpPosOrig[i] + 1
    gwas$PosInCodon[i]            <- ((relative_pos - 1) %% 3) + 1
    gwas$AA_position_original[i]  <- (relative_pos - 1) %/% 3 + 1
    
    gwas$SnpRef[i]<- complement_nt$Complementary[match(gwas$SnpRef[i], complement_nt$Original)]
    gwas$SnpAlt[i]<- complement_nt$Complementary[match(gwas$SnpAlt[i], complement_nt$Original)]
  }
}


gwas$MutationInfo<-paste(gwas$SnpID, ":",gwas$SnpRef,"/", gwas$SnpAlt, sep = "")
gwas$AA_label<-paste(gwas$GeneID, gwas$AA_position_original,sep = "_")

aa_list<-unique(gwas$AA_label)
gwas_aa<- matrix(NA, ncol = 14, nrow = length(aa_list)) %>% as.data.frame
colnames(gwas_aa)<-c("GeneID", "AA_position_original", "AA_label", "CHR", 
                     "Base_1st", "Base_2nd", "Base_3rd",
                     "Beta_1st", "Beta_2nd", "Beta_3rd",
                     "P_1st", "P_2nd", "P_3rd","P_lowest")

for (i in aa_list) {
  gwas_aa[match(i, aa_list),1] <- gwas$GeneID[gwas$AA_label==i][1]
  gwas_aa[match(i, aa_list),2] <- gwas$AA_position_original[gwas$AA_label==i][1]
  gwas_aa[match(i, aa_list),3] <- i
  gwas_aa[match(i, aa_list),4] <- gwas$CHR[gwas$AA_label==i][1]
  try(gwas_aa[match(i, aa_list),5] <- gwas$MutationInfo[gwas$AA_label==i & gwas$PosInCodon==1], silent = T)
  try(gwas_aa[match(i, aa_list),6] <- gwas$MutationInfo[gwas$AA_label==i & gwas$PosInCodon==2], silent = T)
  try(gwas_aa[match(i, aa_list),7] <- gwas$MutationInfo[gwas$AA_label==i & gwas$PosInCodon==3], silent = T)
  try(gwas_aa[match(i, aa_list),8] <- gwas$Beta[gwas$AA_label==i & gwas$PosInCodon==1], silent = T)
  try(gwas_aa[match(i, aa_list),9] <- gwas$Beta[gwas$AA_label==i & gwas$PosInCodon==2], silent = T)
  try(gwas_aa[match(i, aa_list),10] <- gwas$Beta[gwas$AA_label==i & gwas$PosInCodon==3], silent = T)
  try(gwas_aa[match(i, aa_list),11] <- gwas$P[gwas$AA_label==i & gwas$PosInCodon==1], silent = T)
  try(gwas_aa[match(i, aa_list),12] <- gwas$P[gwas$AA_label==i & gwas$PosInCodon==2], silent = T)
  try(gwas_aa[match(i, aa_list),13] <- gwas$P[gwas$AA_label==i & gwas$PosInCodon==3], silent = T)
}

gwas_aa$P_1st<-as.numeric(gwas_aa$P_1st)
gwas_aa$P_2nd<-as.numeric(gwas_aa$P_2nd)
gwas_aa$P_3rd<-as.numeric(gwas_aa$P_3rd)
gwas_aa$P_lowest<-apply(as.matrix(gwas_aa[,c(11:13)]), 1, function(x){min(x,na.rm = T)})
gwas_aa$Base_P_lowest<-apply(as.matrix(gwas_aa[,c(11:13)]), 1, function(x){
  min_idx <- which(x==min(x,na.rm = T))
  if(length(min_idx) > 0) {
    return(as.character(min_idx[1]))
  } else {
    return(NA)
  }
})
gwas_aa$Beta_P_lowest<-as.numeric(gwas_aa$Base_P_lowest) %>% cbind(seq_along(.), .) %>% gwas_aa[,c(8:10)][.]

aaMsaDf_info<-left_join(aaMsaDf_info, gwas_aa, by = "AA_label")
aaMsaDf_info$neglog10_P<- -log10(aaMsaDf_info$P_lowest)

# Identify multi-species hotspot regions based on regional diversity and signal strength
# Step 1: Use Bonferroni correction significance threshold
# For 105 tests, Bonferroni correction: P < 0.05/105 ≈ 0.000476
# Using -log10(P) > 3.32 (which corresponds to P < 0.000476)
strong_signal_threshold <- 3.32
aaMsaDf_info$is_strong_signal <- aaMsaDf_info$neglog10_P > strong_signal_threshold

# Step 2: Use sliding window approach to calculate weighted signal ratio
# Apply weights based on base position in codon:
# - 1st position: weight 3.0 (almost always non-synonymous, changes amino acid class)
# - 2nd position: weight 2.5 (usually non-synonymous, affects amino acid polarity)
# - 3rd position: weight 0.5 (wobble position, often synonymous due to genetic code degeneracy)
# 
# Rationale: Prioritize non-synonymous mutations (1st and 2nd positions) which are more
# likely to have functional consequences, while suppressing synonymous mutations (3rd position)
# that are typically neutral. Weight ratio 6:5:1 provides strong discrimination without
# completely excluding wobble position signals.
window_size <- 20  # 20 amino acid window
aaMsaDf_info$signal_ratio <- 0
aaMsaDf_info$weighted_signal_ratio <- 0

# Define codon position weights (balanced approach to capture all types of variants)
# 1st position: weight 2.0 (most functionally important, often non-synonymous)
# 2nd position: weight 1.5 (moderately important, affects amino acid properties)
# 3rd position: weight 1.0 (wobble position, but still functionally relevant)
# Rationale: While 3rd position mutations are often synonymous, they can still
# have functional consequences (e.g., codon usage bias, mRNA stability, translation efficiency)
# This balanced approach ensures detection of regions with mixed position signals (Test Scheme 1)
codon_weights <- c("1" = 2.0, "2" = 1.5, "3" = 1.0)

# Calculate sliding window signal ratios with codon position weights
for(pos in unique(aaMsaDf_info$position)) {
  # Define window boundaries
  window_start <- max(1, pos - window_size %/% 2)
  window_end <- min(msaLen, pos + window_size %/% 2)
  
  # Get all positions within this window
  window_positions <- seq(window_start, window_end)
  window_data <- aaMsaDf_info[aaMsaDf_info$position %in% window_positions, ]
  
  # Calculate signal ratio for the entire window (not just current position)
  if(nrow(window_data) > 0) {
    # Original unweighted signal ratio
    significant_count <- sum(window_data$is_strong_signal & !is.na(window_data$is_strong_signal))
    total_count <- nrow(window_data)
    signal_ratio <- ifelse(total_count > 0, significant_count / total_count, 0)
    aaMsaDf_info$signal_ratio[aaMsaDf_info$position == pos] <- signal_ratio
    
    # Weighted signal ratio based on codon position
    # For each significant signal, apply weight based on Base_P_lowest (codon position)
    weighted_significant <- 0
    weighted_total <- 0
    
    for(j in 1:nrow(window_data)) {
      # Get codon position (Base_P_lowest: "1", "2", or "3")
      codon_pos <- as.character(window_data$Base_P_lowest[j])
      # Default weight is 1.0 if codon position is NA
      weight <- ifelse(is.na(codon_pos) || !codon_pos %in% names(codon_weights), 
                      1.0, 
                      codon_weights[codon_pos])
      
      # Add to total weighted count
      weighted_total <- weighted_total + weight
      
      # If this position has significant signal, add weighted count
      if(!is.na(window_data$is_strong_signal[j]) && window_data$is_strong_signal[j]) {
        weighted_significant <- weighted_significant + weight
      }
    }
    
    # Calculate weighted signal ratio
    weighted_signal_ratio <- ifelse(weighted_total > 0, weighted_significant / weighted_total, 0)
    aaMsaDf_info$weighted_signal_ratio[aaMsaDf_info$position == pos] <- weighted_signal_ratio
  }
}

# Step 3: Identify positions as hotspots based on WEIGHTED signal ratio significantly above average
# Use weighted_signal_ratio instead of signal_ratio for hotspot detection
mean_weighted_signal_ratio <- mean(aaMsaDf_info$weighted_signal_ratio, na.rm = TRUE)
sd_weighted_signal_ratio <- sd(aaMsaDf_info$weighted_signal_ratio, na.rm = TRUE)
# Set threshold as mean + 0.15 standard deviation (more sensitive to detect moderate signals)
# Lower threshold allows detection of regions with weak but consistent multi-species signals
hotspot_threshold <- mean_weighted_signal_ratio + 0.15 * sd_weighted_signal_ratio
aaMsaDf_info$is_high_diversity <- aaMsaDf_info$weighted_signal_ratio >= hotspot_threshold

# Debug: Print weighted signal statistics
cat("Mean weighted signal ratio:", mean_weighted_signal_ratio, "\n")
cat("SD weighted signal ratio:", sd_weighted_signal_ratio, "\n")
cat("Weighted hotspot threshold:", hotspot_threshold, "\n")

# Step 4: Create multi-species hotspot regions based on sliding window coverage
# Define hotspot regions based on sliding window positions that exceed threshold
aaMsaDf_info$is_hotspot <- FALSE
aaMsaDf_info$heat_score <- 0  # Initialize heat score column

# Create hotspot regions based on sliding window positions
hotspot_regions <- data.frame()
if(sum(aaMsaDf_info$is_high_diversity, na.rm = TRUE) > 0) {
  # Get positions that exceed the threshold
  high_diversity_positions <- aaMsaDf_info$position[aaMsaDf_info$is_high_diversity & !is.na(aaMsaDf_info$is_high_diversity)]
  
  # Debug: Print high diversity positions
  cat("High diversity positions:", high_diversity_positions, "\n")
  cat("Number of high diversity positions:", length(high_diversity_positions), "\n")
  
  if(length(high_diversity_positions) > 0) {
    # Cluster nearby positions into regions with start-end coordinates
    high_diversity_positions <- sort(high_diversity_positions)
    regions <- list()
    current_start <- high_diversity_positions[1]
    current_end <- high_diversity_positions[1]
    
    cat("Starting clustering process...\n")
    for(i in 2:length(high_diversity_positions)) {
      distance <- high_diversity_positions[i] - current_end
      cat("Position", high_diversity_positions[i], "distance from current_end:", distance, "<= 10?", distance <= 10, "\n")
      
      if(distance <= 10) {  # Cluster distance: 10 amino acids
        # Extend current region
        current_end <- high_diversity_positions[i]
        cat("  -> Extended current region to:", current_start, "-", current_end, "\n")
      } else {
        # Finalize current region and start new one
        regions[[length(regions) + 1]] <- c(current_start, current_end)
        cat("  -> Finalized region:", current_start, "-", current_end, "\n")
        current_start <- high_diversity_positions[i]
        current_end <- high_diversity_positions[i]
        cat("  -> Started new region:", current_start, "-", current_end, "\n")
      }
    }
    # Add the last region
    regions[[length(regions) + 1]] <- c(current_start, current_end)
    cat("  -> Finalized last region:", current_start, "-", current_end, "\n")
    
    cat("Total regions after clustering:", length(regions), "\n")
    for(r in 1:length(regions)) {
      cat("  Region", r, ":", regions[[r]][1], "-", regions[[r]][2], "\n")
    }
    
    # Create hotspot regions with expanded coverage
    for(i in 1:length(regions)) {
      region_start <- regions[[i]][1]
      region_end <- regions[[i]][2]
      
      # Expand region to include sliding window coverage
      # Each position represents a sliding window center, so expand by window_size/2 on each side
      expanded_start <- max(1, region_start - window_size %/% 2)
      expanded_end <- min(msaLen, region_end + window_size %/% 2)
      
      # Get all positions in the expanded region
      expanded_positions <- seq(expanded_start, expanded_end)
      aaMsaDf_info$is_hotspot[aaMsaDf_info$position %in% expanded_positions] <- TRUE
      
      # Calculate heat score: significant species / total species in expanded region
      expanded_region_data <- aaMsaDf_info[aaMsaDf_info$position %in% expanded_positions, ]
      # Count unique species with significant signals
      significant_species <- unique(expanded_region_data$name[expanded_region_data$is_strong_signal & !is.na(expanded_region_data$is_strong_signal)])
      significant_count <- length(significant_species)
      total_count <- length(unique(expanded_region_data$name))
      heat_score <- ifelse(total_count > 0, significant_count / total_count, 0)
      
      # Assign heat score to all positions in this expanded region
      aaMsaDf_info$heat_score[aaMsaDf_info$position %in% expanded_positions] <- heat_score
      
      # Create hotspot regions data frame
      new_region <- data.frame(start = expanded_start,
                               end = expanded_end,
                               center = (expanded_start + expanded_end) / 2,
                               length = length(expanded_positions),
                               significant_species = significant_count,
                               total_species = total_count,
                               heat_score = heat_score)
      
      if(nrow(hotspot_regions) == 0) {
        hotspot_regions <- new_region
      } else {
        hotspot_regions <- rbind(hotspot_regions, new_region)
      }
    
    cat("  Created hotspot region:", expanded_start, "-", expanded_end, "with heat_score:", heat_score, "\n")
  }
  
  # Post-processing: Merge regions with boundary distance <= 10
  cat("\n=== Post-processing: Merging nearby regions ===\n")
  if(nrow(hotspot_regions) > 1) {
    merged_regions <- data.frame()
    current_region <- hotspot_regions[1, ]
    
    for(i in 2:nrow(hotspot_regions)) {
      boundary_distance <- hotspot_regions$start[i] - current_region$end
      cat("Region", i, "boundary distance from previous:", boundary_distance, "<= 10?", boundary_distance <= 10, "\n")
      
              if(boundary_distance <= 10) {
        # Merge regions
        current_region$end <- hotspot_regions$end[i]
        current_region$center <- (current_region$start + current_region$end) / 2
        current_region$length <- current_region$end - current_region$start + 1
        
        # Recalculate heat score for merged region
        merged_positions <- seq(current_region$start, current_region$end)
        merged_data <- aaMsaDf_info[aaMsaDf_info$position %in% merged_positions, ]
        # Count unique species with significant signals
        significant_species <- unique(merged_data$name[merged_data$is_strong_signal & !is.na(merged_data$is_strong_signal)])
        significant_count <- length(significant_species)
        total_count <- length(unique(merged_data$name))
        current_region$heat_score <- ifelse(total_count > 0, significant_count / total_count, 0)
        
        cat("  -> Merged with region", i, "-> New region:", current_region$start, "-", current_region$end, "\n")
      } else {
        # Finalize current region and start new one
        merged_regions <- rbind(merged_regions, current_region)
        cat("  -> Finalized merged region:", current_region$start, "-", current_region$end, "\n")
        current_region <- hotspot_regions[i, ]
      }
    }
    # Add the last region
    merged_regions <- rbind(merged_regions, current_region)
    cat("  -> Finalized last merged region:", current_region$start, "-", current_region$end, "\n")
    
    # Update hotspot_regions with merged regions
    hotspot_regions <- merged_regions
    cat("Total regions after merging:", nrow(hotspot_regions), "\n")
  }
}
}

# Debug: Print final hotspot regions
cat("\n=== FINAL HOTSPOT REGIONS ===\n")
if(nrow(hotspot_regions) > 0) {
  for(i in 1:nrow(hotspot_regions)) {
    cat("Region", i, ":", hotspot_regions$start[i], "-", hotspot_regions$end[i], 
        "heat_score:", hotspot_regions$heat_score[i], "\n")
  }
} else {
  cat("No hotspot regions created!\n")
}
cat("=============================\n\n")

# Read highlight positions if available
highlight_positions <- NULL
highlight_file <- "/scratch/p290416/project/SNV_MWAS/crossSpe/input/highlight.tsv"
if(file.exists(highlight_file)) {
  highlight_data <- read.table(highlight_file, sep = "", header = F, stringsAsFactors = F)
  if(ncol(highlight_data) >= 2) {
    colnames(highlight_data) <- c("family", "position")
    highlight_positions <- highlight_data$position[highlight_data$family == geneName]
    if(length(highlight_positions) > 0) {
      cat("Found", length(highlight_positions), "highlight positions for", geneName, ":", highlight_positions, "\n")
    } else {
      cat("No highlight positions found for", geneName, "\n")
    }
  } else {
    cat("Highlight file has insufficient columns (need at least 2: family, position)\n")
  }
} else {
  cat("Highlight file not found:", highlight_file, "\n")
}

write.table(aaMsaDf_info, paste(outDir,"/",geneName,".aaMsa.tsv",sep = ""), sep = "\t", col.names = T, row.names = F, quote = F)

# Function to calculate label positions to avoid overlap
calculate_label_positions <- function(hotspot_data, max_y) {
  if(nrow(hotspot_data) == 0) return(hotspot_data)
  
  # Initialize label positions with more spacing
  label_positions <- hotspot_data
  label_positions$label_y <- max_y + 2.0  # Start above the highest point
  
  # Adjust positions to avoid overlap with better spacing
  for(i in 2:nrow(label_positions)) {
    prev_center <- label_positions$center[i-1]
    curr_center <- label_positions$center[i]
    
    # Check for missing values or zero length
    if(any(is.na(c(prev_center, curr_center))) || length(prev_center) == 0 || length(curr_center) == 0) {
      next
    }
    
    # If regions are close horizontally, stack labels vertically with more spacing
    if(abs(curr_center - prev_center) < 100) {
      label_positions$label_y[i] <- label_positions$label_y[i-1] + 3.0
    }
    
    # If regions are very close, add even more vertical spacing
    if(abs(curr_center - prev_center) < 60) {
      label_positions$label_y[i] <- label_positions$label_y[i-1] + 4.0
    }
    
    # If regions are extremely close, add maximum spacing
    if(abs(curr_center - prev_center) < 30) {
      label_positions$label_y[i] <- label_positions$label_y[i-1] + 5.0
    }
  }
  
  return(label_positions)
}

# Smart function for all hotspots with overlap avoidance
calculate_label_positions_all <- function(hotspot_data, aaMsaDf_info) {
  if(nrow(hotspot_data) == 0) return(hotspot_data)
  
  # Get the maximum Y value from the data to set reasonable bounds
  max_data_y <- max(aaMsaDf_info$neglog10_P, na.rm = TRUE)
  
  # Initialize label positions - place labels near the actual data points
  label_positions <- hotspot_data
  label_positions$label_y <- 0
  
  # Calculate Y positions based on actual data values with reasonable bounds
  for(i in 1:nrow(label_positions)) {
    # Get the most significant position for this hotspot
    most_sig_pos <- label_positions$most_significant_pos[i]
    
    # Find the actual Y value at this position
    pos_data <- aaMsaDf_info[aaMsaDf_info$position == most_sig_pos, ]
    if(nrow(pos_data) > 0) {
      # Place label slightly above the actual data point, but not too high
      base_y <- max(pos_data$neglog10_P, na.rm = TRUE)
      # Use a much more conservative approach - stay closer to data points
      label_positions$label_y[i] <- min(base_y + 0.8, max_data_y - 2.0)
    } else {
      # Fallback if position not found
      label_positions$label_y[i] <- max_data_y - 2.0
    }
  }
  
  # Smart positioning to avoid overlap with better spacing
  if(nrow(label_positions) > 1) {
    for(i in 2:nrow(label_positions)) {
      current_x <- label_positions$most_significant_pos[i]
      current_y <- label_positions$label_y[i]
      
      # Check overlap with all previous labels
      overlap_found <- TRUE
      while(overlap_found) {
        overlap_found <- FALSE
        for(j in 1:(i-1)) {
          prev_x <- label_positions$most_significant_pos[j]
          prev_y <- label_positions$label_y[j]
          
          # Check if labels are too close (within 50 units in x, 3 units in y)
          if(!is.na(current_x) && !is.na(prev_x) && !is.na(current_y) && !is.na(prev_y) &&
             abs(current_x - prev_x) < 50 && abs(current_y - prev_y) < 3) {
            current_y <- current_y + 1.5  # Move up with more conservative spacing
            overlap_found <- TRUE
            break
          }
        }
        
        # Ensure we don't go too high - use a much more conservative limit
        if(!is.na(current_y) && !is.na(max_data_y) && current_y > max_data_y - 1.0) {
          current_y <- max_data_y - 1.0
          break
        }
      }
      
      label_positions$label_y[i] <- current_y
    }
  }
  
  return(label_positions)
}

# Extract phenotype from the GWAS file path for better title
phenotype_name <- basename(args[2]) %>% 
  str_replace("meta\\.", "") %>%
  str_replace("\\..*", "") %>%
  str_replace("_", " ")

# Create the main GWAS signal plot with proper layer ordering
p_gwas <- ggplot(aaMsaDf_info, aes(position, neglog10_P)) +
  # Layer 0: Add highlight lines if available (bottom layer, thin lines)
  {if(!is.null(highlight_positions) && length(highlight_positions) > 0)
    geom_vline(xintercept = highlight_positions, color = "#3C5488FF", 
               linetype = "solid", linewidth = 0.4, alpha = 0.6)
  } +
  # Layer 1: Add shaded regions for ALL hotspots
  {if(nrow(hotspot_regions) > 0) 
    geom_rect(data = hotspot_regions, 
              aes(xmin = start, xmax = end, ymin = -Inf, ymax = Inf, fill = heat_score), 
              alpha = 0.3, inherit.aes = FALSE)
  } +
  # Layer 2: Add data points (middle layer)
  geom_point(aes(color = Base_P_lowest, size = Beta_P_lowest^2), alpha = 0.7) +
  # Layer 3: Add labels for ALL hotspot regions (top layer)
  {if(nrow(hotspot_regions) > 0) {
    # Find the most significant point within each hotspot region for label positioning
    hotspot_regions$most_significant_pos <- 0
    for(i in 1:nrow(hotspot_regions)) {
      region_positions <- seq(hotspot_regions$start[i], hotspot_regions$end[i])
      region_data <- aaMsaDf_info[aaMsaDf_info$position %in% region_positions, ]
      if(nrow(region_data) > 0) {
        # Find position with highest -log10(P) value
        max_pos_idx <- which.max(region_data$neglog10_P)
        hotspot_regions$most_significant_pos[i] <- region_data$position[max_pos_idx]
      }
    }
    
    # Calculate label positions to avoid overlap, pointing to most significant points
    label_positions <- calculate_label_positions_all(hotspot_regions, aaMsaDf_info)
    
    geom_text(data = label_positions,
              aes(x = most_significant_pos, y = label_y, 
                  label = paste(start, "-", end)),
              color = "black", fontface = "bold", size = 2.5,
              inherit.aes = FALSE)
  }} +
  # Customize scales and labels
  ylab("-log10(P)") +
  xlab("Position (amino acids)") +
  ggtitle(paste(geneName, " - ", phenotype_name, " Association")) +
  scale_x_continuous(limits = c(0,msaLen), expand = c(0,0)) +
  scale_y_continuous(expand = c(0,0.3)) +
  scale_color_manual(name="Base in codon",
                     breaks=c("1", "2", "3"),
                     labels=c("1st", "2nd", "3rd"),
                     values = mycolor3_red_yellow_blue) +
  scale_size_continuous(name="Beta-square") +
  # Add color scale for hotspot heat if hotspots exist
  {if(nrow(hotspot_regions) > 0) 
    scale_fill_gradient(name = "SpeciesRatio",
                       low = "white", high = "darkred",
                       limits = c(0, max(hotspot_regions$heat_score, na.rm = TRUE)))
  } +
  theme_classic() +
  theme(plot.title = element_text(face = "italic"),
        legend.position = "right",
        legend.text = element_text(size = 6),
        legend.title = element_text(size = 7),
        legend.key.size = unit(0.6, "lines"),
        plot.margin = margin(20, 20, 20, 20))

# Create gene-position heatmap
# Prepare data for heatmap: gene vs position with ALL signals (significant and non-significant)
heatmap_data <- aaMsaDf_info %>%
  filter(!is.na(neglog10_P)) %>%  # Include all points with P values
  select(GeneID, position, Base_P_lowest, neglog10_P) %>%
  # Remove distinct() to keep all data points
  mutate(
    # Clean GeneID to show only the gene identifier part
    GeneID_clean = str_extract(GeneID, "\\d+_\\d+"),
    # Create a factor for consistent ordering
    GeneID_factor = factor(GeneID_clean, levels = unique(GeneID_clean)),
    # Mark significant vs non-significant
    is_significant = neglog10_P > 3.32  # FDR < 0.05 equivalent
  )

# Calculate adaptive height based on number of genes
n_genes <- length(unique(heatmap_data$GeneID_factor))
heatmap_height <- max(2, min(8, n_genes * 0.15))  # Adaptive height between 2-8 inches

# Create the heatmap plot
p_heatmap <- ggplot(heatmap_data, aes(x = position, y = GeneID_factor)) +
  # Layer 0: Add highlight lines if available (bottom layer, thin lines)
  {if(!is.null(highlight_positions) && length(highlight_positions) > 0)
    geom_vline(xintercept = highlight_positions, color = "#3C5488FF", 
               linetype = "solid", linewidth = 0.4, alpha = 0.6)
  } +
  # Add gene lines (horizontal lines for each gene)
  geom_hline(data = data.frame(y = unique(heatmap_data$GeneID_factor)), 
             aes(yintercept = y), color = "lightgray", size = 0.3, alpha = 0.5) +
  # Add non-significant points first (gray, semi-transparent)
  geom_point(data = heatmap_data[!heatmap_data$is_significant, ], 
             aes(x = position, y = GeneID_factor), 
             color = "gray", size = 0.8, alpha = 0.3) +
  # Add significant points (colored by Base_P_lowest)
  geom_point(data = heatmap_data[heatmap_data$is_significant, ], 
             aes(color = Base_P_lowest), size = 1.5, alpha = 0.8) +
  # Add hotspot region markers (show ALL hotspots)
  {if(nrow(hotspot_regions) > 0) 
    geom_rect(data = hotspot_regions, 
              aes(xmin = start, xmax = end, ymin = -Inf, ymax = Inf), 
              fill = "red", alpha = 0.1, inherit.aes = FALSE)
  } +
  # Add hotspot region labels (show ALL hotspots)
  {if(nrow(hotspot_regions) > 0) {
    # Find the most significant point within each hotspot region for label positioning
    hotspot_regions$most_significant_pos <- 0
    for(i in 1:nrow(hotspot_regions)) {
      region_positions <- seq(hotspot_regions$start[i], hotspot_regions$end[i])
      region_data <- heatmap_data[heatmap_data$position %in% region_positions, ]
      if(nrow(region_data) > 0) {
        # Find position with highest -log10(P) value
        max_pos_idx <- which.max(region_data$neglog10_P)
        hotspot_regions$most_significant_pos[i] <- region_data$position[max_pos_idx]
      }
    }
    
    # Calculate label positions to avoid overlap
    hotspot_regions$label_y <- length(unique(heatmap_data$GeneID_factor)) + 0.5
    
    geom_text(data = hotspot_regions,
              aes(x = center, y = label_y, 
                  label = paste(start, "-", end)),
              color = "black", fontface = "bold", size = 2.5,
              inherit.aes = FALSE)
  }} +
  scale_color_manual(name = "Base in codon",
                     breaks = c("1", "2", "3"),
                     labels = c("1st", "2nd", "3rd"),
                     values = mycolor3_red_yellow_blue) +
  xlab("Position (amino acids)") +
  ylab("Gene ID") +
  ggtitle("Signals by Gene and Position (Red regions = All hotspots)") +
  scale_x_continuous(limits = c(0, msaLen), expand = c(0, 0)) +
  theme_classic() +
  theme(
    plot.title = element_text(face = "italic", size = 10),
    legend.position = "right",
    legend.text = element_text(size = 6),
    legend.title = element_text(size = 7),
    legend.key.size = unit(0.6, "lines"),
    axis.text.y = element_text(size = max(4, min(8, 12 - n_genes * 0.1))),  # Adaptive text size
    axis.text.x = element_text(size = 8),
    plot.margin = margin(10, 10, 10, 10)
  )

# Create the line plot panel
# Prepare data for line plots: each gene gets its own Y-axis space
line_plot_data <- aaMsaDf_info %>%
  filter(!is.na(neglog10_P)) %>%  # Only positions with P values
  select(GeneID, position, neglog10_P, Base_P_lowest) %>%
  mutate(
    # Clean GeneID to show only the gene identifier part
    GeneID_clean = str_extract(GeneID, "\\d+_\\d+"),
    # Create a factor for consistent ordering
    GeneID_factor = factor(GeneID_clean, levels = unique(GeneID_clean)),
    # Mark significant vs non-significant
    is_significant = neglog10_P > 3.32
  ) %>%
  arrange(GeneID_factor, position)

# Calculate adaptive height for line plot panel based on number of genes
line_plot_height <- max(3, min(10, n_genes * 0.4))  # Adaptive height between 3-10 inches
total_height <- 4 + heatmap_height + line_plot_height  # Main plot + heatmap + line plot

# Create the line plot panel
p_line_plot <- ggplot(line_plot_data, aes(x = position, y = neglog10_P)) +
  # Layer 0: Add highlight lines if available (bottom layer, thin lines)
  {if(!is.null(highlight_positions) && length(highlight_positions) > 0) {
    # Create data frame with highlight positions for all genes
    highlight_data_line <- expand.grid(
      position = highlight_positions,
      GeneID_factor = unique(line_plot_data$GeneID_factor)
    )
    geom_vline(data = highlight_data_line, 
               aes(xintercept = position),
               color = "#3C5488FF", 
               linetype = "solid", linewidth = 0.4, alpha = 0.6,
               inherit.aes = FALSE)
  }} +
  # Add horizontal lines to separate genes
  geom_hline(data = data.frame(y = unique(line_plot_data$GeneID_factor)), 
             aes(yintercept = 0), color = "lightgray", size = 0.3, alpha = 0.5) +
  # Add non-significant points (gray, semi-transparent)
  geom_point(data = line_plot_data[!line_plot_data$is_significant, ], 
             color = "gray", size = 0.6, alpha = 0.4) +
  # Add significant points (unified red color)
  geom_point(data = line_plot_data[line_plot_data$is_significant, ], 
             color = "#eb261a", size = 1.0, alpha = 0.8) +
  # Add lines connecting points for each gene
  geom_line(aes(group = GeneID_factor), color = "black", size = 0.3, alpha = 0.6) +
  # Add hotspot region markers (show ALL hotspots)
  {if(nrow(hotspot_regions) > 0) 
    geom_rect(data = hotspot_regions, 
              aes(xmin = start, xmax = end, ymin = -Inf, ymax = Inf), 
              fill = "red", alpha = 0.1, inherit.aes = FALSE)
  } +
  # Add hotspot region labels at the top (show ALL hotspots)
  {if(nrow(hotspot_regions) > 0) {
    geom_text(data = hotspot_regions,
              aes(x = center, y = Inf, 
                  label = paste(start, "-", end)),
              color = "black", fontface = "bold", size = 2.5,
              vjust = -0.5, inherit.aes = FALSE)
  }} +
  # Add gene ID labels in top-left corner of each panel
  geom_text(data = line_plot_data %>% group_by(GeneID_factor) %>% slice_head(n = 1),
            aes(x = 0.02 * msaLen, y = Inf, label = GeneID_factor),
            hjust = 0, vjust = 1.2, size = 2.5, fontface = "bold", color = "black") +
  # Facet by gene to create separate Y-axes for each gene
  facet_wrap(~ GeneID_factor, ncol = 1, scales = "free_y", strip.position = "left") +
  xlab("Position (amino acids)") +
  ylab("-log10(P)") +
  ggtitle("Individual Gene Signal Profiles (Red regions = All hotspots)") +
  scale_x_continuous(limits = c(0, msaLen), expand = c(0, 0)) +
  theme_classic() +
  theme(
    plot.title = element_text(face = "italic", size = 10),
    legend.position = "none",  # Remove legend since we're using unified color
    strip.text.y = element_blank(),  # Hide strip labels since we're using text annotations
    strip.background = element_blank(),
    axis.text.x = element_text(size = 8),
    axis.text.y = element_text(size = 5, margin = margin(r = 2)),  # Smaller Y-axis text with margin
    axis.ticks.y = element_line(size = 0.3),  # Smaller tick marks
    plot.margin = margin(10, 10, 10, 10),
    panel.spacing = unit(0.05, "lines")  # Reduce spacing between panels
  )

# Combine all three plots using cowplot with adaptive heights and aligned axes
combined_plot <- plot_grid(
  p_gwas,
  p_heatmap,
  p_line_plot,
  ncol = 1,
  rel_heights = c(4, heatmap_height, line_plot_height),  # Adaptive heights for all three panels
  align = "v",  # Align vertically to ensure x-axis alignment
  axis = "lr"   # Align left and right axes
)

pdf(paste(outDir,"/",geneName,".pdf",sep = ""),width = 8,height = total_height)
print(combined_plot)
dev.off()
