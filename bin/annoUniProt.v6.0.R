#!/usr/bin/env Rscript

# annoUniProt.v1.0.R
# A script to annotate genes with UniProt information


# Load required packages
suppressPackageStartupMessages({
  library(UniProt.ws)
  library(tidyverse)
  library(optparse)
})

# Function to process a batch of queries
process_batch <- function(up, batch_data, columns, batch_size = 50) {
  # Initialize counters
  uniref100_success <- 0
  uniref90_success <- 0
  uniref50_success <- 0
  total_failed <- 0
  
  # Initialize result data frames
  res_uniref100 <- NULL
  res_uniref90 <- NULL
  res_uniref50 <- NULL
  
  # Create a data frame to track which rows have been processed
  processed_rows <- data.frame(
    row_idx = 1:nrow(batch_data),
    processed = FALSE,
    source = NA,
    stringsAsFactors = FALSE
  )
  
  # First round: Query by UniRef100
  uniref100_keys <- batch_data$UniRef100[!is.na(batch_data$UniRef100)]
  uniref100_keys <- gsub("UniRef100_", "", uniref100_keys)
  
  if (length(uniref100_keys) > 0) {
    res_uniref100 <- tryCatch({
      UniProt.ws::select(up, keys = uniref100_keys, columns = columns, keytype = "UniProtKB")
    }, error = function(e) NULL)
    
    if (!is.null(res_uniref100) && nrow(res_uniref100) > 0) {
      # Sort by Annotation and Entry.version
      res_uniref100 <- res_uniref100 %>%
        arrange(desc(Annotation), desc(Entry.version)) %>%
        group_by(Entry) %>%
        slice(1) %>%
        ungroup()
      
      # Mark rows that were successfully processed with UniRef100
      for (i in 1:nrow(batch_data)) {
        if (!is.na(batch_data$UniRef100[i])) {
          uniref100_key <- gsub("UniRef100_", "", batch_data$UniRef100[i])
          if (uniref100_key %in% res_uniref100$Entry) {
            processed_rows$processed[i] <- TRUE
            processed_rows$source[i] <- "UniRef100"
          }
        }
      }
      
      # Count unique successful queries
      uniref100_success <- sum(processed_rows$processed)
    }
  }
  
  # Second round: Query by UniRef90 for failed UniRef100 queries
  # Only process rows that haven't been processed yet
  unprocessed_rows <- which(!processed_rows$processed)
  if (length(unprocessed_rows) > 0) {
    uniref90_keys <- batch_data$UniRef90[unprocessed_rows]
    uniref90_keys <- uniref90_keys[!is.na(uniref90_keys)]
    uniref90_keys <- gsub("UniRef90_", "", uniref90_keys)
    
    if (length(uniref90_keys) > 0) {
      res_uniref90 <- tryCatch({
        UniProt.ws::select(up, keys = uniref90_keys, columns = columns, keytype = "UniProtKB")
      }, error = function(e) NULL)
      
      if (!is.null(res_uniref90) && nrow(res_uniref90) > 0) {
        res_uniref90 <- res_uniref90 %>%
          arrange(desc(Annotation), desc(Entry.version)) %>%
          group_by(Entry) %>%
          slice(1) %>%
          ungroup()
        
        # Mark rows that were successfully processed with UniRef90
        for (i in unprocessed_rows) {
          if (!is.na(batch_data$UniRef90[i])) {
            uniref90_key <- gsub("UniRef90_", "", batch_data$UniRef90[i])
            if (uniref90_key %in% res_uniref90$Entry) {
              processed_rows$processed[i] <- TRUE
              processed_rows$source[i] <- "UniRef90"
            }
          }
        }
        
        # Count unique successful queries
        uniref90_success <- sum(processed_rows$processed) - uniref100_success
      }
    }
  }
  
  # Third round: Query by UniRef50 for failed UniRef90 queries
  # Only process rows that haven't been processed yet
  unprocessed_rows <- which(!processed_rows$processed)
  if (length(unprocessed_rows) > 0) {
    uniref50_keys <- batch_data$UniRef50[unprocessed_rows]
    uniref50_keys <- uniref50_keys[!is.na(uniref50_keys)]
    uniref50_keys <- gsub("UniRef50_", "", uniref50_keys)
    
    if (length(uniref50_keys) > 0) {
      res_uniref50 <- tryCatch({
        UniProt.ws::select(up, keys = uniref50_keys, columns = columns, keytype = "UniProtKB")
      }, error = function(e) NULL)
      
      if (!is.null(res_uniref50) && nrow(res_uniref50) > 0) {
        res_uniref50 <- res_uniref50 %>%
          arrange(desc(Annotation), desc(Entry.version)) %>%
          group_by(Entry) %>%
          slice(1) %>%
          ungroup()
        
        # Mark rows that were successfully processed with UniRef50
        for (i in unprocessed_rows) {
          if (!is.na(batch_data$UniRef50[i])) {
            uniref50_key <- gsub("UniRef50_", "", batch_data$UniRef50[i])
            if (uniref50_key %in% res_uniref50$Entry) {
              processed_rows$processed[i] <- TRUE
              processed_rows$source[i] <- "UniRef50"
            }
          }
        }
        
        # Count unique successful queries
        uniref50_success <- sum(processed_rows$processed) - uniref100_success - uniref90_success
      }
    }
  }
  
  # Calculate total failed
  total_failed <- sum(!processed_rows$processed)
  
  # Combine results - only include non-NULL results
  results_list <- list()
  if (!is.null(res_uniref100) && nrow(res_uniref100) > 0) {
    results_list$uniref100 <- res_uniref100
  }
  if (!is.null(res_uniref90) && nrow(res_uniref90) > 0) {
    results_list$uniref90 <- res_uniref90
  }
  if (!is.null(res_uniref50) && nrow(res_uniref50) > 0) {
    results_list$uniref50 <- res_uniref50
  }
  
  # Combine all results if any exist
  if (length(results_list) > 0) {
    all_results <- bind_rows(results_list)
  } else {
    # Create an empty data frame with the expected columns
    all_results <- as.data.frame(matrix(ncol = length(columns), nrow = 0))
    names(all_results) <- columns
  }
  
  # Return results and statistics
  list(
    results = all_results,
    stats = list(
      uniref100_success = uniref100_success,
      uniref90_success = uniref90_success,
      uniref50_success = uniref50_success,
      total_failed = total_failed
    ),
    processed_rows = processed_rows
  )
}

# Function to format time duration
format_duration <- function(seconds) {
  if (seconds < 60) {
    return(sprintf("%.0f seconds", seconds))
  } else if (seconds < 3600) {
    minutes <- floor(seconds / 60)
    seconds <- seconds %% 60
    return(sprintf("%d minutes and %.0f seconds", minutes, seconds))
  } else {
    hours <- floor(seconds / 3600)
    minutes <- floor((seconds %% 3600) / 60)
    return(sprintf("%d hours and %d minutes", hours, minutes))
  }
}

# Main function
main <- function() {
  # Parse command line arguments
  option_list <- list(
    make_option(c("-i", "--input"), type = "character", help = "Input TSV file"),
    make_option(c("-o", "--output"), type = "character", help = "Output TSV file"),
    make_option(c("-b", "--batch_size"), type = "integer", default = 50,
              help = "Batch size for processing [default= %default]"),
    make_option(c("-c", "--columns"), type = "character", default = "all",
              help = "Comma-separated list of UniProt columns to fetch [default= %default]")
  )
  
  opt_parser <- OptionParser(option_list = option_list)
  opt <- parse_args(opt_parser)
  
  # Check required arguments
  if (is.null(opt$input)) {
    print_help(opt_parser)
    stop("Input file is required.", call. = FALSE)
  }
  
  # Initialize UniProt.ws
  up <- UniProt.ws()
  
  # Get columns to fetch
  if (opt$columns == "all") {
    columns_to_fetch <- columns(up)
  } else {
    columns_to_fetch <- unlist(strsplit(opt$columns, ","))
  }
  
  # Read input file
  input_data <- read_tsv(opt$input)
  
  # Calculate total batches
  total_batches <- ceiling(nrow(input_data) / opt$batch_size)
  
  # Process in batches
  all_results <- list()
  total_stats <- list(
    uniref100_success = 0,
    uniref90_success = 0,
    uniref50_success = 0,
    total_failed = 0
  )
  
  # Create output file if specified
  if (!is.null(opt$output)) {
    # Create a dummy result to get column names
    dummy_result <- process_batch(up, input_data[1,], columns_to_fetch, 1)$results
    
    # Get UniProt column names
    uniprot_cols <- setdiff(names(dummy_result), names(input_data))
    
    # Create output file with header
    # First, create a data frame with original columns
    output_header <- input_data[0,]
    
    # Then add UniProt columns with proper names
    for (col in uniprot_cols) {
      output_header[[col]] <- character(0)
    }
    
    # Write header to output file
    write_tsv(output_header, opt$output)
  }
  
  # Initialize timing variables
  start_time <- Sys.time()
  batch_times <- numeric(0)
  
  # Print start time
  cat(sprintf("\nStarting processing at: %s\n", format(start_time, "%Y-%m-%d %H:%M:%S")))
  
  for (i in 1:total_batches) {
    # Record batch start time
    batch_start_time <- Sys.time()
    cat(sprintf("\nStarting batch %d/%d (%.1f%%) at: %s\n", 
                i, total_batches, i/total_batches*100, format(batch_start_time, "%Y-%m-%d %H:%M:%S")))
    
    # Calculate batch indices
    start_idx <- (i-1) * opt$batch_size + 1
    end_idx <- min(i * opt$batch_size, nrow(input_data))
    
    # Get current batch
    current_batch <- input_data[start_idx:end_idx,]
    
    # Process batch
    batch_results <- process_batch(up, current_batch, columns_to_fetch, opt$batch_size)
    
    # Update statistics
    total_stats$uniref100_success <- total_stats$uniref100_success + batch_results$stats$uniref100_success
    total_stats$uniref90_success <- total_stats$uniref90_success + batch_results$stats$uniref90_success
    total_stats$uniref50_success <- total_stats$uniref50_success + batch_results$stats$uniref50_success
    total_stats$total_failed <- total_stats$total_failed + batch_results$stats$total_failed
    
    # Calculate batch processing time
    batch_end_time <- Sys.time()
    batch_duration <- as.numeric(difftime(batch_end_time, batch_start_time, units = "secs"))
    batch_times <- c(batch_times, batch_duration)
    
    # Calculate average batch time and estimated remaining time
    avg_batch_time <- mean(batch_times)
    remaining_batches <- total_batches - i
    estimated_remaining_time <- avg_batch_time * remaining_batches
    
    # Calculate elapsed time and total estimated time
    elapsed_time <- as.numeric(difftime(batch_end_time, start_time, units = "secs"))
    total_estimated_time <- elapsed_time + estimated_remaining_time
    
    # Calculate estimated completion time
    estimated_completion_time <- Sys.time() + estimated_remaining_time
    
    # Print progress
    cat(sprintf("Completed batch %d/%d (%.1f%%) at: %s\n", 
                i, total_batches, i/total_batches*100, format(batch_end_time, "%Y-%m-%d %H:%M:%S")))
    cat(sprintf("Batch statistics:\n"))
    cat(sprintf("  UniRef100 successful queries: %d\n", batch_results$stats$uniref100_success))
    cat(sprintf("  UniRef90 successful queries: %d\n", batch_results$stats$uniref90_success))
    cat(sprintf("  UniRef50 successful queries: %d\n", batch_results$stats$uniref50_success))
    cat(sprintf("  Failed queries: %d\n", batch_results$stats$total_failed))
    cat(sprintf("  Total processed: %d/%d\n", 
                batch_results$stats$uniref100_success + batch_results$stats$uniref90_success + 
                batch_results$stats$uniref50_success + batch_results$stats$total_failed,
                nrow(current_batch)))
    cat(sprintf("Time information:\n"))
    cat(sprintf("  Batch processing time: %s\n", format_duration(batch_duration)))
    cat(sprintf("  Average batch time: %s\n", format_duration(avg_batch_time)))
    cat(sprintf("  Estimated remaining time: %s\n", format_duration(estimated_remaining_time)))
    cat(sprintf("  Estimated completion time: %s\n", format(estimated_completion_time, "%Y-%m-%d %H:%M:%S")))
    
    # Merge results with original data
    if (!is.null(batch_results$results) && nrow(batch_results$results) > 0) {
      # Create a data frame with NA values for all UniProt columns
      uniprot_cols <- setdiff(names(batch_results$results), names(current_batch))
      na_df <- as.data.frame(matrix(NA, nrow = nrow(current_batch), ncol = length(uniprot_cols)))
      names(na_df) <- uniprot_cols
      
      # Combine original data with NA UniProt columns
      merged_data <- cbind(current_batch, na_df)
      
      # Fill in UniProt data for matched rows based on processed_rows information
      for (j in 1:nrow(current_batch)) {
        if (batch_results$processed_rows$processed[j]) {
          source <- batch_results$processed_rows$source[j]
          
          if (source == "UniRef100" && !is.na(current_batch$UniRef100[j])) {
            # Find matching row in UniRef100 results
            uniref100_key <- gsub("UniRef100_", "", current_batch$UniRef100[j])
            matching_rows <- which(batch_results$results$Entry == uniref100_key)
            if (length(matching_rows) > 0) {
              row <- batch_results$results[matching_rows[1],]
              
              # Update merged data with UniProt information
              for (col in uniprot_cols) {
                if (col %in% names(row) && !is.na(row[[col]])) {
                  merged_data[j, col] <- row[[col]]
                }
              }
            }
          } else if (source == "UniRef90" && !is.na(current_batch$UniRef90[j])) {
            # Find matching row in UniRef90 results
            uniref90_key <- gsub("UniRef90_", "", current_batch$UniRef90[j])
            matching_rows <- which(batch_results$results$Entry == uniref90_key)
            if (length(matching_rows) > 0) {
              row <- batch_results$results[matching_rows[1],]
              
              # Update merged data with UniProt information
              for (col in uniprot_cols) {
                if (col %in% names(row) && !is.na(row[[col]])) {
                  merged_data[j, col] <- row[[col]]
                }
              }
            }
          } else if (source == "UniRef50" && !is.na(current_batch$UniRef50[j])) {
            # Find matching row in UniRef50 results
            uniref50_key <- gsub("UniRef50_", "", current_batch$UniRef50[j])
            matching_rows <- which(batch_results$results$Entry == uniref50_key)
            if (length(matching_rows) > 0) {
              row <- batch_results$results[matching_rows[1],]
              
              # Update merged data with UniProt information
              for (col in uniprot_cols) {
                if (col %in% names(row) && !is.na(row[[col]])) {
                  merged_data[j, col] <- row[[col]]
                }
              }
            }
          }
        }
      }
      
      # Store results
      all_results[[i]] <- merged_data
      
      # Write results if output file is specified
      if (!is.null(opt$output)) {
        write_tsv(merged_data, opt$output, append = TRUE)
      }
    } else {
      # If no results, just use original data with NA UniProt columns
      uniprot_cols <- setdiff(columns_to_fetch, names(current_batch))
      na_df <- as.data.frame(matrix(NA, nrow = nrow(current_batch), ncol = length(uniprot_cols)))
      names(na_df) <- uniprot_cols
      merged_data <- cbind(current_batch, na_df)
      
      # Store results
      all_results[[i]] <- merged_data
      
      # Write results if output file is specified
      if (!is.null(opt$output)) {
        write_tsv(merged_data, opt$output, append = TRUE)
      }
    }
  }
  
  # Calculate total processing time
  end_time <- Sys.time()
  total_time <- as.numeric(difftime(end_time, start_time, units = "secs"))
  
  # Print final statistics
  cat("\nFinal statistics:\n")
  cat(sprintf("Total UniRef100 successful queries: %d\n", total_stats$uniref100_success))
  cat(sprintf("Total UniRef90 successful queries: %d\n", total_stats$uniref90_success))
  cat(sprintf("Total UniRef50 successful queries: %d\n", total_stats$uniref50_success))
  cat(sprintf("Total failed queries: %d\n", total_stats$total_failed))
  cat(sprintf("Total processing time: %s\n", format_duration(total_time)))
  cat(sprintf("Started at: %s\n", format(start_time, "%Y-%m-%d %H:%M:%S")))
  cat(sprintf("Finished at: %s\n", format(end_time, "%Y-%m-%d %H:%M:%S")))
}

# Run main function
main() 
