library(glmnet)
library(caret)
library(dplyr)
library(stats)
library(tidyverse)
library(missMethods)


# Main function: Perform nested cross-validation elastic net analysis
nested_cv_elastic_net <- function(data, y_col, var_categories, 
                                  category_order,
                                  n_outer_folds = 10, n_inner_folds = 5,
                                  alpha_grid = seq(0, 1, length.out = 20),
                                  lambda_grid = 10^seq(-3, 3, length.out = 100),
                                  feature_selection = FALSE,
                                  correlation_threshold = 0.1,
                                  p_value_threshold = 0.05,
                                  family = NULL,  # Make family parameter optional
                                  remove_correlated = FALSE,  # New parameter for removing correlated features
                                  correlation_cutoff = 0.8,  # Correlation threshold for feature removal
                                  min_features_per_category = 5,  # Minimum number of features to keep per category
                                  max_features_proportion = NULL) {  # Maximum proportion of features to keep relative to training sample size
  
  # Auto-detect family if not specified
  if(is.null(family)) {
    y <- data[[y_col]]
    unique_values <- length(unique(y))
    if(unique_values == 2 && all(sort(unique(y)) == c(0, 1))) {
      family <- "binomial"
      message("Binary outcome detected. Using family = 'binomial'")
    } else {
      family <- "gaussian"
      message("Continuous outcome detected. Using family = 'gaussian'")
    }
  }
  
  # Function to remove highly correlated features with priority
  remove_correlated_features <- function(X, feature_categories, current_categories, correlation_cutoff = 0.8) {
    # Handle empty matrix or single feature
    if(is.null(X) || !is.matrix(X) || ncol(X) == 0) {
      return(list(X = X, selected = integer(0)))
    }
    if(ncol(X) == 1) {
      return(list(X = X, selected = 1))
    }
    
    # Calculate correlation matrix
    cor_matrix <- cor(X)
    
    # Create priority vector (1 for current category, 0 for previous categories)
    priorities <- sapply(feature_categories, function(cat) {
      if(cat %in% current_categories[-length(current_categories)]) 0 else 1
    })
    
    # Find highly correlated pairs
    high_cor <- which(abs(cor_matrix) > correlation_cutoff & cor_matrix != 1, arr.ind = TRUE)
    if(length(high_cor) == 0 || !is.matrix(high_cor)) {
      return(list(X = X, selected = 1:ncol(X)))
    }
    
    # Keep only upper triangle
    high_cor <- high_cor[high_cor[,1] < high_cor[,2], , drop = FALSE]
    if(nrow(high_cor) == 0) {
      return(list(X = X, selected = 1:ncol(X)))
    }
    
    # Remove features based on priority
    to_remove <- c()
    for(i in 1:nrow(high_cor)) {
      idx1 <- high_cor[i, 1]
      idx2 <- high_cor[i, 2]
      # Remove the feature with higher priority (current category)
      if(priorities[idx1] > priorities[idx2]) {
        to_remove <- c(to_remove, idx1)
      } else {
        to_remove <- c(to_remove, idx2)
      }
    }
    to_remove <- unique(to_remove)
    to_keep <- setdiff(1:ncol(X), to_remove)
    
    return(list(X = X[, to_keep, drop = FALSE], selected = to_keep))
  }
  
  # Prepare data
  # Convert var_categories to list of column names by category
  category_cols <- split(var_categories$variable, var_categories$category)
  
  # Create matrices for each category
  X_list <- lapply(category_cols, function(cols) as.matrix(data[, cols]))
  y <- data[[y_col]]
  
  # Create outer cross-validation folds
  outer_folds <- createFolds(y, k = n_outer_folds, list = TRUE)
  
  # Initialize results storage
  results <- list(
    metrics = list(),           # Will store R2 or pseudo R2 for each category combination
    selected_features = list(), # Store pre-selected features for each fold
    elastic_net_features = list(), # Store elastic net selected features for each fold
    family = family            # Store the family used
  )
  
  # Initialize metrics storage based on family
  if(family == "gaussian") {
    metric_name <- "R²"
  } else {
    metric_name <- "Pseudo R²"  # Changed to Pseudo R²
  }
  
  # Print initial information
  cat("\nStarting nested cross-validation analysis:\n")
  cat("----------------------------------------\n")
  cat("Number of outer folds:", n_outer_folds, "\n")
  cat("Number of inner folds:", n_inner_folds, "\n")
  cat("Family:", family, "\n")
  cat("Metric:", metric_name, "\n")
  cat("Category order:", paste(category_order, collapse = " -> "), "\n")
  if(remove_correlated) {
    cat("Removing correlated features (cutoff:", correlation_cutoff, ")\n")
  }
  if(!is.null(max_features_proportion)) {
    cat("Maximum features proportion:", max_features_proportion, "\n")
  }
  cat("----------------------------------------\n\n")
  
  # Outer cross-validation loop
  for(i in seq_along(outer_folds)) {
    # Print progress for outer fold
    cat(sprintf("\nProcessing outer fold %d/%d\n", i, n_outer_folds))
    cat("----------------------------------------\n")
    
    # Split training and test sets
    test_idx <- outer_folds[[i]]
    train_idx <- setdiff(seq_along(y), test_idx)
    
    # Calculate maximum number of features based on training sample size
    n_train <- length(train_idx)
    max_features <- if(!is.null(max_features_proportion)) {
      floor(n_train * max_features_proportion)
    } else {
      Inf
    }
    
    # Initialize storage for this fold
    results$metrics[[i]] <- list()
    results$selected_features[[i]] <- list()
    results$elastic_net_features[[i]] <- list()
    
    # Feature pre-selection (if enabled)
    if(feature_selection) {
      cat("Performing feature pre-selection...\n")
      selected_features <- list()
      X_selected <- list()
      
      # Store all correlation values and p-values for each category
      all_cor_values <- list()
      all_p_values <- list()
      all_feature_names <- list()
      
      for(category in names(category_cols)) {
        cat(sprintf("  Processing category: %s\n", category))
        X <- X_list[[category]]
        
        # Handle single feature case
        if(ncol(X) == 1) {
          cat(sprintf("    Single feature detected in category %s\n", category))
          if(family == "gaussian") {
            cor_test <- cor.test(X[train_idx], y[train_idx], method = "spearman")
            cor_value <- cor_test$estimate
            p_value <- cor_test$p.value
          } else {
            # For binary outcomes, use biserial correlation
            tryCatch({
              # Calculate point-biserial correlation
              n1 <- sum(y[train_idx] == 1)
              n0 <- sum(y[train_idx] == 0)
              p <- n1 / length(y[train_idx])
              q <- 1 - p
              sd_x <- sd(X[train_idx])
              mean1 <- mean(X[train_idx][y[train_idx] == 1])
              mean0 <- mean(X[train_idx][y[train_idx] == 0])
              cor_value <- (mean1 - mean0) * sqrt(p * q) / sd_x
              # Calculate p-value using t-test
              t_test <- t.test(X[train_idx] ~ y[train_idx])
              p_value <- t_test$p.value
            }, error = function(e) {
              cat(sprintf("    Warning: Biserial correlation test failed for category %s, using all features\n", category))
              cor_value <- 1
              p_value <- 0
            })
          }
          
          # Store correlation and p-value
          all_cor_values[[category]] <- abs(cor_value)
          all_p_values[[category]] <- p_value
          all_feature_names[[category]] <- category_cols[[category]]
          
          if(abs(cor_value) >= correlation_threshold && p_value <= p_value_threshold) {
            selected_features[[category]] <- category_cols[[category]]
            X_selected[[category]] <- X
            cat(sprintf("    Feature selected (correlation: %.4f, p-value: %.4f)\n", cor_value, p_value))
          } else {
            selected_features[[category]] <- category_cols[[category]]
            X_selected[[category]] <- X
            cat(sprintf("    Feature not selected by criteria, using all features\n"))
          }
        } else {
          # Handle multiple features case
          if(family == "gaussian") {
            cor_test <- sapply(1:ncol(X), function(j) {
              cor_test <- cor.test(X[train_idx, j], y[train_idx], method = "spearman")
              return(c(cor_test$estimate, cor_test$p.value))
            })
          } else {
            # For binary outcomes, use biserial correlation
            cor_test <- sapply(1:ncol(X), function(j) {
              tryCatch({
                # Calculate point-biserial correlation
                n1 <- sum(y[train_idx] == 1)
                n0 <- sum(y[train_idx] == 0)
                p <- n1 / length(y[train_idx])
                q <- 1 - p
                sd_x <- sd(X[train_idx, j])
                mean1 <- mean(X[train_idx, j][y[train_idx] == 1])
                mean0 <- mean(X[train_idx, j][y[train_idx] == 0])
                cor_value <- (mean1 - mean0) * sqrt(p * q) / sd_x
                # Calculate p-value using t-test
                t_test <- t.test(X[train_idx, j] ~ y[train_idx])
                p_value <- t_test$p.value
                return(c(cor_value, p_value))
              }, error = function(e) {
                return(c(0, 1))  # If test fails, return non-significant result
              })
            })
          }
          
          # Get correlation values and p-values
          cor_values <- cor_test[1,]
          p_values <- cor_test[2,]
          
          # Store correlation and p-values
          all_cor_values[[category]] <- abs(cor_values)
          all_p_values[[category]] <- p_values
          all_feature_names[[category]] <- category_cols[[category]]
          
          # First try to select features based on correlation threshold and p-value
          selected_idx <- which(abs(cor_values) >= correlation_threshold & p_values <= p_value_threshold)
          
          # If no features selected, keep top min_features_per_category features based on absolute correlation
          if(length(selected_idx) == 0) {
            cat(sprintf("    No features selected by criteria, keeping top %d features by correlation\n", min_features_per_category))
            # Sort features by absolute correlation
            sorted_idx <- order(abs(cor_values), decreasing = TRUE)
            # Take top min_features_per_category or all if less than min_features_per_category
            selected_idx <- sorted_idx[1:min(min_features_per_category, length(sorted_idx))]
          }
          
          if(length(selected_idx) > 0) {
            selected_features[[category]] <- category_cols[[category]][selected_idx]
            X_selected[[category]] <- X[, selected_idx, drop = FALSE]
            cat(sprintf("    Selected %d/%d features\n", length(selected_idx), ncol(X)))
          } else {
            selected_features[[category]] <- category_cols[[category]]
            X_selected[[category]] <- X
            cat(sprintf("    No features selected, using all %d features\n", ncol(X)))
          }
        }
      }
      
      # If max_features_proportion is specified, limit total number of features
      if(!is.null(max_features_proportion)) {
        # Combine all selected features
        all_selected_features <- unlist(selected_features)
        total_features <- length(all_selected_features)
        
        if(total_features > max_features) {
          cat(sprintf("  Total selected features (%d) exceeds maximum allowed (%d), selecting top features by correlation\n", 
                      total_features, max_features))
          
          # Create a data frame with all features, their correlations, and categories
          all_features_df <- data.frame(
            feature = unlist(all_feature_names),
            correlation = unlist(all_cor_values),
            p_value = unlist(all_p_values),
            category = rep(names(category_cols), sapply(all_feature_names, length)),
            stringsAsFactors = FALSE
          )
          
          # Sort by absolute correlation
          all_features_df <- all_features_df[order(abs(all_features_df$correlation), decreasing = TRUE), ]
          
          # Select top max_features features
          top_features <- all_features_df$feature[1:max_features]
          
          # Update selected features for each category
          for(category in names(category_cols)) {
            category_features <- top_features[top_features %in% category_cols[[category]]]
            if(length(category_features) > 0) {
              selected_features[[category]] <- category_features
              X_selected[[category]] <- X_list[[category]][, match(category_features, category_cols[[category]]), drop = FALSE]
            } else {
              selected_features[[category]] <- character(0)
              X_selected[[category]] <- matrix(nrow = nrow(data), ncol = 0)
            }
          }
          
          cat(sprintf("  Selected top %d features across all categories\n", max_features))
        }
      }
    } else {
      selected_features <- category_cols
      X_selected <- X_list
    }
    
    # Initialize previous predictions and metrics
    prev_pred <- NULL
    prev_metric <- NULL
    X_combined_prev <- NULL
    selected_features_prev <- NULL
    
    # Process categories in specified order
    for(j in seq_along(category_order)) {
      current_categories <- category_order[1:j]
      category_name <- paste(current_categories, collapse = "_")
      
      # Print progress for current category combination
      cat(sprintf("\nProcessing category combination: %s\n", category_name))
      
      # Combine features from current categories
      X_combined <- do.call(cbind, lapply(current_categories, function(cat) {
        if(is.null(selected_features[[cat]]) || length(selected_features[[cat]]) == 0) {
          return(matrix(nrow = nrow(data), ncol = 0))
        }
        X_selected[[cat]]
      }))
      
      # Remove correlated features if requested
      if(remove_correlated) {
        cat("  Removing correlated features...\n")
        # Create feature category mapping
        feature_categories <- unlist(lapply(current_categories, function(cat) {
          if(is.null(selected_features[[cat]]) || length(selected_features[[cat]]) == 0) {
            return(character(0))
          }
          rep(cat, ncol(X_selected[[cat]]))
        }))
        
        # Remove correlated features
        result <- remove_correlated_features(X_combined[train_idx,], 
                                             feature_categories,
                                             current_categories,
                                             correlation_cutoff)
        
        # Update selected features and combined matrix
        X_combined <- X_combined[, result$selected, drop = FALSE]
        feature_categories <- feature_categories[result$selected]
        
        # Update selected features for each category
        for(cat in current_categories) {
          cat_idx <- which(feature_categories == cat)
          if(length(cat_idx) > 0) {
            selected_features[[cat]] <- selected_features[[cat]][cat_idx]
          }
        }
        
        cat(sprintf("    Kept %d/%d features after correlation filtering\n", 
                    ncol(X_combined), length(feature_categories)))
      }
      
      # If no features available, set metric to 0 and continue
      if(ncol(X_combined) == 0) {
        if(j == 1) {
          results$metrics[[i]][[category_name]] <- 0
          cat(sprintf("  %s: %.4f\n", metric_name, 0))
        } else {
          results$metrics[[i]][[category_name]] <- 0
          cat(sprintf("  %s: %.4f\n", metric_name, 0))
          cat(sprintf("  Incremental %s: %.4f\n", metric_name, 0))
        }
        results$elastic_net_features[[i]][[category_name]] <- character(0)
        cat("  Selected features: 0\n")
        next
      }
      
      # Fit elastic net model
      cat("  Fitting elastic net model...\n")
      cv_results <- lapply(alpha_grid, function(alpha) {
        cv.glmnet(X_combined[train_idx,], y[train_idx],
                  alpha = alpha,
                  lambda = lambda_grid,
                  nfolds = n_inner_folds,
                  family = family)
      })
      
      best_cv <- which.min(sapply(cv_results, function(x) min(x$cvm)))
      best_alpha <- alpha_grid[best_cv]
      best_lambda <- cv_results[[best_cv]]$lambda[which.min(cv_results[[best_cv]]$cvm)]
      
      # Get predictions
      pred <- predict(cv_results[[best_cv]], X_combined[test_idx,], 
                      s = best_lambda, type = "response")
      
      # Calculate metric
      if(family == "gaussian") {
        current_metric <- 1 - sum((y[test_idx] - pred)^2) / 
          sum((y[test_idx] - mean(y[test_idx]))^2)
      } else {
        # Use Adjusted McFadden's Pseudo R-squared
        # Calculate null model (intercept only)
        null_model <- glm(y[test_idx] ~ 1, family = "binomial")
        null_deviance <- null_model$deviance
        
        # Calculate current model deviance
        # For binomial distribution, deviance = -2 * log-likelihood
        # Here we use predicted probabilities and actual values to calculate log-likelihood
        log_likelihood <- sum(y[test_idx] * log(pred) + (1 - y[test_idx]) * log(1 - pred))
        model_deviance <- -2 * log_likelihood
        
        # Get number of non-zero coefficients (including intercept)
        coefs <- coef(cv_results[[best_cv]], s = best_lambda)
        p <- sum(coefs != 0)  # Count non-zero coefficients including intercept
        
        # Calculate Adjusted McFadden's Pseudo R-squared
        current_metric <- 1 - (model_deviance - p) / null_deviance
        
        # Ensure result is between 0 and 1
        current_metric <- max(0, min(1, current_metric))
      }
      
      # Store metric
      if(j == 1) {
        results$metrics[[i]][[category_name]] <- current_metric
        cat(sprintf("  %s: %.4f\n", metric_name, current_metric))
      } else {
        results$metrics[[i]][[category_name]] <- current_metric - prev_metric
        cat(sprintf("  %s: %.4f\n", metric_name, current_metric))
        cat(sprintf("  Incremental %s: %.4f\n", metric_name, current_metric - prev_metric))
      }
      
      # Store elastic net selected features
      coefs <- coef(cv_results[[best_cv]], s = best_lambda)
      selected_vars <- rownames(coefs)[which(coefs != 0)][-1]  # Remove intercept
      results$elastic_net_features[[i]][[category_name]] <- selected_vars
      cat(sprintf("  Selected features: %d\n", length(selected_vars)))
      
      # Update previous values
      prev_pred <- pred
      prev_metric <- current_metric
      X_combined_prev <- X_combined
      selected_features_prev <- selected_features
    }
  }
  
  # Calculate mean and sd of metrics
  cat("\nCalculating final results...\n")
  mean_metrics <- list()
  sd_metrics <- list()
  
  # Get all category combinations
  category_combinations <- names(results$metrics[[1]])
  
  # Calculate metrics for each category combination
  for(category_name in category_combinations) {
    # Extract values for this category across all folds
    values <- numeric(length(results$metrics))
    for(i in seq_along(results$metrics)) {
      val <- results$metrics[[i]][[category_name]]
      # Handle empty or NULL values
      if(is.null(val) || length(val) == 0) {
        values[i] <- 0
      } else if(is.numeric(val)) {
        values[i] <- val
      } else {
        warning(sprintf("Non-numeric value found for %s in fold %d: %s", 
                        category_name, i, toString(val)))
        values[i] <- 0
      }
    }
    
    # Calculate mean and sd
    mean_metrics[[category_name]] <- mean(values)
    sd_metrics[[category_name]] <- sd(values)
  }
  
  # Calculate feature importance
  cat("\nCalculating feature importance...\n")
  feature_importance <- list()
  n_folds <- length(results$elastic_net_features)
  
  for(category_name in category_combinations) {
    # Initialize feature counts for this category combination
    feature_counts <- table(unlist(lapply(results$elastic_net_features, function(x) x[[category_name]])))
    
    # Calculate importance scores
    importance_scores <- data.frame(
      feature = names(feature_counts),
      selection_frequency = as.numeric(feature_counts),
      importance_score = as.numeric(feature_counts) / n_folds,
      category = sapply(names(feature_counts), function(f) {
        
        if(is.null(f) || f == "" || is.na(f)) return("Unknown")
        for(cat in names(category_cols)) {
          if(f %in% category_cols[[cat]]) return(cat)
        }
        return("Unknown")
      })
    )
    
    importance_scores <- importance_scores[!is.na(importance_scores$feature) & importance_scores$feature != "", ]
    
    # Sort by importance score
    importance_scores <- importance_scores[order(-importance_scores$importance_score), ]
    
    # Store results
    feature_importance[[category_name]] <- importance_scores
    
    # Print summary
    cat(sprintf("\nFeature importance for %s:\n", category_name))
    cat("----------------------------------------\n")
    cat(sprintf("Total features selected: %d\n", nrow(importance_scores)))
    cat("Top 10 most important features:\n")
    print(head(importance_scores, 10))
    cat("----------------------------------------\n")
  }
  
  # Print final summary
  cat("\nFinal Results:\n")
  cat("----------------------------------------\n")
  for(category_name in names(mean_metrics)) {
    cat(sprintf("%s:\n", category_name))
    cat(sprintf("  Mean %s: %.4f (SD: %.4f)\n", 
                metric_name, mean_metrics[[category_name]], sd_metrics[[category_name]]))
  }
  cat("----------------------------------------\n")
  
  # Return results
  return(list(
    family = family,  # Add family to output
    mean_metrics = mean_metrics,
    sd_metrics = sd_metrics,
    pre_selected_features = results$selected_features,
    elastic_net_features = results$elastic_net_features,
    feature_importance = feature_importance,  # Add feature importance to output
    all_folds = results
  ))
}


args     <- commandArgs(trailingOnly=TRUE)
prs   <- read.table(as.character(args[1]), sep = "\t", header = T, row.names = "ID")
load(as.character(args[2]))
sampleCohort <- read.table(as.character(args[3]),header = T)
mbio.all.clr <- readRDS(as.character(args[4]))
cohort <- as.character(args[5])
phen   <- as.character(args[6])
family <- as.character(args[7])
covar  <- as.character(args[8])
outDir   <- as.character(args[9])
outPre   <- as.character(args[10])

# test start
# prs   <- read.table("input/prs/dmp.Hypertension.PRS.tsv", sep = "\t", header = T, row.names = "ID")
# load("../../../202112_SNP_MWAS/SNV_MWAS/01.cleanData/phenotype/full_phen.RData")
# sampleCohort <- read.table("../../../202112_SNP_MWAS/SNV_MWAS/00.rawData/cohortList/sampleCohorts.id.tsv",header = T)
# mbio.all.clr <- readRDS("../../../202112_SNP_MWAS/SNV_MWAS/00.rawData/mbio/mbio.all.clr.rds")
# cohort <- "dmp"
# phen  <- "Hypertension"
# family <- as.character("gaussian")
# covar  <- "Age,Sex"
# outDir   <- as.character("output/PRS")
# outPre   <- as.character("dmp.Hypertension")
# test end

covar <- strsplit(covar, ",") %>% unlist
sample.list <- sampleCohort$NewID[sampleCohort$CohortId==cohort]

phen.df  <- data.frame(Y = full_phen[sample.list,phen])
basic.df <- full_phen %>% dplyr::select(all_of(covar)) %>% as.data.frame(); basic.df <- basic.df[sample.list, , drop = FALSE]; colnames(basic.df) <- covar
mbio.df  <- mbio.all.clr[sample.list,]
prs.df   <- prs[sample.list,]

var.cate <- data.frame(variable = c(colnames(basic.df), colnames(mbio.df), colnames(prs.df)),
                       category = c(rep("Basic",length(colnames(basic.df))),
                                    rep("Species abundance", length(colnames(mbio.df))),
                                    rep("Microbial PRS", length(colnames(prs.df))))
)
category_order <- c("Basic", "Species abundance", "Microbial PRS")

merge.df <- data.frame(phen.df, basic.df, mbio.df, prs.df)
merge.df <- merge.df[!is.na(merge.df$Y),]
merge.df.imp <- impute_mean(merge.df, type = "columnwise", convert_tibble = TRUE)

results <- nested_cv_elastic_net(
  data = merge.df.imp,
  var_categories = var.cate,
  category_order = category_order,
  y_col = "Y",
  family = family,
  n_outer_folds = 10, 
  n_inner_folds = 10,
  feature_selection = TRUE,
  correlation_threshold = 0.01,
  p_value_threshold = 0.05,
  remove_correlated = TRUE,
  correlation_cutoff = 0.5,
  min_features_per_category = 5,
  max_features_proportion = 0.4 
)

meanMetrics <- data.frame(Cohort = cohort,
                          Phenotype = phen,
                          MeanMetrics = c("Basic", "Species abundance", "Microbial PRS"),
                          Value = c(results$mean_metrics$Basic, results$mean_metrics$`Basic_Species abundance`, results$mean_metrics$`Basic_Species abundance_Microbial PRS`)
)

meanMetricsSd <- data.frame(Cohort = cohort,
                            Phenotype = phen,
                            MeanMetricsSd = c("Basic", "Species abundance", "Microbial PRS"),
                            Value = c(results$sd_metrics$Basic, results$sd_metrics$`Basic_Species abundance`, results$sd_metrics$`Basic_Species abundance_Microbial PRS`)
)

featureImportance <- results$feature_importance$`Basic_Species abundance_Microbial PRS`

saveRDS(results, paste(outDir,"/",outPre,".elasticNet.R2.rds",sep = ""))
write.table(meanMetrics, paste(outDir,"/",outPre,".elasticNet.meanMetrics.tsv",sep = ""), sep = "\t", row.names = F, col.names = T, quote = F)
write.table(meanMetricsSd, paste(outDir,"/",outPre,".elasticNet.meanMetricsSd.tsv",sep = ""), sep = "\t", row.names = F, col.names = T, quote = F)
write.table(featureImportance, paste(outDir,"/",outPre,".elasticNet.featureImportance.tsv",sep = ""), sep = "\t", row.names = F, col.names = T, quote = F)
