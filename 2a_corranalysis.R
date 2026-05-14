# ============================================================================
# Radiomic Features Correlation Analysis: Clinical CTs vs MicroCT
# ============================================================================
# Purpose: Compare radiomic features from clinical imaging (NCCT, CTA, CECT, 
#          Perviousness) with gold-standard MicroCT features
#
# Analyses:
#   1. NCCT vs MicroCT
#   2. CTA vs MicroCT
#   3. CECT vs MicroCT
#   4. Perviousness_CTA vs MicroCT
#   5. Perviousness_CECT vs MicroCT
#
# Feature Sets:
#   - Small: firstorder, glcm, glrlm → corranalysis_small/
#   - Medium: firstorder, glcm, glrlm, glszm, gldm → corranalysis_medium/
#   - Full: firstorder, glcm, glrlm, glszm, gldm, ngtdm → corranalysis_full/
#
# Methods: Pearson & Spearman correlation with Benjamini-Hochberg correction
# Output: CSV files and plots in separate folders per analysis size
# ============================================================================

# Load required libraries
required_packages <- c("tidyverse", "corrplot", "ggplot2", "Hmisc")
new_packages <- required_packages[!(required_packages %in% installed.packages()[,"Package"])]
if(length(new_packages)) install.packages(new_packages)

suppressPackageStartupMessages({
  library(tidyverse)
  library(corrplot)
  library(ggplot2)
  library(Hmisc)
})

# ============================================================================
# 1. CONFIGURATION
# ============================================================================

# Define feature sets for each analysis size
feature_sets <- list(
  small = c("firstorder", "glcm", "glrlm"),
  medium = c("firstorder", "glcm", "glrlm", "glszm", "gldm"),
  full = c("firstorder", "glcm", "glrlm", "glszm", "gldm", "ngtdm")
)

# Define output folders for each analysis size
output_folders <- list(
  small = "corranalysis_small",
  medium = "corranalysis_medium",
  full = "corranalysis_full"
)

# Define modalities to compare against MicroCT
modalities_to_test <- c("NCCT", "CTA", "CECT", "Perviousness_CTA", "Perviousness_CECT")

# Reference modality (gold standard)
reference_modality <- "MicroCT"

cat("\n")
cat(rep("=", 70), "\n", sep="")
cat("RADIOMIC CORRELATION ANALYSIS: CLINICAL CT vs MicroCT\n")
cat(rep("=", 70), "\n", sep="")
cat("\nConfiguration:\n")
cat("  Reference modality: ", reference_modality, "\n")
cat("  Clinical modalities: ", paste(modalities_to_test, collapse=", "), "\n")
cat("  Analysis sizes: Small, Medium, Full\n")

# ============================================================================
# 2. DATA LOADING
# ============================================================================

cat("\n", rep("=", 70), "\n", sep="")
cat("LOADING DATA\n")
cat(rep("=", 70), "\n", sep="")

# Read the main CSV file
csv_file <- "radiomic_features_complete.csv"

if (!file.exists(csv_file)) {
  stop(sprintf("ERROR: File not found: %s\n", csv_file))
}

df <- read.csv(csv_file, row.names = 1, stringsAsFactors = FALSE)

cat(sprintf("✓ Data loaded successfully: %s\n", csv_file))
cat(sprintf("  Total Patients: %d\n", nrow(df)))
cat(sprintf("  Total Features: %d\n", ncol(df)))

# ============================================================================
# 3. HELPER FUNCTION: FILTER FEATURES BY CLASS
# ============================================================================

filter_features_by_class <- function(feature_names, feature_classes) {
  # Filter feature names to only include specified feature classes
  # Args:
  #   feature_names: vector of feature names
  #   feature_classes: vector of feature class names to include
  # Returns:
  #   filtered vector of feature names
  
  filtered <- c()
  for (feat in feature_names) {
    # Check if feature contains any of the allowed classes
    for (class_name in feature_classes) {
      if (grepl(paste0("_", class_name, "_"), feat)) {
        filtered <- c(filtered, feat)
        break
      }
    }
  }
  return(filtered)
}

# ============================================================================
# 4. MAIN ANALYSIS FUNCTION
# ============================================================================

perform_analysis <- function(data, clinical_modality, feature_classes, output_dir) {
  
  cat(sprintf("\n--------------------------------------------------------\n"))
  cat(sprintf("ANALYSIS: %s vs %s\n", reference_modality, clinical_modality))
  cat(sprintf("Feature Classes: %s\n", paste(feature_classes, collapse=", ")))
  cat(sprintf("--------------------------------------------------------\n"))
  
  # 1. Identify Columns
  # -------------------
  # Find all columns starting with MicroCT_
  ref_cols <- grep(paste0("^", reference_modality, "_"), names(data), value = TRUE)
  # Find all columns starting with the clinical modality
  clin_cols <- grep(paste0("^", clinical_modality, "_"), names(data), value = TRUE)
  
  # Filter by feature classes
  ref_cols <- filter_features_by_class(ref_cols, feature_classes)
  clin_cols <- filter_features_by_class(clin_cols, feature_classes)
  
  cat(sprintf("  MicroCT features (filtered): %d\n", length(ref_cols)))
  cat(sprintf("  %s features (filtered): %d\n", clinical_modality, length(clin_cols)))
  
  # 2. Match Features
  # -----------------
  # Remove the modality prefix to get the "base" feature name
  ref_features_base <- gsub(paste0("^", reference_modality, "_"), "", ref_cols)
  clin_features_base <- gsub(paste0("^", clinical_modality, "_"), "", clin_cols)
  
  # Find features present in both sets
  common_features <- intersect(ref_features_base, clin_features_base)
  
  cat(sprintf("  Matching features: %d\n", length(common_features)))
  
  if(length(common_features) == 0) {
    cat("  ⚠️  No matching features found. Skipping...\n")
    return(NULL)
  }
  
  # 3. Calculate Correlations (Both Pearson and Spearman)
  # ------------------------------------------------------
  results_list <- list()
  
  for (feat in common_features) {
    # Reconstruct full column names
    col_ref <- paste0(reference_modality, "_", feat)
    col_clin <- paste0(clinical_modality, "_", feat)
    
    # Extract vectors and remove NAs
    vec_ref <- data[[col_ref]]
    vec_clin <- data[[col_clin]]
    
    valid_indices <- !is.na(vec_ref) & !is.na(vec_clin)
    
    if (sum(valid_indices) > 3) {
      # Perform Pearson Correlation
      pearson_test <- cor.test(vec_ref[valid_indices], vec_clin[valid_indices], 
                               method = "pearson")
      
      # Perform Spearman Correlation
      spearman_test <- cor.test(vec_ref[valid_indices], vec_clin[valid_indices], 
                                method = "spearman", exact = FALSE)
      
      results_list[[feat]] <- data.frame(
        Feature = feat,
        Modality = clinical_modality,
        N_Patients = sum(valid_indices),
        Pearson_R = pearson_test$estimate,
        Pearson_P = pearson_test$p.value,
        Spearman_Rho = spearman_test$estimate,
        Spearman_P = spearman_test$p.value,
        stringsAsFactors = FALSE
      )
    }
  }
  
  # Combine into a dataframe
  results_df <- do.call(rbind, results_list)
  rownames(results_df) <- NULL
  
  # 4. Multiple Testing Correction (Benjamini-Hochberg)
  # ---------------------------------------------------
  results_df$Pearson_P_Adj_BH <- p.adjust(results_df$Pearson_P, method = "BH")
  results_df$Spearman_P_Adj_BH <- p.adjust(results_df$Spearman_P, method = "BH")
  
  # Add Significance Labels for both methods
  results_df$Pearson_Significance <- cut(results_df$Pearson_P_Adj_BH,
                                         breaks = c(-Inf, 0.001, 0.01, 0.05, Inf),
                                         labels = c("***", "**", "*", "ns"))
  
  results_df$Spearman_Significance <- cut(results_df$Spearman_P_Adj_BH,
                                          breaks = c(-Inf, 0.001, 0.01, 0.05, Inf),
                                          labels = c("***", "**", "*", "ns"))
  
  # 5. Sort by Spearman correlation strength (descending)
  # -----------------------------------------------------
  results_df <- results_df %>% arrange(desc(abs(Spearman_Rho)))
  
  # 6. Export Results Table
  # -----------------------
  filename <- file.path(output_dir, paste0("Correlation_Results_", clinical_modality, ".csv"))
  write.csv(results_df, filename, row.names = FALSE)
  cat(sprintf("  ✓ Saved results: %s\n", filename))
  
  # 7. Generate Visualizations
  # --------------------------
  
  # A. Bar plot of Top 20 Correlations (Spearman)
  if (nrow(results_df) >= 20) {
    top_20 <- head(results_df, 20)
  } else {
    top_20 <- results_df
  }
  
  p1 <- ggplot(top_20, aes(x = reorder(Feature, Spearman_Rho), y = Spearman_Rho, fill = Spearman_Rho)) +
    geom_bar(stat = "identity") +
    coord_flip() +
    scale_fill_gradient2(low = "blue", mid = "white", high = "red", 
                        midpoint = 0, limits = c(-1, 1)) +
    theme_minimal() +
    labs(title = paste("Top", min(20, nrow(results_df)), "Correlated Features:", 
                      clinical_modality, "vs", reference_modality),
         subtitle = "Spearman Correlation",
         x = "Feature", y = "Spearman Rho") +
    theme(axis.text.y = element_text(size = 7),
          plot.title = element_text(size = 11, face = "bold"))
  
  plot_file <- file.path(output_dir, paste0("Plot_Top20_Spearman_", clinical_modality, ".png"))
  ggsave(plot_file, p1, width = 10, height = 8, dpi = 300)
  cat(sprintf("  ✓ Saved plot: %s\n", basename(plot_file)))
  
  # B. Bar plot of Top 20 Correlations (Pearson)
  results_df_pearson <- results_df %>% arrange(desc(abs(Pearson_R)))
  
  if (nrow(results_df_pearson) >= 20) {
    top_20_pearson <- head(results_df_pearson, 20)
  } else {
    top_20_pearson <- results_df_pearson
  }
  
  p2 <- ggplot(top_20_pearson, aes(x = reorder(Feature, Pearson_R), y = Pearson_R, fill = Pearson_R)) +
    geom_bar(stat = "identity") +
    coord_flip() +
    scale_fill_gradient2(low = "blue", mid = "white", high = "red", 
                        midpoint = 0, limits = c(-1, 1)) +
    theme_minimal() +
    labs(title = paste("Top", min(20, nrow(results_df_pearson)), "Correlated Features:", 
                      clinical_modality, "vs", reference_modality),
         subtitle = "Pearson Correlation",
         x = "Feature", y = "Pearson R") +
    theme(axis.text.y = element_text(size = 7),
          plot.title = element_text(size = 11, face = "bold"))
  
  plot_file <- file.path(output_dir, paste0("Plot_Top20_Pearson_", clinical_modality, ".png"))
  ggsave(plot_file, p2, width = 10, height = 8, dpi = 300)
  cat(sprintf("  ✓ Saved plot: %s\n", basename(plot_file)))
  
  # C. Correlation Distribution Histograms
  p3 <- ggplot(results_df, aes(x = Spearman_Rho)) +
    geom_histogram(binwidth = 0.1, fill = "steelblue", color = "black", alpha = 0.7) +
    theme_minimal() +
    labs(title = paste("Distribution of Spearman Correlations:", clinical_modality, "vs", reference_modality),
         x = "Spearman Rho", y = "Count") +
    theme(plot.title = element_text(size = 11, face = "bold"))
  
  plot_file <- file.path(output_dir, paste0("Plot_Hist_Spearman_", clinical_modality, ".png"))
  ggsave(plot_file, p3, width = 8, height = 6, dpi = 300)
  cat(sprintf("  ✓ Saved plot: %s\n", basename(plot_file)))
  
  p4 <- ggplot(results_df, aes(x = Pearson_R)) +
    geom_histogram(binwidth = 0.1, fill = "coral", color = "black", alpha = 0.7) +
    theme_minimal() +
    labs(title = paste("Distribution of Pearson Correlations:", clinical_modality, "vs", reference_modality),
         x = "Pearson R", y = "Count") +
    theme(plot.title = element_text(size = 11, face = "bold"))
  
  plot_file <- file.path(output_dir, paste0("Plot_Hist_Pearson_", clinical_modality, ".png"))
  ggsave(plot_file, p4, width = 8, height = 6, dpi = 300)
  cat(sprintf("  ✓ Saved plot: %s\n", basename(plot_file)))
  
  # D. Scatter plot: Pearson vs Spearman
  p5 <- ggplot(results_df, aes(x = Pearson_R, y = Spearman_Rho)) +
    geom_point(alpha = 0.5, color = "darkgreen") +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "red") +
    theme_minimal() +
    labs(title = paste("Pearson vs Spearman Correlation:", clinical_modality, "vs", reference_modality),
         x = "Pearson R", y = "Spearman Rho") +
    theme(plot.title = element_text(size = 11, face = "bold"))
  
  plot_file <- file.path(output_dir, paste0("Plot_Pearson_vs_Spearman_", clinical_modality, ".png"))
  ggsave(plot_file, p5, width = 8, height = 6, dpi = 300)
  cat(sprintf("  ✓ Saved plot: %s\n", basename(plot_file)))
  
  # 8. Summary Statistics
  # ---------------------
  cat(sprintf("\n  Summary Statistics:\n"))
  cat(sprintf("    Features analyzed: %d\n", nrow(results_df)))
  cat(sprintf("    Spearman |rho| > 0.5: %d (%.1f%%)\n", 
              sum(abs(results_df$Spearman_Rho) > 0.5),
              100 * sum(abs(results_df$Spearman_Rho) > 0.5) / nrow(results_df)))
  cat(sprintf("    Spearman significant (p_adj < 0.05): %d (%.1f%%)\n",
              sum(results_df$Spearman_P_Adj_BH < 0.05),
              100 * sum(results_df$Spearman_P_Adj_BH < 0.05) / nrow(results_df)))
  cat(sprintf("    Pearson |r| > 0.5: %d (%.1f%%)\n", 
              sum(abs(results_df$Pearson_R) > 0.5),
              100 * sum(abs(results_df$Pearson_R) > 0.5) / nrow(results_df)))
  cat(sprintf("    Pearson significant (p_adj < 0.05): %d (%.1f%%)\n",
              sum(results_df$Pearson_P_Adj_BH < 0.05),
              100 * sum(results_df$Pearson_P_Adj_BH < 0.05) / nrow(results_df)))
  
  return(results_df)
}

# ============================================================================
# 5. RUN ANALYSES FOR ALL FEATURE SETS
# ============================================================================

cat("\n", rep("=", 70), "\n", sep="")
cat("RUNNING CORRELATION ANALYSES\n")
cat(rep("=", 70), "\n", sep="")

# Loop through each analysis size
for (size_name in names(feature_sets)) {
  
  cat("\n")
  cat(rep("#", 70), "\n", sep="")
  cat(sprintf("### ANALYSIS SIZE: %s ###\n", toupper(size_name)))
  cat(rep("#", 70), "\n", sep="")
  
  feature_classes <- feature_sets[[size_name]]
  output_dir <- output_folders[[size_name]]
  
  # Create output directory if it doesn't exist
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
    cat(sprintf("✓ Created directory: %s\n", output_dir))
  } else {
    cat(sprintf("✓ Using directory: %s\n", output_dir))
  }
  
  # Store all results for this analysis size
  all_results <- list()
  
  # Loop through each modality
  for (mod in modalities_to_test) {
    # Check if columns for this modality exist in the data
    if (any(grepl(paste0("^", mod, "_"), names(df)))) {
      results <- perform_analysis(df, mod, feature_classes, output_dir)
      
      if (!is.null(results)) {
        all_results[[mod]] <- results
      }
    } else {
      cat(sprintf("\n⚠️  Warning: No columns found for modality %s. Skipping.\n", mod))
    }
  }
  
  # 6. Create Combined Summary Table
  # ---------------------------------
  if (length(all_results) > 0) {
    cat(sprintf("\n--- Creating combined summary for %s analysis ---\n", size_name))
    
    combined_df <- bind_rows(all_results)
    
    # Save combined results
    combined_file <- file.path(output_dir, "Correlation_Results_ALL_MODALITIES.csv")
    write.csv(combined_df, combined_file, row.names = FALSE)
    cat(sprintf("✓ Saved combined results: %s\n", combined_file))
    
    # Create summary statistics table
    summary_stats <- combined_df %>%
      group_by(Modality) %>%
      summarise(
        N_Features = n(),
        Mean_Spearman_Rho = mean(abs(Spearman_Rho), na.rm = TRUE),
        Median_Spearman_Rho = median(abs(Spearman_Rho), na.rm = TRUE),
        Spearman_Strong_Corr = sum(abs(Spearman_Rho) > 0.5, na.rm = TRUE),
        Spearman_Significant = sum(Spearman_P_Adj_BH < 0.05, na.rm = TRUE),
        Mean_Pearson_R = mean(abs(Pearson_R), na.rm = TRUE),
        Median_Pearson_R = median(abs(Pearson_R), na.rm = TRUE),
        Pearson_Strong_Corr = sum(abs(Pearson_R) > 0.5, na.rm = TRUE),
        Pearson_Significant = sum(Pearson_P_Adj_BH < 0.05, na.rm = TRUE),
        .groups = 'drop'
      )
    
    summary_file <- file.path(output_dir, "Summary_Statistics.csv")
    write.csv(summary_stats, summary_file, row.names = FALSE)
    cat(sprintf("✓ Saved summary statistics: %s\n", summary_file))
    
    # Print summary table
    cat("\nSummary Statistics:\n")
    print(summary_stats)
  }
  
  cat(sprintf("\n✓ Completed %s analysis\n", size_name))
}

# ============================================================================
# 7. FINAL SUMMARY
# ============================================================================

cat("\n")
cat(rep("=", 70), "\n", sep="")
cat("ALL ANALYSES COMPLETE\n")
cat(rep("=", 70), "\n", sep="")

cat("\nOutput directories created:\n")
for (size_name in names(output_folders)) {
  cat(sprintf("  - %s/\n", output_folders[[size_name]]))
  
  # List files in each directory
  files <- list.files(output_folders[[size_name]], pattern = "\\.(csv|png)$")
  cat(sprintf("    Files: %d CSV, %d PNG\n", 
              sum(grepl("\\.csv$", files)),
              sum(grepl("\\.png$", files))))
}

cat("\nFor each analysis size, you will find:\n")
cat("  - Correlation_Results_[MODALITY].csv (detailed results for each modality)\n")
cat("  - Correlation_Results_ALL_MODALITIES.csv (combined results)\n")
cat("  - Summary_Statistics.csv (summary table)\n")
cat("  - Plot_Top20_Spearman_[MODALITY].png (top 20 features by Spearman)\n")
cat("  - Plot_Top20_Pearson_[MODALITY].png (top 20 features by Pearson)\n")
cat("  - Plot_Hist_Spearman_[MODALITY].png (Spearman distribution)\n")
cat("  - Plot_Hist_Pearson_[MODALITY].png (Pearson distribution)\n")
cat("  - Plot_Pearson_vs_Spearman_[MODALITY].png (comparison plot)\n")

cat("\n")
cat(rep("=", 70), "\n", sep="")
cat("✓ Analysis complete! Check the output folders for results.\n")
cat(rep("=", 70), "\n", sep="")
