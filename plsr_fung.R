# ==================== PLSR Analysis ====================
# Function: Perform PLSR analysis to screen microbial biomarkers based on correlation analysis results
# Input: Filtered data from Code 1 output
# Output: Important microbial biomarkers with VIP > 1
# ======================================================

# 1. Load required packages
library(mixOmics)
library(ggplot2)
library(dplyr)

# 2. Set working directory (same as Code 1)
setwd("E:/litteralis_microorganism/literralis_three/data_analysis0907/plsr_biomarker/fungus")

# 3. Read data saved from Code 1
cat("Reading data filtered by correlation analysis...\n")

# Check if files exist
required_files <- c(
  "correlation_results/microbes_for_plsr.csv",
  "correlation_results/metabolites_for_plsr.csv",
  "correlation_results/genes_for_plsr.csv"
)

files_exist <- sapply(required_files, file.exists)
if (!all(files_exist)) {
  stop("Required data files not found. Please run code 1 for correlation analysis first.")
}

# Read data
microbes_plsr <- read.csv("correlation_results/microbes_for_plsr.csv", row.names = 1, check.names = FALSE)
metabolites_plsr <- read.csv("correlation_results/metabolites_for_plsr.csv", row.names = 1, check.names = FALSE)
genes_plsr <- read.csv("correlation_results/genes_for_plsr.csv", row.names = 1, check.names = FALSE)

cat("Data read successfully:\n")
cat("  Microbial data dimensions:", dim(microbes_plsr), "\n")
cat("  Metabolite data dimensions:", dim(metabolites_plsr), "\n")
cat("  Gene data dimensions:", dim(genes_plsr), "\n")

# 4. Check sample consistency
sample_check <- identical(rownames(microbes_plsr), rownames(metabolites_plsr)) &&
  identical(rownames(microbes_plsr), rownames(genes_plsr))

if (!sample_check) {
  cat("Warning: Sample IDs are inconsistent, aligning samples...\n")
  common_samples <- Reduce(intersect, list(
    rownames(microbes_plsr),
    rownames(metabolites_plsr),
    rownames(genes_plsr)
  ))
  
  microbes_plsr <- microbes_plsr[common_samples, , drop = FALSE]
  metabolites_plsr <- metabolites_plsr[common_samples, , drop = FALSE]
  genes_plsr <- genes_plsr[common_samples, , drop = FALSE]
  
  cat("Number of samples after alignment:", length(common_samples), "\n")
}

# 5. Define PLSR analysis function (fixed version)
run_plsr_analysis <- function(X, Y, analysis_name, ncomp_max = 3) {
  cat("\nStarting PLSR analysis for", analysis_name, "...\n")
  
  # Check data dimensions
  if (ncol(X) < 2) {
    cat("  Warning: Less than 2 predictor variables, skipping", analysis_name, "analysis\n")
    return(NULL)
  }
  
  if (ncol(Y) < 1) {
    cat("  Warning: Response variable is empty, skipping", analysis_name, "analysis\n")
    return(NULL)
  }
  
  # Determine maximum number of components (adjusted based on sample size)
  actual_ncomp_max <- min(ncomp_max, ncol(X), nrow(X) - 1)
  
  if (actual_ncomp_max < 1) {
    cat("  Error: Cannot determine number of components, skipping analysis\n")
    return(NULL)
  }
  
  cat("  Maximum number of components set to:", actual_ncomp_max, "\n")
  
  # Initial PLSR model
  pls_model <- pls(
    X = as.matrix(X),
    Y = as.matrix(Y),
    ncomp = actual_ncomp_max,
    scale = TRUE
  )
  
  # Cross-validation to determine optimal number of components (leave-one-out, suitable for small samples)
  cat("  Performing cross-validation to determine optimal number of components...\n")
  set.seed(123)
  
  # Attempt cross-validation with error handling
  tryCatch({
    perf_result <- perf(pls_model, validation = "loo", folds = nrow(X))
    
    # Extract Q² values and handle potential non-numeric issues
    q2_values <- perf_result$Q2.total
    
    # Check if Q² values are valid
    if (is.null(q2_values) || all(is.na(q2_values)) || !is.numeric(q2_values)) {
      cat("  Warning: Unable to obtain valid Q² values, using default values\n")
      q2_values <- rep(NA, actual_ncomp_max)
      optimal_ncomp <- 1  # Use 1 component by default
    } else {
      # Ensure q2_values is a numeric vector
      q2_values <- as.numeric(q2_values)
      
      # Select number of components that maximizes Q² (ignore NA values)
      valid_q2 <- q2_values[!is.na(q2_values)]
      if (length(valid_q2) > 0) {
        optimal_ncomp <- which.max(valid_q2)
      } else {
        optimal_ncomp <- 1  # Use 1 component by default
      }
    }
    
    cat("  Optimal number of components:", optimal_ncomp, "\n")
    
    # Safely display Q² values
    if (all(is.na(q2_values))) {
      cat("  Q² values per component: cannot compute\n")
    } else {
      cat("  Q² values per component:", round(q2_values, 3), "\n")
    }
    
  }, error = function(e) {
    cat("  Cross-validation error:", e$message, "\n")
    cat("  Continuing analysis with 1 component\n")
    optimal_ncomp <- 1
    q2_values <- rep(NA, actual_ncomp_max)
  })
  
  # Retrain model with optimal number of components (if cross-validation failed, use 1 component)
  if (!exists("optimal_ncomp")) {
    optimal_ncomp <- 1
  }
  
  final_model <- pls(
    X = as.matrix(X),
    Y = as.matrix(Y),
    ncomp = optimal_ncomp,
    scale = TRUE
  )
  
  # Extract VIP scores
  vip_scores <- vip(final_model)
  
  # Calculate mean VIP score
  if (optimal_ncomp > 1) {
    avg_vip <- apply(vip_scores, 1, mean, na.rm = TRUE)
  } else {
    avg_vip <- as.vector(vip_scores)
  }
  
  # Create results data frame
  vip_results <- data.frame(
    Microbe = rownames(vip_scores),
    VIP_Score = avg_vip,
    VIP_Class = ifelse(avg_vip > 1, "VIP>1", "VIP≤1")
  ) %>%
    arrange(desc(VIP_Score))
  
  # Select important biomarkers (VIP > 1)
  important_biomarkers <- vip_results %>%
    filter(VIP_Score > 1) %>%
    arrange(desc(VIP_Score))
  
  cat("  Number of microbial biomarkers with VIP>1:", nrow(important_biomarkers), "\n")
  
  if (nrow(important_biomarkers) > 0) {
    cat("  Top 5 important biomarkers:\n")
    for (i in 1:min(5, nrow(important_biomarkers))) {
      cat("    ", i, ". ", important_biomarkers$Microbe[i], 
          " (VIP = ", round(important_biomarkers$VIP_Score[i], 3), ")\n", sep = "")
    }
  }
  
  # Return results
  list(
    model = final_model,
    vip_scores = vip_scores,
    vip_results = vip_results,
    important_biomarkers = important_biomarkers,
    optimal_ncomp = optimal_ncomp,
    q2_values = if (exists("q2_values")) q2_values else rep(NA, actual_ncomp_max),
    summary = data.frame(
      Analysis = analysis_name,
      n_Predictors = ncol(X),
      n_Response = ncol(Y),
      n_Samples = nrow(X),
      Optimal_ncomp = optimal_ncomp,
      n_VIP_gt_1 = nrow(important_biomarkers),
      Max_VIP = ifelse(nrow(important_biomarkers) > 0, 
                       max(important_biomarkers$VIP_Score), NA),
      Mean_Q2 = if (exists("q2_values") && !all(is.na(q2_values))) {
        mean(q2_values[1:optimal_ncomp], na.rm = TRUE)
      } else {
        NA
      }
    )
  )
}

# 6. Perform PLSR analysis
cat("\n========== Starting PLSR analysis ==========\n")

# 6.1 Metabolite PLSR analysis
metabolite_plsr <- run_plsr_analysis(
  X = microbes_plsr,
  Y = metabolites_plsr,
  analysis_name = "Metabolite-PLSR",
  ncomp_max = 2  # For 18 samples, limiting to 2 components is safer
)

# 6.2 Gene PLSR analysis
gene_plsr <- run_plsr_analysis(
  X = microbes_plsr,
  Y = genes_plsr,
  analysis_name = "Gene-PLSR",
  ncomp_max = 2
)

# 7. Save results
cat("\nSaving PLSR analysis results...\n")

# Create output directory
if (!dir.exists("plsr_results")) {
  dir.create("plsr_results")
}

# 7.1 Save metabolite PLSR results
if (!is.null(metabolite_plsr)) {
  write.csv(metabolite_plsr$vip_results, 
            "plsr_results/metabolite_vip_results.csv", 
            row.names = FALSE)
  
  if (nrow(metabolite_plsr$important_biomarkers) > 0) {
    write.csv(metabolite_plsr$important_biomarkers, 
              "plsr_results/metabolite_important_biomarkers.csv", 
              row.names = FALSE)
  }
  
  write.csv(metabolite_plsr$summary, 
            "plsr_results/metabolite_plsr_summary.csv", 
            row.names = FALSE)
  
  cat("Metabolite PLSR results saved\n")
}

# 7.2 Save gene PLSR results
if (!is.null(gene_plsr)) {
  write.csv(gene_plsr$vip_results, 
            "plsr_results/gene_vip_results.csv", 
            row.names = FALSE)
  
  if (nrow(gene_plsr$important_biomarkers) > 0) {
    write.csv(gene_plsr$important_biomarkers, 
              "plsr_results/gene_important_biomarkers.csv", 
              row.names = FALSE)
  }
  
  write.csv(gene_plsr$summary, 
            "plsr_results/gene_plsr_summary.csv", 
            row.names = FALSE)
  
  cat("Gene PLSR results saved\n")
}

# 8. Result visualization (simplified, avoiding complex plots)
cat("\nGenerating visualization plots...\n")

if (!dir.exists("plsr_plots")) {
  dir.create("plsr_plots")
}

# 8.1 Metabolite PLSR VIP plot
if (!is.null(metabolite_plsr) && nrow(metabolite_plsr$vip_results) > 0) {
  # Take top 15 microbes (or all)
  top_n <- min(15, nrow(metabolite_plsr$vip_results))
  vip_data <- head(metabolite_plsr$vip_results, top_n)
  
  p1 <- ggplot(vip_data, aes(x = reorder(Microbe, VIP_Score), y = VIP_Score, fill = VIP_Class)) +
    geom_bar(stat = "identity", alpha = 0.8) +
    geom_hline(yintercept = 1, linetype = "dashed", color = "red", linewidth = 1) +
    coord_flip() +
    labs(title = "Metabolite PLSR: Microbial VIP Values",
         subtitle = paste("Optimal number of components:", metabolite_plsr$optimal_ncomp),
         x = "Microbial genus", y = "VIP Value") +
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5),
          plot.subtitle = element_text(hjust = 0.5)) +
    scale_fill_manual(values = c("VIP>1" = "#2E86AB", "VIP≤1" = "#A3BAC3"))
  
  ggsave("plsr_plots/metabolite_vip_plot.png", p1, width = 10, height = 6, dpi = 300)
  cat("  Metabolite VIP plot saved: plsr_plots/metabolite_vip_plot.png\n")
}

# 8.2 Gene PLSR VIP plot
if (!is.null(gene_plsr) && nrow(gene_plsr$vip_results) > 0) {
  top_n <- min(15, nrow(gene_plsr$vip_results))
  vip_data <- head(gene_plsr$vip_results, top_n)
  
  p2 <- ggplot(vip_data, aes(x = reorder(Microbe, VIP_Score), y = VIP_Score, fill = VIP_Class)) +
    geom_bar(stat = "identity", alpha = 0.8) +
    geom_hline(yintercept = 1, linetype = "dashed", color = "red", linewidth = 1) +
    coord_flip() +
    labs(title = "Gene PLSR: Microbial VIP Values",
         subtitle = paste("Optimal number of components:", gene_plsr$optimal_ncomp),
         x = "Microbial genus", y = "VIP Value") +
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5),
          plot.subtitle = element_text(hjust = 0.5)) +
    scale_fill_manual(values = c("VIP>1" = "#28AFB0", "VIP≤1" = "#A3BAC3"))
  
  ggsave("plsr_plots/gene_vip_plot.png", p2, width = 10, height = 6, dpi = 300)
  cat("  Gene VIP plot saved: plsr_plots/gene_vip_plot.png\n")
}

# 9. Generate comprehensive report
cat("\nGenerating analysis report...\n")

report <- paste0(
  "PLSR Analysis Report\n",
  "====================\n",
  "Analysis time: ", Sys.time(), "\n",
  "Number of samples: ", nrow(microbes_plsr), "\n",
  "Number of microbial genera: ", ncol(microbes_plsr), "\n\n"
)

# Add metabolite PLSR results
if (!is.null(metabolite_plsr)) {
  report <- paste0(report,
                   "Metabolite PLSR analysis results:\n",
                   "  Predictors: ", metabolite_plsr$summary$n_Predictors, " microbial genera\n",
                   "  Response variables: ", metabolite_plsr$summary$n_Response, " metabolites\n",
                   "  Optimal number of components: ", metabolite_plsr$optimal_ncomp, "\n",
                   "  Number of VIP>1 biomarkers: ", metabolite_plsr$summary$n_VIP_gt_1, "\n"
  )
  
  if (metabolite_plsr$summary$n_VIP_gt_1 > 0) {
    report <- paste0(report, "  Top 3 important biomarkers:\n")
    top3 <- head(metabolite_plsr$important_biomarkers, 3)
    for (i in 1:nrow(top3)) {
      report <- paste0(report, "    ", i, ". ", top3$Microbe[i], 
                       " (VIP = ", round(top3$VIP_Score[i], 3), ")\n")
    }
  }
  report <- paste0(report, "\n")
}

# Add gene PLSR results
if (!is.null(gene_plsr)) {
  report <- paste0(report,
                   "Gene PLSR analysis results:\n",
                   "  Predictors: ", gene_plsr$summary$n_Predictors, " microbial genera\n",
                   "  Response variables: ", gene_plsr$summary$n_Response, " genes\n",
                   "  Optimal number of components: ", gene_plsr$optimal_ncomp, "\n",
                   "  Number of VIP>1 biomarkers: ", gene_plsr$summary$n_VIP_gt_1, "\n"
  )
  
  if (gene_plsr$summary$n_VIP_gt_1 > 0) {
    report <- paste0(report, "  Top 3 important biomarkers:\n")
    top3 <- head(gene_plsr$important_biomarkers, 3)
    for (i in 1:nrow(top3)) {
      report <- paste0(report, "    ", i, ". ", top3$Microbe[i], 
                       " (VIP = ", round(top3$VIP_Score[i], 3), ")\n")
    }
  }
  report <- paste0(report, "\n")
}

# Add common biomarker information
if (!is.null(metabolite_plsr) && !is.null(gene_plsr)) {
  if (metabolite_plsr$summary$n_VIP_gt_1 > 0 && gene_plsr$summary$n_VIP_gt_1 > 0) {
    metab_sig <- metabolite_plsr$important_biomarkers$Microbe
    gene_sig <- gene_plsr$important_biomarkers$Microbe
    common_sig <- intersect(metab_sig, gene_sig)
    
    report <- paste0(report,
                     "Common important biomarker analysis:\n",
                     "  Number of common VIP>1 biomarkers: ", length(common_sig), "\n"
    )
    
    if (length(common_sig) > 0) {
      report <- paste0(report, "  Specific genera: ", paste(common_sig, collapse = ", "), "\n")
      
      # Save common biomarkers
      common_df <- data.frame(
        Microbe = common_sig,
        Metabolite_VIP = metabolite_plsr$vip_results$VIP_Score[
          match(common_sig, metabolite_plsr$vip_results$Microbe)],
        Gene_VIP = gene_plsr$vip_results$VIP_Score[
          match(common_sig, gene_plsr$vip_results$Microbe)]
      )
      write.csv(common_df, "plsr_results/common_biomarkers.csv", row.names = FALSE)
    }
    report <- paste0(report, "\n")
  }
}

report <- paste0(report,
                 "Output files:\n",
                 "  plsr_results/ - All PLSR analysis results\n",
                 "  plsr_plots/ - Visualization plots\n\n",
                 "Analysis completed!\n"
)

cat(report)
writeLines(report, "plsr_results/plsr_analysis_report.txt")

cat("\n✅ PLSR analysis completed! All results saved.\n")