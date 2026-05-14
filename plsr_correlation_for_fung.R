# ==================== Spearman Correlation Analysis ====================

rm(list=ls())
# 1. Load required packages
library(psych)
library(dplyr)
library(tidyr)

# 2. Set working directory
setwd("E:/litteralis_microorganism/literralis_three/data_analysis0907/plsr_biomarker/fungus")

# 3. Read data
otu_genus <- read.csv("otu_fung_genus.csv", row.names = 1, check.names = FALSE)
metabolites <- read.csv("metabolism_abundance_normalized2.csv", row.names = 1, check.names = FALSE)
hubgenes <- read.csv("hubgene_normalized.csv", row.names = 1, check.names = FALSE)

# 4. Basic data check
cat("Data dimension check:\n")
cat("Microbes:", dim(otu_genus), "\n")
cat("Metabolites:", dim(metabolites), "\n")
cat("Hub genes:", dim(hubgenes), "\n")

# 5. Microbial data preprocessing
prevalence_threshold <- 0.10
min_samples <- ceiling(nrow(otu_genus) * prevalence_threshold)
prevalence_counts <- colSums(otu_genus > 0)
keep_taxa <- prevalence_counts >= min_samples
otu_filtered <- otu_genus[, keep_taxa, drop = FALSE]

cat("\nMicrobial data filtering results:\n")
cat("Original number of genera:", ncol(otu_genus), "\n")
cat("Number of genera after filtering (present in ≥", min_samples, "samples):", ncol(otu_filtered), "\n", sep = "")

# 5.3 Align samples
common_samples <- Reduce(intersect, list(rownames(otu_filtered), 
                                         rownames(metabolites), 
                                         rownames(hubgenes)))

otu_final <- otu_filtered[common_samples, ]
metabolites_final <- metabolites[common_samples, ]
hubgenes_final <- hubgenes[common_samples, ]

cat("Number of common samples after alignment:", length(common_samples), "\n")

# 6. Define optimized correlation analysis function (vectorized calculation)
calculate_correlations_fast <- function(microbe_data, target_data, target_name) {
  # Convert to matrices
  microbe_mat <- as.matrix(microbe_data)
  target_mat <- as.matrix(target_data)
  
  # Get dimensions
  n_microbes <- ncol(microbe_mat)
  n_targets <- ncol(target_mat)
  n_samples <- nrow(microbe_mat)
  
  cat("Starting", target_name, "correlation calculation:", n_microbes, "microbes ×", n_targets, "targets\n")
  
  # Rank data (basis for Spearman correlation)
  microbe_rank <- apply(microbe_mat, 2, rank)
  target_rank <- apply(target_mat, 2, rank)
  
  # Center ranked data
  microbe_centered <- scale(microbe_rank, center = TRUE, scale = FALSE)
  target_centered <- scale(target_rank, center = TRUE, scale = FALSE)
  
  # Calculate Spearman correlation coefficient matrix (vectorized)
  r_matrix <- cor(microbe_rank, target_rank, method = "pearson")  # Pearson on ranks = Spearman
  
  # Calculate t-statistic and p-value matrix
  t_matrix <- (r_matrix * sqrt(n_samples - 2)) / sqrt(1 - r_matrix^2)
  p_matrix <- -2 * expm1(pt(abs(t_matrix), (n_samples - 2), log.p = TRUE))
  
  # Convert results to long format
  results_long <- expand.grid(
    Microbe = colnames(microbe_data),
    Target = colnames(target_data)
  )
  
  results_long$rho <- as.vector(r_matrix)
  results_long$p_value <- as.vector(p_matrix)
  
  # Perform FDR correction on p-values [6,7](@ref)
  results_long$p_adj <- p.adjust(results_long$p_value, method = "BH")
  
  # Filter significant pairs: p_adj < 0.05 and |rho| >= 0.6
  significant <- results_long %>%
    filter(p_adj < 0.05 & abs(rho) >= 0.6) %>%
    arrange(desc(abs(rho)))
  
  # Extract significant microbes and targets
  sig_microbes <- unique(significant$Microbe)
  sig_targets <- unique(significant$Target)
  
  # Summarize results
  list(
    all_results = results_long,
    significant_pairs = significant,
    significant_microbes = sig_microbes,
    significant_targets = sig_targets,
    summary = data.frame(
      Target_Type = target_name,
      Total_Pairs = nrow(results_long),
      Significant_Pairs = nrow(significant),
      Significant_Microbes = length(sig_microbes),
      Significant_Targets = length(sig_targets)
    )
  )
}

# 7. Perform optimized correlation analysis
cat("\nStarting optimized Spearman correlation analysis...\n")
start_time <- Sys.time()

# 7.1 Metabolite correlation analysis
metabolite_results <- calculate_correlations_fast(
  microbe_data = otu_final,
  target_data = metabolites_final,
  target_name = "Metabolite"
)

# 7.2 Gene correlation analysis
gene_results <- calculate_correlations_fast(
  microbe_data = otu_final,
  target_data = hubgenes_final,
  target_name = "Gene"
)

end_time <- Sys.time()
cat("Analysis completed, time taken:", round(as.numeric(end_time - start_time), 2), "seconds\n")

# 8. Output result summary
cat("\n=== Analysis Result Summary ===\n")
cat("Metabolite-microbe correlations:\n")
cat("  Significant pairs:", nrow(metabolite_results$significant_pairs), "\n")
cat("  Microbes involved:", length(metabolite_results$significant_microbes), "\n")
cat("  Metabolites involved:", length(metabolite_results$significant_targets), "\n")

cat("Gene-microbe correlations:\n")
cat("  Significant pairs:", nrow(gene_results$significant_pairs), "\n")
cat("  Microbes involved:", length(gene_results$significant_microbes), "\n")
cat("  Genes involved:", length(gene_results$significant_targets), "\n")

# 9. Save results
cat("\nSaving analysis results...\n")

if (!dir.exists("correlation_results")) {
  dir.create("correlation_results")
}

# Save metabolite correlation results
write.csv(metabolite_results$all_results, 
          "correlation_results/metabolite_correlation_all.csv", 
          row.names = FALSE)
write.csv(metabolite_results$significant_pairs, 
          "correlation_results/metabolite_correlation_significant.csv", 
          row.names = FALSE)

# Save gene correlation results
write.csv(gene_results$all_results, 
          "correlation_results/gene_correlation_all.csv", 
          row.names = FALSE)
write.csv(gene_results$significant_pairs, 
          "correlation_results/gene_correlation_significant.csv", 
          row.names = FALSE)

# Save summary statistics
summary_stats <- rbind(metabolite_results$summary, gene_results$summary)
write.csv(summary_stats, 
          "correlation_results/correlation_summary.csv", 
          row.names = FALSE)

# 10. Intelligent selection strategy: filter to ≤100 based on association strength ranking
cat("\n=== Starting intelligent feature selection ===\n")

# 10.1 Define intelligent selection function
smart_feature_selection <- function(significant_pairs, feature_type, max_features = 100) {
  # Calculate association strength score for each feature
  if(feature_type == "microbe") {
    # For microbes: average |rho| with all targets
    feature_scores <- significant_pairs %>%
      group_by(Microbe) %>%
      summarise(
        mean_rho = mean(abs(rho)),
        max_rho = max(abs(rho)),
        n_significant = n()
      ) %>%
      mutate(combined_score = 0.6 * max_rho + 0.3 * mean_rho + 0.1 * scale(n_significant)) %>%
      arrange(desc(combined_score))
    
    selected_features <- feature_scores$Microbe[1:min(max_features, nrow(feature_scores))]
    
  } else if(feature_type == "target") {
    # For targets (metabolites/genes): average |rho| with all microbes
    feature_scores <- significant_pairs %>%
      group_by(Target) %>%
      summarise(
        mean_rho = mean(abs(rho)),
        max_rho = max(abs(rho)),
        n_significant = n()
      ) %>%
      mutate(combined_score = 0.6 * max_rho + 0.3 * mean_rho + 0.1 * scale(n_significant)) %>%
      arrange(desc(combined_score))
    
    selected_features <- feature_scores$Target[1:min(max_features, nrow(feature_scores))]
  }
  
  return(list(
    selected_features = selected_features,
    feature_scores = feature_scores
  ))
}

# 10.2 Select microbes (based on union of metabolite and gene associations)
cat("Selecting microbial features...\n")

# Get microbes significantly associated with both metabolites and genes
microbes_from_metabolites <- unique(metabolite_results$significant_pairs$Microbe)
microbes_from_genes <- unique(gene_results$significant_pairs$Microbe)
all_sig_microbes <- unique(c(microbes_from_metabolites, microbes_from_genes))

cat("  Microbes significantly associated with metabolites:", length(microbes_from_metabolites), "\n")
cat("  Microbes significantly associated with genes:", length(microbes_from_genes), "\n")
cat("  Combined significantly associated microbes:", length(all_sig_microbes), "\n")

# If number of microbes exceeds 100, perform intelligent selection
if(length(all_sig_microbes) > 100) {
  # Combine metabolite and gene correlation results
  combined_microbe_pairs <- rbind(
    metabolite_results$significant_pairs,
    gene_results$significant_pairs
  )
  
  # Select microbes
  microbe_selection <- smart_feature_selection(combined_microbe_pairs, "microbe", 100)
  selected_microbes <- microbe_selection$selected_features
  cat("  Number of microbes after intelligent selection:", length(selected_microbes), "\n")
} else {
  selected_microbes <- all_sig_microbes
  cat("  Number of microbes does not exceed 100, all retained:", length(selected_microbes), "\n")
}

# 10.3 Select genes (only consider genes significantly associated with selected microbes)
cat("Selecting gene features...\n")

# Get genes significantly associated with the filtered microbes
sig_genes_from_filtered_microbes <- gene_results$significant_pairs %>%
  filter(Microbe %in% selected_microbes) %>%
  pull(Target) %>%
  unique()

cat("  Genes associated with selected microbes:", length(sig_genes_from_filtered_microbes), "\n")

if(length(sig_genes_from_filtered_microbes) > 100) {
  # Select genes
  gene_pairs_filtered <- gene_results$significant_pairs %>%
    filter(Microbe %in% selected_microbes)
  
  gene_selection <- smart_feature_selection(gene_pairs_filtered, "target", 100)
  selected_genes <- gene_selection$selected_features
  cat("  Number of genes after intelligent selection:", length(selected_genes), "\n")
} else {
  selected_genes <- sig_genes_from_filtered_microbes
  cat("  Number of genes does not exceed 100, all retained:", length(selected_genes), "\n")
}

# 10.4 Select metabolites (only consider metabolites significantly associated with selected microbes)
cat("Selecting metabolite features...\n")

sig_metabolites_from_filtered_microbes <- metabolite_results$significant_pairs %>%
  filter(Microbe %in% selected_microbes) %>%
  pull(Target) %>%
  unique()

# Only 25 metabolites, usually no need to filter, but keep for completeness
selected_metabolites <- sig_metabolites_from_filtered_microbes
cat("  Number of selected metabolites:", length(selected_metabolites), "\n")

# 11. Save filtered data for PLSR analysis
cat("\nSaving filtered PLSR analysis data...\n")

# Save feature selection scores
write.csv(microbe_selection$feature_scores, 
          "correlation_results/microbe_selection_scores.csv", 
          row.names = FALSE)
write.csv(gene_selection$feature_scores, 
          "correlation_results/gene_selection_scores.csv", 
          row.names = FALSE)

# Save filtered data
if (length(selected_microbes) > 0) {
  microbe_plsr_data <- otu_final[, selected_microbes, drop = FALSE]
  write.csv(microbe_plsr_data, "correlation_results/microbes_for_plsr.csv")
  cat("Microbial data saved: correlation_results/microbes_for_plsr.csv\n")
  cat("Final number of microbes:", length(selected_microbes), "\n")
}

if (length(selected_genes) > 0) {
  gene_plsr_data <- hubgenes_final[, selected_genes, drop = FALSE]
  write.csv(gene_plsr_data, "correlation_results/genes_for_plsr.csv")
  cat("Gene data saved: correlation_results/genes_for_plsr.csv\n")
  cat("Final number of genes:", length(selected_genes), "\n")
}

if (length(selected_metabolites) > 0) {
  metabolite_plsr_data <- metabolites_final[, selected_metabolites, drop = FALSE]
  write.csv(metabolite_plsr_data, "correlation_results/metabolites_for_plsr.csv")
  cat("Metabolite data saved: correlation_results/metabolites_for_plsr.csv\n")
  cat("Final number of metabolites:", length(selected_metabolites), "\n")
}

# 12. Generate optimized report
report <- paste0(
  "Intelligent Selection Spearman Correlation Analysis Report\n",
  "=========================================================\n",
  "Analysis time: ", Sys.time(), "\n",
  "Calculation method: vectorized matrix operations + intelligent feature selection\n",
  "Computation time: ", round(as.numeric(end_time - start_time), 2), " seconds\n",
  "Number of samples: ", length(common_samples), "\n",
  "Number of microbial genera (after filtering): ", ncol(otu_final), "\n\n",
  
  "Selection strategy:\n",
  "  Correlation threshold: |rho| >= 0.6 and FDR p.adj < 0.05\n",
  "  Maximum number of features: microbes ≤ 100, genes ≤ 100\n",
  "  Selection method: comprehensive association strength score (maximum correlation + average correlation + number of significant associations)\n\n",
  
  "Metabolite analysis results:\n",
  "  Significant pairs: ", nrow(metabolite_results$significant_pairs), "\n",
  "  Significant microbial genera: ", length(metabolite_results$significant_microbes), "\n",
  "  Significant metabolites: ", length(metabolite_results$significant_targets), "\n\n",
  
  "Gene analysis results:\n",
  "  Significant pairs: ", nrow(gene_results$significant_pairs), "\n",
  "  Significant microbial genera: ", length(gene_results$significant_microbes), "\n",
  "  Significant genes: ", length(gene_results$significant_targets), "\n\n",
  
  "PLSR analysis preparation (after selection):\n",
  "  Selected microbial genera: ", length(selected_microbes), "\n",
  "  Selected metabolites: ", length(selected_metabolites), "\n",
  "  Selected genes: ", length(selected_genes), "\n\n",
  
  "Optimization notes:\n",
  "  1. Replaced loops with vectorized calculations, greatly improving speed\n",
  "  2. Feature selection based on statistical significance (FDR correction)\n",
  "  3. Intelligent scoring system ensures selection of most biologically meaningful features\n",
  "  4. Feature count strictly controlled within 100 to avoid dimensionality curse\n\n",
  
  "Output files saved in 'correlation_results' folder.\n"
)

cat(report)
writeLines(report, "correlation_results/analysis_report.txt")

cat("\n✅ Intelligent selection correlation analysis completed! Feature numbers optimized, ready for PLSR analysis.\n")