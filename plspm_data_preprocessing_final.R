# ==================== Correlation Analysis  ====================


# Step 1: Load required R packages
cat("Loading R packages...\n")
if (!require("plspm")) install.packages("plspm")
if (!require("dplyr")) install.packages("dplyr")
if (!require("vegan")) install.packages("vegan")

library(plspm)
library(dplyr)
library(vegan)

# Set working directory and random seed
setwd("E:/litteralis_microorganism/literralis_three/data_analysis0907/pls_sem/test")
set.seed(123)

# Step 2: Data reading function
read_data_files <- function() {
  cat("Reading data files...\n")
  
  # Read raw data
  otu_bac <- read.csv("otu_bac.csv", row.names = 1, check.names = FALSE)
  env_factor <- read.csv("factor_nomalized.csv", row.names = 1, check.names = FALSE)
  metabolism <- read.csv("metabolism_abundance_normalized2.csv", row.names = 1, check.names = FALSE)
  transcriptome_hub <- read.csv("hubgene_normalized.csv", row.names = 1, check.names = FALSE)
  
  return(list(
    otu_bac = otu_bac,
    env_factor = env_factor,
    metabolism = metabolism,
    transcriptome_hub = transcriptome_hub
  ))
}

# Step 3: Optimized OTU preprocessing function (added normalization)
preprocess_otu_data <- function(otu_table, min_prevalence = 0.2, min_abundance = 0.001) {
  cat("Preprocessing OTU data...\n")
  
  # 1. Remove low-abundance and low-prevalence OTUs (increased filtering threshold)
  prevalence <- apply(otu_table, 2, function(x) sum(x > 0) / length(x))
  otu_filtered <- otu_table[, prevalence >= min_prevalence]
  
  total_abundance <- colSums(otu_filtered)
  otu_filtered <- otu_filtered[, total_abundance >= min_abundance * sum(total_abundance)]
  
  # 2. Relative abundance transformation (sample-wise normalization)
  otu_rel <- as.data.frame(decostand(otu_filtered, method = "total", MARGIN = 1))
  # 3. Log transformation (reduce influence of extreme values, use 1e-6 to avoid log(1)=0)
  otu_rel <- log10(otu_rel + 1e-6)
  # 4. Z-score normalization (critical: make each variable mean 0, variance 1)
  otu_rel <- as.data.frame(scale(otu_rel))
  
  cat("Number of bacterial OTUs after preprocessing:", ncol(otu_rel), "\n")
  return(otu_rel)
}

# Step 4: Fixed microbial selection function (intersection of environmental factors + hub genes)
select_significant_microbes <- function(otu_data, env_data, gene_data, p_threshold = 0.05) {
  cat("Selecting microbes based on significance with environmental factors and hub genes...\n")
  
  # Calculate correlations and p-values between microbes and environmental factors
  env_cor_matrix <- cor(otu_data, env_data, method = "spearman")
  env_p_matrix <- matrix(NA, nrow = nrow(env_cor_matrix), ncol = ncol(env_cor_matrix))
  for (i in 1:nrow(env_cor_matrix)) {
    for (j in 1:ncol(env_cor_matrix)) {
      env_p_matrix[i, j] <- cor.test(otu_data[, i], env_data[, j], method = "spearman")$p.value
    }
  }
  
  # Calculate correlations and p-values between microbes and hub genes
  gene_cor_matrix <- cor(otu_data, gene_data, method = "spearman")
  gene_p_matrix <- matrix(NA, nrow = nrow(gene_cor_matrix), ncol = ncol(gene_cor_matrix))
  for (i in 1:nrow(gene_cor_matrix)) {
    for (j in 1:ncol(gene_cor_matrix)) {
      gene_p_matrix[i, j] <- cor.test(otu_data[, i], gene_data[, j], method = "spearman")$p.value
    }
  }
  
  # Select microbes significantly correlated with BOTH environmental factors AND hub genes (strict constraint to reduce noise)
  env_significant <- apply(env_p_matrix, 1, function(x) any(x < p_threshold))
  gene_significant <- apply(gene_p_matrix, 1, function(x) any(x < p_threshold))
  selected_otus <- otu_data[, env_significant & gene_significant, drop = FALSE]
  
  cat("Selection results:\n")
  cat("- Microbes significantly correlated with environmental factors:", sum(env_significant), "\n")
  cat("- Microbes significantly correlated with hub genes:", sum(gene_significant), "\n")
  cat("- Final number of selected microbes:", ncol(selected_otus), "\n")
  
  # Output significance details
  sig_indices <- which(env_significant & gene_significant)
  if (length(sig_indices) > 0) {
    cat("Significance association details (first 5):\n")
    for (i in 1:min(5, length(sig_indices))) {
      otu_name <- names(sig_indices)[i]
      sig_env <- sum(env_p_matrix[i, ] < p_threshold)
      sig_gene <- sum(gene_p_matrix[i, ] < p_threshold)
      cat("  ", otu_name, ":", sig_env, "environmental factors +", sig_gene, "hub genes significantly correlated\n")
    }
  }
  
  return(selected_otus)
}

# Step 5: Optimized refinement selection function (based on correlation rather than variance)
refine_selection <- function(selection_result, env_data, gene_data, min_desired = 8, max_desired = 10) {
  cat("Refining microbial selection based on correlation...\n")
  
  if (ncol(selection_result) <= max_desired) {
    return(selection_result)
  }
  
  # Calculate mean absolute correlation of microbes with environmental factors + hub genes (measure of association strength)
  target_combined <- cbind(env_data, gene_data)
  cor_scores <- apply(selection_result, 2, function(x) {
    cor_vals <- cor(x, target_combined, method = "spearman", use = "pairwise.complete.obs")
    mean(abs(cor_vals), na.rm = TRUE)
  })
  
  # Select variables with highest correlation
  top_cor <- order(cor_scores, decreasing = TRUE)[1:max_desired]
  selected_data <- selection_result[, top_cor, drop = FALSE]
  
  cat("Number of microbes after refinement:", ncol(selected_data), "\n")
  return(selected_data)
}

# Step 6: Main preprocessing function
main_preprocessing <- function() {
  cat("=== Bacterial PLS-SEM data preprocessing started (fixed version) ===\n")
  
  # Read data
  data_list <- read_data_files()
  
  # Preprocess OTU data
  otu_processed <- preprocess_otu_data(data_list$otu_bac)
  
  # Find common samples
  common_samples <- Reduce(intersect, list(
    rownames(otu_processed), 
    rownames(data_list$env_factor), 
    rownames(data_list$metabolism), 
    rownames(data_list$transcriptome_hub)
  ))
  
  cat("Number of common samples:", length(common_samples), "\n")
  if (length(common_samples) < 30) {
    warning("Sample size is too small (<30), which may affect model stability! Consider increasing samples or reducing number of variables")
  }
  
  # Subset data by common samples
  otu_bac_common <- otu_processed[common_samples, ]
  env_factor_common <- data_list$env_factor[common_samples, ]
  metabolism_common <- data_list$metabolism[common_samples, ]
  transcriptome_common <- data_list$transcriptome_hub[common_samples, ]
  
  # Significance selection (intersection of environment + genes)
  significant_microbes <- select_significant_microbes(
    otu_bac_common,
    env_data = env_factor_common,
    gene_data = transcriptome_common
  )
  
  # Refinement selection (based on correlation)
  final_microbes <- refine_selection(
    significant_microbes,
    env_data = env_factor_common,
    gene_data = transcriptome_common
  )
  
  # Check variable count to avoid overfitting
  total_vars <- ncol(env_factor_common) + ncol(final_microbes) + ncol(transcriptome_common) + ncol(metabolism_common)
  cat("Total number of variables:", total_vars, "\n")
  if (total_vars > length(common_samples) * 0.1) {  # variables ≤ 10% of samples
    warning("Too many variables (recommended: sample size ≥ 10 × number of variables), may lead to overfitting!")
  }
  
  # Prepare final dataset
  final_data <- list(
    env_factor = env_factor_common,
    microbes = final_microbes,
    transcriptome = transcriptome_common,
    metabolism = metabolism_common,
    common_samples = common_samples
  )
  
  # Save preprocessing results
  save(final_data, file = "preprocessed_data_fixed.RData")
  
  cat("=== Data preprocessing completed (fixed version) ===\n")
  cat("Saved file: preprocessed_data_fixed.RData\n")
  cat("Data dimensions:\n")
  cat("- Environmental factors:", paste(dim(env_factor_common), collapse = " x "), "\n")
  cat("- Microbes:", paste(dim(final_microbes), collapse = " x "), "\n")
  cat("- Transcriptome:", paste(dim(transcriptome_common), collapse = " x "), "\n")
  cat("- Metabolites:", paste(dim(metabolism_common), collapse = " x "), "\n")
  
  return(final_data)
}

# Execute preprocessing (delete old file before running)
if (!file.exists("preprocessed_data_fixed.RData")) {
  preprocessed_data <- main_preprocessing()
} else {
  cat("Preprocessed data file already exists, skipping preprocessing step.\n")
  cat("To re-run preprocessing, delete preprocessed_data_fixed.RData and run again.\n")
}