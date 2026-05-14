# ==================== WGCNA ====================


# Load packages
rm(list=ls())
library(WGCNA)
library(tidyverse)
library(pheatmap)
library(readxl)
library(igraph)
setwd("E:/litteralis_microoranism/litreralis_micro_three/data_analysis260112/wgcna/40c")
# Multi-threading acceleration
allowWGCNAThreads(nThreads = 4)
options(scipen = 999)
enableWGCNAThreads()

###########################################################################
# 1. Data import and format standardization
###########################################################################
# 1.1 Read data
transcriptome <- read.csv("transcriptome_fpkm_normalized.csv", row.names = 1, check.names = FALSE)
metabolome <- read.csv("metabolism_abundance_normalized_40c.csv", row.names = 1, check.names = FALSE)
# Unify sample order
sample_order <- colnames(transcriptome)
metabolome <- metabolome[, sample_order, drop = FALSE]

# Verify sample order
if(!all(colnames(transcriptome) == colnames(metabolome))) {
  stop("Sample order inconsistent!")
}

# Convert to numeric matrices
transcriptome <- as.matrix(transcriptome)
metabolome <- as.matrix(metabolome)

# Handle NA values
transcriptome[is.na(transcriptome)] <- rowMeans(transcriptome, na.rm = TRUE)
metabolome[is.na(metabolome)] <- rowMeans(metabolome, na.rm = TRUE)

###########################################################################
# 2. Data preprocessing and quality control
###########################################################################
# 2.1 Transcriptome data filtering
trans_mean <- rowMeans(transcriptome)
trans_cv <- apply(transcriptome, 1, function(x) sd(x)/mean(x))
trans_filtered <- transcriptome[trans_mean > 0.5 & trans_cv > 0.2, ]
dim(trans_filtered)
# 2.2 Metabolome data filtering
#meta_mean <- rowMeans(metabolome)
#meta_cv <- apply(metabolome, 1, function(x) sd(x)/mean(x))
#meta_filtered <- metabolome[meta_mean > 0 & meta_cv > 0.1, ]
meta_filtered <- metabolome
dim(meta_filtered)
cat("Number of genes after filtering:", nrow(trans_filtered), "\n")
cat("Number of metabolites after filtering:", nrow(meta_filtered), "\n")

# 2.3 Data quality check
gsg <- goodSamplesGenes(t(trans_filtered), verbose = 3)
if (!gsg$allOK) {
  if (sum(!gsg$goodGenes) > 0)
    printFlush(paste("Removing problematic genes:", paste(names(!gsg$goodGenes), collapse = ", ")))
  if (sum(!gsg$goodSamples) > 0)
    printFlush(paste("Removing problematic samples:", paste(names(!gsg$goodSamples), collapse = ", ")))
  # Re-filter
  trans_filtered <- trans_filtered[gsg$goodGenes, gsg$goodSamples]
}

###########################################################################
# 3. Transcriptome WGCNA analysis
###########################################################################
# 3.1 Prepare data (WGCNA expects samples as rows, genes as columns)
trans_data <- t(trans_filtered)

###########################################################################
# 3.2 Soft threshold selection (modified version)
###########################################################################

powers <- c(1:20)
sft <- pickSoftThreshold(trans_data, powerVector = powers, verbose = 5)

# Visualize soft threshold selection
pdf("Soft_threshold_selection_power8.pdf", width = 10, height = 5)
par(mfrow = c(1,2))
cex1 <- 0.9

# Scale-free topology fit plot
plot(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     xlab = "Soft Threshold (power)", ylab = "Scale Free Topology Model Fit, R²",
     type = "n", main = paste("Scale independence"))
text(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     labels = powers, cex = cex1, col = "red")
abline(h = 0.85, col = "red")
# Mark selected power 8
points(8, -sign(sft$fitIndices[which(sft$fitIndices[,1] == 8), 3]) * 
         sft$fitIndices[which(sft$fitIndices[,1] == 8), 2], 
       pch = 19, col = "blue", cex = 1.5)

# Mean connectivity plot
plot(sft$fitIndices[,1], sft$fitIndices[,5],
     xlab = "Soft Threshold (power)", ylab = "Mean Connectivity",
     type = "n", main = paste("Mean connectivity"))
text(sft$fitIndices[,1], sft$fitIndices[,5], labels = powers, cex = cex1, col = "red")
# Mark selected power 8
points(8, sft$fitIndices[which(sft$fitIndices[,1] == 8), 5], 
       pch = 19, col = "blue", cex = 1.5)

dev.off()

# Manually specify soft threshold as 8
optimal_power <- 8
cat("Using manually specified soft threshold:", optimal_power, "\n")
cat("At power 8, scale-free topology fit R² =", 
    -sign(sft$fitIndices[which(sft$fitIndices[,1] == 8), 3]) * 
      sft$fitIndices[which(sft$fitIndices[,1] == 8), 2], "\n")
cat("At power 8, mean connectivity =", 
    sft$fitIndices[which(sft$fitIndices[,1] == 8), 5], "\n")

# 3.3 Build co-expression network [4](@ref)
# In your original code's blockwiseModules function, focus on adjusting the following parameters:
net <- blockwiseModules(
  trans_data,
  power = optimal_power,  # Soft threshold you set
  maxBlockSize = 10000,
  TOMType = "unsigned",
  minModuleSize = 40,        # Increase: filter out small modules
  #deepSplit = 1,             # Decrease: reduce splitting granularity
  reassignThreshold = 0,
  mergeCutHeight = 0.30,      # Increase: merge similar modules (key parameter)
  numericLabels = TRUE,
  pamRespectsDendro = FALSE,
  saveTOMs = TRUE,
  saveTOMFileBase = "transcriptome_TOM",
  verbose = 3
)
# 3.4 Convert to color labels
moduleColors <- labels2colors(net$colors)
cat("Module distribution:\n")
print(table(moduleColors))

# 3.5 Visualize module clustering tree [5](@ref)
pdf("Transcriptome_module_dendrogram.pdf", width = 15, height = 10)
plotDendroAndColors(
  net$dendrograms[[1]],
  moduleColors[net$blockGenes[[1]]],
  "Module Colors",
  dendroLabels = FALSE,
  hang = 0.03,
  addGuide = TRUE,
  guideHang = 0.05,
  main = "Transcriptome gene dendrogram and module colors"
)
dev.off()

###########################################################################
# 4. Calculate module eigengenes and their correlation with metabolites
###########################################################################
# 4.1 Calculate module eigengenes (MEs)
MEs0 <- moduleEigengenes(trans_data, moduleColors)$eigengenes
MEs <- orderMEs(MEs0)

# 4.2 Prepare metabolome data (transpose to samples × metabolites)
meta_data <- t(meta_filtered)

# 4.3 Calculate correlations between module MEs and metabolites [1](@ref)
moduleTraitCor <- cor(MEs, meta_data, use = "pairwise.complete.obs")
moduleTraitPvalue <- corPvalueStudent(moduleTraitCor, nrow(meta_data))

# 4.4 Multiple testing correction
moduleTraitFDR <- p.adjust(moduleTraitPvalue, method = "fdr")
dim(moduleTraitFDR) <- dim(moduleTraitPvalue)

###########################################################################
# 5. Core visualization: Heatmap with module colors (using method 2: labeledHeatmap)
###########################################################################
# 5.1 Prepare text matrix (display correlation coefficients and p-values, ensuring all modules show complete information)
# Fix 1: Show complete correlation coefficients and p-values for all cells (not just significance markers)
textMatrix <- paste(
  signif(moduleTraitCor, 2),       # Correlation coefficient rounded to 2 significant digits
  "\n(",                            # newline and parenthesis
  signif(moduleTraitPvalue, 2),     # Display actual p-value (not just stars)
  ifelse(moduleTraitPvalue < 0.05, "*", ""),  # Significance star marker
  ")", sep = ""
)
dim(textMatrix) <- dim(moduleTraitCor)

# Fix 2: Check for missing values, ensure all cells have text
textMatrix[is.na(textMatrix)] <- "NA\n(NA)"

cat("Text matrix dimensions:", dim(textMatrix), "\n")
cat("Example of first few cell contents:\n")
print(textMatrix[1:3, 1:3])

# 5.2 Draw heatmap with module colors using labeledHeatmap (safe version)
pdf("Module_Metabolite_Relationships.pdf", width = 20, height = 16)

# Adjust margins to accommodate longer text labels
par(mar = c(10, 14, 6, 6))

# Safe plotting function
tryCatch({
  labeledHeatmap(
    Matrix = moduleTraitCor,
    xLabels = colnames(moduleTraitCor),  # Use corrected column names
    yLabels = colnames(MEs),
    ySymbols = colnames(MEs),
    colorLabels = FALSE,
    yColorLabels = TRUE,
    colors = blueWhiteRed(50),
    textMatrix = textMatrix,
    setStdMargins = FALSE,
    cex.text = 0.7,
    zlim = c(-1, 1),
    xLabelsAngle = 30,
    main = "Module-Metabolite Relationships (Transcriptome Modules vs Metabolites)\nFormat: Correlation\\n(Pvalue)"
  )
}, error = function(e) {
  cat("Heatmap plotting error:", e$message, "\n")
  cat("Attempting alternative plotting scheme...\n")
  
  # Alternative: use base heatmap function
  heatmap(moduleTraitCor, 
          col = blueWhiteRed(50),
          main = "Module-Metabolite Relationships (Alternative Plot)",
          xlab = "Metabolites", 
          ylab = "Modules",
          scale = "none")
})

dev.off()


###########################################################################
# 5.3 Enhanced heatmap: display module gene counts (fixed version)
###########################################################################

# First perform detailed dimension check
cat("=== Heatmap data dimension diagnosis ===\n")
cat("moduleTraitCor dimensions:", dim(moduleTraitCor), "\n")
cat("colnames(moduleTraitCor) length:", length(colnames(moduleTraitCor)), "\n")
cat("colnames(MEs) length:", length(colnames(MEs)), "\n")

# Check for null or invalid column names
if (is.null(colnames(moduleTraitCor))) {
  cat("Warning: column names of moduleTraitCor are NULL\n")
  # Reset column names
  colnames(moduleTraitCor) <- colnames(meta_data)
} else if (any(is.na(colnames(moduleTraitCor))) | any(colnames(moduleTraitCor) == "")) {
  cat("Warning: empty column names found, fixing...\n")
  # Fix empty column names
  empty_cols <- which(is.na(colnames(moduleTraitCor)) | colnames(moduleTraitCor) == "")
  colnames(moduleTraitCor)[empty_cols] <- paste("Metabolite", empty_cols, sep = "_")
}

# Critical fix: ensure dimension match
if (length(colnames(moduleTraitCor)) != ncol(moduleTraitCor)) {
  cat("Error: column name length does not match matrix column count! Auto-correcting...\n")
  cat("Matrix columns:", ncol(moduleTraitCor), "\n")
  cat("Column name length:", length(colnames(moduleTraitCor)), "\n")
  
  # Method 1: reset column names to sequential metabolite names
  if (ncol(moduleTraitCor) > 0) {
    colnames(moduleTraitCor) <- paste("Metabolite", 1:ncol(moduleTraitCor), sep = "_")
    cat("Column names have been reset\n")
  }
}

# Verify dimensions again
cat("After correction check:\n")
cat("moduleTraitCor columns:", ncol(moduleTraitCor), "\n")
cat("colnames(moduleTraitCor) length:", length(colnames(moduleTraitCor)), "\n")

# Calculate gene count per module
module_gene_counts <- table(moduleColors)
# Ensure module order matches
module_names <- gsub("ME", "", colnames(MEs))
module_counts <- as.numeric(module_gene_counts[module_names])

# Build Y-axis labels including gene counts
ylabels <- paste0(colnames(MEs), " (", module_counts, " genes)")

# Safely draw heatmap
tryCatch({
  pdf("Enhanced_Module_Metabolite_Heatmap.pdf", width = 20, height = 16)
  
  par(mar = c(11, 14, 6, 6))
  
  # Final dimension verification
  if (length(colnames(moduleTraitCor)) == ncol(moduleTraitCor)) {
    cat("Dimension verification passed, starting heatmap drawing...\n")
    
    labeledHeatmap(
      Matrix = moduleTraitCor,
      xLabels = colnames(moduleTraitCor),
      yLabels = colnames(MEs),
      ySymbols = ylabels,
      yColorLabels = TRUE,
      colors = blueWhiteRed(50),
      textMatrix = textMatrix,
      setStdMargins = FALSE,
      cex.text = 0.7,
      zlim = c(-1, 1),
      xLabelsAngle = 30,
      main = "Module-Metabolite Relationships with Gene Counts"
    )
    
    cat("Heatmap drawn successfully!\n")
  } else {
    cat("Error: dimensions still mismatched, using fallback simple heatmap\n")
    # Fallback: use base heatmap function
    heatmap(moduleTraitCor, 
            col = blueWhiteRed(50),
            main = "Module-Metabolite Relationships (Alternative Plot)",
            xlab = "Metabolites", 
            ylab = "Modules",
            scale = "none")
  }
  
  dev.off()
}, error = function(e) {
  cat("Heatmap plotting error:", e$message, "\n")
  dev.off()  # Ensure graphics device is closed
})


############################################################################
# 5.4 Grouped heatmap: output by metabolite group (complete fixed version)
###########################################################################


# Read group information
metabolome_group <- read.csv("metabolome_group.csv", row.names = 1, check.names = FALSE)
group_info <- metabolome_group[colnames(moduleTraitCor), "group", drop = FALSE]
groups <- unique(group_info$group)

cat("Found", length(groups), "metabolite groups:", paste(groups, collapse = ", "), "\n")

# Calculate module gene counts
module_gene_counts <- table(moduleColors)
module_counts <- as.numeric(module_gene_counts[gsub("ME", "", colnames(MEs))])

# Create heatmap for each group
for (group in groups) {
  group_metabolites <- rownames(group_info)[group_info$group == group]
  group_metabolites <- group_metabolites[group_metabolites %in% colnames(moduleTraitCor)]
  
  if (length(group_metabolites) > 0) {
    cat("Generating optimized heatmap for group", group, "...\n")
    
    # Extract data
    group_cor <- moduleTraitCor[, group_metabolites, drop = FALSE]
    group_pvalue <- moduleTraitPvalue[, group_metabolites, drop = FALSE]
    
    # Create display matrix - following requested format
    textMatrix <- matrix("", nrow(group_cor), ncol(group_cor))
    
    for (i in 1:nrow(group_cor)) {
      for (j in 1:ncol(group_cor)) {
        cor_val <- group_cor[i, j]
        p_val <- group_pvalue[i, j]
        
        # Format display
        if (is.na(cor_val) || is.na(p_val)) {
          textMatrix[i, j] <- "NA"
        } else {
          # First line: r value with 2 decimal places
          r_text <- sprintf("%.2f", cor_val)
          
          # Second line: p-value in parentheses, 6 decimal places, significance marker
          if (p_val < 0.000001) {
            # Use scientific notation for very small p-values
            p_format <- sprintf("%.1e", p_val)
          } else {
            # Keep 6 decimal places
            p_format <- sprintf("%.6f", p_val)
          }
          
          # Add significance marker (one star if p < 0.05)
          sig_mark <- ifelse(p_val < 0.05, "*", "")
          
          # Combine into requested format
          textMatrix[i, j] <- sprintf("%s\n(%s)%s", r_text, p_format, sig_mark)
        }
      }
    }
    dim(textMatrix) <- dim(group_cor)
    
    # Create row labels
    module_names <- rownames(group_cor)
    gene_nums <- module_counts[match(gsub("ME", "", module_names), names(module_gene_counts))]
    row_labels <- paste0(module_names, " (", gene_nums, " genes)")
    
    # Optimized size calculation - adjust based on number of cells
    n_modules <- nrow(group_cor)
    n_metabolites <- ncol(group_cor)
    
    # Calculate ideal cell size
    cell_width_inch <- 0.36  # Width per cell (inches)
    cell_height_inch <- 0.2  # Height per cell (inches)
    
    # Calculate space needed for labels
    max_row_label <- max(nchar(row_labels))
    max_col_label <- max(nchar(colnames(group_cor)))
    
    # Calculate figure dimensions (more compact)
    total_width <- max(8, n_metabolites * cell_width_inch + 
                         max_row_label * 0.15 + 2)  # Add label space
    total_height <- max(6, n_modules * cell_height_inch + 
                          max_col_label * 0.1 + 2)
    
    # Limit maximum dimensions
    total_width <- min(20, total_width)
    total_height <- min(16, total_height)
    
    cat(sprintf("Optimized dimensions: width=%.1f inches, height=%.1f inches, modules=%d, metabolites=%d\n", 
                total_width, total_height, n_modules, n_metabolites))
    
    # Draw heatmap
    pdf(paste0("Optimized_Heatmap_Group_", group, ".pdf"), 
        width = total_width, height = total_height)
    
    # Optimize margin settings
    par(mar = c(5, 9, 2, 2), cex = 0.9)
    
    # Optimized heatmap parameters
    labeledHeatmap(
      Matrix = group_cor,
      xLabels = colnames(group_cor),
      yLabels = rownames(group_cor),
      ySymbols = row_labels,
      yColorLabels = TRUE,
      colors = blueWhiteRed(50),
      textMatrix = textMatrix,
      setStdMargins = FALSE,
      cex.text = 0.6,        # Text size
      cex.lab = 0.65,         # Label size
      cex.legend = 0.6,      # Legend size
      zlim = c(-1, 1),
      xLabelsAngle = 30,
      xLabelsAdj = 1,
      xLabelsPosition = "bottom",
      xLabelsOffset = 0.5,   # Adjust label offset
      yLabelsOffset = 0.3,   # Adjust y-axis label offset
      textAdj = c(0.5, 0.5), # Center text
      plotLegend = TRUE,
      keepLegendSpace = TRUE, # Keep legend space
      main = paste("Module-Metabolite Relationships - Group", group)
    )
    
    dev.off()
    cat("Optimized heatmap for group", group, "saved.\n")
  }
}

cat("All heatmaps optimized!\n")


############################################################################
# 5.5 Fallback: generate heatmap using pheatmap package
###########################################################################

# Install and load pheatmap package
if (!require(pheatmap)) {
  install.packages("pheatmap")
  library(pheatmap)
}

# Calculate gene count per module
module_gene_counts <- table(moduleColors)
module_counts <- as.numeric(module_gene_counts[gsub("ME", "", colnames(MEs))])

# Create row annotation (module information and gene counts)
row_annotation <- data.frame(
  Genes = module_counts,
  row.names = colnames(MEs)
)

# If group information exists, create column annotation
if (exists("group_info") && !is.null(group_info)) {
  col_annotation <- data.frame(
    Group = group_info[colnames(moduleTraitCor), "group"],
    row.names = colnames(moduleTraitCor)
  )
} else {
  col_annotation <- NA
}

# Create display matrix (r values and stars)
display_matrix <- matrix("", nrow = nrow(moduleTraitCor), ncol = ncol(moduleTraitCor))
rownames(display_matrix) <- rownames(moduleTraitCor)
colnames(display_matrix) <- colnames(moduleTraitCor)

for (i in 1:nrow(moduleTraitCor)) {
  for (j in 1:ncol(moduleTraitCor)) {
    cor_val <- moduleTraitCor[i, j]
    p_val <- moduleTraitPvalue[i, j]
    
    if (is.na(cor_val) || is.na(p_val)) {
      display_matrix[i, j] <- "NA"
    } else {
      r_text <- sprintf("%.2f", cor_val)
      
      if (p_val < 0.001) {
        display_matrix[i, j] <- sprintf("%s***", r_text)
      } else if (p_val < 0.01) {
        display_matrix[i, j] <- sprintf("%s**", r_text)
      } else if (p_val < 0.05) {
        display_matrix[i, j] <- sprintf("%s*", r_text)
      } else {
        display_matrix[i, j] <- r_text
      }
    }
  }
}

# Calculate figure dimensions
n_modules <- nrow(moduleTraitCor)
n_metabolites <- ncol(moduleTraitCor)

width_inch <- max(10, n_metabolites * 0.3 + 3)
height_inch <- max(8, n_modules * 0.2 + 3)

cat(sprintf("pheatmap dimensions: width=%.1f inches, height=%.1f inches\n", width_inch, height_inch))

# Generate pheatmap
pheatmap(
  moduleTraitCor,
  color = colorRampPalette(c("blue", "white", "red"))(50),
  display_numbers = display_matrix,
  number_format = "%.2f",
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  annotation_row = row_annotation,
  annotation_col = col_annotation,
  fontsize_row = 8,
  fontsize_col = 8,
  fontsize_number = 6,
  angle_col = 45,
  main = "Module-Metabolite Relationships\n* p<0.05, ** p<0.01, *** p<0.001",
  filename = "Module_Metabolite_pheatmap.pdf",
  width = width_inch,
  height = height_inch
)

cat("pheatmap heatmap saved: Module_Metabolite_pheatmap.pdf\n")

###########################################################################
# 6. Significance association filtering
###########################################################################
# 6.1 Filter significant association pairs (|r|>0.6, FDR<0.05)
sig_threshold <- 0.6
fdr_threshold <- 0.05

sig_pairs <- data.frame()
for (i in 1:nrow(moduleTraitCor)) {
  module <- rownames(moduleTraitCor)[i]
  for (j in 1:ncol(moduleTraitCor)) {
    metabolite <- colnames(moduleTraitCor)[j]
    cor_value <- moduleTraitCor[i, j]
    fdr_value <- moduleTraitFDR[i, j]
    
    if (abs(cor_value) > sig_threshold & fdr_value < fdr_threshold) {
      sig_pairs <- rbind(sig_pairs, data.frame(
        Module = module,
        Metabolite = metabolite,
        Correlation = cor_value,
        FDR = fdr_value,
        ModuleColor = gsub("ME", "", module)  # Extract module color
      ))
    }
  }
}

# Sort by absolute correlation
sig_pairs <- sig_pairs[order(-abs(sig_pairs$Correlation)), ]

cat("Found", nrow(sig_pairs), "significant module-metabolite association pairs\n")

###########################################################################
# 7. Detailed analysis of individual modules
###########################################################################
if (nrow(sig_pairs) > 0) {
  # 7.1 Select the most significant module for detailed analysis
  top_module <- sig_pairs$Module[1]
  module_color <- gsub("ME", "", top_module)
  
  cat("Analyzing most significant module:", top_module, "(color:", module_color, ")\n")
  
  # Extract genes in this module
  module_genes <- colnames(trans_data)[moduleColors == module_color]
  module_expr <- trans_data[, module_genes]
  
  # Calculate correlations between module genes and metabolites
  mod_meta_cor <- cor(module_expr, meta_data, use = "pairwise.complete.obs")
  mod_meta_p <- corPvalueStudent(mod_meta_cor, nrow(meta_data))
  mod_meta_fdr <- p.adjust(mod_meta_p, method = "fdr")
  dim(mod_meta_fdr) <- dim(mod_meta_p)
  
  # 7.2 Draw heatmap for the single module
  pdf(paste0("Module_", module_color, "_Detailed_Analysis.pdf"), width = 20, height = 16)
  
  # Prepare text matrix
  mod_textMatrix <- paste(signif(mod_meta_cor, 2), "\n(",
                          ifelse(mod_meta_fdr < 0.05, "*", ""), ")", sep = "")
  dim(mod_textMatrix) <- dim(mod_meta_cor)
  
  # Draw heatmap (show only first 50 genes to avoid crowding)
  show_genes <- min(50, ncol(mod_meta_cor))
  par(mar = c(10, 8, 6, 6))
  
  labeledHeatmap(
    Matrix = mod_meta_cor[1:show_genes, ],
    xLabels = colnames(mod_meta_cor),
    yLabels = colnames(module_expr)[1:show_genes],
    ySymbols = colnames(module_expr)[1:show_genes],
    colorLabels = FALSE,
    colors = blueWhiteRed(50),
    textMatrix = mod_textMatrix[1:show_genes, ],
    setStdMargins = FALSE,
    cex.text = 0.5,
    zlim = c(-1, 1),
    main = paste("Module", module_color, ": Gene-Metabolite Correlations")
  )
  
  dev.off()
}

###########################################################################
# New: Export gene FPKM data by module (one CSV file per module)
###########################################################################
# 1. Get all non-grey module colors (grey module is unassigned, can choose to export or not)
module_colors <- unique(moduleColors)
module_colors <- module_colors[module_colors != "grey"]  # Exclude grey module (remove this line if you want to keep it)

# 2. Loop through each module and export FPKM data for corresponding genes
for (color in module_colors) {
  # Extract gene names for the current module (note: trans_filtered is a gene × sample FPKM matrix, rows=genes, columns=samples)
  module_gene_ids <- rownames(trans_filtered)[moduleColors == color]
  
  # Extract FPKM data for the current module (rows=genes, columns=samples)
  module_fpkm <- trans_filtered[module_gene_ids, , drop = FALSE]
  
  # Build filename (include module color and gene count for easy identification)
  filename <- paste0("Module_", color, "_gene_FPKM_data.csv")
  
  # Export CSV (keep gene IDs as row names, samples as columns)
  write.csv(
    module_fpkm,
    file = filename,
    row.names = TRUE  # Keep gene IDs as first column row names
  )
  
  # Output message
  cat("Exported FPKM data for", color, "module:", filename, "(gene count:", nrow(module_fpkm), ")\n")
}

# Optional: separately export grey module (if you want to keep unclassified genes)
if (sum(moduleColors == "grey") > 0) {
  grey_gene_ids <- rownames(trans_filtered)[moduleColors == "grey"]
  grey_fpkm <- trans_filtered[grey_gene_ids, , drop = FALSE]
  write.csv(
    grey_fpkm,
    file = "Module_grey_unclassified_genes_FPKM.csv",
    row.names = TRUE
  )
  cat("Exported FPKM data for grey module: Module_grey_unclassified_genes_FPKM.csv (gene count:", nrow(grey_fpkm), ")\n")
}

###########################################################################
# 7.5 Hub gene selection based on MM and GS (fixed version)
###########################################################################

# Calculate Module Membership (MM) - correlation with module eigengenes for all genes
cat("Calculating Module Membership (MM) for genes...\n")
datKME <- signedKME(trans_data, MEs)
colnames(datKME) <- gsub("^kME", "MM", colnames(datKME))  # Rename columns

# Prepare to store all hub genes
all_hub_genes <- data.frame()

# Set filtering thresholds
mm_threshold <- 0.8  # |MM| threshold
gs_threshold <- 0.2  # |GS| threshold

cat("Starting hub gene selection (thresholds: |MM| >", mm_threshold, "and |GS| >", gs_threshold, ")...\n")

# Loop through each significant module-metabolite association pair
for (i in 1:nrow(sig_pairs)) {
  module <- sig_pairs$Module[i]
  metabolite <- sig_pairs$Metabolite[i]
  module_color <- gsub("ME", "", module)  # Extract module color name
  
  cat("Processing module", module, "(color:", module_color, ") with metabolite", metabolite, "...\n")
  
  # Extract genes in this module
  module_genes <- which(moduleColors == module_color)
  if (length(module_genes) == 0) {
    cat("  → Warning: no genes found for module", module_color, "\n")
    next
  }
  
  gene_names <- colnames(trans_data)[module_genes]
  
  # Critical fix: use correct column name format "MM" + module color
  mm_column <- paste0("MM", module_color)
  
  # Check if column exists
  if (!mm_column %in% colnames(datKME)) {
    cat("  → Error: column", mm_column, "not found in datKME\n")
    cat("    Available column names:", head(colnames(datKME)), "...\n")
    next
  }
  
  # Extract MM for genes in this module (correlation with its own module eigengene)
  module_MM <- abs(datKME[module_genes, mm_column])
  
  # Calculate GS: correlation between genes and the metabolite
  metabolite_vector <- meta_data[, metabolite, drop = FALSE]
  gene_metabolite_cor <- cor(trans_data[, module_genes], metabolite_vector, use = "pairwise.complete.obs")
  module_GS <- abs(as.numeric(gene_metabolite_cor))
  
  # Handle possible NA values
  module_GS[is.na(module_GS)] <- 0
  module_MM[is.na(module_MM)] <- 0
  
  # Filter hub genes
  hub_flags <- (module_MM > mm_threshold) & (module_GS > gs_threshold)
  hub_indices <- which(hub_flags)
  
  if (length(hub_indices) > 0) {
    hub_df <- data.frame(
      Gene = gene_names[hub_indices],
      Module = module,
      ModuleColor = module_color,
      Metabolite = metabolite,
      MM = module_MM[hub_indices],
      GS = module_GS[hub_indices],
      Module_Metabolite_Correlation = sig_pairs$Correlation[i],
      Module_Metabolite_FDR = sig_pairs$FDR[i]
    )
    
    all_hub_genes <- rbind(all_hub_genes, hub_df)
    cat("  → Found", length(hub_indices), "hub genes\n")
  } else {
    cat("  → No hub genes found (number of genes meeting thresholds is 0)\n")
  }
}

# Save all hub genes
if (nrow(all_hub_genes) > 0) {
  # Sort by correlation
  all_hub_genes <- all_hub_genes[order(-abs(all_hub_genes$Module_Metabolite_Correlation)), ]
  
  write.csv(all_hub_genes, "Hub_Genes_MM_GS_based.csv", row.names = FALSE)
  cat("Hub gene list saved to: Hub_Genes_MM_GS_based.csv\n")
  cat("Total hub genes found:", nrow(all_hub_genes), "\n")
} else {
  cat("Warning: No hub genes found! Consider adjusting thresholds or checking data quality.\n")
}

###########################################################################
# 7.6 Hub gene visualization (fixed version)
###########################################################################

if (nrow(all_hub_genes) > 0) {
  # Create MM vs GS scatter plot for each significant module
  unique_modules <- unique(all_hub_genes$Module)
  
  for (module in unique_modules) {
    module_color <- gsub("ME", "", module)
    module_metabolites <- unique(all_hub_genes$Metabolite[all_hub_genes$Module == module])
    
    for (metabolite in module_metabolites) {
      # Extract gene data for this module-metabolite pair
      module_indices <- which(moduleColors == module_color)
      gene_names <- colnames(trans_data)[module_indices]
      
      # Critical fix: use correct column name format "MM" + module color
      mm_column <- paste0("MM", module_color)
      
      # Calculate MM and GS
      module_MM <- abs(datKME[module_indices, mm_column])
      metabolite_vector <- meta_data[, metabolite, drop = FALSE]
      gene_metabolite_cor <- cor(trans_data[, module_indices], metabolite_vector, use = "pairwise.complete.obs")
      module_GS <- abs(as.numeric(gene_metabolite_cor))
      
      # Create scatter plot
      pdf(paste0("MM_vs_GS_", module_color, "_", metabolite, ".pdf"), width = 8, height = 6)
      
      plot(module_MM, module_GS,
           xlab = "Module Membership (|MM|)", 
           ylab = "Gene Significance (|GS|)",
           main = paste("Module", module_color, "vs", metabolite, "\nMM vs GS"),
           pch = 19, col = "grey", cex = 0.8)
      
      # Mark hub genes
      hub_subset <- all_hub_genes[all_hub_genes$Module == module & all_hub_genes$Metabolite == metabolite, ]
      if (nrow(hub_subset) > 0) {
        hub_points <- match(hub_subset$Gene, gene_names)
        points(module_MM[hub_points], module_GS[hub_points], 
               col = module_color, pch = 19, cex = 1.2)
        
        # Optional: add gene labels (avoid overcrowding)
        if (nrow(hub_subset) <= 20) {  # Only label first 20 hub genes
          text(module_MM[hub_points], module_GS[hub_points], 
               labels = hub_subset$Gene, pos = 3, cex = 0.6)
        }
      }
      
      # Add threshold lines
      abline(v = mm_threshold, col = "red", lty = 2)
      abline(h = gs_threshold, col = "red", lty = 2)
      
      # Add legend
      legend("topleft", 
             legend = c(paste("Hub genes (n =", nrow(hub_subset), ")"), "Other genes"),
             col = c(module_color, "grey"), pch = 19, cex = 0.8)
      
      dev.off()
    }
  }
  cat("Hub gene scatter plots saved as PDF files\n")
}

###########################################################################
# 7.7 Export detailed hub gene information by module
###########################################################################

if (nrow(all_hub_genes) > 0) {
  # Save hub genes grouped by module
  unique_module_colors <- unique(all_hub_genes$ModuleColor)
  
  for (color in unique_module_colors) {
    module_hubs <- all_hub_genes[all_hub_genes$ModuleColor == color, ]
    
    if (nrow(module_hubs) > 0) {
      # Save hub gene list for this module
      filename <- paste0("Hub_Genes_Module_", color, "_detailed.csv")
      write.csv(module_hubs, filename, row.names = FALSE)
      
      # Save simplified hub gene list (gene names only)
      simple_filename <- paste0("Hub_Genes_Module_", color, "_simple.txt")
      unique_genes <- unique(module_hubs$Gene)
      writeLines(unique_genes, simple_filename)
      
      cat("Hub gene details for module", color, "saved:\n")
      cat("  -", filename, "\n")
      cat("  -", simple_filename, "\n")
    }
  }
}

###########################################################################
# 8. Export results
###########################################################################
# 8.1 Export significant association pairs
write.csv(sig_pairs, "Significant_module_metabolite_associations.csv", row.names = FALSE)

# 8.2 Export module gene list
gene_module_df <- data.frame(
  Gene = colnames(trans_data),
  Module = moduleColors
)
write.csv(gene_module_df, "Transcriptome_module_gene_mapping.csv", row.names = FALSE)

# 8.3 Export correlation matrices
write.csv(moduleTraitCor, "Module_metabolite_correlation_matrix.csv")
write.csv(moduleTraitFDR, "Module_metabolite_correlation_FDR.csv")

# 8.4 Export module eigengenes
write.csv(MEs, "Module_eigengenes.csv")

###########################################################################
# 9. Result summary report
###########################################################################
cat("\n=== WGCNA multi-omics analysis completed ===\n")
cat("Number of transcriptome genes:", ncol(trans_data), "\n")
cat("Number of metabolites:", ncol(meta_data), "\n")
cat("Number of modules identified:", length(unique(moduleColors)) - sum(moduleColors == "grey"), "\n")
cat("Proportion of grey module genes:", round(sum(moduleColors == "grey")/length(moduleColors)*100, 1), "%\n")
cat("Significant module-metabolite associations:", nrow(sig_pairs), "\n")

# Add hub gene summary
if (exists("all_hub_genes") && nrow(all_hub_genes) > 0) {
  cat("Total hub genes found:", nrow(all_hub_genes), "\n")
  cat("Number of modules involved:", length(unique(all_hub_genes$Module)), "\n")
  cat("Number of metabolites involved:", length(unique(all_hub_genes$Metabolite)), "\n")
  
  # Display hub gene count per module
  hub_summary <- table(all_hub_genes$Module)
  cat("\nHub gene distribution by module:\n")
  for (i in 1:length(hub_summary)) {
    cat("  ", names(hub_summary)[i], ": ", hub_summary[i], "genes\n")
  }
} else {
  cat("Total hub genes found: 0\n")
}

if (nrow(sig_pairs) > 0) {
  cat("\nTop 5 significant associations:\n")
  print(head(sig_pairs, 5))
}

cat("\nOutput files:\n")
cat("1. Module_Metabolite_Relationships.pdf (main heatmap)\n")
cat("2. Enhanced_Module_Metabolite_Heatmap.pdf (enhanced heatmap)\n")
cat("3. Significant_module_metabolite_associations.csv\n")
cat("4. Transcriptome_module_gene_mapping.csv\n")
cat("5. Module_metabolite_correlation_matrix.csv\n")
cat("6. Module_eigengenes.csv\n")

# Add hub gene related output files
if (exists("all_hub_genes") && nrow(all_hub_genes) > 0) {
  cat("7. Hub_Genes_MM_GS_based.csv (all hub genes list)\n")
  cat("8. Hub_Genes_Module_*_detailed.csv (hub gene details per module)\n")
  cat("9. Hub_Genes_Module_*_simple.txt (hub gene names per module)\n")
  cat("10. MM_vs_GS_*.pdf (hub gene scatter plots)\n")
}

cat("\nVisualization notes:\n")
cat("• Colored bars on the Y-axis of heatmaps represent module colors\n")
cat("• Number format: correlation coefficient (significance), * indicates FDR < 0.05\n")
cat("• Module naming: ME + color name (e.g., MEblue represents the blue module)\n")
cat("• Hub gene selection criteria: |MM| >", mm_threshold, "and |GS| >", gs_threshold, "\n")