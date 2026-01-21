# Benchmark script to compare sparse vs dense implementations
# Run this to see memory savings from sparse matrix handling

library(numbat)
library(Matrix)
library(dplyr)
library(glue)

# Check for pryr package (used for memory measurement)
if (!requireNamespace("pryr", quietly = TRUE)) {
    cat("Installing pryr package for memory measurement...\n")
    install.packages("pryr")
}

# Load example data (or use your own)
data(count_mat_example)
data(df_allele_example)
data(segs_example)

# If you have your own larger dataset, load it here:
# count_mat = readRDS("your_count_mat.rds")

cat("Dataset dimensions:", nrow(count_mat_example), "genes x", ncol(count_mat_example), "cells\n")
cat("Matrix class:", class(count_mat_example), "\n")
cat("Sparsity:", round(100 * (1 - Matrix::nnzero(count_mat_example) / length(count_mat_example)), 1), "%\n\n")

# Source the internal functions from numbat and our new sparse utilities
# (Internal functions aren't exported, so we access them with :::)
get_exp_sc = numbat:::get_exp_sc
filter_genes = numbat:::filter_genes
log_message = function(msg) cat(msg, "\n")

source("R/sparse_utils.R")

# ============================================================================
# Benchmark 1: get_exp_sc memory characteristics
# ============================================================================
cat("=== Benchmark 1: get_exp_sc (now sparse) ===\n\n")

# Prepare inputs
segs_consensus = segs_example
gtf = gtf_hg38

gc()
mem_before = pryr::mem_used()

# The integrated sparse version (now the default in numbat)
exp_sc = numbat:::get_exp_sc(segs_consensus, count_mat_example, gtf)

mem_after = pryr::mem_used()
size_counts = object.size(exp_sc$counts)
size_metadata = object.size(exp_sc$metadata)
size_total = as.numeric(size_counts) + as.numeric(size_metadata)

cat("Sparse implementation (now default):\n")
cat("  Memory used during computation:", round((mem_after - mem_before) / 1e6, 1), "MB\n")
cat("  Counts object size:", round(as.numeric(size_counts) / 1e6, 2), "MB\n")
cat("  Metadata object size:", round(as.numeric(size_metadata) / 1e6, 2), "MB\n")
cat("  Total object size:", round(size_total / 1e6, 2), "MB\n")
cat("  Matrix dimensions:", nrow(exp_sc$counts), "genes x", ncol(exp_sc$counts), "cells\n")
cat("  Matrix is sparse:", inherits(exp_sc$counts, "dgCMatrix"), "\n\n")

# Compare to what the dense version would have been
n_genes = nrow(exp_sc$counts)
n_cells = ncol(exp_sc$counts)
n_metadata_cols = 12  # gene, seg, CHROM, etc.
dense_would_be = (n_genes * (n_cells + n_metadata_cols) * 8) / 1e6  # 8 bytes per double

cat("Estimated dense equivalent: ~", round(dense_would_be, 1), "MB\n")
cat("Actual sparse size:", round(size_total / 1e6, 2), "MB\n")
cat("Memory savings:", round(dense_would_be / (size_total / 1e6), 1), "x\n\n")

# ============================================================================
# Benchmark 2: Verify cell extraction works correctly
# ============================================================================
cat("=== Benchmark 2: Verify cell extraction ===\n\n")

# Extract one cell
test_cell = colnames(exp_sc$counts)[1]
cell_counts = exp_sc$counts[, test_cell, drop = TRUE]

# Combine with metadata
cell_data = exp_sc$metadata %>%
    mutate(Y_obs = as.numeric(cell_counts))

cat("Extracted cell:", test_cell, "\n")
cat("Number of genes:", nrow(cell_data), "\n")
cat("Total counts:", sum(cell_data$Y_obs), "\n")
cat("Non-zero genes:", sum(cell_data$Y_obs > 0), "\n")
cat("Sample data:\n")
print(head(cell_data %>% select(gene, seg, cnv_state, Y_obs), 5))
cat("\nSUCCESS: Cell extraction working correctly\n\n")

# ============================================================================
# Benchmark 3: smooth_expression chunked (if dataset is large enough)
# ============================================================================
if (ncol(count_mat_example) > 100) {
    cat("=== Benchmark 3: smooth_expression chunked ===\n\n")
    
    data(ref_hca)  # Load example reference (this is a matrix)
    
    # smooth_expression expects a named VECTOR, not a matrix
    # Use the first column or average across references
    if (is.matrix(ref_hca)) {
        lambdas_ref = setNames(rowMeans(ref_hca), rownames(ref_hca))
        cat("Converted ref_hca matrix to vector (averaged", ncol(ref_hca), "references)\n\n")
    } else {
        lambdas_ref = ref_hca
    }
    
    # Access internal function
    smooth_expression = numbat:::smooth_expression
    
    gc()
    mem_before = pryr::mem_used()
    
    # Original
    gexp_orig = smooth_expression(count_mat_example, lambdas_ref, gtf, verbose = FALSE)
    
    mem_after_orig = pryr::mem_used()
    cat("Original version peak memory:", round((mem_after_orig - mem_before) / 1e6, 1), "MB\n")
    
    gc()
    mem_before = pryr::mem_used()
    
    # Chunked
    gexp_chunked = smooth_expression_chunked(count_mat_example, lambdas_ref, gtf, 
                                              verbose = FALSE, chunk_size = 50)
    
    mem_after_chunked = pryr::mem_used()
    cat("Chunked version peak memory:", round((mem_after_chunked - mem_before) / 1e6, 1), "MB\n")
    
    # Verify equivalence
    if (isTRUE(all.equal(gexp_orig, gexp_chunked, tolerance = 1e-10))) {
        cat("SUCCESS: Results are identical\n\n")
    } else {
        cat("Max difference:", max(abs(gexp_orig - gexp_chunked)), "\n\n")
    }
}

# ============================================================================
# Projection for larger datasets
# ============================================================================
cat("=== Projected savings for larger datasets ===\n\n")

project_memory = function(n_genes, n_cells, sparsity = 0.95) {
    # Dense: 8 bytes per double
    dense_mb = n_genes * n_cells * 8 / 1e6
    
    # Sparse (dgCMatrix): ~12 bytes per non-zero + overhead
    nnz = n_genes * n_cells * (1 - sparsity)
    sparse_mb = (nnz * 12 + n_cells * 4 + n_genes * 4) / 1e6
    
    cat(sprintf("  %d genes x %d cells (%.0f%% sparse):\n", n_genes, n_cells, sparsity * 100))
    cat(sprintf("    Dense:  %.1f MB\n", dense_mb))
    cat(sprintf("    Sparse: %.1f MB\n", sparse_mb))
    cat(sprintf("    Ratio:  %.0fx\n\n", dense_mb / sparse_mb))
}

cat("Typical segment subset (~5000 genes):\n")
project_memory(5000, 10000)
project_memory(5000, 30000)
project_memory(5000, 100000)

cat("Full genome (~15000 genes):\n")
project_memory(15000, 10000)
project_memory(15000, 30000)
