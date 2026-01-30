# Test script to reproduce OpenMP segfault with simulated large data
# Run with: Rscript dev/test_openmp_segfault.R

# Load development version of numbat
devtools::load_all()
library(Matrix)

cat("=== OpenMP Segfault Reproduction Test ===\n\n")

# Parameters matching real data
n_cells <- 28043
n_genes <- 18016
n_refs <- 12
n_groups <- 444

cat(sprintf("Simulating: %d cells, %d genes, %d refs, %d groups\n\n", 
            n_cells, n_genes, n_refs, n_groups))

# Check OpenMP status
cat("OpenMP available:", has_openmp(), "\n")
cat("Max threads:", get_max_threads(), "\n\n")

# Generate fake sparse count matrix (similar sparsity to real scRNA-seq)
cat("Generating sparse count matrix...\n")
set.seed(42)
# ~10% non-zero entries is typical for scRNA-seq
nnz <- as.integer(n_genes * n_cells * 0.10)
i <- sample(1:n_genes, nnz, replace = TRUE)
j <- sample(1:n_cells, nnz, replace = TRUE)
x <- rpois(nnz, lambda = 5)
counts <- sparseMatrix(i = i, j = j, x = x, dims = c(n_genes, n_cells))
rownames(counts) <- paste0("gene", 1:n_genes)
colnames(counts) <- paste0("cell", 1:n_cells)
cat(sprintf("  Sparse matrix: %d x %d, %.1f%% non-zero\n", 
            nrow(counts), ncol(counts), 100 * length(x) / (n_genes * n_cells)))

# Generate lambda_refs matrix
cat("Generating lambda_refs matrix...\n")
lambda_refs <- matrix(runif(n_genes * n_refs, 0.0001, 0.05), 
                      nrow = n_genes, ncol = n_refs)
rownames(lambda_refs) <- paste0("gene", 1:n_genes)
colnames(lambda_refs) <- paste0("ref", 1:n_refs)

# Assign cells to refs (roughly equal distribution)
cell_ref_idx <- as.integer((seq_len(n_cells) - 1) %% n_refs)

# Generate valid_idx structures (all genes valid for each ref)
cat("Generating index structures...\n")
valid_idx_data <- rep(0:(n_genes - 1), n_refs)  # All genes valid, 0-indexed
valid_idx_offsets <- as.integer((0:(n_refs - 1)) * n_genes)
valid_idx_lengths <- rep(as.integer(n_genes), n_refs)

# Diploid mask: first 60% of genes are diploid
n_diploid <- as.integer(n_genes * 0.6)
diploid_mask_single <- c(rep(1L, n_diploid), rep(0L, n_genes - n_diploid))
diploid_mask_data <- rep(diploid_mask_single, n_refs)

# Generate groups: ~37 groups per ref, ~40 genes per group
genes_per_group <- 40
groups_per_ref <- ceiling(n_groups / n_refs)
group_gene_idx_list <- list()
group_offsets <- integer(0)
group_lengths <- integer(0)
group_ref_idx <- integer(0)

current_offset <- 0L
for (r in 0:(n_refs - 1)) {
    for (g in 1:groups_per_ref) {
        if (length(group_offsets) >= n_groups) break
        
        # CNV genes start after diploid region
        start_gene <- n_diploid + (g - 1) * genes_per_group
        end_gene <- min(start_gene + genes_per_group - 1, n_genes - 1)
        
        if (start_gene >= n_genes) {
            start_gene <- n_diploid
            end_gene <- min(start_gene + genes_per_group - 1, n_genes - 1)
        }
        
        gene_indices <- start_gene:end_gene  # 0-indexed
        group_gene_idx_list[[length(group_gene_idx_list) + 1]] <- gene_indices
        group_offsets <- c(group_offsets, current_offset)
        group_lengths <- c(group_lengths, length(gene_indices))
        group_ref_idx <- c(group_ref_idx, r)
        current_offset <- current_offset + length(gene_indices)
    }
    if (length(group_offsets) >= n_groups) break
}

group_gene_idx_data <- unlist(group_gene_idx_list)

cat(sprintf("  Created %d groups with %d total gene indices\n", 
            length(group_offsets), length(group_gene_idx_data)))

# Function to test with specific thread count
test_threads <- function(n_threads) {
    cat(sprintf("\n--- Testing with %d threads ---\n", n_threads))
    
    tryCatch({
        start_time <- Sys.time()
        
        result <- compute_exp_posteriors_bulk(
            counts = counts,
            lambda_refs = lambda_refs,
            cell_ref_idx = cell_ref_idx,
            n_genes = n_genes,
            n_cells = n_cells,
            valid_idx_data = as.integer(valid_idx_data),
            valid_idx_offsets = as.integer(valid_idx_offsets),
            valid_idx_lengths = as.integer(valid_idx_lengths),
            diploid_mask_data = as.integer(diploid_mask_data),
            group_gene_idx_data = as.integer(group_gene_idx_data),
            group_offsets = as.integer(group_offsets),
            group_lengths = as.integer(group_lengths),
            group_ref_idx = as.integer(group_ref_idx),
            n_threads = n_threads
        )
        
        elapsed <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))
        cat(sprintf("SUCCESS! %d threads: %.1f seconds, %d results\n", 
                    n_threads, elapsed, nrow(result)))
        return(TRUE)
        
    }, error = function(e) {
        cat(sprintf("ERROR with %d threads: %s\n", n_threads, e$message))
        return(FALSE)
    })
}

# Test with increasing thread counts
thread_counts <- c(1, 2, 4, 8, 12, 16, 20)

cat("\n=== Starting thread count tests ===\n")

for (n_threads in thread_counts) {
    success <- test_threads(n_threads)
    if (!success) {
        cat(sprintf("\nFailed at %d threads!\n", n_threads))
        break
    }
    # Small pause between tests
    Sys.sleep(1)
}

cat("\n=== Test complete ===\n")
