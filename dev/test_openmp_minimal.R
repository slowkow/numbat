# Minimal OpenMP test - goes straight to multi-threaded
# Run with: Rscript dev/test_openmp_minimal.R

devtools::load_all()
library(Matrix)

cat("=== Minimal OpenMP Test ===\n\n")

# Very small for quick iteration
n_cells <- 1000
n_genes <- 5000
n_refs <- 4
n_groups <- 50

cat(sprintf("Testing: %d cells, %d genes\n", n_cells, n_genes))
cat("Max threads:", get_max_threads(), "\n\n")

# Generate data
set.seed(42)
nnz <- as.integer(n_genes * n_cells * 0.10)
counts <- sparseMatrix(
    i = sample(1:n_genes, nnz, replace = TRUE),
    j = sample(1:n_cells, nnz, replace = TRUE),
    x = rpois(nnz, lambda = 5),
    dims = c(n_genes, n_cells)
)

lambda_refs <- matrix(runif(n_genes * n_refs, 0.0001, 0.05), 
                      nrow = n_genes, ncol = n_refs)

cell_ref_idx <- as.integer((seq_len(n_cells) - 1) %% n_refs)

# Index structures
valid_idx_data <- rep(0:(n_genes - 1), n_refs)
valid_idx_offsets <- as.integer((0:(n_refs - 1)) * n_genes)
valid_idx_lengths <- rep(as.integer(n_genes), n_refs)

n_diploid <- as.integer(n_genes * 0.6)
diploid_mask_data <- rep(c(rep(1L, n_diploid), rep(0L, n_genes - n_diploid)), n_refs)

# Groups
group_gene_idx_list <- lapply(1:n_groups, function(g) {
    r <- (g - 1) %% n_refs
    start <- n_diploid + ((g - 1) %% 10) * 40
    start:(min(start + 39, n_genes - 1))
})
group_gene_idx_data <- unlist(group_gene_idx_list)
group_lengths <- sapply(group_gene_idx_list, length)
group_offsets <- c(0L, cumsum(group_lengths[-length(group_lengths)]))
group_ref_idx <- as.integer((1:n_groups - 1) %% n_refs)

cat("Data ready. Testing threads:\n\n")

# Test function - minimal output
test_threads <- function(n_threads) {
    cat(sprintf("%2d threads: ", n_threads))
    flush.console()
    
    gc(verbose = FALSE)
    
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
        cat(sprintf("OK (%.1fs)\n", elapsed))
        return(TRUE)
        
    }, error = function(e) {
        cat(sprintf("FAIL: %s\n", e$message))
        return(FALSE)
    })
}

# Go straight to multi-threaded tests
for (n_threads in c(2, 4, 8, 12, 16, 20)) {
    success <- test_threads(n_threads)
    if (!success) break
}

cat("\nDone!\n")
