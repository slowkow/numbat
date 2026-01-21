# Benchmark script for parallelDist::parDist()
# 
# Purpose: Understand how parDist() runtime and memory scale with matrix size,
# to estimate performance for real data (e.g., 28043 cells x ~100 segments).
#
# The P matrix in numbat has:
#   - Rows = cells
#   - Columns = segments (typically 50-200)
#   - Values = CNV probabilities (0 to 1)
#
# Distance matrix computation is O(n²) in number of rows (cells).
#
# Time estimates for various cell counts wth 100 segments:
#    10000 cells:    4.3 sec, ~0.4 GB for dist matrix
#    15000 cells:   10.1 sec, ~0.8 GB for dist matrix
#    20000 cells:   18.6 sec, ~1.5 GB for dist matrix
#    25000 cells:   29.9 sec, ~2.3 GB for dist matrix
#    28043 cells:   38.1 sec, ~2.9 GB for dist matrix
#    30000 cells:   44.0 sec, ~3.4 GB for dist matrix
#    50000 cells:    2.2 min, ~9.3 GB for dist matrix
#
# Time estimates for various cell counts with 10000 segments:
#    10000 cells:     1.0 hr, ~0.4 GB for dist matrix
#    15000 cells:     3.2 hr, ~0.8 GB for dist matrix
#    20000 cells:     7.1 hr, ~1.5 GB for dist matrix
#    25000 cells:    13.3 hr, ~2.3 GB for dist matrix
#    28043 cells:    18.3 hr, ~2.9 GB for dist matrix
#    30000 cells:    22.1 hr, ~3.4 GB for dist matrix
#    50000 cells:    92.5 hr, ~9.3 GB for dist matrix

library(parallelDist)

# -----------------------------------------------------------------------------
# Configuration
# -----------------------------------------------------------------------------

# Number of columns (segments) - typically 50-200 in real data
n_cols <- 10000

# Number of rows (cells) to test - scaling up toward real data size
# For 28043 cells, the distance matrix has ~393 million entries
n_rows_to_test <- c(500, 1000, 2000)#, 5000, 10000, 15000, 20000, 25000, 28043)

# Number of threads
ncores <- 4

# -----------------------------------------------------------------------------
# Helper functions
# -----------------------------------------------------------------------------

get_mem_mb <- function() {
    # Get current R memory usage in MB
    gc(verbose = FALSE)
    mem <- gc(verbose = FALSE)
    sum(mem[, 2])  # MB used
}

format_time <- function(secs) {
    if (secs < 60) {
        sprintf("%.1f sec", secs)
    } else if (secs < 3600) {
        sprintf("%.1f min", secs / 60)
    } else {
        sprintf("%.1f hr", secs / 3600)
    }
}

format_mem <- function(mb) {
    if (mb < 1024) {
        sprintf("%.0f MB", mb)
    } else {
        sprintf("%.1f GB", mb / 1024)
    }
}

# -----------------------------------------------------------------------------
# Theoretical estimates
# -----------------------------------------------------------------------------

cat("=" |> rep(70) |> paste(collapse = ""), "\n")
cat("THEORETICAL ESTIMATES\n")
cat("=" |> rep(70) |> paste(collapse = ""), "\n\n")

cat("Distance matrix size for n cells:\n")
cat("  - Number of entries: n * (n-1) / 2\n")
cat("  - Memory (8 bytes/double): n * (n-1) / 2 * 8 bytes\n\n")

for (n in c(1000, 5000, 10000, 20000, 28043)) {
    n_entries <- n * (n - 1) / 2
    mem_gb <- n_entries * 8 / 1024^3
    cat(sprintf("  n = %5d: %12s entries, %s memory\n", 
                n, format(n_entries, big.mark = ","), format_mem(mem_gb * 1024)))
}

cat("\n")

# -----------------------------------------------------------------------------
# Run benchmarks
# -----------------------------------------------------------------------------

cat("=" |> rep(70) |> paste(collapse = ""), "\n")
cat(sprintf("BENCHMARK: parDist() with %d columns, %d threads\n", n_cols, ncores))
cat("=" |> rep(70) |> paste(collapse = ""), "\n\n")

results <- data.frame(
    n_rows = integer(),
    n_cols = integer(),
    time_sec = numeric(),
    mem_before_mb = numeric(),
    mem_after_mb = numeric(),
    mem_delta_mb = numeric()
)

cat(sprintf("%-10s  %-12s  %-15s  %-15s\n", 
            "Cells", "Time", "Mem (dist mat)", "Mem (actual)"))
cat("-" |> rep(60) |> paste(collapse = ""), "\n")

for (n_rows in n_rows_to_test) {
    # Skip if we're running low on memory (estimate needed)
    expected_mem_gb <- n_rows * (n_rows - 1) / 2 * 8 / 1024^3
    if (expected_mem_gb > 30) {
        cat(sprintf("%-10d  SKIPPED (would need ~%.1f GB)\n", n_rows, expected_mem_gb))
        next
    }
    
    # Create random probability matrix (similar to P in numbat)
    set.seed(42)
    P <- matrix(runif(n_rows * n_cols), nrow = n_rows, ncol = n_cols)
    rownames(P) <- paste0("cell_", seq_len(n_rows))
    colnames(P) <- paste0("seg_", seq_len(n_cols))
    
    # Add outgroup row (like numbat does)
    P <- rbind(P, 'outgroup' = 0)
    
    # Measure memory before
    gc(verbose = FALSE)
    mem_before <- get_mem_mb()
    
    # Time the distance computation
    start_time <- Sys.time()
    dist_mat <- parallelDist::parDist(P, threads = ncores)
    end_time <- Sys.time()
    
    elapsed <- as.numeric(difftime(end_time, start_time, units = "secs"))
    
    # Measure memory after
    mem_after <- get_mem_mb()
    mem_delta <- mem_after - mem_before
    
    # Theoretical memory for distance matrix
    n_with_outgroup <- n_rows + 1
    theoretical_mem_mb <- n_with_outgroup * (n_with_outgroup - 1) / 2 * 8 / 1024^2
    
    # Store results
    results <- rbind(results, data.frame(
        n_rows = n_rows,
        n_cols = n_cols,
        time_sec = elapsed,
        mem_before_mb = mem_before,
        mem_after_mb = mem_after,
        mem_delta_mb = mem_delta
    ))
    
    cat(sprintf("%-10d  %-12s  %-15s  %-15s\n", 
                n_rows, format_time(elapsed), 
                format_mem(theoretical_mem_mb), format_mem(mem_delta)))
    
    # Clean up to free memory for next iteration
    rm(dist_mat, P)
    gc(verbose = FALSE)
}

cat("\n")

# -----------------------------------------------------------------------------
# Fit scaling model and extrapolate
# -----------------------------------------------------------------------------

if (nrow(results) >= 3) {
    cat("=" |> rep(70) |> paste(collapse = ""), "\n")
    cat("SCALING ANALYSIS\n")
    cat("=" |> rep(70) |> paste(collapse = ""), "\n\n")
    
    # Fit quadratic model: time ~ n^2
    # log(time) ~ 2 * log(n) + const
    fit <- lm(log(time_sec) ~ log(n_rows), data = results)
    exponent <- coef(fit)[2]
    
    cat(sprintf("Empirical scaling exponent: %.2f (expected: 2.0 for O(n²))\n", exponent))
    cat(sprintf("R² of fit: %.3f\n\n", summary(fit)$r.squared))
    
    # Extrapolate to target size
    target_n <- 28043
    
    if (!(target_n %in% results$n_rows)) {
        predicted_log_time <- predict(fit, newdata = data.frame(n_rows = target_n))
        predicted_time <- exp(predicted_log_time)
        
        cat(sprintf("Extrapolated time for %d cells: %s\n", target_n, format_time(predicted_time)))
    }
    
    # Show extrapolations for various sizes
    cat("\nTime estimates for various cell counts:\n")
    for (n in c(10000, 15000, 20000, 25000, 28043, 30000, 50000)) {
        pred_time <- exp(predict(fit, newdata = data.frame(n_rows = n)))
        mem_gb <- n * (n - 1) / 2 * 8 / 1024^3
        cat(sprintf("  %6d cells: %10s, ~%.1f GB for dist matrix\n", 
                    n, format_time(pred_time), mem_gb))
    }
}

cat("\n")

# -----------------------------------------------------------------------------
# Summary
# -----------------------------------------------------------------------------

cat("=" |> rep(70) |> paste(collapse = ""), "\n")
cat("SUMMARY\n")
cat("=" |> rep(70) |> paste(collapse = ""), "\n\n")

cat("Key observations:\n")
cat("  1. parDist() scales O(n²) with number of cells\n")
cat("  2. Distance matrix memory = n*(n-1)/2 * 8 bytes\n")
cat("  3. For 28043 cells: ~3.1 GB just for the distance matrix\n")
cat("  4. Parallelization helps, but memory is the main constraint\n\n")

cat("Tips for large datasets:\n")
cat("  - Ensure sufficient RAM (at least 2x the distance matrix size)\n")
cat("  - More cores reduce time but not memory\n")
cat("  - Consider subsampling cells if memory is limited\n")

cat("\n")

# Save results for later analysis
if (nrow(results) > 0) {
    saveRDS(results, "dev/parDist_benchmark_results.rds")
    cat("Results saved to dev/parDist_benchmark_results.rds\n")
}
