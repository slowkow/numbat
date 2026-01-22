# Benchmark script for compute_posterior() optimization
#
# Purpose: Compare memory and runtime of the current rowwise() dplyr implementation
# vs optimized vectorized data.table implementation.
#
# The compute_posterior function is called after mclapply returns ~28000 results,
# each result being a data frame for one cell. The current implementation:
#   1. bind_rows() all results - memory intensive
#   2. rowwise() %>% mutate() - extremely slow and memory intensive
#
# This benchmark tests both operations with realistic data sizes.

library(dplyr)
library(data.table)

# -----------------------------------------------------------------------------
# Configuration
# -----------------------------------------------------------------------------

# Test sizes (number of cells)
# Real data has ~28,043 cells, each with ~10-50 segments
n_cells_to_test <- c(1000, 5000, 10000, 28043)
n_segments <- 15  # Typical number of CNV segments per cell

# -----------------------------------------------------------------------------
# Helper functions
# -----------------------------------------------------------------------------

get_mem_mb <- function() {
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

# Vectorized logSumExp for two values: log(exp(a) + exp(b))
# Numerically stable version that correctly handles -Inf inputs
logSumExp2 <- function(a, b) {
    max_val <- pmax(a, b)
    result <- max_val + log1p(exp(-abs(a - b)))
    # When both inputs are -Inf, max_val is -Inf and abs(a-b) is NaN
    # The correct result is -Inf (log(0+0) = log(0) = -Inf)
    result[is.infinite(max_val) & max_val < 0] <- -Inf
    result
}

# Vectorized logSumExp for multiple columns (matrix rows)
# Each row is a set of values to sum
# Correctly handles rows where all values are -Inf (returns -Inf, not NaN)
logSumExp_rowwise <- function(mat) {
    # Find max per row for numerical stability
    row_max <- matrixStats::rowMaxs(mat)
    # Subtract max, exp, sum, log, add back max
    result <- row_max + log(rowSums(exp(mat - row_max)))
    # When all values in a row are -Inf, row_max is -Inf and the subtraction
    # produces NaN (-Inf - (-Inf) = NaN). The correct result is -Inf.
    result[is.infinite(row_max) & row_max < 0] <- -Inf
    result
}

# -----------------------------------------------------------------------------
# Current implementation (from main.R)
# -----------------------------------------------------------------------------

#' Original compute_posterior using rowwise() - SLOW
compute_posterior_original <- function(PL) {
    # Import logSumExp from hahmmr (or use matrixStats version)
    logSumExp <- function(x) {
        max_x <- max(x)
        max_x + log(sum(exp(x - max_x)))
    }
    
    PL %>% 
        rowwise() %>%
        mutate(
            Z_amp = logSumExp(c(l21 + log(prior_amp/4), l31 + log(prior_amp/4))),
            Z_loh = l20 + log(prior_loh/2),
            Z_del = l10 + log(prior_del/2),
            Z_bamp = l22 + log(prior_bamp/2),
            Z_bdel = l00 + log(prior_bdel/2),
            Z_n = l11 + log(1/2),
            Z = logSumExp(
                c(Z_n, Z_loh, Z_del, Z_amp, Z_bamp, Z_bdel)
            ),
            Z_cnv = logSumExp(
                c(Z_loh, Z_del, Z_amp, Z_bamp, Z_bdel)
            ),
            p_amp = exp(Z_amp - Z),
            p_neu = exp(Z_n - Z),
            p_del = exp(Z_del - Z),
            p_loh = exp(Z_loh - Z),
            p_bamp = exp(Z_bamp - Z),
            p_bdel = exp(Z_bdel - Z),
            logBF = Z_cnv - Z_n,
            p_cnv = exp(Z_cnv - Z),
            p_n = exp(Z_n - Z)
        ) %>%
        ungroup()
}

# -----------------------------------------------------------------------------
# Optimized implementation using vectorized operations
# -----------------------------------------------------------------------------

#' Optimized compute_posterior using vectorized operations
compute_posterior_vectorized <- function(PL) {
    # Pre-compute log priors (vectorized)
    log_prior_amp_4 <- log(PL$prior_amp / 4)
    log_prior_loh_2 <- log(PL$prior_loh / 2)
    log_prior_del_2 <- log(PL$prior_del / 2)
    log_prior_bamp_2 <- log(PL$prior_bamp / 2)
    log_prior_bdel_2 <- log(PL$prior_bdel / 2)
    log_half <- log(0.5)
    
    # Compute Z values (all vectorized)
    # Z_amp = logSumExp(l21 + log(prior_amp/4), l31 + log(prior_amp/4))
    Z_amp <- logSumExp2(PL$l21 + log_prior_amp_4, PL$l31 + log_prior_amp_4)
    Z_loh <- PL$l20 + log_prior_loh_2
    Z_del <- PL$l10 + log_prior_del_2
    Z_bamp <- PL$l22 + log_prior_bamp_2
    Z_bdel <- PL$l00 + log_prior_bdel_2
    Z_n <- PL$l11 + log_half
    
    # Z = logSumExp(Z_n, Z_loh, Z_del, Z_amp, Z_bamp, Z_bdel)
    Z_mat <- cbind(Z_n, Z_loh, Z_del, Z_amp, Z_bamp, Z_bdel)
    Z <- logSumExp_rowwise(Z_mat)
    
    # Z_cnv = logSumExp(Z_loh, Z_del, Z_amp, Z_bamp, Z_bdel)
    Z_cnv_mat <- cbind(Z_loh, Z_del, Z_amp, Z_bamp, Z_bdel)
    Z_cnv <- logSumExp_rowwise(Z_cnv_mat)
    
    # Add computed columns to result
    PL$Z_amp <- Z_amp
    PL$Z_loh <- Z_loh
    PL$Z_del <- Z_del
    PL$Z_bamp <- Z_bamp
    PL$Z_bdel <- Z_bdel
    PL$Z_n <- Z_n
    PL$Z <- Z
    PL$Z_cnv <- Z_cnv
    PL$p_amp <- exp(Z_amp - Z)
    PL$p_neu <- exp(Z_n - Z)
    PL$p_del <- exp(Z_del - Z)
    PL$p_loh <- exp(Z_loh - Z)
    PL$p_bamp <- exp(Z_bamp - Z)
    PL$p_bdel <- exp(Z_bdel - Z)
    PL$logBF <- Z_cnv - Z_n
    PL$p_cnv <- exp(Z_cnv - Z)
    PL$p_n <- exp(Z_n - Z)
    
    PL
}

#' Optimized compute_posterior using data.table (in-place modification)
compute_posterior_datatable <- function(PL) {
    dt <- as.data.table(PL)
    
    # Pre-compute log priors
    log_prior_amp_4 <- log(dt$prior_amp / 4)
    log_prior_loh_2 <- log(dt$prior_loh / 2)
    log_prior_del_2 <- log(dt$prior_del / 2)
    log_prior_bamp_2 <- log(dt$prior_bamp / 2)
    log_prior_bdel_2 <- log(dt$prior_bdel / 2)
    log_half <- log(0.5)
    
    # Compute Z values using data.table's := for in-place modification
    dt[, `:=`(
        Z_amp = logSumExp2(l21 + log_prior_amp_4, l31 + log_prior_amp_4),
        Z_loh = l20 + log_prior_loh_2,
        Z_del = l10 + log_prior_del_2,
        Z_bamp = l22 + log_prior_bamp_2,
        Z_bdel = l00 + log_prior_bdel_2,
        Z_n = l11 + log_half
    )]
    
    # Compute Z and Z_cnv using matrix operations
    Z_mat <- as.matrix(dt[, .(Z_n, Z_loh, Z_del, Z_amp, Z_bamp, Z_bdel)])
    Z_cnv_mat <- as.matrix(dt[, .(Z_loh, Z_del, Z_amp, Z_bamp, Z_bdel)])
    
    dt[, `:=`(
        Z = logSumExp_rowwise(Z_mat),
        Z_cnv = logSumExp_rowwise(Z_cnv_mat)
    )]
    
    # Compute probabilities
    dt[, `:=`(
        p_amp = exp(Z_amp - Z),
        p_neu = exp(Z_n - Z),
        p_del = exp(Z_del - Z),
        p_loh = exp(Z_loh - Z),
        p_bamp = exp(Z_bamp - Z),
        p_bdel = exp(Z_bdel - Z),
        logBF = Z_cnv - Z_n,
        p_cnv = exp(Z_cnv - Z),
        p_n = exp(Z_n - Z)
    )]
    
    dt
}

# -----------------------------------------------------------------------------
# Generate test data
# -----------------------------------------------------------------------------

generate_test_data <- function(n_cells, n_segs) {
    n_rows <- n_cells * n_segs
    
    # Create data similar to what get_exp_likelihoods returns
    # Likelihood columns (log-scale, typically negative)
    data.frame(
        cell = rep(paste0("cell_", 1:n_cells), each = n_segs),
        seg = rep(paste0("seg_", 1:n_segs), n_cells),
        gene = rep(paste0("gene_", 1:n_segs), n_cells),
        CHROM = rep(sample(1:22, n_segs, replace = TRUE), n_cells),
        # Log-likelihoods (6 states: 00, 10, 11, 20, 21, 22, 31)
        l00 = rnorm(n_rows, -10, 2),
        l10 = rnorm(n_rows, -10, 2),
        l11 = rnorm(n_rows, -5, 2),   # neutral state typically higher
        l20 = rnorm(n_rows, -10, 2),
        l21 = rnorm(n_rows, -10, 2),
        l22 = rnorm(n_rows, -10, 2),
        l31 = rnorm(n_rows, -10, 2),
        # Priors (probabilities, sum to ~1)
        prior_amp = runif(n_rows, 0.05, 0.2),
        prior_loh = runif(n_rows, 0.05, 0.2),
        prior_del = runif(n_rows, 0.05, 0.2),
        prior_bamp = runif(n_rows, 0.01, 0.1),
        prior_bdel = runif(n_rows, 0.01, 0.1)
    )
}

# Generate list of results (simulating mclapply output)
generate_mclapply_results <- function(n_cells, n_segs) {
    lapply(1:n_cells, function(i) {
        data.frame(
            cell = paste0("cell_", i),
            seg = paste0("seg_", 1:n_segs),
            gene = paste0("gene_", 1:n_segs),
            CHROM = sample(1:22, n_segs, replace = TRUE),
            l00 = rnorm(n_segs, -10, 2),
            l10 = rnorm(n_segs, -10, 2),
            l11 = rnorm(n_segs, -5, 2),
            l20 = rnorm(n_segs, -10, 2),
            l21 = rnorm(n_segs, -10, 2),
            l22 = rnorm(n_segs, -10, 2),
            l31 = rnorm(n_segs, -10, 2),
            prior_amp = runif(n_segs, 0.05, 0.2),
            prior_loh = runif(n_segs, 0.05, 0.2),
            prior_del = runif(n_segs, 0.05, 0.2),
            prior_bamp = runif(n_segs, 0.01, 0.1),
            prior_bdel = runif(n_segs, 0.01, 0.1)
        )
    })
}

# -----------------------------------------------------------------------------
# Benchmark: bind_rows vs rbindlist
# -----------------------------------------------------------------------------

benchmark_bind <- function(n_cells, n_segs) {
    cat(sprintf("\n=== Benchmarking bind operations: %d cells x %d segments ===\n", 
                n_cells, n_segs))
    
    results_list <- generate_mclapply_results(n_cells, n_segs)
    
    gc(verbose = FALSE)
    mem_before <- get_mem_mb()
    
    # Benchmark bind_rows
    cat("Running dplyr::bind_rows()...\n")
    t1 <- system.time({
        df_dplyr <- bind_rows(results_list)
    })
    gc(verbose = FALSE)
    mem_after_dplyr <- get_mem_mb()
    
    rm(df_dplyr)
    gc(verbose = FALSE)
    
    # Benchmark rbindlist
    cat("Running data.table::rbindlist()...\n")
    t2 <- system.time({
        dt_rbind <- rbindlist(results_list)
    })
    gc(verbose = FALSE)
    mem_after_dt <- get_mem_mb()
    
    cat(sprintf("\nResults for %d cells x %d segments = %d rows:\n",
                n_cells, n_segs, n_cells * n_segs))
    cat(sprintf("  bind_rows:  %s, peak mem delta: %s\n", 
                format_time(t1["elapsed"]), format_mem(mem_after_dplyr - mem_before)))
    cat(sprintf("  rbindlist:  %s, peak mem delta: %s\n", 
                format_time(t2["elapsed"]), format_mem(mem_after_dt - mem_before)))
    cat(sprintf("  Speedup: %.1fx\n", t1["elapsed"] / t2["elapsed"]))
    
    rm(dt_rbind, results_list)
    gc(verbose = FALSE)
    
    list(
        n_cells = n_cells,
        n_segs = n_segs,
        bind_rows_time = t1["elapsed"],
        rbindlist_time = t2["elapsed"]
    )
}

# -----------------------------------------------------------------------------
# Benchmark: compute_posterior implementations
# -----------------------------------------------------------------------------

benchmark_posterior <- function(n_cells, n_segs) {
    cat(sprintf("\n=== Benchmarking compute_posterior: %d cells x %d segments ===\n", 
                n_cells, n_segs))
    
    test_data <- generate_test_data(n_cells, n_segs)
    n_rows <- nrow(test_data)
    
    cat(sprintf("Test data: %d rows, %d columns\n", n_rows, ncol(test_data)))
    
    # Only run original for small datasets (it's VERY slow)
    if (n_rows <= 50000) {
        cat("Running original (rowwise) implementation...\n")
        gc(verbose = FALSE)
        mem_before <- get_mem_mb()
        t1 <- system.time({
            result_original <- compute_posterior_original(test_data)
        })
        gc(verbose = FALSE)
        mem_after_original <- get_mem_mb()
        cat(sprintf("  Original: %s, mem delta: %s\n", 
                    format_time(t1["elapsed"]), format_mem(mem_after_original - mem_before)))
    } else {
        cat("Skipping original implementation (too slow for large data)\n")
        t1 <- list(elapsed = NA)
        result_original <- NULL
    }
    
    # Vectorized implementation
    cat("Running vectorized implementation...\n")
    gc(verbose = FALSE)
    mem_before <- get_mem_mb()
    t2 <- system.time({
        result_vectorized <- compute_posterior_vectorized(test_data)
    })
    gc(verbose = FALSE)
    mem_after_vec <- get_mem_mb()
    cat(sprintf("  Vectorized: %s, mem delta: %s\n", 
                format_time(t2["elapsed"]), format_mem(mem_after_vec - mem_before)))
    
    # data.table implementation
    cat("Running data.table implementation...\n")
    gc(verbose = FALSE)
    mem_before <- get_mem_mb()
    t3 <- system.time({
        result_dt <- compute_posterior_datatable(test_data)
    })
    gc(verbose = FALSE)
    mem_after_dt <- get_mem_mb()
    cat(sprintf("  data.table: %s, mem delta: %s\n", 
                format_time(t3["elapsed"]), format_mem(mem_after_dt - mem_before)))
    
    # Verify correctness
    if (!is.null(result_original)) {
        # Compare key output columns
        cols_to_check <- c("p_amp", "p_neu", "p_del", "p_loh", "p_cnv", "logBF")
        
        cat("\nVerifying correctness (original vs vectorized)...\n")
        for (col in cols_to_check) {
            max_diff <- max(abs(result_original[[col]] - result_vectorized[[col]]), na.rm = TRUE)
            status <- if (max_diff < 1e-10) "PASS" else sprintf("DIFF: %.2e", max_diff)
            cat(sprintf("  %s: %s\n", col, status))
        }
        
        cat("\nVerifying correctness (original vs data.table)...\n")
        for (col in cols_to_check) {
            max_diff <- max(abs(result_original[[col]] - result_dt[[col]]), na.rm = TRUE)
            status <- if (max_diff < 1e-10) "PASS" else sprintf("DIFF: %.2e", max_diff)
            cat(sprintf("  %s: %s\n", col, status))
        }
    }
    
    # Report speedups
    cat(sprintf("\nSummary for %d rows:\n", n_rows))
    if (!is.na(t1["elapsed"])) {
        cat(sprintf("  Vectorized speedup vs original: %.1fx\n", t1["elapsed"] / t2["elapsed"]))
        cat(sprintf("  data.table speedup vs original: %.1fx\n", t1["elapsed"] / t3["elapsed"]))
    }
    cat(sprintf("  data.table vs vectorized: %.2fx\n", t2["elapsed"] / t3["elapsed"]))
    
    list(
        n_rows = n_rows,
        original_time = t1["elapsed"],
        vectorized_time = t2["elapsed"],
        datatable_time = t3["elapsed"]
    )
}

# -----------------------------------------------------------------------------
# Run benchmarks
# -----------------------------------------------------------------------------

cat("=" |> rep(70) |> paste(collapse = ""), "\n")
cat("POSTERIOR COMPUTATION BENCHMARK\n")
cat("=" |> rep(70) |> paste(collapse = ""), "\n")

cat("\nSystem info:\n")
cat(sprintf("  R version: %s\n", R.version.string))
cat(sprintf("  Platform: %s\n", R.version$platform))
cat(sprintf("  data.table version: %s\n", packageVersion("data.table")))
cat(sprintf("  dplyr version: %s\n", packageVersion("dplyr")))

# Check for matrixStats
if (!requireNamespace("matrixStats", quietly = TRUE)) {
    cat("\nWARNING: matrixStats package not installed. Installing...\n")
    install.packages("matrixStats")
}
library(matrixStats)

cat("\n")
cat("-" |> rep(70) |> paste(collapse = ""), "\n")
cat("PART 1: bind_rows vs rbindlist\n")
cat("-" |> rep(70) |> paste(collapse = ""), "\n")

bind_results <- list()
for (n_cells in n_cells_to_test) {
    bind_results[[as.character(n_cells)]] <- benchmark_bind(n_cells, n_segments)
}

cat("\n")
cat("-" |> rep(70) |> paste(collapse = ""), "\n")
cat("PART 2: compute_posterior implementations\n")
cat("-" |> rep(70) |> paste(collapse = ""), "\n")

posterior_results <- list()
for (n_cells in n_cells_to_test) {
    posterior_results[[as.character(n_cells)]] <- benchmark_posterior(n_cells, n_segments)
}

# -----------------------------------------------------------------------------
# Extrapolation to real data size
# -----------------------------------------------------------------------------

cat("\n")
cat("=" |> rep(70) |> paste(collapse = ""), "\n")
cat("EXTRAPOLATION TO REAL DATA (28043 cells x 15 segments = 420645 rows)\n")
cat("=" |> rep(70) |> paste(collapse = ""), "\n")

# Use the largest benchmark to extrapolate
# compute_posterior with rowwise is O(n), so we can extrapolate linearly
largest_n <- max(n_cells_to_test)
largest_result <- posterior_results[[as.character(largest_n)]]

if (!is.na(largest_result$original_time)) {
    scale_factor <- (28043 * n_segments) / largest_result$n_rows
    
    cat(sprintf("\nEstimated times for 28043 cells:\n"))
    cat(sprintf("  Original (rowwise):  %s\n", 
                format_time(largest_result$original_time * scale_factor)))
    cat(sprintf("  Vectorized:          %s\n", 
                format_time(largest_result$vectorized_time * scale_factor)))
    cat(sprintf("  data.table:          %s\n", 
                format_time(largest_result$datatable_time * scale_factor)))
}

cat("\n")
cat("=" |> rep(70) |> paste(collapse = ""), "\n")
cat("BENCHMARK COMPLETE\n")
cat("=" |> rep(70) |> paste(collapse = ""), "\n")
