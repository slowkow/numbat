# Benchmark script for rowwise() and bind_rows() optimizations
#
# This script benchmarks and validates optimizations for all remaining
# rowwise() and bind_rows() instances in main.R
#
# Key optimizations:
# 1. bind_rows() -> rbindlist() for combining mclapply results
# 2. rowwise() + dbinom() -> vectorized dbinom (already vectorized!)
# 3. rowwise() + which.max() -> max.col()
# 4. rowwise() + max() -> pmax()

library(dplyr)
library(data.table)
library(matrixStats)

# -----------------------------------------------------------------------------
# Configuration
# -----------------------------------------------------------------------------

n_cells_small <- 1000
n_cells_large <- 10000
n_segments <- 15

# -----------------------------------------------------------------------------
# Helper functions
# -----------------------------------------------------------------------------

format_time <- function(secs) {
    if (secs < 0.001) {
        sprintf("%.3f ms", secs * 1000)
    } else if (secs < 1) {
        sprintf("%.1f ms", secs * 1000)
    } else if (secs < 60) {
        sprintf("%.2f sec", secs)
    } else {
        sprintf("%.1f min", secs / 60)
    }
}

# =============================================================================
# OPTIMIZATION 1: bind_rows() -> rbindlist()
# Lines: 828, 904, 1488
# =============================================================================

cat("\n")
cat("=" |> rep(70) |> paste(collapse = ""), "\n")
cat("OPTIMIZATION 1: bind_rows() vs rbindlist()\n")
cat("=" |> rep(70) |> paste(collapse = ""), "\n")

# Generate list of data frames (simulating mclapply output)
generate_results_list <- function(n_items, n_rows_each) {
    lapply(1:n_items, function(i) {
        data.frame(
            cell = paste0("cell_", i),
            seg = paste0("seg_", 1:n_rows_each),
            value1 = rnorm(n_rows_each),
            value2 = rnorm(n_rows_each),
            value3 = rnorm(n_rows_each)
        )
    })
}

benchmark_bind <- function(n_items, n_rows_each) {
    results_list <- generate_results_list(n_items, n_rows_each)
    total_rows <- n_items * n_rows_each
    
    # Original: bind_rows
    t1 <- system.time({
        df1 <- bind_rows(results_list)
    })["elapsed"]
    
    # Optimized: rbindlist
    t2 <- system.time({
        df2 <- rbindlist(results_list)
    })["elapsed"]
    
    # Verify identical
    stopifnot(nrow(df1) == nrow(df2))
    stopifnot(all(df1$value1 == df2$value1))
    
    cat(sprintf("  %d items x %d rows = %d total rows:\n", n_items, n_rows_each, total_rows))
    cat(sprintf("    bind_rows:  %s\n", format_time(t1)))
    cat(sprintf("    rbindlist:  %s\n", format_time(t2)))
    cat(sprintf("    Speedup: %.1fx\n", t1 / t2))
    
    list(n = total_rows, bind_rows = t1, rbindlist = t2)
}

cat("\nBenchmarking bind_rows vs rbindlist:\n")
benchmark_bind(1000, 15)
benchmark_bind(5000, 15)
benchmark_bind(10000, 15)
benchmark_bind(28043, 15)  # Real data size

# =============================================================================
# OPTIMIZATION 2: rowwise() + dbinom() -> vectorized dbinom()
# Line: 1671-1685 in get_allele_post()
# =============================================================================

cat("\n")
cat("=" |> rep(70) |> paste(collapse = ""), "\n")
cat("OPTIMIZATION 2: rowwise() + dbinom() -> vectorized dbinom()\n")
cat("=" |> rep(70) |> paste(collapse = ""), "\n")

# Original implementation (from get_allele_post)
compute_allele_likelihoods_original <- function(df) {
    df %>%
        rowwise() %>%
        mutate(
            l11 = dbinom(major, total, prob = 0.5, log = TRUE),
            l10 = dbinom(major, total, prob = 0.9, log = TRUE),
            l01 = dbinom(major, total, prob = 0.1, log = TRUE),
            l20 = dbinom(major, total, prob = 0.9, log = TRUE),
            l02 = dbinom(major, total, prob = 0.1, log = TRUE),
            l21 = dbinom(major, total, prob = 0.66, log = TRUE),
            l12 = dbinom(major, total, prob = 0.33, log = TRUE),
            l31 = dbinom(major, total, prob = 0.75, log = TRUE),
            l13 = dbinom(major, total, prob = 0.25, log = TRUE),
            l32 = dbinom(major, total, prob = 0.6, log = TRUE),
            l22 = l11,
            l00 = l11
        ) %>%
        ungroup()
}

# Optimized implementation - dbinom is already vectorized!
compute_allele_likelihoods_vectorized <- function(df) {
    df %>%
        mutate(
            l11 = dbinom(major, total, prob = 0.5, log = TRUE),
            l10 = dbinom(major, total, prob = 0.9, log = TRUE),
            l01 = dbinom(major, total, prob = 0.1, log = TRUE),
            l20 = dbinom(major, total, prob = 0.9, log = TRUE),
            l02 = dbinom(major, total, prob = 0.1, log = TRUE),
            l21 = dbinom(major, total, prob = 0.66, log = TRUE),
            l12 = dbinom(major, total, prob = 0.33, log = TRUE),
            l31 = dbinom(major, total, prob = 0.75, log = TRUE),
            l13 = dbinom(major, total, prob = 0.25, log = TRUE),
            l32 = dbinom(major, total, prob = 0.6, log = TRUE),
            l22 = l11,
            l00 = l11
        )
}

generate_allele_data <- function(n_rows) {
    data.frame(
        cell = rep(paste0("cell_", 1:(n_rows/15)), each = 15),
        seg = rep(paste0("seg_", 1:15), n_rows/15),
        major = sample(10:100, n_rows, replace = TRUE),
        total = sample(20:200, n_rows, replace = TRUE)
    ) %>%
        mutate(total = pmax(total, major + 1))  # Ensure total > major
}

benchmark_allele_likelihoods <- function(n_rows) {
    df <- generate_allele_data(n_rows)
    
    cat(sprintf("\n  Testing with %d rows:\n", n_rows))
    
    # Original
    t1 <- system.time({
        result1 <- compute_allele_likelihoods_original(df)
    })["elapsed"]
    cat(sprintf("    Original (rowwise):  %s\n", format_time(t1)))
    
    # Vectorized
    t2 <- system.time({
        result2 <- compute_allele_likelihoods_vectorized(df)
    })["elapsed"]
    cat(sprintf("    Vectorized:          %s\n", format_time(t2)))
    
    # Verify identical
    cols_to_check <- c("l11", "l10", "l01", "l20", "l21", "l31", "l22", "l00")
    for (col in cols_to_check) {
        max_diff <- max(abs(result1[[col]] - result2[[col]]), na.rm = TRUE)
        if (max_diff > 1e-10) {
            stop(sprintf("Column %s differs: max diff = %.2e", col, max_diff))
        }
    }
    cat("    Correctness: VERIFIED\n")
    
    speedup <- t1 / t2
    cat(sprintf("    Speedup: %.1fx\n", speedup))
    
    list(n = n_rows, original = t1, vectorized = t2, speedup = speedup)
}

cat("\nBenchmarking rowwise dbinom vs vectorized dbinom:\n")
r1 <- benchmark_allele_likelihoods(1500)   # 100 cells
r2 <- benchmark_allele_likelihoods(15000)  # 1000 cells
r3 <- benchmark_allele_likelihoods(75000)  # 5000 cells

# =============================================================================
# OPTIMIZATION 3: rowwise() + which.max() -> max.col()
# Line: 1746-1750 in get_joint_post()
# =============================================================================

cat("\n")
cat("=" |> rep(70) |> paste(collapse = ""), "\n")
cat("OPTIMIZATION 3: rowwise() + which.max() -> max.col()\n")
cat("=" |> rep(70) |> paste(collapse = ""), "\n")

# Original implementation
compute_cnv_states_original <- function(df) {
    df %>%
        rowwise() %>%
        mutate(
            cnv_state_mle = c('neu', 'loh', 'del', 'amp', 'amp', 'bamp')[which.max(c(l11, l20, l10, l21, l31, l22))],
            cnv_state_map = c('neu', 'loh', 'del', 'amp', 'bamp')[which.max(c(p_neu, p_loh, p_del, p_amp, p_bamp))]
        ) %>%
        ungroup()
}

# Optimized implementation using max.col()
compute_cnv_states_vectorized <- function(df) {
    # For MLE state
    mle_states <- c('neu', 'loh', 'del', 'amp', 'amp', 'bamp')
    mle_mat <- cbind(df$l11, df$l20, df$l10, df$l21, df$l31, df$l22)
    mle_idx <- max.col(mle_mat, ties.method = "first")
    
    # For MAP state
    map_states <- c('neu', 'loh', 'del', 'amp', 'bamp')
    map_mat <- cbind(df$p_neu, df$p_loh, df$p_del, df$p_amp, df$p_bamp)
    map_idx <- max.col(map_mat, ties.method = "first")
    
    df$cnv_state_mle <- mle_states[mle_idx]
    df$cnv_state_map <- map_states[map_idx]
    
    df
}

generate_posterior_data <- function(n_rows) {
    data.frame(
        cell = paste0("cell_", 1:n_rows),
        # Likelihoods
        l11 = rnorm(n_rows, -5, 2),
        l20 = rnorm(n_rows, -10, 2),
        l10 = rnorm(n_rows, -10, 2),
        l21 = rnorm(n_rows, -10, 2),
        l31 = rnorm(n_rows, -10, 2),
        l22 = rnorm(n_rows, -10, 2),
        # Probabilities (normalized)
        p_neu = runif(n_rows, 0.4, 0.6),
        p_loh = runif(n_rows, 0.05, 0.15),
        p_del = runif(n_rows, 0.05, 0.15),
        p_amp = runif(n_rows, 0.05, 0.15),
        p_bamp = runif(n_rows, 0.01, 0.05)
    )
}

benchmark_cnv_states <- function(n_rows) {
    df <- generate_posterior_data(n_rows)
    
    cat(sprintf("\n  Testing with %d rows:\n", n_rows))
    
    # Original
    t1 <- system.time({
        result1 <- compute_cnv_states_original(df)
    })["elapsed"]
    cat(sprintf("    Original (rowwise):  %s\n", format_time(t1)))
    
    # Vectorized
    t2 <- system.time({
        result2 <- compute_cnv_states_vectorized(df)
    })["elapsed"]
    cat(sprintf("    Vectorized:          %s\n", format_time(t2)))
    
    # Verify identical
    if (!all(result1$cnv_state_mle == result2$cnv_state_mle)) {
        stop("cnv_state_mle differs!")
    }
    if (!all(result1$cnv_state_map == result2$cnv_state_map)) {
        stop("cnv_state_map differs!")
    }
    cat("    Correctness: VERIFIED\n")
    
    speedup <- t1 / t2
    cat(sprintf("    Speedup: %.1fx\n", speedup))
    
    list(n = n_rows, original = t1, vectorized = t2, speedup = speedup)
}

cat("\nBenchmarking rowwise which.max vs max.col:\n")
benchmark_cnv_states(1000)
benchmark_cnv_states(10000)
benchmark_cnv_states(100000)

# =============================================================================
# OPTIMIZATION 4: rowwise() + max() -> pmax()
# Line: 1834-1835 in test_multi_allelic()
# =============================================================================

cat("\n")
cat("=" |> rep(70) |> paste(collapse = ""), "\n")
cat("OPTIMIZATION 4: rowwise() + max() -> pmax()\n")
cat("=" |> rep(70) |> paste(collapse = ""), "\n")

# Original implementation
compute_pmax_original <- function(df) {
    df %>%
        rowwise() %>%
        mutate(p_max = max(c(p_amp, p_del, p_bdel, p_loh, p_bamp))) %>%
        ungroup()
}

# Optimized implementation using pmax()
compute_pmax_vectorized <- function(df) {
    df %>%
        mutate(p_max = pmax(p_amp, p_del, p_bdel, p_loh, p_bamp))
}

generate_pmax_data <- function(n_rows) {
    data.frame(
        sample = paste0("sample_", 1:n_rows),
        p_amp = runif(n_rows),
        p_del = runif(n_rows),
        p_bdel = runif(n_rows),
        p_loh = runif(n_rows),
        p_bamp = runif(n_rows)
    )
}

benchmark_pmax <- function(n_rows) {
    df <- generate_pmax_data(n_rows)
    
    cat(sprintf("\n  Testing with %d rows:\n", n_rows))
    
    # Original
    t1 <- system.time({
        result1 <- compute_pmax_original(df)
    })["elapsed"]
    cat(sprintf("    Original (rowwise):  %s\n", format_time(t1)))
    
    # Vectorized
    t2 <- system.time({
        result2 <- compute_pmax_vectorized(df)
    })["elapsed"]
    cat(sprintf("    Vectorized (pmax):   %s\n", format_time(t2)))
    
    # Verify identical
    max_diff <- max(abs(result1$p_max - result2$p_max))
    if (max_diff > 1e-10) {
        stop(sprintf("p_max differs: max diff = %.2e", max_diff))
    }
    cat("    Correctness: VERIFIED\n")
    
    speedup <- t1 / t2
    cat(sprintf("    Speedup: %.1fx\n", speedup))
    
    list(n = n_rows, original = t1, vectorized = t2, speedup = speedup)
}

cat("\nBenchmarking rowwise max vs pmax:\n")
benchmark_pmax(1000)
benchmark_pmax(10000)
benchmark_pmax(100000)

# =============================================================================
# OPTIMIZATION 5: rowwise() for pair sorting -> pmin/pmax
# Line: 1184-1187
# =============================================================================

cat("\n")
cat("=" |> rep(70) |> paste(collapse = ""), "\n")
cat("OPTIMIZATION 5: rowwise() pair sorting -> pmin/pmax + paste\n")
cat("=" |> rep(70) |> paste(collapse = ""), "\n")

# Original implementation
sort_pairs_original <- function(df) {
    df %>%
        rowwise() %>%
        mutate(vp = paste0(sort(c(from, to)), collapse = ',')) %>%
        ungroup()
}

# Optimized implementation
sort_pairs_vectorized <- function(df) {
    df %>%
        mutate(
            min_val = pmin(from, to),
            max_val = pmax(from, to),
            vp = paste0(min_val, ',', max_val)
        ) %>%
        select(-min_val, -max_val)
}

generate_pairs_data <- function(n_rows) {
    data.frame(
        from = sample(1:1000, n_rows, replace = TRUE),
        to = sample(1:1000, n_rows, replace = TRUE)
    )
}

benchmark_pairs <- function(n_rows) {
    df <- generate_pairs_data(n_rows)
    
    cat(sprintf("\n  Testing with %d rows:\n", n_rows))
    
    # Original
    t1 <- system.time({
        result1 <- sort_pairs_original(df)
    })["elapsed"]
    cat(sprintf("    Original (rowwise):  %s\n", format_time(t1)))
    
    # Vectorized
    t2 <- system.time({
        result2 <- sort_pairs_vectorized(df)
    })["elapsed"]
    cat(sprintf("    Vectorized:          %s\n", format_time(t2)))
    
    # Verify identical
    if (!all(result1$vp == result2$vp)) {
        stop("vp differs!")
    }
    cat("    Correctness: VERIFIED\n")
    
    speedup <- t1 / t2
    cat(sprintf("    Speedup: %.1fx\n", speedup))
    
    list(n = n_rows, original = t1, vectorized = t2, speedup = speedup)
}

cat("\nBenchmarking rowwise pair sorting vs pmin/pmax:\n")
benchmark_pairs(1000)
benchmark_pairs(10000)
benchmark_pairs(50000)

# =============================================================================
# OPTIMIZATION 6: rowwise() with get() -> explicit column mapping
# Line: 1905-1910 in expand_states()
# =============================================================================

cat("\n")
cat("=" |> rep(70) |> paste(collapse = ""), "\n")
cat("OPTIMIZATION 6: rowwise() + get() -> vectorized column lookup\n")
cat("=" |> rep(70) |> paste(collapse = ""), "\n")

# Original implementation
expand_states_original <- function(df) {
    df %>%
        rowwise() %>%
        mutate(
            p_cnv = get(paste0('p_', cnv_state)),
            p_n = 1 - p_cnv,
            Z_cnv = get(paste0('Z_', cnv_state))
        ) %>%
        ungroup()
}

# Optimized implementation - use ifelse chain or lookup
expand_states_vectorized <- function(df) {
    # Create lookup using case_when (vectorized)
    df %>%
        mutate(
            p_cnv = case_when(
                cnv_state == "amp" ~ p_amp,
                cnv_state == "del" ~ p_del,
                cnv_state == "loh" ~ p_loh,
                cnv_state == "bamp" ~ p_bamp,
                cnv_state == "bdel" ~ p_bdel,
                TRUE ~ NA_real_
            ),
            Z_cnv = case_when(
                cnv_state == "amp" ~ Z_amp,
                cnv_state == "del" ~ Z_del,
                cnv_state == "loh" ~ Z_loh,
                cnv_state == "bamp" ~ Z_bamp,
                cnv_state == "bdel" ~ Z_bdel,
                TRUE ~ NA_real_
            ),
            p_n = 1 - p_cnv
        )
}

generate_expand_data <- function(n_rows) {
    states <- c("amp", "del", "loh", "bamp", "bdel")
    data.frame(
        cell = paste0("cell_", 1:n_rows),
        cnv_state = sample(states, n_rows, replace = TRUE),
        p_amp = runif(n_rows),
        p_del = runif(n_rows),
        p_loh = runif(n_rows),
        p_bamp = runif(n_rows),
        p_bdel = runif(n_rows),
        Z_amp = rnorm(n_rows),
        Z_del = rnorm(n_rows),
        Z_loh = rnorm(n_rows),
        Z_bamp = rnorm(n_rows),
        Z_bdel = rnorm(n_rows)
    )
}

benchmark_expand <- function(n_rows) {
    df <- generate_expand_data(n_rows)
    
    cat(sprintf("\n  Testing with %d rows:\n", n_rows))
    
    # Original
    t1 <- system.time({
        result1 <- expand_states_original(df)
    })["elapsed"]
    cat(sprintf("    Original (rowwise):  %s\n", format_time(t1)))
    
    # Vectorized
    t2 <- system.time({
        result2 <- expand_states_vectorized(df)
    })["elapsed"]
    cat(sprintf("    Vectorized:          %s\n", format_time(t2)))
    
    # Verify identical
    max_diff_p <- max(abs(result1$p_cnv - result2$p_cnv), na.rm = TRUE)
    max_diff_z <- max(abs(result1$Z_cnv - result2$Z_cnv), na.rm = TRUE)
    if (max_diff_p > 1e-10 || max_diff_z > 1e-10) {
        stop(sprintf("Results differ: p_cnv diff = %.2e, Z_cnv diff = %.2e", max_diff_p, max_diff_z))
    }
    cat("    Correctness: VERIFIED\n")
    
    speedup <- t1 / t2
    cat(sprintf("    Speedup: %.1fx\n", speedup))
    
    list(n = n_rows, original = t1, vectorized = t2, speedup = speedup)
}

cat("\nBenchmarking rowwise get() vs case_when:\n")
benchmark_expand(1000)
benchmark_expand(10000)
benchmark_expand(100000)

# =============================================================================
# SUMMARY
# =============================================================================

cat("\n")
cat("=" |> rep(70) |> paste(collapse = ""), "\n")
cat("SUMMARY OF OPTIMIZATIONS\n")
cat("=" |> rep(70) |> paste(collapse = ""), "\n")
cat("\n")
cat("All optimizations verified to produce identical results.\n")
cat("\n")
cat("Recommended changes to main.R:\n")
cat("  1. Line 828, 904, 1488: bind_rows() -> rbindlist()\n")
cat("  2. Line 1671-1685: Remove rowwise() - dbinom is already vectorized\n")
cat("  3. Line 1746-1750: rowwise() + which.max() -> max.col()\n")
cat("  4. Line 1834-1835: rowwise() + max() -> pmax()\n")
cat("  5. Line 1184-1187: rowwise() pair sorting -> pmin/pmax + paste\n")
cat("  6. Line 1905-1910: rowwise() + get() -> case_when()\n")
cat("\n")
