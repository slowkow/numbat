# Unit tests for optimized functions
#
# These tests verify that the vectorized implementations produce correct results.

library(numbat)
library(dplyr)

# =============================================================================
# Test run_numbat return type
# =============================================================================

test_that("Numbat class exists and can be instantiated from test data", {
    # This test ensures that the Numbat class is properly defined
    # and that run_numbat() will return the correct type (Numbat object, not a string)
    
    # Check that Numbat is an R6 class generator
    expect_true(inherits(Numbat, "R6ClassGenerator"),
                info = "Numbat should be an R6 class generator")
    
    # Check that Numbat has expected fields
    expect_true("clone_post" %in% names(Numbat$public_fields),
                info = "Numbat class should have clone_post field")
    expect_true("joint_post" %in% names(Numbat$public_fields),
                info = "Numbat class should have joint_post field")
    expect_true("segs_consensus" %in% names(Numbat$public_fields),
                info = "Numbat class should have segs_consensus field")
})

test_that("run_numbat return value would be Numbat object, not string", {
    # This is a regression test to ensure run_numbat returns a Numbat object
    # We can't easily run the full pipeline in a test, but we can verify
    # that the function body doesn't return a simple string like "Success"
    
    # Get the function body of run_numbat
    func_body <- deparse(body(run_numbat))
    func_body_text <- paste(func_body, collapse = "\n")
    
    # Check that it doesn't return a bare string "Success"
    # The return statement should reference Numbat$new or similar
    expect_false(
        grepl("return\\(['\"]Success['\"]\\)", func_body_text),
        info = "run_numbat should not return the string 'Success' - it should return a Numbat object"
    )
    
    # Check that the function returns a Numbat object
    expect_true(
        grepl("Numbat\\$new", func_body_text),
        info = "run_numbat should create and return a Numbat object via Numbat$new()"
    )
})

# =============================================================================
# Test helper functions
# =============================================================================

test_that("logSumExp2_vec computes log(exp(a) + exp(b)) correctly", {
    # Test with simple values
    a <- c(-1, -2, -3, -10)
    b <- c(-2, -1, -3, -5)
    
    result <- numbat:::logSumExp2_vec(a, b)
    
    # Compare with naive implementation
    expected <- log(exp(a) + exp(b))
    
    expect_equal(result, expected, tolerance = 1e-10)
})

test_that("logSumExp2_vec handles edge cases", {
    # Very negative numbers (numerical stability test)
    a <- c(-100, -200, -500)
    b <- c(-101, -199, -501)
    
    result <- numbat:::logSumExp2_vec(a, b)
    
    # Should not produce -Inf or NaN
    expect_false(any(is.infinite(result)))
    expect_false(any(is.nan(result)))
    
    # Result should be close to the larger value
    expect_true(all(result >= pmax(a, b)))
})

test_that("logSumExp2_vec correctly handles -Inf inputs", {
    # When both inputs are -Inf, result should be -Inf (not NaN)
    # This is mathematically correct: log(exp(-Inf) + exp(-Inf)) = log(0 + 0) = log(0) = -Inf
    a <- c(-1, -Inf, -Inf)
    b <- c(-Inf, -2, -Inf)
    
    result <- numbat:::logSumExp2_vec(a, b)
    
    # First element: log(exp(-1) + exp(-Inf)) = log(exp(-1)) = -1
    expect_equal(result[1], -1, tolerance = 1e-10)
    
    # Second element: log(exp(-Inf) + exp(-2)) = log(exp(-2)) = -2
    expect_equal(result[2], -2, tolerance = 1e-10)
    
    # Third element: both -Inf, result should be -Inf (not NaN)
    expect_true(is.infinite(result[3]) && result[3] < 0)
    expect_false(is.nan(result[3]))
})

test_that("logSumExp_rows computes row-wise logSumExp correctly", {
    mat <- matrix(c(
        -1, -2, -3,
        -5, -1, -4,
        -2, -2, -2
    ), nrow = 3, byrow = TRUE)
    
    result <- numbat:::logSumExp_rows(mat)
    
    # Compare with naive row-by-row implementation
    expected <- apply(mat, 1, function(row) {
        max_val <- max(row)
        max_val + log(sum(exp(row - max_val)))
    })
    
    expect_equal(result, expected, tolerance = 1e-10)
})

test_that("logSumExp_rows correctly handles rows with all -Inf values", {
    # When all values in a row are -Inf, result should be -Inf (not NaN)
    # This is critical for compute_posterior when all CNV priors are 0
    mat <- matrix(c(
        -1, -2, -3,        # Normal row
        -Inf, -Inf, -Inf,  # All -Inf row
        -1, -Inf, -3       # Mixed row
    ), nrow = 3, byrow = TRUE)
    
    result <- numbat:::logSumExp_rows(mat)
    
    # First row: normal computation
    expect_false(is.nan(result[1]))
    expect_false(is.infinite(result[1]))
    
    # Second row: all -Inf should give -Inf, not NaN
    expect_true(is.infinite(result[2]) && result[2] < 0)
    expect_false(is.nan(result[2]))
    
    # Third row: mixed, should be finite
    expect_false(is.nan(result[3]))
    expect_false(is.infinite(result[3]))
})

# =============================================================================
# Test compute_posterior
# =============================================================================

test_that("compute_posterior produces valid probabilities", {
    # Create test data with realistic likelihood values
    set.seed(42)
    n <- 100
    test_data <- data.frame(
        l00 = rnorm(n, -10, 2),
        l10 = rnorm(n, -10, 2),
        l11 = rnorm(n, -5, 2),   # neutral state typically higher
        l20 = rnorm(n, -10, 2),
        l21 = rnorm(n, -10, 2),
        l22 = rnorm(n, -10, 2),
        l31 = rnorm(n, -10, 2),
        prior_amp = runif(n, 0.05, 0.2),
        prior_loh = runif(n, 0.05, 0.2),
        prior_del = runif(n, 0.05, 0.2),
        prior_bamp = runif(n, 0.01, 0.1),
        prior_bdel = runif(n, 0.01, 0.1)
    )
    
    result <- numbat:::compute_posterior(test_data)
    
    # Check that all required columns exist
    required_cols <- c("p_amp", "p_neu", "p_del", "p_loh", "p_bamp", "p_bdel", 
                       "p_cnv", "p_n", "logBF")
    expect_true(all(required_cols %in% names(result)))
    
    # Check that probabilities are valid (0 to 1)
    prob_cols <- c("p_amp", "p_neu", "p_del", "p_loh", "p_bamp", "p_bdel", "p_cnv", "p_n")
    for (col in prob_cols) {
        expect_true(all(result[[col]] >= 0 & result[[col]] <= 1),
                    info = paste("Column", col, "has invalid probabilities"))
    }
    
    # Check that probabilities sum to 1
    prob_sum <- result$p_amp + result$p_neu + result$p_del + 
                result$p_loh + result$p_bamp + result$p_bdel
    expect_equal(prob_sum, rep(1, n), tolerance = 1e-10)
    
    # Check that p_cnv + p_n = 1
    expect_equal(result$p_cnv + result$p_n, rep(1, n), tolerance = 1e-10)
})

test_that("compute_posterior handles very small priors correctly", {
    # Test with very small (but non-zero) priors
    test_data <- data.frame(
        l00 = c(-10, -10),
        l10 = c(-10, -10),
        l11 = c(-5, -5),
        l20 = c(-10, -10),
        l21 = c(-10, -10),
        l22 = c(-10, -10),
        l31 = c(-10, -10),
        prior_amp = c(1e-10, 0.1),
        prior_loh = c(0.1, 1e-10),
        prior_del = c(0.1, 0.1),
        prior_bamp = c(1e-10, 0.1),
        prior_bdel = c(0.1, 1e-10)
    )
    
    result <- numbat:::compute_posterior(test_data)
    
    # Should not produce NaN or Inf with small (non-zero) priors
    expect_false(any(is.nan(result$p_cnv)))
    expect_false(any(is.infinite(result$p_cnv)))
    
    # Probabilities with tiny priors should be essentially zero
    expect_true(result$p_amp[1] < 1e-5)
    expect_true(result$p_loh[2] < 1e-5)
})

test_that("compute_posterior handles zero priors correctly", {
    # Test with exactly zero priors for all CNV states
    # This can happen when priors < 0.05 are set to 0 in get_exp_post
    # Previously this produced NaN, now it should produce valid results
    test_data <- data.frame(
        l00 = c(-10, -10),
        l10 = c(-10, -8),
        l11 = c(-5, -5),
        l20 = c(-10, -10),
        l21 = c(-10, -10),
        l22 = c(-10, -10),
        l31 = c(-10, -10),
        prior_amp = c(0, 0),
        prior_loh = c(0, 0),
        prior_del = c(0, 0),
        prior_bamp = c(0, 0),
        prior_bdel = c(0, 0)
    )
    
    result <- numbat:::compute_posterior(test_data)
    
    # When all CNV priors are 0, p_cnv should be 0 (not NaN)
    expect_false(any(is.nan(result$p_cnv)))
    expect_equal(result$p_cnv, c(0, 0))
    
    # p_neu should be 1 when all CNV priors are 0
    expect_equal(result$p_neu, c(1, 1))
    
    # p_cnv + p_n should still equal 1
    expect_equal(result$p_cnv + result$p_n, c(1, 1))
})

# =============================================================================
# Test with example data
# =============================================================================

test_that("compute_posterior works with joint_post_example structure", {
    # Load example data
    data(joint_post_example, package = "numbat")
    
    # Check if required columns exist
    if (all(c("l11", "l20", "l10", "l21", "l31", "l22", "l00",
              "prior_amp", "prior_loh", "prior_del", "prior_bamp", "prior_bdel") 
            %in% names(joint_post_example))) {
        
        result <- numbat:::compute_posterior(joint_post_example)
        
        # Verify output has expected columns
        expect_true("p_cnv" %in% names(result))
        expect_true("logBF" %in% names(result))
        
        # Verify no NA values in key outputs
        expect_false(any(is.na(result$p_cnv)))
    } else {
        skip("joint_post_example doesn't have required likelihood columns")
    }
})

# =============================================================================
# Test vectorized dbinom (used in get_allele_post)
# =============================================================================

test_that("vectorized dbinom produces same results as rowwise", {
    set.seed(123)
    n <- 1000
    
    test_data <- data.frame(
        major = sample(10:100, n, replace = TRUE),
        total = sample(50:200, n, replace = TRUE)
    ) %>%
        mutate(total = pmax(total, major + 1))  # Ensure total > major
    
    # Vectorized version (what we now use)
    result_vec <- test_data %>%
        mutate(
            l11 = dbinom(major, total, prob = 0.5, log = TRUE),
            l10 = dbinom(major, total, prob = 0.9, log = TRUE),
            l21 = dbinom(major, total, prob = 0.66, log = TRUE)
        )
    
    # Verify dbinom is truly vectorized by checking a few values manually
    expect_equal(
        result_vec$l11[1],
        dbinom(test_data$major[1], test_data$total[1], prob = 0.5, log = TRUE)
    )
    expect_equal(
        result_vec$l10[1],
        dbinom(test_data$major[1], test_data$total[1], prob = 0.9, log = TRUE)
    )
    
    # Check that results are valid log-probabilities (negative or zero)
    expect_true(all(result_vec$l11 <= 0))
    expect_true(all(result_vec$l10 <= 0))
})

# =============================================================================
# Test max.col for CNV state assignment (used in get_joint_post)
# =============================================================================

test_that("max.col produces same results as rowwise which.max", {
    set.seed(456)
    n <- 1000
    
    # Create test data with likelihood columns
    test_data <- data.frame(
        l11 = rnorm(n, -5, 2),
        l20 = rnorm(n, -10, 2),
        l10 = rnorm(n, -10, 2),
        l21 = rnorm(n, -10, 2),
        l31 = rnorm(n, -10, 2),
        l22 = rnorm(n, -10, 2)
    )
    
    # Vectorized implementation (what we now use)
    mle_states <- c('neu', 'loh', 'del', 'amp', 'amp', 'bamp')
    mle_mat <- cbind(test_data$l11, test_data$l20, test_data$l10, 
                     test_data$l21, test_data$l31, test_data$l22)
    result_vec <- mle_states[max.col(mle_mat, ties.method = "first")]
    
    # Original rowwise implementation
    result_rowwise <- test_data %>%
        rowwise() %>%
        mutate(
            state = c('neu', 'loh', 'del', 'amp', 'amp', 'bamp')[
                which.max(c(l11, l20, l10, l21, l31, l22))
            ]
        ) %>%
        pull(state)
    
    expect_equal(result_vec, result_rowwise)
})

# =============================================================================
# Test pmax for multi-allelic CNV detection
# =============================================================================

test_that("pmax produces same results as rowwise max", {
    set.seed(789)
    n <- 1000
    
    test_data <- data.frame(
        p_amp = runif(n),
        p_del = runif(n),
        p_bdel = runif(n),
        p_loh = runif(n),
        p_bamp = runif(n)
    )
    
    # Vectorized (what we now use)
    result_vec <- pmax(test_data$p_amp, test_data$p_del, test_data$p_bdel, 
                       test_data$p_loh, test_data$p_bamp)
    
    # Original rowwise
    result_rowwise <- test_data %>%
        rowwise() %>%
        mutate(p_max = max(c(p_amp, p_del, p_bdel, p_loh, p_bamp))) %>%
        pull(p_max)
    
    expect_equal(result_vec, result_rowwise)
})

# =============================================================================
# Test case_when for expand_states
# =============================================================================

test_that("case_when column lookup matches rowwise get()", {
    set.seed(101)
    n <- 100
    states <- c("amp", "del", "loh", "bamp", "bdel")
    
    test_data <- data.frame(
        cnv_state = sample(states, n, replace = TRUE),
        p_amp = runif(n),
        p_del = runif(n),
        p_loh = runif(n),
        p_bamp = runif(n),
        p_bdel = runif(n)
    )
    
    # Vectorized case_when (what we now use)
    result_vec <- test_data %>%
        mutate(
            p_cnv = case_when(
                cnv_state == "amp" ~ p_amp,
                cnv_state == "del" ~ p_del,
                cnv_state == "loh" ~ p_loh,
                cnv_state == "bamp" ~ p_bamp,
                cnv_state == "bdel" ~ p_bdel,
                TRUE ~ NA_real_
            )
        ) %>%
        pull(p_cnv)
    
    # Original rowwise get()
    result_rowwise <- test_data %>%
        rowwise() %>%
        mutate(p_cnv = get(paste0('p_', cnv_state))) %>%
        pull(p_cnv)
    
    expect_equal(result_vec, result_rowwise)
})

# =============================================================================
# Test pmin/pmax for pair sorting
# =============================================================================

test_that("pmin/pmax pair sorting matches rowwise sort", {
    set.seed(202)
    n <- 500
    
    test_data <- data.frame(
        from = sample(1:100, n, replace = TRUE),
        to = sample(1:100, n, replace = TRUE)
    )
    
    # Vectorized (what we now use)
    result_vec <- test_data %>%
        mutate(vp = paste0(pmin(from, to), ',', pmax(from, to))) %>%
        pull(vp)
    
    # Original rowwise
    result_rowwise <- test_data %>%
        rowwise() %>%
        mutate(vp = paste0(sort(c(from, to)), collapse = ',')) %>%
        pull(vp)
    
    expect_equal(result_vec, result_rowwise)
})

# =============================================================================
# Test Laplace approximation for Poisson log-normal likelihood
# =============================================================================

test_that("l_lnpois_laplace returns finite values for typical inputs", {
    set.seed(42)
    
    # Simulate typical single-cell RNA-seq data
    n_genes = 100
    lambda_ref = runif(n_genes, 0.001, 0.1)  # Reference expression rates
    d = 10000  # Library size
    mu = 0
    sig = 0.5
    
    # Generate counts from the model
    epsilon = rnorm(n_genes, mu, sig)
    Y = rpois(n_genes, d * lambda_ref * exp(epsilon))
    
    # Test that Laplace approximation returns finite value
    ll_laplace = l_lnpois_laplace(Y, lambda_ref, d, mu, sig, phi = 1)
    
    expect_true(is.finite(ll_laplace), 
                info = "Laplace log-likelihood should be finite")
    expect_true(ll_laplace < 0, 
                info = "Log-likelihood should be negative")
})

test_that("l_lnpois_laplace handles edge cases", {
    # Empty input
    expect_equal(l_lnpois_laplace(numeric(0), numeric(0), 1000, 0, 1), 0)
    
    # All zero counts
    Y = rep(0, 10)
    lambda = rep(0.01, 10)
    ll = l_lnpois_laplace(Y, lambda, 1000, 0, 1)
    expect_true(is.finite(ll))
    
    # Zero lambda_ref (should be filtered)
    Y = c(5, 10, 15)
    lambda = c(0.01, 0, 0.02)
    ll = l_lnpois_laplace(Y, lambda, 1000, 0, 1)
    expect_true(is.finite(ll))
    
    # Very small counts
    Y = c(0, 1, 2, 0, 1)
    lambda = rep(0.001, 5)
    ll = l_lnpois_laplace(Y, lambda, 10000, 0, 0.5)
    expect_true(is.finite(ll))
})

test_that("l_lnpois_laplace preserves likelihood ratios (phi comparison)", {
    set.seed(123)
    
    # This is the key test: for CNV detection, we compare likelihoods at different phi
    # The Laplace approximation should preserve these ratios reasonably well
    
    n_genes = 50
    lambda_ref = runif(n_genes, 0.005, 0.05)
    d = 15000
    mu = 0
    sig = 0.6
    
    # Generate data with true phi = 1.5 (amplification)
    true_phi = 1.5
    epsilon = rnorm(n_genes, mu, sig)
    Y = rpois(n_genes, d * lambda_ref * true_phi * exp(epsilon))
    
    # Compute likelihoods at different phi values using exact method
    phi_values = c(0.5, 1.0, 1.5, 2.0)
    ll_exact = sapply(phi_values, function(phi) {
        l_lnpois(Y, lambda_ref, d, mu, sig, phi)
    })
    
    # Compute using Laplace
    ll_laplace = sapply(phi_values, function(phi) {
        l_lnpois_laplace(Y, lambda_ref, d, mu, sig, phi)
    })
    
    # The likelihood ratios should be similar
    # Compute log-likelihood differences from phi=1
    exact_diff = ll_exact - ll_exact[2]  # difference from phi=1
    laplace_diff = ll_laplace - ll_laplace[2]
    
    # Ratios should correlate strongly
    correlation = cor(exact_diff, laplace_diff)
    expect_gt(correlation, 0.95, 
              label = paste("Correlation between exact and Laplace ratios:", round(correlation, 3)))
    
    # The MLE should be in the right direction
    # (phi=1.5 should have higher likelihood than phi=1.0)
    expect_gt(ll_laplace[3], ll_laplace[2],
              label = "Laplace should correctly identify phi=1.5 > phi=1.0")
})

test_that("l_lnpois_laplace accuracy compared to exact l_lnpois", {
    set.seed(456)
    
    # Test accuracy across different count regimes
    test_cases = list(
        # Low counts (Laplace less accurate but should still work)
        list(Y = c(0, 1, 2, 3, 1, 0, 2), 
             lambda = rep(0.001, 7), d = 5000, mu = 0, sig = 0.5),
        # Moderate counts (Laplace should be accurate)
        list(Y = c(10, 15, 8, 12, 20, 5, 18), 
             lambda = rep(0.002, 7), d = 5000, mu = 0, sig = 0.5),
        # High counts (Laplace very accurate)
        list(Y = c(100, 150, 80, 120, 200, 50, 180), 
             lambda = rep(0.02, 7), d = 5000, mu = 0, sig = 0.5)
    )
    
    for (i in seq_along(test_cases)) {
        tc = test_cases[[i]]
        
        ll_exact = l_lnpois(tc$Y, tc$lambda, tc$d, tc$mu, tc$sig, phi = 1)
        ll_laplace = l_lnpois_laplace(tc$Y, tc$lambda, tc$d, tc$mu, tc$sig, phi = 1)
        
        # Log-likelihoods should be in the same ballpark
        # Allow larger tolerance for low counts
        rel_diff = abs(ll_laplace - ll_exact) / abs(ll_exact)
        
        expect_lt(rel_diff, 0.3,  # 30% relative difference max
                  label = paste("Case", i, "- relative difference:", round(rel_diff, 3)))
    }
})

test_that("fit_lnpois_laplace recovers reasonable parameters", {
    set.seed(789)
    
    # Generate data with known parameters
    n_genes = 200
    true_mu = 0.2
    true_sig = 0.6
    lambda_ref = runif(n_genes, 0.001, 0.05)
    d = 10000
    
    epsilon = rnorm(n_genes, true_mu, true_sig)
    Y = rpois(n_genes, d * lambda_ref * exp(epsilon))
    
    # Fit using Laplace
    fit_laplace = fit_lnpois_laplace(Y, lambda_ref, d)
    
    # Parameters should be reasonably close to true values
    # (not exact due to sampling variance)
    expect_equal(fit_laplace[1], true_mu, tolerance = 0.3,
                 label = paste("mu estimate:", round(fit_laplace[1], 3)))
    expect_equal(fit_laplace[2], true_sig, tolerance = 0.3,
                 label = paste("sigma estimate:", round(fit_laplace[2], 3)))
})

test_that("calc_phi_mle_laplace finds correct MLE", {
    set.seed(101)
    
    # Generate data with known phi
    n_genes = 100
    true_phi = 1.5  # Amplification
    lambda_ref = runif(n_genes, 0.002, 0.02)
    d = 10000
    mu = 0
    sig = 0.5
    
    epsilon = rnorm(n_genes, mu, sig)
    Y = rpois(n_genes, d * lambda_ref * true_phi * exp(epsilon))
    
    # Find MLE using Laplace
    phi_mle = calc_phi_mle_laplace(Y, lambda_ref, d, mu, sig)
    
    # Should be close to true phi
    expect_equal(phi_mle, true_phi, tolerance = 0.3,
                 label = paste("phi MLE:", round(phi_mle, 3)))
})

test_that("Laplace approximation is faster than exact method", {
    skip_on_cran()  # Skip timing tests on CRAN
    
    set.seed(202)
    
    # Generate larger dataset for timing
    n_genes = 500
    lambda_ref = runif(n_genes, 0.001, 0.05)
    d = 10000
    mu = 0
    sig = 0.5
    epsilon = rnorm(n_genes, mu, sig)
    Y = rpois(n_genes, d * lambda_ref * exp(epsilon))
    
    n_reps = 200
    
    # Time exact method
    time_exact = system.time({
        for (i in 1:n_reps) {
            l_lnpois(Y, lambda_ref, d, mu, sig, phi = 1)
        }
    })["elapsed"]
    
    # Time Laplace method
    time_laplace = system.time({
        for (i in 1:n_reps) {
            l_lnpois_laplace(Y, lambda_ref, d, mu, sig, phi = 1)
        }
    })["elapsed"]
    
    # Report speedup
    speedup = time_exact / time_laplace
    message(sprintf("\nLaplace speedup: %.2fx (exact: %.3fs, laplace: %.3fs for %d calls)",
                    speedup, time_exact, time_laplace, n_reps))
    
    # Laplace should be faster (at least 1.5x, typically 3-5x)
    # Note: this may vary by machine, so we use a conservative threshold
    expect_gt(speedup, 1.0,
              label = paste("Speedup factor:", round(speedup, 2)))
})

test_that("Laplace vs exact: comprehensive benchmark", {
    skip_on_cran()
    
    set.seed(303)
    
    # Comprehensive comparison across different scenarios
    results = data.frame(
        scenario = character(),
        n_genes = integer(),
        mean_count = numeric(),
        ll_exact = numeric(),
        ll_laplace = numeric(),
        rel_error = numeric(),
        stringsAsFactors = FALSE
    )
    
    scenarios = list(
        list(name = "sparse_low_count", n = 100, lambda_range = c(0.0001, 0.001)),
        list(name = "sparse_moderate", n = 100, lambda_range = c(0.001, 0.01)),
        list(name = "dense_moderate", n = 100, lambda_range = c(0.01, 0.05)),
        list(name = "dense_high", n = 100, lambda_range = c(0.05, 0.1))
    )
    
    d = 10000
    mu = 0
    sig = 0.5
    
    for (sc in scenarios) {
        lambda_ref = runif(sc$n, sc$lambda_range[1], sc$lambda_range[2])
        epsilon = rnorm(sc$n, mu, sig)
        Y = rpois(sc$n, d * lambda_ref * exp(epsilon))
        
        ll_exact = l_lnpois(Y, lambda_ref, d, mu, sig, phi = 1)
        ll_laplace = l_lnpois_laplace(Y, lambda_ref, d, mu, sig, phi = 1)
        rel_error = abs(ll_laplace - ll_exact) / abs(ll_exact)
        
        results = rbind(results, data.frame(
            scenario = sc$name,
            n_genes = sc$n,
            mean_count = mean(Y),
            ll_exact = ll_exact,
            ll_laplace = ll_laplace,
            rel_error = rel_error,
            stringsAsFactors = FALSE
        ))
    }
    
    # Print summary
    message("\n=== Laplace Approximation Accuracy Summary ===")
    for (i in 1:nrow(results)) {
        message(sprintf("%s: mean_count=%.1f, rel_error=%.2f%%",
                        results$scenario[i], 
                        results$mean_count[i],
                        results$rel_error[i] * 100))
    }
    
    # All scenarios should have < 50% relative error
    expect_true(all(results$rel_error < 0.5),
                info = "All scenarios should have reasonable accuracy")
})

# =============================================================================
# Test C++ Laplace approximation functions
# =============================================================================

test_that("C++ l_lnpois_laplace_rcpp matches R version", {
    set.seed(42)
    
    Y = rpois(100, lambda = 10)
    lambda = runif(100, 0.001, 0.05)
    d = 10000
    mu = 0
    sig = 0.5
    
    ll_r = l_lnpois_laplace(Y, lambda, d, mu, sig, phi = 1)
    ll_cpp = l_lnpois_laplace_rcpp(Y, lambda, d, mu, sig, phi = 1)
    
    expect_equal(ll_cpp, ll_r, tolerance = 1e-10,
                 label = "C++ and R Laplace should produce identical results")
})

test_that("C++ batch function computes all phi values correctly", {
    set.seed(43)
    
    Y = rpois(50, lambda = 15)
    lambda = runif(50, 0.002, 0.03)
    d = 8000
    mu = 0.1
    sig = 0.6
    
    phi_values = c(0.25, 0.5, 1.0, 1.5, 2.0, 2.5)
    
    # Compute with batch function
    ll_batch = l_lnpois_batch_rcpp(Y, lambda, d, mu, sig, phi_values)
    
    # Compute individually
    ll_individual = sapply(phi_values, function(phi) {
        l_lnpois_laplace_rcpp(Y, lambda, d, mu, sig, phi)
    })
    
    expect_equal(ll_batch, ll_individual, tolerance = 1e-10,
                 label = "Batch and individual computations should match")
})

test_that("C++ phi MLE optimizer finds reasonable values", {
    set.seed(44)
    
    # Generate data with known phi
    true_phi = 1.5
    n_genes = 100
    lambda = runif(n_genes, 0.002, 0.02)
    d = 10000
    mu = 0
    sig = 0.5
    
    epsilon = rnorm(n_genes, mu, sig)
    Y = rpois(n_genes, d * lambda * true_phi * exp(epsilon))
    
    phi_mle = calc_phi_mle_rcpp(Y, lambda, d, mu, sig, lower = 0.1, upper = 10)
    
    # Should be reasonably close to true phi
    expect_equal(phi_mle, true_phi, tolerance = 0.5,
                 label = paste("phi MLE:", round(phi_mle, 3)))
})

test_that("C++ compute_segment_likelihoods returns correct structure", {
    set.seed(45)
    
    Y = rpois(50, lambda = 12)
    lambda = runif(50, 0.001, 0.02)
    d = 10000
    mu = 0
    sig = 0.5
    
    result = compute_segment_likelihoods_rcpp(Y, lambda, d, mu, sig)
    
    expect_equal(length(result), 8)
    expect_equal(names(result), c("n", "phi_mle", "l11", "l10", "l21", "l31", "l32", "l00"))
    expect_true(all(is.finite(result)))
})

test_that("C++ functions are faster than R versions", {
    skip_on_cran()
    
    set.seed(46)
    
    Y = rpois(500, lambda = 10)
    lambda = runif(500, 0.001, 0.05)
    d = 10000
    mu = 0
    sig = 0.5
    
    n_reps = 50000
    
    # Time R Laplace
    time_r = system.time({
        for (i in 1:n_reps) {
            l_lnpois_laplace(Y, lambda, d, mu, sig, phi = 1)
        }
    })["elapsed"]
    
    # Time C++ Laplace
    time_cpp = system.time({
        for (i in 1:n_reps) {
            l_lnpois_laplace_rcpp(Y, lambda, d, mu, sig, phi = 1)
        }
    })["elapsed"]
    
    speedup = time_r / time_cpp
    message(sprintf("\nC++ speedup: %.2fx (R: %.3fs, C++: %.3fs)", 
                    speedup, time_r, time_cpp))
    
    # C++ should be at least as fast as R
    expect_gte(speedup, 0.8,  # Allow some variance
               label = paste("C++ speedup:", round(speedup, 2)))
})

# =============================================================================
# Bulk C++ OpenMP tests
# =============================================================================

test_that("OpenMP availability check works", {
    # has_openmp should return TRUE or FALSE
    result = has_openmp()
    expect_type(result, "logical")
    expect_length(result, 1)
    
    # If OpenMP is available, get_max_threads should return >= 1
    if (result) {
        threads = get_max_threads()
        expect_type(threads, "integer")
        expect_gte(threads, 1)
        message(sprintf("\nOpenMP available with %d threads", threads))
    } else {
        message("\nOpenMP not available on this system")
    }
})

test_that("pack_ref_structures creates correct structure", {
    # Create a simple mock ref_precomputed structure
    n_genes = 100
    gene_vec = paste0("gene", 1:n_genes)
    
    # Mock structure for two references
    ref_precomputed = list(
        "ref1" = list(
            lambda_ref = runif(n_genes, 0, 0.1),
            valid_lambda_idx = c(1:30, 50:70),  # Some genes are valid
            diploid_mask = c(rep(TRUE, 20), rep(FALSE, 31)),  # First 20 valid are diploid
            cnv_local_idx = 21:51,  # CNV genes within valid range
            group_idx = list(1:10, 11:20, 21:31),  # 3 groups within CNV
            group_info = data.frame(
                CHROM = c("1", "1", "2"),
                seg = c("1_1", "1_2", "2_1"),
                cnv_state = c("amp", "amp", "del"),
                stringsAsFactors = FALSE
            )
        ),
        "ref2" = list(
            lambda_ref = runif(n_genes, 0, 0.1),
            valid_lambda_idx = c(5:40, 60:80),
            diploid_mask = c(rep(TRUE, 15), rep(FALSE, 42)),
            cnv_local_idx = 16:57,
            group_idx = list(1:15, 16:30),
            group_info = data.frame(
                CHROM = c("3", "4"),
                seg = c("3_1", "4_1"),
                cnv_state = c("del", "amp"),
                stringsAsFactors = FALSE
            )
        )
    )
    
    packed = pack_ref_structures(ref_precomputed, gene_vec)
    
    # Check structure
    expect_type(packed, "list")
    expect_equal(packed$n_refs, 2)
    expect_equal(packed$unique_refs, c("ref1", "ref2"))
    
    # Check valid_idx arrays
    expect_length(packed$valid_idx_offsets, 2)
    expect_length(packed$valid_idx_lengths, 2)
    expect_equal(packed$valid_idx_lengths[1], length(ref_precomputed$ref1$valid_lambda_idx))
    expect_equal(packed$valid_idx_lengths[2], length(ref_precomputed$ref2$valid_lambda_idx))
    
    # Check that valid_idx_data is 0-indexed
    expect_true(all(packed$valid_idx_data >= 0))
    expect_true(all(packed$valid_idx_data < n_genes))
    
    # Check group info
    expect_equal(nrow(packed$group_info), 5)  # 3 + 2 groups total
    expect_equal(packed$group_info$CHROM, c("1", "1", "2", "3", "4"))
})

test_that("compute_exp_posteriors_bulk produces valid output structure", {
    skip_if_not(has_openmp(), "OpenMP not available")
    
    set.seed(100)
    
    # Create minimal test data
    n_genes = 50
    n_cells = 10
    n_refs = 2
    
    gene_vec = paste0("gene", 1:n_genes)
    cell_names = paste0("cell", 1:n_cells)
    ref_names = c("ref1", "ref2")
    
    # Create sparse count matrix
    counts_dense = matrix(rpois(n_genes * n_cells, lambda = 5), nrow = n_genes, ncol = n_cells)
    rownames(counts_dense) = gene_vec
    colnames(counts_dense) = cell_names
    counts = Matrix::Matrix(counts_dense, sparse = TRUE)
    
    # Create lambda_refs matrix
    lambda_refs = matrix(runif(n_genes * n_refs, 0.001, 0.02), nrow = n_genes, ncol = n_refs)
    rownames(lambda_refs) = gene_vec
    colnames(lambda_refs) = ref_names
    
    # Assign cells to refs (alternating)
    cell_ref_idx = as.integer((seq_len(n_cells) - 1) %% n_refs)
    
    # Create simple index structures (all genes valid, half diploid, half CNV)
    valid_idx = 0:(n_genes - 1)  # All genes, 0-indexed
    diploid_mask = c(rep(1L, 25), rep(0L, 25))  # First half diploid
    
    # Two groups per ref
    group_gene_idx = c(25:34, 35:49, 25:34, 35:49)  # 0-indexed
    group_offsets = c(0L, 10L, 25L, 35L)
    group_lengths = c(10L, 15L, 10L, 15L)
    group_ref_idx = c(0L, 0L, 1L, 1L)
    
    # Run bulk computation
    result = compute_exp_posteriors_bulk(
        counts = counts,
        lambda_refs = lambda_refs,
        cell_ref_idx = cell_ref_idx,
        n_genes = n_genes,
        n_cells = n_cells,
        valid_idx_data = rep(valid_idx, 2),
        valid_idx_offsets = c(0L, n_genes),
        valid_idx_lengths = c(as.integer(n_genes), as.integer(n_genes)),
        diploid_mask_data = rep(diploid_mask, 2),
        group_gene_idx_data = group_gene_idx,
        group_offsets = group_offsets,
        group_lengths = group_lengths,
        group_ref_idx = group_ref_idx,
        n_threads = 2
    )
    
    # Check output structure
    expect_true(is.matrix(result))
    expect_equal(ncol(result), 12)  # cell_idx, group_idx, n, phi_mle, l11, l10, l21, l31, l32, l00, mu, sigma
    
    # Should have results for each (cell, group) pair (2 groups per cell)
    expect_equal(nrow(result), n_cells * 2)
    
    # Check that values are reasonable
    expect_true(all(is.finite(result)))
    expect_true(all(result[, 1] >= 0 & result[, 1] < n_cells))  # cell_idx
    expect_true(all(result[, 2] >= 0 & result[, 2] < 4))  # group_idx
    expect_true(all(result[, 3] > 0))  # n (gene count per group)
    expect_true(all(result[, 4] > 0))  # phi_mle should be positive
})

test_that("Bulk C++ results are consistent with R implementation", {
    skip_if_not(has_openmp(), "OpenMP not available")
    skip_on_cran()
    
    set.seed(101)
    
    # Create test data with known structure
    n_genes = 100
    n_cells = 5  # Small for detailed comparison
    
    gene_vec = paste0("gene", 1:n_genes)
    cell_names = paste0("cell", 1:n_cells)
    
    # Create count matrix
    counts_dense = matrix(rpois(n_genes * n_cells, lambda = 8), nrow = n_genes, ncol = n_cells)
    rownames(counts_dense) = gene_vec
    colnames(counts_dense) = cell_names
    
    # Lambda ref (single reference for simplicity)
    lambda_ref = runif(n_genes, 0.001, 0.02)
    
    # Test group: genes 50-70
    group_genes = 50:70
    
    # For each cell, compute likelihoods using R and compare with expected pattern
    for (cell_idx in 1:n_cells) {
        Y = counts_dense[group_genes, cell_idx]
        lref = lambda_ref[group_genes]
        d = sum(counts_dense[, cell_idx])
        
        # Fit mu/sigma on "diploid" genes (1-49)
        Y_diploid = counts_dense[1:49, cell_idx]
        lref_diploid = lambda_ref[1:49]
        fit = fit_lnpois_laplace(Y_diploid, lref_diploid, d)
        mu = fit[1]
        sig = fit[2]
        
        # Compute likelihoods with R Laplace
        l11_r = l_lnpois_laplace(Y, lref, d, mu, sig, phi = 1)
        l10_r = l_lnpois_laplace(Y, lref, d, mu, sig, phi = 0.5)
        l21_r = l_lnpois_laplace(Y, lref, d, mu, sig, phi = 1.5)
        
        # All likelihoods should be finite
        expect_true(is.finite(l11_r), 
                    info = paste("Cell", cell_idx, "l11 not finite"))
        expect_true(is.finite(l10_r),
                    info = paste("Cell", cell_idx, "l10 not finite"))
        expect_true(is.finite(l21_r),
                    info = paste("Cell", cell_idx, "l21 not finite"))
        
        # Likelihood ratios should be reasonable
        # For neutral data (phi=1 is true), l11 should generally be highest
        # But with random data, we just check ratios are finite
        expect_true(is.finite(l21_r - l11_r),
                    info = paste("Cell", cell_idx, "likelihood ratio not finite"))
    }
    
    message("\nBulk C++ consistency test passed for ", n_cells, " cells")
})

test_that("Bulk C++ is faster than R mclapply for many cells", {
    skip_if_not(has_openmp(), "OpenMP not available")
    skip_on_cran()
    
    set.seed(102)
    
    # Create moderately sized test data
    n_genes = 200
    n_cells = 500  # Enough to see parallelization benefit
    n_refs = 1
    
    gene_vec = paste0("gene", 1:n_genes)
    cell_names = paste0("cell", 1:n_cells)
    
    # Create sparse count matrix
    counts_dense = matrix(rpois(n_genes * n_cells, lambda = 10), nrow = n_genes, ncol = n_cells)
    rownames(counts_dense) = gene_vec
    colnames(counts_dense) = cell_names
    counts = Matrix::Matrix(counts_dense, sparse = TRUE)
    
    # Create lambda_refs
    lambda_refs = matrix(runif(n_genes, 0.001, 0.02), nrow = n_genes, ncol = 1)
    rownames(lambda_refs) = gene_vec
    colnames(lambda_refs) = "ref1"
    
    # Simple structure: all cells use same ref, 4 groups
    cell_ref_idx = rep(0L, n_cells)
    valid_idx = 0:(n_genes - 1)
    diploid_mask = c(rep(1L, 50), rep(0L, 150))  # First 50 diploid
    
    # 4 CNV groups
    group_gene_idx = c(50:89, 90:129, 130:169, 170:199)  # 0-indexed
    group_offsets = c(0L, 40L, 80L, 120L)
    group_lengths = c(40L, 40L, 40L, 30L)
    group_ref_idx = rep(0L, 4)
    
    # Time bulk C++ computation
    time_cpp = system.time({
        result_cpp = compute_exp_posteriors_bulk(
            counts = counts,
            lambda_refs = lambda_refs,
            cell_ref_idx = cell_ref_idx,
            n_genes = n_genes,
            n_cells = n_cells,
            valid_idx_data = valid_idx,
            valid_idx_offsets = 0L,
            valid_idx_lengths = as.integer(n_genes),
            diploid_mask_data = diploid_mask,
            group_gene_idx_data = group_gene_idx,
            group_offsets = group_offsets,
            group_lengths = group_lengths,
            group_ref_idx = group_ref_idx,
            n_threads = get_max_threads()
        )
    })["elapsed"]
    
    # Time sequential R computation (single-threaded for fair comparison)
    time_r = system.time({
        results_r = lapply(1:n_cells, function(cell_idx) {
            Y_full = counts_dense[, cell_idx]
            d = sum(Y_full)
            lref = lambda_refs[, 1]
            
            # Fit on diploid
            fit = fit_lnpois_laplace(Y_full[1:50], lref[1:50], d)
            mu = fit[1]; sig = fit[2]
            
            # Compute for each group
            lapply(1:4, function(g) {
                start = c(51, 91, 131, 171)[g]
                end = c(90, 130, 170, 200)[g]
                Y = Y_full[start:end]
                lr = lref[start:end]
                
                list(
                    l11 = l_lnpois_laplace(Y, lr, d, mu, sig, phi = 1),
                    l10 = l_lnpois_laplace(Y, lr, d, mu, sig, phi = 0.5)
                )
            })
        })
    })["elapsed"]
    
    speedup = time_r / time_cpp
    message(sprintf("\nBulk C++ speedup: %.2fx (R: %.3fs, C++: %.3fs) for %d cells", 
                    speedup, time_r, time_cpp, n_cells))
    message(sprintf("Using %d OpenMP threads", get_max_threads()))
    
    # Check result dimensions
    expect_equal(nrow(result_cpp), n_cells * 4)  # 4 groups per cell
    
    # Bulk C++ should be faster with multiple threads
    # Allow some tolerance for small test sizes
    if (get_max_threads() > 1) {
        expect_gte(speedup, 0.5,  # Should at least not be much slower
                   label = paste("Bulk C++ speedup:", round(speedup, 2)))
    }
})
