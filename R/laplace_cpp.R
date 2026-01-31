# R wrappers for C++ Laplace approximation functions
# These provide the same interface as the pure R versions but use optimized C++ code

#' Laplace approximation for Poisson log-normal log-likelihood (C++ version)
#' 
#' Fast C++ implementation of the Laplace approximation. Provides ~3-5x speedup
#' over the pure R version with identical results.
#' 
#' @param Y integer vector of observed counts
#' @param lambda numeric vector of reference expression rates
#' @param d numeric total library size
#' @param mu numeric mean of log-normal latent variable
#' @param sig numeric standard deviation of log-normal latent variable  
#' @param phi numeric fold-change multiplier (default 1)
#' @return numeric total log-likelihood
#' @keywords internal
#' @export
l_lnpois_laplace_rcpp = function(Y, lambda, d, mu, sig, phi = 1) {
    # Filter valid observations in R (handles NA)
    valid = !is.na(Y) & lambda > 0
    if (!any(valid)) return(0)
    
    l_lnpois_laplace_cpp(
        as.numeric(Y[valid]), 
        as.numeric(lambda[valid]), 
        as.numeric(d), 
        as.numeric(mu), 
        as.numeric(sig), 
        as.numeric(phi)
    )
}

#' Compute likelihoods for multiple phi values in batch (C++ version)
#' 
#' Computes likelihoods for all specified phi values in a single pass through the data.
#' Much faster than calling l_lnpois_laplace separately for each phi.
#' 
#' @param Y integer vector of observed counts
#' @param lambda numeric vector of reference expression rates
#' @param d numeric total library size
#' @param mu numeric mean of log-normal
#' @param sig numeric standard deviation of log-normal
#' @param phi_values numeric vector of phi values to evaluate
#' @return numeric vector of log-likelihoods (one per phi value)
#' @keywords internal
#' @export
l_lnpois_batch_rcpp = function(Y, lambda, d, mu, sig, phi_values) {
    valid = !is.na(Y) & lambda > 0
    if (!any(valid)) return(rep(0, length(phi_values)))
    
    l_lnpois_laplace_batch_cpp(
        as.numeric(Y[valid]),
        as.numeric(lambda[valid]),
        as.numeric(d),
        as.numeric(mu),
        as.numeric(sig),
        as.numeric(phi_values)
    )
}

#' Fit Poisson log-normal parameters using Laplace approximation (C++ version)
#' 
#' @param Y_obs integer vector of observed counts
#' @param lambda_ref numeric vector of reference expression rates
#' @param d numeric total library size
#' @return numeric vector c(mu, sigma)
#' @keywords internal
#' @export
fit_lnpois_rcpp = function(Y_obs, lambda_ref, d) {
    valid = !is.na(Y_obs) & lambda_ref > 0
    if (!any(valid)) return(c(0, 1))
    
    fit_lnpois_laplace_cpp(
        as.numeric(Y_obs[valid]),
        as.numeric(lambda_ref[valid]),
        as.numeric(d)
    )
}

#' Calculate MLE of phi using Laplace approximation (C++ version)
#' 
#' @param Y_obs integer vector of observed counts
#' @param lambda_ref numeric vector of reference expression rates
#' @param d numeric total library size
#' @param mu numeric mean of log-normal
#' @param sig numeric standard deviation of log-normal
#' @param lower numeric lower bound for phi
#' @param upper numeric upper bound for phi
#' @return numeric MLE of phi
#' @keywords internal
#' @export
calc_phi_mle_rcpp = function(Y_obs, lambda_ref, d, mu, sig, lower = 0.1, upper = 10) {
    valid = !is.na(Y_obs) & lambda_ref > 0
    if (!any(valid)) return(1)
    
    optimize_phi_cpp(
        as.numeric(Y_obs[valid]),
        as.numeric(lambda_ref[valid]),
        as.numeric(d),
        as.numeric(mu),
        as.numeric(sig),
        as.numeric(lower),
        as.numeric(upper)
    )
}

#' Compute all likelihoods for a segment (C++ version)
#' 
#' Single function that computes n, phi_mle, and all 6 likelihoods
#' in one optimized call. This is the fastest option for per-segment computation.
#' 
#' @param Y integer vector of observed counts
#' @param lambda numeric vector of reference expression rates
#' @param d numeric total library size
#' @param mu numeric mean of log-normal
#' @param sig numeric standard deviation of log-normal
#' @return named numeric vector with n, phi_mle, l11, l10, l21, l31, l32, l00
#' @keywords internal
#' @export
compute_segment_likelihoods_rcpp = function(Y, lambda, d, mu, sig) {
    valid = !is.na(Y) & lambda > 0
    if (!any(valid)) {
        return(c(n = 0, phi_mle = 1, l11 = 0, l10 = 0, l21 = 0, l31 = 0, l32 = 0, l00 = 0))
    }
    
    result = compute_segment_likelihoods_cpp(
        as.numeric(Y[valid]),
        as.numeric(lambda[valid]),
        as.numeric(d),
        as.numeric(mu),
        as.numeric(sig)
    )
    
    names(result) = c("n", "phi_mle", "l11", "l10", "l21", "l31", "l32", "l00")
    result
}

