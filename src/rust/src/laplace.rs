//! Laplace approximation for Poisson log-normal likelihood
//! 
//! This module provides efficient implementations of the Laplace approximation
//! for computing log-likelihoods of the Poisson log-normal model, used for
//! CNV detection in single-cell RNA-seq data.

use extendr_api::prelude::*;
use std::f64::consts::PI;

/// Log-gamma function (Rust implementation for thread safety)
#[inline]
fn lgamma(x: f64) -> f64 {
    // Use the Lanczos approximation for lgamma
    // This is thread-safe unlike R's Rf_lgammafn
    if x <= 0.0 {
        return f64::INFINITY;
    }
    
    // Coefficients for the Lanczos approximation
    const G: f64 = 7.0;
    const COEFFICIENTS: [f64; 9] = [
        0.99999999999980993,
        676.5203681218851,
        -1259.1392167224028,
        771.32342877765313,
        -176.61502916214059,
        12.507343278686905,
        -0.13857109526572012,
        9.9843695780195716e-6,
        1.5056327351493116e-7,
    ];
    
    let x = x - 1.0;
    let mut sum = COEFFICIENTS[0];
    for i in 1..9 {
        sum += COEFFICIENTS[i] / (x + i as f64);
    }
    
    let t = x + G + 0.5;
    0.5 * (2.0 * PI).ln() + (x + 0.5) * t.ln() - t + sum.ln()
}

/// Compute log-likelihood for a single gene using Laplace approximation
/// 
/// This is the core computation that's called millions of times.
/// Thread-safe with no allocations.
#[inline]
pub fn laplace_single_gene(
    y: f64,
    rate: f64,
    mu: f64,
    sig2: f64,
    prior_norm: f64,
    n_iter: usize,
) -> f64 {
    if rate <= 0.0 {
        return 0.0;
    }
    
    let log_rate = rate.ln();
    
    // Initial guess for epsilon
    let mut eps = if y > 0.0 {
        (y.max(0.5) / rate).ln()
    } else {
        mu
    };
    
    // Newton-Raphson to find mode
    for _ in 0..n_iter {
        let exp_eps = eps.exp();
        let f_prime = y - rate * exp_eps - (eps - mu) / sig2;
        let f_double_prime = -rate * exp_eps - 1.0 / sig2;
        let step = (f_prime / f_double_prime).clamp(-2.0, 2.0);
        eps -= step;
    }
    
    // Compute log-likelihood at mode
    let exp_eps = eps.exp();
    
    // f(eps*) = Y * log(rate) + Y * eps - rate * exp(eps) - (eps - mu)^2 / (2 * sig2)
    let f_at_mode = y * log_rate + y * eps - rate * exp_eps 
                    - (eps - mu) * (eps - mu) / (2.0 * sig2);
    
    // Laplace correction: 0.5 * log(2*pi / |f''|)
    let abs_f_double_prime = rate * exp_eps + 1.0 / sig2;
    let laplace_correction = 0.5 * ((2.0 * PI).ln() - abs_f_double_prime.ln());
    
    // Factorial term: -log(Y!)
    let factorial_term = -lgamma(y + 1.0);
    
    f_at_mode + laplace_correction + prior_norm + factorial_term
}

/// Compute log-likelihood for a vector of observations
/// 
/// Equivalent to R's l_lnpois_laplace function.
pub fn compute_ll(
    y: &[f64],
    lambda: &[f64],
    d: f64,
    mu: f64,
    sig: f64,
    phi: f64,
    n_iter: usize,
) -> f64 {
    let n = y.len();
    if n == 0 {
        return 0.0;
    }
    
    let sig2 = sig * sig;
    let prior_norm = -0.5 * (2.0 * PI * sig2).ln();
    let mut ll_total = 0.0;
    
    for i in 0..n {
        let lam = lambda[i];
        if lam <= 0.0 {
            continue;
        }
        let rate = d * lam * phi;
        ll_total += laplace_single_gene(y[i], rate, mu, sig2, prior_norm, n_iter);
    }
    
    ll_total
}

/// R-exported version of log-likelihood computation
/// @export
#[extendr]
pub fn l_lnpois_laplace_rust(
    y: &[f64],
    lambda: &[f64],
    d: f64,
    mu: f64,
    sig: f64,
    phi: f64,
    n_iter: i32,
) -> f64 {
    // Filter to valid observations (lambda > 0)
    let valid: Vec<(f64, f64)> = y.iter()
        .zip(lambda.iter())
        .filter(|(_, &l)| l > 0.0)
        .map(|(&yi, &li)| (yi, li))
        .collect();
    
    if valid.is_empty() {
        return 0.0;
    }
    
    let y_valid: Vec<f64> = valid.iter().map(|(yi, _)| *yi).collect();
    let lambda_valid: Vec<f64> = valid.iter().map(|(_, li)| *li).collect();
    
    compute_ll(&y_valid, &lambda_valid, d, mu, sig, phi, n_iter as usize)
}

/// Golden section search for 1D optimization
/// Used for finding phi MLE
pub fn golden_section_minimize<F>(f: F, mut a: f64, mut b: f64, tol: f64) -> f64
where
    F: Fn(f64) -> f64,
{
    const GOLDEN_RATIO: f64 = 0.618033988749895;
    
    let mut c = b - GOLDEN_RATIO * (b - a);
    let mut d = a + GOLDEN_RATIO * (b - a);
    
    let mut fc = f(c);
    let mut fd = f(d);
    
    while (b - a).abs() > tol {
        if fc < fd {
            b = d;
            d = c;
            fd = fc;
            c = b - GOLDEN_RATIO * (b - a);
            fc = f(c);
        } else {
            a = c;
            c = d;
            fc = fd;
            d = a + GOLDEN_RATIO * (b - a);
            fd = f(d);
        }
    }
    
    (a + b) / 2.0
}

/// Calculate MLE of phi using golden section search
/// @export
#[extendr]
pub fn calc_phi_mle_laplace_rust(
    y: &[f64],
    lambda: &[f64],
    d: f64,
    mu: f64,
    sig: f64,
    lower: f64,
    upper: f64,
) -> f64 {
    if y.is_empty() {
        return 1.0;
    }
    
    // Filter to valid observations
    let valid: Vec<(f64, f64)> = y.iter()
        .zip(lambda.iter())
        .filter(|(_, &l)| l > 0.0)
        .map(|(&yi, &li)| (yi, li))
        .collect();
    
    if valid.is_empty() {
        return 1.0;
    }
    
    let y_valid: Vec<f64> = valid.iter().map(|(yi, _)| *yi).collect();
    let lambda_valid: Vec<f64> = valid.iter().map(|(_, li)| *li).collect();
    
    // Minimize negative log-likelihood
    golden_section_minimize(
        |phi| -compute_ll(&y_valid, &lambda_valid, d, mu, sig, phi, 5),
        lower,
        upper,
        1e-4,
    )
}

/// Fit mu and sigma using coordinate descent optimization
/// @export
#[extendr]
pub fn fit_lnpois_laplace_rust(
    y: &[f64],
    lambda: &[f64],
    d: f64,
    start_mu: f64,
    start_sig: f64,
) -> Doubles {
    // Filter to valid observations
    let valid: Vec<(f64, f64)> = y.iter()
        .zip(lambda.iter())
        .filter(|(_, &l)| l > 0.0 && !l.is_nan())
        .map(|(&yi, &li)| (yi, li))
        .collect();
    
    if valid.is_empty() {
        return Doubles::from_values([0.0, 1.0]);
    }
    
    let y_valid: Vec<f64> = valid.iter().map(|(yi, _)| *yi).collect();
    let lambda_valid: Vec<f64> = valid.iter().map(|(_, li)| *li).collect();
    
    let mut mu = start_mu;
    let mut sig = start_sig;
    let tol = 1e-4;
    let max_iter = 50;
    
    for _ in 0..max_iter {
        let prev_mu = mu;
        let prev_sig = sig;
        
        // Optimize mu (grid search around current value)
        let mut best_mu = mu;
        let mut best_ll = f64::NEG_INFINITY;
        let mut delta = -1.0;
        while delta <= 1.0 {
            let test_mu = mu + delta;
            let ll = compute_ll(&y_valid, &lambda_valid, d, test_mu, sig, 1.0, 5);
            if ll > best_ll {
                best_ll = ll;
                best_mu = test_mu;
            }
            delta += 0.1;
        }
        mu = best_mu;
        
        // Optimize sigma (grid search in reasonable range)
        let mut best_sig = sig;
        best_ll = f64::NEG_INFINITY;
        let mut test_sig = 0.1;
        while test_sig <= 3.0 {
            let ll = compute_ll(&y_valid, &lambda_valid, d, mu, test_sig, 1.0, 5);
            if ll > best_ll {
                best_ll = ll;
                best_sig = test_sig;
            }
            test_sig += 0.1;
        }
        sig = best_sig;
        
        // Check convergence
        if (mu - prev_mu).abs() < tol && (sig - prev_sig).abs() < tol {
            break;
        }
    }
    
    Doubles::from_values([mu, sig])
}

extendr_module! {
    mod laplace;
    fn l_lnpois_laplace_rust;
    fn calc_phi_mle_laplace_rust;
    fn fit_lnpois_laplace_rust;
}
