// Bulk expression posterior computation with OpenMP parallelization
// Moves all data to C++ once, computes in parallel, returns results in bulk

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(openmp)]]
#include <RcppArmadillo.h>
#ifdef _OPENMP
#include <omp.h>
#endif
#include <cmath>
#include <algorithm>
#include <vector>

using namespace Rcpp;
using namespace arma;

// ============================================================================
// Internal helper functions (not exported)
// ============================================================================

// Laplace approximation for log-likelihood of a single gene
// NOTE: Uses std::lgamma instead of Rf_lgammafn for thread safety!
inline double laplace_single_gene(double y, double rate, double mu, double sig2,
                                   double prior_norm, int n_iter = 5) {
    if (rate <= 0) return 0.0;
    
    double log_rate = std::log(rate);
    
    // Initial guess for epsilon
    double eps = (y > 0) ? std::log(std::max(y, 0.5) / rate) : mu;
    
    // Newton-Raphson to find mode
    for (int iter = 0; iter < n_iter; iter++) {
        double exp_eps = std::exp(eps);
        double f_prime = y - rate * exp_eps - (eps - mu) / sig2;
        double f_double_prime = -rate * exp_eps - 1.0 / sig2;
        double step = std::max(std::min(f_prime / f_double_prime, 2.0), -2.0);
        eps = eps - step;
    }
    
    // Compute log-likelihood at mode
    double exp_eps = std::exp(eps);
    double f_at_mode = y * log_rate + y * eps - rate * exp_eps - 
                       (eps - mu) * (eps - mu) / (2.0 * sig2);
    
    // Laplace correction
    double abs_f_double_prime = rate * exp_eps + 1.0 / sig2;
    double laplace_correction = 0.5 * (std::log(2.0 * M_PI) - std::log(abs_f_double_prime));
    
    // Factorial term - use std::lgamma for thread safety (not Rf_lgammafn!)
    double factorial_term = -std::lgamma(y + 1.0);
    
    return f_at_mode + laplace_correction + prior_norm + factorial_term;
}

// Compute log-likelihood for a vector of genes at a given phi
double compute_ll_internal(const std::vector<double>& Y, 
                           const std::vector<double>& lambda,
                           double d, double mu, double sig, double phi) {
    int n = Y.size();
    if (n == 0) return 0.0;
    
    double sig2 = sig * sig;
    double prior_norm = -0.5 * std::log(2.0 * M_PI * sig2);
    double ll_total = 0.0;
    
    for (int i = 0; i < n; i++) {
        double rate = d * lambda[i] * phi;
        ll_total += laplace_single_gene(Y[i], rate, mu, sig2, prior_norm);
    }
    
    return ll_total;
}

// Golden section search for phi MLE
double optimize_phi_internal(const std::vector<double>& Y,
                             const std::vector<double>& lambda,
                             double d, double mu, double sig,
                             double lower = 0.1, double upper = 10.0,
                             double tol = 1e-4) {
    const double golden_ratio = 0.618033988749895;
    
    double a = lower;
    double b = upper;
    double c = b - golden_ratio * (b - a);
    double dd = a + golden_ratio * (b - a);
    
    double fc = -compute_ll_internal(Y, lambda, d, mu, sig, c);
    double fd = -compute_ll_internal(Y, lambda, d, mu, sig, dd);
    
    while (std::abs(b - a) > tol) {
        if (fc < fd) {
            b = dd;
            dd = c;
            fd = fc;
            c = b - golden_ratio * (b - a);
            fc = -compute_ll_internal(Y, lambda, d, mu, sig, c);
        } else {
            a = c;
            c = dd;
            fc = fd;
            dd = a + golden_ratio * (b - a);
            fd = -compute_ll_internal(Y, lambda, d, mu, sig, dd);
        }
    }
    
    return (a + b) / 2.0;
}

// Fit mu and sigma on diploid genes
void fit_mu_sigma_internal(const std::vector<double>& Y,
                           const std::vector<double>& lambda,
                           double d, double& mu, double& sig,
                           int max_iter = 50, double tol = 1e-4) {
    int n = Y.size();
    if (n == 0) {
        mu = 0.0;
        sig = 1.0;
        return;
    }
    
    mu = 0.0;
    sig = 1.0;
    
    for (int iter = 0; iter < max_iter; iter++) {
        double prev_mu = mu;
        double prev_sig = sig;
        
        // Optimize mu
        double best_mu = mu;
        double best_ll = -compute_ll_internal(Y, lambda, d, mu, sig, 1.0);
        for (double delta = -1.0; delta <= 1.0; delta += 0.1) {
            double test_mu = mu + delta;
            double ll = -compute_ll_internal(Y, lambda, d, test_mu, sig, 1.0);
            if (ll < best_ll) {
                best_ll = ll;
                best_mu = test_mu;
            }
        }
        mu = best_mu;
        
        // Optimize sigma
        double best_sig = sig;
        best_ll = -compute_ll_internal(Y, lambda, d, mu, sig, 1.0);
        for (double test_sig = 0.1; test_sig <= 3.0; test_sig += 0.1) {
            double ll = -compute_ll_internal(Y, lambda, d, mu, test_sig, 1.0);
            if (ll < best_ll) {
                best_ll = ll;
                best_sig = test_sig;
            }
        }
        sig = best_sig;
        
        if (std::abs(mu - prev_mu) < tol && std::abs(sig - prev_sig) < tol) {
            break;
        }
    }
}

// ============================================================================
// Main bulk computation function
// ============================================================================

//' Compute expression posteriors for all cells in bulk
//' 
//' @param counts Sparse count matrix (genes x cells) in dgCMatrix format
//' @param lambda_refs Dense matrix of reference lambdas (genes x refs)
//' @param cell_ref_idx Integer vector mapping each cell to its reference (0-indexed)
//' @param n_genes Number of genes
//' @param n_cells Number of cells
//' @param valid_idx_data Flattened valid gene indices for all refs
//' @param valid_idx_offsets Start offset for each ref in valid_idx_data
//' @param valid_idx_lengths Length of valid indices for each ref
//' @param diploid_mask_data Flattened diploid mask (0/1) for all refs
//' @param group_gene_idx_data Flattened gene indices for all groups
//' @param group_offsets Start offset for each group in group_gene_idx_data
//' @param group_lengths Length of each group
//' @param group_ref_idx Which ref each group belongs to
//' @param n_threads Number of OpenMP threads
//' @return Matrix with rows = (cell, group) pairs and columns for results
// [[Rcpp::export]]
arma::mat compute_exp_posteriors_bulk(
    const arma::sp_mat& counts,
    const arma::mat& lambda_refs,
    const arma::ivec& cell_ref_idx,
    int n_genes,
    int n_cells,
    const arma::ivec& valid_idx_data,
    const arma::ivec& valid_idx_offsets,
    const arma::ivec& valid_idx_lengths,
    const arma::ivec& diploid_mask_data,
    const arma::ivec& group_gene_idx_data,
    const arma::ivec& group_offsets,
    const arma::ivec& group_lengths,
    const arma::ivec& group_ref_idx,
    int n_threads
) {
    int n_groups = group_offsets.n_elem;
    
    // Pre-compute total cells per ref for thread-local work estimation
    // Not critical, but useful for debugging
    
    // Set number of threads
    #ifdef _OPENMP
    if (n_threads > 0) {
        omp_set_num_threads(n_threads);
    }
    #endif
    
    // Estimate max results: each cell can have at most n_groups results
    // We'll use thread-local storage and combine later
    
    // Count groups per ref
    int n_refs = lambda_refs.n_cols;
    std::vector<int> groups_per_ref(n_refs, 0);
    for (int g = 0; g < n_groups; g++) {
        int ref = group_ref_idx[g];
        if (ref >= 0 && ref < n_refs) {
            groups_per_ref[ref]++;
        }
    }
    
    // Find first group index for each ref
    std::vector<int> first_group_of_ref(n_refs, -1);
    for (int g = 0; g < n_groups; g++) {
        int ref = group_ref_idx[g];
        if (ref >= 0 && ref < n_refs && first_group_of_ref[ref] < 0) {
            first_group_of_ref[ref] = g;
        }
    }
    
    // Pre-allocate result storage
    // Each result row: cell_idx, group_idx, n, phi_mle, l11, l10, l21, l31, l32, l00, mu, sigma
    const int n_result_cols = 12;
    
    // Thread-local result storage
    int max_threads = 1;
    #ifdef _OPENMP
    max_threads = omp_get_max_threads();
    #endif
    
    std::vector<std::vector<double>> thread_results(max_threads);
    
    // PRE-EXTRACT sparse matrix data BEFORE OpenMP region for thread safety
    // Armadillo sparse column iteration may not be fully thread-safe
    std::vector<std::vector<std::pair<int, double>>> cell_sparse_data(n_cells);
    for (int cell = 0; cell < n_cells; cell++) {
        for (arma::sp_mat::const_col_iterator it = counts.begin_col(cell);
             it != counts.end_col(cell); ++it) {
            cell_sparse_data[cell].push_back(std::make_pair((int)it.row(), (double)(*it)));
        }
    }
    
    // Parallel loop over cells
    #ifdef _OPENMP
    #pragma omp parallel
    #endif
    {
        int thread_id = 0;
        #ifdef _OPENMP
        thread_id = omp_get_thread_num();
        #endif
        
        // Local buffer for this thread
        std::vector<double>& local_results = thread_results[thread_id];
        local_results.reserve(n_cells / max_threads * 20 * n_result_cols);  // Estimate
        
        // Temporary vectors for gene data (reused per cell)
        std::vector<double> cell_counts(n_genes);
        std::vector<double> Y_valid, lambda_valid;
        std::vector<double> Y_diploid, lambda_diploid;
        std::vector<double> Y_group, lambda_group;
        
        Y_valid.reserve(n_genes);
        lambda_valid.reserve(n_genes);
        Y_diploid.reserve(n_genes);
        lambda_diploid.reserve(n_genes);
        Y_group.reserve(1000);  // Typical segment size
        lambda_group.reserve(1000);
        
        #ifdef _OPENMP
        #pragma omp for schedule(dynamic, 100)
        #endif
        for (int cell = 0; cell < n_cells; cell++) {
            int ref = cell_ref_idx[cell];
            if (ref < 0 || ref >= n_refs) continue;
            
            // Check if this ref has any groups
            if (groups_per_ref[ref] == 0) continue;
            
            // Get valid index info for this ref
            int valid_offset = valid_idx_offsets[ref];
            int valid_len = valid_idx_lengths[ref];
            if (valid_len == 0) continue;
            
            // Reset cell_counts to zero
            std::fill(cell_counts.begin(), cell_counts.end(), 0.0);
            
            // Use pre-extracted sparse data (thread-safe)
            const std::vector<std::pair<int, double>>& sparse_entries = cell_sparse_data[cell];
            for (size_t i = 0; i < sparse_entries.size(); i++) {
                cell_counts[sparse_entries[i].first] = sparse_entries[i].second;
            }
            
            // Compute depth (total counts)
            double depth = 0.0;
            for (int i = 0; i < n_genes; i++) {
                depth += cell_counts[i];
            }
            if (depth == 0) continue;
            
            // Get lambda_ref for this reference
            const double* lambda_ref_ptr = lambda_refs.colptr(ref);
            
            // Build Y_valid and lambda_valid (genes where lambda > 0 and Y is not NA)
            Y_valid.clear();
            lambda_valid.clear();
            
            // Also track indices for mapping
            std::vector<int> valid_to_original(valid_len);
            
            int diploid_offset = valid_offset;  // diploid_mask has same layout as valid_idx
            
            for (int i = 0; i < valid_len; i++) {
                int gene_idx = valid_idx_data[valid_offset + i];
                if (gene_idx < 0 || gene_idx >= n_genes) continue;
                
                double y = cell_counts[gene_idx];
                double lam = lambda_ref_ptr[gene_idx];
                
                // Skip if lambda <= 0 (already filtered in valid_idx, but double-check)
                if (lam <= 0) continue;
                
                // In R, we check for NA; here we assume no NA in counts
                Y_valid.push_back(y);
                lambda_valid.push_back(lam);
                valid_to_original[Y_valid.size() - 1] = i;  // Map back to valid_idx position
            }
            
            if (Y_valid.empty()) continue;
            
            // Build diploid subset for mu/sigma fitting
            Y_diploid.clear();
            lambda_diploid.clear();
            
            for (size_t i = 0; i < Y_valid.size(); i++) {
                int orig_pos = valid_to_original[i];
                if (diploid_mask_data[diploid_offset + orig_pos] != 0) {
                    Y_diploid.push_back(Y_valid[i]);
                    lambda_diploid.push_back(lambda_valid[i]);
                }
            }
            
            // Fit mu and sigma on diploid genes
            double mu = 0.0, sig = 1.0;
            if (!Y_diploid.empty()) {
                fit_mu_sigma_internal(Y_diploid, lambda_diploid, depth, mu, sig);
            }
            
            // Process each group belonging to this ref
            int first_group = first_group_of_ref[ref];
            if (first_group < 0) continue;
            
            for (int g = first_group; g < n_groups && group_ref_idx[g] == ref; g++) {
                int group_offset = group_offsets[g];
                int group_len = group_lengths[g];
                
                if (group_len == 0) continue;
                
                // Extract Y and lambda for this group
                Y_group.clear();
                lambda_group.clear();
                
                for (int i = 0; i < group_len; i++) {
                    int gene_idx = group_gene_idx_data[group_offset + i];
                    if (gene_idx < 0 || gene_idx >= n_genes) continue;
                    
                    double y = cell_counts[gene_idx];
                    double lam = lambda_ref_ptr[gene_idx];
                    
                    if (lam > 0) {
                        Y_group.push_back(y);
                        lambda_group.push_back(lam);
                    }
                }
                
                if (Y_group.empty()) continue;
                
                // Compute phi MLE
                double phi_mle = optimize_phi_internal(Y_group, lambda_group, depth, mu, sig);
                
                // Compute likelihoods for fixed phi values
                double l11 = compute_ll_internal(Y_group, lambda_group, depth, mu, sig, 1.0);
                double l10 = compute_ll_internal(Y_group, lambda_group, depth, mu, sig, 0.5);
                double l21 = compute_ll_internal(Y_group, lambda_group, depth, mu, sig, 1.5);
                double l31 = compute_ll_internal(Y_group, lambda_group, depth, mu, sig, 2.0);
                double l32 = compute_ll_internal(Y_group, lambda_group, depth, mu, sig, 2.5);
                double l00 = compute_ll_internal(Y_group, lambda_group, depth, mu, sig, 0.25);
                
                // Store result
                local_results.push_back((double)cell);
                local_results.push_back((double)g);
                local_results.push_back((double)Y_group.size());
                local_results.push_back(phi_mle);
                local_results.push_back(l11);
                local_results.push_back(l10);
                local_results.push_back(l21);
                local_results.push_back(l31);
                local_results.push_back(l32);
                local_results.push_back(l00);
                local_results.push_back(mu);
                local_results.push_back(sig);
            }
        }
    }
    
    // Combine thread-local results
    size_t total_results = 0;
    for (int t = 0; t < max_threads; t++) {
        total_results += thread_results[t].size() / n_result_cols;
    }
    
    if (total_results == 0) {
        return arma::mat(0, n_result_cols);
    }
    
    arma::mat result(total_results, n_result_cols);
    size_t row = 0;
    for (int t = 0; t < max_threads; t++) {
        size_t n_rows_t = thread_results[t].size() / n_result_cols;
        for (size_t i = 0; i < n_rows_t; i++) {
            for (int c = 0; c < n_result_cols; c++) {
                result(row, c) = thread_results[t][i * n_result_cols + c];
            }
            row++;
        }
    }
    
    return result;
}

//' Check if OpenMP is available
//' @return TRUE if OpenMP is available, FALSE otherwise
// [[Rcpp::export]]
bool has_openmp() {
    #ifdef _OPENMP
    return true;
    #else
    return false;
    #endif
}

//' Get maximum number of OpenMP threads
//' @return Maximum number of threads available
// [[Rcpp::export]]
int get_max_threads() {
    #ifdef _OPENMP
    return omp_get_max_threads();
    #else
    return 1;
    #endif
}
