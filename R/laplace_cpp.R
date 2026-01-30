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

# ============================================================================
# Bulk computation helper functions
# ============================================================================

#' Pack reference structures for bulk C++ computation
#' 
#' Converts the R list structures (ref_precomputed) into flat arrays 
#' suitable for efficient C++ access with minimal marshalling.
#' 
#' @param ref_precomputed List of precomputed reference structures from get_exp_post
#' @param gene_vec Character vector of gene names (for consistent ordering)
#' @return List with packed arrays for C++
#' @keywords internal
pack_ref_structures = function(ref_precomputed, gene_vec) {
    unique_refs = names(ref_precomputed)
    n_refs = length(unique_refs)
    n_genes = length(gene_vec)
    
    # Build flat arrays for valid_idx per ref
    valid_idx_list = list()
    diploid_mask_list = list()
    valid_idx_offsets = integer(n_refs)
    valid_idx_lengths = integer(n_refs)
    
    current_offset = 0L
    
    for (i in seq_along(unique_refs)) {
        ref = unique_refs[i]
        precomp = ref_precomputed[[ref]]
        
        # valid_lambda_idx is 1-indexed in R, convert to 0-indexed for C++
        valid_idx = precomp$valid_lambda_idx - 1L
        valid_idx_list[[i]] = valid_idx
        
        # diploid_mask is a logical vector over valid_lambda positions
        diploid_mask = as.integer(precomp$diploid_mask)
        diploid_mask_list[[i]] = diploid_mask
        
        valid_idx_offsets[i] = current_offset
        valid_idx_lengths[i] = length(valid_idx)
        current_offset = current_offset + length(valid_idx)
    }
    
    valid_idx_data = unlist(valid_idx_list)
    diploid_mask_data = unlist(diploid_mask_list)
    
    # Build flat arrays for group structures
    # Groups are per-ref, so we need to track which ref each group belongs to
    group_gene_idx_list = list()
    group_offsets = integer(0)
    group_lengths = integer(0)
    group_ref_idx = integer(0)
    group_info_list = list()
    
    current_group_offset = 0L
    
    for (i in seq_along(unique_refs)) {
        ref = unique_refs[i]
        precomp = ref_precomputed[[ref]]
        
        n_groups = length(precomp$group_idx)
        if (n_groups == 0) next
        
        for (g in seq_len(n_groups)) {
            # group_idx contains indices into cnv_local_idx
            # cnv_local_idx contains positions in valid_lambda space
            # We need to convert to absolute gene indices
            cnv_subset_idx = precomp$group_idx[[g]]
            gene_positions_in_valid = precomp$cnv_local_idx[cnv_subset_idx]
            # Convert from valid_lambda positions to absolute gene indices
            gene_indices = precomp$valid_lambda_idx[gene_positions_in_valid] - 1L  # 0-indexed
            
            group_gene_idx_list[[length(group_gene_idx_list) + 1]] = gene_indices
            group_offsets = c(group_offsets, current_group_offset)
            group_lengths = c(group_lengths, length(gene_indices))
            group_ref_idx = c(group_ref_idx, i - 1L)  # 0-indexed ref
            
            # Store group info
            group_info_list[[length(group_info_list) + 1]] = data.frame(
                ref_idx = i - 1L,
                group_idx_in_ref = g - 1L,
                CHROM = precomp$group_info$CHROM[g],
                seg = precomp$group_info$seg[g],
                cnv_state = precomp$group_info$cnv_state[g],
                stringsAsFactors = FALSE
            )
            
            current_group_offset = current_group_offset + length(gene_indices)
        }
    }
    
    group_gene_idx_data = if (length(group_gene_idx_list) > 0) {
        unlist(group_gene_idx_list)
    } else {
        integer(0)
    }
    
    group_info = if (length(group_info_list) > 0) {
        do.call(rbind, group_info_list)
    } else {
        data.frame(
            ref_idx = integer(0), group_idx_in_ref = integer(0),
            CHROM = character(0), seg = character(0), cnv_state = character(0),
            stringsAsFactors = FALSE
        )
    }
    
    list(
        n_refs = n_refs,
        unique_refs = unique_refs,
        valid_idx_data = as.integer(valid_idx_data),
        valid_idx_offsets = as.integer(valid_idx_offsets),
        valid_idx_lengths = as.integer(valid_idx_lengths),
        diploid_mask_data = as.integer(diploid_mask_data),
        group_gene_idx_data = as.integer(group_gene_idx_data),
        group_offsets = as.integer(group_offsets),
        group_lengths = as.integer(group_lengths),
        group_ref_idx = as.integer(group_ref_idx),
        group_info = group_info
    )
}

#' Unpack bulk posterior results from C++ to tibble
#' 
#' Converts the result matrix from compute_exp_posteriors_bulk back to
#' a tibble with proper metadata.
#' 
#' @param result_mat Matrix from compute_exp_posteriors_bulk
#' @param cells Character vector of cell names
#' @param cell_refs Named character vector mapping cells to refs
#' @param packed_structures List from pack_ref_structures
#' @return tibble with expression posterior results
#' @keywords internal
unpack_posterior_results = function(result_mat, cells, cell_refs, packed_structures) {
    if (nrow(result_mat) == 0) {
        return(tibble::tibble(
            CHROM = character(0), seg = character(0), cnv_state = character(0),
            n = integer(0), phi_mle = numeric(0),
            l11 = numeric(0), l20 = numeric(0), l10 = numeric(0),
            l21 = numeric(0), l31 = numeric(0), l22 = numeric(0),
            l32 = numeric(0), l00 = numeric(0), mu = numeric(0), sigma = numeric(0),
            cell = character(0), ref = character(0)
        ))
    }
    
    # Extract columns from result matrix
    # Columns: cell_idx, group_idx, n, phi_mle, l11, l10, l21, l31, l32, l00, mu, sigma
    cell_idx = as.integer(result_mat[, 1]) + 1L  # Convert back to 1-indexed
    group_idx = as.integer(result_mat[, 2]) + 1L
    n = as.integer(result_mat[, 3])
    phi_mle = result_mat[, 4]
    l11 = result_mat[, 5]
    l10 = result_mat[, 6]
    l21 = result_mat[, 7]
    l31 = result_mat[, 8]
    l32 = result_mat[, 9]
    l00 = result_mat[, 10]
    mu = result_mat[, 11]
    sigma = result_mat[, 12]
    
    # Look up cell names and refs
    cell_names = cells[cell_idx]
    ref_names = cell_refs[cell_names]
    
    # Look up group metadata
    group_info = packed_structures$group_info
    
    tibble::tibble(
        CHROM = group_info$CHROM[group_idx],
        seg = group_info$seg[group_idx],
        cnv_state = group_info$cnv_state[group_idx],
        n = n,
        phi_mle = phi_mle,
        l11 = l11,
        l20 = l11,  # l20 = l11 in original code
        l10 = l10,
        l21 = l21,
        l31 = l31,
        l22 = l31,  # l22 = l31 in original code
        l32 = l32,
        l00 = l00,
        mu = mu,
        sigma = sigma,
        cell = cell_names,
        ref = ref_names
    )
}
