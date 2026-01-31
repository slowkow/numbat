//! Bulk posterior computation with rayon parallelism
//! 
//! This module provides the main entry point for computing expression posteriors
//! for all cells in a single R-to-Rust call, avoiding marshalling overhead.

use extendr_api::prelude::*;
use rayon::prelude::*;
use std::sync::atomic::{AtomicBool, Ordering};

use crate::laplace::{compute_ll, golden_section_minimize};

/// Thread-local state for per-cell computation
struct CellState {
    cell_counts: Vec<f64>,
    y_valid: Vec<f64>,
    lambda_valid: Vec<f64>,
    y_diploid: Vec<f64>,
    lambda_diploid: Vec<f64>,
    y_group: Vec<f64>,
    lambda_group: Vec<f64>,
}

impl CellState {
    fn new(n_genes: usize) -> Self {
        CellState {
            cell_counts: vec![0.0; n_genes],
            y_valid: Vec::with_capacity(n_genes),
            lambda_valid: Vec::with_capacity(n_genes),
            y_diploid: Vec::with_capacity(n_genes),
            lambda_diploid: Vec::with_capacity(n_genes),
            y_group: Vec::with_capacity(1000),
            lambda_group: Vec::with_capacity(1000),
        }
    }
    
    fn reset(&mut self) {
        self.cell_counts.iter_mut().for_each(|x| *x = 0.0);
        self.y_valid.clear();
        self.lambda_valid.clear();
        self.y_diploid.clear();
        self.lambda_diploid.clear();
        self.y_group.clear();
        self.lambda_group.clear();
    }
}

/// Fit mu and sigma on diploid genes (internal, thread-safe)
fn fit_mu_sigma_internal(
    y: &[f64],
    lambda: &[f64],
    d: f64,
) -> (f64, f64) {
    if y.is_empty() {
        return (0.0, 1.0);
    }
    
    let mut mu = 0.0;
    let mut sig = 1.0;
    let tol = 1e-4;
    let max_iter = 50;
    
    for _ in 0..max_iter {
        let prev_mu = mu;
        let prev_sig = sig;
        
        // Optimize mu
        let mut best_mu = mu;
        let mut best_ll = f64::NEG_INFINITY;
        let mut delta = -1.0;
        while delta <= 1.0 {
            let test_mu = mu + delta;
            let ll = compute_ll(y, lambda, d, test_mu, sig, 1.0, 5);
            if ll > best_ll {
                best_ll = ll;
                best_mu = test_mu;
            }
            delta += 0.1;
        }
        mu = best_mu;
        
        // Optimize sigma
        let mut best_sig = sig;
        best_ll = f64::NEG_INFINITY;
        let mut test_sig = 0.1;
        while test_sig <= 3.0 {
            let ll = compute_ll(y, lambda, d, mu, test_sig, 1.0, 5);
            if ll > best_ll {
                best_ll = ll;
                best_sig = test_sig;
            }
            test_sig += 0.1;
        }
        sig = best_sig;
        
        if (mu - prev_mu).abs() < tol && (sig - prev_sig).abs() < tol {
            break;
        }
    }
    
    (mu, sig)
}

/// Compute expression posteriors for all cells in bulk
/// 
/// This is the main entry point that processes all cells with rayon parallelism.
/// It takes sparse matrix components and returns a result matrix.
/// 
/// @param counts_i Row indices of sparse matrix (0-indexed)
/// @param counts_p Column pointers of sparse matrix
/// @param counts_x Values of sparse matrix
/// @param lambda_refs Reference lambda matrix (genes x refs)
/// @param cell_ref_idx Reference index for each cell (0-indexed)
/// @param n_genes Number of genes
/// @param n_cells Number of cells
/// @param valid_idx_data Flattened valid gene indices for all refs
/// @param valid_idx_offsets Start offset for each ref
/// @param valid_idx_lengths Length of valid indices for each ref
/// @param diploid_mask_data Flattened diploid mask (0/1)
/// @param group_gene_idx_data Flattened gene indices for all groups
/// @param group_offsets Start offset for each group
/// @param group_lengths Length of each group
/// @param group_ref_idx Which ref each group belongs to
/// @param group_chrom Chromosome for each group (as integer codes)
/// @param group_seg Segment for each group (as integer codes)
/// @param group_cnv_state CNV state for each group (as integer codes)
/// @param n_threads Number of threads (0 = auto, max 2 for CRAN)
/// @return Matrix with columns: cell, group, n, phi_mle, l11, l10, l21, l31, l32, l00, mu, sigma
/// @export
#[extendr]
pub fn compute_posteriors_bulk(
    counts_i: &[i32],
    counts_p: &[i32],
    counts_x: &[f64],
    lambda_refs: RMatrix<f64>,
    cell_ref_idx: &[i32],
    n_genes: i32,
    n_cells: i32,
    valid_idx_data: &[i32],
    valid_idx_offsets: &[i32],
    valid_idx_lengths: &[i32],
    diploid_mask_data: &[i32],
    group_gene_idx_data: &[i32],
    group_offsets: &[i32],
    group_lengths: &[i32],
    group_ref_idx: &[i32],
    group_chrom: &[i32],
    group_seg: &[i32],
    group_cnv_state: &[i32],
    n_threads: i32,
) -> Robj {
    let n_genes = n_genes as usize;
    let n_cells = n_cells as usize;
    let _n_groups = group_offsets.len();
    let n_refs = valid_idx_offsets.len();
    
    // Configure rayon thread pool
    // Use requested threads, or default to available threads
    // CRAN compliance (max 2) should be enforced at the R level during R CMD check
    let actual_threads = if n_threads <= 0 {
        rayon::current_num_threads()
    } else {
        n_threads as usize
    };
    
    // Build thread pool
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(actual_threads)
        .build()
        .unwrap();
    
    // Convert lambda_refs to a Vec for easier access
    let lambda_refs_slice = lambda_refs.as_real_slice().unwrap();
    let lambda_n_rows = lambda_refs.nrows();
    
    // Pre-compute which groups belong to each ref
    let mut groups_per_ref: Vec<Vec<usize>> = vec![Vec::new(); n_refs];
    for (g, &ref_idx) in group_ref_idx.iter().enumerate() {
        if (ref_idx as usize) < n_refs {
            groups_per_ref[ref_idx as usize].push(g);
        }
    }
    
    // Atomic flag for early termination on error
    let has_error = AtomicBool::new(false);
    
    // Process cells in parallel
    let results: Vec<Vec<f64>> = pool.install(|| {
        (0..n_cells)
            .into_par_iter()
            .filter_map(|cell| {
                if has_error.load(Ordering::Relaxed) {
                    return None;
                }
                
                // Thread-local state (allocated once per thread via rayon)
                thread_local! {
                    static STATE: std::cell::RefCell<Option<CellState>> = const { std::cell::RefCell::new(None) };
                }
                
                STATE.with(|state_cell| {
                    let mut state_opt = state_cell.borrow_mut();
                    if state_opt.is_none() {
                        *state_opt = Some(CellState::new(n_genes));
                    }
                    let state = state_opt.as_mut().unwrap();
                    state.reset();
                    
                    let ref_idx = cell_ref_idx[cell] as usize;
                    if ref_idx >= n_refs {
                        return None;
                    }
                    
                    // Check if this ref has any groups
                    if groups_per_ref[ref_idx].is_empty() {
                        return None;
                    }
                    
                    // Get sparse column for this cell
                    let col_start = counts_p[cell] as usize;
                    let col_end = counts_p[cell + 1] as usize;
                    
                    // Fill cell_counts from sparse data
                    for idx in col_start..col_end {
                        let row = counts_i[idx] as usize;
                        if row < n_genes {
                            state.cell_counts[row] = counts_x[idx];
                        }
                    }
                    
                    // Compute depth
                    let depth: f64 = state.cell_counts.iter().sum();
                    if depth == 0.0 {
                        return None;
                    }
                    
                    // Get valid index info for this ref
                    let valid_offset = valid_idx_offsets[ref_idx] as usize;
                    let valid_len = valid_idx_lengths[ref_idx] as usize;
                    if valid_len == 0 {
                        return None;
                    }
                    
                    // Build Y_valid and lambda_valid
                    state.y_valid.clear();
                    state.lambda_valid.clear();
                    state.y_diploid.clear();
                    state.lambda_diploid.clear();
                    
                    for i in 0..valid_len {
                        let gene_idx = valid_idx_data[valid_offset + i] as usize;
                        if gene_idx >= n_genes {
                            continue;
                        }
                        
                        let y = state.cell_counts[gene_idx];
                        // Get lambda from column-major matrix
                        let lam = lambda_refs_slice[ref_idx * lambda_n_rows + gene_idx];
                        
                        if lam > 0.0 && !lam.is_nan() {
                            state.y_valid.push(y);
                            state.lambda_valid.push(lam);
                            
                            // Check diploid mask
                            if diploid_mask_data[valid_offset + i] != 0 {
                                state.y_diploid.push(y);
                                state.lambda_diploid.push(lam);
                            }
                        }
                    }
                    
                    if state.y_valid.is_empty() {
                        return None;
                    }
                    
                    // Fit mu/sigma on diploid genes
                    let (mu, sigma) = if state.y_diploid.is_empty() {
                        (0.0, 1.0)
                    } else {
                        fit_mu_sigma_internal(&state.y_diploid, &state.lambda_diploid, depth)
                    };
                    
                    // Process each group for this ref
                    let mut cell_results: Vec<f64> = Vec::new();
                    
                    for &g in &groups_per_ref[ref_idx] {
                        let group_offset = group_offsets[g] as usize;
                        let group_len = group_lengths[g] as usize;
                        
                        if group_len == 0 {
                            continue;
                        }
                        
                        // Extract Y and lambda for this group
                        state.y_group.clear();
                        state.lambda_group.clear();
                        
                        for i in 0..group_len {
                            let gene_idx = group_gene_idx_data[group_offset + i] as usize;
                            if gene_idx >= n_genes {
                                continue;
                            }
                            
                            let y = state.cell_counts[gene_idx];
                            let lam = lambda_refs_slice[ref_idx * lambda_n_rows + gene_idx];
                            
                            if lam > 0.0 && !lam.is_nan() {
                                state.y_group.push(y);
                                state.lambda_group.push(lam);
                            }
                        }
                        
                        if state.y_group.is_empty() {
                            continue;
                        }
                        
                        // Compute phi MLE
                        let phi_mle = golden_section_minimize(
                            |phi| -compute_ll(&state.y_group, &state.lambda_group, depth, mu, sigma, phi, 5),
                            0.1,
                            10.0,
                            1e-4,
                        );
                        
                        // Compute likelihoods for fixed phi values
                        let l11 = compute_ll(&state.y_group, &state.lambda_group, depth, mu, sigma, 1.0, 5);
                        let l10 = compute_ll(&state.y_group, &state.lambda_group, depth, mu, sigma, 0.5, 5);
                        let l21 = compute_ll(&state.y_group, &state.lambda_group, depth, mu, sigma, 1.5, 5);
                        let l31 = compute_ll(&state.y_group, &state.lambda_group, depth, mu, sigma, 2.0, 5);
                        let l32 = compute_ll(&state.y_group, &state.lambda_group, depth, mu, sigma, 2.5, 5);
                        let l00 = compute_ll(&state.y_group, &state.lambda_group, depth, mu, sigma, 0.25, 5);
                        
                        // Store result: cell, group, n, phi_mle, l11, l10, l21, l31, l32, l00, mu, sigma,
                        //               group_chrom, group_seg, group_cnv_state
                        cell_results.push(cell as f64);
                        cell_results.push(g as f64);
                        cell_results.push(state.y_group.len() as f64);
                        cell_results.push(phi_mle);
                        cell_results.push(l11);
                        cell_results.push(l10);
                        cell_results.push(l21);
                        cell_results.push(l31);
                        cell_results.push(l32);
                        cell_results.push(l00);
                        cell_results.push(mu);
                        cell_results.push(sigma);
                        cell_results.push(group_chrom[g] as f64);
                        cell_results.push(group_seg[g] as f64);
                        cell_results.push(group_cnv_state[g] as f64);
                    }
                    
                    if cell_results.is_empty() {
                        None
                    } else {
                        Some(cell_results)
                    }
                })
            })
            .collect()
    });
    
    // Flatten results and convert to matrix
    let n_cols = 15; // cell, group, n, phi_mle, l11, l10, l21, l31, l32, l00, mu, sigma, chrom, seg, cnv_state
    let total_rows: usize = results.iter().map(|v| v.len() / n_cols).sum();
    
    if total_rows == 0 {
        // Return empty matrix
        return RMatrix::new_matrix(0, n_cols, |_, _| 0.0).into();
    }
    
    // Flatten all results
    let flat_data: Vec<f64> = results.into_iter().flatten().collect();
    
    // Create R matrix (column-major order)
    let mut matrix_data = vec![0.0; total_rows * n_cols];
    for row in 0..total_rows {
        for col in 0..n_cols {
            matrix_data[col * total_rows + row] = flat_data[row * n_cols + col];
        }
    }
    
    // Create RMatrix from flat data
    RMatrix::new_matrix(total_rows, n_cols, |r, c| matrix_data[c * total_rows + r]).into()
}

extendr_module! {
    mod bulk;
    fn compute_posteriors_bulk;
}
