# Sparse matrix utilities for numbat
# These functions provide memory-efficient alternatives to the dense implementations
#
# When sourcing this file outside of the package context, you may need to:
#   library(numbat)
#   library(Matrix)
#   library(dplyr)
#   library(GenomicRanges)
#   library(IRanges)

#' Get single cell expression data while keeping matrix sparse
#' 
#' This is a memory-efficient replacement for get_exp_sc() that avoids
#' converting the full count matrix to dense format.
#' 
#' @param segs_consensus dataframe Consensus segments
#' @param count_mat dgCMatrix gene expression count matrix
#' @param gtf dataframe Transcript gtf
#' @param segs_loh dataframe Segments with clonal LOH (optional)
#' @return list with 'counts' (sparse matrix) and 'metadata' (data frame)
#' @keywords internal
get_exp_sc_sparse = function(segs_consensus, count_mat, gtf, segs_loh = NULL) {
    
    # Find overlaps between genes and segments (same as original)
    gene_seg = GenomicRanges::findOverlaps(
        gtf %>% {GenomicRanges::GRanges(
            seqnames = .$CHROM,
            IRanges::IRanges(start = .$gene_start, end = .$gene_end)
        )}, 
        segs_consensus %>% {GenomicRanges::GRanges(
            seqnames = .$CHROM,
            IRanges::IRanges(start = .$seg_start, end = .$seg_end)
        )}
    ) %>%
        as.data.frame() %>%
        setNames(c('gene_index', 'seg_index')) %>%
        left_join(
            gtf %>% mutate(gene_index = 1:n()),
            by = c('gene_index')
        ) %>%
        mutate(CHROM = as.factor(CHROM)) %>%
        left_join(
            segs_consensus %>% mutate(seg_index = 1:n()),
            by = c('seg_index', 'CHROM')
        ) %>%
        distinct(gene, .keep_all = TRUE)
    
    # Subset to genes present in count_mat
    genes_keep = intersect(rownames(count_mat), gene_seg$gene)
    
    # Keep matrix SPARSE - just subset rows
    count_mat_subset = count_mat[genes_keep, , drop = FALSE]
    
    # Create metadata separately (this is small, ~n_genes rows)
    gene_metadata = gene_seg %>% 
        filter(gene %in% genes_keep) %>%
        select(CHROM, gene, seg = seg_cons, seg_start, seg_end, gene_start, cnv_state)
    
    # Ensure metadata is in same order as matrix rows
    gene_metadata = gene_metadata[match(rownames(count_mat_subset), gene_metadata$gene), ]
    
    # Add indices
    gene_metadata = gene_metadata %>%
        arrange(CHROM, gene_start) %>%
        mutate(gene_index = 1:n()) %>%
        group_by(seg) %>%
        mutate(
            seg_start_index = min(gene_index),
            seg_end_index = max(gene_index),
            n_genes = n()
        ) %>%
        ungroup()
    
    # Handle LOH regions
    if (is.null(segs_loh)) {
        gene_metadata = gene_metadata %>% mutate(loh = FALSE)
    } else {
        genes_loh = GenomicRanges::findOverlaps(
            gene_metadata %>% {GenomicRanges::GRanges(
                seqnames = .$CHROM,
                IRanges::IRanges(start = .$gene_start, end = .$gene_start)
            )}, 
            segs_loh %>% {GenomicRanges::GRanges(
                seqnames = .$CHROM,
                IRanges::IRanges(start = .$seg_start, end = .$seg_end)
            )}
        ) %>%
            as.data.frame() %>%
            pull(queryHits)
        
        gene_metadata = gene_metadata %>% 
            mutate(loh = row_number() %in% genes_loh)
    }
    
    # Reorder count matrix to match metadata order
    count_mat_subset = count_mat_subset[gene_metadata$gene, , drop = FALSE]
    
    return(list(
        counts = count_mat_subset,
        metadata = gene_metadata
    ))
}


#' Extract per-cell expression data efficiently from sparse representation
#' 
#' @param exp_sc_sparse list Output from get_exp_sc_sparse()
#' @param cell character Cell barcode to extract
#' @return data.frame Gene-level data for one cell
#' @keywords internal
extract_cell_data = function(exp_sc_sparse, cell) {
    # Sparse column extraction is very efficient - O(nnz in column)
    cell_counts = exp_sc_sparse$counts[, cell, drop = TRUE]
    
    # Combine with metadata
    exp_sc_sparse$metadata %>%
        mutate(Y_obs = as.numeric(cell_counts))
}


#' Compute single-cell expression posteriors (sparse-aware version)
#' 
#' This is a memory-efficient replacement for get_exp_post() that uses
#' sparse matrix operations where possible.
#' 
#' @inheritParams get_exp_post
#' @return dataframe Expression posteriors
#' @keywords internal
get_exp_post_sparse = function(segs_consensus, count_mat, gtf, lambdas_ref, 
                                sc_refs = NULL, diploid_chroms = NULL, 
                                use_loh = NULL, segs_loh = NULL, 
                                ncores = 30, verbose = TRUE, debug = FALSE) {
    
    # Use sparse version to get data
    exp_sc_sparse = get_exp_sc_sparse(segs_consensus, count_mat, gtf, segs_loh)
    
    # Determine use_loh setting
    if (is.null(use_loh)) {
        metadata = exp_sc_sparse$metadata
        if (mean(metadata$cnv_state == 'neu' & (!metadata$loh)) < 0.05) {
            use_loh = TRUE
            log_message('less than 5% genes are in neutral region - including LOH in baseline')
        } else {
            use_loh = FALSE
        }
    } else if (use_loh) {
        log_message('Including LOH in baseline as specified')
    }
    
    if (is.null(sc_refs)) {
        sc_refs = choose_ref_cor(count_mat, lambdas_ref, gtf)
    }
    
    cells = names(sc_refs)
    
    # Pre-compute cell totals for normalization (efficient on sparse)
    cell_totals = Matrix::colSums(exp_sc_sparse$counts)
    
    results = parallel::mclapply(
        cells,
        mc.cores = ncores,
        function(cell) {
            
            ref = sc_refs[cell]
            
            # Extract this cell's data efficiently
            exp_sc = extract_cell_data(exp_sc_sparse, cell)
            
            # Add expression metrics
            cell_total = cell_totals[cell]
            exp_sc = exp_sc %>%
                mutate(
                    lambda_ref = lambdas_ref[, ref][gene],
                    lambda_obs = Y_obs / cell_total,
                    logFC = log2(lambda_obs / lambda_ref)
                )
            
            # Compute likelihoods (uses existing function)
            exp_sc %>%
                get_exp_likelihoods(
                    use_loh = use_loh,
                    diploid_chroms = diploid_chroms
                ) %>%
                mutate(cell = cell, ref = ref)
        }
    )
    
    bad = sapply(results, inherits, what = "try-error")
    
    if (any(bad)) {
        if (verbose) {log_warn(glue('{sum(bad)} cell(s) failed'))}
        log_warn(results[bad][1])
        log_warn(cells[bad][1])
    } else {
        log_message('All cells succeeded')
    }
    
    # Combine results (same as original)
    exp_post = results[!bad] %>%
        bind_rows() %>%
        mutate(seg = factor(seg, mixedsort(unique(seg)))) %>%
        left_join(
            segs_consensus %>% select(
                CHROM, 
                seg = seg_cons, 
                seg_start,
                seg_end,
                prior_loh = p_loh, prior_amp = p_amp, prior_del = p_del, 
                prior_bamp = p_bamp, prior_bdel = p_bdel
            ),
            by = c('seg', 'CHROM')
        ) %>%
        mutate_at(
            vars(contains('prior')),
            function(x) {ifelse(x < 0.05, 0, x)}
        ) %>%
        compute_posterior() %>%
        mutate(seg_label = paste0(seg, '(', cnv_state, ')')) %>%
        mutate(seg_label = factor(seg_label, unique(seg_label)))
    
    return(exp_post)
}


#' Chunked smooth expression to reduce peak memory
#' 
#' @param count_mat dgCMatrix Gene expression counts
#' @param lambdas_ref named numeric vector A reference expression profile
#' @param gtf dataframe Transcript gtf
#' @param window integer Sliding window size for smoothing
#' @param verbose logical Verbosity
#' @param chunk_size integer Number of cells per chunk
#' @return matrix Smoothed expression values
#' @keywords internal
smooth_expression_chunked = function(count_mat, lambdas_ref, gtf, window = 101, 
                                      verbose = FALSE, chunk_size = 2000) {
    
    # Ensure lambdas_ref is a named vector (not a matrix)
    if (is.matrix(lambdas_ref)) {
        lambdas_ref = setNames(rowMeans(lambdas_ref), rownames(lambdas_ref))
    }
    
    mut_expressed = filter_genes(count_mat, lambdas_ref, gtf, verbose = verbose)
    count_mat = count_mat[mut_expressed, , drop = FALSE]
    lambdas_ref = lambdas_ref[mut_expressed]
    
    n_cells = ncol(count_mat)
    n_chunks = ceiling(n_cells / chunk_size)
    
    if (verbose) {
        log_message(glue('Processing {n_cells} cells in {n_chunks} chunks'))
    }
    
    # Process cells in chunks to limit peak memory
    results = lapply(seq_len(n_chunks), function(i) {
        start_idx = (i - 1) * chunk_size + 1
        end_idx = min(i * chunk_size, n_cells)
        
        if (verbose && n_chunks > 1) {
            log_message(glue('Processing chunk {i}/{n_chunks} (cells {start_idx}-{end_idx})'))
        }
        
        # Extract chunk
        chunk = count_mat[, start_idx:end_idx, drop = FALSE]
        
        # Scale within chunk (operates on sparse)
        chunk@x <- chunk@x / rep.int(Matrix::colSums(chunk), diff(chunk@p))
        
        # Convert chunk to dense and process
        exp_mat_chunk = as.matrix(chunk)
        exp_mat_norm = log2(exp_mat_chunk * 1e6 + 1) - log2(lambdas_ref * 1e6 + 1)
        
        # Capping
        exp_mat_norm[exp_mat_norm > 3] = 3
        exp_mat_norm[exp_mat_norm < -3] = -3
        
        # Center by cell
        col_means = colMeans(exp_mat_norm, na.rm = TRUE)
        exp_mat_norm = sweep(exp_mat_norm, 2, col_means, "-")
        
        # Smooth
        exp_mat_smooth = caTools::runmean(exp_mat_norm, k = window, align = "center")
        
        return(exp_mat_smooth)
    })
    
    # Combine results
    exp_mat_smooth = do.call(cbind, results)
    rownames(exp_mat_smooth) = mut_expressed
    colnames(exp_mat_smooth) = colnames(count_mat)
    
    return(exp_mat_smooth)
}
