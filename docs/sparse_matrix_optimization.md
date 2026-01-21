# Sparse Matrix Optimization Analysis

## Executive Summary

The numbat package accepts sparse matrices (`dgCMatrix`) as input but converts them to dense at several points, causing significant memory and performance issues for large datasets. This document analyzes each conversion point and provides concrete optimization strategies.

## Memory Impact Calculation

For a typical single-cell dataset:
- **10,000 cells × 20,000 genes** 
- Sparse matrix (~5% non-zero): ~80 MB
- Dense matrix: **1.6 GB** (20× larger)

For larger datasets (30,000 cells):
- Dense matrix: **4.8 GB** just for one copy

## Conversion Points Analysis

### 1. `get_exp_sc()` - **CRITICAL** (main.R:1268-1270)

```r
exp_sc = count_mat[genes_keep, , drop = FALSE] %>%
    as.matrix() %>%
    as.data.frame() %>%
    tibble::rownames_to_column('gene') %>%
    inner_join(...)
```

**Problem**: Converts entire count matrix to dense just to join with gene annotations.

**Impact**: Called once per iteration. Creates a dense matrix of size `n_genes_in_segments × n_cells`. For typical runs, this is ~5,000 genes × 10,000 cells = 400 MB per iteration.

**Why it's done this way**: The code wants a data frame with gene metadata + all cell counts for easy column selection in the mclapply loop (line 1361).

**Proposed Solution**:

```r
get_exp_sc_sparse = function(segs_consensus, count_mat, gtf, segs_loh = NULL) {
    
    # ... gene_seg creation stays the same ...
    
    genes_keep = intersect(rownames(count_mat), gene_seg$gene)
    
    # Keep matrix sparse, just subset rows
    count_mat_subset = count_mat[genes_keep, , drop = FALSE]
    
    # Create metadata separately (small data frame)
    gene_metadata = gene_seg %>% 
        filter(gene %in% genes_keep) %>%
        select(CHROM, gene, seg = seg_cons, seg_start, seg_end, gene_start, cnv_state) %>%
        arrange(match(gene, genes_keep))  # Ensure same order as matrix rows
    
    # Add segment indices
    gene_metadata = gene_metadata %>%
        mutate(gene_index = 1:n()) %>%
        group_by(seg) %>%
        mutate(
            seg_start_index = min(gene_index),
            seg_end_index = max(gene_index),
            n_genes = n()
        ) %>%
        ungroup()
    
    gene_metadata = exclude_loh_metadata(gene_metadata, segs_loh)
    
    # Return both: sparse matrix + metadata
    return(list(
        counts = count_mat_subset,
        metadata = gene_metadata
    ))
}
```

Then in `get_exp_post()`, extract per-cell data efficiently:

```r
# Instead of: exp_sc[,c('gene', 'seg', ..., cell)]
# Do:
cell_counts = exp_sc$counts[, cell]  # Sparse column extraction is efficient
cell_df = exp_sc$metadata %>%
    mutate(Y_obs = as.numeric(cell_counts))
```

**Estimated savings**: 400MB → ~5MB per iteration (80× reduction)

---

### 2. `smooth_expression()` - **HIGH** (utils.R:109-123)

```r
exp_mat = scale_counts(count_mat)  # Still sparse here
exp_mat_norm = log2(exp_mat * 1e6 + 1) - log2(lambdas_ref * 1e6 + 1)  # Forces dense!
```

**Problem**: `log2(sparse + 1)` creates a dense matrix because `log2(0 + 1) = 0` must be stored explicitly.

**Impact**: Called once during initialization. Full genome size: ~15,000 genes × 10,000 cells.

**Proposed Solution**: Process in chunks or accept the densification here since smoothing inherently needs all values:

```r
smooth_expression_chunked = function(count_mat, lambdas_ref, gtf, window = 101, 
                                     verbose = FALSE, chunk_size = 2000) {
    
    mut_expressed = filter_genes(count_mat, lambdas_ref, gtf, verbose = verbose)
    count_mat = count_mat[mut_expressed,,drop=FALSE]
    lambdas_ref = lambdas_ref[mut_expressed]
    
    n_cells = ncol(count_mat)
    n_chunks = ceiling(n_cells / chunk_size)
    
    # Process cells in chunks to limit peak memory
    results = lapply(1:n_chunks, function(i) {
        start_idx = (i-1) * chunk_size + 1
        end_idx = min(i * chunk_size, n_cells)
        
        chunk = count_mat[, start_idx:end_idx, drop = FALSE]
        
        # Scale within chunk
        chunk@x <- chunk@x / rep.int(colSums(chunk), diff(chunk@p))
        
        # Convert chunk to dense and process
        exp_mat_chunk = as.matrix(chunk)
        exp_mat_norm = log2(exp_mat_chunk * 1e6 + 1) - log2(lambdas_ref * 1e6 + 1)
        
        # Capping
        exp_mat_norm[exp_mat_norm > 3] = 3
        exp_mat_norm[exp_mat_norm < -3] = -3
        
        # Center by cell
        exp_mat_norm = sweep(exp_mat_norm, 2, colMeans(exp_mat_norm, na.rm = TRUE))
        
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
```

**Estimated savings**: Peak memory from 1.2GB → 200MB (for chunk_size=2000)

---

### 3. `choose_ref_cor()` - **MEDIUM** (utils.R:42)

```r
cors = cor(as.matrix(log(exp_mat * 1e6 + 1)), log(lambdas_ref * 1e6 + 1)[rownames(exp_mat),])
```

**Problem**: Full dense conversion for correlation computation.

**Impact**: Called once during initialization. Size depends on filtered genes (~5,000 genes).

**Proposed Solution**: Use chunked correlation or sampling:

```r
choose_ref_cor_efficient = function(count_mat, lambdas_ref, gtf, sample_cells = 5000) {
    
    # ... existing filtering code ...
    
    # If many cells, sample for reference selection
    if (ncol(exp_mat) > sample_cells) {
        sample_idx = sample(ncol(exp_mat), sample_cells)
        exp_mat_sample = exp_mat[, sample_idx, drop = FALSE]
    } else {
        exp_mat_sample = exp_mat
        sample_idx = 1:ncol(exp_mat)
    }
    
    # Compute correlation on sample
    cors = cor(
        as.matrix(log(exp_mat_sample * 1e6 + 1)), 
        log(lambdas_ref * 1e6 + 1)[rownames(exp_mat_sample),]
    )
    
    best_refs_sample = apply(cors, 1, function(x) colnames(cors)[which.max(x)])
    
    # For non-sampled cells, assign based on nearest sampled cell or use majority reference
    if (ncol(exp_mat) > sample_cells) {
        # Option 1: Use most common reference
        majority_ref = names(sort(table(best_refs_sample), decreasing = TRUE))[1]
        best_refs = setNames(rep(majority_ref, ncol(exp_mat)), colnames(exp_mat))
        best_refs[names(best_refs_sample)] = best_refs_sample
        
        # Option 2 (better but slower): Compute correlation for remaining cells in chunks
        # ... chunked implementation ...
    } else {
        best_refs = best_refs_sample
    }
    
    return(best_refs)
}
```

**Alternative**: If there's only one reference profile (common case), skip correlation entirely:

```r
if (ncol(lambdas_ref) == 1) {
    # Already handled - returns immediately
    return(setNames(rep(colnames(lambdas_ref), ncol(count_mat)), colnames(count_mat)))
}
```

---

### 4. Other Conversions (Lower Priority)

**`score_tree()` (main.R:526, 535)**: 
- P matrix is already dense (comes from data.table::dcast)
- No optimization needed

**`aggregate_counts()` (utils.R:90-92)**:
- Returns aggregated (small) matrix
- No optimization needed

**`calc_cluster_dist()` (utils.R:1619)**:
- Diagnostic function
- Could add check: `if (ncol(count_mat) > threshold) { sample }`

---

## Implementation Priority

| Priority | Function | Estimated Effort | Memory Savings | Risk |
|----------|----------|------------------|----------------|------|
| 1 | `get_exp_sc()` | Medium | 80× per iteration | Low - data flow change |
| 2 | `smooth_expression()` | Low | 6× peak memory | Low - chunking is safe |
| 3 | `choose_ref_cor()` | Low | 4× | Medium - sampling approximation |

## Concrete Implementation Plan

### Phase 1: Quick Wins (Low Risk)

1. **Add chunked `smooth_expression()`** - Pure addition, no API change
2. **Add sampling to `choose_ref_cor()`** for datasets > 5000 cells

### Phase 2: Architecture Change (Medium Risk)

1. **Refactor `get_exp_sc()` → `get_exp_sc_sparse()`**
   - Returns list with sparse matrix + metadata
   - Modify `get_exp_post()` to extract columns efficiently
   - This is the biggest win but requires careful testing

### Phase 3: Validation

1. Add unit tests comparing dense vs sparse implementations
2. Benchmark on datasets of various sizes
3. Verify numerical equivalence of results

---

## Testing the Impact

Before implementing, you can measure current memory usage:

```r
library(pryr)

# Measure get_exp_sc memory
mem_before = mem_used()
exp_sc = get_exp_sc(segs_consensus, count_mat, gtf)
mem_after = mem_used()
cat("get_exp_sc memory:", (mem_after - mem_before) / 1e6, "MB\n")

# Measure smooth_expression memory  
mem_before = mem_used()
gexp = smooth_expression(count_mat, lambdas_ref, gtf)
mem_after = mem_used()
cat("smooth_expression memory:", (mem_after - mem_before) / 1e6, "MB\n")
```

---

## Alternative: Use DelayedArray

For very large datasets, consider using `DelayedArray` which provides:
- Lazy evaluation (operations aren't computed until needed)
- Block processing (automatic chunking)
- HDF5 backend for out-of-core computation

```r
library(DelayedArray)
library(HDF5Array)

# Convert once at input
count_mat_delayed = DelayedArray(count_mat)

# Operations are lazy
exp_mat_norm = log2(count_mat_delayed * 1e6 + 1)  # Not computed yet!

# Compute in blocks when needed
result = blockApply(exp_mat_norm, function(block) {
    # Process each block
}, grid = colAutoGrid(exp_mat_norm, ncol = 1000))
```

This is a larger architectural change but may be worth considering for datasets > 50,000 cells.
