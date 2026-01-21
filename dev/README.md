# Development Files

This directory contains development and testing utilities that are not part of the main package.

## Files

### `demo_clone_indexing_bug.R`
A reproducible demonstration of a critical bug where clone IDs were incorrectly used as row indices. This script shows three scenarios where the bug causes incorrect results:
1. Clone IDs don't start at 1
2. Clone IDs aren't sequential  
3. Rows aren't sorted by clone ID

Useful for explaining the bug fix to upstream maintainers.

### `benchmark_sparse.R`
Benchmarking script to measure memory savings from the sparse matrix optimizations. Tests:
- `get_exp_sc()` memory characteristics
- Cell extraction efficiency
- `smooth_expression_chunked()` equivalence

Run with: `Rscript dev/benchmark_sparse.R`

### `sparse_utils.R`
Standalone implementations of sparse matrix utilities. These functions have been integrated into `R/main.R` and `R/utils.R`, but this file is kept for reference and testing purposes.

Contains:
- `get_exp_sc_sparse()` - Original sparse implementation
- `extract_cell_data()` - Helper for extracting per-cell data
- `get_exp_post_sparse()` - Sparse-aware posterior computation
- `smooth_expression_chunked()` - Chunked smoothing (duplicate of utils.R version)
