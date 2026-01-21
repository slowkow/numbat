# Numbat Workflow Analysis

## Overview

`run_numbat()` is the main entry point for the Numbat algorithm, which decomposes tumor subclones from single-cell RNA sequencing data by integrating expression and allele information. The algorithm is iterative and involves several computationally intensive steps.

## High-Level Workflow

```
┌─────────────────────────────────────────────────────────────────────────────┐
│                           INITIALIZATION                                     │
├─────────────────────────────────────────────────────────────────────────────┤
│  1. Input validation and preprocessing                                       │
│  2. Reference selection (choose_ref_cor)                                     │
│  3. Initial clustering via smoothed expression (exp_hclust)                  │
│     └── smooth_expression → parallelDist → hclust                           │
└─────────────────────────────────────────────────────────────────────────────┘
                                    │
                                    ▼
┌─────────────────────────────────────────────────────────────────────────────┐
│                    ITERATION LOOP (default: 2 iterations)                    │
├─────────────────────────────────────────────────────────────────────────────┤
│                                                                              │
│  ┌───────────────────────────────────────────────────────────────────────┐  │
│  │  STEP 1: Pseudobulk HMM Analysis                                      │  │
│  │  ├── make_group_bulks() - aggregate cells into pseudobulks            │  │
│  │  ├── run_group_hmms() - run HMM on each pseudobulk                    │  │
│  │  │   └── analyze_bulk() → run_joint_hmm_s15()                         │  │
│  │  ├── get_segs_consensus() - find consensus CNV segments               │  │
│  │  └── retest_bulks() - validate CNVs                                   │  │
│  └───────────────────────────────────────────────────────────────────────┘  │
│                                    │                                         │
│                                    ▼                                         │
│  ┌───────────────────────────────────────────────────────────────────────┐  │
│  │  STEP 2: Single-Cell CNV Evaluation                                   │  │
│  │  ├── get_exp_post() - expression posteriors (per cell)                │  │
│  │  ├── get_haplotype_post() - phased haplotypes                         │  │
│  │  ├── get_allele_post() - allele posteriors (per cell)                 │  │
│  │  └── get_joint_post() - combined posteriors                           │  │
│  └───────────────────────────────────────────────────────────────────────┘  │
│                                    │                                         │
│                                    ▼                                         │
│  ┌───────────────────────────────────────────────────────────────────────┐  │
│  │  STEP 3: Phylogeny Construction                                       │  │
│  │  ├── parallelDist::parDist() - compute cell distance matrix           │  │
│  │  ├── upgma() / ape::nj() - build initial trees                        │  │
│  │  ├── perform_nni() - ML tree optimization (NNI moves)                 │  │
│  │  ├── get_gtree() - annotate tree with mutations                       │  │
│  │  └── get_clone_post() - assign cells to clones                        │  │
│  └───────────────────────────────────────────────────────────────────────┘  │
│                                    │                                         │
│                                    ▼                                         │
│  ┌───────────────────────────────────────────────────────────────────────┐  │
│  │  STEP 4: Update Cell Groupings                                        │  │
│  │  └── Use phylogeny to redefine subtrees and clones for next iteration │  │
│  └───────────────────────────────────────────────────────────────────────┘  │
│                                                                              │
└─────────────────────────────────────────────────────────────────────────────┘
                                    │
                                    ▼
┌─────────────────────────────────────────────────────────────────────────────┐
│                           FINALIZATION                                       │
├─────────────────────────────────────────────────────────────────────────────┤
│  1. Final pseudobulk profiles for each clone                                 │
│  2. Output files and plots                                                   │
└─────────────────────────────────────────────────────────────────────────────┘
```

## Computational Complexity Analysis

### Most Expensive Operations (ranked by typical cost)

| Rank | Operation | Location | Complexity | Parallelized? | Notes |
|------|-----------|----------|------------|---------------|-------|
| 1 | **Single-cell posteriors** | `get_exp_post()` | O(n_cells × n_genes × n_segments) | Yes (mclapply) | Called once per iteration; dominates for large datasets |
| 2 | **Distance matrix** | `parallelDist::parDist()` | O(n_cells² × n_features) | Yes (threads) | Called twice: initialization + each iteration |
| 3 | **NNI tree search** | `perform_nni()` | O(n_iterations × n_cells × n_segments) | Yes (ncores_nni) | Iterative ML optimization; can be slow |
| 4 | **Hierarchical clustering** | `hclust()` | O(n_cells² log n_cells) | No | Memory: O(n_cells²) |
| 5 | **Joint HMM** | `run_joint_hmm_s15()` | O(n_snps × n_states²) per chromosome | Yes (per bulk) | From hahmmr package (C++) |
| 6 | **Expression smoothing** | `smooth_expression()` | O(n_cells × n_genes) | No | Uses caTools::runmean |
| 7 | **Pseudobulk creation** | `make_group_bulks()` | O(n_groups × data_size) | Yes (mclapply) | Aggregation step |

### Memory Bottlenecks

1. **Distance matrices**: O(n_cells²) - can be several GB for >10k cells
2. **Expression matrix conversion**: `as.matrix()` on sparse matrix creates dense copy
3. **Single-cell posteriors**: Stored as data.table, grows with cells × segments

### Key External Dependencies (Computational)

| Package | Function | Purpose | Implementation |
|---------|----------|---------|----------------|
| `hahmmr` | `run_joint_hmm_s15()` | Joint expression + allele HMM | C++ (Rcpp) |
| `hahmmr` | `fit_lnpois_cpp()` | Log-normal Poisson fitting | C++ (Rcpp) |
| `scistreer` | `perform_nni()` | NNI tree optimization | R + C++ |
| `scistreer` | `score_tree()` | Tree likelihood scoring | C++ |
| `parallelDist` | `parDist()` | Parallel distance computation | C++ (OpenMP) |
| `caTools` | `runmean()` | Rolling mean for smoothing | C |

## Parallelization Points

The code uses `parallel::mclapply` at several key points:

```r
# 1. Pseudobulk creation (main.R:746)
results = mclapply(groups, mc.cores = ncores, function(g) { get_bulk(...) })

# 2. Group HMM analysis (main.R:826)  
results = mclapply(bulks %>% split(.$sample), mc.cores = ncores, function(bulk) { analyze_bulk(...) })

# 3. Single-cell expression posteriors (main.R:1354)
results = mclapply(cells, mc.cores = ncores, function(cell) { ... get_exp_likelihoods(...) })

# 4. Common diploid finding (utils.R:1123)
results = mclapply(bulks %>% split(.$sample), mc.cores = ncores, ...)
```

**Note**: `mclapply` doesn't work on Windows (falls back to single-core).

## Potential Optimization Opportunities

### High Impact

1. **Distance matrix computation**
   - Current: `parallelDist::parDist()` computes full n×n matrix
   - Opportunity: For very large datasets, consider approximate nearest neighbor methods or sampling strategies

2. **Single-cell posteriors (`get_exp_post`)**
   - Current: Loops over all cells with mclapply
   - Opportunity: Vectorize operations across cells where possible; the inner function does per-cell data frame operations

3. **Sparse matrix handling**
   - Current: `as.matrix()` converts sparse to dense at several points
   - Opportunity: Keep sparse where possible, especially in `get_exp_sc()` (line 1268)

### Medium Impact

4. **NNI tree search**
   - Controlled by `max_nni` parameter (default 100)
   - `eps` parameter controls convergence threshold
   - Already parallelized via `ncores_nni`

5. **Reduce iteration count**
   - Default `max_iter = 2`
   - Can enable `check_convergence = TRUE` to stop early

6. **rowwise() operations**
   - Several `rowwise() %>% mutate()` patterns in `compute_posterior()`, `get_allele_post()`
   - Could potentially be vectorized

### Lower Impact

7. **I/O operations**
   - Multiple `fwrite()` calls per iteration
   - `ggsave()` for plots (can disable with `plot = FALSE`)

## Configuration Parameters Affecting Performance

| Parameter | Default | Effect on Performance |
|-----------|---------|----------------------|
| `ncores` | 1 | Parallelization for most mclapply calls |
| `ncores_nni` | ncores | Parallelization specifically for NNI |
| `max_iter` | 2 | Number of main loop iterations |
| `max_nni` | 100 | Max iterations for tree optimization |
| `min_cells` | 50 | Filters small groups (fewer HMMs to run) |
| `init_k` | 3 | Initial number of clusters |
| `plot` | TRUE | Disabling saves ggsave time |
| `skip_nj` | FALSE | Skip NJ tree (only use UPGMA) |

## Profiling Recommendations

To identify bottlenecks in a specific dataset:

```r
# Option 1: Use profvis
profvis::profvis({
  run_numbat(count_mat, lambdas_ref, df_allele, ...)
})

# Option 2: Use Rprof
Rprof("numbat_profile.out", memory.profiling = TRUE)
run_numbat(count_mat, lambdas_ref, df_allele, ...)
Rprof(NULL)
summaryRprof("numbat_profile.out", memory = "both")
```

## Summary

The most expensive operations scale with:
- **n_cells²**: Distance matrix, hierarchical clustering
- **n_cells**: Single-cell posteriors (parallelized)
- **n_segments × n_cells**: Joint posterior computation
- **Tree complexity**: NNI search

For datasets with >10,000 cells, the quadratic operations (distance matrix, hclust) become dominant. The single-cell posterior computation is well-parallelized but still scales linearly with cell count.
