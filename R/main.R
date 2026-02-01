#' @import logger
#' @import dplyr
#' @import Matrix
#' @importFrom data.table fread fwrite as.data.table rbindlist
#' @import stringr
#' @import glue
#' @importFrom parallel mclapply
#' @import tidygraph
#' @import ggplot2
#' @import ggraph
#' @importFrom scistreer perform_nni get_mut_graph score_tree annotate_tree mut_to_tree ladderize to_phylo
#' @importFrom ggtree %<+%
#' @importFrom methods is as
#' @importFrom igraph vcount ecount E V V<- E<-
#' @import patchwork
#' @importFrom grDevices colorRampPalette
#' @importFrom stats as.dendrogram as.dist cor cutree dbinom dnbinom dnorm dpois end hclust integrate model.matrix na.omit optim p.adjust pnorm reorder rnorm setNames start t.test as.ts complete.cases is.leaf na.contiguous
#' @importFrom hahmmr logSumExp dpoilog dbbinom l_lnpois l_bbinom fit_lnpois_cpp likelihood_allele forward_back_allele run_joint_hmm_s15 run_allele_hmm_s5
#' @importFrom matrixStats rowMaxs
#' @import tibble
#' @importFrom utils combn
#' @importFrom irlba irlba
NULL

#' Run workflow to decompose tumor subclones
#'
#' @param count_mat dgCMatrix Raw count matrices where rownames are genes and column names are cells
#' @param lambdas_ref matrix Either a named vector with gene names as names and normalized expression as values, or a matrix where rownames are genes and columns are pseudobulk names
#' @param df_allele dataframe Allele counts per cell, produced by preprocess_allele
#' @param gtf dataframe Transcript GTF, if NULL will use the default GTF for the specified genome 
#' @param genome character Genome version (hg38, hg19, or mm10)
#' @param out_dir string Output directory
#' @param gamma numeric Dispersion parameter for the Beta-Binomial allele model
#' @param t numeric Transition probability
#' @param init_k integer Number of clusters in the initial clustering
#' @param min_cells integer Minimum number of cells to run HMM on
#' @param min_genes integer Minimum number of genes to call a segment
#' @param max_cost numeric Likelihood threshold to collapse internal branches
#' @param n_cut integer Number of cuts on the phylogeny to define subclones
#' @param tau numeric Factor to determine max_cost as a function of the number of cells (0-1)
#' @param nu numeric Phase switch rate
#' @param alpha numeric P value cutoff for diploid finding
#' @param min_overlap numeric Minimum CNV overlap threshold
#' @param max_iter integer Maximum number of iterations to run the phyologeny optimization
#' @param max_nni integer Maximum number of iterations to run NNI in the ML phylogeny inference
#' @param min_depth integer Minimum allele depth 
#' @param plot_min_depth integer Minimum allele depth to plot in pseudobulk HMM
#' @param common_diploid logical Whether to find common diploid regions in a group of peusdobulks
#' @param ncores integer Number of threads to use 
#' @param ncores_nni integer Number of threads to use for NNI
#' @param max_entropy numeric Entropy threshold to filter CNVs
#' @param min_LLR numeric Minimum LLR to filter CNVs
#' @param eps numeric Convergence threshold for ML tree search
#' @param multi_allelic logical Whether to call multi-allelic CNVs
#' @param p_multi numeric P value cutoff for calling multi-allelic CNVs
#' @param use_loh logical Whether to include LOH regions in the expression baseline
#' @param skip_nj logical Whether to skip NJ tree construction and only use UPGMA
#' @param diploid_chroms vector Known diploid chromosomes
#' @param segs_loh dataframe Segments of clonal LOH to be excluded
#' @param call_clonal_loh logical Whether to call segments with clonal LOH
#' @param segs_consensus_fix dataframe Pre-determined segmentation of consensus CNVs
#' @param check_convergence logical Whether to terminate iterations based on consensus CNV convergence 
#' @param random_init logical Whether to initiate phylogney using a random tree (internal use only)
#' @param exclude_neu logical Whether to exclude neutral segments from CNV retesting (internal use only)
#' @param plot logical Whether to plot results
#' @param verbose logical Verbosity
#' @return a status code
#' @export
run_numbat = function(
        count_mat, lambdas_ref, df_allele, gtf = NULL, genome = 'hg38', 
        out_dir = tempdir(), max_iter = 2, max_nni = 100, t = 1e-5, gamma = 20, min_LLR = 5,
        alpha = 1e-4, eps = 1e-5, max_entropy = 0.5, init_k = 3, min_cells = 50, tau = 0.3, nu = 1,
        max_cost = ncol(count_mat) * tau, n_cut = 0, min_depth = 0, plot_min_depth = 8, common_diploid = TRUE, min_overlap = 0.45, 
        ncores = 1, ncores_nni = ncores, random_init = FALSE, segs_loh = NULL, call_clonal_loh = FALSE, 
        verbose = TRUE, diploid_chroms = NULL, segs_consensus_fix = NULL, use_loh = NULL, min_genes = 10,
        skip_nj = FALSE, multi_allelic = TRUE, p_multi = 1-alpha, 
        plot = TRUE, check_convergence = FALSE, exclude_neu = TRUE
    ) {

    ######### Setup output folder #########
    dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
    logfile = glue('{out_dir}/log.txt')
    if (file.exists(logfile)) {file.remove(logfile)}
    log_appender(appender_file(logfile))

    ######### Basic checks #########
    if (is.null(gtf)) {
       if (genome == 'hg38') {
            gtf = gtf_hg38
        } else if (genome == 'hg19') {
            gtf = gtf_hg19
        } else if (genome == 'mm10') {
            gtf = gtf_mm10
        } else {
            stop('Genome version must be hg38, hg19, or mm10')
        } 
    } else{
        gtf = check_gtf_input(gtf)
    }
    
    count_mat = check_matrix(count_mat)
    df_allele = annotate_genes(df_allele, gtf)
    df_allele = check_allele_df(df_allele)
    lambdas_ref = check_exp_ref(lambdas_ref)

    # filter for annotated genes
    genes_annotated = unique(gtf$gene) %>% 
        intersect(rownames(count_mat)) %>%
        intersect(rownames(lambdas_ref))

    count_mat = count_mat[genes_annotated,,drop=FALSE]
    lambdas_ref = lambdas_ref[genes_annotated,,drop=FALSE]

    zero_cov = names(which(colSums(count_mat) == 0))
    if (length(zero_cov) > 0) {
        log_message(glue('Filtering out {length(zero_cov)} cells with 0 coverage'))
        count_mat = count_mat[,!colnames(count_mat) %in% zero_cov]
        df_allele = df_allele %>% filter(!cell %in% zero_cov)
    }

    # only keep cells that have a transcriptome
    df_allele = df_allele %>% filter(cell %in% colnames(count_mat))
    if (nrow(df_allele) == 0){
        stop('No matching cell names between count_mat and df_allele')
    }

    if ((!is.null(segs_loh)) & (!is.null(segs_consensus_fix))) {
        stop('Cannot specify both segs_loh and segs_consensus_fix')
    }

    # check provided consensus CNVs
    segs_consensus_fix = check_segs_fix(segs_consensus_fix)

    # check clonal LOH
    if (!is.null(segs_loh)) {
        if (call_clonal_loh) {
            stop('Cannot specify both segs_loh and call_clonal_loh')
        }
        segs_loh = check_segs_loh(segs_loh)
    }

    ######### Log parameters #########
    log_message(glue('
numbat {as.character(utils::packageVersion("numbat"))} | scistreer {as.character(utils::packageVersion("scistreer"))} | hahmmr {as.character(utils::packageVersion("hahmmr"))}

Input: {ncol(count_mat)} cells, genome = {genome}

Parameters:

  HMM & CNV detection
    t = {t} (HMM transition probability)
    gamma = {gamma} (dispersion for Beta-Binomial allele model)
    alpha = {alpha} (significance level for diploid detection)
    min_LLR = {min_LLR} (minimum log-likelihood ratio to call CNV)
    max_entropy = {max_entropy} (entropy threshold to filter CNVs)
    min_genes = {min_genes} (minimum genes per segment)
    min_overlap = {min_overlap} (minimum CNV overlap for merging)
    use_loh = {ifelse(is.null(use_loh), "auto", use_loh)} (include LOH in expression baseline)
    multi_allelic = {multi_allelic} (call multi-allelic CNVs)
    segs_loh = {ifelse(is.null(segs_loh), "None", "Given")} (pre-defined clonal LOH segments)
    segs_consensus_fix = {ifelse(is.null(segs_consensus_fix), "None", "Given")} (pre-defined consensus CNVs)
    call_clonal_loh = {call_clonal_loh} (detect clonal LOH segments)
    diploid_chroms = {ifelse(is.null(diploid_chroms), "None", "Given")} (known diploid chromosomes)
    common_diploid = {common_diploid} (find common diploid regions across pseudobulks)

  Phylogeny & clustering
    init_k = {init_k} (initial clusters for pseudobulk HMM)
    min_cells = {min_cells} (minimum cells per cluster)
    max_iter = {max_iter} (EM iterations)
    max_nni = {max_nni} (max NNI moves for tree optimization)
    max_cost = {round(max_cost, 1)} (likelihood threshold to collapse branches)
    n_cut = {n_cut} (number of phylogeny cuts to define subclones)
    tau = {tau} (factor for max_cost as function of cell count)
    skip_nj = {skip_nj} (skip neighbor-joining, use only UPGMA)
    check_convergence = {check_convergence} (stop early if CNVs converge)

  Allele data
    min_depth = {min_depth} (minimum allele depth)
    plot_min_depth = {plot_min_depth} (minimum depth for plotting)

  Compute
    ncores = {ncores} (cores for general parallelization)
    ncores_nni = {ncores_nni} (cores for NNI tree search)
    plot = {plot} (generate output plots)
'), verbose = verbose)

    log_mem()

    # Prevent threading conflicts that can cause segfaults on macOS
    # The Accelerate framework's internal threading can conflict with R's parallel operations
    if (Sys.info()["sysname"] == "Darwin") {
        Sys.setenv(VECLIB_MAXIMUM_THREADS = "1")
    }
    
    RhpcBLASctl::blas_set_num_threads(1)
    RhpcBLASctl::omp_set_num_threads(1)
    data.table::setDTthreads(1)

    ######## Initialization ########

    if (call_clonal_loh) {
        
        log_message('Calling segments with clonal LOH')

        bulk = get_bulk(
            count_mat = count_mat,
            lambdas_ref = lambdas_ref,
            df_allele = df_allele,
            gtf = gtf,
            min_depth = min_depth,
            nu = nu
        )

        segs_loh = bulk %>% detect_clonal_loh(t = t, min_depth = min_depth)

        if (!is.null(segs_loh)) {
            fwrite(segs_loh, glue('{out_dir}/segs_loh.tsv'), sep = '\t')
        } else {
            log_message('No segments with clonal LOH detected')
        }
    }

    log_message('Choosing reference profiles for each cell ...', verbose = verbose)
    sc_refs = choose_ref_cor(count_mat, lambdas_ref, gtf)
    saveRDS(sc_refs, glue('{out_dir}/sc_refs.rds'))
    log_message(glue('Reference profiles assigned for {length(sc_refs)} cells'), verbose = verbose)

    if (random_init) {

        log_message('Initializing with random tree...')
        n_cells = ncol(count_mat)
        dist_mat = matrix(rnorm(n_cells^2),nrow=n_cells)
        colnames(dist_mat) = colnames(count_mat)
        hc = hclust(as.dist(dist_mat), method = "ward.D2")

        saveRDS(hc, glue('{out_dir}/hc.rds'))

        # extract cell groupings
        subtrees = get_nodes_celltree(hc, cutree(hc, k = init_k))

    } else if (init_k == 1) {

        log_message('Initializing with all-cell pseudobulk ..', verbose = verbose)
        log_mem()

        subtrees = list(list('cells' = colnames(count_mat), 'size' = ncol(count_mat), 'sample' = 1))

    } else {

        log_message('Approximating initial clusters using smoothed expression ..', verbose = verbose)
        log_mem()

        clust = exp_hclust(
            count_mat = count_mat,
            lambdas_ref = lambdas_ref,
            gtf = gtf,
            sc_refs = sc_refs,
            ncores = ncores
        )

        hc = clust$hc

        log_message(glue('Writing {out_dir}/gexp_roll_wide.tsv.gz ...'), verbose = verbose)
        fwrite(
            data.table::as.data.table(clust$gexp_roll_wide, keep.rownames = 'cell'),
            glue('{out_dir}/gexp_roll_wide.tsv.gz'),
            sep = '\t',
            nThread = min(4, ncores)
        )

        saveRDS(hc, glue('{out_dir}/hc.rds'))

        # extract cell groupings
        subtrees = get_nodes_celltree(hc, cutree(hc, k = init_k))
        log_message(glue('Initial clustering: {init_k} groups'), verbose = verbose)

        if (plot) {
            start_time <- Sys.time()
            log_message(glue('Generating {out_dir}/exp_roll_clust.png ...'), verbose = verbose)
            p = plot_exp_roll(
                gexp_roll_wide = clust$gexp_roll_wide,
                hc = hc,
                k = init_k,
                gtf = gtf,
                n_sample = 1e4
            )
        
            ggsave(glue('{out_dir}/exp_roll_clust.png'), p, width = 8, height = 4, dpi = 200)
            elapsed <- round(as.numeric(difftime(Sys.time(), start_time, units = "secs")), 1)
            log_message(glue('Initial expression plot saved in {elapsed}s'), verbose = verbose)
        }

    }

    clones = purrr::keep(subtrees, function(x) x$sample %in% 1:init_k)

    segs_consensus_old = data.frame()

    ######## Begin iterations ########
    for (i in 1:max_iter) {

        log_message(glue('Iteration {i}'), verbose = verbose)
        log_mem()

        subtrees = purrr::keep(subtrees, function(x) x$size > min_cells)

        log_message(glue('Creating pseudobulk profiles for {length(subtrees)} groups ...'), verbose = verbose)
        start_time <- Sys.time()
        bulk_subtrees = make_group_bulks(
                groups = subtrees,
                count_mat = count_mat,
                df_allele = df_allele, 
                lambdas_ref = lambdas_ref,
                gtf = gtf,
                min_depth = min_depth,
                nu = nu,
                segs_loh = segs_loh,
                ncores = ncores)
        elapsed <- round(as.numeric(difftime(Sys.time(), start_time, units = "secs")), 1)
        log_message(glue('Pseudobulk profiles created in {elapsed} seconds'), verbose = verbose)

        # diagnostics
        if (i == 1) {
            bulk_subtrees %>% filter(sample == 0) %>% check_contam()
            bulk_subtrees %>% filter(sample == 0) %>% check_exp_noise()
        }

        if (is.null(segs_consensus_fix)) {

            log_message('Running HMM inference on pseudobulks ...', verbose = verbose)
            start_time <- Sys.time()
            bulk_subtrees = bulk_subtrees %>%
                run_group_hmms(
                    t = t,
                    gamma = gamma,
                    alpha = alpha,
                    nu = nu,
                    min_genes = min_genes,
                    common_diploid = common_diploid,
                    diploid_chroms = diploid_chroms,
                    ncores = ncores,
                    verbose = verbose)
            elapsed <- round(as.numeric(difftime(Sys.time(), start_time, units = "secs")), 1)
            log_message(glue('HMM inference completed in {elapsed} seconds'), verbose = verbose)

            fwrite(bulk_subtrees, glue('{out_dir}/bulk_subtrees_{i}.tsv.gz'), sep = '\t')
            
            if (plot) {
                log_message(glue('Generating {out_dir}/bulk_subtrees_{i}.png ...'), verbose = verbose)
                p = plot_bulks(bulk_subtrees, min_LLR = min_LLR, use_pos = TRUE, genome = genome, min_depth = plot_min_depth)
                ggsave(
                    glue('{out_dir}/bulk_subtrees_{i}.png'), p, 
                    width = 13, height = 2*length(unique(bulk_subtrees$sample)), dpi = 250
                )
            }

            # define consensus CNVs
            log_message('Finding consensus CNV segments ...', verbose = verbose)
            segs_consensus = bulk_subtrees %>% 
                get_segs_consensus(min_LLR = min_LLR, min_overlap = min_overlap, retest = TRUE)
            
            # check termination
            if (all(segs_consensus$cnv_state_post == 'neu')) {
                msg = 'No CNV remains after filtering by LLR in pseudobulks. Consider reducing min_LLR.'
                log_message(msg)
                return(msg)
            }

            # retest all segments on subtrees
            log_message('Retesting CNV segments on all pseudobulks ...', verbose = verbose)
            start_time <- Sys.time()
            bulk_subtrees = retest_bulks(
                    bulk_subtrees,
                    segs_consensus, 
                    diploid_chroms = diploid_chroms, 
                    gamma = gamma,
                    min_LLR = min_LLR,
                    ncores = ncores
                )
            elapsed <- round(as.numeric(difftime(Sys.time(), start_time, units = "secs")), 1)
            log_message(glue('Retesting completed in {elapsed} seconds'), verbose = verbose)

            fwrite(bulk_subtrees, glue('{out_dir}/bulk_subtrees_retest_{i}.tsv.gz'), sep = '\t')
            
            # find consensus CNVs again
            segs_consensus = bulk_subtrees %>%
                get_segs_consensus(min_LLR = min_LLR, min_overlap = min_overlap, retest = FALSE)

            # check termination again
            if (all(segs_consensus$cnv_state_post == 'neu')) {
                msg = 'No CNV remains after filtering by LLR in pseudobulks. Consider reducing min_LLR.'
                log_message(msg)
                return(msg)
            }

        } else {

            log_message('Using fixed consensus CNVs')
            segs_consensus = segs_consensus_fix

            bulk_subtrees = bulk_subtrees %>% 
                annot_consensus(segs_consensus) %>%
                annot_theta_mle() %>%
                classify_alleles()

        }

        # retest on clones
        clones = purrr::keep(clones, function(x) x$size > min_cells)

        if (length(clones) == 0) {
            msg = 'No clones remain after filtering by size. Consider reducing min_cells.'
            log_message(msg)
            return(msg)
        }

        bulk_clones = make_group_bulks(
                groups = clones,
                count_mat = count_mat,
                df_allele = df_allele, 
                lambdas_ref = lambdas_ref,
                gtf = gtf,
                min_depth = min_depth,
                nu = nu,
                segs_loh = segs_loh,
                ncores = ncores)

        bulk_clones = bulk_clones %>% 
            run_group_hmms(
                t = t,
                gamma = gamma,
                alpha = alpha,
                nu = nu,
                min_genes = min_genes,
                common_diploid = common_diploid,
                diploid_chroms = diploid_chroms,
                ncores = ncores,
                verbose = verbose,
                retest = FALSE)

        bulk_clones = retest_bulks(
            bulk_clones,
            segs_consensus,
            gamma = gamma,
            use_loh = use_loh,
            min_LLR = min_LLR,
            diploid_chroms = diploid_chroms,
            ncores = ncores)
        
        fwrite(bulk_clones, glue('{out_dir}/bulk_clones_{i}.tsv.gz'), sep = '\t')

        if (plot) {
            p = plot_bulks(bulk_clones, min_LLR = min_LLR, use_pos = TRUE, genome = genome, min_depth = plot_min_depth)
            ggsave(
                glue('{out_dir}/bulk_clones_{i}.png'), p, 
                width = 13, height = 2*length(unique(bulk_clones$sample)), dpi = 250
            )
        }

        # test for multi-allelic CNVs
        if (multi_allelic) {
            segs_consensus = test_multi_allelic(bulk_clones, segs_consensus, min_LLR = min_LLR, p_min = p_multi)
        }

        fwrite(segs_consensus, glue('{out_dir}/segs_consensus_{i}.tsv'), sep = '\t')
        
        ######## Evaluate CNV per cell ########
        log_message('Evaluating CNV per cell ..', verbose = verbose)
        log_mem()

        exp_post = get_exp_post(
            segs_consensus %>% mutate(cnv_state = ifelse(cnv_state == 'neu', cnv_state, cnv_state_post)),
            count_mat,
            lambdas_ref,
            use_loh = use_loh,
            segs_loh = segs_loh,
            gtf = gtf,
            sc_refs = sc_refs,
            ncores = ncores)

        start_time <- Sys.time()
        haplotype_post = get_haplotype_post(
            bulk_subtrees,
            segs_consensus %>% mutate(cnv_state = ifelse(cnv_state == 'neu', cnv_state, cnv_state_post))
        )
        elapsed <- round(as.numeric(difftime(Sys.time(), start_time, units = "secs")), 1)
        log_message(glue('Haplotype posteriors computed in {elapsed}s'), verbose = verbose)

        start_time <- Sys.time()
        allele_post = get_allele_post(
            df_allele, 
            haplotype_post, 
            segs_consensus %>% mutate(cnv_state = ifelse(cnv_state == 'neu', cnv_state, cnv_state_post))
        )
        elapsed <- round(as.numeric(difftime(Sys.time(), start_time, units = "secs")), 1)
        log_message(glue('Allele posteriors computed in {elapsed}s'), verbose = verbose)

        start_time <- Sys.time()
        joint_post = get_joint_post(
            exp_post,
            allele_post,
            segs_consensus)

        joint_post = joint_post %>%
            group_by(seg) %>%
            mutate(
                avg_entropy = mean(binary_entropy(p_cnv), na.rm = TRUE)
            ) %>%
            ungroup()
        elapsed <- round(as.numeric(difftime(Sys.time(), start_time, units = "secs")), 1)
        log_message(glue('Joint posteriors computed in {elapsed}s'), verbose = verbose)

        if (multi_allelic) {
            start_time <- Sys.time()
            log_message('Expanding allelic states..', verbose = verbose)
            exp_post = expand_states(exp_post, segs_consensus)
            allele_post = expand_states(allele_post, segs_consensus)
            joint_post = expand_states(joint_post, segs_consensus)
            elapsed <- round(as.numeric(difftime(Sys.time(), start_time, units = "secs")), 1)
            log_message(glue('Allelic states expanded in {elapsed}s'), verbose = verbose)
        }

        start_time <- Sys.time()
        fwrite(exp_post, glue('{out_dir}/exp_post_{i}.tsv'), sep = '\t')
        fwrite(allele_post, glue('{out_dir}/allele_post_{i}.tsv'), sep = '\t')
        fwrite(joint_post, glue('{out_dir}/joint_post_{i}.tsv'), sep = '\t')
        elapsed <- round(as.numeric(difftime(Sys.time(), start_time, units = "secs")), 1)
        log_message(glue('Posteriors written to disk in {elapsed}s'), verbose = verbose)

        ######## Build phylogeny ########
        log_message('Building phylogeny ..', verbose = verbose)
        log_mem()

        # filter CNVs
        joint_post_filtered = joint_post %>%
            filter(cnv_state != 'neu') %>%
            filter(avg_entropy < max_entropy & LLR > min_LLR)

        if (nrow(joint_post_filtered) == 0) {
            msg = 'No CNV remains after filtering by entropy in single cells. Consider increasing max_entropy.'
            log_message(msg)
            return(msg)
        } else {
            n_cnv = length(unique(joint_post_filtered$seg))
            log_message(glue('Using {n_cnv} CNVs to construct phylogeny'), verbose = verbose)
        }

        # construct genotype probability matrix
        p_min = 1e-10

        P = joint_post_filtered %>%
            mutate(p_cnv = pmax(pmin(p_cnv, 1-p_min), p_min)) %>%
            as.data.table %>%
            data.table::dcast(cell ~ seg, value.var = 'p_cnv', fill = 0.5) %>%
            tibble::column_to_rownames('cell') %>%
            as.matrix

        fwrite(
            data.table::as.data.table(P, keep.rownames = 'cell'),
            glue('{out_dir}/geno_{i}.tsv'),
            sep = '\t'
        )

        # contruct initial tree
        log_message(glue('Building tree for {nrow(P)} cells ({ncol(P)} segments) ...'), verbose = verbose)
        P_with_outgroup = rbind(P, 'outgroup' = 0)
        dist_mat = compute_dist_with_pca(P_with_outgroup, n_pcs = 100, ncores = ncores, verbose = verbose)

        log_message('Building UPGMA tree ...', verbose = verbose)
        treeUPGMA = upgma(dist_mat) %>%
            ape::root(outgroup = 'outgroup') %>%
            ape::drop.tip('outgroup') %>%
            reorder(order = 'postorder')

        saveRDS(treeUPGMA, glue('{out_dir}/treeUPGMA_{i}.rds'))

        UPGMA_score = score_tree(treeUPGMA, as.matrix(P))$l_tree
        tree_init = treeUPGMA

        # note that dist_mat gets modified by NJ
        if(!skip_nj){
            # Use phylobuild if available for faster NJ (especially for large datasets)
            use_fastnj <- requireNamespace("phylobuild", quietly = TRUE) && nrow(P) > 500
            if (use_fastnj) {
                log_message('Building NJ tree (RapidNJ) ...', verbose = verbose)
                treeNJ = phylobuild::fast_nj(dist_mat, method = "rapidnj") %>%
                    ape::root(outgroup = 'outgroup') %>%
                    ape::drop.tip('outgroup') %>%
                    reorder(order = 'postorder')
            } else {
                log_message('Building NJ tree ...', verbose = verbose)
                treeNJ = ape::nj(dist_mat) %>%
                    ape::root(outgroup = 'outgroup') %>%
                    ape::drop.tip('outgroup') %>%
                    reorder(order = 'postorder')
            }
            NJ_score = score_tree(treeNJ, as.matrix(P))$l_tree

            if (UPGMA_score > NJ_score) {
                log_message('Using UPGMA tree as seed..', verbose = verbose)
            } else {
                tree_init = treeNJ
                log_message('Using NJ tree as seed..', verbose = verbose)
            }
            saveRDS(treeNJ, glue('{out_dir}/treeNJ_{i}.rds'))
        } else {
            log_message('Only computing UPGMA..', verbose = verbose)
            log_message('Using UPGMA tree as seed..', verbose = verbose)
        }
        log_mem()

        # maximum likelihood tree search with NNI
        log_message(glue('Running NNI tree optimization (max {max_nni} moves, {ncores_nni} cores) ...'), verbose = verbose)
        start_time <- Sys.time()
        tree_list = perform_nni(tree_init, P, ncores = ncores_nni, eps = eps, max_iter = max_nni)
        elapsed <- round(as.numeric(difftime(Sys.time(), start_time, units = "secs")), 1)
        log_message(glue('NNI optimization completed in {elapsed} seconds ({length(tree_list)} iterations)'), verbose = verbose)
        saveRDS(tree_list, glue('{out_dir}/tree_list_{i}.rds'))
        treeML = tree_list[[length(tree_list)]]
        saveRDS(treeML, glue('{out_dir}/treeML_{i}.rds'))

        start_time <- Sys.time()
        gtree = get_gtree(treeML, P, n_cut = n_cut, max_cost = max_cost)
        saveRDS(gtree, glue('{out_dir}/tree_final_{i}.rds'))
        G_m = get_mut_graph(gtree) %>% label_genotype()
        saveRDS(G_m, glue('{out_dir}/mut_graph_{i}.rds'))
        elapsed <- round(as.numeric(difftime(Sys.time(), start_time, units = "secs")), 1)
        log_message(glue('Tree structure built in {elapsed}s'), verbose = verbose)

        start_time <- Sys.time()
        clone_post = get_clone_post(gtree, exp_post, allele_post)
        fwrite(clone_post, glue('{out_dir}/clone_post_{i}.tsv'), sep = '\t')
        elapsed <- round(as.numeric(difftime(Sys.time(), start_time, units = "secs")), 1)
        log_message(glue('Clone posteriors computed in {elapsed}s'), verbose = verbose)

        n_normal_cells = clone_post %>% filter(p_cnv < 0.5) %>% nrow()

        log_message(glue('Found {n_normal_cells} normal cells..'), verbose = verbose)

        if (plot) {
            start_time <- Sys.time()
            panel = plot_phylo_heatmap(
                gtree,
                joint_post,
                segs_consensus,
                clone_post,
                tip_length = 0.2,
                branch_width = 0.2,
                line_width = 0.1,
                clone_bar = TRUE
            )
        
            ggsave(glue('{out_dir}/panel_{i}.png'), panel, width = 7.5, height = 3.75, dpi = 250)
            elapsed <- round(as.numeric(difftime(Sys.time(), start_time, units = "secs")), 1)
            log_message(glue('Phylo heatmap saved in {elapsed}s'), verbose = verbose)
        }

        # form cell groupings using the obtained phylogeny
        start_time <- Sys.time()
        clone_to_node = setNames(V(G_m)$id, V(G_m)$clone)

        subtrees = lapply(1:vcount(G_m), function(c) {

            nodes = na.omit(igraph::dfs(G_m, root = c, unreachable = F)$order)
            
            G_m %>% 
            igraph::as_data_frame('vertices') %>%
            filter(id %in% nodes) %>%
            inner_join(clone_post, by = c('GT' = 'GT_opt')) %>%
            {list(sample = c, members = unique(.$GT), clones = unique(.$clone), cells = .$cell, size = length(.$cell))}
        })

        saveRDS(subtrees, glue('{out_dir}/subtrees_{i}.rds'))

        clones = clone_post %>% split(.$clone_opt) %>%
            purrr::map(function(c){list(sample = unique(c$clone_opt), members = unique(c$GT_opt), cells = c$cell, size = length(c$cell))})

        saveRDS(clones, glue('{out_dir}/clones_{i}.rds'))
        elapsed <- round(as.numeric(difftime(Sys.time(), start_time, units = "secs")), 1)
        log_message(glue('Cell groupings computed in {elapsed}s'), verbose = verbose)

        #### check convergence ####
        if (check_convergence) {

            converge = segs_equal(segs_consensus_old, segs_consensus)

            if (converge) {
                log_message('Convergence reached')
                break
            } else {
                segs_consensus_old = segs_consensus
            }

        }
    }

    # Output final subclone bulk profiles - logic can be simplified
    bulk_clones = make_group_bulks(
        groups = clones,
        count_mat = count_mat,
        df_allele = df_allele, 
        lambdas_ref = lambdas_ref,
        gtf = gtf,
        min_depth = min_depth,
        nu = nu,
        segs_loh = segs_loh,
        ncores = ncores)

    bulk_clones = bulk_clones %>% 
        run_group_hmms(
            t = t,
            gamma = gamma,
            alpha = alpha,
            nu = nu,
            min_genes = min_genes,
            common_diploid = FALSE,
            diploid_chroms = diploid_chroms,
            ncores = ncores,
            verbose = verbose,
            retest = FALSE)

    bulk_clones = retest_bulks(
        bulk_clones,
        segs_consensus,
        gamma = gamma,
        use_loh = use_loh,
        min_LLR = min_LLR,
        diploid_chroms = diploid_chroms,
        ncores = ncores)
    
    fwrite(bulk_clones, glue('{out_dir}/bulk_clones_final.tsv.gz'), sep = '\t')

    if (plot) {
        p = plot_bulks(bulk_clones, min_LLR = min_LLR, use_pos = TRUE, genome = genome, min_depth = plot_min_depth)
        ggsave(
            glue('{out_dir}/bulk_clones_final.png'), p, 
            width = 13, height = 2*length(unique(bulk_clones$sample)), dpi = 250
        )
    }
    
    log_message('All done!')

    # Create and return the Numbat object
    nb <- Numbat$new(out_dir = out_dir, i = max_iter, gtf = gtf)
    
    return(nb)
}

segs_equal = function(segs_1, segs_2) {
    
    cols = c('CHROM', 'seg', 'seg_start', 'seg_end', 'cnv_state_post')
    
    equal = isTRUE(all.equal(
        segs_1 %>% select(any_of(cols)), 
        segs_2 %>% select(any_of(cols))
    ))
    
    return(equal)
    
}

subtrees_equal = function(subtrees_1, subtrees_2) {
    isTRUE(all.equal(subtrees_1, subtrees_2))
}

#' Run smoothed expression-based hclust
#' @param count_mat dgCMatrix Gene counts
#' @param lambdas_ref matrix Reference expression profiles
#' @param gtf dataframe Transcript GTF
#' @param sc_refs named list Reference choices for single cells
#' @param window integer Sliding window size
#' @param chunk_size integer Number of cells per chunk for memory-efficient processing
#' @param ncores integer Number of cores
#' @param verbose logical Verbosity
#' @keywords internal 
exp_hclust = function(count_mat, lambdas_ref, gtf, sc_refs = NULL, window = 101, 
                      chunk_size = 2000, ncores = 1, verbose = TRUE) {

    count_mat = check_matrix(count_mat)
    
    if (is.null(sc_refs)) {
        sc_refs = choose_ref_cor(count_mat, lambdas_ref, gtf)
    }

    lambdas_bar = get_lambdas_bar(lambdas_ref, sc_refs, verbose = FALSE)

    # Use chunked version for memory efficiency
    gexp_roll_wide = smooth_expression_chunked(
        count_mat,
        lambdas_bar,
        gtf,
        window = window,
        chunk_size = chunk_size,
        verbose = verbose
    ) %>% t

    dist_mat = compute_dist_with_pca(gexp_roll_wide, n_pcs = 100, ncores = ncores, verbose = verbose)

    if (sum(is.na(dist_mat)) > 0) {
        log_warn('NAs in distance matrix, filling with 0s. Consider filtering out cells with low coverage.')
        dist_mat[is.na(dist_mat)] = 0
    }

    log_message('Running hierarchical clustering (ward.D2) ...', verbose = verbose)
    start_time <- Sys.time()
    hc = hclust(dist_mat, method = "ward.D2")
    elapsed <- round(as.numeric(difftime(Sys.time(), start_time, units = "secs")), 1)
    log_message(glue('Clustering completed in {elapsed} seconds'), verbose = verbose)

    return(list('gexp_roll_wide' = gexp_roll_wide, 'hc' = hc))
}

#' Make a group of pseudobulks
#' @param groups list Contains fields named "sample", "cells", "size", "members"
#' @param count_mat dgCMatrix Gene counts
#' @param df_allele dataframe Alelle counts
#' @param lambdas_ref matrix Reference expression profiles
#' @param gtf dataframe Transcript GTF
#' @param min_depth integer Minimum allele depth to include
#' @param segs_loh dataframe Segments with clonal LOH to be excluded
#' @param ncores integer Number of cores
#' @return dataframe Pseudobulk profiles
#' @keywords internal 
make_group_bulks = function(groups, count_mat, df_allele, lambdas_ref, gtf, min_depth = 0, nu = 1, segs_loh = NULL, ncores = NULL) {
    
    if (length(groups) == 0) {
        return(data.frame())
    }

    ncores = ifelse(is.null(ncores), length(groups), ncores)

    results = mclapply(
            groups,
            mc.cores = ncores,
            function(g) {
                get_bulk(
                    count_mat = count_mat,
                    df_allele = df_allele,
                    subset = g$cells,
                    lambdas_ref = lambdas_ref,
                    gtf = gtf,
                    min_depth = min_depth,
                    nu = nu,
                    segs_loh = segs_loh
                ) %>%
                mutate(
                    n_cells = g$size,
                    members = paste0(g$members, collapse = ';'),
                    sample = g$sample
                )
        })

    bad = sapply(results, inherits, what = "try-error")

    if (any(bad)) {
        log_error(glue('job {paste(which(bad), collapse = ",")} failed'))
        log_error(results[bad][[1]])
    }

    # unify marker index
    bulks = results %>% 
        rbindlist() %>%
        arrange(CHROM, POS) %>%
        mutate(snp_id = factor(snp_id, unique(snp_id))) %>%
        mutate(snp_index = as.integer(snp_id)) %>%
        arrange(sample)

    return(bulks)
}

#' Run multiple HMMs 
#' @param bulks dataframe Pseudobulk profiles
#' @param gamma numeric Dispersion parameter for the Beta-Binomial allele model
#' @param t numeric Transition probability
#' @param alpha numeric P value cut-off to determine segment clusters in find_diploid
#' @param common_diploid logical Whether to find common diploid regions between pseudobulks
#' @param diploid_chroms character vector Known diploid chromosomes to use as baseline 
#' @param retest logcial Whether to retest CNVs
#' @param run_hmm logical Whether to run HMM segments or just retest
#' @param ncores integer Number of cores
#' @param allele_only logical Whether only use allele data to run HMM
#' @keywords internal
run_group_hmms = function(
    bulks, t = 1e-4, gamma = 20, alpha = 1e-4, min_genes = 10, nu = 1,
    common_diploid = TRUE, diploid_chroms = NULL, allele_only = FALSE, retest = TRUE, run_hmm = TRUE,
    exclude_neu = TRUE, ncores = 1, verbose = FALSE, debug = FALSE
) {

    # drop samples with no allele data
    bulks = bulks %>% group_by(sample) %>% filter(sum(!is.na(DP)) > 0) %>% ungroup()

    if (nrow(bulks) == 0) {
        return(data.frame())
    }

    n_groups = length(unique(bulks$sample))

    if (verbose) {
        log_message(glue('Running HMMs on {n_groups} cell groups..'))
    }

    # find common diploid region
    if (!run_hmm) {
        find_diploid = FALSE
    } else if (common_diploid & is.null(diploid_chroms)) {
        bulks = find_common_diploid(bulks, gamma = gamma, alpha = alpha, ncores = ncores)
        find_diploid = FALSE
    } else {
        find_diploid = TRUE
    }

    results = mclapply(
        bulks %>% split(.$sample),
        mc.cores = ncores,
        function(bulk) {
            bulk %>% analyze_bulk(
                t = t,
                gamma = gamma, 
                nu = nu,
                find_diploid = find_diploid, 
                run_hmm = run_hmm,
                allele_only = allele_only, 
                diploid_chroms = diploid_chroms,
                min_genes = min_genes,
                retest = retest, 
                verbose = verbose,
                exclude_neu = exclude_neu
            )
    })
                
    bad = sapply(results, inherits, what = "try-error")

    if (any(bad)) {
        log_error(results[bad][[1]])
        stop(results[bad][[1]])
    }

    bulks = results %>% 
        rbindlist() %>%
        group_by(seg, sample) %>%
        mutate(
            seg_start_index = min(snp_index),
            seg_end_index = max(snp_index)
        ) %>%
        ungroup()

    return(bulks)
}

#' Extract consensus CNV segments
#' @param bulks dataframe Pseudobulks
#' @param min_LLR numeric LLR threshold to filter CNVs 
#' @param min_overlap numeric Minimum overlap fraction to determine count two events as as overlapping
#' @return dataframe Consensus segments
#' @keywords internal
get_segs_consensus = function(bulks, min_LLR = 5, min_overlap = 0.45, retest = TRUE) {

    if (!'sample' %in% colnames(bulks)) {
        bulks$sample = 1
    }

    info_cols = c('sample', 'CHROM', 'seg', 'cnv_state', 'cnv_state_post',
            'seg_start', 'seg_end', 'seg_start_index', 'seg_end_index',
            'theta_mle', 'theta_sigma', 'phi_mle', 'phi_sigma', 
            'p_loh', 'p_del', 'p_amp', 'p_bamp', 'p_bdel',
            'LLR', 'LLR_y', 'LLR_x', 'n_genes', 'n_snps')

    # all possible aberrant segments
    segs_all = bulks %>% 
        group_by(sample, seg, CHROM) %>%
        mutate(seg_start = min(POS), seg_end = max(POS)) %>%
        filter(seg_start != seg_end) %>%
        ungroup() %>%
        select(any_of(info_cols)) %>%
        distinct() %>%
        mutate(cnv_state = ifelse(LLR < min_LLR | is.na(LLR), 'neu', cnv_state))

    # confident aberrant segments
    segs_star = segs_all %>% 
        filter(cnv_state != 'neu') %>%
        resolve_cnvs(
            min_overlap = min_overlap
        )

    if (retest) {

        # union of all aberrant segs
        segs_cnv = segs_all %>% 
            filter(cnv_state != 'neu') %>%
            arrange(CHROM) %>%
            {GenomicRanges::GRanges(
                seqnames = .$CHROM,
                IRanges::IRanges(start = .$seg_start,
                    end = .$seg_end)
            )} %>%
            GenomicRanges::reduce() %>%
            as.data.frame() %>%
            select(CHROM = seqnames, seg_start = start, seg_end = end)

        # segs to be retested
        segs_retest = GenomicRanges::setdiff(
            segs_cnv %>% 
                {GenomicRanges::GRanges(
                    seqnames = .$CHROM,
                    IRanges::IRanges(start = .$seg_start,
                        end = .$seg_end)
            )},
            segs_star %>% 
                {GenomicRanges::GRanges(
                    seqnames = .$CHROM,
                    IRanges::IRanges(start = .$seg_start,
                        end = .$seg_end)
                )},
            ) %>%
            suppressWarnings() %>%
            as.data.frame() %>%
            select(CHROM = seqnames, seg_start = start, seg_end = end) %>%
            filter(seg_end - seg_start > 0) %>%
            mutate(cnv_state = 'retest', cnv_state_post = 'retest')

    } else {
        segs_retest = data.frame()
    }

    # union of neutral segments
    segs_neu = segs_all %>%
        filter(cnv_state == 'neu') %>%
        arrange(CHROM) %>%
        {GenomicRanges::GRanges(
            seqnames = .$CHROM,
            IRanges::IRanges(start = .$seg_start,
                end = .$seg_end)
        )} %>%
        GenomicRanges::reduce() %>%
        as.data.frame() %>%
        select(CHROM = seqnames, seg_start = start, seg_end = end) %>%
        mutate(seg_length = seg_end - seg_start)
    
    if (all(segs_all$cnv_state == 'neu')){
        segs_neu = segs_neu %>% 
            arrange(CHROM) %>%
            group_by(CHROM) %>%
            mutate(
                seg = paste0(CHROM, generate_postfix(1:n())),
                cnv_state = 'neu', 
                cnv_state_post = 'neu'
            ) %>% 
            ungroup()
        return(segs_neu)
    }
    
    segs_consensus = bind_rows(segs_star, segs_retest) %>%
        fill_neu_segs(segs_neu) %>%
        mutate(cnv_state_post = ifelse(cnv_state == 'neu', cnv_state, cnv_state_post))

    return(segs_consensus)

}

#' Fill neutral regions into consensus segments
#' @param segs_consensus dataframe CNV segments from multiple samples
#' @param segs_neu dataframe Neutral segments
#' @return dataframe Collections of neutral and aberrant segments with no gaps
#' @keywords internal
fill_neu_segs = function(segs_consensus, segs_neu) {
    
    # take complement of consensus aberrant segs
    gaps = GenomicRanges::setdiff(
        segs_neu %>% 
            {GenomicRanges::GRanges(
                seqnames = .$CHROM,
                IRanges::IRanges(start = .$seg_start,
                    end = .$seg_end)
        )},
        segs_consensus %>% 
            {GenomicRanges::GRanges(
                seqnames = .$CHROM,
                IRanges::IRanges(start = .$seg_start,
                       end = .$seg_end)
            )},
        ) %>%
        suppressWarnings() %>%
        as.data.frame() %>%
        select(CHROM = seqnames, seg_start = start, seg_end = end) %>%
        mutate(seg_length = seg_end - seg_start) %>%
        filter(seg_length > 0)

    segs_consensus = segs_consensus %>%
        mutate(seg_length = seg_end - seg_start) %>%
        bind_rows(gaps) %>% 
        mutate(cnv_state = tidyr::replace_na(cnv_state, 'neu')) %>%
        arrange(CHROM, seg_start) %>%
        group_by(CHROM) %>%
        mutate(seg_cons = paste0(CHROM, generate_postfix(1:n()))) %>%
        ungroup() %>%
        mutate(CHROM = factor(CHROM, 1:22)) %>%
        arrange(CHROM)
    
    return(segs_consensus)
}

#' Map cells to the phylogeny (or genotypes) based on CNV posteriors
#' @param gtree tbl_graph A cell lineage tree
#' @param exp_post dataframe Expression posteriors
#' @param allele_post dataframe Allele posteriors
#' @return dataframe Clone posteriors
#' @keywords internal
get_clone_post = function(gtree, exp_post, allele_post) {

    clones = gtree %>%
        activate(nodes) %>%
        data.frame() %>% 
        # mutate(GT = ifelse(compartment == 'normal', '', GT)) %>%
        group_by(GT, clone, compartment) %>%
        summarise(
            clone_size = sum(leaf),
            .groups = 'drop'
        )
    
    # add the normal genotype if not in the tree
    if (min(clones$clone) > 1) {
        clones = clones %>% 
            add_row(.before = 1, GT = '', clone = 1, compartment = 'normal', clone_size = 0)
    }

    clone_segs = clones %>%
        mutate(
            prior_clone = ifelse(GT == '', 0.5, 0.5/(length(unique(GT)) - 1))
        ) %>%
        mutate(seg = GT) %>%
        tidyr::separate_rows(seg, sep = ',') %>%
        mutate(I = 1) %>%
        tidyr::complete(
            seg,
            tidyr::nesting(GT, clone, compartment, prior_clone, clone_size),
            fill = list('I' = 0)
        ) %>% 
        filter(seg != '')

    clone_post = full_join(
            exp_post %>%
                filter(cnv_state != 'neu') %>%
                inner_join(clone_segs, by = c('seg' = 'seg')) %>%
                mutate(l_clone = ifelse(I == 1, Z_cnv, Z_n)) %>%
                group_by(cell, clone, GT, prior_clone) %>%
                summarise(
                    l_clone_x = sum(l_clone),
                    .groups = 'drop'
                ),
            allele_post %>%
                filter(cnv_state != 'neu') %>%
                inner_join(clone_segs, by = c('seg' = 'seg')) %>%
                mutate(l_clone = ifelse(I == 1, Z_cnv, Z_n)) %>%
                group_by(cell, clone, GT, prior_clone) %>%
                summarise(
                    l_clone_y = sum(l_clone),
                    .groups = 'drop'
                ),
            by = c("cell", "clone", "GT", "prior_clone")
        ) %>%
        mutate(
            l_clone_y = ifelse(is.na(l_clone_y), 0, l_clone_y),
            l_clone_x = ifelse(is.na(l_clone_x), 0, l_clone_x)
        ) %>%
        group_by(cell) %>%
        mutate(
            Z_clone = log(prior_clone) + l_clone_x + l_clone_y,
            Z_clone_x = log(prior_clone) + l_clone_x,
            Z_clone_y = log(prior_clone) + l_clone_y,
            p = exp(Z_clone - logSumExp(Z_clone)),
            p_x = exp(Z_clone_x - logSumExp(Z_clone_x)),
            p_y = exp(Z_clone_y - logSumExp(Z_clone_y))
        ) %>%
        mutate(
            clone_opt = clone[which.max(p)],
            GT_opt = GT[which.max(p)],
            p_opt = max(p)
        ) %>%
        as.data.table() %>%
        data.table::dcast(cell + clone_opt + GT_opt + p_opt ~ clone, value.var = c('p', 'p_x', 'p_y'))

    tumor_clones = clones %>% 
        filter(compartment == 'tumor') %>%
        pull(clone)

    # Use data.table syntax for column selection (with=FALSE needed for variable column names)
    clone_post[, p_cnv := rowSums(.SD, na.rm = TRUE), .SDcols = paste0('p_', tumor_clones)]
    clone_post[, p_cnv_x := rowSums(.SD, na.rm = TRUE), .SDcols = paste0('p_x_', tumor_clones)]
    clone_post[, p_cnv_y := rowSums(.SD, na.rm = TRUE), .SDcols = paste0('p_y_', tumor_clones)]

    clone_post = clone_post %>% mutate(compartment_opt = ifelse(p_cnv > 0.5, 'tumor', 'normal'))
    
    return(clone_post)
    
}

#' Get unique CNVs from set of segments
#' @param segs_all dataframe CNV segments from multiple samples
#' @param min_overlap numeric scalar Minimum overlap fraction to determine count two events as as overlapping
#' @return dataframe Consensus CNV segments
#' @keywords internal 
resolve_cnvs = function(segs_all, min_overlap = 0.5, debug = FALSE) {

    if (nrow(segs_all) == 0) {
        return(segs_all)
    }
            
    V = segs_all %>% ungroup() %>% mutate(vertex = 1:n(), .before = 1)

    E = segs_all %>% {GenomicRanges::GRanges(
            seqnames = .$CHROM,
            IRanges::IRanges(start = .$seg_start_index,
                end = .$seg_end_index)
        )} %>%
        GenomicRanges::findOverlaps(., .) %>%
        as.data.frame %>%
        setNames(c('from', 'to')) %>% 
        filter(from != to) %>%
        mutate(vp = paste0(pmin(from, to), ',', pmax(from, to))) %>%
        distinct(vp, .keep_all = TRUE)

    # cut some edges with weak overlaps
    E = E %>% 
        left_join(
            V %>% select(from = vertex, start_x = seg_start_index, end_x = seg_end_index),
            by = 'from'
        ) %>%
        left_join(
            V %>% select(to = vertex, start_y = seg_start_index, end_y = seg_end_index),
            by = 'to'
        ) %>%
        mutate(
            len_x = end_x - start_x,
            len_y = end_y - start_y,
            len_overlap = pmin(end_x, end_y) - pmax(start_x, start_y),
            frac_overlap_x = len_overlap/len_x,
            frac_overlap_y = len_overlap/len_y
        ) %>%
        filter(!(frac_overlap_x < min_overlap & frac_overlap_y < min_overlap))

    G = igraph::graph_from_data_frame(d=E, vertices=V, directed=FALSE)

    segs_all = segs_all %>% mutate(component = igraph::components(G)$membership)

    segs_consensus = segs_all %>% group_by(component, sample) %>%
        mutate(LLR_sample = max(LLR_x + LLR_y)) %>%
        arrange(CHROM, component, -LLR_sample) %>%
        group_by(component) %>%
        filter(sample == sample[which.max(LLR_sample)])

    segs_consensus = segs_consensus %>% arrange(CHROM, seg_start) %>%
        mutate(CHROM = factor(CHROM, 1:22))
    
    if (debug) {
        return(list('G' = G, 'segs_consensus' = segs_consensus))
    }
    
    return(segs_consensus)
}

#' get the single cell expression likelihoods
#' @param exp_counts dataframe Single-cell expression counts (CHROM, seg, cnv_state, gene, Y_obs, lambda_ref)
#' @param diploid_chroms character vector Known diploid chromosomes
#' @param use_loh logical Whether to include CNLOH regions in baseline
#' @return dataframe Single-cell CNV likelihood scores
#' @keywords internal
get_exp_likelihoods = function(exp_counts, diploid_chroms = NULL, use_loh = FALSE, depth_obs = NULL, mu = NULL, sigma = NULL) {
    
    # Use base R filtering for speed (avoid dplyr overhead in hot loop)
    valid_idx = !is.na(exp_counts$Y_obs) & exp_counts$lambda_ref > 0
    exp_counts = exp_counts[valid_idx, , drop = FALSE]
    
    if (is.null(depth_obs)){
        depth_obs = sum(exp_counts$Y_obs)
    }

    if (use_loh) {
        ref_states = c('neu', 'loh')
    } else {
        ref_states = c('neu')
    }

    if (is.null(mu) | is.null(sigma)) {
        if (!is.null(diploid_chroms)) {
            diploid_idx = !exp_counts$loh & exp_counts$CHROM %in% diploid_chroms
        } else {
            diploid_idx = !exp_counts$loh & exp_counts$cnv_state %in% ref_states
        }
        exp_counts_diploid = exp_counts[diploid_idx, , drop = FALSE]

        # Use Laplace approximation for ~11x speedup with <0.02% error
        fit = fit_lnpois_laplace(exp_counts_diploid$Y_obs, exp_counts_diploid$lambda_ref, depth_obs)
        mu = fit[1]
        sigma = fit[2]
    }

    # Filter to non-neutral segments for likelihood calculation
    cnv_idx = exp_counts$cnv_state != 'neu'
    exp_cnv = exp_counts[cnv_idx, , drop = FALSE]
    
    if (nrow(exp_cnv) == 0) {
        return(data.frame(
            CHROM = character(0), seg = character(0), cnv_state = character(0),
            n = integer(0), phi_mle = numeric(0), 
            l11 = numeric(0), l20 = numeric(0), l10 = numeric(0),
            l21 = numeric(0), l31 = numeric(0), l22 = numeric(0),
            l32 = numeric(0), l00 = numeric(0), mu = numeric(0), sigma = numeric(0)
        ))
    }
    
    # Use data.table for fast grouped operations
    dt = data.table::as.data.table(exp_cnv)
    
    # Use Laplace approximation for ~11x speedup with <0.02% error
    res = dt[, {
        Y = Y_obs
        lref = lambda_ref
        n_genes = .N
        phi_mle_val = calc_phi_mle_laplace(Y, lref, depth_obs, mu, sigma, lower = 0.1, upper = 10)
        l11_val = l_lnpois_laplace(Y, lref, depth_obs, mu, sigma, phi = 1)
        
        list(
            n = n_genes,
            phi_mle = phi_mle_val,
            l11 = l11_val,
            l20 = l11_val,
            l10 = l_lnpois_laplace(Y, lref, depth_obs, mu, sigma, phi = 0.5),
            l21 = l_lnpois_laplace(Y, lref, depth_obs, mu, sigma, phi = 1.5),
            l31 = l_lnpois_laplace(Y, lref, depth_obs, mu, sigma, phi = 2),
            l22 = l_lnpois_laplace(Y, lref, depth_obs, mu, sigma, phi = 2),
            l32 = l_lnpois_laplace(Y, lref, depth_obs, mu, sigma, phi = 2.5),
            l00 = l_lnpois_laplace(Y, lref, depth_obs, mu, sigma, phi = 0.25),
            mu = mu,
            sigma = sigma
        )
    }, by = .(CHROM, seg, cnv_state)]
    
    return(as.data.frame(res))
}

#' Streamlined expression likelihood computation (internal helper)
#' 
#' Optimized version that uses pre-computed indices and avoids data.frame construction.
#' @param Y_obs numeric vector of observed counts (already filtered to valid genes)
#' @param lambda_ref numeric vector of reference lambdas (already filtered)
#' @param depth_obs numeric total depth for this cell
#' @param group_idx list of integer vectors, each containing row indices for a segment group
#' @param group_info data.frame with CHROM, seg, cnv_state for each group
#' @param diploid_idx logical vector indicating diploid genes (for fitting)
#' @param cnv_idx logical vector indicating non-neutral genes (for likelihood calc)
#' @return data.frame with likelihood results
#' @keywords internal
get_exp_likelihoods_fast = function(Y_obs, lambda_ref, depth_obs, group_idx, group_info, 
                                     diploid_idx, cnv_idx) {
    
    # Fit mu/sigma on diploid genes using Laplace approximation
    Y_diploid = Y_obs[diploid_idx]
    lambda_diploid = lambda_ref[diploid_idx]
    fit = fit_lnpois_laplace(Y_diploid, lambda_diploid, depth_obs)
    mu = fit[1]
    sigma = fit[2]
    
    # Compute likelihoods for each CNV segment group
    n_groups = nrow(group_info)
    
    # Pre-allocate result vectors
    n_vec = integer(n_groups)
    phi_mle_vec = numeric(n_groups)
    l11_vec = numeric(n_groups)
    l10_vec = numeric(n_groups)
    l21_vec = numeric(n_groups)
    l31_vec = numeric(n_groups)
    l32_vec = numeric(n_groups)
    l00_vec = numeric(n_groups)
    
    # Use Laplace approximation for ~11x speedup with <0.02% error
    for (i in seq_len(n_groups)) {
        idx = group_idx[[i]]
        Y = Y_obs[idx]
        lref = lambda_ref[idx]
        
        n_vec[i] = length(idx)
        phi_mle_vec[i] = calc_phi_mle_laplace(Y, lref, depth_obs, mu, sigma, lower = 0.1, upper = 10)
        l11_vec[i] = l_lnpois_laplace(Y, lref, depth_obs, mu, sigma, phi = 1)
        l10_vec[i] = l_lnpois_laplace(Y, lref, depth_obs, mu, sigma, phi = 0.5)
        l21_vec[i] = l_lnpois_laplace(Y, lref, depth_obs, mu, sigma, phi = 1.5)
        l31_vec[i] = l_lnpois_laplace(Y, lref, depth_obs, mu, sigma, phi = 2)
        l32_vec[i] = l_lnpois_laplace(Y, lref, depth_obs, mu, sigma, phi = 2.5)
        l00_vec[i] = l_lnpois_laplace(Y, lref, depth_obs, mu, sigma, phi = 0.25)
    }
    
    data.frame(
        CHROM = group_info$CHROM,
        seg = group_info$seg,
        cnv_state = group_info$cnv_state,
        n = n_vec,
        phi_mle = phi_mle_vec,
        l11 = l11_vec,
        l20 = l11_vec,
        l10 = l10_vec,
        l21 = l21_vec,
        l31 = l31_vec,
        l22 = l31_vec,
        l32 = l32_vec,
        l00 = l00_vec,
        mu = mu,
        sigma = sigma,
        stringsAsFactors = FALSE
    )
}

#' get the single cell expression data (sparse-aware version)
#' @param segs_consensus dataframe Consensus segments
#' @param count_mat dgCMatrix gene expression count matrix
#' @param gtf dataframe Transcript gtf
#' @param segs_loh dataframe Segments with clonal LOH (optional)
#' @return list with 'counts' (sparse matrix) and 'metadata' (data frame)
#' @keywords internal
get_exp_sc = function(segs_consensus, count_mat, gtf, segs_loh = NULL) {

    gene_seg = GenomicRanges::findOverlaps(
            gtf %>% {GenomicRanges::GRanges(
                seqnames = .$CHROM,
                IRanges::IRanges(start = .$gene_start,
                       end = .$gene_end)
            )}, 
            segs_consensus %>% {GenomicRanges::GRanges(
                seqnames = .$CHROM,
                IRanges::IRanges(start = .$seg_start,
                       end = .$seg_end)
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
        distinct(gene, `.keep_all` = TRUE) 

    # Subset to genes present in count_mat
    genes_keep = intersect(rownames(count_mat), gene_seg$gene)
    
    # Keep matrix SPARSE - just subset rows (no dense conversion!)
    count_mat_subset = count_mat[genes_keep, , drop = FALSE]
    
    # Create metadata separately (this is small, ~n_genes rows)
    gene_metadata = gene_seg %>% 
        filter(gene %in% genes_keep) %>%
        select(CHROM, gene, seg = seg_cons, seg_start, seg_end, gene_start, cnv_state)
    
    # Ensure metadata is in same order as matrix rows
    gene_metadata = gene_metadata[match(rownames(count_mat_subset), gene_metadata$gene), ]
    
    # Arrange by genomic position and add indices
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
    
    # Handle LOH regions (on metadata only)
    if (is.null(segs_loh)) {
        gene_metadata = gene_metadata %>% mutate(loh = FALSE)
    } else {
        log_message('Excluding clonal LOH regions .. ')
        genes_loh_overlaps = GenomicRanges::findOverlaps(
            gene_metadata %>% {GenomicRanges::GRanges(
                seqnames = .$CHROM,
                IRanges::IRanges(start = .$gene_start, end = .$gene_start)
            )}, 
            segs_loh %>% {GenomicRanges::GRanges(
                seqnames = .$CHROM,
                IRanges::IRanges(start = .$seg_start, end = .$seg_end)
            )}
        )
        genes_loh = S4Vectors::queryHits(genes_loh_overlaps)
        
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

# exclude genes in clonal LOH regions
exclude_loh = function(exp_sc, segs_loh = NULL) {

    if (is.null(segs_loh)) {
        exp_sc = exp_sc %>% mutate(loh = FALSE)
    } else {
        log_message('Excluding clonal LOH regions .. ')
        
        genes_loh = GenomicRanges::findOverlaps(
                exp_sc %>% {GenomicRanges::GRanges(
                    seqnames = .$CHROM,
                    IRanges::IRanges(start = .$gene_start,
                        end = .$gene_start)
                )}, 
                segs_loh %>% {GenomicRanges::GRanges(
                    seqnames = .$CHROM,
                    IRanges::IRanges(start = .$seg_start,
                        end = .$seg_end)
                )}
            ) %>%
            as.data.frame() %>% 
            setNames(c('gene_index', 'seg_index')) %>%
            left_join(
                exp_sc %>% mutate(gene_index = 1:n()),
                by = c('gene_index')
            ) %>%
            pull(gene)
        
        exp_sc = exp_sc %>% mutate(loh = gene %in% genes_loh) 
    }
    
    return(exp_sc)
    
}

#' Prepare data structures for Rust bulk computation
#' @param exp_sc list Sparse expression data from get_exp_sc
#' @param sc_refs named vector Cell to reference mapping
#' @param lambdas_ref matrix Reference lambda matrix
#' @param ref_precomputed list Pre-computed indices per reference
#' @param cells character vector Cell names
#' @return list Data structures for Rust function
#' @keywords internal
prepare_rust_data = function(exp_sc, sc_refs, lambdas_ref, ref_precomputed, cells, metadata_df) {
    # Extract sparse matrix components (0-indexed for Rust)
    counts = exp_sc$counts[, cells, drop = FALSE]
    counts_i = as.integer(counts@i)  # Already 0-indexed
    counts_p = as.integer(counts@p)
    counts_x = as.numeric(counts@x)
    
    n_genes = nrow(counts)
    n_cells = length(cells)
    
    # Build reference-to-index mapping
    unique_refs = names(ref_precomputed)
    ref_to_idx = setNames(seq_along(unique_refs) - 1L, unique_refs)  # 0-indexed
    
    # Cell to ref index (0-indexed)
    cell_ref_idx = as.integer(ref_to_idx[sc_refs[cells]])
    
    # Build lambda_refs matrix (genes x refs)
    gene_vec = metadata_df$gene
    lambda_refs = matrix(0, nrow = n_genes, ncol = length(unique_refs))
    for (i in seq_along(unique_refs)) {
        ref = unique_refs[i]
        lambda_refs[, i] = lambdas_ref[gene_vec, ref]
    }
    
    # Flatten valid_idx, diploid_mask per reference
    valid_idx_data = integer(0)
    valid_idx_offsets = integer(length(unique_refs))
    valid_idx_lengths = integer(length(unique_refs))
    diploid_mask_data = integer(0)
    
    for (i in seq_along(unique_refs)) {
        ref = unique_refs[i]
        precomp = ref_precomputed[[ref]]
        
        valid_idx_offsets[i] = length(valid_idx_data)
        valid_idx_lengths[i] = length(precomp$valid_lambda_idx)
        
        # Convert to 0-indexed
        valid_idx_data = c(valid_idx_data, as.integer(precomp$valid_lambda_idx - 1L))
        diploid_mask_data = c(diploid_mask_data, as.integer(precomp$diploid_mask))
    }
    
    # Flatten group structures
    group_gene_idx_data = integer(0)
    group_offsets = integer(0)
    group_lengths = integer(0)
    group_ref_idx = integer(0)
    group_chrom = integer(0)
    group_seg = integer(0)
    group_cnv_state = integer(0)
    
    # Create factor levels for encoding strings as integers
    all_chroms = unique(unlist(lapply(ref_precomputed, function(p) p$group_info$CHROM)))
    all_segs = unique(unlist(lapply(ref_precomputed, function(p) p$group_info$seg)))
    all_cnv_states = unique(unlist(lapply(ref_precomputed, function(p) p$group_info$cnv_state)))
    
    chrom_levels = setNames(seq_along(all_chroms) - 1L, all_chroms)
    seg_levels = setNames(seq_along(all_segs) - 1L, all_segs)
    cnv_state_levels = setNames(seq_along(all_cnv_states) - 1L, all_cnv_states)
    
    for (i in seq_along(unique_refs)) {
        ref = unique_refs[i]
        precomp = ref_precomputed[[ref]]
        
        if (nrow(precomp$group_info) == 0) next
        
        for (g in seq_len(nrow(precomp$group_info))) {
            group_offsets = c(group_offsets, length(group_gene_idx_data))
            
            # Get gene indices for this group (convert to 0-indexed absolute gene indices)
            cnv_subset_idx = precomp$group_idx[[g]]
            # cnv_local_idx contains indices into valid_lambda space
            valid_lambda_positions = precomp$cnv_local_idx[cnv_subset_idx]
            # Convert to absolute gene indices (0-indexed)
            gene_indices = precomp$valid_lambda_idx[valid_lambda_positions] - 1L
            
            group_gene_idx_data = c(group_gene_idx_data, as.integer(gene_indices))
            group_lengths = c(group_lengths, length(gene_indices))
            group_ref_idx = c(group_ref_idx, i - 1L)  # 0-indexed ref
            
            # Encode strings as integers
            group_chrom = c(group_chrom, chrom_levels[precomp$group_info$CHROM[g]])
            group_seg = c(group_seg, seg_levels[precomp$group_info$seg[g]])
            group_cnv_state = c(group_cnv_state, cnv_state_levels[precomp$group_info$cnv_state[g]])
        }
    }
    
    list(
        counts_i = counts_i,
        counts_p = counts_p,
        counts_x = counts_x,
        lambda_refs = lambda_refs,
        cell_ref_idx = cell_ref_idx,
        n_genes = as.integer(n_genes),
        n_cells = as.integer(n_cells),
        valid_idx_data = as.integer(valid_idx_data),
        valid_idx_offsets = as.integer(valid_idx_offsets),
        valid_idx_lengths = as.integer(valid_idx_lengths),
        diploid_mask_data = as.integer(diploid_mask_data),
        group_gene_idx_data = as.integer(group_gene_idx_data),
        group_offsets = as.integer(group_offsets),
        group_lengths = as.integer(group_lengths),
        group_ref_idx = as.integer(group_ref_idx),
        group_chrom = as.integer(group_chrom),
        group_seg = as.integer(group_seg),
        group_cnv_state = as.integer(group_cnv_state),
        # For unpacking results
        cells = cells,
        unique_refs = unique_refs,
        all_chroms = all_chroms,
        all_segs = all_segs,
        all_cnv_states = all_cnv_states
    )
}

#' Unpack results from Rust bulk computation
#' @param result_matrix matrix Results from compute_posteriors_bulk
#' @param rust_data list Data structures used for Rust call
#' @param sc_refs named vector Cell to reference mapping
#' @return data.frame Expression posteriors in same format as R version
#' @keywords internal
unpack_rust_results = function(result_matrix, rust_data, sc_refs) {
    if (nrow(result_matrix) == 0) {
        return(data.frame(
            CHROM = character(0), seg = character(0), cnv_state = character(0),
            n = integer(0), phi_mle = numeric(0),
            l11 = numeric(0), l20 = numeric(0), l10 = numeric(0),
            l21 = numeric(0), l31 = numeric(0), l22 = numeric(0),
            l32 = numeric(0), l00 = numeric(0), mu = numeric(0), sigma = numeric(0),
            cell = character(0), ref = character(0),
            stringsAsFactors = FALSE
        ))
    }
    
    # Column mapping: cell, group, n, phi_mle, l11, l10, l21, l31, l32, l00, mu, sigma, chrom, seg, cnv_state
    cells = rust_data$cells
    
    data.frame(
        CHROM = rust_data$all_chroms[result_matrix[, 13] + 1],
        seg = rust_data$all_segs[result_matrix[, 14] + 1],
        cnv_state = rust_data$all_cnv_states[result_matrix[, 15] + 1],
        n = as.integer(result_matrix[, 3]),
        phi_mle = result_matrix[, 4],
        l11 = result_matrix[, 5],
        l20 = result_matrix[, 5],  # Same as l11
        l10 = result_matrix[, 6],
        l21 = result_matrix[, 7],
        l31 = result_matrix[, 8],
        l22 = result_matrix[, 8],  # Same as l31
        l32 = result_matrix[, 9],
        l00 = result_matrix[, 10],
        mu = result_matrix[, 11],
        sigma = result_matrix[, 12],
        cell = cells[result_matrix[, 1] + 1],
        ref = rust_data$unique_refs[rust_data$cell_ref_idx[result_matrix[, 1] + 1] + 1],
        stringsAsFactors = FALSE
    )
}

#' compute single-cell expression posteriors
#' @param segs_consensus dataframe Consensus segments
#' @param count_mat dgCMatrix gene expression count matrix
#' @param gtf dataframe transcript gtf
#' @param lambdas_ref matrix Reference expression profiles
#' @param use_rust logical Whether to use Rust backend (default TRUE if available)
#' @return dataframe Expression posteriors
#' @keywords internal
get_exp_post = function(segs_consensus, count_mat, gtf, lambdas_ref, sc_refs = NULL, diploid_chroms = NULL, use_loh = NULL, segs_loh = NULL, ncores = 30, verbose = TRUE, debug = FALSE, use_rust = NULL) {

    # Get sparse expression data (returns list with 'counts' and 'metadata')
    exp_sc = get_exp_sc(segs_consensus, count_mat, gtf, segs_loh)

    # Determine use_loh setting (access metadata from the list)
    if (is.null(use_loh)) {
        metadata = exp_sc$metadata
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
    n_cells = length(cells)
    
    # Pre-compute cell totals for normalization (efficient on sparse matrix)
    cell_totals = Matrix::colSums(exp_sc$counts)
    
    # Pre-extract metadata vectors (avoid data.frame operations in loop)
    metadata_df = as.data.frame(exp_sc$metadata)
    gene_vec = metadata_df$gene
    n_genes = length(gene_vec)
    meta_CHROM = metadata_df$CHROM
    meta_seg = metadata_df$seg
    meta_cnv_state = metadata_df$cnv_state
    meta_loh = metadata_df$loh
    
    # Determine ref_states for diploid filtering
    if (use_loh) {
        ref_states = c('neu', 'loh')
    } else {
        ref_states = c('neu')
    }
    
    # Pre-compute indices that depend only on reference (not on cell)
    # For each reference: valid indices, diploid indices, CNV indices, and group structure
    unique_refs = unique(sc_refs)
    ref_precomputed = lapply(setNames(unique_refs, unique_refs), function(ref) {
        lambda_ref_vec = lambdas_ref[gene_vec, ref]
        
        # Valid genes: lambda_ref > 0 (Y_obs NA check must be per-cell)
        valid_lambda_idx = which(lambda_ref_vec > 0)
        
        # For valid genes only, compute diploid and CNV indices
        if (!is.null(diploid_chroms)) {
            diploid_mask = !meta_loh[valid_lambda_idx] & meta_CHROM[valid_lambda_idx] %in% diploid_chroms
        } else {
            diploid_mask = !meta_loh[valid_lambda_idx] & meta_cnv_state[valid_lambda_idx] %in% ref_states
        }
        
        cnv_mask = meta_cnv_state[valid_lambda_idx] != 'neu'
        cnv_local_idx = which(cnv_mask)
        
        # Pre-compute group structure for CNV genes
        if (length(cnv_local_idx) > 0) {
            cnv_CHROM = meta_CHROM[valid_lambda_idx][cnv_local_idx]
            cnv_seg = meta_seg[valid_lambda_idx][cnv_local_idx]
            cnv_state = meta_cnv_state[valid_lambda_idx][cnv_local_idx]
            
            # Create group keys and find unique groups
            group_key = paste(cnv_CHROM, cnv_seg, cnv_state, sep = "|")
            unique_groups = unique(group_key)
            
            group_idx = lapply(unique_groups, function(g) which(group_key == g))
            
            # Parse group info
            group_parts = strsplit(unique_groups, "|", fixed = TRUE)
            group_info = data.frame(
                CHROM = sapply(group_parts, `[`, 1),
                seg = sapply(group_parts, `[`, 2),
                cnv_state = sapply(group_parts, `[`, 3),
                stringsAsFactors = FALSE
            )
        } else {
            group_idx = list()
            group_info = data.frame(CHROM = character(0), seg = character(0), 
                                    cnv_state = character(0), stringsAsFactors = FALSE)
        }
        
        list(
            lambda_ref = lambda_ref_vec,
            valid_lambda_idx = valid_lambda_idx,
            diploid_mask = diploid_mask,
            cnv_local_idx = cnv_local_idx,
            group_idx = group_idx,
            group_info = group_info
        )
    })
    
    # Determine whether to use Rust backend
    rust_is_available = tryCatch(rust_available(), error = function(e) FALSE)
    if (is.null(use_rust)) {
        use_rust = rust_is_available
    }
    
    if (use_rust && !rust_is_available) {
        log_message('Rust backend requested but not available, falling back to R', verbose = verbose)
        use_rust = FALSE
    }
    
    log_message(glue('Computing expression posteriors for {n_cells} cells ({ncores} cores, Rust={use_rust}) ...'), verbose = verbose)
    start_time <- Sys.time()
    
    # Use Rust bulk computation if available
    if (use_rust) {
        # Prepare data structures for Rust
        rust_data = prepare_rust_data(exp_sc, sc_refs, lambdas_ref, ref_precomputed, cells, metadata_df)
        
        # Call Rust bulk function (uses rayon for parallelism, max 2 threads for CRAN)
        result_matrix = compute_posteriors_bulk(
            rust_data$counts_i,
            rust_data$counts_p,
            rust_data$counts_x,
            rust_data$lambda_refs,
            rust_data$cell_ref_idx,
            rust_data$n_genes,
            rust_data$n_cells,
            rust_data$valid_idx_data,
            rust_data$valid_idx_offsets,
            rust_data$valid_idx_lengths,
            rust_data$diploid_mask_data,
            rust_data$group_gene_idx_data,
            rust_data$group_offsets,
            rust_data$group_lengths,
            rust_data$group_ref_idx,
            rust_data$group_chrom,
            rust_data$group_seg,
            rust_data$group_cnv_state,
            as.integer(ncores)  # Use requested cores; CRAN check limits via NOT_CRAN env var
        )
        
        # Unpack results
        results_df = unpack_rust_results(result_matrix, rust_data, sc_refs)
        
        elapsed <- round(as.numeric(difftime(Sys.time(), start_time, units = "secs")), 1)
        log_message(glue('Expression posteriors computed in {elapsed} seconds (Rust)'), verbose = verbose)
        
        # Continue with post-processing
        exp_post = results_df %>%
            mutate(seg = factor(seg, gtools::mixedsort(unique(seg)))) %>%
            left_join(
                segs_consensus %>% select(
                    CHROM, 
                    seg = seg_cons, 
                    seg_start,
                    seg_end,
                    prior_loh = p_loh, prior_amp = p_amp, prior_del = p_del, prior_bamp = p_bamp, prior_bdel = p_bdel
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
    
    # Fall back to R implementation
    # Split cells into ncores batches for efficient parallelization
    batch_size = ceiling(n_cells / ncores)
    cell_batches = split(cells, ceiling(seq_along(cells) / batch_size))
    
    # Process batches in parallel - each batch processes multiple cells sequentially
    results = mclapply(
        cell_batches,
        mc.cores = ncores,
        function(batch_cells) {
            batch_results = vector("list", length(batch_cells))
            
            for (i in seq_along(batch_cells)) {
                cell = batch_cells[i]
                ref = sc_refs[cell]
                precomp = ref_precomputed[[ref]]
                
                # Extract counts for valid genes only
                cell_counts = exp_sc$counts[, cell, drop = TRUE]
                cell_total = cell_totals[cell]
                
                # Get Y_obs for valid lambda genes
                Y_obs_valid = as.numeric(cell_counts[precomp$valid_lambda_idx])
                lambda_ref_valid = precomp$lambda_ref[precomp$valid_lambda_idx]
                
                # Further filter to non-NA Y_obs
                non_na_mask = !is.na(Y_obs_valid)
                Y_obs_filtered = Y_obs_valid[non_na_mask]
                lambda_ref_filtered = lambda_ref_valid[non_na_mask]
                diploid_mask_filtered = precomp$diploid_mask[non_na_mask]
                
                # Map CNV local indices through the non_na filter
                # cnv_local_idx refers to positions in valid_lambda space
                # We need to map to positions in filtered space
                non_na_indices = which(non_na_mask)
                cnv_in_filtered = match(precomp$cnv_local_idx, non_na_indices)
                cnv_in_filtered = cnv_in_filtered[!is.na(cnv_in_filtered)]
                
                if (length(cnv_in_filtered) == 0 || nrow(precomp$group_info) == 0) {
                    # No CNV segments to process
                    batch_results[[i]] = data.frame(
                        CHROM = character(0), seg = character(0), cnv_state = character(0),
                        n = integer(0), phi_mle = numeric(0),
                        l11 = numeric(0), l20 = numeric(0), l10 = numeric(0),
                        l21 = numeric(0), l31 = numeric(0), l22 = numeric(0),
                        l32 = numeric(0), l00 = numeric(0), mu = numeric(0), sigma = numeric(0),
                        cell = character(0), ref = character(0),
                        stringsAsFactors = FALSE
                    )
                    next
                }
                
                depth_obs = sum(Y_obs_filtered)
                
                # Fit mu/sigma on diploid genes
                Y_diploid = Y_obs_filtered[diploid_mask_filtered]
                lambda_diploid = lambda_ref_filtered[diploid_mask_filtered]
                
                if (length(Y_diploid) == 0) {
                    # Fallback if no diploid genes
                    mu = 0
                    sigma = 1
                } else {
                    # Use Laplace approximation for ~11x speedup with <0.02% error
                    fit = fit_lnpois_laplace(Y_diploid, lambda_diploid, depth_obs)
                    mu = fit[1]
                    sigma = fit[2]
                }
                
                # Compute likelihoods for each segment group
                n_groups = nrow(precomp$group_info)
                n_vec = integer(n_groups)
                phi_mle_vec = numeric(n_groups)
                l11_vec = numeric(n_groups)
                l10_vec = numeric(n_groups)
                l21_vec = numeric(n_groups)
                l31_vec = numeric(n_groups)
                l32_vec = numeric(n_groups)
                l00_vec = numeric(n_groups)
                valid_groups = logical(n_groups)
                
                # For each group, find which of its original indices survived the NA filter
                for (g in seq_len(n_groups)) {
                    # group_idx contains indices into cnv_local_idx (1, 2, 3, ...)
                    # cnv_local_idx contains indices into valid_lambda space
                    cnv_subset_idx = precomp$group_idx[[g]]
                    valid_lambda_positions = precomp$cnv_local_idx[cnv_subset_idx]
                    # Map to non_na filtered space
                    mapped_idx = match(valid_lambda_positions, non_na_indices)
                    mapped_idx = mapped_idx[!is.na(mapped_idx)]
                    
                    if (length(mapped_idx) == 0) {
                        valid_groups[g] = FALSE
                        next
                    }
                    
                    valid_groups[g] = TRUE
                    Y = Y_obs_filtered[mapped_idx]
                    lref = lambda_ref_filtered[mapped_idx]
                    
                    n_vec[g] = length(mapped_idx)
                    
                    # Use pure R Laplace - avoids R↔C++ marshalling overhead
                    # which can dominate when called hundreds of thousands of times
                    phi_mle_vec[g] = calc_phi_mle_laplace(Y, lref, depth_obs, mu, sigma, lower = 0.1, upper = 10)
                    l11_vec[g] = l_lnpois_laplace(Y, lref, depth_obs, mu, sigma, phi = 1)
                    l10_vec[g] = l_lnpois_laplace(Y, lref, depth_obs, mu, sigma, phi = 0.5)
                    l21_vec[g] = l_lnpois_laplace(Y, lref, depth_obs, mu, sigma, phi = 1.5)
                    l31_vec[g] = l_lnpois_laplace(Y, lref, depth_obs, mu, sigma, phi = 2)
                    l32_vec[g] = l_lnpois_laplace(Y, lref, depth_obs, mu, sigma, phi = 2.5)
                    l00_vec[g] = l_lnpois_laplace(Y, lref, depth_obs, mu, sigma, phi = 0.25)
                }
                
                # Build result for valid groups only
                if (any(valid_groups)) {
                    batch_results[[i]] = data.frame(
                        CHROM = precomp$group_info$CHROM[valid_groups],
                        seg = precomp$group_info$seg[valid_groups],
                        cnv_state = precomp$group_info$cnv_state[valid_groups],
                        n = n_vec[valid_groups],
                        phi_mle = phi_mle_vec[valid_groups],
                        l11 = l11_vec[valid_groups],
                        l20 = l11_vec[valid_groups],
                        l10 = l10_vec[valid_groups],
                        l21 = l21_vec[valid_groups],
                        l31 = l31_vec[valid_groups],
                        l22 = l31_vec[valid_groups],
                        l32 = l32_vec[valid_groups],
                        l00 = l00_vec[valid_groups],
                        mu = mu,
                        sigma = sigma,
                        cell = cell,
                        ref = ref,
                        stringsAsFactors = FALSE
                    )
                } else {
                    batch_results[[i]] = data.frame(
                        CHROM = character(0), seg = character(0), cnv_state = character(0),
                        n = integer(0), phi_mle = numeric(0),
                        l11 = numeric(0), l20 = numeric(0), l10 = numeric(0),
                        l21 = numeric(0), l31 = numeric(0), l22 = numeric(0),
                        l32 = numeric(0), l00 = numeric(0), mu = numeric(0), sigma = numeric(0),
                        cell = character(0), ref = character(0),
                        stringsAsFactors = FALSE
                    )
                }
            }
            
            batch_results
        }
    )
    
    # Flatten: list of batches -> list of cell results
    results = unlist(results, recursive = FALSE)

    elapsed <- round(as.numeric(difftime(Sys.time(), start_time, units = "secs")), 1)
    
    bad = sapply(results, inherits, what = "try-error")

    if (any(bad)) {
        if (verbose) {log_warn(glue('{sum(bad)} cell(s) failed'))}
        log_warn(results[bad][[1]])
    } else {
        log_message(glue('Expression posteriors computed in {elapsed} seconds'), verbose = verbose)
    }
    
    exp_post = results[!bad] %>%
        rbindlist() %>%
        mutate(seg = factor(seg, mixedsort(unique(seg)))) %>%
        left_join(
            segs_consensus %>% select(
                CHROM, 
                seg = seg_cons, 
                seg_start,
                seg_end,
                prior_loh = p_loh, prior_amp = p_amp, prior_del = p_del, prior_bamp = p_bamp, prior_bdel = p_bdel
            ),
            by = c('seg', 'CHROM')
        ) %>%
        # if the opposite state has a very small prior, and phi is in the opposite direction, then CNV posterior can still be high which is miselading
        mutate_at(
            vars(contains('prior')),
            function(x) {ifelse(x < 0.05, 0, x)}
        ) %>%
        compute_posterior() %>%
        mutate(seg_label = paste0(seg, '(', cnv_state, ')')) %>%
        mutate(seg_label = factor(seg_label, unique(seg_label)))
    
    return(exp_post)
}

#' Compute distance matrix with optional PCA dimensionality reduction
#'
#' For high-dimensional data (many segments), PCA can dramatically speed up
#' distance computation while preserving the major distance structure.
#' This is a standard approach in single-cell analysis (e.g., Seurat, Scanpy).
#'
#' @param mat numeric matrix Cells (rows) x features (columns)
#' @param n_pcs integer Maximum number of PCs to compute (default 100)
#' @param min_features integer Minimum features to trigger PCA (default 200)
#' @param ncores integer Number of threads for distance computation
#' @param seed integer Random seed for reproducibility in irlba
#' @param verbose logical Whether to print progress messages
#' @return dist Distance matrix
#' @keywords internal
compute_dist_with_pca <- function(mat, n_pcs = 100, min_features = 200, 
                                   ncores = 1, seed = 42, verbose = TRUE) {
    n_cells <- nrow(mat)
    n_features <- ncol(mat)
    
    # Determine actual number of PCs (can't exceed dimensions)
    n_pcs_actual <- min(n_pcs, n_features - 1, n_cells - 1)
    
    # Only do PCA if we have significantly more features than PCs
    if (n_features > min_features && n_features > n_pcs_actual * 2) {
        if (verbose) {
            log_message(glue('Reducing {n_features} features to {n_pcs_actual} PCs via truncated SVD...'))
        }
        
        start_time <- Sys.time()
        
        # Center the data (required for PCA)
        col_means <- colMeans(mat)
        mat_centered <- sweep(mat, 2, col_means, "-")
        
        # Truncated SVD via irlba (fast for large sparse/dense matrices)
        set.seed(seed)
        svd_result <- irlba(mat_centered, nv = n_pcs_actual)
        
        # Project onto PCs: U * D gives the PC scores
        mat_reduced <- svd_result$u %*% diag(svd_result$d)
        rownames(mat_reduced) <- rownames(mat)
        
        elapsed <- round(as.numeric(difftime(Sys.time(), start_time, units = "secs")), 1)
        
        if (verbose) {
            # Estimate variance explained (approximate for truncated SVD)
            total_var <- sum(mat_centered^2)
            explained_var <- sum(svd_result$d^2)
            pct_var <- round(explained_var / total_var * 100, 1)
            log_message(glue('PCA completed in {elapsed}s. Top {n_pcs_actual} PCs explain ~{pct_var}% of variance'))
        }
        
        mat_for_dist <- mat_reduced
    } else {
        if (verbose && n_features <= min_features) {
            log_message(glue('Skipping PCA ({n_features} features <= {min_features} threshold)'))
        }
        mat_for_dist <- mat
    }
    
    # Compute pairwise distances
    if (verbose) {
        log_message(glue('Computing pairwise distances for {nrow(mat_for_dist)} cells x {ncol(mat_for_dist)} dimensions...'))
    }
    
    start_time <- Sys.time()
    dist_mat <- parallelDist::parDist(mat_for_dist, threads = ncores)
    elapsed <- round(as.numeric(difftime(Sys.time(), start_time, units = "secs")), 1)
    
    if (verbose) {
        log_message(glue('Distance matrix computed in {elapsed}s'))
    }
    
    return(dist_mat)
}

#' Vectorized logSumExp for two values: log(exp(a) + exp(b))
#' Numerically stable implementation that correctly handles -Inf inputs
#' @param a numeric vector
#' @param b numeric vector
#' @return numeric vector
#' @keywords internal
logSumExp2_vec <- function(a, b) {
    max_val <- pmax(a, b)
    result <- max_val + log1p(exp(-abs(a - b)))
    # When both inputs are -Inf, max_val is -Inf and abs(a-b) is NaN
    # The correct result is -Inf (log(0+0) = log(0) = -Inf)
    result[is.infinite(max_val) & max_val < 0] <- -Inf
    result
}

#' Vectorized logSumExp for matrix rows
#' Each row is a set of values to compute logSumExp over
#' Correctly handles rows where all values are -Inf (returns -Inf, not NaN)
#' @param mat numeric matrix
#' @return numeric vector of logSumExp for each row
#' @keywords internal
logSumExp_rows <- function(mat) {
    # Find max per row for numerical stability
    row_max <- rowMaxs(mat)
    # Subtract max, exp, sum, log, add back max
    result <- row_max + log(rowSums(exp(mat - row_max)))
    # When all values in a row are -Inf, row_max is -Inf and the subtraction
    # produces NaN (-Inf - (-Inf) = NaN). The correct result is -Inf.
    result[is.infinite(row_max) & row_max < 0] <- -Inf
    result
}

#' Do bayesian averaging to get posteriors
#' 
#' Optimized vectorized implementation (~200x faster than rowwise version).
#' See dev/benchmark_posterior.R for performance comparison.
#'
#' @param PL dataframe Likelihoods and priors
#' @return dataframe Posteriors
#' @keywords internal
compute_posterior = function(PL) {
    # Pre-compute log priors (vectorized)
    log_prior_amp_4 <- log(PL$prior_amp / 4)
    log_prior_loh_2 <- log(PL$prior_loh / 2)
    log_prior_del_2 <- log(PL$prior_del / 2)
    log_prior_bamp_2 <- log(PL$prior_bamp / 2)
    log_prior_bdel_2 <- log(PL$prior_bdel / 2)
    log_half <- log(0.5)
    
    # Compute Z values (all vectorized)
    # Z_amp = logSumExp(l21 + log(prior_amp/4), l31 + log(prior_amp/4))
    Z_amp <- logSumExp2_vec(PL$l21 + log_prior_amp_4, PL$l31 + log_prior_amp_4)
    Z_loh <- PL$l20 + log_prior_loh_2
    Z_del <- PL$l10 + log_prior_del_2
    Z_bamp <- PL$l22 + log_prior_bamp_2
    Z_bdel <- PL$l00 + log_prior_bdel_2
    Z_n <- PL$l11 + log_half
    
    # Z = logSumExp(Z_n, Z_loh, Z_del, Z_amp, Z_bamp, Z_bdel)
    Z_mat <- cbind(Z_n, Z_loh, Z_del, Z_amp, Z_bamp, Z_bdel)
    Z <- logSumExp_rows(Z_mat)
    
    # Z_cnv = logSumExp(Z_loh, Z_del, Z_amp, Z_bamp, Z_bdel)
    Z_cnv_mat <- cbind(Z_loh, Z_del, Z_amp, Z_bamp, Z_bdel)
    Z_cnv <- logSumExp_rows(Z_cnv_mat)
    
    # Add computed columns to result
    PL$Z_amp <- Z_amp
    PL$Z_loh <- Z_loh
    PL$Z_del <- Z_del
    PL$Z_bamp <- Z_bamp
    PL$Z_bdel <- Z_bdel
    PL$Z_n <- Z_n
    PL$Z <- Z
    PL$Z_cnv <- Z_cnv
    PL$p_amp <- exp(Z_amp - Z)
    PL$p_neu <- exp(Z_n - Z)
    PL$p_del <- exp(Z_del - Z)
    PL$p_loh <- exp(Z_loh - Z)
    PL$p_bamp <- exp(Z_bamp - Z)
    PL$p_bdel <- exp(Z_bdel - Z)
    PL$logBF <- Z_cnv - Z_n
    PL$p_cnv <- exp(Z_cnv - Z)
    PL$p_n <- exp(Z_n - Z)
    
    PL
}


#' Get phased haplotypes
#' @param bulks dataframe Subtree pseudobulk profiles
#' @param segs_consensus dataframe Consensus CNV segments
#' @param naive logical Whether to use naive haplotype classification
#' @return dataframe Posterior haplotypes
#' @keywords internal
get_haplotype_post = function(bulks, segs_consensus, naive = FALSE) {
    
    # add sample column if only one sample
    if ((!'sample' %in% colnames(bulks)) | (!'sample' %in% colnames(segs_consensus))) {
        bulks['sample'] = '0'
        segs_consensus['sample'] = '0'
    }

    # nothing to test
    if (all(segs_consensus$cnv_state_post == 'neu')) {
        stop('No CNVs')
    }
    
    if (naive) {
        bulks = bulks %>% mutate(haplo_post = ifelse(AR >= 0.5, 'major', 'minor'))
    }
    
    haplotypes = bulks %>%
        filter(!is.na(pAD)) %>%
        select(CHROM, seg, snp_id, sample, haplo_post) %>%
        inner_join(
            segs_consensus,
            by = c('sample', 'CHROM', 'seg')
        ) %>%
        select(CHROM, seg = seg_cons, cnv_state, snp_id, haplo_post)
    
    return(haplotypes)
}

#' get CNV allele posteriors
#' @param df_allele dataframe Allele counts
#' @param segs_consensus dataframe Consensus CNV segments
#' @param haplotypes dataframe Haplotype classification
#' @return dataframe Allele posteriors
#' @keywords internal
get_allele_post = function(df_allele, haplotypes, segs_consensus) {
    
    allele_counts = df_allele %>%
        mutate(pAD = ifelse(GT == '1|0', AD, DP - AD)) %>%
        inner_join(
            haplotypes %>% select(CHROM, seg, cnv_state, snp_id, haplo_post),
            by = c('CHROM', 'snp_id')
        )  %>%
        filter(cnv_state != 'neu') %>%
        mutate(
            major_count = ifelse(haplo_post == 'major', AD, DP - AD),
            minor_count = DP - major_count,
            MAF = major_count/DP
        ) %>%
        group_by(cell, CHROM) %>% 
        arrange(cell, CHROM, POS) %>%
        mutate(
            n_chrom_snp = n(),
            inter_snp_dist = ifelse(n_chrom_snp > 1, c(NA, POS[2:length(POS)] - POS[1:(length(POS)-1)]), NA)
        ) %>%
        ungroup() %>%
        filter(inter_snp_dist > 250 | is.na(inter_snp_dist))
    
    allele_post = allele_counts %>%
        group_by(cell, CHROM, seg, cnv_state) %>%
        summarise(
            major = sum(major_count),
            minor = sum(minor_count),
            total = major + minor,
            MAF = major/total,
            .groups = 'drop'
        ) %>%
        left_join(
            segs_consensus %>% select(
                seg = seg_cons, seg_start, seg_end,
                prior_loh = p_loh, prior_amp = p_amp, prior_del = p_del, prior_bamp = p_bamp, prior_bdel = p_bdel
            ),
            by = 'seg'
        ) %>%
        # Note: dbinom is vectorized, no rowwise() needed
        mutate(
            l11 = dbinom(major, total, prob = 0.5, log = TRUE),
            l10 = dbinom(major, total, prob = 0.9, log = TRUE),
            l01 = dbinom(major, total, prob = 0.1, log = TRUE),
            l20 = dbinom(major, total, prob = 0.9, log = TRUE),
            l02 = dbinom(major, total, prob = 0.1, log = TRUE),
            l21 = dbinom(major, total, prob = 0.66, log = TRUE),
            l12 = dbinom(major, total, prob = 0.33, log = TRUE),
            l31 = dbinom(major, total, prob = 0.75, log = TRUE),
            l13 = dbinom(major, total, prob = 0.25, log = TRUE),
            l32 = dbinom(major, total, prob = 0.6, log = TRUE),
            l22 = l11,
            l00 = l11
        ) %>%
        compute_posterior() %>%
        mutate(seg_label = paste0(seg, '(', cnv_state, ')')) %>%
        mutate(seg_label = factor(seg_label, unique(seg_label)))

        return(allele_post)
}

#' get joint posteriors
#' @param exp_post dataframe Expression single-cell CNV posteriors
#' @param allele_post dataframe Allele single-cell CNV posteriors
#' @param segs_consensus dataframe Consensus CNV segments
#' @return dataframe Joint single-cell CNV posteriors
#' @keywords internal
get_joint_post = function(exp_post, allele_post, segs_consensus) {
    
    joint_post = full_join(
            exp_post %>%
                filter(cnv_state != 'neu') %>%
                select(
                    any_of(c('cell', 'CHROM', 'seg', 'cnv_state', 
                    'l11_x' = 'l11', 'l20_x' = 'l20', 'l10_x' = 'l10', 'l21_x' = 'l21', 'l31_x' = 'l31', 'l22_x' = 'l22', 'l00_x' = 'l00',
                    'Z_x' = 'Z', 'Z_cnv_x' = 'Z_cnv', 'Z_n_x' = 'Z_n', 'logBF_x' = 'logBF'))
                ),
            allele_post %>% 
                select(
                    any_of(c('cell', 'CHROM', 'seg', 'cnv_state',
                    'l11_y' = 'l11', 'l20_y' = 'l20', 'l10_y' = 'l10', 'l21_y' = 'l21', 'l31_y' = 'l31', 'l22_y' = 'l22', 'l00_y' = 'l00',
                    'Z_y' = 'Z', 'Z_cnv_y' = 'Z_cnv', 'Z_n_y' = 'Z_n', 'logBF_y' = 'logBF',
                    'n_snp' = 'total', 'MAF', 'major', 'total'))
                ),
            c("cell", "CHROM", "seg", "cnv_state")
        ) %>%
        mutate_at(
            vars(matches("_x|_y")),
            function(x) tidyr::replace_na(x, 0)
        ) %>%
        left_join(
            segs_consensus %>% select(
                seg = seg_cons,
                seg_start,
                seg_end,
                any_of(c('n_genes', 'n_snps', 'prior_loh' = 'p_loh', 'prior_amp' = 'p_amp', 'prior_del' = 'p_del', 'prior_bamp' = 'p_bamp', 'prior_bdel' = 'p_bdel', 'LLR', 'LLR_x', 'LLR_y'))
            ),
            by = 'seg'
        ) %>%
        mutate(
            l11 = l11_x + l11_y,
            l20 = l20_x + l20_y,
            l10 = l10_x + l10_y,
            l21 = l21_x + l21_y,
            l31 = l31_x + l31_y,
            l22 = l22_x + l22_y,
            l00 = l00_x + l00_y,
        ) %>%
        compute_posterior() %>%
        mutate(
            p_cnv_x = 1/(1+exp(-logBF_x)),
            p_cnv_y = 1/(1+exp(-logBF_y))
        )
    
    # Vectorized which.max using max.col (much faster than rowwise)
    mle_states <- c('neu', 'loh', 'del', 'amp', 'amp', 'bamp')
    mle_mat <- cbind(joint_post$l11, joint_post$l20, joint_post$l10, 
                     joint_post$l21, joint_post$l31, joint_post$l22)
    joint_post$cnv_state_mle <- mle_states[max.col(mle_mat, ties.method = "first")]
    
    map_states <- c('neu', 'loh', 'del', 'amp', 'bamp')
    map_mat <- cbind(joint_post$p_neu, joint_post$p_loh, joint_post$p_del, 
                     joint_post$p_amp, joint_post$p_bamp)
    joint_post$cnv_state_map <- map_states[max.col(map_mat, ties.method = "first")]

    joint_post = joint_post %>% 
        mutate(seg = factor(seg, mixedsort(unique(seg)))) %>%
        mutate(seg_label = paste0(seg, '(', cnv_state, ')')) %>%
        mutate(seg_label = factor(seg_label, unique(seg_label)))
    
    return(joint_post)
}

#' retest consensus segments on pseudobulks
#' @param bulks dataframe Pseudobulk profiles
#' @param segs_consensus dataframe Consensus segments
#' @param use_loh logical Whether to use loh in the baseline
#' @param diploid_chroms vector User-provided diploid chromosomes
#' @return dataframe Retested pseudobulks 
#' @keywords internal 
retest_bulks = function(bulks, segs_consensus = NULL,
    t = 1e-5, min_genes = 10, gamma = 20, nu = 1,
    use_loh = FALSE, diploid_chroms = NULL, ncores = 1, exclude_neu = TRUE, min_LLR = 5) {

    if (is.null(segs_consensus)) {
        segs_consensus = get_segs_consensus(bulks)
    }

    # default
    if (is.null(use_loh)) {
        length_neu = segs_consensus %>% filter(cnv_state == 'neu') %>% pull(seg_length) %>% sum
        if (length_neu < 1.5e8) {
            use_loh = TRUE
            log_message('less than 5% of genome is in neutral region - including LOH in baseline')
        } else {
            use_loh = FALSE
        }
    }

    if (use_loh) {
        ref_states = c('neu', 'loh')
    } else {
        ref_states = c('neu')
    }
    
    bulks = bulks %>% annot_consensus(segs_consensus)
    
    if (!is.null(diploid_chroms)) {
        bulks = bulks %>% mutate(diploid = CHROM %in% diploid_chroms)
    } else {
        bulks = bulks %>% mutate(diploid = cnv_state %in% ref_states)
    }
    
    # retest CNVs
    bulks = bulks %>% 
        run_group_hmms(
            t = t, 
            gamma = gamma, 
            nu = nu,
            min_genes = min_genes,
            run_hmm = FALSE,
            exclude_neu = exclude_neu,
            ncores = ncores
        ) %>%
        mutate(
            LLR = ifelse(is.na(LLR), 0, LLR)
        ) %>%
        mutate(cnv_state_post = ifelse(LLR < min_LLR, 'neu', cnv_state_post)) %>%
        mutate(cnv_state = cnv_state_post)

    return(bulks)
}

#' test for multi-allelic CNVs
#' @param bulks dataframe Pseudobulk profiles
#' @param segs_consensus dataframe Consensus segments
#' @param min_LLR numeric CNV LLR threshold to filter events
#' @param p_min numeric Probability threshold to call multi-allelic events
#' @return dataframe Consensus segments annotated with multi-allelic events
#' @keywords internal 
test_multi_allelic = function(bulks, segs_consensus, min_LLR = 5, p_min = 0.999) {

    log_message('Testing for multi-allelic CNVs ..')
    
    segs_multi = bulks %>% 
        distinct(sample, CHROM, seg_cons, LLR, p_amp, p_del, p_bdel, p_loh, p_bamp, cnv_state_post) %>%
        mutate(p_max = pmax(p_amp, p_del, p_bdel, p_loh, p_bamp)) %>%
        filter(LLR > min_LLR & p_max > p_min) %>%
        group_by(seg_cons) %>%
        summarise(
            cnv_states = list(sort(unique(cnv_state_post))),
            n_states = length(unlist(cnv_states))
        ) %>%
        filter(n_states > 1)

    segs = segs_multi$seg_cons

    log_message(glue('{length(segs)} multi-allelic CNVs found: {paste(segs, collapse = ",")}'))

    if (length(segs) > 0) {
        segs_consensus = segs_consensus %>%
            left_join(
                segs_multi,
                by = 'seg_cons'
            ) %>%
            rowwise() %>%
            mutate(
                cnv_states = ifelse(is.null(cnv_states), list(cnv_state_post), list(cnv_states)),
                n_states = sum(cnv_states != 'neu')
            ) %>%
            mutate(
                p_del = ifelse(n_states > 1, ifelse('del' %in% cnv_states, 0.5, 0), p_del),
                p_amp = ifelse(n_states > 1, ifelse('amp' %in% cnv_states, 0.5, 0), p_amp),
                p_loh = ifelse(n_states > 1, ifelse('loh' %in% cnv_states, 0.5, 0), p_loh),
                p_bamp = ifelse(n_states > 1, ifelse('bamp' %in% cnv_states, 0.5, 0), p_bamp),
                p_bdel = ifelse(n_states > 1, ifelse('bdel' %in% cnv_states, 0.5, 0), p_bdel)
            ) %>%
            ungroup()
    } else {
        segs_consensus = segs_consensus %>% 
            mutate(
                n_states = ifelse(cnv_state == 'neu', 0, 1),
                cnv_states = cnv_state
            )
    }

    segs_consensus = segs_consensus %>%
        mutate(cnv_states = unlist(purrr::map(cnv_states, function(x){paste0(x, collapse = ',')})))
    
    return(segs_consensus)
}

#' expand multi-allelic CNVs into separate entries in the single-cell posterior dataframe
#' @param sc_post dataframe Single-cell posteriors
#' @param segs_consensus dataframe Consensus segments
#' @return dataframe Single-cell posteriors with multi-allelic CNVs split into different entries
#' @keywords internal 
expand_states = function(sc_post, segs_consensus) {

    segs_multi = segs_consensus %>% filter(n_states > 1) %>%
        select(seg = seg_cons, cnv_states, n_states) %>%
        tidyr::separate_longer_delim(cnv_states, ',') %>%
        rename(cnv_state = cnv_states)

    if (any(segs_consensus$n_states > 1)) {

        sc_post_multi = sc_post %>% 
            select(-cnv_state) %>%
            inner_join(
                segs_multi,
                by = 'seg',
                relationship = "many-to-many"
            ) %>%
            mutate(
                seg = paste0(seg, '_', cnv_state), 
            ) %>%
            # Vectorized column lookup using case_when (faster than rowwise + get)
            mutate(
                p_cnv = case_when(
                    cnv_state == "amp" ~ p_amp,
                    cnv_state == "del" ~ p_del,
                    cnv_state == "loh" ~ p_loh,
                    cnv_state == "bamp" ~ p_bamp,
                    cnv_state == "bdel" ~ p_bdel,
                    TRUE ~ NA_real_
                ),
                Z_cnv = case_when(
                    cnv_state == "amp" ~ Z_amp,
                    cnv_state == "del" ~ Z_del,
                    cnv_state == "loh" ~ Z_loh,
                    cnv_state == "bamp" ~ Z_bamp,
                    cnv_state == "bdel" ~ Z_bdel,
                    TRUE ~ NA_real_
                ),
                p_n = 1 - p_cnv
            )

        # note that *_x and *_y columns are not updated .. to fix
        sc_post = rbindlist(list(
            sc_post %>% filter(!seg %in% segs_multi$seg) %>% mutate(n_states = 1),
            sc_post_multi
        ), use.names = TRUE, fill = TRUE) %>%
            arrange(cell, CHROM, seg) %>%
            mutate(seg_label = paste0(seg, '(', cnv_state, ')')) %>%
            mutate(seg_label = factor(seg_label, unique(seg_label)))

    } else {
        log_message('No multi-allelic CNVs, skipping ..')
    }

    return(sc_post)
}


## gtools is orphaned
## https://github.com/cran/gtools/blob/master/R/mixedsort.R
#' @keywords internal 
mixedsort <- function(x,
                      decreasing = FALSE,
                      na.last = TRUE,
                      blank.last = FALSE,
                      scientific = TRUE) {
  ord <- mixedorder(x,
    decreasing = decreasing,
    na.last = na.last,
    blank.last = blank.last,
    scientific = scientific
  )
  x[ord]
}

#' @keywords internal 
mixedorder <- function(x,
                       decreasing = FALSE,
                       na.last = TRUE,
                       blank.last = FALSE,
                       scientific = TRUE) {
  # - Split each each character string into an vector of strings and
  #   numbers
  # - Separately rank numbers and strings
  # - Combine orders so that strings follow numbers

  if (length(x) < 1) {
    return(NULL)
  } else if (length(x) == 1) {
    return(1)
  }

  if (!is.character(x)) {
    return(order(x, decreasing = decreasing, na.last = na.last))
  }

  delim <- "\\$\\@\\$"

  if (scientific) {
    regex <- "((?:(?i)(?:[-+]?)(?:(?=[.]?[0123456789])(?:[0123456789]*)(?:(?:[.])(?:[0123456789]{0,}))?)(?:(?:[eE])(?:(?:[-+]?)(?:[0123456789]+))|)))"
  } # uses PERL syntax
  else {
    regex <- "((?:(?i)(?:[-+]?)(?:(?=[.]?[0123456789])(?:[0123456789]*)(?:(?:[.])(?:[0123456789]{0,}))?)))"
  } # uses PERL syntax

  numeric <- function(x) as.numeric(x)

  nonnumeric <- function(x) {
    ifelse(is.na(numeric(x)), toupper(x), NA)
  }

  x <- as.character(x)

  which.nas <- which(is.na(x))
  which.blanks <- which(x == "")

  ####
  # - Convert each character string into an vector containing single
  #   character and  numeric values.
  ####

  # find and mark numbers in the form of +1.23e+45.67
  delimited <- gsub(regex,
    paste(delim, "\\1", delim, sep = ""),
    x,
    perl = TRUE
  )

  # separate out numbers
  step1 <- strsplit(delimited, delim)

  # remove empty elements
  step1 <- lapply(step1, function(x) x[x > ""])

  # create numeric version of data
  suppressWarnings(step1.numeric <- lapply(step1, numeric))

  # create non-numeric version of data
  suppressWarnings(step1.character <- lapply(step1, nonnumeric))

  # now transpose so that 1st vector contains 1st element from each
  # original string
  maxelem <- max(sapply(step1, length))

  step1.numeric.t <- lapply(
    1:maxelem,
    function(i) {
      sapply(
        step1.numeric,
        function(x) x[i]
      )
    }
  )

  step1.character.t <- lapply(
    1:maxelem,
    function(i) {
      sapply(
        step1.character,
        function(x) x[i]
      )
    }
  )

  # now order them
  rank.numeric <- sapply(step1.numeric.t, rank)
  rank.character <- sapply(
    step1.character.t,
    function(x) as.numeric(factor(x))
  )

  # and merge
  rank.numeric[!is.na(rank.character)] <- 0 # mask off string values

  rank.character <- t(
    t(rank.character) +
      apply(matrix(rank.numeric), 2, max, na.rm = TRUE)
  )

  rank.overall <- ifelse(is.na(rank.character), rank.numeric, rank.character)

  order.frame <- as.data.frame(rank.overall)
  if (length(which.nas) > 0) {
    if (is.na(na.last)) {
      order.frame[which.nas, ] <- NA
    } else if (na.last) {
      order.frame[which.nas, ] <- Inf
    } else {
      order.frame[which.nas, ] <- -Inf
    }
  }

  if (length(which.blanks) > 0) {
    if (is.na(blank.last)) {
      order.frame[which.blanks, ] <- NA
    } else if (blank.last) {
      order.frame[which.blanks, ] <- 1e99
    } else {
      order.frame[which.blanks, ] <- -1e99
    }
  }

  order.frame <- as.list(order.frame)
  order.frame$decreasing <- decreasing
  order.frame$na.last <- NA

  retval <- do.call("order", order.frame)

  return(retval)
}




## for tidyverse (magrittr & dplyr) functions 
if (getRversion() >= "2.15.1"){
  utils::globalVariables(c(".", "AD", "AD_all", "ALT", "AR", "CHROM", "DP", "DP_all", "FILTER", "FP",
    "GT", "ID", "LLR", "LLR_sample","LLR_x", "LLR_y", "L_x_a", "L_x_d", "L_x_n", 
    "L_y_a", "L_y_d", "L_y_n", "MAF", "OTH", "OTH_all", "POS",
    "QUAL", "REF", "TP", "UQ", "Y_obs", "Z", "Z_amp", "Z_bamp", "Z_bdel", "Z_clone", "Z_clone_x",
    "Z_clone_y", "Z_cnv", "Z_del", "Z_loh", "Z_n", "acen_hg19", "acen_hg38", "annot", "avg_entropy",
    "branch", "cM", "cell", "cell_index", "chrom_sizes_hg19", "chrom_sizes_hg38", "clone",
    "clone_opt", "clone_size", "cluster", "cnv_state", "cnv_state_expand", "cnv_state_map",
    "cnv_state_post", "cnv_states", "compartment", "component", "cost", "d_obs", "diploid",
    "down", "edges", "end_x", "end_y", "exp_rollmean", "expected_colnames", "extract",
    "frac_overlap_x", "frac_overlap_y", "from", "from_label", "from_node", "gaps_hg19",
    "gaps_hg38", "gene", "gene_end", "gene_index", "gene_length", "gene_snps", "gene_start",
    "group", "groupOTU", "gtf_hg19", "gtf_hg38", "gtf_mm10", "haplo", "haplo_naive", "haplo_post",
    "haplo_theta_min", "het", "hom_alt", "i", "inter_snp_cm", "inter_snp_dist", "isTip",
    "is_desc", "j", "keep", "l", "l00", "l00_x", "l00_y", "l10", "l10_x", "l10_y", "l11", "l11_x",
    "l11_y", "l20", "l20_x", "l20_y", "l21", "l21_x", "l21_y", "l22", "l22_x", "l22_y", "l31",
    "l31_x", "l31_y", "l_clone", "l_clone_x", "l_clone_y", "label", "lambda_obs", "lambda_ref", "last_mut", "leaf",
    "len_overlap", "len_x", "len_y", "lnFC", "lnFC_i", "lnFC_j", "lnFC_max_i", "lnFC_max_j",
    "logBF", "logBF_x", "logBF_y", "logFC", "loh", "major", "major_count", "marker_index", 
    "minor", "minor_count", "mu", "mut_burden", "n_chrom_snp", "n_genes", "n_mut", "n_sibling", 
    "n_snps", "n_states", "name", "node", "node_phylo", "nodes", "p", "pAD", "pBAF", "p_0",
    "p_1", "p_amp", "p_bamp", "p_bdel", "p_cnv", "p_cnv_expand", "p_del", "p_loh", "p_max", "p_n", "p_neu", "p_s", "p_up",
    "phi_mle", "phi_mle_roll", "phi_sigma", "pnorm.range", "potential_missing_columns",
    "precision", "prior_amp", "prior_bamp", "prior_bdel", "prior_clone", "prior_del",
    "prior_loh", "s", "seg", "seg_cons", "seg_end", "seg_end_index", "seg_label", "seg_length",
    "seg_start", "seg_start_index", "segs_consensus", "seqnames", "set_colnames", "sig",
    "site", "size", "snp_id", "snp_index", "snp_rate", "start_x", "start_y", "state", "state_post",
    "superclone", "theta_hat", "theta_level", "theta_mle", "theta_sigma", "to", "to_label",
    "to_node", "total", "value", "variable", "vcf_meta", "vertex", "vp", "width", "write.vcf", "x", "y"))
}







