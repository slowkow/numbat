#==== Parse arguments ====
#packageVersion('numbat') '1.5.0'
library(optparse)
options(stringsAsFactors = F)
option_list = list(make_option("--countmat", default = NULL),
                   make_option("--alleledf", default = NULL),
                   make_option("--gtf", default = NULL),
                   make_option("--ref", default = NULL),
                   make_option("--out_dir", default = NULL),
                   make_option("--parL", default = NULL)
                   )
args = parse_args(OptionParser(option_list = option_list))

library(numbat)
library(dplyr)
library(GenomicRanges)

# Helper function for timestamped progress messages
log_progress <- function(msg) {
  timestamp <- format(Sys.time(), "[%Y-%m-%d %H:%M:%S]")
  cat(paste0(timestamp, " ", msg, "\n"))
}

log_progress("Starting Numbat multiome analysis")
log_progress(paste0("Using numbat version: ", packageVersion('numbat')))
#==== Load GRanges file and turn to GTF ====
# Load GTF and if it's IRanges, make it Numbat readable:
if (is.null(args$gtf)) {
  stop("GTF file must be provided (use --gtf)")
}
if (!file.exists(args$gtf)) {
  stop(paste0("GTF file not found: ", args$gtf))
}
log_progress(paste0("Loading GTF from: ", args$gtf))
gr_bins <- readRDS(args$gtf)
if (inherits(gr_bins, "GRanges")) {
	log_progress("Converting GRanges to Numbat-compatible GTF format")
	gr_bins$gene = with(as.data.frame(gr_bins),paste0(seqnames,":",start,"-",end))
	gr_bins$gene_length = width(gr_bins)
	gr_bins$gene_start = start(gr_bins)
	gr_bins$gene_end = end(gr_bins)
	gr_bins$CHROM = gsub("chr","",seqnames(gr_bins))

	gr_bins_df = as.data.frame(gr_bins) %>% 
	  dplyr::filter(CHROM!="X") |> 
	  dplyr::select(-strand) |>
	  dplyr::mutate_at(c("gene_start","gene_end","gene_length"),as.integer)
	rownames(gr_bins_df) = gr_bins_df$gene
	gtf <- gr_bins_df[,colnames(numbat::gtf_hg38)]
} else {
  tryCatch({
    if (!identical(colnames(gr_bins), colnames(numbat::gtf_hg38))) {
      stop(paste0("Supplied GTF column names do not match the expected Numbat GTF format in file: ", args$gtf))
    }
    gtf <- gr_bins
  }, 
    error = \(e){
      stop(sprintf("GTF validation error for file '%s': %s", args$gtf, e$message))
  })
}

#####################################
frac <- 1
#==== Load Count Matrix ====
if (is.null(args$countmat)) {
  stop("Count matrix file must be provided (use --countmat)")
}
if (!file.exists(args$countmat)) {
  stop(paste0("Count matrix file not found: ", args$countmat))
}
log_progress(paste0("Loading count matrix from: ", args$countmat))
if(endsWith(args$countmat,".rds")){
  df_count <- readRDS(args$countmat) |> as.matrix()
}else{
  suppressWarnings({df_count =data.table::fread(args$countmat) |>
    tibble::column_to_rownames("V1") |>
    as.matrix()})
}
log_progress(paste0("Count matrix dimensions: ", nrow(df_count), " features x ", ncol(df_count), " cells"))

## load phasing and allele information
if (is.null(args$alleledf)) {
  stop("Allele dataframe file must be provided (use --alleledf)")
}
if (!file.exists(args$alleledf)) {
  stop(paste0("Allele dataframe file not found: ", args$alleledf))
}
log_progress(paste0("Loading allele data from: ", args$alleledf))
df_allele = data.table::fread(args$alleledf, header=TRUE,data.table = F)
#==== Diagnosis Plots ====
log_progress("Generating diagnostic plots...")
if (is.null(args$out_dir)) {
  stop("Output directory must be provided (use --out_dir)")
}
dir.create(args$out_dir, showWarnings = FALSE, recursive = TRUE)

alleleCov <- df_allele %>% group_by(cell) %>% 
  dplyr::summarise(snp_idN = length(unique(snp_id)))
saveRDS(alleleCov, file = file.path(args$out_dir, "alleleCov.rds"))
pdf(file.path(args$out_dir, "allele_CB_coverage_hist.pdf"), width = 5, height = 5)
hist(alleleCov$snp_idN,
     main = "Histogram of SNP coverage per CB", 
     xlab = "",
     breaks = 100,
     xlim = quantile(alleleCov$snp_idN,c(0.01,0.99)),
     col = "white")
abline(v=quantile(alleleCov$snp_idN),col="darkred",lwd=2)
dev.off()
log_progress(paste0("Diagnostic plots saved to: ", args$out_dir))

#==== Run Numbat ====
log_progress("Preparing Numbat parameters...")
numbatPars <- formals(numbat::run_numbat)
if(!is.null(args$parL)){
    if (!file.exists(args$parL)) {
      stop(paste0("Parameter list file not found: ", args$parL))
    }
    log_progress(paste0("Loading custom parameters from: ", args$parL))
    selfPar <- readRDS(args$parL)
    numbatPars[names(selfPar)] <- selfPar
}

covs <- alleleCov %>% filter(cell %in% df_allele$cell) %>% pull(snp_idN)
numbatPars$ncores <- min(numbatPars$ncores,13)
# Note: subsampling disabled (frac=1 means 100% of data)
# if(mean(covs)>150){
#   df_allele <- df_allele %>% sample_frac(frac)
# }

#==== Parameter change ====
if (is.null(args$ref)) {
  stop("Reference file must be provided (use --ref)")
}
if (!file.exists(args$ref)) {
  stop(paste0("Reference file not found: ", args$ref))
}
log_progress(paste0("Loading reference from: ", args$ref))
numbatPars$count_mat = df_count
numbatPars$lambdas_ref =readRDS(args$ref) %>% as.matrix()
numbatPars$df_allele =df_allele
numbatPars$gtf = gtf
numbatPars$out_dir <- args$out_dir
numbatPars$ncores_nni = numbatPars$ncores
numbatPars$p_multi = 1-numbatPars$alpha
numbatPars$max_cost = ncol(numbatPars$count_mat) * numbatPars$tau

log_progress("Running Numbat...")
do.call(numbat::run_numbat,numbatPars)
log_progress("Numbat analysis complete!")