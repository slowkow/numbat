# gets intersections of any numbat gtf file with a supplied binned genome
suppressPackageStartupMessages({
library(GenomicRanges)
library(optparse)
options(stringsAsFactors = F)
library(dplyr)
})

# Helper function for timestamped progress messages
log_progress <- function(msg) {
  timestamp <- format(Sys.time(), "[%Y-%m-%d %H:%M:%S]")
  cat(paste0(timestamp, " ", msg, "\n"))
}


option_list = list(make_option('--numbatGTFname', type = "character", default = NULL,
		           help = paste("one of numbat based GTF files such as hg38, hg19, or mm10,",
			              " used for obtaining genomic locations for gene row names",
						  " later used in the GEX count matrix")),
                   make_option('--binGR', type = "character", default = NULL, 
		           help = "binned genome genomic ranges file (200kb by default)"),
                   make_option('--outfile', type = "character", default = NULL, 
				   help = "output file")
                   )

args = parse_args(OptionParser(option_list = option_list))

log_progress("Starting gene-bin intersection mapping")

numbat_gtf = args$numbatGTFname
binGR = args$binGR
outfile = args$outfile

# Validate required arguments
if (is.null(numbat_gtf)) {
  stop("GTF name must be provided (use --numbatGTFname with 'hg19', 'hg38', 'mm10', or a file path)")
}
if (is.null(binGR)) {
  stop("Binned genome GRanges file must be provided (use --binGR)")
}
if (is.null(outfile)) {
  stop("Output file must be provided (use --outfile)")
}

log_progress(paste0("Loading GTF: ", numbat_gtf))
if(numbat_gtf=='hg19'){
	gtf = numbat::gtf_hg19
} else if(numbat_gtf=='hg38'){
	gtf = numbat::gtf_hg38
} else if(numbat_gtf=='mm10'){
	gtf = numbat::gtf_mm10
}else{
  if (!file.exists(numbat_gtf)) {
    stop(paste0("Custom GTF file not found: ", numbat_gtf))
  }
  gtf = read.table(numbat_gtf, header=TRUE, stringsAsFactors = FALSE)
}
log_progress(paste0("GTF loaded with ", nrow(gtf), " genes"))

numbat_to_gr <- function(numbat_gtf){
	gr_gtf = GRanges(
			 seqnames = paste0('chr', numbat_gtf$CHROM),
			 ranges = IRanges(start = numbat_gtf$gene_start, 
					  end = numbat_gtf$gene_end),
			 gene = numbat_gtf$gene,
			 gene_length = numbat_gtf$gene_length
			)
	return(gr_gtf)
}

gtf_gr = numbat_to_gr(gtf)

if (!file.exists(binGR)) {
  stop(paste0("Binned genome GRanges file not found: ", binGR))
}
log_progress(paste0("Loading binned genome from: ", binGR))
bin_gr = readRDS(binGR)
log_progress(paste0("Loaded ", length(bin_gr), " genomic bins"))

log_progress("Finding overlaps between genes and bins...")
# Note: mergeByOverlaps was computed but never used - commented out for performance
# merged = mergeByOverlaps(gtf_gr, bin_gr)
# merged = as.data.frame(merged)
# duplicated genes are 12,133! that's a large number.
# merged[merged$gene %in% merged$gene[duplicated(merged$gene)], ]

# get which gene belongs to which binned group

ov <- findOverlaps(gtf_gr, bin_gr)
int_ranges <- pintersect(gtf_gr[queryHits(ov)], bin_gr[subjectHits(ov)])
int_widths <- width(int_ranges)
# For convenience, put it all in a data frame
ov_df <- data.frame(
		gene_index = queryHits(ov),
		bin_index  = subjectHits(ov),
		gene_name = gtf_gr$gene[queryHits(ov)],
		bin_id     = bin_gr[subjectHits(ov)],
		overlap_bp = int_widths,
		overlap_prop = int_widths/gtf_gr$gene_length[queryHits(ov)],
		stringsAsFactors = FALSE
)

# obtain regions with >50% overlap
log_progress("Filtering for genes with >50% overlap with bins...")
subset_ov = subset(ov_df,  overlap_prop >= 0.5)
log_progress(paste0("Found ", nrow(subset_ov), " gene-bin mappings"))

subset_ov$bingrp = paste0(subset_ov$bin_id.seqnames, ':', 
			  subset_ov$bin_id.start, '-', 
			  subset_ov$bin_id.end)

log_progress(paste0("Writing output to: ", outfile))
write.csv(subset_ov %>% select(gene_name, bingrp), outfile, row.names=FALSE)
log_progress("All done!")
