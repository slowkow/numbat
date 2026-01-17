#!/usr/bin/env Rscript

# Script: get_binned_atac.R
# Description: Generate cell x counts matrix per genomic tiles from ATAC-seq fragments
# Usage: Rscript get_binned_atac.R --CB barcodes.txt --frag fragments.tsv.gz --binGR bins.rds --outFile output.tsv

# Load required libraries
suppressPackageStartupMessages({
  library(optparse)
  library(GenomicRanges)
  library(rtracklayer)
})

# Helper function for timestamped progress messages
log_progress <- function(msg) {
  timestamp <- format(Sys.time(), "[%Y-%m-%d %H:%M:%S]")
  cat(paste0(timestamp, " ", msg, "\n"))
}

ensure_matrix <- function(x) {
  if (inherits(x, "table")) {
    x <- unclass(as.matrix(x))
  } else if (inherits(x, "array")) {
    x <- as.matrix(x)
  }
  x
}

log_progress("Starting binned ATAC matrix generation")
option_list = list(
  make_option('--CB', type = "character", default = NULL,
              help = "Cell barcodes file (txt). First column must be barcodes."),
  make_option('--frag', type = "character", default = NULL,
              help = "Path to fragments.tsv[.gz] file"),
  make_option('--binGR', type = "character", default = NULL,
              help = "Binned genome GRanges file (RDS format)"),
  make_option('--outFile', type = "character", default = NULL,
              help = "Output file path (.tsv)"),
  make_option('--generateAggRef', action = "store_true", default = FALSE,
              help = "Indicator for whether we are generating aggregated reference or just a count matrix")
)

args = parse_args(OptionParser(option_list = option_list))
invisible(list2env(args,environment()))

# Main function to process data and generate bin-by-cell matrix
generate_bin_cell_matrix <- function(barcode_file, fragment_file, bin_file, output_file) {
  # Validate input files
  if (!file.exists(barcode_file)) {
    stop(paste0("Barcode file not found: ", barcode_file))
  }
  if (!file.exists(fragment_file)) {
    stop(paste0("Fragment file not found: ", fragment_file))
  }
  if (!file.exists(bin_file)) {
    stop(paste0("Bin GRanges file not found: ", bin_file))
  }
  
  # Read cell barcodes
  log_progress(paste0("Reading cell barcodes from: ", barcode_file))
  barcodes <- as.list(data.table::fread(barcode_file)[[1]])
  log_progress(paste0("Found ", length(barcodes), " cell barcodes"))
  
  # Read fragment file
  log_progress(paste0("Reading fragment file: ", fragment_file))
  fragments <- import.bed(fragment_file, extraCols = c("type" = "character", "type" = "integer"))
  colnames(mcols(fragments)) <- c("barcode", "dup_counts")
  log_progress(paste0("Total ", length(fragments), " fragments loaded"))
  
  # Filter fragments by cell barcodes
  log_progress("Filtering fragments by cell barcodes...")
  fragments_in_cell <- fragments[fragments$barcode %in% barcodes]
  log_progress(paste0("Found ", length(fragments_in_cell), " fragments in selected cells"))
  
  # Read genomic bins
  log_progress(paste0("Reading genomic bins from: ", bin_file))
  query <- readRDS(bin_file)
  log_progress(paste0("Using ", length(query), " genomic bins"))
  
  # Find overlaps between bins and fragments
  log_progress("Finding overlaps between bins and fragments...")
  ov <- findOverlaps(query, fragments_in_cell)
  ov <- as.matrix(ov)
  tmp <- fragments_in_cell$barcode[ov[,2]]
  ov <- cbind(ov, match(tmp, barcodes))
  
  # Generate bin-by-cell matrix
  log_progress("Generating bin-by-cell matrix...")
  mm <- table(ov[,1], ov[,3])
  colnames(mm) <- barcodes[as.numeric(colnames(mm))]
  bins <- paste0(as.character(seqnames(query)), ":", as.character(ranges(query)))
  rownames(mm) <- bins[as.numeric(rownames(mm))]
  mm <- as(ensure_matrix(mm), "dgCMatrix")
  if (args$generateAggRef) {
	  log_progress("Generating aggregated reference...")
	   agg_ref_counts = numbat::aggregate_counts(as.matrix(mm), 
						  data.table::fread(barcode_file), 
						  normalized = TRUE, 
						  verbose = TRUE)
	  log_progress(paste0("Saving aggregated count matrix to: ", output_file))
	   if(endsWith(output_file, ".rds")) {
	     saveRDS(agg_ref_counts, output_file)
	   }else if( endsWith(output_file, ".tsv")) {
	     write.table(agg_ref_counts, output_file)
	   }
	  
  } else {
	  log_progress("Proceeding with count matrix (not aggregated)")
	  # Write output
	  log_progress(paste0("Writing output to: ", output_file))
	  if(endsWith(output_file, ".rds")) {
	    saveRDS(mm, output_file)
	  }else if( endsWith(output_file, ".tsv")) {
	    write.table(mm, output_file, sep = '\t', col.names = TRUE, row.names = TRUE, quote = FALSE)
	  }
	  
	  
	  log_progress(paste0("Success! Bin-by-cell matrix saved to: ", output_file))
  }
  return(mm)
}

# run function
mat <- generate_bin_cell_matrix(CB,frag,binGR,outFile)
log_progress("All done!")