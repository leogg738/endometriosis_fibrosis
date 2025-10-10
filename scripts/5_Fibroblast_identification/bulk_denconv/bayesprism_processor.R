#!/usr/bin/env Rscript

# bayesprism_processor.R
# Background batch deconvolution script

suppressPackageStartupMessages({
  suppressWarnings(library(BayesPrism))
  library(tidyverse)
  library(Seurat)
  library(schard)
})

# Configuration parameters ------------------------------------------------------------
input_dir <- "for_bayesprism_counts/"   # Input file directory
output_dir <- "bp_new_res/"              # Output directory
log_file <- "bp_processing.log"          # Log file path

# Create necessary directories
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# Setup logging ------------------------------------------------------------
log_message <- function(msg) {
  timestamp <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  log_line <- paste(timestamp, msg, sep = " - ")
  cat(log_line, "\n", file = log_file, append = TRUE)
  message(log_line)  # Also print to console
}

# Start logging
log_message("====== Deconvolution processing started ======")

# Load reference data --------------------------------------------------------
log_message("Loading single-cell reference dataset...")

scdat <- schard::h5ad2seurat('../HD/EMref_fordeconv_noHor_onlyEcEandOE_sampled2000.h5ad') 
sc.dat.filtered.pc.sig <- readRDS('sc_dat_filtered_pc_sig.rds')

cell.type.labels <- as.vector(scdat@meta.data$level3_reordered)
cell.state.labels <- cell.type.labels

# Get file list to process -------------------------------------------------
log_message("Scanning input files...")
input_files <- list.files(input_dir)
log_message(paste("Found", length(input_files), "files to process:", 
                  paste(input_files, collapse = ", ")))

# Define processing function -------------------------------------------------------
process_file <- function(input_file) {
  log_msg <- paste("Processing started:", input_file)
  log_message(log_msg)
  
  tryCatch({
    # Read bulk data
    bulk_path <- file.path(input_dir, input_file)
    bkdat <- read.csv(bulk_path, row.names = 1)
    
    # Create Prism object
    myPrism <- new.prism(
      reference = sc.dat.filtered.pc.sig,
      mixture = bkdat,
      input.type = "count.matrix", 
      cell.type.labels = cell.type.labels, 
      cell.state.labels = cell.state.labels,
      key = NULL,
      outlier.cut = 0.01,
      outlier.fraction = 0.1
    )
    
    # Run deconvolution
    log_message(paste("Running deconvolution:", input_file))
    bp.res <- run.prism(prism = myPrism, n.cores = 16)
    
    # Get cell fractions
    theta <- get.fraction(bp = bp.res,
                          which.theta = "final",
                          state.or.type = "type")
    
    # Clean up memory
    rm(myPrism, bp.res)
    gc()
    
    # Save results
    output_path <- file.path(output_dir, paste0(tools::file_path_sans_ext(input_file), "_bp_res.csv"))
    write.csv(theta, output_path)
    
    log_msg <- paste("Processing completed:", input_file, "Results saved to:", output_path)
    log_message(log_msg)
    
    return(TRUE)
  }, error = function(e) {
    log_msg <- paste("Processing failed:", input_file, "-", conditionMessage(e))
    log_message(log_msg)
    return(FALSE)
  })
}

# Main processing loop ---------------------------------------------------------
success_count <- 0
fail_count <- 0

for (file in input_files) {
  # Check if file already processed
  output_path <- file.path(output_dir, paste0(tools::file_path_sans_ext(file), "_bp_res.csv"))
  
  if (file.exists(output_path)) {
    log_message(paste("Skipping already processed file:", file))
    next
  }
  
  # Process file
  start_time <- Sys.time()
  result <- process_file(file)
  
  # Record results
  if (result) {
    success_count <- success_count + 1
  } else {
    fail_count <- fail_count + 1
  }
  
  # Log processing time
  time_diff <- round(difftime(Sys.time(), start_time, units = "min"), 1)
  log_message(paste("Processing time:", file, "-", time_diff, "minutes"))
}

# Completion report -----------------------------------------------------------
log_message(paste("Processing complete! Success:", success_count, "Failures:", fail_count))
log_message("====== Deconvolution processing finished ======")
