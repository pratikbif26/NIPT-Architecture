#!/usr/bin/env Rscript
library(NIPTeR)
args <- commandArgs(trailingOnly = TRUE)
output_file <- args[1]
bam_files <- args[-1]

# In a real run: control_group <- bin_bam_files(bam_files)
# For setup, we save a mock RDS object
saveRDS(list(count=length(bam_files), type="ControlGroup"), file = output_file)
