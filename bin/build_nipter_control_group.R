#!/usr/bin/env Rscript
# Build a GC-corrected NIPTeR control group from control BAMs (single-end, strands combined).
# usage: build_nipter_control_group.R <out.rds> <control1.bam> <control2.bam> ...
suppressPackageStartupMessages(library(NIPTeR))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("usage: build_nipter_control_group.R <out.rds> <bam> [<bam> ...]")
out_file  <- args[1]
bam_files <- args[-1]
set.seed(42)

samples <- lapply(bam_files, function(b) {
  bin_bam_sample(bam_filepath = b, do_sort = FALSE, separate_strands = FALSE,
                 custom_name = sub("_final\\.bam$", "", basename(b)))
})
control_group <- as_control_group(nipt_samples = samples)
control_group <- gc_correct(nipt_object = control_group, method = "LOESS", ref_genome = "hg37")
if (length(control_group$samples) != length(bam_files)) stop("control group size mismatch")
saveRDS(control_group, file = out_file)
message("Control group built from ", length(bam_files), " BAMs -> ", out_file)
