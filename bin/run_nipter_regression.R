#!/usr/bin/env Rscript
# NIPTeR arm: per-chromosome standard Z and regression-based Z for chr1-22 against the control group.
# Output TSV: Chr, standard_z, regression_z (median of the 4 regression models), reg_z_m1..reg_z_m4 (each model, for audit).
suppressPackageStartupMessages({library(optparse); library(NIPTeR)})
opt <- parse_args(OptionParser(option_list = list(
    make_option("--sample-id", dest = "sample_id", type = "character"),
    make_option("--bam", type = "character"),
    make_option("--control-group", dest = "control_group", type = "character"),
    make_option("--out", type = "character")
)))
for (k in c("sample_id", "bam", "control_group", "out"))
    if (is.null(opt[[k]])) stop("missing required option --", gsub("_", "-", k))

set.seed(42)
control_group <- readRDS(opt$control_group)
smp <- bin_bam_sample(bam_filepath = opt$bam, do_sort = FALSE, separate_strands = FALSE,
                      custom_name = opt$sample_id)
smp <- gc_correct(nipt_object = smp, method = "LOESS", ref_genome = "hg37")

rows <- lapply(1:22, function(chr) {
    std <- as.numeric(calculate_z_score(smp, control_group, chromo_focus = chr)$sample_Zscore)
    set.seed(42)  # regression uses a random test/train split of the controls
    reg <- perform_regression(smp, control_group, chromo_focus = chr)
    ps <- reg$prediction_statistics
    if (!"Z_score_sample" %in% rownames(ps)) stop("no Z_score_sample in regression result for chr", chr)
    zs <- as.numeric(as.character(unlist(ps["Z_score_sample", ])))
    zs <- c(zs, rep(NA_real_, 4))[1:4]
    if (is.na(std) || all(is.na(zs))) stop("NA Z-score for chr", chr)
    c(chr, std, median(zs, na.rm = TRUE), zs)
})
out <- as.data.frame(do.call(rbind, rows))
names(out) <- c("Chr", "standard_z", "regression_z", paste0("reg_z_m", 1:4))
out$Chr <- as.integer(out$Chr)
if (any(!is.finite(as.matrix(out[, c("standard_z", "regression_z")])))) stop("non-finite Z-score")
write.table(out, file = opt$out, sep = "\t", quote = FALSE, row.names = FALSE)
