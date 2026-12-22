# diagnostic only: which BAMs fail NIPTeR bin_bam_sample (non-conformable arrays). usage: Rscript check_nipter_bins.R bam...
suppressPackageStartupMessages(library(NIPTeR))
for (b in commandArgs(TRUE)) {
  r <- try(bin_bam_sample(bam_filepath = b, do_sort = FALSE, separate_strands = FALSE), silent = TRUE)
  cat(sub("_final\\.bam$", "", basename(b)), if (inherits(r, "try-error")) "FAIL" else "ok", "\n", sep = "\t")
}
