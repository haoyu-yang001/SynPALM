## One-off patch (2026-11-03): add the effect allele A1 and the other allele A2 to the
## per-protein portal summary statistics already written by post_protein.R, so that the
## files equal what the current post_protein.R writes (columns rsid, chr, POS38, REF, ALT,
## A1, A2, then the statistics). The betas are per copy of the .bim A1 allele
## (BEDMatrix), which is REF rather than ALT for ~15% of the variants.
## Nothing else in the files changes; this is checked before each file is replaced.
##   Rscript code/post_cf3/patch_web_alleles.R <task> <n_task>
suppressPackageStartupMessages(library(data.table))
setwd("<PROJECT_DIR>")
WEB  <- "results/web_SynGWAS_summary_results_cf_noPRS_noPC/"
args <- commandArgs(TRUE); task <- as.integer(args[1]); ntask <- as.integer(args[2])
ann  <- readRDS("data/snp_annot_v2geno.rds")
fs   <- sort(list.files(WEB, "_negative_log10_pvals_v2geno_crossfit\\.rds$", full.names = TRUE))
fs   <- fs[seq(task, length(fs), by = ntask)]
STATS <- c("SynSurrG_negative_log10_pvalues", "SynSurrG_hat_beta", "SynSurrG_var_hat_beta",
           "ObsG_negative_log10_pvalues", "ObsG_hat_beta", "ObsG_var_hat_beta")
done <- 0L
for (f in fs) {
  w <- readRDS(f)
  if (all(c("A1", "A2") %in% names(w))) next
  stopifnot(identical(names(w), c("rsid", "chr", "POS38", "REF", "ALT", STATS)))
  i <- match(w$rsid, ann$rsid)
  stopifnot(!anyNA(i), identical(w$POS38, ann$POS38[i]), identical(w$REF, ann$REF[i]))
  new <- cbind(w[, .(rsid, chr, POS38, REF, ALT)], A1 = ann$A1[i], A2 = ann$A2[i], w[, ..STATS])
  stopifnot(nrow(new) == nrow(w), all.equal(new[, ..STATS], w[, ..STATS], tolerance = 0))
  tmp <- paste0(f, ".tmp"); saveRDS(new, tmp); file.rename(tmp, f)
  done <- done + 1L
}
cat("task", task, ": patched", done, "of", length(fs), "files\n")
