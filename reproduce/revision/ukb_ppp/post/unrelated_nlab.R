## Number of labelled (protein-measured) individuals per protein in the full analysis cohort
## and in the unrelated subset (one individual drawn at random from each connected block of
## the sparse GRM, FD$independent_indices), for the decomposition of Supplementary Section
## "Contribution of relatives and of the synthetic phenotype".
##   Rscript code/post_cf3/unrelated_nlab.R
suppressPackageStartupMessages(library(data.table))
setwd("<PROJECT_DIR>")
FD  <- readRDS("data/crossfit_folds_K5.rds")
hdr <- names(fread("data/df_allUKB_eur1.tsv", nrows = 0)); prot <- hdr[49:2968]
eid <- fread("data/df_allUKB_eur1.tsv", select = "eid")$eid
m   <- match(FD$analysis_eid, eid); stopifnot(!anyNA(m))
ind <- m[FD$independent_indices]
out <- list()
for (ch in split(prot, ceiling(seq_along(prot) / 250))) {
  d <- fread("data/df_allUKB_eur1.tsv", select = ch)
  out[[length(out) + 1]] <- data.table(protein = ch,
    n_lab_full  = sapply(ch, function(p) sum(!is.na(d[[p]][m]))),
    n_lab_unrel = sapply(ch, function(p) sum(!is.na(d[[p]][ind]))))
  rm(d); gc()
}
r <- rbindlist(out)
fwrite(r, "results/table_results_cf_noPRS_noPC/unrelated_decomposition/n_labelled.csv")
cat("n analysis:", length(m), " n unrelated:", length(ind), "\n")
print(summary(r$n_lab_full)); print(summary(r$n_lab_unrel)); print(summary(r$n_lab_unrel / r$n_lab_full))
