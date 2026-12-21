## Out-of-fold prediction accuracy of the cross-fitted synthetic phenotypes (no PRS / no PC),
## one row per protein: collects rho_oof from the step-1 output of every protein,
##   results/allukb_protein_pQTL_european_discovery/<p>/<p>_synthetic_phenotype_cf_noPRS_noPC.rds
## in the order of code/sh_run/order_cor_vec7_new.txt (2,916 proteins).
## rho_oof is the correlation of the synthetic and the observed protein over all labelled
## individuals, each predicted by the model of the folds that do not contain it.
##   Rscript code/post_cf3/collect_rho_oof.R [output.rds]
## Writes results/rho_oof_cf_noPRS_noPC.rds (data.frame: protein_index, protein, rho_oof),
## read by figs/prediction_r2_figure.R (Supplementary Figure S16), figs/fig5b_circos_susie.R
## and source_data/build_source_data.R.
## Added 2026-11-17: the file had been assembled interactively on 2026-10-13; this script
## reproduces it exactly (identical() to the existing file).
suppressPackageStartupMessages({ library(data.table) })
setwd("<PROJECT_DIR>")
TAG <- "_cf_noPRS_noPC"
out <- commandArgs(TRUE)[1]
if (is.na(out)) out <- sprintf("results/rho_oof%s.rds", TAG)

hdr <- names(fread("data/df_allUKB_eur1.tsv", nrows = 0)); protein_names <- hdr[49:2968]
ord <- as.integer(readLines("code/sh_run/order_cor_vec7_new.txt"))
rho <- vapply(protein_names[ord], function(p) {
  f <- sprintf("results/allukb_protein_pQTL_european_discovery/%s/%s_synthetic_phenotype%s.rds", p, p, TAG)
  s1 <- readRDS(f)
  stopifnot(!s1$use_prs, !s1$use_pcs, !s1$permuted)   # the main analysis: no PRS, no PCs, not permuted
  s1$rho_oof
}, numeric(1), USE.NAMES = FALSE)

x <- data.frame(protein_index = ord, protein = protein_names[ord], rho_oof = rho)
saveRDS(x, out)
cat(sprintf("%d proteins; rho_oof median %.3f (Q1 %.3f, Q3 %.3f); written %s\n", nrow(x), median(x$rho_oof),
            quantile(x$rho_oof, .25), quantile(x$rho_oof, .75), out))
