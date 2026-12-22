## Primary associations of the four analyses of every protein (reply to the review
## "separate predictive assistance from retaining relatives"):
##   unrelated subset : Obs (labelled only)      SynSurr (labelled + synthetic)
##   full cohort      : Obs-GWAS (ObsG)           Syn-PALM (SynSurrG)
## from the main scans (<p>_cf_noPRS_noPC_scan_allSNPs.rds), with the clumping of
## post_protein.R (+-1 Mb windows merged, MHC removed, autosomes), at 5e-8.
##   Rscript code/post_cf3/unrelated_decomposition.R <first line> <last line>   (order file lines)
##   Rscript code/post_cf3/unrelated_decomposition.R combine
suppressPackageStartupMessages({ library(data.table); library(GenomicRanges) })
setwd("<PROJECT_DIR>")
OUT <- "results/table_results_cf_noPRS_noPC/unrelated_decomposition/"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
a <- commandArgs(TRUE)
if (a[1] == "combine") {
  d <- rbindlist(lapply(list.files(OUT, "^chunk_.*csv$", full.names = TRUE), fread))
  fwrite(d, paste0(OUT, "per_protein.csv"))
  M <- c("Obs", "SynSurr", "ObsG", "SynSurrG")
  tot <- d[, lapply(.SD, sum), .SDcols = paste0("loci_", M)]
  cat("proteins:", nrow(d), "\n"); print(tot)
  cat(sprintf("unrelated: SynSurr / Obs = %.3f; full: Syn-PALM / Obs-GWAS = %.3f; Obs-GWAS / Obs(unrel) = %.3f; Syn-PALM / SynSurr(unrel) = %.3f\n",
      tot$loci_SynSurr / tot$loci_Obs, tot$loci_SynSurrG / tot$loci_ObsG, tot$loci_ObsG / tot$loci_Obs, tot$loci_SynSurrG / tot$loci_SynSurr))
  cat("median SE ratio SynSurr(unrel) / Syn-PALM:", median(d$se_ratio_SynSurr_SynG, na.rm = TRUE),
      "; Obs(unrel) / Obs-GWAS:", median(d$se_ratio_Obs_ObsG, na.rm = TRUE), "\n")
  quit(save = "no")
}
first <- as.integer(a[1]); last <- as.integer(a[2])
hdr  <- names(fread("data/df_allUKB_eur1.tsv", nrows = 0)); protein_names <- hdr[49:2968]
ord  <- as.integer(readLines("code/sh_run/order_cor_vec7_new.txt"))
ann  <- readRDS("data/snp_annot_v2geno.rds")
keep <- ann$chr %in% as.character(1:22) & !is.na(ann$POS38) & !(ann$chr == 6 & ann$POS38 >= 25.5e6 & ann$POS38 <= 34e6)
nloci <- function(lp) {
  i <- which(keep & is.finite(lp) & lp >= -log10(5e-8))
  if (!length(i)) return(0L)
  length(reduce(GRanges(ann$chr[i], IRanges(ann$POS38[i] - 1e6, ann$POS38[i] + 1e6))))
}
rows <- list()
for (line in first:min(last, length(ord))) {
  p <- protein_names[ord[line]]
  f <- sprintf("results/allukb_protein_pQTL_european_discovery/%s/%s_cf_noPRS_noPC_scan_allSNPs.rds", p, p)
  if (!file.exists(f)) next
  x <- readRDS(f); stopifnot(identical(rownames(x), ann$rsid))
  lp <- function(m) {     # -log10 P, recomputed from beta / se where it underflowed
    v <- x[, paste0(m, "_negative_log10_pvalues")]; b <- which(!is.finite(v))
    if (length(b)) v[b] <- -pchisq(x[b, paste0(m, "_hat_beta")]^2 / x[b, paste0(m, "_var_hat_beta")], 1, lower.tail = FALSE, log.p = TRUE) / log(10)
    v }
  r <- data.table(protein = p, rho_oof = attr(x, "rho_oof"), n_obs = attr(x, "n_obs"))
  for (m in c("Obs", "SynSurr", "ObsG", "SynSurrG")) r[[paste0("loci_", m)]] <- nloci(lp(m))
  r$se_ratio_SynSurr_SynG <- median(sqrt(x[keep, "SynSurr_var_hat_beta"] / x[keep, "SynSurrG_var_hat_beta"]), na.rm = TRUE)
  r$se_ratio_Obs_ObsG     <- median(sqrt(x[keep, "Obs_var_hat_beta"] / x[keep, "ObsG_var_hat_beta"]), na.rm = TRUE)
  rows[[length(rows) + 1]] <- r
}
fwrite(rbindlist(rows), sprintf("%schunk_%04d_%04d.csv", OUT, first, last))
