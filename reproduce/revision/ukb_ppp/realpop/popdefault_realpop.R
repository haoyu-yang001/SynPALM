## POP-GWAS with the DEFAULT settings of its software (POP-TOOLS POP-GWAS.py, v1.1:
## sample-overlap correction on by default) on the UKB-PPP data of the 24 proteins of
## summarize_realpop.R (Xihong 12-20: does POP-GWAS need independent samples?).
## Per SNP (POP-TOOLS compute.py::_cal_qt_wtd), with the NOMINAL sample sizes
## n = N1 = n_lab and N2 = n_unlab:
##   beta_i = Z_i / sqrt(N_i), rho_ij = r_ij / sqrt(N_i N_j),
##   omega = (rho12 - rho13) / (1/N1 + 1/N2 - 2 rho23), se^2 = 1/n - omega (rho12 - rho13).
##   v1.1 default: r12, r13, r23 = LDSC cross-trait intercepts of the three GWAS;
##   v1.0 (no overlap correction): r12 = intercept, r13 = r23 = 0.
## Only the protein-specific SNP sets of step2_realpop.R are available (P < 1e-3 in the
## main analysis + 20,000 random SNPs), not genome-wide HapMap3 summary statistics, so
## LDSC cannot be run; the intercepts are approximated by the correlation of the z-scores
## of the random SNPs outside +-1 Mb of any genome-wide significant SNP (LD-free and
## signal-free proxy of the intercept).
## Inputs: mixed-model GWAS (mm, GRM of each sample) or linear regression (lm).
##   Rscript code/post_cf3/realpop/popdefault_realpop.R
## Writes results/realpop_cf_noPRS_noPC/popdefault_{per_protein,summary}.csv
suppressPackageStartupMessages({ library(data.table); library(GenomicRanges) })
setwd("<PROJECT_DIR>")
OUT <- "results/realpop_cf_noPRS_noPC/"
pr  <- fread("results/sens_cf_noPRS_noPC/proteins.csv")
rnd <- readLines("results/sens_cf_noPRS_noPC/snps_random20k.txt")
THR <- -log10(5e-8)
lp_to_chi <- function(lp) qchisq(-lp * log(10), 1, lower.tail = FALSE, log.p = TRUE)
lam <- function(lp) median(lp_to_chi(lp[is.finite(lp)])) / qchisq(0.5, 1)
z_to_lp <- function(z) -(pnorm(-abs(z), log.p = TRUE) + log(2)) / log(10)
zz <- function(b, v) b / sqrt(v)
loci <- function(d, lp) {
  s <- d[d[[lp]] >= THR & !(chr == 6 & POS38 >= 25.5e6 & POS38 <= 34e6)]
  if (!nrow(s)) return(GRanges())
  reduce(GRanges(as.character(s$chr), IRanges(s$POS38 - 1e6, s$POS38 + 1e6)))
}
nl <- function(d, lp) length(loci(d, lp))
found <- function(d, a, b) { la <- loci(d, a); if (!length(la)) 0L else sum(overlapsAny(la, loci(d, b))) }
pop_tools <- function(Z1, Z2, Z3, n, N1, N2, r12, r13, r23) {
  rho12 <- r12 / sqrt(N1 * n); rho13 <- r13 / sqrt(N2 * n); rho23 <- r23 / sqrt(N1 * N2)
  omega <- (rho12 - rho13) / (1 / N1 + 1 / N2 - 2 * rho23)
  z <- (Z3 / sqrt(n) + omega * (Z2 / sqrt(N2) - Z1 / sqrt(N1))) / sqrt(1 / n - omega * (rho12 - rho13))
  list(lp = z_to_lp(z), omega = omega)
}
M <- c("SynPALM", "ObsGWAS", "POP_ESS_mm", "POPv11_mm", "POPv11_lm", "POPv10_mm", "POPv10_lm")

rows <- list()
for (i in seq_len(nrow(pr))) {
  p <- pr$protein[i]
  w <- readRDS(sprintf("results/web_SynGWAS_summary_results_cf_noPRS_noPC/%s_negative_log10_pvals_v2geno_crossfit.rds", p))
  pos <- w[, .(rsid, chr = as.character(chr), POS38)]; rm(w)
  for (k in 1:2) {
    f <- sprintf("%s%s_%s.rds", OUT, p, c("full", "full_jointPERM1")[k]); if (!file.exists(f)) next
    x <- readRDS(f); n <- as.numeric(attr(x, "n_lab")); N <- as.numeric(attr(x, "n_unlab"))   # numeric: n * N overflows integer
    Z <- data.table(rsid = rownames(x),
                    Z1mm = zz(x[, "Z1mm_beta"], x[, "Z1mm_var"]), Z2mm = zz(x[, "Z2mm_beta"], x[, "Z2mm_var"]),
                    Z3mm = zz(x[, "ObsG_hat_beta"], x[, "ObsG_var_hat_beta"]),
                    Z1lm = zz(x[, "Z1lm_beta"], x[, "Z1lm_var"]), Z2lm = zz(x[, "Z2lm_beta"], x[, "Z2lm_var"]),
                    Z3lm = zz(x[, "Z3lm_beta"], x[, "Z3lm_var"]),
                    SynPALM = x[, "SynSurrG_negative_log10_pvalues"], ObsGWAS = x[, "ObsG_negative_log10_pvalues"])
    ## our effective-sample-size version (summarize_realpop.R, POP_mm), for reference
    c_ess <- attr(x, "r_pheno") * (N * x[, "Z2lm_var"] / x[, "Z2mm_var"]) /
             (N * x[, "Z2lm_var"] / x[, "Z2mm_var"] + n * x[, "Z3lm_var"] / x[, "ObsG_var_hat_beta"])
    n_e <- n * x[, "Z3lm_var"] / x[, "ObsG_var_hat_beta"]; N_e <- N * x[, "Z2lm_var"] / x[, "Z2mm_var"]
    b_e <- Z$Z3mm / sqrt(n_e) + c_ess * (Z$Z2mm / sqrt(N_e) - Z$Z1mm / sqrt(n_e))
    Z$POP_ESS_mm <- z_to_lp(b_e / sqrt((1 + c_ess^2 - 2 * c_ess * attr(x, "r_pheno")) / n_e + c_ess^2 / N_e))
    d <- merge(Z, pos, by = "rsid")
    ## intercept proxy: random SNPs outside +-1 Mb of any GWS SNP of any input GWAS
    gws <- d[pmax(abs(Z1mm), abs(Z2mm), abs(Z3mm), abs(Z1lm), abs(Z2lm), abs(Z3lm)) >= qnorm(5e-8 / 2, lower.tail = FALSE)]
    excl <- if (nrow(gws)) overlapsAny(GRanges(d$chr, IRanges(d$POS38, d$POS38)),
                                       GRanges(gws$chr, IRanges(gws$POS38 - 1e6, gws$POS38 + 1e6))) else rep(FALSE, nrow(d))
    ref <- d[rsid %in% rnd & !excl]
    row <- data.table(protein = p, q = pr$q[i], data = c("real", "jointPERM1")[k], n_lab = n, n_unlab = N,
                      r_pheno = attr(x, "r_pheno"), n_ref = nrow(ref))
    for (inp in c("mm", "lm")) {
      R <- cor(ref[, paste0(c("Z1", "Z2", "Z3"), inp), with = FALSE])
      row[[paste0("r12_", inp)]] <- R[3, 1]; row[[paste0("r13_", inp)]] <- R[3, 2]; row[[paste0("r23_", inp)]] <- R[1, 2]
      a <- pop_tools(d[[paste0("Z1", inp)]], d[[paste0("Z2", inp)]], d[[paste0("Z3", inp)]], n, n, N, R[3, 1], R[3, 2], R[1, 2])
      b <- pop_tools(d[[paste0("Z1", inp)]], d[[paste0("Z2", inp)]], d[[paste0("Z3", inp)]], n, n, N, R[3, 1], 0, 0)
      d[[paste0("POPv11_", inp)]] <- a$lp; d[[paste0("POPv10_", inp)]] <- b$lp
      row[[paste0("omega_v11_", inp)]] <- a$omega
    }
    for (m in M) {
      row[[paste0("lambda_", m)]] <- d[rsid %in% rnd, lam(get(m))]
      row[[paste0("gws_", m)]]    <- sum(d[[m]] >= THR, na.rm = TRUE)
      row[[paste0("loci_", m)]]   <- nl(d, m)
      if (m != "SynPALM") row[[paste0("chisq_ratio_", m)]] <- d[SynPALM >= THR | get(m) >= THR, median(lp_to_chi(get(m)) / lp_to_chi(SynPALM))]
    }
    row$loci_SynPALM_in_POPv11_mm <- found(d, "SynPALM", "POPv11_mm")
    rows[[length(rows) + 1]] <- row
  }
  cat(p, "\n")
}
pop <- rbindlist(rows, fill = TRUE)
fwrite(pop, paste0(OUT, "popdefault_per_protein.csv"))
ps <- pop[, c(list(proteins = .N),
              lapply(.SD, median),
              setNames(lapply(M, function(m) median(get(paste0("lambda_", m)))), paste0("lambda_med_", M)),
              setNames(lapply(M, function(m) max(get(paste0("lambda_", m)))), paste0("lambda_max_", M)),
              setNames(lapply(M, function(m) sum(get(paste0("gws_", m)))), paste0("gws_", M)),
              setNames(lapply(M, function(m) sum(get(paste0("loci_", m)))), paste0("loci_", M)),
              setNames(lapply(M[-1], function(m) median(get(paste0("chisq_ratio_", m)), na.rm = TRUE)), paste0("chisq_ratio_", M[-1])),
              list(loci_SynPALM_in_POPv11_mm = sum(loci_SynPALM_in_POPv11_mm))), by = data, .SDcols = patterns("^r1|^r2|^omega")]
fwrite(ps, paste0(OUT, "popdefault_summary.csv")); print(t(ps))
