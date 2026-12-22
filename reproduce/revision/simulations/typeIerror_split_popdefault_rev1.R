## POP-GWAS with the DEFAULT settings of its software (POP-TOOLS, POP-GWAS.py) in the
## split-relatives design of typeIerror_split_rev1.R (Xihong, 12-20: "does the effective
## sample size formula require independent samples? does it fail for related samples?").
##
## Same seeds, cohort, labelling and phenotypes as typeIerror_split_rev1.R (sib pairs,
## r = 0.5, n_obs = 30,000, labelled at random so that relatives are split between the
## labelled and the unlabelled sets). Syn-PALM is not refitted (already in that script).
##
## POP-TOOLS (github.com/qlu-lab/POP-TOOLS, compute.py::_cal_qt_wtd), per SNP:
##   beta_i = Z_i / sqrt(N_i) with the NOMINAL sample sizes of the summary statistics
##   (n = N1 = n_obs labelled, N2 = n_miss unlabelled),
##   rho_ij = r_ij / sqrt(N_i N_j), omega = (rho12 - rho13) / (1/N1 + 1/N2 - 2 rho23),
##   beta = beta_3 + omega (beta_2 - beta_1), se^2 = 1/n - omega (rho12 - rho13).
##   v1.1 default (--ovp, on by default): r12, r13, r23 = LDSC cross-trait intercepts
##   (gcov_int) of the three GWAS; v1.0 / no overlap correction: r12 = gcov_int, r13 = r23 = 0.
## Here all SNPs are independent nulls, so the LDSC intercept is the correlation of the
## z-scores across SNPs; it is estimated within each array (one cohort, 5e4 SNPs per rho),
## as a genome-wide LDSC run would be for one data set.
## GWAS inputs: linear mixed model with the GRM of the respective sample (mm) or linear
## regression (lm). ESS = our effective-sample-size version (typeIerror_split_rev1.R).
##   Rscript typeIerror_split_popdefault_rev1.R <array> [n_chunks=250] [miss list]
setwd("<PROJECT_DIR>")
suppressMessages({ source("code/funcs_v2.R"); source("code/fastscan/funcs_fastscan.R"); source("pop_gwas/Fun.R")
                   source("simulation_code/rev1/sim_dgp_rev1.R") })
options(synsurrg.verbose = FALSE)
args       <- commandArgs(trailingOnly = TRUE)
array_id   <- as.integer(args[1])
num_chunks <- if (length(args) >= 2) as.integer(args[2]) else 250L
miss_vec   <- if (length(args) >= 3) as.numeric(strsplit(args[3], "[,:]")[[1]]) else c(0.5, 0.75)
rho_vec    <- c(0, 0.25, 0.5, 0.75)
n_obs <- 3e4; maf <- 0.25; chunk_size <- 200L
OUT <- "simulation_code/results_rev1/typeIerror_split_popdefault/"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
t0 <- Sys.time()
tick <- function(...) cat(sprintf("[%7.1f s] ", as.numeric(difftime(Sys.time(), t0, units = "secs"))), ..., "\n", sep = "")

## POP-TOOLS compute.py::_cal_qt_wtd, returns -log10 P
pop_tools <- function(Z1, Z2, Z3, n, N1, N2, r12, r13, r23) {
  rho12 <- r12 / sqrt(N1 * n); rho13 <- r13 / sqrt(N2 * n); rho23 <- r23 / sqrt(N1 * N2)
  omega <- (rho12 - rho13) / (1 / N1 + 1 / N2 - 2 * rho23)
  b <- Z3 / sqrt(n) + omega * (Z2 / sqrt(N2) - Z1 / sqrt(N1))
  se <- sqrt(1 / n - omega * (rho12 - rho13))
  z <- b / se
  -(pnorm(-abs(z), log.p = TRUE) + log(2)) / log(10)
}
zz <- function(b, v) b / sqrt(v)

for (miss in miss_vec) {
  out_file <- sprintf("%sGRMr_0.5_split_missing_%s_array_%d.rds", OUT, miss, array_id)
  if (file.exists(out_file)) { tick("exists: ", out_file); next }
  seed <- 20261101L + 1000L * match(miss, c(0.25, 0.5, 0.75, 0.9)) + array_id   # as typeIerror_split_rev1.R
  set.seed(seed)
  n_all <- round(n_obs / (1 - miss)); n_miss <- n_all - n_obs
  coh <- make_cohort(n_all, prop_related = 1, r = 0.5)
  lab <- label_set(coh, miss, "random")
  x <- rnorm(n_all)
  split_pairs <- mean((coh$pair1 %in% lab) != (coh$pair2 %in% lab))
  fits <- lapply(rho_vec, function(rho) {
    e <- draw_noise(coh, vc_from_total(rho))
    mydf <- make_mydf(coh, Y = e[, 1], S = e[, 2], x = x, lab = lab)
    mydf_h <- mydf; mydf_h$Y_obs[lab] <- mydf$S[lab]          # Yhat in the labelled sample, for its OLS GWAS
    list(obs = ObsG_typeIerror_step1(mydf), obs_hat = ObsG_hatY_typeIerror_step1(mydf),
         unobs_hat = unObsG_hatY_typeIerror_step1(mydf), obs_lm = ObsG_typeIerror_step1_lm(mydf),
         obs_hat_lm = ObsG_typeIerror_step1_lm(mydf_h), unobs_lm = unObsG_hatY_typeIerror_step1_lm(mydf),
         r_pheno = cor(mydf$Y[lab], mydf$S[lab]))
  })
  tick("miss ", miss, ": null models fitted (seed ", seed, "; ", round(100 * split_pairs, 1), "% of pairs split)")
  zs <- vector("list", length(rho_vec))
  for (ci in seq_len(num_chunks)) {
    G <- gene_drop_cohort(coh, chunk_size, maf)
    for (ri in seq_along(rho_vec)) {
      f <- fits[[ri]]
      o  <- score_test_ObsG_multiply(g_matrix = G, step1_pars = f$obs)
      h1 <- score_test_ObsG_hatY_multiply(g_matrix = G, step1_pars = f$obs_hat)
      h2 <- score_test_unObsG_hatY_multiply(g_matrix = G, step1_pars = f$unobs_hat)
      l3 <- score_test_ObsG_lm_multiply(g_matrix = G, step1_pars = f$obs_lm)
      l1 <- score_test_ObsG_lm_multiply(g_matrix = G, step1_pars = f$obs_hat_lm)
      l2 <- score_test_unObsG_hatY_lm_multiply(g_matrix = G, step1_pars = f$unobs_lm)
      zs[[ri]][[ci]] <- cbind(
        Z1mm = zz(h1$hat_beta_ObsG_hatY, h1$var_hat_beta_ObsG_hatY),
        Z2mm = zz(h2$hat_beta_unObsG_hatY, h2$var_hat_beta_unObsG_hatY),
        Z3mm = zz(o$hat_beta_ObsG, o$var_hat_beta_ObsG),
        Z1lm = zz(l1$hat_beta_ObsG, l1$var_hat_beta_ObsG),
        Z2lm = zz(l2$hat_beta_unObsG_hatY, l2$var_hat_beta_unObsG_hatY),
        Z3lm = zz(l3$hat_beta_ObsG, l3$var_hat_beta_ObsG),
        neff_lab = n_obs * l3$var_hat_beta_ObsG / o$var_hat_beta_ObsG,
        neff_unlab = n_miss * l2$var_hat_beta_unObsG_hatY / h2$var_hat_beta_unObsG_hatY)
    }
    if (ci %% 50 == 0) tick("chunk ", ci, "/", num_chunks)
  }
  out <- list(); rr <- list()
  for (ri in seq_along(rho_vec)) {
    Z <- do.call(rbind, zs[[ri]])
    r <- list(mm = cor(Z[, c("Z1mm", "Z2mm", "Z3mm")]), lm = cor(Z[, c("Z1lm", "Z2lm", "Z3lm")]))
    p <- list()
    for (inp in c("mm", "lm")) {
      Z1 <- Z[, paste0("Z1", inp)]; Z2 <- Z[, paste0("Z2", inp)]; Z3 <- Z[, paste0("Z3", inp)]; R <- r[[inp]]
      p[[paste0("POPv11_", inp)]] <- pop_tools(Z1, Z2, Z3, n_obs, n_obs, n_miss, R[3, 1], R[3, 2], R[1, 2])
      p[[paste0("POPv10_", inp)]] <- pop_tools(Z1, Z2, Z3, n_obs, n_obs, n_miss, R[3, 1], 0, 0)
    }
    ess <- cal_qt_opt_vec(data.frame(Z1 = Z[, "Z1mm"], Z2 = Z[, "Z2mm"], Z3 = Z[, "Z3mm"]),
                          n = Z[, "neff_lab"], N = Z[, "neff_unlab"], r = rho_vec[ri], eaf = maf)
    p$POP_ESS <- -log10(ess$P)
    p$ObsLM <- -(pnorm(-abs(Z[, "Z3lm"]), log.p = TRUE) + log(2)) / log(10)
    out[[paste0("rho_", rho_vec[ri])]] <- do.call(cbind, p)
    rr[[paste0("rho_", rho_vec[ri])]] <- c(r, r_pheno = fits[[ri]]$r_pheno)
  }
  attr(out, "r_est") <- rr
  attr(out, "settings") <- list(GRMr = 0.5, design = "random labelling (split pairs)", miss = miss, n_obs = n_obs,
                                n_all = n_all, split_pairs = split_pairs, seed = seed, num_chunks = num_chunks, maf = maf,
                                code = "simulation_code/rev1/typeIerror_split_popdefault_rev1.R")
  saveRDS(out, out_file)
  tick("saved ", out_file)
}
