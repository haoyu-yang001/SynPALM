## Type I error of POP-GWAS in its original form (Miao et al. 2024; POP-TOOLS defaults)
## against Syn-PALM when relatives are split between the labelled and the unlabelled sets
## (Xihong 12-20: does POP-GWAS need independent samples?).
## Cohort: sib pairs (r = 0.5), n_obs = 30,000 labelled; tauT = 0.7, tauS = 0.4,
## sigmaT = 0.7, sigmaS = 0.5, MAF 0.25 (as typeIerror_split_rev1.R).
## Labelling designs:
##   random : individuals labelled completely at random
##   split  : one member of a pair is labelled, the other not; the labelled come one per
##            pair from a random subset of the pairs (pi = 0.5: every pair split), so every
##            labelled individual has an unlabelled sibling
## Covariance settings (vc): rho = 0.5 and 0.75 with the 3:2 genetic : residual split of the
## other simulations, and rho_g = 0.95, rho_e = 0.9 (rho = 0.92).
## POP-GWAS (POP-TOOLS compute.py::_cal_qt_wtd), nominal n = N1 = n_obs, N2 = n_miss:
##   POPv10 : original form, r12 = LDSC intercept of (Y, Yhat) in the labelled, r13 = r23 = 0
##   POPv11 : sample-overlap correction (default of POP-TOOLS >= 1.1), r12, r13, r23 = LDSC
##            intercepts. Independent null SNPs: the intercept is the correlation of the
##            z-scores across the SNPs of the data set (one array = one data set).
##   POP_ESS: the effective-sample-size version of the paper (typeIerror_split_rev1.R).
##   inputs mm = mixed-model GWAS with the GRM of each sample, lm = linear regression.
##   Rscript typeIerror_popfail_rev1.R <array> <design> <miss> [n_chunks=50] [synpalm=0] [vc ids, e.g. 1:2:3] [out subdir]
setwd("<PROJECT_DIR>")
suppressMessages({ source("code/funcs_v2.R"); source("code/fastscan/funcs_fastscan.R"); source("pop_gwas/Fun.R")
                   source("simulation_code/rev1/sim_dgp_rev1.R") })
options(synsurrg.verbose = FALSE)
args       <- commandArgs(trailingOnly = TRUE)
array_id   <- as.integer(args[1]); design <- args[2]; miss <- as.numeric(args[3])
num_chunks <- if (length(args) >= 4) as.integer(args[4]) else 50L
do_syn     <- if (length(args) >= 5) as.integer(args[5]) == 1L else FALSE
vc_ids     <- if (length(args) >= 6) as.integer(strsplit(args[6], "[,:]")[[1]]) else 1:3
sub        <- if (length(args) >= 7) args[7] else "screen"
VCS <- list(function() vc_from_total(0.5), function() vc_from_total(0.75), function() vc_from_rho(0.95, 0.9))
VC_NAME <- c("rho0.5_32", "rho0.75_32", "rhog0.95_rhoe0.9")
n_obs <- 3e4; maf <- 0.25; chunk_size <- 200L
OUT <- sprintf("simulation_code/results_rev1/typeIerror_popfail/%s/", sub)
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
out_file <- sprintf("%s%s_miss%s_vc%s_syn%d_array_%d.rds", OUT, design, miss, paste(vc_ids, collapse = ""), do_syn, array_id)
if (file.exists(out_file)) { cat("exists:", out_file, "\n"); quit(save = "no") }
t0 <- Sys.time()
tick <- function(...) cat(sprintf("[%7.1f s] ", as.numeric(difftime(Sys.time(), t0, units = "secs"))), ..., "\n", sep = "")

label_split <- function(coh, miss) {      # one member of a random subset of pairs
  n_lab <- round(coh$n_all * (1 - miss)); np <- length(coh$pair1)
  stopifnot(n_lab <= np)
  k <- sort(sample.int(np, n_lab)); one <- runif(n_lab) < 0.5
  sort(ifelse(one, coh$pair1[k], coh$pair2[k]))
}
## mixedU (e.g. mixed80): a share U% of the labelled individuals have an unlabelled sibling
## (one member of a pair labelled), the others are in fully labelled pairs, so that the
## genetic covariances remain estimable from labelled relative pairs
label_mixed <- function(coh, miss, u) {
  n_lab <- round(coh$n_all * (1 - miss)); np <- length(coh$pair1)
  b <- round(u * n_lab); a <- (n_lab - b) %/% 2; b <- n_lab - 2L * a
  stopifnot(a + b <= np)
  k <- sample.int(np, a + b); kf <- k[seq_len(a)]; ks <- k[a + seq_len(b)]
  one <- runif(b) < 0.5
  sort(c(coh$pair1[kf], coh$pair2[kf], ifelse(one, coh$pair1[ks], coh$pair2[ks])))
}
pop_tools <- function(Z1, Z2, Z3, n, N1, N2, r12, r13, r23) {
  rho12 <- r12 / sqrt(N1 * n); rho13 <- r13 / sqrt(N2 * n); rho23 <- r23 / sqrt(N1 * N2)
  omega <- (rho12 - rho13) / (1 / N1 + 1 / N2 - 2 * rho23)
  z <- (Z3 / sqrt(n) + omega * (Z2 / sqrt(N2) - Z1 / sqrt(N1))) / sqrt(1 / n - omega * (rho12 - rho13))
  -(pnorm(-abs(z), log.p = TRUE) + log(2)) / log(10)
}
zz <- function(b, v) b / sqrt(v)
z_to_lp <- function(z) -(pnorm(-abs(z), log.p = TRUE) + log(2)) / log(10)

seed <- 20261221L + 100000L * match(design, c("random", "split", "mixed80", "mixed60", "mixed90")) + 10000L * match(miss, c(0.5, 0.75, 0.9)) +
        1000L * as.integer(do_syn) + array_id
set.seed(seed)
n_all <- round(n_obs / (1 - miss)); n_miss <- n_all - n_obs
coh <- make_cohort(n_all, prop_related = 1, r = 0.5)
lab <- if (design == "split") label_split(coh, miss) else if (startsWith(design, "mixed")) label_mixed(coh, miss, as.numeric(sub("mixed", "", design)) / 100) else label_set(coh, miss, "random")
x <- rnorm(n_all)
split_pairs <- mean((coh$pair1 %in% lab) != (coh$pair2 %in% lab))
lab_with_unlab_sib <- mean(ifelse(lab %% 2 == 1, !((lab + 1L) %in% lab), !((lab - 1L) %in% lab)))
fits <- lapply(vc_ids, function(v) {
  vc <- VCS[[v]](); e <- draw_noise(coh, vc)
  mydf <- make_mydf(coh, Y = e[, 1], S = e[, 2], x = x, lab = lab)
  mydf_h <- mydf; mydf_h$Y_obs[lab] <- mydf$S[lab]
  list(syn = if (do_syn) add_fastscan_cache(SynSurrG_typeIerror_step1(mydf)) else NULL,
       obs = ObsG_typeIerror_step1(mydf), obs_hat = ObsG_hatY_typeIerror_step1(mydf),
       unobs_hat = unObsG_hatY_typeIerror_step1(mydf), obs_lm = ObsG_typeIerror_step1_lm(mydf),
       obs_hat_lm = ObsG_typeIerror_step1_lm(mydf_h), unobs_lm = unObsG_hatY_typeIerror_step1_lm(mydf),
       rho = vc$rho, r_pheno = cor(mydf$Y[lab], mydf$S[lab]))
})
tick(design, " miss ", miss, ": null models fitted (seed ", seed, "; ", round(100 * split_pairs, 1), "% of pairs split; ",
     round(100 * lab_with_unlab_sib, 1), "% of labelled have an unlabelled sib)")
zs <- vector("list", length(vc_ids))
for (ci in seq_len(num_chunks)) {
  G <- gene_drop_cohort(coh, chunk_size, maf)
  for (vi in seq_along(vc_ids)) {
    f <- fits[[vi]]
    o  <- score_test_ObsG_multiply(g_matrix = G, step1_pars = f$obs)
    h1 <- score_test_ObsG_hatY_multiply(g_matrix = G, step1_pars = f$obs_hat)
    h2 <- score_test_unObsG_hatY_multiply(g_matrix = G, step1_pars = f$unobs_hat)
    l3 <- score_test_ObsG_lm_multiply(g_matrix = G, step1_pars = f$obs_lm)
    l1 <- score_test_ObsG_lm_multiply(g_matrix = G, step1_pars = f$obs_hat_lm)
    l2 <- score_test_unObsG_hatY_lm_multiply(g_matrix = G, step1_pars = f$unobs_lm)
    zs[[vi]][[ci]] <- cbind(
      SynPALM = if (do_syn) score_test_SynSurrG_fast(G, f$syn)$negative_log10_pval_SynSurrG else NA_real_,
      ObsGWAS = o$negative_log10_pval_ObsG,
      Z1mm = zz(h1$hat_beta_ObsG_hatY, h1$var_hat_beta_ObsG_hatY), Z2mm = zz(h2$hat_beta_unObsG_hatY, h2$var_hat_beta_unObsG_hatY),
      Z3mm = zz(o$hat_beta_ObsG, o$var_hat_beta_ObsG),
      Z1lm = zz(l1$hat_beta_ObsG, l1$var_hat_beta_ObsG), Z2lm = zz(l2$hat_beta_unObsG_hatY, l2$var_hat_beta_unObsG_hatY),
      Z3lm = zz(l3$hat_beta_ObsG, l3$var_hat_beta_ObsG),
      neff_lab = n_obs * l3$var_hat_beta_ObsG / o$var_hat_beta_ObsG,
      neff_unlab = n_miss * l2$var_hat_beta_unObsG_hatY / h2$var_hat_beta_unObsG_hatY)
  }
  if (ci %% 25 == 0) tick("chunk ", ci, "/", num_chunks)
}
out <- list(); rr <- list()
for (vi in seq_along(vc_ids)) {
  Z <- do.call(rbind, zs[[vi]])
  r <- list(mm = cor(Z[, c("Z1mm", "Z2mm", "Z3mm")]), lm = cor(Z[, c("Z1lm", "Z2lm", "Z3lm")]))
  p <- list(SynPALM = Z[, "SynPALM"], ObsGWAS = Z[, "ObsGWAS"])
  for (inp in c("mm", "lm")) {
    Z1 <- Z[, paste0("Z1", inp)]; Z2 <- Z[, paste0("Z2", inp)]; Z3 <- Z[, paste0("Z3", inp)]; R <- r[[inp]]
    p[[paste0("POPv10_", inp)]] <- pop_tools(Z1, Z2, Z3, n_obs, n_obs, n_miss, R[3, 1], 0, 0)
    p[[paste0("POPv11_", inp)]] <- pop_tools(Z1, Z2, Z3, n_obs, n_obs, n_miss, R[3, 1], R[3, 2], R[1, 2])
  }
  ess <- cal_qt_opt_vec(data.frame(Z1 = Z[, "Z1mm"], Z2 = Z[, "Z2mm"], Z3 = Z[, "Z3mm"]),
                        n = Z[, "neff_lab"], N = Z[, "neff_unlab"], r = fits[[vi]]$rho, eaf = maf)
  p$POP_ESS <- -log10(ess$P)
  p$ObsLM <- z_to_lp(Z[, "Z3lm"])
  out[[VC_NAME[vc_ids[vi]]]] <- do.call(cbind, p)
  rr[[VC_NAME[vc_ids[vi]]]] <- c(r, rho = fits[[vi]]$rho, r_pheno = fits[[vi]]$r_pheno)
}
attr(out, "r_est") <- rr
attr(out, "settings") <- list(design = design, miss = miss, n_obs = n_obs, n_all = n_all, split_pairs = split_pairs,
                              lab_with_unlab_sib = lab_with_unlab_sib, seed = seed, num_chunks = num_chunks, maf = maf,
                              synpalm = do_syn, code = "simulation_code/rev1/typeIerror_popfail_rev1.R")
saveRDS(out, out_file)
tick("saved ", out_file)
