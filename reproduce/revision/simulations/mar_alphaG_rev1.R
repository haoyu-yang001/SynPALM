## Labelling that depends on the synthetic phenotype COMBINED with variants that act only
## on the synthetic phenotype (alpha_G != 0, beta_G = 0) -- the case raised in the
## statistical review of the supplement (MAR on S and alpha_G != 0: the moment estimates
## of the variance components are computed on a selected sample, so the conditional
## regression of Y on Yhat may be mis-estimated, which biases the test of beta_G for
## variants that move Yhat).
## Sib pairs, n_obs = 30,000 labelled, rho = 0.5 (3/5 genetic, 2/5 residual), covariate x
## explaining 10% of each phenotype (as S5 of rep_sims_rev1.R / rep_sims_mar_rev1.R):
##   Y = x b_x + u_T + e_T,   S = x b_x + u_S + e_S + alpha sum_j g_j  (K alpha SNPs, h_a each,
##   K h_a = 10% of V_S),  plus 200 null SNPs.
## Labelling: "random" (MCAR, reference) or "mar_s": P(labelled) = plogis(a + b z), z the
## standardised synthetic phenotype S (which carries the alpha SNPs), b = 1 (label_set "mar_s").
## Methods: SynSurrG (Syn-PALM, MoM variance components, as in the paper), SynSurrG_trueVC
## (true components plugged in; tau_S2 includes the alpha-SNP variance), ObsG (labelled only).
##   Rscript mar_alphaG_rev1.R <setting> <array> [n_rep=20]
setwd("<PROJECT_DIR>")
suppressMessages({ source("code/funcs_v2.R"); source("code/fastscan/funcs_fastscan.R")
                   source("simulation_code/rev1/sim_dgp_rev1.R") })
options(synsurrg.verbose = FALSE)
args     <- commandArgs(trailingOnly = TRUE)
setting  <- as.integer(args[1]); array_id <- as.integer(args[2])
n_rep    <- if (length(args) >= 3) as.integer(args[3]) else 20L
S <- expand.grid(label = c("random", "mar_s"), miss = c(0.5, 0.9), h_a = c(1e-3, 1e-2), stringsAsFactors = FALSE)
S$K <- as.integer(round(0.1 / S$h_a))
st <- S[setting, ]
maf <- 0.25; n_obs0 <- 3e4; n_null <- 200L; pve_x <- 0.10
vc <- vc_from_total(0.5)
n_all <- round(n_obs0 / (1 - st$miss))
coh <- make_cohort(n_all, prop_related = 1, r = 0.5)
V_S <- vc$Gm[2, 2] + vc$Em[2, 2]; V_T <- vc$Gm[1, 1] + vc$Em[1, 1]
alpha <- sqrt(st$h_a * V_S / (2 * maf * (1 - maf)))
OUT <- "simulation_code/results_rev1/mar_alphaG/"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
out_file <- sprintf("%ssetting_%02d_array_%03d.rds", OUT, setting, array_id)
if (file.exists(out_file)) quit(save = "no")
seed <- 20261222L + 10000L * setting + array_id
set.seed(seed)
cat(sprintf("setting %d: label %s, miss %s, h_a %g (alpha %.4f), K %d | n %d | seed %d\n",
            setting, st$label, st$miss, st$h_a, alpha, st$K, n_all, seed))

## true variance components (the alpha SNPs act as part of the genetic background of S)
insert_after <- function(f, pattern, expr) {
  b <- as.list(body(f)); i <- which(vapply(b, function(s) grepl(pattern, paste(deparse(s), collapse = " ")), TRUE))
  stopifnot(length(i) == 1L)
  body(f) <- as.call(c(b[1:i], list(expr), b[-(1:i)])); f
}
true_used <- c(tau_T2 = vc$Gm[1, 1], tau_TS = vc$Gm[1, 2], tau_S2 = vc$Gm[2, 2] + st$K * st$h_a * V_S,
               sigma_T2 = vc$Em[1, 1], sigma_TS = vc$Em[1, 2], sigma_S2 = vc$Em[2, 2])
SynSurrG_step1_trueVC <- insert_after(SynSurrG_typeIerror_step1, "^vc <- \\.vc\\$vc$", bquote({
  hat_tau_T2 <- .(true_used[["tau_T2"]]); hat_tau_TS <- .(true_used[["tau_TS"]])
  hat_tau_S2 <- .(true_used[["tau_S2"]]); hat_sigma_T2 <- .(true_used[["sigma_T2"]])
  hat_sigma_TS <- .(true_used[["sigma_TS"]]); hat_sigma_S2 <- .(true_used[["sigma_S2"]])
  vc$used <- .(true_used) }))

rows <- list()
for (k in seq_len(n_rep)) {
  x  <- rnorm(n_all); e <- draw_noise(coh, vc)
  Y  <- sqrt(pve_x * V_T) * x + e[, 1]
  Sv <- sqrt(pve_x * V_S) * x + e[, 2]
  Ga <- gene_drop_cohort(coh, st$K, maf)
  Sv <- Sv + alpha * rowSums(Ga)
  G0 <- gene_drop_cohort(coh, n_null, maf)
  lab <- label_set(coh, st$miss, st$label, x = x, s = Sv)
  mydf <- make_mydf(coh, Y, Sv, x, lab)
  syn  <- add_fastscan_cache(SynSurrG_typeIerror_step1(mydf))
  synT <- add_fastscan_cache(SynSurrG_step1_trueVC(mydf))
  obs  <- ObsG_typeIerror_step1(mydf)
  G <- cbind(Ga, G0); type <- rep(c("alpha", "null"), c(st$K, n_null))
  r <- list(SynSurrG = score_test_SynSurrG_fast(G, syn),
            SynSurrG_trueVC = score_test_SynSurrG_fast(G, synT, label = "SynSurrG_trueVC"),
            ObsG = score_test_ObsG_multiply(G, obs))
  mom <- syn$vc$used
  for (m in names(r)) rows[[length(rows) + 1]] <- data.frame(
    rep = k, method = m, type = type, snp = seq_along(type),
    hat_beta = r[[m]][[paste0("hat_beta_", m)]], var_hat_beta = r[[m]][[paste0("var_hat_beta_", m)]],
    nlp = r[[m]][[paste0("negative_log10_pval_", m)]], n_lab = length(lab),
    tau_T2 = mom[["tau_T2"]], tau_TS = mom[["tau_TS"]], tau_S2 = mom[["tau_S2"]],
    sigma_T2 = mom[["sigma_T2"]], sigma_TS = mom[["sigma_TS"]], sigma_S2 = mom[["sigma_S2"]])
  cat(sprintf("rep %d done (n_lab %d; MoM sigma_TS %.3f vs true %.3f)\n", k, length(lab), mom[["sigma_TS"]], true_used[["sigma_TS"]]))
}
out <- do.call(rbind, rows)
attr(out, "settings") <- c(as.list(st), list(alpha = alpha, rho = vc$rho, n_all = n_all, seed = seed, array = array_id,
                           true_vc = true_used, code = "simulation_code/rev1/mar_alphaG_rev1.R"))
saveRDS(out, out_file)
cat("saved", out_file, "\n")
