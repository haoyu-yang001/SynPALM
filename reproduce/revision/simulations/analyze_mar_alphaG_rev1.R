## Summary of mar_alphaG_rev1.R: for alpha-only and null SNPs, type I error, lambda_GC, mean
## z (signed bias in SE units, sign aligned with alpha for alpha SNPs) and mean chi-square.
##   Rscript simulation_code/rev1/analyze_mar_alphaG_rev1.R
suppressMessages(library(data.table))
setwd("<PROJECT_DIR>")
D <- "simulation_code/results_rev1/mar_alphaG/"
ff <- list.files(D, "^setting_.*rds$", full.names = TRUE)
d <- rbindlist(lapply(ff, function(f) { x <- as.data.table(readRDS(f)); s <- attr(readRDS(f), "settings")
  x[, `:=`(label = s$label, miss = s$miss, h_a = s$h_a, K = s$K, arr = s$array)]; x }))
d[, z := hat_beta / sqrt(var_hat_beta)]
r <- d[, .(arrays = uniqueN(arr), tests = .N, t1e_05 = mean(nlp >= -log10(0.05)), t1e_1e2 = mean(nlp >= 2),
           t1e_1e3 = mean(nlp >= 3), lambda = qchisq(10^(-median(nlp)), 1, lower.tail = FALSE) / qchisq(0.5, 1),
           mean_z = mean(z), se_mean_z = sd(z) / sqrt(.N), mean_chi2 = mean(z^2)),
       by = .(label, miss, h_a, K, type, method)]
setorder(r, type, h_a, miss, label, method)
fwrite(r, paste0(D, "summary_mar_alphaG.csv"))
options(width = 220); print(r[, lapply(.SD, function(v) if (is.numeric(v)) signif(v, 3) else v)])
vc <- d[method == "SynSurrG", .(sigma_TS = mean(sigma_TS), tau_TS = mean(tau_TS), tau_S2 = mean(tau_S2)), by = .(label, miss, h_a)]
print(vc)
