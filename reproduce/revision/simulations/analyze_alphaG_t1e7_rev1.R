## Type I error of Syn-PALM at 1e-7 for the alpha SNPs of S2 setting 1 (pi = 0.5,
## h_a = 1e-5, K = 10,000; alphaG_rev1.R): pools the 100 arrays of results_rev1/S2/
## (all methods) with the Syn-PALM-only arrays of results_rev1/S2_synonly/
## (ALPHAG_SYN_ONLY=1, arrays > 100, same seed formula), and reports the empirical
## rate, its ratio to the nominal level and an exact Poisson 95% interval of the ratio.
##   Rscript analyze_alphaG_t1e7_rev1.R
## Writes simulation_code/results_rev1/S2_synonly/summary_t1e7.csv.
suppressPackageStartupMessages({ library(data.table) })
setwd("<PROJECT_DIR>")
R <- "simulation_code/results_rev1/"
arr <- function(f) as.integer(sub(".*_array_(\\d+)\\.rds", "\\1", f))
f1 <- list.files(paste0(R, "S2"), "^setting_01_array_\\d+\\.rds$", full.names = TRUE); f1 <- f1[arr(f1) <= 100]
f2 <- list.files(paste0(R, "S2_synonly"), "^setting_01_array_\\d+\\.rds$", full.names = TRUE); f2 <- f2[arr(f2) > 100]
stopifnot(!anyDuplicated(c(arr(f1), arr(f2))))
al <- c(1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 5e-8)
## per-file counts (the pooled table, 2e8 rows, is too large to hold whole)
cnt <- function(f) { d <- as.data.table(readRDS(f))[type %in% c("alpha", "null"), .(type, SynSurrG)]
  d[, .(n = .N, k = list(vapply(al, function(a) sum(SynSurrG >= -log10(a)), 0)),
        lo = sum(SynSurrG < 0.28), w = list(SynSurrG[SynSurrG >= 0.28 & SynSurrG < 0.32])), by = type] }
cs <- lapply(c(f1, f2), cnt)
x <- rbindlist(cs)
out <- rbindlist(lapply(c("alpha", "null"), function(ty) {
  xx <- x[type == ty]; n <- sum(xx$n); K <- Reduce(`+`, xx$k)
  rbindlist(lapply(seq_along(al), function(i) { a <- al[i]; k <- K[i]; ci <- poisson.test(k)$conf.int / (n * a)
    data.table(type = ty, n_tests = n, n_files = length(c(f1, f2)), alpha = a, rejections = k, expected = n * a,
               rate = k / n, ratio = k / (n * a), ratio_lo = ci[1], ratio_hi = ci[2]) }))
}))
## lambda_GC: exact median of -log10 p, from the values near it (-log10 0.5 = 0.301)
xa <- x[type == "alpha"]; N <- sum(xa$n); w <- sort(unlist(xa$w)); r <- ceiling(N / 2) - sum(xa$lo)
stopifnot(r >= 1, r <= length(w))
lam <- qchisq(10^-w[r], 1, lower.tail = FALSE) / qchisq(0.5, 1)
fwrite(out, paste0(R, "S2_synonly/summary_t1e7.csv"))
print(out, digits = 3)
cat("lambda_GC (alpha SNPs):", lam, "\n")
