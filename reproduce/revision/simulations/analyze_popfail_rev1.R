## Summary of typeIerror_popfail_rev1.R: type I error and lambda_GC (pooled over arrays) by setting and method.
##   Rscript simulation_code/rev1/analyze_popfail_rev1.R [subdir=main]
suppressMessages(library(data.table))
setwd("<PROJECT_DIR>")
sub <- commandArgs(TRUE)[1]; if (is.na(sub)) sub <- "main"
dir <- sprintf("simulation_code/results_rev1/typeIerror_popfail/%s/", sub)
ff <- list.files(dir, full.names = TRUE, pattern = "rds$")
acc <- list()
for (f in ff) { x <- readRDS(f); s <- attr(x, "settings")
  for (v in names(x)) { key <- paste(s$design, s$miss, v, sep = "|"); acc[[key]] <- c(acc[[key]], list(x[[v]])) } }
rows <- list()
for (key in names(acc)) { m <- do.call(rbind, acc[[key]]); k <- strsplit(key, "|", fixed = TRUE)[[1]]
  for (meth in colnames(m)) { lp <- m[, meth]; lp <- lp[is.finite(lp)]; if (!length(lp)) next
    rows[[length(rows) + 1]] <- data.table(design = k[1], miss = as.numeric(k[2]), vc = k[3], method = meth, arrays = length(acc[[key]]),
      nsnp = length(lp), t1e_1e3 = mean(lp >= 3), t1e_1e4 = mean(lp >= 4), t1e_1e5 = mean(lp >= 5), t1e_1e6 = mean(lp >= 6),
      lambda = qchisq(10^(-median(lp)), 1, lower.tail = FALSE) / qchisq(0.5, 1)) } }
r <- rbindlist(rows)
fwrite(r, sprintf("%ssummary_popfail.csv", dir))
options(width = 250)
for (vv in c("lambda", "t1e_1e3", "t1e_1e4", "t1e_1e5")) { cat("\n", vv, "\n"); print(dcast(r, design + miss + vc + nsnp ~ method, value.var = vv, fun.aggregate = function(z) signif(z, 3))) }
