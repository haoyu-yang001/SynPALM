## =====================================================================
## STEP 2 of 2 (production) -- genome-wide scan of ALL SNPs for ONE protein.
## Null models are fitted once; the genome is cut into NSEG segments, each
## segment is scanned in blocks spread over SLURM_CPUS_PER_TASK forked workers
## and saved on its own, so a rerun skips finished segments.
## Same per-SNP computation as step2_scan_fast.R (validated against funcs_v2).
##
##   Rscript step2_protein_fast.R <protein_index> [NSEG]
##
## (header of step2_scan_fast.R follows)
## Reads the cross-fitted synthetic phenotype cached by step 1 and scans with
## the vectorised score test in code/fastscan/funcs_fastscan.R (same output as
## score_test_SynSurrG_multiply, without the per-SNP loop).
##
##   Rscript step2_scan_fast.R <protein_index> <chunk_array> <arraynum>
##
## env: SYNPALM_S1_TAG   step-1 tag to read (default _cf_noPRS_noPC; a
##                       permutation run is e.g. _cf_noPRS_noPC_PERMUTED1)
##      SYNPALM_COND_SNPS comma-separated rsids added as covariates to every null
##                       model (conditional scan, e.g. a cis-pQTL that dominates the
##                       protein); their own rows are copied from SYNPALM_UNCOND_FILE,
##                       the unconditional scan of the same protein
##      SYNPALM_VALIDATE =1 also runs the funcs_v2 per-SNP functions on the
##                       first 200 SNPs and prints the largest differences
## =====================================================================

library(data.table)
library(dplyr)
library(Matrix)

setwd("<PROJECT_DIR>")
source("code/funcs_v2.R")
source("code/fastscan/funcs_fastscan.R")
S1_TAG   <- Sys.getenv("SYNPALM_S1_TAG", "_cf_noPRS_noPC")
VALIDATE <- identical(Sys.getenv("SYNPALM_VALIDATE", "0"), "1")
t_start  <- Sys.time()
tick <- function(...) cat(sprintf("[%6.1f s] ", as.numeric(difftime(Sys.time(), t_start, units = "secs"))), ..., "\n", sep = "")

args          <- commandArgs(trailingOnly = TRUE)
protein_index <- as.integer(args[1])
NSEG          <- if (length(args) >= 2) as.integer(args[2]) else 10L
NCORES        <- max(1L, as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1")))

sgrm <- get(load("<GRM_DIR>/grmout_nRandomSNPs_0.sGRM.RData"))
sgrm <- sgrm * 2
colnames(sgrm) <- sapply(colnames(sgrm), function(x) strsplit(x, "_")[[1]][1])
rownames(sgrm) <- sapply(rownames(sgrm), function(x) strsplit(x, "_")[[1]][1])

## covariates only -- the 2,920-column protein table is not needed here
df_allUKB_eur <- fread("data/df_allUKB_eur1.tsv", sep = "\t", header = TRUE,
                       data.table = FALSE, select = c("eid", "UKBcentre"))
df_all_variables_eur_orignal <- fread("data/extracted_pheno_data528_eur.tsv",
                                      sep = "\t", header = TRUE, data.table = FALSE)
protein_names <- colnames(fread("data/df_allUKB_eur1.tsv", nrows = 0))[49:2968]
this_protein  <- protein_names[protein_index]

FD <- readRDS("data/crossfit_folds_K5.rds")
idx <- match(FD$analysis_eid, df_all_variables_eur_orignal$eid)
df_all_variables_eur <- df_all_variables_eur_orignal[idx, ]
rm(df_all_variables_eur_orignal); gc()

outdir  <- paste0("results/allukb_protein_pQTL_european_discovery/", this_protein, "/")
s1_file <- paste0(outdir, this_protein, "_synthetic_phenotype", S1_TAG, ".rds")
if (!file.exists(s1_file))
  stop("step-1 output missing for ", this_protein, ": ", s1_file,
       "\nRun step1_protein_crossfit.R for this protein first.")
S1 <- readRDS(s1_file)

## Guards. A permuted synthetic phenotype must never reach the scan, and the
## PRS setting used in step 1 is recorded here so the log says which it was.
stopifnot(identical(as.character(S1$eid), as.character(FD$analysis_eid)))
if (isTRUE(S1$permuted) != grepl("_PERMUTED", S1_TAG))
  stop("step-1 cache ", s1_file, " has permuted = ", S1$permuted, " but S1_TAG = ", S1_TAG)
if (!identical(S1$use_prs, FALSE) || !identical(S1$use_pcs, FALSE))
  stop("step-1 cache ", s1_file, " was built with PRS or PCs in the forest")
cat(sprintf("using step-1 cache %s: rho_oof = %.4f, n_obs = %d, use_prs = %s, use_pcs = %s\n",
            basename(s1_file), S1$rho_oof, S1$n_obs, S1$use_prs, S1$use_pcs))

## the observed protein for this protein only
y_all <- fread("data/df_allUKB_eur1.tsv", sep = "\t", header = TRUE, data.table = FALSE,
               select = c("eid", this_protein))
y_all <- y_all[match(FD$analysis_eid, y_all$eid), this_protein]

GRM                 <- sgrm[FD$index_all, FD$index_all]
independent_indices <- FD$independent_indices

cov_id  <- c("p21022", paste0("p22009_a", 1:20), "p31", "p22000")
test_df <- df_all_variables_eur[, c("eid", cov_id)]
colnames(test_df) <- c("eid", "age", paste0("geneticPC", 1:20), "sex", "batch")
test_df <- test_df %>% left_join(df_allUKB_eur, by = "eid")
test_df$age2     <- test_df$age^2
test_df$age_sex  <- test_df$age * (as.numeric(test_df$sex) - 1)
test_df$age2_sex <- test_df$age2 * (as.numeric(test_df$sex) - 1)
test_df$protein     <- y_all
test_df$protein_hat <- S1$protein_hat
stopifnot(all(as.character(test_df$eid) == as.character(FD$analysis_eid)))
rm(df_all_variables_eur, df_allUKB_eur); gc()

test_df <- INT(test_df, "protein")
n <- nrow(test_df)
r <- rank(test_df %>% pull(protein_hat))
test_df$yhat_int <- qnorm((r - 0.375) / (n - 2 * 0.375 + 1))

test_df_dmm     <- model.matrix(~ sex + batch + UKBcentre, data = test_df)
continuous_vars <- test_df[, setdiff(colnames(test_df), c("sex", "batch", "UKBcentre"))]
test_df_transformed <- cbind(continuous_vars, test_df_dmm)
test_df_transformed$`(Intercept)` <- NULL
colnames(test_df_transformed) <- gsub("-", "_", colnames(test_df_transformed))

COND_SNPS <- Filter(nzchar, strsplit(Sys.getenv("SYNPALM_COND_SNPS", ""), ",")[[1]])
if (length(COND_SNPS)) {
  Gc <- BEDMatrix::BEDMatrix(path = "genotype_data/ukb_cal_allchr_v2_whiteb_QC.bed", simple_names = TRUE)
  gc_mat <- as.matrix(Gc[match(test_df_transformed$eid, rownames(Gc)), COND_SNPS, drop = FALSE])
  for (j in seq_along(COND_SNPS)) {
    g <- gc_mat[, j]; g[is.na(g)] <- mean(g, na.rm = TRUE)
    test_df_transformed[[paste0("cond_", COND_SNPS[j])]] <- g
  }
  rm(Gc, gc_mat)
  tick("conditioning on ", paste(COND_SNPS, collapse = ", "))
}
obs_protein_index <- which(!is.na(test_df_transformed$protein))
X_all_names <- setdiff(colnames(test_df_transformed),
                       c("eid", "protein", "protein_hat", "int", "yhat_int"))
mydf <- list(X_all = test_df_transformed[, X_all_names],
             S     = test_df_transformed$yhat_int,
             Y_obs = test_df_transformed$int,
             GRM   = GRM)

tick("data ready")
SynSurrG_step1_pars <- SynSurrG_ablation_estimate(mydf)
vcu <- SynSurrG_step1_pars$vc$used
SynSurrG_step1_pars <- add_fastscan_cache(SynSurrG_step1_pars,
                         Sigma22 = vcu[["tau_S2"]] * GRM + vcu[["sigma_S2"]] * Diagonal(nrow(GRM)))
tick("Syn-PALM null model")

## ---- Supplementary Section "near optimality": ||V2||_F / ||V1||_F for LEP with the
## cross-fitted, no-PRS synthetic phenotype and the variance components of the scan
## (revision, 2026-11-03; replaces the value from code/nearly_optimal_code.R, which used
## the submitted single training split with a polygenic score).
##   V1 = Sigma11 - Sigma12 Sigma22^-1 Sigma21
##   V2 = Sigma12 Sigma22^-1 Z (Z' Sigma22^-1 Z)^-1 Z' Sigma22^-1 Sigma21 = C M C',
##   Z = (G, X) with G the first variant, as in the original computation;
##   ||V2||_F^2 = tr(M C'C M C'C), so V2 is never formed.
##   Rscript code/post_cf3/lep_frobenius_cf.R 1571
P  <- SynSurrG_step1_pars
B  <- P$Sigma12_Sigma22inv
V1 <- P$Sigma11 - P$Cmat                     # Cmat = Sigma12 Sigma22^-1 Sigma21 (cache)
nf_V1 <- sqrt(sum(V1^2))
G0 <- BEDMatrix::BEDMatrix(path = "genotype_data/ukb_cal_allchr_v2_whiteb_QC.bed", simple_names = TRUE)
matched_indices <- match(test_df_transformed$eid, rownames(G0))
stopifnot(!anyNA(matched_indices))
g <- as.numeric(G0[matched_indices, 1]); g[is.na(g)] <- 0
## Z = (g, X): build Z' Sigma22^-1 Z and C = Sigma12 Sigma22^-1 Z from the cached
## X-parts of the null model (Att = Sigma22^-1 X, A22 = X' Sigma22^-1 X, bt2 = B X)
u    <- as.numeric(Matrix::solve(P$ch22, g, system = "A"))   # Sigma22^-1 g (sparse Cholesky of the cache)
gAX  <- as.numeric(crossprod(as.matrix(P$Att), g))
Amat <- rbind(c(sum(g * u), gAX), cbind(gAX, as.matrix(P$A22)))
M    <- solve(Amat)
C    <- cbind(as.numeric(B %*% g), as.matrix(P$bt2))
CtC  <- crossprod(C)
MC  <- M %*% CtC
nf_V2 <- sqrt(sum(diag(MC %*% MC)))
cat(sprintf("protein %s: n_obs %d, ||V1||_F %.6g, ||V2||_F %.6g, ratio %.6g\n",
            this_protein, length(P$obs_protein_index), nf_V1, nf_V2, nf_V2 / nf_V1))
print(P$vc$used)
saveRDS(list(protein = this_protein, nf_V1 = nf_V1, nf_V2 = nf_V2, ratio = nf_V2 / nf_V1, vc = P$vc),
        "results/table_results_cf_noPRS_noPC/lep_frobenius_cf.rds")
