#!/usr/bin/env Rscript
# 09 — latent causal variable (LCV) analysis.
#
# Estimates the genetic causal proportion (GCP) between LTL and thyroid cancer
# per cohort. GCP = 1 means the genetic correlation is fully explained by LTL
# acting on thyroid cancer, 0 means the two traits share a common upstream
# factor. This script follows the archived run exactly:
#   100 blocks, crosstrait intercept free, LDSC intercept fixed, MAF > 0.05,
#   MHC removed, alleles matched and z-scores sign-flipped to the exposure.
#
# Reported: gcp 0.789 (SE 0.148) FinnGen, 0.677 (0.210) GCST90627763,
#           0.383 (0.123) MVP; genetic correlations 0.275 / 0.212 / 0.211.
suppressPackageStartupMessages(library(data.table))

root  <- Sys.getenv("WORK", "work")
res   <- Sys.getenv("RES",  "results")
lcv_r <- Sys.getenv("LCV_DIR", "tools/LCV/R")
ld_dir <- file.path(Sys.getenv("REF", "reference"), "eur_w_ld_chr")
dir.create(res, showWarnings = FALSE, recursive = TRUE)

# ---- LD scores --------------------------------------------------------------
ld <- rbindlist(lapply(1:22, function(chr) {
  fread(file.path(ld_dir, paste0(chr, ".l2.ldscore.gz")))
}), use.names = TRUE)
ld <- ld[!duplicated(SNP)]

exposure <- fread(file.path(root, "LTL.sumstats.gz"))
exposure <- exposure[!duplicated(SNP)]

outcome_files <- c(
  FinnGen      = file.path(root, "TC.sumstats.gz"),
  GCST90627763 = file.path(root, "TC_meta.sumstats.gz"),
  MVP          = file.path(root, "TC_mvp.sumstats.gz")
)

prepare_pair <- function(outcome_file) {
  outcome <- fread(outcome_file)
  outcome <- outcome[!duplicated(SNP)]

  d <- merge(ld[, .(CHR, SNP, BP, MAF, L2)],
             exposure[, .(SNP, chr.exp = CHR, pos.exp = BP,
                          A1.exp = A1, A2.exp = A2, Z.exp = Z, N.exp = N)],
             by = "SNP")
  d <- merge(d, outcome[, .(SNP, A1.out = A1, A2.out = A2, Z.out = Z, N.out = N)],
             by = "SNP")

  d <- d[MAF > 0.05]
  d <- d[!(CHR == 6 & BP >= 25000000 & BP <= 35000000)]     # MHC excluded

  same    <- d$A1.exp == d$A1.out & d$A2.exp == d$A2.out
  swapped <- d$A1.exp == d$A2.out & d$A2.exp == d$A1.out
  d <- d[same | swapped]
  d[, Z.out := fifelse(A1.exp == A1.out & A2.exp == A2.out, Z.out, -Z.out)]
  setorder(d, CHR, BP)
  d
}

oldwd <- getwd(); setwd(lcv_r)
source("RunLCV.R"); source("MomentFunctions.R")

results <- list()
for (cohort in names(outcome_files)) {
  message("LCV: ", cohort)
  d <- prepare_pair(outcome_files[[cohort]])
  message("  matched SNPs: ", nrow(d))
  fit <- RunLCV(ell = d$L2, z.1 = d$Z.exp, z.2 = d$Z.out,
                no.blocks = 100,
                crosstrait.intercept = 1,   # estimate, do not force to zero
                ldsc.intercept = 1,         # fix the LDSC intercept
                n.1 = mean(d$N.exp), n.2 = mean(d$N.out))
  results[[cohort]] <- data.table(
    cohort = cohort, n_snp = nrow(d),
    gcp = fit$gcp.pm, gcp_se = fit$gcp.pse, gcp_z = fit$zscore,
    p_gcp_zero = fit$pval.gcpzero.2tailed,
    p_fully_negative = fit$pval.fullycausal[1],
    p_fully_positive = fit$pval.fullycausal[2],
    rg = fit$rho.est, rg_se = fit$rho.err,
    h2_z_ltl = fit$h2.zscore[1], h2_z_outcome = fit$h2.zscore[2])
}
setwd(oldwd)

summary <- rbindlist(results)
fwrite(summary, file.path(res, "tableS17_lcv.tsv"), sep = "\t")
print(summary)
