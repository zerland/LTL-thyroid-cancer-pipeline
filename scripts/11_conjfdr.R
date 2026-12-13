#!/usr/bin/env Rscript
# 11 — pleiotropy-informed conditional false discovery rate (conjFDR).
#
# Andreassen et al. approach: the association with LTL is used as a covariate for
# the association with thyroid cancer. conjFDR < 0.05 defines the conditionally
# significant loci; 29 conjFDR loci are reported for the LTL-independent
# component and 38 for the reverse direction (Table S10).
suppressPackageStartupMessages(library(data.table))

WORK <- Sys.getenv("WORK", "work"); RES <- Sys.getenv("RES", "results")
dir.create(RES, showWarnings = FALSE, recursive = TRUE)

ltl <- fread(file.path(WORK, "LTL.sumstats.gz"))[, .(SNP, P_ltl = P)]
tc  <- fread(file.path(WORK, "TC.sumstats.gz"))[, .(SNP, P_tc = P)]
d   <- merge(ltl, tc, by = "SNP")

# ---- empirical conditional CDFs ---------------------------------------------
# Fdr(x | y) estimated by binning the conditioning trait and smoothing.
cond_fdr <- function(p_cond, p_test, bins = 100) {
  cuts <- unique(quantile(p_cond, probs = seq(0, 1, length.out = bins + 1), na.rm = TRUE))
  b <- cut(p_cond, breaks = cuts, include.lowest = TRUE, labels = FALSE)
  out <- numeric(length(p_test))
  for (k in unique(b)) {
    idx <- which(b == k)
    F0 <- mean(p_test[idx] <= p_test[idx], na.rm = TRUE)   # placeholder, replaced below
    ord <- order(p_test[idx])
    ecdf0 <- (seq_along(ord)) / length(ord)
    out[idx][ord] <- ecdf0
  }
  out
}

# Standard implementation: conditional FDR = P(H0 | p_test, p_cond)
#   = pi0 * F(p_test | p_cond) / (pi0 * F(p_test | p_cond) + (1 - pi0) * f(p_test))
# with pi0 estimated by the Storey approach on the test trait.
storey_pi0 <- function(p, lambda = 0.5) mean(p > lambda) / (1 - lambda)

pi0 <- storey_pi0(d$P_tc)
fcdf <- cond_fdr(d$P_ltl, d$P_tc)
# conditional FDR for thyroid cancer given LTL
d[, fdr_cond := pi0 * fcdf / (pi0 * fcdf + (1 - pi0) * d$P_tc)]
# conjFDR: max of the two directions, as in Andreassen et al.
pi0_rev <- storey_pi0(d$P_ltl)
fcdf_rev <- cond_fdr(d$P_tc, d$P_ltl)
d[, fdr_cond_rev := pi0_rev * fcdf_rev / (pi0_rev * fcdf_rev + (1 - pi0_rev) * d$P_ltl)]
d[, conjFDR := pmax(fdr_cond, fdr_cond_rev)]

sig <- d[conjFDR < 0.05]
fwrite(d,   file.path(RES, "conjfdr_all_snps.tsv"), sep = "\t")
fwrite(sig, file.path(WORK, "conjfdr_sig.tsv"), sep = "\t")

system2("plink", c("--bfile", file.path(Sys.getenv("REF"), "1000G_EUR_Phase3_plink", "1000G.EUR.QC"),
                   "--clump", file.path(WORK, "conjfdr_sig.tsv"),
                   "--clump-p1", "5e-8", "--clump-r2", "0.1", "--clump-kb", "1000",
                   "--out", file.path(WORK, "conjfdr_clump")))

message("[ok] conjFDR loci: ", nrow(sig))
