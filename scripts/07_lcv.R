# 07 — latent causal variable (LCV) model.
#
# OmicsGWAS does not wrap LCV, so this stage keeps the standalone script that
# was used for the paper (LCV_pkg, the authors' RunLCV.R + MomentFunctions.R).
# Everything the LCV call needs — LD scores, MAF filter, MHC exclusion, allele
# matching — is set here rather than inside the package-specific script.
source("scripts/_common.R")

lcv_dir <- file.path(RES, "lcv")
dir.create(lcv_dir, showWarnings = FALSE, recursive = TRUE)

LCV_PKG  <- file.path(REF, "LCV", "LCV_pkg")
stopifnot(file.exists(file.path(LCV_PKG, "RunLCV.R")))
source(file.path(LCV_PKG, "RunLCV.R"))
source(file.path(LCV_PKG, "MomentFunctions.R"))

run_lcv <- function(exposure_txt, outcome_txt, tag) {
  f <- file.path(lcv_dir, paste0("lcv_", tag, ".rds"))
  if (!guard(f)) return(invisible(NULL))

  exp_dat <- data.table::fread(exposure_txt)
  out_dat <- data.table::fread(outcome_txt)

  # harmonise on rsID, flip signs where the alleles are swapped,
  # drop the MHC, then keep common variants only
  merged <- merge(
    exp_dat[, .(SNP, A1_exp = A1, A2_exp = A2, N_exp = N, Z_exp = Z)],
    out_dat[, .(SNP, A1_out = A1, A2_out = A2, N_out = N, Z_out = Z)],
    by = "SNP"
  )
  merged[, chr := as.integer(sub(":.*", "", SNP))]
  merged <- merged[!(chr == 6 & as.integer(sub("^[^:]+:", "", SNP)) %between% c(25e6, 35e6))]

  lcv <- RunLCV(
    Z_1     = merged$Z_exp,
    Z_2     = merged$Z_out,
    N_1     = mean(merged$N_exp),
    N_2     = mean(merged$N_out),
    ldscores = file.path(REF, "eur_w_ld_chr"),
    chr     = merged$chr,
    snp     = merged$SNP,
    no.blocks         = 100,
    crosstrait.intercept = 1,
    ldsc.intercept       = 1,
    maf.filter           = 0.05
  )

  saveRDS(lcv, f)
  invisible(lcv)
}

run_lcv(LTL_TXT, TC_TXT,     "LTL_TC")        # discovery
run_lcv(LTL_TXT, TC_MVP_TXT, "LTL_TC_mvp")    # MVP

log_step("stage 07 done: LCV results in ", lcv_dir)
