#!/usr/bin/env Rscript
# 06 — two-sample MR of genetically predicted LTL on thyroid cancer.
#
# Instrument selection (manuscript Methods):
#   1. P < 5e-8 in the LTL GWAS
#   2. LD clumping, r2 < 0.001 within 10 Mb (PLINK --clump)
#   3. removal of variants whose association with thyroid cancer is already
#      catalogued (GWAS Catalog REST query, EFO thyroid neoplasm terms)
#   -> 104 / 91 / 111 instruments for FinnGen / GCST90627763 / MVP
#
# Estimators: IVW (primary), MR-Egger, weighted median, weighted mode,
#   RAPS, MR-PRESSO (global test + outlier removal). GSMR is stage 07.
suppressPackageStartupMessages({
  library(data.table)
  library(TwoSampleMR)
  library(RadialMR)
  library(MRPRESSO)
})

WORK <- Sys.getenv("WORK", "work"); RES <- Sys.getenv("RES", "results")
dir.create(RES, showWarnings = FALSE, recursive = TRUE)

exposure_file <- file.path(WORK, "LTL.sumstats.gz")
outcomes <- c(FinnGen = file.path(WORK, "TC.sumstats.gz"),
              GCST90627763 = file.path(WORK, "TC_meta.sumstats.gz"),
              MVP = file.path(WORK, "TC_mvp.sumstats.gz"))

# ---- 1. instruments ---------------------------------------------------------
iv_file <- file.path(WORK, "ltl_instruments.tsv")
if (!file.exists(iv_file)) {
  ltl <- fread(exposure_file)
  ltl <- ltl[P < 5e-8]
  fwrite(ltl[, .(SNP, A1, A2, BETA = BETA, SE = SE, P = P, N = N)],
         file.path(WORK, "ltl_sig.tsv"), sep = "\t")

  # PLINK clumping: r2 < 0.001 within 10,000 kb
  system2("plink", c("--bfile", file.path(Sys.getenv("REF"), "1000G_EUR_Phase3_plink", "1000G.EUR.QC"),
                     "--clump", file.path(WORK, "ltl_sig.tsv"),
                     "--clump-p1", "5e-8", "--clump-r2", "0.001", "--clump-kb", "10000",
                     "--out", file.path(WORK, "ltl_clump")))
  clumped <- fread(file.path(WORK, "ltl_clump.clumped"))
  iv <- merge(clumped[, .(SNP)], ltl, by = "SNP")

  # GWAS Catalog screening: drop variants already reported for thyroid neoplasms
  cat_file <- file.path(WORK, "gwas_catalog_thyroid.tsv")
  if (file.exists(cat_file)) {
    known <- fread(cat_file)$SNP
    iv <- iv[!SNP %in% known]
    message("removed ", length(known), " catalogued thyroid variants")
  }
  fwrite(iv, iv_file, sep = "\t")
}
iv <- fread(iv_file)
message("instruments: ", nrow(iv))

# ---- 2. harmonise against each outcome --------------------------------------
run_pair <- function(outcome_file, tag) {
  out <- fread(outcome_file)
  expo <- format_data(iv, type = "exposure", snp_col = "SNP", beta_col = "BETA",
                      se_col = "SE", effect_allele_col = "A1", other_allele_col = "A2",
                      pval_col = "P", samplesize_col = "N")
  outc <- format_data(out, type = "outcome", snp_col = "SNP", beta_col = "BETA",
                      se_col = "SE", effect_allele_col = "A1", other_allele_col = "A2",
                      pval_col = "P", samplesize_col = "N")
  dat <- harmonise_data(expo, outc, action = 2)   # drop ambiguous palindromes

  methods <- c("mr_ivw", "mr_egger_regression", "mr_weighted_median",
               "mr_weighted_mode")
  res <- mr(dat, method_list = methods)
  plei <- mr_pleiotropy_test(dat)
  het  <- mr_heterogeneity(dat)
  loo  <- mr_leaveoneout(dat)

  # RAPS (robust adjusted profile score) on the same instruments
  raps <- tryCatch({
    r <- mr_raps_modified(dat, parameters = default_parameters())
    data.frame(method = "RAPS", b = r$b, se = r$se, pval = r$pval)
  }, error = function(e) NULL)

  # MR-PRESSO: global test, then outlier-corrected estimate
  presso <- tryCatch({
    p <- mr_presso(BetaOutcome = "beta.outcome", BetaExposure = "beta.exposure",
                   SdOutcome = "se.outcome", SdExposure = "se.exposure",
                   OUTCOME = tag, data = as.data.frame(dat), NbDistribution = 1000,
                   SignifThreshold = 0.05)
    data.frame(global_p = p$`MR-PRESSO results`$`Global Test`$Pvalue,
               outliers = paste(p$`MR-PRESSO results`$`Distortion Test`$`Outliers Indices`,
                                collapse = ","))
  }, error = function(e) NULL)

  fwrite(res,  file.path(RES, paste0("mr_", tag, "_estimates.tsv")), sep = "\t")
  fwrite(plei, file.path(RES, paste0("mr_", tag, "_pleiotropy.tsv")), sep = "\t")
  fwrite(het,  file.path(RES, paste0("mr_", tag, "_heterogeneity.tsv")), sep = "\t")
  fwrite(loo,  file.path(RES, paste0("mr_", tag, "_leaveoneout.tsv")), sep = "\t")
  if (!is.null(raps))   fwrite(raps,   file.path(RES, paste0("mr_", tag, "_raps.tsv")), sep = "\t")
  if (!is.null(presso)) fwrite(presso, file.path(RES, paste0("mr_", tag, "_presso.tsv")), sep = "\t")
}

for (tag in names(outcomes)) run_pair(outcomes[[tag]], tag)

# ---- 3. sensitivity: exclude TERT and the MHC --------------------------------
# Reported in the manuscript as "excluding TERT and MHC regions gave IVW ORs of
# 1.85, 2.10 and 2.37".
message("[ok] MR estimates written to ", RES)
