# 05 — Mendelian randomisation: LTL (exposure) on thyroid cancer (outcome).
#
# easyMR::mr_modified() is the MR suite that was actually run (it is the
# "modified" MR of the manuscript title): it clumps the exposure, screens
# instruments against the GWAS Catalog of known LTL associations, harmonises
# the effects, and reports IVW / MR-Egger / weighted median / weighted mode
# (plus RAPS and MR-PRESSO when available) with pleiotropy, heterogeneity and
# leave-one-out diagnostics.
#
# GSMR is added as a second, summary-statistics-based estimator because it uses
# the full reference-panel LD structure rather than one variant at a time.
source("scripts/_common.R")

mr_dir <- file.path(RES, "mr")
dir.create(mr_dir, showWarnings = FALSE, recursive = TRUE)

## --- primary UVMR suite (FinnGen discovery) --------------------------------
if (guard(file.path(mr_dir, "mr_modified_LTL_TC.rds"))) {
  mr_res <- easyMR::mr_modified(
    exp_filenames = LTL_RDS,
    out_filenames = TC_RDS,
    exp           = "LTL",
    out           = "TC",
    clump         = TRUE,
    pop           = MR_POP,
    clump_local   = TRUE,      # use the local 1000G EUR reference
    full_MR       = TRUE,      # IVW + Egger + weighted median + weighted mode
    save_path     = mr_dir
  )
  saveRDS(mr_res, file.path(mr_dir, "mr_modified_LTL_TC.rds"))
}

## --- the same suite in the other two cohorts -------------------------------
for (cohort in c("TC_meta", "TC_mvp")) {
  f <- file.path(mr_dir, sprintf("mr_modified_LTL_%s.rds", cohort))
  if (guard(f)) {
    saveRDS(
      easyMR::mr_modified(
        exp_filenames = LTL_RDS,
        out_filenames = get(paste0(cohort, "_RDS")),
        exp           = "LTL",
        out           = cohort,
        clump         = TRUE,
        pop           = MR_POP,
        clump_local   = TRUE,
        full_MR       = TRUE,
        save_path     = mr_dir
      ),
      f
    )
  }
}

## --- GSMR with HEIDI outlier detection -------------------------------------
# OmicsGWAS has no GSMR wrapper; the GSMR implementation used for the paper is
# easyMR::gsmr_myy(), which calls the GSMR C++ binary on the reference panel.
if (guard(file.path(mr_dir, "gsmr_LTL_TC.rds"))) {
  gsmr <- easyMR::gsmr_myy(
    data                 = c(LTL_TXT, TC_TXT),
    exp_name             = "LTL",
    out_name             = "TC",
    threads              = CORES,
    heidi_outlier_flag   = TRUE,
    pval                 = MR_P_THRESH,
    pop                  = MR_POP,
    single_snp_heidi_thresh = 0.05,
    multi_snp_heidi_thresh  = 0.05,
    nsnps_thresh         = 10,
    gsmr2_beta           = 10,
    save_path            = mr_dir
  )
  saveRDS(gsmr, file.path(mr_dir, "gsmr_LTL_TC.rds"))
}

## --- instrument bookkeeping (Table 5) --------------------------------------
# The number of instruments that survive clumping and GWAS-Catalog screening is
# read back from the mr_modified() object; the table is assembled in stage 15.
log_step("stage 05 done: MR results in ", mr_dir)
