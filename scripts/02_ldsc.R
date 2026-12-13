# 02 — LD score regression: SNP heritability and genetic correlation.
#
# OmicsGWAS::multi_ldsc() wraps LDSC for a list of traits: it munges/aligns the
# summary statistics against the EUR LD scores, runs --rg for every pair,
# converts h2 to the liability scale when prevalences are given, and can drop
# the MHC. The returned list holds $h2 (per trait) and $rg (all pairs).
source("scripts/_common.R")

ldsc_dir <- file.path(RES, "ldsc")
dir.create(ldsc_dir, showWarnings = FALSE, recursive = TRUE)

# ------------------------------------------------ discovery: LTL vs FinnGen TC --
if (guard(file.path(ldsc_dir, "ldsc_LTL_TC.rds"))) {
  res_tc <- multi_ldsc(
    trait_list_gwas = c(LTL_TXT, TC_TXT),
    traits          = c("LTL", "TC"),
    maf             = LDSC_MAF,
    sample.prev     = c(NA, PREV_CASE_TC),
    pop.prev        = c(NA, PREV_POP_TC),
    remove_MHC      = REMOVE_MHC,
    merge_alleles   = TRUE,
    pop             = "EUR",
    save_path       = ldsc_dir
  )
  saveRDS(res_tc, file.path(ldsc_dir, "ldsc_LTL_TC.rds"))
}

# ----------------------------------- partially overlapping meta-analysis -------
if (guard(file.path(ldsc_dir, "ldsc_LTL_TC_meta.rds"))) {
  res_meta <- multi_ldsc(
    trait_list_gwas = c(LTL_TXT, file.path(WORK, "TC_meta.txt")),
    traits          = c("LTL", "TC_meta"),
    maf             = LDSC_MAF,
    sample.prev     = c(NA, PREV_CASE_TC),
    pop.prev        = c(NA, PREV_POP_TC),
    remove_MHC      = REMOVE_MHC,
    merge_alleles   = TRUE,
    pop             = "EUR",
    save_path       = ldsc_dir
  )
  saveRDS(res_meta, file.path(ldsc_dir, "ldsc_LTL_TC_meta.rds"))
}

# ---------------------------------------------- MVP (exposure independent) ----
if (guard(file.path(ldsc_dir, "ldsc_LTL_TC_mvp.rds"))) {
  res_mvp <- multi_ldsc(
    trait_list_gwas = c(LTL_TXT, TC_MVP_TXT),
    traits          = c("LTL", "TC_mvp"),
    maf             = LDSC_MAF,
    sample.prev     = c(NA, PREV_CASE_TC),
    pop.prev        = c(NA, PREV_POP_TC),
    remove_MHC      = REMOVE_MHC,
    merge_alleles   = TRUE,
    pop             = "EUR",
    save_path       = ldsc_dir
  )
  saveRDS(res_mvp, file.path(ldsc_dir, "ldsc_LTL_TC_mvp.rds"))
}

# ------------------------------- before/after: LTL vs the LTL-independent TC --
# The residual file comes back from run_GSUB() (stage 03) on the first pass;
# re-running stage 02 after stage 03 adds the after-subtraction comparison.
after_txt <- file.path(WORK, "TC_only.txt")
if (file.exists(after_txt) && guard(file.path(ldsc_dir, "ldsc_LTL_TC_only.rds"))) {
  res_after <- multi_ldsc(
    trait_list_gwas = c(LTL_TXT, after_txt),
    traits          = c("LTL", "TC_only"),
    maf             = LDSC_MAF,
    sample.prev     = c(NA, PREV_CASE_TC),
    pop.prev        = c(NA, PREV_POP_TC),
    remove_MHC      = REMOVE_MHC,
    merge_alleles   = TRUE,
    pop             = "EUR",
    save_path       = ldsc_dir
  )
  saveRDS(res_after, file.path(ldsc_dir, "ldsc_LTL_TC_only.rds"))
}

# ------------------------------------------------------------------ figure ----
if (!is.null(get0("res_tc"))) {
  barplot_ldsc(
    ldsc_result = res_tc,
    y_lab       = expression(h[SNP]^2),
    save_path   = file.path(RES, "figures")
  )
}

log_step("stage 02 done: LDSC results in ", ldsc_dir)
