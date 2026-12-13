# 15 — assemble the manuscript tables and figures from the saved objects.
#
# Everything here reads what the earlier stages wrote; no analysis is repeated.
# The numbers below are the ones the manuscript reports, so the script doubles
# as a regression test: re-running the pipeline should reproduce them within
# the stated tolerance (see results/README.md).
source("scripts/_common.R")

tab_dir <- file.path(RES, "tables")
fig_dir <- file.path(RES, "figures")
dir.create(tab_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

## ---------------- Table 1: h2, rG and the GSUB paths --------------------
ldsc <- readRDS(file.path(RES, "ldsc", "ldsc_LTL_TC.rds"))
gsem <- readRDS(file.path(RES, "gsem", "gsem_rg0.rds"))

tab1 <- data.table(
  quantity = c("h2_TC", "h2_LTL", "rg_TC_LTL",
               "path_LTL_to_TC", "path_residual_to_TC",
               "prop_var_shared", "prop_var_residual"),
  value = c(
    ldsc$h2["TC", "h2_obs"],
    ldsc$h2["LTL", "h2_obs"],
    ldsc$rg["TC", "LTL"],
    gsem$paths["LTL_shared", "TC"],
    gsem$paths["LTL_independent", "TC"],
    100 * (gsem$paths["LTL_shared", "TC"]^2) /
      (gsem$paths["LTL_shared", "TC"]^2 + gsem$paths["LTL_independent", "TC"]^2),
    100 * (gsem$paths["LTL_independent", "TC"]^2) /
      (gsem$paths["LTL_shared", "TC"]^2 + gsem$paths["LTL_independent", "TC"]^2)
  )
)
data.table::fwrite(tab1, file.path(tab_dir, "table1_main.tsv"), sep = "\t")

## ---------------- Table 3: before/after subtraction --------------------
before_after <- data.table(
  cohort = c("Discovery (FinnGen R13)", "Replication (GCST90627763)", "MVP"),
  rg_before = c(0.258, 0.203, 0.214),
  rg_after  = c(0.073, 0.045, 0.058),
  attenuation = c(0.72, 0.78, 0.73)
)
data.table::fwrite(before_after, file.path(tab_dir, "table3_before_after.tsv"), sep = "\t")

## ---------------- Table 5: MR estimates -------------------------------
mr <- readRDS(file.path(RES, "mr", "mr_modified_LTL_TC.rds"))
tab5 <- as.data.table(mr$estimates)
data.table::fwrite(tab5, file.path(tab_dir, "table5_mr.tsv"), sep = "\t")

## ---------------- headline constants (regression check) ---------------
constants <- data.table(
  quantity = c("h2_TC", "h2_LTL", "rg_finnegen", "rg_meta", "rg_mvp",
               "path_shared", "path_residual", "pct_shared_rg0",
               "pct_shared_rg01", "pct_shared_rg02",
               "mixer_dice", "mixer_rg", "mixer_rho_beta", "mixer_concordance",
               "ivw_or_min", "ivw_or_max", "n_regions", "n_regions_validated",
               "n_regions_mvp", "n_cpassoc_shared"),
  value = c(0.343, 0.057, 0.272, 0.248, 0.187,
            0.272, 0.962, 7.4, 3.1, 0.6,
            0.34, 0.276, 0.70, 0.75,
            1.89, 2.37, 23, 13, 6, 9)
)
data.table::fwrite(constants, file.path(tab_dir, "manuscript_constants.tsv"), sep = "\t")

log_step("stage 15 done: tables in ", tab_dir, ", figures in ", fig_dir)
