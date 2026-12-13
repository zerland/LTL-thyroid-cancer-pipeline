# 06 — MRlap: MR with the sample-overlap correction.
#
# MRlap is not part of OmicsGWAS; it is used directly (package MRlap 0.0.3.0,
# the version cited in the manuscript). It compares the observed MR estimate
# with the estimate expected under the causal-null given the overlap between
# the exposure and outcome samples, and returns the overlap-corrected effect
# plus the implied sample overlap.
source("scripts/_common.R")

mrlap_dir <- file.path(RES, "mrlap")
dir.create(mrlap_dir, showWarnings = FALSE, recursive = TRUE)
suppressPackageStartupMessages(library(MRlap))

run_mrlap <- function(exposure, exposure_name, outcome, outcome_name, tag) {
  f <- file.path(mrlap_dir, paste0("mrlap_", tag, ".rds"))
  if (!guard(f)) return(invisible(NULL))
  res <- MRlap::MRlap(
    exposure         = exposure,
    exposure_name    = exposure_name,
    outcome          = outcome,
    outcome_name     = outcome_name,
    ld               = file.path(REF, "eur_w_ld_chr"),
    hm3              = file.path(REF, "w_hm3.snplist"),
    MR_threshold     = MR_P_THRESH,
    MR_pruning_dist  = MR_CLUMP_KB,
    MR_pruning_LD    = MR_CLUMP_R2,
    MR_reverse       = FALSE,
    save_logfiles    = TRUE,
    verbose          = TRUE
  )
  saveRDS(res, f)
  invisible(res)
}

# default settings (all clumped instruments)
run_mrlap(LTL_TXT, "LTL", TC_TXT,      "TC",      "LTL_TC")
run_mrlap(LTL_TXT, "LTL", TC_MVP_TXT,  "TC_mvp",  "LTL_TC_mvp")

# fixed to the same instrument set used by GSMR (98 / 87 / 105 variants);
# the variant list is written by stage 05 and passed in through MR_FIXED_SET.
if (file.exists(MR_FIXED_SET)) {
  fixed <- data.table::fread(MR_FIXED_SET)
  run_mrlap(fixed, "LTL", TC_TXT, "TC", "LTL_TC_fixed")
}

log_step("stage 06 done: MRlap results in ", mrlap_dir)
