# 09 — pleiotropy-informed conditional false discovery rate (pleioFDR).
#
# run_pleioFDR() is the OmicsGWAS wrapper for the pleioFDR framework: it
# estimates the conditional FDR of each trait given the other and the
# conjunction FDR (the maximum of the two conditional FDRs).
source("scripts/_common.R")

pleio_dir <- file.path(RES, "pleiofdr")
dir.create(pleio_dir, showWarnings = FALSE, recursive = TRUE)

if (guard(file.path(pleio_dir, "pleiofdr.rds"))) {
  pleio <- run_pleioFDR(
    trait_list_gwas = c(LTL_RDS, TC_RDS),
    traits          = c("LTL", "TC"),
    save_path       = pleio_dir
  )
  saveRDS(pleio, file.path(pleio_dir, "pleiofdr.rds"))

  # conditional / conjunction FDR curves and the locus list
  plot_cfdr(
    pleiofdr_res = pleio,
    fdr.cut      = 0.05,
    save_path    = file.path(RES, "figures")
  )
}

log_step("stage 09 done: conjFDR results in ", pleio_dir)
