# Run every stage in order.
#
#   Rscript scripts/00_run_all.R
#
# Each stage skips work whose output already exists (set FORCE <- TRUE in
# config/config.R to rebuild). Stages 02 and 03 are interleaved on purpose:
# the residual trait produced by stage 03 is what stage 02 uses for the
# before/after genetic-correlation comparison, so re-run 02 after 03.
source("scripts/_common.R")

stages <- c(
  "01_format_munge.R",
  "02_ldsc.R",
  "03_gwas_by_subtraction.R",
  "02_ldsc.R",            # second pass: adds the LTL vs TC_only comparison
  "04_mixer.R",
  "05_mr.R",
  "06_mrlap.R",
  "07_lcv.R",
  "08_mtag_cpassoc.R",
  "09_pleiofdr.R",
  "10_twas_focus.R",
  "11_coloc.R",
  "12_smr.R",
  "13_virtual_knockout.R",
  "14_loci_annotation.R",
  "15_tables_figures.R"
)

for (s in stages) {
  log_step("=== ", s, " ===")
  t0 <- Sys.time()
  source(file.path("scripts", s), local = new.env())
  log_step("=== ", s, " done in ",
           round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min ===")
}

log_step("pipeline complete: see ", RES)
