#!/usr/bin/env Rscript
# 08 — MRlap: MR with correction for sample overlap and weak-instrument bias.
#
# Two runs are reported in the manuscript:
#   (a) default settings — 500 kb distance pruning, all instruments
#   (b) the fixed GSMR-retained instrument set (98 FinnGen / 87 GCST90627763 /
#       105 MVP after the seven-variant GWAS Catalog exclusion and the
#       rs12637184 radial-MR outlier removal)
#
# MRlap corrects the MR estimate for the overlap between exposure and outcome
# samples and for the winner's curse; the corrected estimate is the one quoted
# in the discussion (overlap correction strengthened rather than attenuated the
# association).
suppressPackageStartupMessages({
  library(MRlap)
  library(data.table)
})

WORK <- Sys.getenv("WORK", "work"); RES <- Sys.getenv("RES", "results")
dir.create(RES, showWarnings = FALSE, recursive = TRUE)

pairs <- list(
  FinnGen      = list(exposure = file.path(WORK, "LTL.sumstats.gz"),
                      outcome  = file.path(WORK, "TC.sumstats.gz"),
                      n_exp = 472174, n_out = 375162),
  GCST90627763 = list(exposure = file.path(WORK, "LTL.sumstats.gz"),
                      outcome  = file.path(WORK, "TC_meta.sumstats.gz"),
                      n_exp = 472174, n_out = 2106366),
  MVP          = list(exposure = file.path(WORK, "LTL.sumstats.gz"),
                      outcome  = file.path(WORK, "TC_mvp.sumstats.gz"),
                      n_exp = 472174, n_out = 450857)
)

run_mrlap <- function(p, tag, fixed_set = FALSE) {
  out <- file.path(RES, paste0("mrlap_", tag, if (fixed_set) "_fixed" else ""))
  res <- MRlap(exposure        = p$exposure,
               outcome         = p$outcome,
               exposure_name   = "LTL",
               outcome_name    = tag,
               ld              = file.path(Sys.getenv("REF"), "eur_w_ld_chr"),
               hm3             = file.path(Sys.getenv("REF"), "w_hm3.snplist"),
               do_pruning      = !fixed_set,
               user_SNPs       = if (fixed_set) {
                 fread(file.path(WORK, "gsmr_retained_snps.txt"))$SNP } else { NULL },
               path_out        = out)
  fwrite(as.data.table(res$MRlap_results),
         paste0(out, "_summary.tsv"), sep = "\t")
  invisible(res)
}

for (tag in names(pairs)) {
  run_mrlap(pairs[[tag]], tag, fixed_set = FALSE)
  if (file.exists(file.path(WORK, "gsmr_retained_snps.txt"))) {
    run_mrlap(pairs[[tag]], tag, fixed_set = TRUE)
  }
}

message("[ok] MRlap results in ", RES)
