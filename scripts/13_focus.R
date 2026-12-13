#!/usr/bin/env Rscript
# 13 — FOCUS fine-mapping of the TWAS results.
#
# FOCUS takes the FUSION/TWAS z-scores plus expression weights and returns a
# posterior inclusion probability (PIP) per gene and a set of credible genes.
# Manuscript threshold: PIP >= 0.9 for "highest-confidence" evidence.
suppressPackageStartupMessages({
  library(data.table)
})

WORK <- Sys.getenv("WORK", "work"); RES <- Sys.getenv("RES", "results")
FOCUS_DIR <- Sys.getenv("FOCUS_DIR", "tools/FOCUS")

twas <- fread(file.path(RES, "fusion_twas_all.tsv"))
# FOCUS expects one column per dataset of z-scores plus the weights directory.
wide <- dcast(twas[!is.na(TWAS.Z) & !is.na(TWAS.P)],
              GENE ~ dataset, value.var = "TWAS.Z")
fwrite(wide, file.path(WORK, "focus_twas_matrix.tsv"), sep = "\t")

for (cohort in setdiff(names(wide), "GENE")) {
  system2(file.path(FOCUS_DIR, "focus"),
          c("--twas_weights", file.path(Sys.getenv("FUSION_WEIGHTS"), paste0("GTEx_v8.", cohort)),
            "--twas_z", file.path(WORK, "focus_twas_matrix.tsv"),
            "--out", file.path(RES, paste0("focus_", cohort)),
            "--pval_threshold", "0.05",
            "--plot", "TRUE"))
}

message("[ok] FOCUS results in ", RES)
