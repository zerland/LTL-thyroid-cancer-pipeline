#!/usr/bin/env Rscript
# 07 — GSMR (generalised summary-data-based MR) with the HEIDI pleiotropy test.
#
# GSMR uses all genome-wide significant variants jointly and models LD among
# instruments; HEIDI tests whether the exposure-outcome association is driven by
# a single causal variant with pleiotropic effects. Manuscript threshold:
# HEIDI P > 0.05 for the instrument set to be retained.
#
# Requires the gsmr binary (GCTA 1.9x) and a reference LD matrix in PLINK bfile
# format (1000G EUR).
suppressPackageStartupMessages(library(data.table))

WORK <- Sys.getenv("WORK", "work"); RES <- Sys.getenv("RES", "results")
SMR  <- Sys.getenv("GSMR_BIN", "gsmr")
REF  <- Sys.getenv("REF", "reference")
bfile <- file.path(REF, "1000G_EUR_Phase3_plink", "1000G.EUR.QC")

# GSMR input must be in .esi/.gwas format: SNP A1 A2 freq b se p n
write_gwas <- function(sumstats, out) {
  d <- fread(sumstats)
  f <- d[, .(SNP, A1, A2, freq = if ("FRQ" %in% names(d)) FRQ else 0.5,
             b = BETA, se = SE, p = P, n = N)]
  fwrite(f, out, sep = "\t", col.names = FALSE)
}

write_gwas(file.path(WORK, "LTL.sumstats.gz"), file.path(WORK, "LTL.gwas"))

for (pair in list(c("FinnGen", "TC"), c("GCST90627763", "TC_meta"), c("MVP", "TC_mvp"))) {
  tag <- pair[1]; ss <- pair[2]
  write_gwas(file.path(WORK, paste0(ss, ".sumstats.gz")), file.path(WORK, paste0(ss, ".gwas")))

  system2(SMR, c("--gsmr2", "--gwas1", file.path(WORK, "LTL.gwas"),
                 "--gwas2", file.path(WORK, paste0(ss, ".gwas")),
                 "--bfile", bfile,
                 "--heidi", "0.05",
                 "--out", file.path(RES, paste0("gsmr_", tag))))
}

message("[ok] GSMR outputs in ", RES)
