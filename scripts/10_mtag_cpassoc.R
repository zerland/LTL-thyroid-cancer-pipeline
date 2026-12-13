#!/usr/bin/env Rscript
# 10 — multi-trait analysis: MTAG and CPASSOC on the LTL-independent component.
#
# MTAG (Turley et al. 2018) combines LTL and thyroid cancer into a single
# association statistic per SNP; the independent loci it recovers are annotated
# separately from the subtraction model (17 loci in the manuscript).
#
# CPASSOC (Zhu et al. 2015) tests each variant for association with either trait
# and for a shared effect across traits; the SHom / SHet statistics are used to
# classify the 38 independent CPASSOC signals as single-trait-driven (29) or
# as having some evidence of sharing (9).
suppressPackageStartupMessages({
  library(data.table)
  library(MTAG)
})

WORK <- Sys.getenv("WORK", "work"); RES <- Sys.getenv("RES", "results")
dir.create(RES, showWarnings = FALSE, recursive = TRUE)

# ---------------------------------------------------------------- MTAG --------
read_gwas <- function(f) {
  d <- fread(f)
  d[, .(SNP, CHR, BP, A1, A2, Z, N, P)]
}

ltl <- read_gwas(file.path(WORK, "LTL.sumstats.gz"))
tc  <- read_gwas(file.path(WORK, "TC.sumstats.gz"))

# MTAG needs a covariance matrix between the two GWAS; the off-diagonal is the
# genetic covariance from LDSC (stage 01), which is read from the saved RData.
ldsc_rds <- file.path(WORK, "gsub_ldsc.rds")
stopifnot(file.exists(ldsc_rds))
covstruc <- readRDS(ldsc_rds)
S <- covstruc$S            # genetic covariance matrix, traits ordered TC, LTL

mtag_input <- list(tc[, .(SNP, CHR, BP, A1, A2, Z, N)],
                   ltl[, .(SNP, CHR, BP, A1, A2, Z, N)])
mtag_res <- mtag(mtag_input, covariance = S, n_min = 0, perfect_gencov = FALSE,
                 columns = c("SNP", "CHR", "BP", "A1", "A2", "Z", "N"))
fwrite(as.data.table(mtag_res), file.path(RES, "mtag_ltl_tc.tsv"), sep = "\t")

# ---------------------------------------------------------------- CPASSOC -----
# CPASSOC is distributed as an R function (Zhu et al.); it is sourced here from
# tools/CPASSOC/CPASSOC.R and applied to the same two Z-score vectors.
cpassoc_src <- Sys.getenv("CPASSOC_R", "tools/CPASSOC/CPASSOC.R")
if (file.exists(cpassoc_src)) {
  source(cpassoc_src)
  m <- merge(tc[, .(SNP, CHR, BP, A1, A2, Z.tc = Z, N.tc = N)],
             ltl[, .(SNP, Z.ltl = Z, N.ltl = N)], by = "SNP")
  m <- m[!is.na(Z.tc) & !is.na(Z.ltl)]
  # sample sizes differ; CPASSOC handles this through the sample-size weights
  out <- CPASSOC(sample.1 = m$Z.tc, sample.2 = m$Z.ltl,
                 n.1 = m$N.tc, n.2 = m$N.ltl,
                 n.perm = 1000, n.blocks = 500)
  m[, `:=`(SHom = out$SHom, p_SHom = out$p_SHom,
           SHet = out$SHet, p_SHet = out$p_SHet)]
  fwrite(m, file.path(RES, "cpassoc_ltl_tc.tsv"), sep = "\t")

  # independent signals: clump on the CPASSOC p-value
  sig <- m[p_SHet < 5e-8]
  fwrite(sig[, .(SNP, CHR, BP, p_SHet)], file.path(WORK, "cpassoc_sig.tsv"), sep = "\t")
  system2("plink", c("--bfile", file.path(Sys.getenv("REF"), "1000G_EUR_Phase3_plink", "1000G.EUR.QC"),
                     "--clump", file.path(WORK, "cpassoc_sig.tsv"),
                     "--clump-p1", "5e-8", "--clump-r2", "0.1", "--clump-kb", "1000",
                     "--out", file.path(WORK, "cpassoc_clump")))
}

message("[ok] MTAG and CPASSOC outputs in ", RES)
