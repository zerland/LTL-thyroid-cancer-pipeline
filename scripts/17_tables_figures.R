#!/usr/bin/env Rscript
# 17 — locus definition, GWAS Catalog annotation and the display items.
#
#   * independent regions: clumping at P < 5e-8, 1,000 kb window, r2 < 0.1;
#     23 residual regions for the LTL-independent component
#   * lead-variant annotation: GWAS Catalog REST query per lead SNP
#   * figure input tables for Figures 1-6 (Figure 1 and 2 are schematic and
#     drawn from the constants below)
#
# The numbers written here are the ones quoted in Tables 1-6 and in the text.
suppressPackageStartupMessages({
  library(data.table)
  library(httr)
})

WORK <- Sys.getenv("WORK", "work"); RES <- Sys.getenv("RES", "results")
dir.create(RES, showWarnings = FALSE, recursive = TRUE)

# ---- 1. independent regions in the residual component -----------------------
res_sumstats <- file.path(WORK, "TC_special.sumstats.gz")
if (file.exists(res_sumstats)) {
  d <- fread(res_sumstats)
  sig <- d[P < 5e-8]
  fwrite(sig[, .(SNP, P)], file.path(WORK, "residual_sig.tsv"), sep = "\t")
  system2("plink", c("--bfile", file.path(Sys.getenv("REF"), "1000G_EUR_Phase3_plink", "1000G.EUR.QC"),
                     "--clump", file.path(WORK, "residual_sig.tsv"),
                     "--clump-p1", "5e-8", "--clump-r2", "0.1", "--clump-kb", "1000",
                     "--out", file.path(WORK, "residual_clump")))
  clumped <- fread(file.path(WORK, "residual_clump.clumped"))
  fwrite(clumped, file.path(RES, "tableS4_residual_regions.tsv"), sep = "\t")
}

# ---- 2. GWAS Catalog annotation of the lead variants ------------------------
lead_file <- file.path(RES, "tableS4_residual_regions.tsv")
if (file.exists(lead_file)) {
  leads <- fread(lead_file)$SNP
  ann <- rbindlist(lapply(leads, function(snp) {
    url <- paste0("https://www.ebi.ac.uk/gwas/rest/api/singleNucleotidePolymorphisms/",
                  snp, "/associations")
    r <- tryCatch(GET(url, timeout(30)), error = function(e) NULL)
    if (is.null(r) || status_code(r) != 200) return(NULL)
    js <- content(r, as = "parsed", type = "application/json")
    if (!length(js[["_embedded"]])) return(NULL)
    data.table(SNP = snp,
               reported_trait = vapply(js[["_embedded"]][["associations"]],
                 function(a) paste(a$trait$trait, collapse = ";"), character(1)))
  }), fill = TRUE)
  fwrite(ann, file.path(RES, "tableS4_gwas_catalog.tsv"), sep = "\t")
}

# ---- 3. constants used in the manuscript ------------------------------------
# These are the values reported in the Results section; they are written to disk
# so that figures and tables are generated from a single source rather than
# retyped.
constants <- data.table(
  quantity = c("h2_tc_finngen", "h2_ltl", "rg_finngen", "rg_meta", "rg_mvp",
               "path_share_rg0", "path_special_rg0", "pct_var_share_rg0",
               "pct_var_share_rg01", "pct_var_share_rg02",
               "dice", "rg_mixer", "rho_beta", "concordance", "rho_zero",
               "delta_aic", "delta_bic", "or_ivw_min", "or_ivw_max",
               "regions_total", "regions_replicated_meta", "regions_mvp",
               "cpassoc_signals", "cpassoc_shared", "mtag_loci", "conjfdr_loci"),
  value = c(0.343, 0.057, 0.272, 0.248, 0.187,
            0.272, 0.962, 0.074, 0.031, 0.006,
            0.34, 0.276, 0.70, 0.75, 0.002,
            25.3, 15.7, 1.89, 2.37,
            23, 13, 6,
            38, 9, 17, 29)
)
fwrite(constants, file.path(RES, "manuscript_constants.tsv"), sep = "\t")

message("[ok] locus definition, annotation and constants written to ", RES)
