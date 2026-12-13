# 11 — colocalisation: GTEx v8 (thyroid, whole blood) and eQTLGen.
#
# eqtl_GTEx_V8_coloc() runs coloc.abf for one gene at a time with the priors
# used throughout the paper (p1 = p2 = 1e-4, p12 = 1e-5). run_hyprcoloc() is
# the multi-trait variant used when more than two traits share a locus.
source("scripts/_common.R")

coloc_dir <- file.path(RES, "coloc")
dir.create(coloc_dir, showWarnings = FALSE, recursive = TRUE)

genes <- c("SDCCAG8", "PPP1R3B", "HAUS6", "MBIP", "TCN2", "NF2", "SLC35E4", "CTA-984G1.5")

coloc_one <- function(gene, tissue) {
  f <- file.path(coloc_dir, sprintf("coloc_%s_%s.rds", gene, tissue))
  if (!guard(f)) return(invisible(NULL))
  res <- eqtl_GTEx_V8_coloc(
    outcome_file = file.path(RES, "ldsc", "TC_only.sumstats.gz"),
    outcome_type = "cc",
    gene_name    = gene,
    kb           = 1000,
    tissue       = tissue,
    p1           = 1e-4,
    p2           = 1e-4,
    p12          = 1e-5
  )
  saveRDS(res, f)
  invisible(res)
}

for (gene in genes) {
  for (tissue in c("Thyroid", "Whole_Blood")) coloc_one(gene, tissue)
}

## --- eQTLGen (blood, large sample) ---------------------------------------
# eqtl_GTEx_V8_coloc() also accepts the eQTLGen resource through eqtl_source;
# the call is identical apart from the resource name.
if (guard(file.path(coloc_dir, "coloc_eqtlgen_summary.tsv"))) {
  eq <- do.call(rbind, lapply(genes, function(gene) {
    res <- eqtl_GTEx_V8_coloc(
      outcome_file  = file.path(RES, "ldsc", "TC_only.sumstats.gz"),
      outcome_type  = "cc",
      gene_name     = gene,
      kb            = 1000,
      tissue        = "Whole_Blood",
      eqtl_source   = "eQTLGen",
      p1 = 1e-4, p2 = 1e-4, p12 = 1e-5
    )
    data.table(gene = gene, PP4 = res$summary["PP.H4.abf"])
  }))
  data.table::fwrite(eq, file.path(coloc_dir, "coloc_eqtlgen_summary.tsv"), sep = "\t")
}

log_step("stage 11 done: colocalisation results in ", coloc_dir)
