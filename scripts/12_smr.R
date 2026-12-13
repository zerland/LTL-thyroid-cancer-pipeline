# 12 — summary-data-based MR (SMR + HEIDI) against GTEx v8 and eQTLGen.
#
# batch_xqtl_smr() iterates over every gene in the xQTL resource, runs SMR and
# applies the HEIDI heterogeneity test (p = 0.05 to retain). multi_omic_SMR()
# joins the SMR result with the TWAS/coloc evidence, and
# extract_gene_data_from_smr() pulls the per-gene effect sizes quoted in
# Supplementary Table S5.
source("scripts/_common.R")

smr_dir <- file.path(RES, "smr")
dir.create(smr_dir, showWarnings = FALSE, recursive = TRUE)

## --- GTEx v8, thyroid and whole blood ------------------------------------
for (tissue in c("Thyroid", "Whole_Blood")) {
  f <- file.path(smr_dir, sprintf("smr_TC_only_%s.tsv", tissue))
  if (guard(f)) {
    batch_xqtl_smr(
      out_filename  = file.path(RES, "ldsc", "TC_only.sumstats.gz"),
      outcome_name  = "TC_only",
      xqtl_resource = "GTEx_V8",
      xqtl_type     = "eqtl",
      tissue        = tissue,
      smr_HEIDI_p   = 0.05,
      MAF           = LDSC_MAF,
      save_path     = smr_dir
    )
  }
}

## --- eQTLGen blood -------------------------------------------------------
if (guard(file.path(smr_dir, "smr_TC_only_eQTLGen.tsv"))) {
  batch_xqtl_smr(
    out_filename  = file.path(RES, "ldsc", "TC_only.sumstats.gz"),
    outcome_name  = "TC_only",
    xqtl_resource = "eQTLGen",
    xqtl_type     = "eqtl",
    smr_HEIDI_p   = 0.05,
    MAF           = LDSC_MAF,
    save_path     = smr_dir
  )
}

## --- multi-omic join (SMR × TWAS × coloc) --------------------------------
if (guard(file.path(smr_dir, "multi_omic_smr.rds"))) {
  multi <- multi_omic_SMR(
    smr_dir   = smr_dir,
    twas_file = file.path(RES, "tables", "table6_twas_triangulation.tsv"),
    save_path = smr_dir
  )
  saveRDS(multi, file.path(smr_dir, "multi_omic_smr.rds"))
}

log_step("stage 12 done: SMR results in ", smr_dir)
