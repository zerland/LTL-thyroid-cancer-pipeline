# 10 — cross-tissue TWAS (FUSION), fine-mapping (FOCUS) and triangulation.
#
# The whole chain is OmicsGWAS:
#   batch_xwas_fusion()  runs FUSION for every sCCA weight set
#   xwas_fusion_plot()   Manhattan-style TWAS plot (Figure 5)
#   focus_format()       reshapes the FUSION input for FOCUS
#   focus_finemaping()   FOCUS with the sCCA.db weights → posterior inclusion
#   TWAS_triangulate()   joins FUSION / FOCUS / S-PrediXcan / coloc into the
#                        per-gene evidence table used for the prioritisation
source("scripts/_common.R")

twas_dir <- file.path(RES, "twas")
dir.create(twas_dir, showWarnings = FALSE, recursive = TRUE)

## --- FUSION across the three cross-tissue components ----------------------
if (guard(file.path(twas_dir, "fusion_TC_only.rds"))) {
  fusion <- batch_xwas_fusion(
    gwas_file     = file.path(RES, "ldsc", "TC_only.sumstats.gz"),
    trait_name    = "TC_only",
    weight_tissue = FUSION_TISSUES,
    xwas          = "TWAS",
    save_path     = twas_dir
  )
  saveRDS(fusion, file.path(twas_dir, "fusion_TC_only.rds"))

  xwas_fusion_plot(
    trait_name    = "TC_only",
    xwas          = "TWAS",
    chr_num1      = 1,
    chr_num2      = 22,
    weight_tissue = FUSION_TISSUES,
    sig_pval      = 0.05,
    window        = 5e5,
    build         = 38,
    width         = 2000,
    height        = 1250,
    save_path     = file.path(RES, "figures")
  )
}

## --- FOCUS fine-mapping ---------------------------------------------------
if (guard(file.path(twas_dir, "focus_TC_only.rds"))) {
  # FOCUS needs the GWAS in its own column convention, then the weights db
  focus_format(
    filename   = file.path(RES, "ldsc", "TC_only.sumstats.gz"),
    trait_name = "TC_only",
    CHR        = "chr.outcome",
    SNP        = "SNP",
    BP         = "pos.outcome",
    A1         = "effect_allele.outcome",
    A2         = "other_allele.outcome",
    BETA       = "beta.outcome",
    P          = "pval.outcome",
    N          = "samplesize.outcome"
  )

  focus <- focus_finemaping(
    trait_name   = "TC_only",
    tissue       = FUSION_TISSUES,
    chr_num1     = 1,
    chr_num2     = 22,
    ref_database = FOCUS_DB,
    save_path    = twas_dir
  )
  saveRDS(focus, file.path(twas_dir, "focus_TC_only.rds"))
}

## --- single-tissue corroboration (GTEx thyroid / whole blood) -------------
# S-PrediXcan and S-MultiXcan are the two corroborative routes described in
# the Methods; both are thin wrappers around the PredictDB models.
if (guard(file.path(twas_dir, "spredixcan_TC_only.rds"))) {
  spx <- SPrediXcan_model(
    filename      = file.path(RES, "ldsc", "TC_only.sumstats.gz"),
    trait_name    = "TC_only",
    model         = "en",
    tissue        = c("Whole_Blood", "Thyroid"),
    snp           = "SNP",
    chr           = "chr.outcome",
    pos           = "pos.outcome",
    effect_allele = "effect_allele.outcome",
    other_allele  = "other_allele.outcome",
    eaf           = "eaf.outcome",
    beta          = "beta.outcome",
    se            = "se.outcome",
    pval          = "pval.outcome",
    n             = "samplesize.outcome",
    qtl           = "eqtl",
    save_path     = twas_dir
  )
  saveRDS(spx, file.path(twas_dir, "spredixcan_TC_only.rds"))
}

## --- triangulation table (Table 6) ---------------------------------------
if (file.exists(file.path(twas_dir, "fusion_TC_only.rds")) &&
    file.exists(file.path(twas_dir, "focus_TC_only.rds"))) {
  triangulated <- TWAS_triangulate(
    fusion         = readRDS(file.path(twas_dir, "fusion_TC_only.rds")),
    fusion_gene_col = "ID",
    spredixcan     = if (file.exists(file.path(twas_dir, "spredixcan_TC_only.rds")))
                       readRDS(file.path(twas_dir, "spredixcan_TC_only.rds")) else NULL,
    focus          = readRDS(file.path(twas_dir, "focus_TC_only.rds")),
    focus_gene_col = "ens_gene_id",
    gene_anno      = OmicsGWAS::gene_info_37,
    n_tissues      = length(FUSION_TISSUES),
    alpha          = 0.05,
    focus_pip_cutoff = FOCUS_PIP,
    pph4_cutoff      = COLOC_PPH4,
    save_path      = file.path(RES, "tables")
  )
  saveRDS(triangulated, file.path(twas_dir, "triangulated.rds"))
}

log_step("stage 10 done: TWAS/FOCUS results in ", twas_dir)
