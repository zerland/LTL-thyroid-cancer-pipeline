# 03 — GWAS-by-subtraction (the two-component genomic SEM).
#
# OmicsGWAS::run_GSUB() builds the GenomicSEM model that splits thyroid cancer
# into an LTL-shared and an LTL-independent component. The orthogonal model is
# the one reported in the main text (analysis = "orthogonal", rg = 0); the same
# function is called with rg = 0.1 and rg = 0.2 to quantify how much the path
# estimates depend on that constraint.
#
# Outputs
#   TC_LTL_rg0_Total_f2_all_sumstats_raw_include_samplesize.txt
#       the LTL-independent ("TC_only") summary statistics
#   gsem_orthogonal_*            path estimates and fit indices
#   gsem_rg<value>_*             sensitivity refits
source("scripts/_common.R")

gsem_dir <- file.path(RES, "gsem")
dir.create(gsem_dir, showWarnings = FALSE, recursive = TRUE)

gsub_call <- function(rg_value) {
  run_GSUB(
    sumstats_file         = c(TC_TXT, LTL_TXT),   # outcome first, exposure second
    pop                   = "EUR",
    trait_name            = c("TC", "LTL"),
    sample.prev           = c(PREV_CASE_TC, NA),
    population.prev       = c(PREV_POP_TC, NA),
    info.filter           = 0.9,
    maf.filter            = LDSC_MAF,
    rg                    = rg_value,
    se.logit              = c(TRUE, FALSE),
    OLS                   = c(FALSE, TRUE),
    linprob               = c(FALSE, FALSE),
    sumstat_info.filter   = 0.6,
    sumstat_maf.filter    = LDSC_MAF,
    model                 = NULL,
    analytic              = TRUE,
    rust_quick            = FALSE,
    method                = "GenomicSEM",
    save_path             = gsem_dir
  )
}

## --- primary model: components constrained to be uncorrelated --------------
if (guard(file.path(gsem_dir, "gsem_rg0.rds"))) {
  res_rg0 <- gsub_call(0)
  saveRDS(res_rg0, file.path(gsem_dir, "gsem_rg0.rds"))
}

## --- sensitivity refits ----------------------------------------------------
for (rg_value in setdiff(GSEM_RG_VALUES, 0)) {
  f <- file.path(gsem_dir, sprintf("gsem_rg%s.rds", rg_value))
  if (guard(f)) {
    assign(sprintf("res_rg%s", rg_value), gsub_call(rg_value))
    saveRDS(get(sprintf("res_rg%s", rg_value)), f)
  }
}

# --- turn the residual statistics into a first-class trait -------------------
# run_GSUB() writes the residual component in GenomicSEM's column convention;
# format_omics_data() maps it back to the package's standard schema so that
# multi_ldsc(), run_CPASSOC(), FUSION and the rest can consume it directly.
res_file <- residual_f2_file(0)
if (file.exists(res_file) && guard(tc_only_rds())) {
  residual <- data.table::fread(res_file)
  format_omics_data(
    data          = residual,
    trait_name    = "TC_only",
    type          = "outcome",
    type_binary   = FALSE,          # a linear combination, not a case-control trait
    rsid          = "SNP",
    chr           = "CHR",
    pos           = "BP",
    effect_allele = "A1",
    other_allele  = "A2",
    eaf           = "MAF",
    beta          = "est",
    se            = "SE",
    pval          = "Pval_Estimate",
    samplesize    = "N_Unstand_Est",
    build         = 37,
    save_path     = WORK
  )
}

if (file.exists(tc_only_rds()) && guard(file.path(WORK, "TC_only.txt"))) {
  run_EasyQC_munge(
    trait_name  = "TC_only",
    gwas_data   = readRDS(tc_only_rds()),
    CHR_col     = "chr.outcome",
    POS_col     = "pos.outcome",
    SNP_col     = "SNP",
    A1_col      = "effect_allele.outcome",
    A2_col      = "other_allele.outcome",
    EAF_col     = "eaf.outcome",
    Effect_col  = "beta.outcome",
    SE_col      = "se.outcome",
    Pval_col    = "pval.outcome",
    N_col       = "samplesize.outcome",
    INFO_col    = NULL,
    maf.filter  = 0.01,
    info.filter = 0.9,
    save_path   = WORK
  )
}

# --- sensitivity table (rG = 0 / 0.1 / 0.2 vs 0) -----------------------------
gsem_rg_sensitivity(
  ldsc_dir         = file.path(gsem_dir, "summary"),
  trait_name       = "TC_LTL",
  outcome          = "TC",
  rgs              = GSEM_RG_VALUES,
  component_labels = c("LTL-shared", "LTL-independent"),
  out_xlsx         = file.path(RES, "tables", "table2_rg_sensitivity.xlsx")
)

# --- path diagram (Figure 2) -------------------------------------------------
plot_gsem_path(
  gsem_result = get0("res_rg0"),
  trait1      = "LTL",
  trait2      = "TC",
  save_path   = file.path(RES, "figures"),
  width       = 7,
  height      = 5
)

log_step("stage 03 done: decomposition results in ", gsem_dir)
