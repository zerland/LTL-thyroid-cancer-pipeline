# 01 — import, harmonise and munge the summary statistics.
#
# Two OmicsGWAS functions do the work:
#   format_omics_data()  reads any GWAS table, maps the columns, converts OR to
#                        beta, matches rsIDs to the package dbSNP (build 37),
#                        and saves a "full" object (*.rds) that every later
#                        stage consumes.
#   run_EasyQC_munge()   converts that object to LDSC munged summary statistics
#                        (*.txt), which is what run_GSUB() and LDSC read.
source("scripts/_common.R")

# ---------------------------------------------------------------- LTL (IEU) --
if (guard(file.path(WORK, "telomere_length_full_exposure.rds"))) {
  ltl <- data.table::fread(file.path(WORK, "ieu-b-4879.vcf.gz"))
  format_omics_data(
    data           = ltl,
    trait_name     = "LTL",
    type           = "exposure",
    type_binary    = FALSE,
    rsid           = "ID",
    chr            = "CHR",
    pos            = "POS",
    effect_allele  = "ALT",
    other_allele   = "REF",
    eaf            = "AF",
    beta           = "ES",
    se             = "SE",
    pval           = "LP",          # -log10(P); format_omics_data() converts
    samplesize     = N_LTL,
    filter_maf     = 0.01,
    build          = 38,
    match_dbSNP    = TRUE,
    match_build    = 37,
    save_path      = WORK
  )
}

# ------------------------------------------------------ thyroid cancer (FinnGen)
if (guard(TC_RDS)) {
  finn <- data.table::fread(file.path(WORK, "finngen_R13_C3_THYROID_GLAND_WIDE.gz"))
  format_omics_data(
    data           = finn,
    trait_name     = "TC",
    type           = "outcome",
    type_binary    = TRUE,
    rsid           = "#variant",
    chr            = "#chrom",
    pos            = "pos",
    effect_allele  = "alt",
    other_allele   = "ref",
    eaf            = "af_alt",
    beta           = "beta",
    se             = "sebeta",
    pval           = "pval",
    ncase          = 3003,
    ncontrol       = 372159,
    samplesize     = N_TC,
    filter_maf     = 0.01,
    build          = 38,
    match_dbSNP    = TRUE,
    match_build    = 37,
    info           = "af_alt_cases",   # FinnGen's INFO proxy
    save_path      = WORK
  )
}

# --------------------------------------------- thyroid cancer (GCST90627763 meta)
if (guard(TC_META_RDS)) {
  meta <- data.table::fread(file.path(WORK, "GCST90627763.h.tsv.gz"))
  format_omics_data(
    data           = meta,
    trait_name     = "TC_meta",
    type           = "outcome",
    type_binary    = TRUE,
    rsid           = "rsid",
    chr            = "chromosome",
    pos            = "base_pair_location",
    effect_allele  = "effect_allele",
    other_allele   = "other_allele",
    eaf            = "effect_allele_frequency",
    or             = "odds_ratio",     # OR is converted to log-OR internally
    se             = "standard_error",
    pval           = "p_value",
    ncase          = 14764,
    ncontrol       = 2091602,
    samplesize     = N_TC_META,
    build          = 38,
    match_dbSNP    = TRUE,
    match_build    = 37,
    save_path      = WORK
  )
}

# -------------------------------------------------- thyroid cancer (MVP PheCode 193)
if (guard(TC_MVP_RDS)) {
  mvp <- data.table::fread(file.path(WORK, "GCST90475600.h.tsv.gz"))
  format_omics_data(
    data           = mvp,
    trait_name     = "TC_mvp",
    type           = "outcome",
    type_binary    = TRUE,
    rsid           = "rsid",
    chr            = "chromosome",
    pos            = "base_pair_location",
    effect_allele  = "effect_allele",
    other_allele   = "other_allele",
    beta           = NULL,
    eaf            = "effect_allele_frequency",
    or             = "odds_ratio",
    se             = NULL,
    pval           = "p_value",
    ncase          = 2370,
    ncontrol       = 448487,
    samplesize     = N_TC_MVP,
    build          = 38,
    rm_no_rsid     = TRUE,
    match_dbSNP    = TRUE,
    match_build    = 37,
    save_path      = WORK
  )
}

# ------------------------------------------------------------------ munge ----
# run_EasyQC_munge() is the package's EasyQC wrapper: MAF > 0.01, INFO > 0.9,
# and a consistent effect-allele orientation across files.
munge_one <- function(rds, trait_name, ncase_col = NULL) {
  if (!guard(file.path(WORK, paste0(trait_name, ".txt")))) return(invisible(NULL))
  dat <- readRDS(rds)
  run_EasyQC_munge(
    trait_name  = trait_name,
    gwas_data   = dat,
    CHR_col     = "chr.outcome",
    POS_col     = "pos.outcome",
    SNP_col     = "SNP",
    A1_col      = "effect_allele.outcome",
    A2_col      = "other_allele.outcome",
    EAF_col     = "eaf.outcome",
    Effect_col  = "beta.outcome",
    SE_col      = "se.outcome",
    Pval_col    = "pval.outcome",
    NCASE       = ncase_col,
    N_col       = "samplesize.outcome",
    INFO_col    = if ("info.outcome" %in% names(dat)) "info.outcome" else NULL,
    maf.filter  = 0.01,
    info.filter = 0.9,
    save_path   = WORK
  )
}

munge_one(file.path(WORK, "LTL_full_exposure.rds"),      "LTL")
munge_one(TC_RDS,                                         "TC",     "ncase.outcome")
munge_one(file.path(WORK, "TC_meta_full_outcome.rds"),    "TC_meta", "ncase.outcome")
munge_one(TC_MVP_RDS,                                     "TC_mvp",  "ncase.outcome")

log_step("stage 01 done: formatted objects and munged *.txt in ", WORK)
