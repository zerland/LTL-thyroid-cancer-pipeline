# 08 — shared-signal modelling: MTAG and CPASSOC.
#
# Both are OmicsGWAS wrappers around the original implementations:
#   run_mtag()    MTAG with the LDSC genetic covariance matrix, returns the
#                 per-trait MTAG statistics and the shared loci.
#   run_CPASSOC() CPASSOC SHom / SHet across loci, clumping and classifying each
#                 signal as single-trait-driven or shared.
#   CPASSOC_mtag_sig() / plot_multi_traits_circos() build the circos figure
#   that is Supplementary Figure S1.
source("scripts/_common.R")

shared_dir <- file.path(RES, "shared")
dir.create(shared_dir, showWarnings = FALSE, recursive = TRUE)

## --- MTAG ----------------------------------------------------------------
if (guard(file.path(shared_dir, "mtag.rds"))) {
  mtag <- run_mtag(
    gwas_list      = c(LTL_RDS, TC_RDS),
    gwas_name_list = c("LTL", "TC"),
    maf            = LDSC_MAF,
    build          = 37,
    save_path      = shared_dir
  )
  saveRDS(mtag, file.path(shared_dir, "mtag.rds"))
}

## --- CPASSOC -------------------------------------------------------------
if (guard(file.path(shared_dir, "cpassoc.rds"))) {
  cpassoc <- run_CPASSOC(
    df1        = LTL_RDS,
    df1_name   = "LTL",
    df2        = TC_RDS,
    df2_name   = "TC",
    cores      = CORES,
    single_pval = 1e-3,     # loci driven by one trait only
    sig_pval    = 5e-8,
    clump       = TRUE,
    clump_p1    = 5e-8,
    clump_p2    = 1e-5,
    clump_kb    = 500,
    clump_r2    = 0.2,
    save_path   = shared_dir
  )
  saveRDS(cpassoc, file.path(shared_dir, "cpassoc.rds"))
}

## --- classify the 38 independent signals ---------------------------------
sig_xlsx <- file.path(shared_dir, "CPASSOC_shared_signals_classified.xlsx")
if (file.exists(file.path(shared_dir, "LTL_TC_CPASSOC_SHom_and_Shet.txt"))) {
  CPASSOC_mtag_sig(
    gwas_name_list      = c("LTL", "TC"),
    CPASSOC_mtag_method = 1
  )
}

## --- circos (Figure S1) ---------------------------------------------------
if (file.exists(file.path(shared_dir, "LTL_TC_CPASSOC_SHom_and_Shet.txt"))) {
  plot_multi_traits_circos(
    filename           = file.path(shared_dir, "LTL_TC_CPASSOC_SHom_and_Shet.txt"),
    sig                = sig_xlsx,
    method             = "CPASSOC",
    traits             = c("LTL", "TC"),
    single_pval        = 0.05,
    plot_type          = "pdf",
    chr_col            = "chr",
    pos_col            = "pos",
    flip               = FALSE,
    snp_classification = TRUE,
    save_path          = file.path(RES, "figures")
  )
}

log_step("stage 08 done: shared-signal results in ", shared_dir)
