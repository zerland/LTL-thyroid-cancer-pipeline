# 14 — locus definition, gene annotation and the regional figures.
#
# get_loci() clumps the summary statistics into independent regions and adds
# the nearest gene; run_fuma_snp2gene() maps the lead variants to genes with
# FUMA's positional + eQTL strategies; gg_locusplot() / gg_manhattan() draw
# the regional and genome-wide figures.
source("scripts/_common.R")

loci_dir <- file.path(RES, "loci")
dir.create(loci_dir, showWarnings = FALSE, recursive = TRUE)

## --- the 23 LTL-independent regions -------------------------------------
if (guard(file.path(loci_dir, "loci_TC_only.tsv"))) {
  loci <- get_loci(
    outcome_file   = file.path(RES, "ldsc", "TC_only.sumstats.gz"),
    ld_clump       = TRUE,
    kb             = 500,
    p_threshold    = 5e-8,
    remove_MHC     = REMOVE_MHC,
    pop            = MR_POP,
    ld_clump_r2    = 0.01,
    save_path      = loci_dir
  )
  data.table::fwrite(loci, file.path(loci_dir, "loci_TC_only.tsv"), sep = "\t")
}

## --- lead variants of the discovery GWAS, for the cross-trait annotation --
if (guard(file.path(loci_dir, "loci_TC.tsv"))) {
  loci_tc <- get_loci(
    outcome_file = file.path(RES, "ldsc", "TC.sumstats.gz"),
    kb           = 500,
    p_threshold  = 5e-8,
    remove_MHC   = REMOVE_MHC,
    pop          = MR_POP,
    ld_clump_r2  = 0.01,
    save_path    = loci_dir
  )
  data.table::fwrite(loci_tc, file.path(loci_dir, "loci_TC.tsv"), sep = "\t")
}

## --- FUMA gene mapping for the lead variants ----------------------------
if (file.exists(file.path(loci_dir, "loci_TC.tsv")) && guard(file.path(loci_dir, "fuma_genes.tsv"))) {
  fuma <- run_fuma_snp2gene(
    snp_file    = file.path(loci_dir, "loci_TC.tsv"),
    build       = 37,
    pop         = "EUR",
    save_path   = loci_dir
  )
  data.table::fwrite(fuma, file.path(loci_dir, "fuma_genes.tsv"), sep = "\t")
}

## --- figures -------------------------------------------------------------
# regional association plot around 9q22.33 (FOXE1) and 22q12
if (file.exists(file.path(loci_dir, "loci_TC.tsv"))) {
  gg_locusplot(
    gwas_file  = file.path(RES, "ldsc", "TC.sumstats.gz"),
    snp        = "rs965513",
    chr        = "chr.outcome",
    pos        = "pos.outcome",
    pval       = "pval.outcome",
    window_kb  = 500,
    build      = 37,
    save_path  = file.path(RES, "figures")
  )
  gg_manhattan(
    gwas_file = file.path(RES, "ldsc", "TC.sumstats.gz"),
    chr       = "chr.outcome",
    pos       = "pos.outcome",
    pval      = "pval.outcome",
    build     = 37,
    save_path = file.path(RES, "figures")
  )
}

log_step("stage 14 done: locus results in ", loci_dir)
