# 04 — bivariate causal mixture modelling (MiXeR).
#
# OmicsGWAS::run_mixer() is a complete wrapper: it generates the univariate
# fit1 / bivariate fit2 job lists, launches precimed/mixer (Singularity
# container), runs mixer.py test, and can draw the figures through
# run_mixer2_figures(). The default arguments are the ones used here, so the
# call below is deliberately short — every knob is in config/config.R.
source("scripts/_common.R")

mixer_dir <- file.path(RES, "mixer")
dir.create(mixer_dir, showWarnings = FALSE, recursive = TRUE)

if (guard(file.path(mixer_dir, "mixer_LTL_TC.rds"))) {
  run_mixer(
    trait_list_gwas     = c(LTL_RDS, TC_RDS),
    trait_name          = c("LTL", "TC"),
    remove_region       = "6:26000000-34000000",   # MHC
    extract_snps        = MIXER_EXTRACT,           # 1000G reference panel
    pop                 = "EUR",
    randprune_n         = MIXER_RANDPRUNE,
    randprune_r2        = MIXER_R2PRUNE,
    r2min               = 0,
    chr2use             = "1-22",
    cubature_rel_error  = 1e-5,
    cubature_max_evals  = 1000,
    fit_kmax            = MIXER_KMAX,
    test_kmax           = 100,
    diffevo_fast_repeats = 20,
    downsample_factor   = 50,
    rep2use             = MIXER_REPS,
    statistic           = "mean std",
    trait1_color        = 0,
    trait2_color        = 1,
    ext                 = "svg",
    zmax                = 10,
    save_path           = mixer_dir
  )
}

# --- figures: combine the 20 replicates, then draw the bivariate panels ------
# (run_mixer() writes the shell scripts; this step calls mixer_figures.py.)
run_mixer2_figures(
  save_path   = mixer_dir,
  run_name    = "LTL_TC",
  json        = file.path(mixer_dir, "LTL_TC_LTL_TC.fit.json"),
  trait_names = c("LTL", "TC"),
  step        = "combine",
  rep2use     = MIXER_REPS,
  statistic   = "mean std",
  zmax        = 10,
  ext         = "svg"
)

run_mixer2_figures(
  save_path   = mixer_dir,
  run_name    = "LTL_TC",
  json        = file.path(mixer_dir, "LTL_TC_LTL_TC.fit.json"),
  trait_names = c("LTL", "TC"),
  step        = "two",
  rep2use     = MIXER_REPS,
  statistic   = "mean std",
  zmax        = 10,
  ext         = "svg"
)

# --- table 4: mean (SD) of the fitted parameters across replicates -----------
# run_mixer() writes per-replicate JSONs; the same summary the manuscript
# quotes is rebuilt here from those files.
src <- list.files(mixer_dir, pattern = "_results\\.rep[0-9]+\\.json$", full.names = TRUE)
if (length(src) > 0) {
  reps <- lapply(src, jsonlite::fromJSON)
  keep <- c("dice", "rg", "rho_beta", "fraction_concordant_within_shared",
            "rho_zero", "pi1", "pi2", "pi12", "nc1", "nc2", "nc12")
  tab <- data.table::rbindlist(lapply(reps, function(x) {
    as.data.table(as.list(unlist(x$ci)[keep]))[, lapply(.SD, as.numeric)]
  }), fill = TRUE)
  out <- data.table(
    parameter = keep,
    mean      = vapply(tab, mean, numeric(1)),
    sd        = vapply(tab, stats::sd, numeric(1))
  )
  dir.create(file.path(RES, "tables"), showWarnings = FALSE, recursive = TRUE)
  data.table::fwrite(out, file.path(RES, "tables", "table4_mixer.tsv"), sep = "\t")
}

log_step("stage 04 done: MiXeR output in ", mixer_dir)
