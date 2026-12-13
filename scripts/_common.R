# ---------------------------------------------------------------------------
# Shared setup for every stage. Sources the config, loads OmicsGWAS, and
# provides the small helpers used across scripts.
#
# The whole workflow is expressed as OmicsGWAS calls; the package in turn
# invokes LDSC, GenomicSEM, MiXeR, FUSION, FOCUS, SMR, coloc and scTenifoldKnk.
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(OmicsGWAS)
  library(data.table)
})

config_file <- Sys.getenv("CONFIG", "config/config.R")
if (!file.exists(config_file)) {
  stop("Missing ", config_file,
       " — copy config/config.example.R to config/config.R and edit the paths.")
}
source(config_file)

dir.create(RES, showWarnings = FALSE, recursive = TRUE)
set.seed(SEED)

log_step <- function(...) {
  cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "")
}

guard <- function(path) {
  if (file.exists(path) && !isTRUE(get0("FORCE"))) {
    log_step("exists, skipped: ", path)
    return(FALSE)
  }
  TRUE
}

# Convenience: the "full" OmicsGWAS objects carry both the formatted data and
# the column map; these two helpers pull the columns we need for downstream
# functions that expect explicit column names.
tc_only_rds <- function() {
  file.path(WORK, "TC_only_full_outcome.rds")
}

residual_f2_file <- function(rg = 0) {
  # written by run_GSUB(): <trait1>_<trait2>_rg<value>_Total_f2_all_sumstats_raw_include_samplesize.txt
  file.path(WORK, paste0("TC_LTL_rg", rg, "_Total_f2_all_sumstats_raw_include_samplesize.txt"))
}
