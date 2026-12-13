#!/usr/bin/env Rscript
# 02 — two-component genomic SEM (GWAS-by-subtraction).
#
# Model (manuscript Methods; Figure 2):
#
#        LTL          ── λ1 ──►   TC_share   ──┐
#                                              ├──►  thyroid cancer
#        thyroid cancer ── λ2 ──► TC_special ──┘
#
#   * TC_share    = LTL-shared component
#   * TC_special  = LTL-independent thyroid-cancer component
#     (LTL-independent, NOT thyroid-specific)
#   * the correlation between the two components is constrained to 0 (orthogonality)
#   * the model is fitted on HapMap3 variants by diagonal weighted least squares
#   * because orthogonality is an assumption, the model is refitted with the
#     component correlation fixed at rG = 0.1 and rG = 0.2
#
# Outputs: path coefficients and the variance they explain (Table 1), the model
# comparison across rG settings (Table 2), and the residual summary statistics
# TC_share / TC_special used by stages 04-08.
suppressPackageStartupMessages({
  library(GenomicSEM)
  library(data.table)
})

WORK <- Sys.getenv("WORK", "work")
RES  <- Sys.getenv("RES",  "results")
REF  <- Sys.getenv("REF",  "reference")
dir.create(WORK, showWarnings = FALSE, recursive = TRUE)

traits <- c(file.path(WORK, "TC.sumstats.gz"), file.path(WORK, "LTL.sumstats.gz"))
names(traits) <- c("TC", "LTL")

# ---- 1. LDSC covariance matrix on HapMap3 -----------------------------------
ldsc_file <- file.path(WORK, "gsub_ldsc.rds")
if (!file.exists(ldsc_file)) {
  covstruc <- ldsc(
    traits      = traits,
    sample.prev = c(0.0081, NA),      # case fraction; NA for the continuous trait
    population.prev = c(0.0085, NA),  # population prevalence
    ld   = Sys.getenv("LDSCORES"),
    wld  = Sys.getenv("LDSCORES"),
    ldsc.log = file.path(WORK, "gsub_ldsc")
  )
  saveRDS(covstruc, ldsc_file)
} else {
  covstruc <- readRDS(ldsc_file)
}

# ---- 2. the two models ------------------------------------------------------
# Orthogonal model: components are uncorrelated.
model_orth <- "
F1 =~ NA*TC + start(0.7)*TC + start(0.1)*LTL
F2 =~ NA*TC + start(0.7)*TC
F1 ~~ 0*F2
F1 ~~ 1*F1
F2 ~~ 1*F2
TC ~~ 0*TC
"

# Sensitivity model: component correlation fixed at a given value.
model_corr <- function(rg) sprintf('
F1 =~ NA*TC + start(0.7)*TC + start(0.1)*LTL
F2 =~ NA*TC + start(0.7)*TC
F1 ~~ %.2f*F2
F1 ~~ 1*F1
F2 ~~ 1*F2
TC ~~ 0*TC
', rg)

fit_one <- function(model, tag) {
  out <- usermodel(covstruc = covstruc, model = model,
                   CFIcalc = TRUE, std.lv = TRUE, imp_cov = FALSE)
  saveRDS(out, file.path(WORK, paste0("gsub_", tag, ".rds")))
  out
}

fit_orth <- fit_one(model_orth, "rg0")

paths <- data.frame(
  component = c("TC_share", "TC_special"),
  path      = c(fit_orth$results$Unstandardized_Estimate[1],
                fit_orth$results$Unstandardized_Estimate[2]),
  se        = c(fit_orth$results$Unstandardized_Estimate[2],
                fit_orth$results$Unstandardized_Estimate[4]),
  p         = c(fit_orth$results$pval[1], fit_orth$results$pval[2])
)

# % of thyroid-cancer genetic variance explained by each component
paths$percent_var <- 100 * paths$path^2 / sum(paths$path^2)
fwrite(paths, file.path(RES, "table1_component_paths.tsv"), sep = "\t")

# ---- 3. sensitivity to the orthogonality constraint (Table 2) ---------------
sens <- rbindlist(lapply(c(0, 0.1, 0.2), function(rg) {
  fit <- if (rg == 0) fit_orth else fit_one(model_corr(rg), paste0("rg", rg))
  data.frame(component_rg = rg,
             path_share    = fit$results$Unstandardized_Estimate[1],
             se_share      = fit$results$Unstandardized_Estimate[2],
             p_share       = fit$results$pval[1],
             path_special  = fit$results$Unstandardized_Estimate[3],
             se_special    = fit$results$Unstandardized_Estimate[4],
             p_special     = fit$results$pval[3])
}))
sens$percent_var_share <- 100 * sens$path_share^2 /
  (sens$path_share^2 + sens$path_special^2)
fwrite(sens, file.path(RES, "table2_rg_sensitivity.tsv"), sep = "\t")

# ---- 4. residual summary statistics ----------------------------------------
# The model-implied linear combination of the two GWAS (Demange et al. 2021).
# TC_share carries the LTL-shared signal; TC_special is what remains once that
# signal is removed. Both are written as LDSC-ready .sumstats.gz files so that
# stages 01 (before/after rG) and 05-08 (locus-level work) can consume them.
make_component <- function(ss_tc, ss_ltl, load_tc, load_ltl, tag) {
  d <- merge(ss_tc, ss_ltl, by = "SNP", suffixes = c(".tc", ".ltl"))
  # standardised model-implied Z for the component
  d[, Z := (Z.tc - load_ltl / load_tc * Z.ltl) / sqrt(1 + (load_ltl / load_tc)^2)]
  d[, c("SNP", "A1", "A2", "N", "Z") := .(SNP, A1.tc, A2.tc, N.tc, Z)]
  out <- d[, .(SNP, A1, A2, N, Z)]
  fwrite(out, file.path(WORK, paste0(tag, ".sumstats")), sep = "\t")
  system2("gzip", c("-f", file.path(WORK, paste0(tag, ".sumstats"))))
  invisible(out)
}

tc  <- fread(file.path(WORK, "TC.sumstats.gz"))
ltl <- fread(file.path(WORK, "LTL.sumstats.gz"))
make_component(tc, ltl, paths$path[1], 0, "TC_share")     # LTL loading in F1
make_component(tc, ltl, paths$path[2], 0, "TC_special")

message("[ok] genomic SEM finished: Table 1, Table 2, TC_share / TC_special written")
