#!/usr/bin/env bash
# 04 — MiXeR bivariate model: fit2 (four-component mixture) + test, 20 replicates.
#
# The four components are: null, LTL-specific, thyroid-cancer-specific, shared.
# Fitted parameters: component proportions (pi) and effect-size variances (sig2).
# Reported summaries (Table 4):
#   Dice coefficient, mixture genetic correlation, shared effect-size correlation
#   rho_beta, directional concordance, and the AIC/BIC comparison of the full
#   model against the most parsimonious alternative.
# Absolute causal-variant counts are reported only as exploratory (Table S18),
# because the thyroid-cancer effective sample size (11,916) is far below the
# ~100,000 needed for stable estimation of polygenicity.
set -euo pipefail
source "${CONFIG:-config/config.sh}"
source scripts/_common.sh

need "$MIXER_SIF" "$WORK/LTL.csv.gz" "$WORK/TC.csv.gz"
mkdir -p "$WORK/mixer_bivar"

for rep in $(seq 1 "$MIXER_REPS"); do
  fit="$WORK/mixer_bivar/LTL_vs_TC.fit.rep${rep}"
  res="$WORK/mixer_bivar/LTL_vs_TC_mixer_bivar_results.rep${rep}"

  if [[ ! -f "${fit}.json" || "$FORCE" == "1" ]]; then
    log "fit2 rep${rep}"
    ${SINGULARITY} exec \
      --home "${MIXER_REF%/*}:/home" --bind "$MIXER_REF:$MIXER_REF" \
      "$MIXER_SIF" \
      python /tools/mixer/precimed/mixer.py fit2 \
        --trait1-file "$WORK/LTL.csv.gz" \
        --trait2-file "$WORK/TC.csv.gz" \
        --trait1-params-file "$WORK/mixer_uni/LTL.fit.rep${rep}.json" \
        --trait2-params-file "$WORK/mixer_uni/TC.fit.rep${rep}.json" \
        --out "$fit" \
        --extract "${MIXER_REF}/1000G.EUR.QC.prune_maf0p05_rand2M_r2p8.rep${rep}.snps" \
        --bim-file "${MIXER_REF}/1000G.EUR.QC.@.bim" \
        --ld-file  "${MIXER_REF}/1000G.EUR.QC.@.run4.ld" \
        --threads "$MIXER_THREADS" \
        --randprune-n 64 --randprune-r2 0.1 --r2min 0 \
        --chr2use 1-22 \
        --cubature-rel-error 1e-05 --cubature-max-evals 1000 \
        --kmax "$MIXER_KMAX" \
        --diffevo-fast-repeats 20 \
        --downsample-factor 50
  fi

  if [[ ! -f "${res}.json" || "$FORCE" == "1" ]]; then
    log "test rep${rep}"
    ${SINGULARITY} exec \
      --home "${MIXER_REF%/*}:/home" --bind "$MIXER_REF:$MIXER_REF" \
      "$MIXER_SIF" \
      python /tools/mixer/precimed/mixer.py test \
        --trait1-file "$WORK/LTL.csv.gz" \
        --trait2-file "$WORK/TC.csv.gz" \
        --load-params-file "${fit}.json" \
        --out "$res" \
        --extract "${MIXER_REF}/1000G.EUR.QC.prune_maf0p05_rand2M_r2p8.rep${rep}.snps" \
        --bim-file "${MIXER_REF}/1000G.EUR.QC.@.bim" \
        --ld-file  "${MIXER_REF}/1000G.EUR.QC.@.run4.ld" \
        --threads "$MIXER_THREADS" \
        --chr2use 1-22 \
        --cubature-rel-error 1e-05 --cubature-max-evals 1000
  fi
done

# --- summarise the 20 replicates into Table 4 --------------------------------
${RSCRIPT} - <<'RS'
suppressPackageStartupMessages(library(jsonlite))
w <- Sys.getenv("WORK"); res <- Sys.getenv("RES")
files <- Sys.glob(file.path(w, "mixer_bivar", "*_results.rep*.json"))
get <- function(l, ...) {
  v <- l; for (k in c(...)) v <- v[[k]]
  if (is.null(v)) NA_real_ else as.numeric(v)
}
rows <- lapply(files, function(f) {
  j <- fromJSON(f, simplifyVector = FALSE)
  data.frame(dice     = get(j, "dice"),
             pi1      = get(j, "pi", "pi1"),
             pi2      = get(j, "pi", "pi2"),
             pi12     = get(j, "pi", "pi12"),
             rho_beta = get(j, "rho_beta"),
             rg       = get(j, "rg"),
             rho_zero = get(j, "rho_zero"),
             fdr_conc = get(j, "fraction_concordant_within_shared"))
})
d <- do.call(rbind, rows)
summ <- data.frame(parameter = names(d),
                   mean = sapply(d, mean, na.rm = TRUE),
                   sd   = sapply(d, sd,   na.rm = TRUE))
fwrite(summ, file.path(res, "table4_mixer_bivariate.tsv"), sep = "\t")
cat(sprintf("replicates summarised: %d\n", nrow(d)))
RS

echo "[ok] bivariate MiXeR fits and Table 4 in $RES"
