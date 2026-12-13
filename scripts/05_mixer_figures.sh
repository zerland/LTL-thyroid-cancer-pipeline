#!/usr/bin/env bash
# 05 — MiXeR figures: combine replicates, then draw the two-trait panel.
#
# Produces exactly the figure shipped with the manuscript:
#   combine -> mean/SD curves over 20 replicates for the fit model
#   combine -> the same for the test (load-params) model
#   two     -> Venn + conditional Q-Q panels + log-likelihood profile (Figure 4)
#              (the same call with --ext png is used for the supplementary strip)
set -euo pipefail
source "${CONFIG:-config/config.sh}"
source scripts/_common.sh

need "$MIXER_SIF"
BIV="$WORK/mixer_bivar"
mkdir -p "$BIV"

log "combine: fit model"
${SINGULARITY} exec --home "${MIXER_REF%/*}:/home" --bind "$MIXER_REF:$MIXER_REF" "$MIXER_SIF" \
  python /tools/mixer/precimed/mixer_figures.py combine \
    --json "${BIV}/LTL_vs_TC.fit.rep@.json" \
    --out  "${BIV}/LTL_vs_TC_mixer_bivar_results.fit.plots" \
    --rep2use 1-"$MIXER_REPS" --ext svg --zmax 10

log "combine: test model"
${SINGULARITY} exec --home "${MIXER_REF%/*}:/home" --bind "$MIXER_REF:$MIXER_REF" "$MIXER_SIF" \
  python /tools/mixer/precimed/mixer_figures.py combine \
    --json "${BIV}/LTL_vs_TC_mixer_bivar_results.rep@.json" \
    --out  "${BIV}/LTL_vs_TC_mixer_bivar_results.test2.plots" \
    --rep2use 1-"$MIXER_REPS" --ext svg --zmax 10

log "two-trait panel"
${SINGULARITY} exec --home "${MIXER_REF%/*}:/home" --bind "$MIXER_REF:$MIXER_REF" "$MIXER_SIF" \
  python /tools/mixer/precimed/mixer_figures.py two \
    --trait1 LTL --trait2 TC \
    --json-fit  "${BIV}/LTL_vs_TC_mixer_bivar_results.fit.plots.json" \
    --json-test "${BIV}/LTL_vs_TC_mixer_bivar_results.test2.plots.json" \
    --out "${BIV}/LTL_vs_TC_mixer_bivarres" \
    --statistic mean std --ext svg --zmax 10 \
    --trait1-color 0 --trait2-color 1

# Rasterise for Word submission (600 dpi, white background).
if command -v magick >/dev/null 2>&1; then
  magick -background white -density 600 "${BIV}/LTL_vs_TC_mixer_bivarres.svg" \
    "$RES/figure4_mixer.png"
  log "wrote $RES/figure4_mixer.png"
fi

echo "[ok] MiXeR figures in $BIV and $RES"
