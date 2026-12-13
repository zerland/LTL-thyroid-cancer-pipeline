#!/usr/bin/env bash
# 03 — MiXeR univariate fits (fit1), 20 replicates per trait.
#
# Why univariate first: fit2 (bivariate) is initialised from the univariate
# parameter estimates of each trait.
#
# Reference data (precimed/mixer v1.3 container):
#   1000G_EUR_Phase3_plink/1000G.EUR.QC.@.{bim,run4.ld}
#   1000G_EUR_Phase3_plink/1000G.EUR.QC.prune_maf0p05_rand2M_r2p8.repN.snps
# Effective sample sizes: LTL 472,174 (continuous), thyroid cancer 11,916
# (case-control, derived from 3,003 cases / 372,159 controls).
set -euo pipefail
source "${CONFIG:-config/config.sh}"
source scripts/_common.sh

need "$MIXER_SIF"
TRAITS=("LTL:$WORK/LTL.csv.gz" "TC:$WORK/TC.csv.gz")
mkdir -p "$WORK/mixer_uni"

for pair in "${TRAITS[@]}"; do
  name="${pair%%:*}"; file="${pair#*:}"
  for rep in $(seq 1 "$MIXER_REPS"); do
    out="$WORK/mixer_uni/${name}.fit.rep${rep}"
    [[ -f "${out}.json" && "$FORCE" != "1" ]] && { log "[skip] ${out}.json"; continue; }
    log "fit1 ${name} rep${rep}"
    ${SINGULARITY} exec \
      --home "${MIXER_REF%/*}:/home" \
      --bind "$MIXER_REF:$MIXER_REF" \
      "$MIXER_SIF" \
      python /tools/mixer/precimed/mixer.py fit1 \
        --trait1-file "$file" \
        --out "$out" \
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
  done
done

echo "[ok] univariate MiXeR fits in $WORK/mixer_uni"
