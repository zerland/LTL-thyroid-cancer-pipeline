#!/usr/bin/env bash
# 00 — harmonise raw summary statistics and build LDSC-ready .sumstats.gz files.
#
# Harmonisation applied to every trait (manuscript Methods, "Data sources, quality
# control and harmonisation"):
#   - GRCh37 / hg19 coordinates, dbSNP build 157 identifiers
#   - allele alignment to the reference; ambiguous palindromic A/T and C/G dropped
#   - minor allele frequency >= 0.01
#   - imputation quality (INFO / R2) >= 0.9 where available
#   - duplicated rsIDs removed, keeping the first occurrence
#
# munge_sumstats.py is from bulik/ldsc; N is the per-variant sample size for the
# continuous trait (LTL) and the effective N for case-control traits:
#   N_eff = 4 / (1/N_case + 1/N_control)
set -euo pipefail
source "${CONFIG:-config/config.sh}"
source scripts/_common.sh

need "$LTL_RAW" "$TC_FINNGEN_RAW" "$TC_META_RAW" "$TC_MVP_RAW"

munge () {  # $1 = input, $2 = output prefix, $3 = N or "eff", $4 = case/control counts or ""
  local in="$1" out="$2" nflag="$3" cc="$4"
  if [[ -f "${out}.sumstats.gz" && "$FORCE" != "1" ]]; then
    echo "[skip] ${out}.sumstats.gz"; return
  fi
  local narg
  if [[ "$nflag" == "eff" ]]; then
    local ncase="${cc%/*}" ncont="${cc#*/}"
    narg="--N-cas ${ncase} --N-con ${ncont}"
  else
    narg="--N ${nflag}"
  fi
  ${PYTHON_LDSC} "${LDSC_DIR}/munge_sumstats.py" \
    --sumstats "$in" \
    --out "$out" \
    ${narg} \
    --merge-alleles "$HM3_SNPS" \
    --maf-min 0.01 \
    --info-min 0.9 \
    --daner-n \
    --chunksize 500000
}

# continuous exposure, per-variant N carried in the file
munge "$LTL_RAW"          "$WORK/LTL"          472174      ""
# discovery outcome: 3,003 cases / 372,159 controls (case fraction 0.0081)
munge "$TC_FINNGEN_RAW"   "$WORK/TC"           eff         "3003/372159"
# consistency meta-analysis: 14,764 / 2,091,602 (case fraction 0.0070)
munge "$TC_META_RAW"      "$WORK/TC_meta"      eff         "14764/2091602"
# MVP PheCode 193: 2,370 / 448,487 (case fraction 0.0053)
munge "$TC_MVP_RAW"       "$WORK/TC_mvp"       eff         "2370/448487"

# Record the liability-scale conversion factors used later for reporting.
cat > "$RES/case_fractions.tsv" <<'EOF'
cohort	n_cases	n_controls	case_fraction	prevalence
FinnGen_R13	3003	372159	0.0081	0.0085
GCST90627763	14764	2091602	0.0070	0.0085
MVP	2370	448487	0.0053	0.0085
EOF

echo "[ok] munged summary statistics in $WORK"
