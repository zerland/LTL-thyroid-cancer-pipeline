#!/usr/bin/env bash
# 01 — LD score regression: SNP heritability, genetic correlation, cross-trait intercept.
#
# Manuscript parameters:
#   - 1000 Genomes European LD scores (eur_w_ld_chr), HapMap3 SNPs
#   - unstandardised sample size entered per variant (--N-col N)
#   - MHC excluded (chr6:25-35 Mb)
#   - observed scale reported; liability-scale conversion applied afterwards
#     with case fractions 0.0081 (FinnGen), 0.0070 (GCST90627763), 0.0053 (MVP)
#     and population prevalence 0.0085
#   - all three outcome cohorts correlated against LTL, and before/after
#     subtraction compared in the same run
set -euo pipefail
source "${CONFIG:-config/config.sh}"
source scripts/_common.sh

need "$WORK/LTL.sumstats.gz" "$WORK/TC.sumstats.gz" "$WORK/TC_meta.sumstats.gz" "$WORK/TC_mvp.sumstats.gz"

run_ldsc () {  # $1 = trait1, $2 = trait2, $3 = tag, [$4 = extra flags]
  local a="$1" b="$2" tag="$3" extra="${4:-}"
  guard "$WORK/ldsc/${tag}.log" || return 0
  mkdir -p "$WORK/ldsc"
  ${PYTHON_LDSC} "${LDSC_DIR}/ldsc.py" \
    --rg "$a,$b" \
    --ref-ld-chr "$LDSCORES" \
    --w-ld-chr  "$LDSCORES" \
    --out "$WORK/ldsc/${tag}" \
    --print-coefficients \
    ${extra} 2>&1 | tee "$WORK/ldsc/${tag}.log"
}

# --- discovery pair: FinnGen thyroid cancer vs UK Biobank LTL ------------------
run_ldsc "$WORK/TC.sumstats.gz"  "$WORK/LTL.sumstats.gz" "TC_LTL" \
  "--intercept-h2 1 --intercept-gencov 1"

# --- consistency pair: GCST90627763 vs LTL -----------------------------------
run_ldsc "$WORK/TC_meta.sumstats.gz" "$WORK/LTL.sumstats.gz" "TCmeta_LTL" \
  "--intercept-h2 1 --intercept-gencov 1"

# --- exposure-independent pair: MVP vs LTL -----------------------------------
run_ldsc "$WORK/TC_mvp.sumstats.gz" "$WORK/LTL.sumstats.gz" "MVP_LTL" \
  "--intercept-h2 1 --intercept-gencov 1"

# --- model-free before/after test --------------------------------------------
# The subtracted component TC_share is produced by stage 02. Comparing rG(LTL, TC)
# with rG(LTL, TC_share) is the direct sensitivity analysis for the subtraction.
if [[ -f "$WORK/TC_share.sumstats.gz" ]]; then
  run_ldsc "$WORK/LTL.sumstats.gz" "$WORK/TC_share.sumstats.gz" "LTL_TCshare"
fi

# --- collect the numbers used in Table 1 --------------------------------------
${RSCRIPT} - <<'RS'
suppressPackageStartupMessages(library(data.table))
w <- Sys.getenv("WORK"); res <- Sys.getenv("RES")
files <- list.files(file.path(w, "ldsc"), pattern = "\\.log$", full.names = TRUE)
grab <- function(txt, key) {
  m <- regmatches(txt, regexpr(paste0(key, ".*"), txt))
  if (!length(m)) return(NA_character_) else trimws(m)
}
rows <- lapply(files, function(f) {
  txt <- readLines(f, warn = FALSE)
  data.table(file = basename(f),
             h2   = grab(paste(txt, collapse = "\n"), "Total Observed Scale h2:"),
             rg   = grab(paste(txt, collapse = "\n"), "Genetic Correlation:"),
             gcov = grab(paste(txt, collapse = "\n"), "Total Observed Scale Genetic Covariance"))
})
fwrite(rbindlist(rows), file.path(res, "table1_ldsc_raw.tsv"), sep = "\t")
RS

echo "[ok] LDSC results in $WORK/ldsc and $RES/table1_ldsc_raw.tsv"
