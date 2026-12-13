#!/usr/bin/env bash
# 12 — cross-tissue TWAS with FUSION (sCCA expression weights).
#
# Weight sets: FUSION cross-tissue sCCA models built from GTEx v8 thyroid and
# whole blood plus eQTLGen, restricted to the two pre-specified tissues of the
# manuscript. 112,995 gene-tissue pairs are tested.
#
# P-value thresholds (Methods): discovery highest-confidence required
#   TWAS P < 4.4e-7 (Bonferroni over the 112,995 tests)
#   FOCUS PIP >= 0.9
#   coloc PP4 >= 0.8
# Tissue-specific thresholds: 5.2e-6 (thyroid) and 6.9e-6 (whole blood);
# cross-tissue (S-MultiXcan-style) 4.2e-6.
set -euo pipefail
source "${CONFIG:-config/config.sh}"
source scripts/_common.sh

need "$FUSION" "$WORK/TC.sumstats.gz"
mkdir -p "$WORK/fusion"

SUMSTATS=("$WORK/TC.sumstats.gz" "$WORK/TC_meta.sumstats.gz" "$WORK/TC_mvp.sumstats.gz")
TAGS=("FinnGen" "GCST90627763" "MVP")

for i in "${!SUMSTATS[@]}"; do
  ss="${SUMSTATS[$i]}"; tag="${TAGS[$i]}"
  [[ -f "$ss" ]] || { log "missing $ss, skipped"; continue; }
  out="$WORK/fusion/${tag}"
  guard "${out}.dat" || continue
  log "FUSION assoc_test: ${tag}"
  ${RSCRIPT} "$FUSION" \
    --asso "$ss" \
    --ref_ld_chr "$LDSCORES" \
    --chr 1-22 \
    --gene "$REF/GTEx_v8/gene_list.txt" \
    --weights "$FUSION_WEIGHTS" \
    --weights_dir "$FUSION_WEIGHTS" \
    --out "${out}"
done

# ---- consolidate into the gene x dataset matrix used for Table 6 ------------
${RSCRIPT} - <<'RS'
suppressPackageStartupMessages(library(data.table))
w <- Sys.getenv("WORK"); res <- Sys.getenv("RES")
files <- Sys.glob(file.path(w, "fusion", "*.dat"))
if (length(files)) {
  d <- rbindlist(lapply(files, function(f) {
    x <- fread(f)
    x[, dataset := sub("^.*/fusion/(.*)\\.dat$", "\\1", f)]
    x
  }), fill = TRUE)
  fwrite(d, file.path(res, "fusion_twas_all.tsv"), sep = "\t")
  cat("TWAS rows:", nrow(d), "\n")
}
RS

echo "[ok] FUSION results in $WORK/fusion"
