#!/usr/bin/env bash
# 15 — SMR + HEIDI for the eight prioritised genes.
#
# SMR tests whether the effect of a variant on thyroid cancer is mediated by gene
# expression; HEIDI tests for heterogeneity across the cis region, which would
# indicate linkage rather than a shared causal variant. Manuscript threshold:
# HEIDI P > 0.05.
#
# Inputs: --bfile (1000G EUR), --gwas-summary (thyroid cancer in SMR format),
#         --beqtl-summary (GTEx v8 / eQTLGen in .esi format).
set -euo pipefail
source "${CONFIG:-config/config.sh}"
source scripts/_common.sh

need "$SMR_BIN"
GENES=("SDCCAG8" "PPP1R3B" "HAUS6" "MBIP" "TCN2" "NF2" "SLC35E4")
mkdir -p "$WORK/smr"

for gene in "${GENES[@]}"; do
  out="$WORK/smr/${gene}"
  guard "${out}.smr" || continue
  log "SMR ${gene}"
  "$SMR_BIN" \
    --bfile "${MIXER_REF}/1000G.EUR.QC" \
    --gwas-summary "$WORK/TC.smr" \
    --beqtl-summary "$GTEX_EQTL/thyroid/${gene}" \
    --peqtl-smr 5e-8 \
    --heidi \
    --out "$out"
done

# Combine the per-gene .smr tables.
${RSCRIPT} - <<'RS'
suppressPackageStartupMessages(library(data.table))
w <- Sys.getenv("WORK"); res <- Sys.getenv("RES")
files <- Sys.glob(file.path(w, "smr", "*.smr"))
if (length(files)) {
  d <- rbindlist(lapply(files, function(f) {
    x <- fread(f)
    x[, gene := sub("\\.smr$", "", basename(f))]
    x
  }), fill = TRUE)
  fwrite(d, file.path(res, "tableS5_smr.tsv"), sep = "\t")
  cat("SMR rows:", nrow(d), "\n")
}
RS

echo "[ok] SMR results in $WORK/smr"
