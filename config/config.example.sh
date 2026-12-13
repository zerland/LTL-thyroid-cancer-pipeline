#!/usr/bin/env bash
# Central configuration. Copy to config/config.sh and edit; every script sources it.
#   cp config/config.example.sh config/config.sh
# Paths marked REQUIRED must exist before stage 00 runs.

# ---------------------------------------------------------------- working dirs
export WORK="${WORK:-$PWD/work}"                 # all intermediate files
export REF="${REF:-$PWD/reference}"              # LD scores, 1000G panel, weights
export RES="${RES:-$PWD/results}"                # final tables used in the manuscript
mkdir -p "$WORK" "$RES"

# ---------------------------------------------------------------- input data
# REQUIRED: raw GWAS summary statistics (uncompressed or .gz)
export LTL_RAW="${LTL_RAW:-$PWD/data/ieu-b-4879.txt.gz}"
export TC_FINNGEN_RAW="${TC_FINNGEN_RAW:-$PWD/data/finngen_R13_C3_THYROID_GLAND_WIDE.txt.gz}"
export TC_META_RAW="${TC_META_RAW:-$PWD/data/GCST90627763.tsv.gz}"
export TC_MVP_RAW="${TC_MVP_RAW:-$PWD/data/MVP_PheCode_193.txt.gz}"

# ---------------------------------------------------------------- LDSC
export LDSC_DIR="${LDSC_DIR:-$PWD/tools/ldsc}"                 # clone of bulik/ldsc
export PYTHON_LDSC="${PYTHON_LDSC:-python2}"                   # LDSC needs py2
export LDSCORES="${LDSCORES:-$REF/eur_w_ld_chr/}"              # eur_w_ld_chr/
export HM3_SNPS="${HM3_SNPS:-$REF/w_hm3.snplist}"
export MHC_LO=25000000
export MHC_HI=35000000

# ---------------------------------------------------------------- MiXeR
export MIXER_SIF="${MIXER_SIF:-$REF/mixer/v1.3/mixer.sif}"
export MIXER_REF="${MIXER_REF:-$REF/1000G_EUR_Phase3_plink}"
export MIXER_REPS="${MIXER_REPS:-20}"
export MIXER_KMAX="${MIXER_KMAX:-20000}"
export MIXER_THREADS="${MIXER_THREADS:-5}"
export SINGULARITY="${SINGULARITY:-singularity}"

# ---------------------------------------------------------------- R toolchain
export RSCRIPT="${RSCRIPT:-Rscript}"
export R_LIBS_USER="${R_LIBS_USER:-$PWD/tools/Rlib}"

# ---------------------------------------------------------------- MR / LCV
export LCV_DIR="${LCV_DIR:-$PWD/tools/LCV/R}"                  # RunLCV.R, MomentFunctions.R
export MR_PRESSO="${MR_PRESSO:-$PWD/tools/MR-PRESSO/MR-PRESSO.R}"
export GSMR_BIN="${GSMR_BIN:-$PWD/tools/gsmr}"                 # gsmr binary from GCTA
export EASYTWAS="${EASYTWAS:-$PWD/tools/easyMR}"

# ---------------------------------------------------------------- TWAS / coloc
export FUSION="${FUSION:-$PWD/tools/FUSION/FUSION.assoc_test.R}"
export FUSION_WEIGHTS="${FUSION_WEIGHTS:-$REF/GTEx_v8/weights}"
export FOCUS_DIR="${FOCUS_DIR:-$PWD/tools/FOCUS}"
export SMR_BIN="${SMR_BIN:-$PWD/tools/smr/smr}"
export GTEX_EQTL="${GTEX_EQTL:-$REF/GTEx_v8}"
export EQTLGEN="${EQTLGEN:-$REF/eQTLGen/cis-eQTLs_full_20180905.txt.gz}"

# ---------------------------------------------------------------- single cell
export SCTENIFOLD_R="${SCTENIFOLD_R:-$PWD/tools/scTenifoldKnk}"   # scTenifoldKnk 2.0.0
export PTC_COUNTS="${PTC_COUNTS:-$PWD/data/PTC_epithelial_counts.rds}"
export MSIGDB_GMT="${MSIGDB_GMT:-$REF/msigdb/h.all.v7.5.1.symbols.gmt}"

# ---------------------------------------------------------------- behaviour
export FORCE="${FORCE:-0}"      # 1 = overwrite existing outputs
export THREADS="${THREADS:-8}"
