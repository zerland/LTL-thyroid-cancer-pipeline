# ---------------------------------------------------------------------------
# Example configuration. Copy to config/config.R and edit the paths.
#
# Every analysis step reads its inputs from here; no path is hard-coded inside
# the scripts. The workflow is orchestrated through the OmicsGWAS package
# (>= 6.0.2), which wraps LDSC, GenomicSEM, MiXeR, FUSION/FOCUS, SMR, coloc,
# scTenifoldKnk and the plotting utilities.
# ---------------------------------------------------------------------------

## --- OmicsGWAS itself ------------------------------------------------------
# Installed from the local source tree during the analysis (see INSTALL_GUIDE).
# library(OmicsGWAS) is called by scripts/_common.R.
OMICSGWAS_LIB <- "D:/OmicsGWAS"          # source tree (for reference data paths)
OMICSGWAS_DB  <- OmicsGWAS::get_MRdatabase()   # package data root

## --- directories -----------------------------------------------------------
WORK <- "I:/share_LTL_TC"                 # inputs + intermediate objects
REF  <- "E:/MRmyy_refer_file"             # LD scores, 1000G, eQTL resources
RES  <- file.path(WORK, "pipeline_results")

## --- input GWAS (already formatted; *.rds are OmicsGWAS "full" objects) ----
LTL_RDS      <- file.path(WORK, "telomere_length_full_exposure.rds")
TC_RDS       <- file.path(WORK, "TC_full_outcome.rds")
TC_META_RDS  <- file.path(WORK, "TC_meta_full_outcome.rds")
TC_MVP_RDS   <- file.path(WORK, "TC_mvp_full_outcome.rds")

# munged text files produced by run_EasyQC_munge() are what run_GSUB() consumes
LTL_TXT      <- file.path(WORK, "LTL.txt")
TC_TXT       <- file.path(WORK, "TC.txt")
TC_MVP_TXT   <- file.path(WORK, "TC_mvp.txt")

## --- trait parameters ------------------------------------------------------
PREV_CASE_TC   <- 0.5      # sample prevalence (case fraction in the GWAS)
PREV_POP_TC    <- 0.0085   # population prevalence of thyroid cancer
N_LTL          <- 472174
N_TC           <- 375162
N_TC_META      <- 2106366
N_TC_MVP       <- 450857

## --- LDSC / GSEM -----------------------------------------------------------
LDSC_MAF       <- 0.01
REMOVE_MHC     <- TRUE         # chr6:25-35 Mb excluded from every rG comparison
GSEM_RG_VALUES <- c(0, 0.1, 0.2)   # orthogonality sensitivity refits

## --- MiXeR ----------------------------------------------------------------
MIXER_EXTRACT   <- "1000G"     # 1000G.EUR.QC.prune_maf0p05_rand2M_r2p8.rep*.snps
MIXER_REPS      <- "1-20"
MIXER_KMAX      <- 20000
MIXER_RANDPRUNE <- 64
MIXER_R2PRUNE   <- 0.1

## --- MR -------------------------------------------------------------------
MR_CLUMP_KB   <- 10000
MR_CLUMP_R2   <- 0.001
MR_P_THRESH   <- 5e-8
MR_POP        <- "EUR"
MR_BFILE      <- file.path(REF, "1kg.v3", "EUR")

## --- TWAS / FOCUS ---------------------------------------------------------
FUSION_TISSUES <- c("sCCA1", "sCCA2", "sCCA3")
FOCUS_DB       <- "sCCA.db"
FOCUS_PIP      <- 0.9
COLOC_PPH4     <- 0.8

## --- single cell ----------------------------------------------------------
PTC_SINGLE_RDS <- file.path(WORK, "PTC_epithelial.rds")
PTC_CELLTYPE   <- "Epithelial"
MSIGDB_GMT_C2  <- file.path(REF, "msigdb", "c2.all.v2023.2.Hs.symbols.gmt")   # gene-set test
KO_GENES       <- c("SDCCAG8", "HMGA2")

## --- runtime --------------------------------------------------------------
CORES          <- 10
SEED           <- 2026
