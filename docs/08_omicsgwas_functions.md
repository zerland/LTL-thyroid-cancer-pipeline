# OmicsGWAS function map

Every analysis step in this repository is a call to an **OmicsGWAS 6.0.2**
function. The package is the orchestrator: it prepares the inputs, writes the
job lists, launches the external binaries (LDSC, GenomicSEM, MiXeR, FUSION,
FOCUS, SMR, coloc, scTenifoldKnk) and reads their output back into R. The
raw-tool command lines appear only as comments, so that a reader can see what
runs underneath.

| Manuscript step | OmicsGWAS function | Key arguments used | Section |
|---|---|---|---|
| Import / harmonise GWAS | `format_omics_data()` | `type`, `type_binary`, column maps, `build = 38`, `match_dbSNP = TRUE`, `match_build = 37` | Methods: Data sources |
| QC / munging | `run_EasyQC_munge()` | `maf.filter = 0.01`, `info.filter = 0.9`, `NCASE`, `N_col = "samplesize.outcome"` | Methods: Data sources |
| LDSC h² and rG | `multi_ldsc()` | `sample.prev`, `pop.prev`, `remove_MHC = TRUE`, `merge_alleles = TRUE` | Methods: Heritability |
| LDSC bar plot | `barplot_ldsc()` | — | Figure 1 |
| GWAS-by-subtraction | `run_GSUB()` | `rg = 0`, `se.logit = c(TRUE, FALSE)`, `OLS = c(FALSE, TRUE)`, `method = "GenomicSEM"` | Methods: Decomposition |
| rG sensitivity refits | `run_GSUB()` with `rg = 0.1 / 0.2`, `gsem_rg_sensitivity()` | `rgs = c(0, 0.1, 0.2)` | Table 2 |
| Path diagram | `plot_gsem_path()` | — | Figure 2 |
| Bivariate mixture model | `run_mixer()` | `extract_snps = "1000G"`, `fit_kmax = 20000`, `diffevo_fast_repeats = 20`, `rep2use = "1-20"`, `statistic = "mean std"`, `zmax = 10` | Methods: MiXeR, Figure 4 |
| MiXeR figures | `run_mixer2_figures()` | `step = c("combine", "two")` | Figure 4 |
| MR suite | `easyMR::mr_modified()` | `clump = TRUE`, `clump_local = TRUE`, `full_MR = TRUE`, `pop = "EUR"` | Methods: MR, Table 5 |
| GSMR + HEIDI | `run_gsmr()` | `heidi_p = 0.05` | Table 5 |
| MTAG | `run_mtag()` | `maf = 0.01`, `build = 37` | Results: shared signals |
| CPASSOC | `run_CPASSOC()` | `single_pval = 1e-3`, `sig_pval = 5e-8`, `clump_kb = 500`, `clump_r2 = 0.2` | Table S7 |
| Shared-signal classification | `CPASSOC_mtag_sig()` | `CPASSOC_mtag_method = 1` | Table S7 |
| Circos plot | `plot_multi_traits_circos()` | `method = "CPASSOC"`, `snp_classification = TRUE` | Figure S1 |
| pleioFDR | `run_pleioFDR()`, `plot_cfdr()` | `fdr.cut = 0.05` | Table S10 |
| TWAS | `batch_xwas_fusion()` | `weight_tissue = c("sCCA1","sCCA2","sCCA3")` | Figure 5, Table 6 |
| TWAS plot | `xwas_fusion_plot()` | `sig_pval = 0.05`, `window = 5e5` | Figure 5 |
| FOCUS | `focus_format()`, `focus_finemaping()` | `ref_database = "sCCA.db"` | Table 6 |
| Evidence triangulation | `TWAS_triangulate()` | `focus_pip_cutoff = 0.9`, `pph4_cutoff = 0.8` | Table 6 |
| S-PrediXcan / S-MultiXcan | `SPrediXcan_model()`, `SMulTiXcan_model()` | `tissue = c("Thyroid","Whole_Blood")` | Table 6 |
| Colocalisation | `eqtl_GTEx_V8_coloc()`, `run_hyprcoloc()` | `p1 = p2 = 1e-4`, `p12 = 1e-5` | Table 6 |
| SMR + HEIDI | `batch_xqtl_smr()`, `multi_omic_SMR()` | `smr_HEIDI_p = 0.05` | Table S5 |
| Locus definition | `get_loci()` | `kb = 500`, `p_threshold = 5e-8`, `ld_clump_r2 = 0.01` | Table S4 |
| Gene mapping | `run_fuma_snp2gene()` | `build = 37`, `pop = "EUR"` | Results: annotation |
| Regional / Manhattan plots | `gg_locusplot()`, `gg_manhattan()`, `gg_qq()` | `window_kb = 500` | Figure 3 |
| Virtual knockout | `ma_step_tenifoldknk()` | `celltype = "Epithelial"`, `nfeatures = 6000`, `max_cells = 3000` | Figure 6 |
| Fine-mapping (optional) | `run_FLAMES()`, `run_echolocatoR_finemapping_auto()` | `window_kb = 250`, `p_thresh = 5e-8` | supplementary |

Two stages are **not** OmicsGWAS wrappers, because the package does not provide
one:

| Stage | Package used directly | Script |
|---|---|---|
| MRlap (sample-overlap correction) | `MRlap` 0.0.3.0 — `MRlap::MRlap()` | `scripts/06_mrlap.R` |
| Latent causal variable model | `LCV` authors' `RunLCV.R` / `MomentFunctions.R` | `scripts/07_lcv.R` |

Both are called with the same inputs and reported in the same way as the
wrapped stages; the reason for the exception is stated in the script header.
