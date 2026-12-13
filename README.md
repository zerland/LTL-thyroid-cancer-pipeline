# LTL–thyroid-cancer genetic architecture pipeline

Reproducible analysis workflow for the manuscript

> **Telomere length contributes little and in a model-dependent way to the polygenic architecture of thyroid cancer: a multi-cohort summary-statistics decomposition**

The pipeline decomposes the genetic covariance between leukocyte telomere length (LTL)
and thyroid cancer into an LTL-shared and an LTL-independent component, asks what the
LTL-independent component contains, and then tests whether the telomere signal behaves as
a cause at variant level.

**The workflow is orchestrated through [OmicsGWAS](https://github.com/zerland/OmicsGWAS) 6.0.2.** Every
stage is a call to a package function — `multi_ldsc()`, `run_GSUB()`, `run_mixer()`,
`run_CPASSOC()`, `batch_xwas_fusion()`, `ma_step_tenifoldknk()` … — which prepares the
inputs, launches the backend (LDSC, GenomicSEM, MiXeR, FUSION, FOCUS, SMR, coloc,
scTenifoldKnk) and reads the output back into R. The mapping from manuscript step to
function is tabulated in [`docs/08_omicsgwas_functions.md`](docs/08_omicsgwas_functions.md).

---

## 1. Design in one picture

```
                    FinnGen R13  ┌───────────────┐  GCST90627763   MVP
        LTL            thyroid   │   summary     │   thyroid        thyroid
   (UKB, N=472,174)     cancer   │  statistics   │   cancer         cancer
          │                │     └───────┬───────┘      │              │
          └────────┬───────┴─────────────┴──────────────┴──────────────┘
                   │
        ┌──────────▼───────────┐
        │  format_omics_data() │  GRCh37, dbSNP 157, MAF>0.01, INFO>0.9,
        │  run_EasyQC_munge()  │  palindromes dropped
        └──────────┬───────────┘
                   │
        ┌──────────▼───────────┐
        │  multi_ldsc()        │  h2, rG, cross-trait intercept (observed scale)
        └──────────┬───────────┘
                   │
        ┌──────────▼───────────┐        ┌──────────────────────┐
        │  run_GSUB()          │◄───────┤ run_mixer()          │
        │  GWAS-by-subtraction │        │ univariate fits      │
        │  orthogonal (rG=0)   │        └──────────┬───────────┘
        │  refits rG=0.1 / 0.2 │                   │
        └──────────┬───────────┘        ┌──────────▼───────────┐
                   │                    │ run_mixer() bivariate│
        ┌──────────▼───────────┐        │ Dice, rG, rho_beta   │
        │  TC_only (residual)  │        └──────────────────────┘
        │  TC_share, TC_spec   │
        └──────────┬───────────┘
                   │
    ┌──────────────┼───────────────┬──────────────────┬─────────────────┐
    │              │               │                  │                 │
┌───▼────────┐ ┌───▼─────────┐ ┌───▼──────────┐ ┌─────▼───────┐ ┌───────▼───────┐
│ mr_modified│ │ MRlap       │ │ LCV          │ │ run_mtag()  │ │ batch_xwas_   │
│ (easyMR)   │ │ (MRlap pkg) │ │ (LCV pkg)    │ │ run_CPASSOC │ │ fusion()      │
│ + GSMR     │ │             │ │              │ │ conjFDR     │ │ focus_*, coloc│
└───┬────────┘ └─────────────┘ └──────────────┘ └─────┬───────┘ └───────┬───────┘
    │                                                 │                 │
    └────────────────┬────────────────────────────────┴─────────────────┘
                     │
            ┌────────▼──────────┐
            │ ma_step_          │  scTenifoldKnk in PTC epithelium
            │ tenifoldknk()     │  (SDCCAG8, HMGA2 control)
            └────────┬──────────┘
                     │
            ┌────────▼──────────┐
            │ get_loci(),       │  clumping, GWAS Catalog, FUMA,
            │ gg_*(), tables    │  Tables 1–6, Figures 1–6, S1
            └───────────────────┘
```

## 2. Repository layout

| Path | Contents |
|---|---|
| `config/datasets.tsv` | cohorts, accessions, sample sizes, ancestry |
| `config/config.example.R` | all paths, thresholds and package options in one place |
| `docs/` | one document per stage: model, parameters, outputs |
| `docs/08_omicsgwas_functions.md` | manuscript step → OmicsGWAS function → arguments |
| `scripts/` | stage scripts, numbered in execution order |
| `logs/` | representative logs from the submitted analysis (LDSC, MiXeR) |
| `reference/` | LD scores, 1000G reference panel expected by the scripts |
| `results/` | expected output tables; full outputs are on Zenodo |

## 3. Quick start

```r
# 1. install OmicsGWAS and the companions
install.packages(c("data.table", "jsonlite", "MRPRESSO"))
install.packages("D:/OmicsGWAS", repos = NULL, type = "source")   # 6.0.2
install.packages(c("easyMR", "MRlap"))

# 2. configure
file.copy("config/config.example.R", "config/config.R")
#    edit WORK, REF, RES and the input *.rds paths

# 3. run everything
Rscript scripts/00_run_all.R
```

Individual stages can be run on their own (`Rscript scripts/03_gwas_by_subtraction.R`);
each one reads `config/config.R` (or the file named by `CONFIG`), writes into `$RES`, and
skips work whose output already exists unless `FORCE <- TRUE`.

## 4. Stage summary

| # | Stage | Script | OmicsGWAS / package call | Key settings |
|---|---|---|---|---|
| 1 | Harmonisation | `01_format_munge.R` | `format_omics_data()`, `run_EasyQC_munge()` | GRCh37, dbSNP 157, MAF ≥ 0.01, INFO ≥ 0.9 |
| 2 | LDSC | `02_ldsc.R` | `multi_ldsc()`, `barplot_ldsc()` | 1000G EUR LD scores, MHC 25–35 Mb removed, liability conversion for TC |
| 3 | GWAS-by-subtraction | `03_gwas_by_subtraction.R` | `run_GSUB()`, `gsem_rg_sensitivity()`, `plot_gsem_path()` | HapMap3, DWLS, components orthogonal; refits at rG = 0.1 / 0.2 |
| 4 | MiXeR | `04_mixer.R` | `run_mixer()`, `run_mixer2_figures()` | 20 replicates, `kmax 20000`, `diffevo-fast-repeats 20`, `zmax 10` |
| 5 | MR | `05_mr.R` | `easyMR::mr_modified()`, `run_gsmr()` | P < 5e-8, clump r² < 0.001 in 10 Mb, 6 estimators |
| 6 | MRlap | `06_mrlap.R` | `MRlap::MRlap()` (no wrapper) | default + fixed GSMR set |
| 7 | LCV | `07_lcv.R` | `RunLCV()` from LCV_pkg (no wrapper) | 100 blocks, MAF > 0.05, MHC removed |
| 8 | MTAG / CPASSOC | `08_mtag_cpassoc.R` | `run_mtag()`, `run_CPASSOC()`, `plot_multi_traits_circos()` | single P 1e-3, clump 500 kb / r² 0.2 |
| 9 | pleioFDR | `09_pleiofdr.R` | `run_pleioFDR()`, `plot_cfdr()` | conjFDR < 0.05 |
| 10 | TWAS / FOCUS | `10_twas_focus.R` | `batch_xwas_fusion()`, `focus_finemaping()`, `TWAS_triangulate()` | sCCA1–3, FOCUS PIP ≥ 0.9, PP4 ≥ 0.8 |
| 11 | Colocalisation | `11_coloc.R` | `eqtl_GTEx_V8_coloc()`, `run_hyprcoloc()` | GTEx v8 thyroid/blood, eQTLGen; p12 = 1e-5 |
| 12 | SMR | `12_smr.R` | `batch_xqtl_smr()`, `multi_omic_SMR()` | HEIDI P > 0.05 |
| 13 | Virtual knockout | `13_virtual_knockout.R` | `ma_step_tenifoldknk()` | scTenifoldKnk 2.0.0, 8,000 epithelial cells |
| 14 | Loci / annotation | `14_loci_annotation.R` | `get_loci()`, `run_fuma_snp2gene()`, `gg_locusplot()` | 500 kb, r² 0.01 |
| 15 | Tables / figures | `15_tables_figures.R` | — (reads saved objects) | Tables 1–6, Figures 1–6, S1 |

## 5. Data

All input data are public; nothing individual-level is used. See `config/datasets.tsv`.

| Role | Dataset | Accession |
|---|---|---|
| LTL exposure | UK Biobank telomere-length GWAS | IEU OpenGWAS `ieu-b-4879` (N = 472,174) |
| Discovery outcome | FinnGen release 13, `C3_THYROID_GLAND_WIDE` | FinnGen endpoint page (3,003 / 372,159) |
| Consistency outcome | Thyroid-cancer meta-analysis | GWAS Catalog `GCST90627763` (14,764 / 2,091,602) |
| Exposure-independent outcome | Million Veteran Program, PheCode 193 | GWAS Catalog `GCST90475600` (2,370 / 448,487) |
| eQTL | GTEx v8 thyroid and whole blood; eQTLGen | GTEx portal; eqtlgen.org |
| Single-cell | 6 papillary thyroid carcinoma tumours | as described in the manuscript |

Summary statistics are **not** redistributed here: download them from the accessions above,
or use the archived derived objects on Zenodo (DOI in `CITATION.cff`).

## 6. Software

| Component | Version | Role |
|---|---|---|
| R | 4.2.2 | runtime |
| OmicsGWAS | 6.0.2 | orchestrator: every analysis stage |
| easyMR | 5.1.0 | `mr_modified()` MR suite, `gsmr_myy()` |
| GenomicSEM | 0.0.5 | backend of `run_GSUB()` |
| gsemr | 0.2.0 | Rust implementation used by the GenomicSEM backend |
| MiXeR (precimed/mixer) | 1.3 | backend of `run_mixer()`, Singularity image |
| FUSION / FOCUS | — | backend of the TWAS stages |
| MRlap | 0.0.3.0 | overlap correction (called directly) |
| LCV | authors' `RunLCV.R` | latent causal variable model (called directly) |
| scTenifoldKnk | 2.0.0 | backend of `ma_step_tenifoldknk()` |

Exact session information: `env/R_sessionInfo.txt`.

## 7. Honest caveats

* The scripts reproduce the **parameter settings and order of operations** of the
  submitted analysis, reconstructed from the archived logs in `logs/`, the saved R
  histories of the original sessions, and the Methods section. Where the analysis was
  driven interactively through OmicsGWAS helpers, the calls are written here explicitly
  and with the original arguments, so that they are runnable end to end.
* LTL–thyroid-cancer MR is a two-sample design on summary statistics: it cannot exclude
  residual pleiotropy, and the manuscript reports it as one line of evidence among several.
* Bivariate MiXeR with a thyroid-cancer effective sample size of 11,916 is underpowered for
  absolute causal-variant counts; the pipeline reports those counts as exploratory
  (Table S18) and rests inference on Dice, mixture rG, ρβ and directional concordance.
* The residual component is described as **LTL-independent**, not "thyroid-specific": it is
  what remains after the LTL-shared component is removed, and it may still contain
  non-telomere shared architecture.

## 8. Citation

See `CITATION.cff`. Code is released under **GPL-3** (the licence of OmicsGWAS, whose
functions this workflow calls); the manuscript text and figures are not covered by that
licence.
