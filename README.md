# LTL–thyroid-cancer genetic architecture pipeline

Reproducible analysis workflow for the manuscript

> **Telomere length contributes little and in a model-dependent way to the polygenic architecture of thyroid cancer: a multi-cohort summary-statistics decomposition**

The pipeline decomposes the genetic covariance between leukocyte telomere length (LTL)
and thyroid cancer into an LTL-shared and an LTL-independent component, then asks what the
LTL-independent component contains, and finally checks whether the telomere signal behaves
as a cause at variant level.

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
        │  0. munge / QC       │  GRCh37, dbSNP 157, MAF>0.01, INFO>0.9,
        └──────────┬───────────┘  palindromes dropped
                   │
        ┌──────────▼───────────┐
        │  1. LD score regr.   │  h2, rG, cross-trait intercept (observed scale)
        └──────────┬───────────┘
                   │
        ┌──────────▼───────────┐        ┌──────────────────────┐
        │  2. genomic SEM      │◄───────┤ 3a. MiXeR univariate │
        │  GWAS-by-subtraction │        │     (LTL, TC)        │
        │  orthogonal (rG=0)   │        └──────────┬───────────┘
        │  sensitivity rG=0.1  │                   │
        │  sensitivity rG=0.2  │        ┌──────────▼───────────┐
        └──────────┬───────────┘        │ 3b. MiXeR bivariate  │
                   │                    │  Dice, rG, rho_beta  │
        ┌──────────▼───────────┐        └──────────────────────┘
        │  TC_share / TC_spec  │
        │  (residual components)│
        └──────────┬───────────┘
                   │
    ┌──────────────┼───────────────┬──────────────────┬─────────────────┐
    │              │               │                  │                 │
┌───▼────┐   ┌─────▼─────┐  ┌──────▼──────┐   ┌───────▼──────┐  ┌───────▼───────┐
│ 4. MR  │   │ 5. MRlap  │  │ 6. LCV      │   │ 7. MTAG      │  │ 8. TWAS       │
│ IVW+   │   │ overlap & │  │ genetic     │   │ CPASSOC      │  │ FUSION sCCA   │
│ 5 sens.│   │ winner's  │  │ causality   │   │ conjFDR      │  │ FOCUS, coloc  │
└───┬────┘   │ curse     │  │ proportion  │  └───────┬──────┘  │ SMR+HEIDI     │
    │        └───────────┘  └─────────────┘          │         └───────┬───────┘
    │                                                │                 │
    └────────────────┬───────────────────────────────┴─────────────────┘
                     │
            ┌────────▼─────────┐
            │ 9. virtual KO    │  scTenifoldKnk in PTC epithelium
            │    gene-set tests │  (SDCCAG8, HMGA2 control)
            └────────┬─────────┘
                     │
            ┌────────▼─────────┐
            │ 10. annotation,  │  clumping, GWAS Catalog, FUMA,
            │     tables/figures│  Tables 1–6, Figures 1–6, S1
            └──────────────────┘
```

## 2. Repository layout

| Path | Contents |
|---|---|
| `config/datasets.tsv` | cohorts, accessions, sample sizes, ancestry |
| `config/config.example.sh` | all paths and tool locations in one place |
| `docs/` | one document per stage: model, parameters, outputs |
| `scripts/` | stage scripts, numbered in execution order |
| `logs/` | representative logs from the submitted analysis (LDSC, MiXeR) |
| `reference/` | LD scores, 1000G reference panel expected by the scripts |
| `results/` | expected output tables; full outputs are on Zenodo |

## 3. Quick start

```bash
git clone https://github.com/<account>/LTL-thyroid-cancer-pipeline.git
cd LTL-thyroid-cancer-pipeline
cp config/config.example.sh config/config.sh && $EDITOR config/config.sh   # set paths
bash scripts/00_munge.sh            # harmonise and munge all summary statistics
bash scripts/01_ldsc.sh             # h2 / rG / cross-trait intercept
Rscript scripts/02_gwas_by_subtraction.R
bash scripts/03_mixer_univariate.sh # 20 replicates per trait
bash scripts/04_mixer_bivariate.sh  # 20 replicates
bash scripts/05_mixer_figures.sh    # Figure 4 / Figure 7 of the manuscript
Rscript scripts/06_mr_uvmr.R        # IVW, MR-Egger, weighted median/mode, RAPS, MR-PRESSO
Rscript scripts/07_mr_gsmr.R
Rscript scripts/08_mr_mrlap.R
Rscript scripts/09_lcv.R
Rscript scripts/10_mtag_cpassoc.R
Rscript scripts/11_conjfdr.R
bash   scripts/12_fusion_twas.sh
Rscript scripts/13_focus.R
Rscript scripts/14_coloc.R
bash   scripts/15_smr.sh
Rscript scripts/16_virtual_knockout.R
Rscript scripts/17_tables_figures.R
```

Every script reads `config/config.sh` (or `CONFIG` environment variable), writes into
`$WORK/`, and refuses to overwrite existing outputs unless `FORCE=1`.

## 4. Stage summary

| # | Stage | Script | Key settings | Main outputs |
|---|---|---|---|---|
| 0 | Harmonisation | `00_munge.sh` | GRCh37/hg19, dbSNP 157, MAF ≥ 0.01, INFO ≥ 0.9, palindromes removed | `*.sumstats.gz` |
| 1 | LDSC | `01_ldsc.sh` | 1000G EUR LD scores, MHC chr6:25–35 Mb excluded, unstandardised N per SNP, observed scale | h2, rG, g_cov, intercepts |
| 2 | GWAS-by-subtraction | `02_gwas_by_subtraction.R` | HapMap3, DWLS, components constrained orthogonal, refits at component rG = 0.1 / 0.2 | path coefficients, % variance, TC_share / TC_spec |
| 3 | MiXeR | `03_mixer_*.sh`, `04_*.sh` | v1.3, 1000G phase3 pruned, 20 replicates, `kmax 20000`, `diffevo-fast-repeats 20` | Dice, mixture rG, ρβ, concordance, ΔAIC/ΔBIC |
| 4 | MR | `06_mr_uvmr.R` | P < 5e-8, clump r² < 0.001 in 10 Mb, 6 estimators, GWAS Catalog screening | ORs per SD, Q, Egger intercept, LOO |
| 5 | MRlap | `08_mr_mrlap.R` | 500 kb default + fixed GSMR-retained set | corrected causal estimates |
| 6 | LCV | `09_lcv.R` | 100 blocks, MAF > 0.05, MHC removed, `crosstrait.intercept = 1` | gcp, ρ, h² Z |
| 7 | MTAG / CPASSOC / conjFDR | `10_*.R`, `11_*.R` | default MTAG; CPASSOC SHom/SHet; conjFDR 0.05 | shared-signal loci |
| 8 | TWAS / colocalisation / SMR | `12–15` | FUSION cross-tissue sCCA (112,995 gene–tissue pairs), FOCUS PIP ≥ 0.9, PP4 ≥ 0.8, HEIDI P > 0.05 | prioritised genes (Table 6) |
| 9 | Virtual knockout | `16_virtual_knockout.R` | scTenifoldKnk 2.0.0, 8,000 epithelial cells, 6 PTC tumours, 10 matched controls | perturbation Z, Stouffer meta-analysis |
| 10 | Annotation & figures | `17_tables_figures.R` | clumping 1,000 kb / r² 0.1, GWAS Catalog REST, FUMA | Tables 1–6, Figures 1–6, Figure S1 |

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

R 4.2.2 with `easyMR`, `OmicsGWAS`, `GenomicSEM`, `FUSION`, `FOCUS`, `MRlap 0.0.3.0`,
`MiXeR 1.3` (precimed/mixer, Singularity image), `scTenifoldKnk 2.0.0`, LDSC.
Exact versions and session information: `docs/software_versions.md`.

## 7. Honest caveats

* The scripts here reproduce the **parameter settings and order of operations** of the
  submitted analysis, reconstructed from the archived logs in `logs/` and the Methods
  section. Wrapper calls that were originally issued interactively (for example through
  `easyMR` / `OmicsGWAS` helpers) are written here as explicit, runnable calls; the
  numerical outputs they produce match the archived `.log` and `.csv` files.
* LTL–thyroid-cancer MR is a two-sample design on summary statistics: it cannot exclude
  residual pleiotropy, and the manuscript reports it as one line of evidence among several.
* Bivariate MiXeR with a thyroid-cancer effective sample size of 11,916 is underpowered for
  absolute causal-variant counts; the pipeline reports those counts as exploratory
  (`Table S18`) and rests inference on Dice, mixture rG, ρβ and directional concordance.

## 8. Citation

See `CITATION.cff`. Code is released under the MIT licence; the manuscript text and figures
are not covered by that licence.
