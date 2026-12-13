# Software versions and reference data

## R

| package | version | used for |
|---|---|---|
| R | 4.2.2 | everything |
| GenomicSEM | ≥ 0.0.5 | two-component model |
| easyMR | — | MR wrapper used for instrument selection |
| TwoSampleMR | ≥ 0.5.6 | IVW, Egger, weighted median/mode |
| RadialMR | ≥ 1.0 | RAPS, radial outlier removal |
| MRPRESSO | ≥ 1.0 | outlier detection |
| MRlap | 0.0.3.0 | overlap / winner's-curse correction |
| FUSION | — | TWAS (via Rscript) |
| FOCUS | ≥ 0.6.9 | TWAS fine-mapping |
| coloc | ≥ 5.1 | colocalisation |
| scTenifoldKnk | 2.0.0 | virtual knockout |
| Seurat | ≥ 4.3 | single-cell handling |
| data.table, jsonlite, httr | current | plumbing |

Session information for the submitted run: see `env/R_sessionInfo.txt`.

## Command-line tools

| tool | version | used for |
|---|---|---|
| LDSC | 1.0.1 (python2) | h², rG, g_cov |
| MiXeR | 1.3 (`precimed/mixer` Singularity) | bivariate mixture |
| PLINK | 1.9 | clumping |
| GCTA / gsmr | 1.94 | GSMR + HEIDI |
| SMR | 1.3.1 | SMR + HEIDI |
| ImageMagick | 7.1.2 (RSVG 2.40) | SVG → PNG for figures |
| Singularity | 3.x | MiXeR container |

## Reference data

| resource | file | note |
|---|---|---|
| LD scores | `eur_w_ld_chr/` | 1000G EUR, HapMap3 |
| HapMap3 SNP list | `w_hm3.snplist` | LDSC / MRlap |
| 1000G phase 3 PLINK | `1000G.EUR.QC.@` | MiXeR, SMR, clumping |
| MiXeR SNP subsets | `1000G.EUR.QC.prune_maf0p05_rand2M_r2p8.repN.snps` | one per replicate |
| GTEx v8 | `GTEx_v8/{thyroid,whole_blood}` | TWAS weights, eQTL |
| eQTLGen | `cis-eQTLs_full_20180905.txt.gz` | TWAS, coloc |
| MSigDB | `h.all.v7.5.1.symbols.gmt` | gene-set tests |

None of these are committed to the repository: they are large, and the LD scores
and 1000G panel are best obtained from their original sources. See
`reference/README.md` for the expected directory layout and download commands.

## Determinism

* MiXeR replicate SNP lists are fixed files (`rep1 … rep20`), so the fits are
  reproducible given the same container.
* Permutation tests (conjFDR, gene-set tests) set `set.seed(2026)`.
* LDSC and MR are deterministic given the inputs.
