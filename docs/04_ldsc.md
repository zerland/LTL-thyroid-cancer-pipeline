# LDSC settings and the numbers they produce

## Command line

```
ldsc.py --rg TC.sumstats.gz,LTL.sumstats.gz \
        --ref-ld-chr eur_w_ld_chr/ --w-ld-chr eur_w_ld_chr/ \
        --intercept-h2 1 --intercept-gencov 1 \
        --print-coefficients --out ldsc/TC_LTL
```

* LD scores: 1000 Genomes European, HapMap3 SNPs (`eur_w_ld_chr`).
* `--intercept-h2 1 --intercept-gencov 1`: intercepts are estimated rather than
  constrained, so the reported rG is the unconstrained estimate. The
  cross-trait intercept is what limits the sample-overlap explanation.
* The MHC (chr6:25–35 Mb) is excluded from every rG comparison.
* The observed scale is reported; liability-scale conversion uses the case
  fractions in `config/datasets.tsv` and a population prevalence of 0.0085.

## Reference values (from `logs/TC_LTL_ldsc.log`)

| statistic | value |
|---|---|
| SNPs remaining, thyroid cancer | 1,159,127 |
| SNPs remaining, LTL | 1,116,026 |
| h² thyroid cancer (observed) | 0.343 (0.078) |
| mean χ² thyroid cancer | 1.105 |
| λGC thyroid cancer | 1.081 |
| h² LTL (observed) | 0.057 (0.006) |
| mean χ² LTL | 1.590 |
| λGC LTL | 1.254 |
| cross-trait intercept | −0.010 (0.006) |
| genetic covariance | 0.038 (0.008), P = 1.7e-6 |
| h² liability scale, thyroid cancer | 0.182 (0.042) |

The small, non-significant cross-trait intercept is the basis for saying that the
0.27 correlation is not an artefact of sample overlap between FinnGen and UK
Biobank — but the partially overlapping meta-analysis does share participants, so
the same cannot be claimed for GCST90627763 (see `docs/04_mr_overlap.md`).

## Sanity checks

* `mean χ²` for LTL of 1.59 with λGC 1.25 is expected for a highly polygenic
  trait at this sample size; it is not inflation.
* `ratio` (intercept − 1)/(mean χ² − 1) is 0.20 for thyroid cancer and 0.04 for
  LTL, both far from the 0.5 that would suggest confounding.
* If the thyroid-cancer h² differs from 0.343 by more than 0.02 when re-running,
  check the munge step: a different dbSNP build or a missing `--N-col` will
  change the SNP count and therefore the estimate.
