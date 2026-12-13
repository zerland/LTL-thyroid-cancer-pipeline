# MR, overlap correction and LCV

## Instrument construction

1. P < 5 × 10⁻⁸ in the LTL GWAS.
2. LD clumping: r² < 0.001 within 10,000 kb (PLINK, 1000G EUR).
3. GWAS Catalog screening: variants already reported for thyroid neoplasms are
   removed, so the instrument set does not include variants discovered *because*
   of their thyroid-cancer association.
4. Final instrument counts: **104 (FinnGen), 91 (GCST90627763), 111 (MVP)**.

The fixed GSMR set used for MRlap keeps 98 / 87 / 105 variants after the
seven-variant Catalog exclusion and the removal of `rs12637184` as a radial-MR
outlier.

## Estimators

| estimator | role |
|---|---|
| IVW (random effects) | primary estimate |
| MR-Egger | directional pleiotropy (intercept) |
| weighted median | robustness to up to 50% invalid instruments |
| weighted mode | robustness when the largest cluster is valid |
| RAPS | weak-instrument-robust, pleiotropy-tolerant |
| MR-PRESSO | outlier detection and correction |
| GSMR + HEIDI | joint model, HEIDI P > 0.05 required |

Reported IVW ORs per SD of genetically predicted LTL:

| outcome | OR (95% CI) | P |
|---|---|---|
| FinnGen | 1.89 (1.46–2.44) | 1.4e-6 |
| GCST90627763 | 2.11 (1.82–2.44) | 2.5e-23 |
| MVP | 2.37 (1.76–3.19) | 1.6e-8 |

Excluding TERT and the MHC gives 1.85, 2.10 and 2.37 — the estimate is not driven
by the telomere-maintenance locus alone.

## Overlap and winner's curse (MRlap)

MRlap corrects for (i) the correlation between the exposure and outcome samples
and (ii) the winner's curse in instrument selection. It is run twice: with the
default 500 kb pruning and with the fixed GSMR-retained set. **Overlap correction
strengthened rather than attenuated the association**, which is why the
discussion treats the MR estimate as a lower bound on the effect size rather than
the reverse.

Important limitation, stated in the manuscript: MRlap can correct for overlap in
well-defined cohorts, but it cannot remove the inflation that arises when the
same participants enter both the discovery and the replication GWAS through a
consortium. For GCST90627763 that inflation is not fully correctable — hence the
"consistency analysis, not independent replication" wording.

## LCV

`scripts/07_lcv.R` estimates the genetic causal proportion (GCP). GCP = 1 means the
correlation is fully explained by LTL acting on thyroid cancer; GCP = 0 means a
shared upstream factor.

| cohort | GCP (SE) | rG | interpretation |
|---|---|---|---|
| FinnGen | 0.789 (0.148) | 0.275 | partial causal component |
| GCST90627763 | 0.677 (0.210) | 0.212 | partial causal component |
| MVP | 0.383 (0.123) | 0.211 | wide interval, read with caution |

LCV assumes a linear causal model and cannot distinguish causation from a
perfectly correlated horizontal pleiotropic factor; it is reported alongside MR,
not instead of it.
