# Workflow overview

Nine analysis stages turn three public summary-statistics resources into the
decomposition reported in the manuscript. Each stage is independent of the later
ones except through files on disk, so any stage can be re-run in isolation.

```
                    ┌────────────────────────────────────────────┐
                    │  public summary statistics (stage 00)      │
                    │  LTL · FinnGen TC · GCST90627763 · MVP     │
                    └───────────────────┬────────────────────────┘
                                        │  harmonised LDSC-ready files
              ┌─────────────────────────┼──────────────────────────┐
              │                         │                          │
     ┌────────▼────────┐      ┌─────────▼─────────┐      ┌─────────▼─────────┐
     │ 01 LDSC         │      │ 03 MiXeR univar.  │      │ 06-08 MR, MRlap   │
     │ h2, rG, g_cov   │      │ per-trait fits    │      │ causal estimates   │
     └────────┬────────┘      └─────────┬─────────┘      └───────────────────┘
              │                         │
     ┌────────▼────────┐      ┌─────────▼─────────┐
     │ 02 genomic SEM  │      │ 04 MiXeR bivar.   │
     │ orthogonal +    │      │ Dice, rG, rho_beta│
     │ rG 0.1 / 0.2    │      └─────────┬─────────┘
     └────────┬────────┘                │
              │  TC_share, TC_special   │ 05 figures
              │                         │
   ┌──────────┼───────────┬─────────────┴────────────┬──────────────────┐
   │          │           │                          │                  │
┌──▼───┐ ┌────▼─────┐ ┌───▼────┐            ┌────────▼──────┐  ┌────────▼──────┐
│09 LCV│ │10 MTAG   │ │11 conj │            │12-15 TWAS     │  │16 virtual KO  │
│      │ │  CPASSOC │ │  FDR   │            │FUSION/FOCUS   │  │scTenifoldKnk  │
└──────┘ └──────────┘ └────────┘            │coloc, SMR     │  └───────────────┘
                                            └───────────────┘
```

## Why this order

1. **LDSC first** — the genetic covariance matrix produced by `ldsc()` is the input
   to the two-component model, and the cross-trait intercept tells us how much of
   the correlation could be sample overlap.
2. **The decomposition second** — everything downstream is either about the
   LTL-shared component (MR, MiXeR, LCV) or about the LTL-independent component
   (MTAG, CPASSOC, TWAS, colocalisation, SMR, virtual knockout).
3. **MiXeR in parallel with the decomposition** — it answers the same question as
   the two-component model (how much overlap), but at variant level and without
   the orthogonality constraint. That is exactly why it is used as a check on the
   7.4% figure.
4. **Locus-level work last** — it needs the residual summary statistics and the
   instrument sets, both of which come out of stages 02 and 06-08.

## What each stage contributes to the manuscript

| Stage | Tables | Figures | Text |
|---|---|---|---|
| 00 | — | — | Methods, data sources |
| 01 | Table 1 | — | h2, rG, intercepts |
| 02 | Table 1, Table 2 | Figure 2 | orthogonal paths, 7.4% → 0.6% |
| 03-05 | Table 4 | Figure 4 | Dice 0.34, rG 0.28, ρβ 0.70, 75% |
| 06-08 | Table 5, Table S19 | — | OR 1.89-2.37, overlap correction |
| 09 | Table S17 | — | GCP 0.789 / 0.677 / 0.383 |
| 10-11 | Tables S7-S10 | Figure 5 | shared-signal loci |
| 12-15 | Table 6, Table S3, S5 | Figure 5 / S1 | SDCCAG8, HAAB6, MBIP |
| 16 | Table S6 | Figure 6 | perturbation Z, gene sets |
| 17 | Tables S4, S11-S15 | Figures 1, 3 | 23 regions, annotation |

## Reproducibility contract

* Every script writes only to `$WORK` or `$RES` and never edits an input file.
* Existing outputs are skipped unless `FORCE=1`; this makes re-running the whole
  workflow idempotent.
* Random seeds are fixed where sampling is involved (permutation tests, MiXeR
  replicate extraction is fixed by the `repN` file names).
* The archived logs in `logs/` are the reference values for the sanity checks in
  `results/README.md`.
