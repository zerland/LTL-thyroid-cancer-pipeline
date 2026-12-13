# TWAS, fine-mapping, colocalisation and SMR

## Expression weights

* FUSION cross-tissue sCCA models built from GTEx v8 **thyroid** and **whole
  blood** plus eQTLGen, restricted to the two pre-specified tissues.
* 112,995 gene–tissue pairs are tested per GWAS.

## Thresholds

| analysis | threshold | rationale |
|---|---|---|
| TWAS discovery | P < 4.4 × 10⁻⁷ | Bonferroni over 112,995 tests |
| S-PrediXcan, thyroid | P < 5.2 × 10⁻⁶ | Bonferroni over tissue-specific tests |
| S-PrediXcan, whole blood | P < 6.9 × 10⁻⁶ | idem |
| S-MultiXcan cross-tissue | P < 4.2 × 10⁻⁶ | idem |
| FOCUS PIP | ≥ 0.9 | credible set of one gene |
| coloc PP4 | ≥ 0.8 | shared causal variant |
| SMR HEIDI | P > 0.05 | no evidence of linkage |

"Highest-confidence" evidence requires all of: TWAS P < 4.4 × 10⁻⁷, FOCUS PIP
≥ 0.9, coloc PP4 ≥ 0.8, and replication of the TWAS signal in the partially
overlapping meta-analysis.

## The eight prioritised genes (Table 6)

| gene | sCCA | TWAS P | FOCUS PIP | coloc PP4 | status |
|---|---|---|---|---|---|
| SDCCAG8 | sCCA1 | 4.1e-8 | 0.97 | 0.99 | highest-confidence |
| PPP1R3B | sCCA2 | 2.1e-8 | 0.93 | 0.99 | provisional |
| HAUS6 | sCCA3 | 2.0e-8 | 1.00 | 0.85 | provisional |
| MBIP | sCCA3 | 4.1e-5 | 0.94 | 0.05 | suggestive |
| TCN2 | sCCA2 | 8.4e-7 | 0.97 | 0.001 | suggestive |
| NF2 | sCCA1 | 0.014 | 1.00 | 0.02 | suggestive |
| SLC35E4 | sCCA1 | 6.0e-6 | 0.92 | 0.29 | suggestive |
| CTA-984G1.5 | sCCA1 | 3.6e-5 | 1.00 | 0.03 | suggestive |

Only SDCCAG8 reaches highest-confidence status; the other seven are reported as
provisional or suggestive, which is what the manuscript text says.

## Practical notes

* The whole-blood model is missing for HAUS6, MBIP, NF2, SLC35E4 and CTA-984G1.5;
  the thyroid model is missing for PPP1R3B, NF2 and CTA-984G1.5. A dash in the
  table means "no model in that tissue", not "tested and not significant".
* S-MultiXcan reduces to the single-tissue result when only one tissue has a
  model, so it is not an independent line of evidence for those genes.
* coloc uses a ±500 kb cis window around the TSS and requires allele matching;
  genes with fewer than 50 shared SNPs are flagged rather than reported.
