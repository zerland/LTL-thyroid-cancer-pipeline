# Expected results (sanity checks)

The scripts write small summary tables here. These are the values the manuscript
reports; if a re-run differs materially from them, something upstream changed.

| file | produced by | check |
|---|---|---|
| `table1_ldsc_raw.tsv` | 01 | h² TC 0.343 (0.078), h² LTL 0.057 (0.006), rG 0.272 (0.057) |
| `table1_component_paths.tsv` | 02 | λ_share 0.272, λ_spec 0.962, 7.4% / 92.6% |
| `table2_rg_sensitivity.tsv` | 02 | 7.4% → 3.1% → 0.6%; P 2.3e-7 → 1.6e-3 → 0.22 |
| `table4_mixer_bivariate.tsv` | 04 | Dice 0.34 (0.03), rG 0.276 (0.020), ρβ 0.70 (0.07), concordance 0.75 (0.03) |
| `tableS17_lcv.tsv` | 09 | GCP 0.789 / 0.677 / 0.383 |
| `tableS5_coloc.tsv` | 14 | SDCCAG8 PP4 0.99, HAUS6 0.85, SLC35E4 0.29 |
| `tableS5_smr.tsv` | 15 | SDCCAG8, PPP1R3B, HAUS6 pass HEIDI |
| `tableS6_virtual_ko.tsv` | 16 | SDCCAG8 and HMGA2 perturbation Z at FDR < 0.05 |
| `tableS4_residual_regions.tsv` | 17 | 23 independent regions |
| `manuscript_constants.tsv` | 17 | every headline number in one place |

## Tolerances

* LDSC h² and rG should reproduce to within ±0.005 with the same inputs.
* MiXeR Dice and rG vary by roughly ±0.03 across replicate seeds; the SD over 20
  replicates is the reported uncertainty, not a re-run tolerance.
* FOCUS PIP is sensitive to the weight set; a different GTEx release will move
  MBIP and TCN2 substantially.

## What is *not* here

Full summary statistics, TWAS weight files and single-cell matrices are not
redistributed. The archived derived objects (locus lists, per-gene FUSION/FOCUS
outputs, MR tables) are on Zenodo — see `CITATION.cff` for the DOI placeholder.
