# Bivariate MiXeR

## What the model fits

Bivariate causal mixture modelling (Frei et al., *Nat Commun* 2019) assumes that
the effect size of variant *i* on each trait is drawn from a four-component
mixture:

| component | proportion | meaning |
|---|---|---|
| null | π₀ | no effect on either trait |
| LTL-specific | π₁ | non-zero effect on LTL only |
| thyroid-cancer-specific | π₂ | non-zero effect on thyroid cancer only |
| shared | π₁₂ | non-zero effect on both |

Each non-null component has its own effect-size variance (σ²_beta). The
probability that a shared variant has the same sign in both traits is a separate
parameter (directional concordance), and the correlation of shared effects is
ρβ.

## Reported quantities (Table 4)

| quantity | estimate (SD over 20 replicates) |
|---|---|
| Dice coefficient (polygenic overlap) | 0.34 (0.03) |
| genetic correlation from the mixture, rG | 0.276 (0.020) |
| shared effect-size correlation, ρβ | 0.70 (0.07) |
| directional concordance | 0.75 (0.03) |
| effect-size correlation outside the shared component, ρ₀ | 0.002 (0.002) |
| ΔAIC, full vs most parsimonious model | 25.3 |
| ΔBIC, full vs most parsimonious model | 15.7 |

The mixture rG (0.276) reproduces the LDSC estimate (0.272). Note that the
**shared class is broad on the thyroid-cancer side**: because the thyroid-cancer
GWAS has a small effective sample size, the variants that reach detectability are
those with the largest effects, and those are preferentially the shared ones.

## Why the absolute variant counts are exploratory

Bivariate MiXeR needs an effective sample size of roughly 100,000, and h² above
0.06, for stable estimation of component-specific variant numbers. Here the
thyroid-cancer effective N is **11,916** (3,003 cases / 372,159 controls). The
fitted counts (≈1,153 LTL, ≈353 thyroid cancer, ≈254 shared) are therefore
reported in Table S18 only, and inference rests on the scale-free quantities
(Dice, rG, ρβ, concordance).

A second caveat: the number of variants that explain 90% of heritability
(`nc@p9`) is in thousands, while the Venn labels in the figure are in millions;
the pipeline never mixes the two conventions.

## Replicates and convergence

Twenty independent optimisation runs are executed per model (fit1 for each trait,
then fit2 jointly). `mixer_figures.py combine` summarises them as mean ± SD; the
log-likelihood profile in panel (d) shows a single well-defined minimum, and the
ΔAIC/ΔBIC values above are the model-selection diagnostics for the full model
against the most parsimonious alternative.

## Practical notes

* fit2 must be initialised from the univariate fits (`--trait1-params-file`,
  `--trait2-params-file`); running it cold slows convergence and occasionally
  lands in a local optimum.
* `--extract` must use the matching replicate SNP list
  (`...repN.snps`), otherwise the replicates are not comparable.
* `kmax 20000` and `diffevo-fast-repeats 20` are the settings used for the
  submitted run; `--downsample-factor 50` keeps memory bounded on 9.99 M variants.
