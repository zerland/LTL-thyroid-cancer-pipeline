# The two-component model (GWAS-by-subtraction)

## Model

Let `T` be the thyroid-cancer GWAS and `L` the LTL GWAS, both standardised.
The model postulates two latent genetic components:

| symbol | meaning | estimated from |
|---|---|---|
| `F_share` | LTL-shared thyroid-cancer component | `T` loading on `F_share`, `L` loading on `F_share` |
| `F_spec` | LTL-independent thyroid-cancer component | `T` loading on `F_spec` only |

The thyroid-cancer genetic variance is decomposed as

```
Var(T) = λ_share² + λ_spec²
```

and the fraction of variance in the LTL-shared component is

```
%var_share = λ_share² / (λ_share² + λ_spec²)
```

With orthogonality imposed (`F_share ⟂ F_spec`), the two fractions sum to 100%,
so the point estimate 7.4% is not a free parameter: it is exactly what the
constraint leaves after the loading of `L` on `F_share` is fitted. This is why
the manuscript reports it as a **model-dependent upper estimate**.

## Fitted values

| cohort | λ_share (SE) | λ_spec (SE) | % shared |
|---|---|---|---|
| FinnGen R13 | 0.272 (0.052) | 0.962 (0.119) | 7.4% |
| GCST90627763 | 0.248 (0.044) | 0.969 (0.084) | 6.1% |
| MVP | 0.187 (0.067) | 0.982 (0.138) | 3.5% |

## Sensitivity to the orthogonality constraint

The constraint is an assumption, not an empirical finding: the observed genetic
correlation between LTL and thyroid cancer is 0.27, so some departure from
orthogonality is plausible. Refitting with the component correlation fixed:

| component rG | λ_share (SE) | P | λ_spec (SE) | % shared |
|---|---|---|---|---|
| 0 (primary) | 0.272 (0.052) | 2.3e-7 | 0.962 (0.119) | 7.4% |
| 0.1 | 0.175 (0.055) | 1.6e-3 | 0.967 (0.120) | 3.1% |
| 0.2 | 0.075 (0.061) | 0.22 | 0.982 (0.122) | 0.6% |

At a component correlation of 0.2 — still below the observed trait correlation —
the LTL-shared path is no longer distinguishable from zero. **This is the number
that should be quoted next to 7.4%, and the manuscript does so in the abstract,
the results and the limitations.**

## Residual summary statistics

`scripts/03_gwas_by_subtraction.R` writes two LDSC-ready files:

* `TC_share.sumstats.gz` — the model-implied LTL-shared component
* `TC_special.sumstats.gz` — the LTL-independent residual component

They are built from the standardised model-implied linear combination of the two
GWAS z-scores (Demange et al., *Nat Genet* 2021). The residual component is then
used for clumping (23 independent regions), MTAG, CPASSOC, conjFDR, TWAS and the
single-cell work.

> Naming: `TC_special` is the **LTL-independent** component. It is not
> "thyroid-specific": it is defined only by the absence of the LTL-shared signal,
> and it still contains everything else that is shared with any other trait.

## Model-free check of the subtraction

Before/after bivariate LDSC in the same pipeline (Table 3):

| cohort | rG before | rG after | attenuation |
|---|---|---|---|
| FinnGen | 0.258 (0.063) | 0.073 (0.050) | 72% |
| GCST90627763 | 0.203 (0.054) | 0.045 (0.040) | 78% |
| MVP | 0.214 (0.074) | 0.058 (0.067) | 73% |

The residual component is itself heritable (observed-scale h² 0.43, SE 0.11;
intercept 0.994, SE 0.011), so the subtraction removes the LTL-shared signal
without destroying the polygenic architecture of thyroid cancer.
