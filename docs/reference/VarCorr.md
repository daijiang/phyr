# Extract variances of random terms

Extract the variances of random terms

## Usage

``` r
# S3 method for class 'communityPGLMM'
VarCorr(x, sigma = 1, ...)
```

## Arguments

- x:

  A fitted model with class communityPGLMM.

- sigma:

  Ignored.

- ...:

  Ignored.

## Value

A data frame with one row for each random term (and the residual for
gaussian models), with columns `Variance` and `Std.Dev`, and for
`bayes = TRUE`, `lower.CI` and `upper.CI` (95% credible interval of the
variance). With correlated random intercepts and slopes, `(1 + x | sp)`,
the column `Corr` has the correlation of each slope with its intercept
(`NA` for the other terms, and when one of the two variances is zero).
The dispersion parameters of the other families are not included (see
`theta`, `shape`, `phi` and `zi` of the fitted model, and
[`sigma.communityPGLMM()`](https://daijiang.github.io/phyr/reference/sigma.communityPGLMM.md)).

## Details

Extract the estimated variances (and standard deviations) of the random
terms from a fitted model. For Bayesian models, the credible intervals
of the variances are also returned. Use
[`ranef()`](https://daijiang.github.io/phyr/reference/ranef.md) to get
the estimates for each level of the random terms.

Before version 1.5.0, this table was returned by
[`ranef()`](https://daijiang.github.io/phyr/reference/ranef.md).

The variances are the elements `s2r`, `s2n` and `s2resid` of the fitted
model. The variance of a term with a covariance matrix (e.g. a
phylogenetic term such as `1|sp__`) is on the scale of that matrix after
its standardization (`standardize_cov` of
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md)). With
the default, `standardize_cov = "diag"`, the matrix has a mean diagonal
of one (for an ultrametric phylogeny, it is its correlation matrix), so
the variance is that of an average level: it can be compared directly
with the variances of terms without a covariance matrix (e.g. `1|sp`),
with the residual variance, and with the variances reported by software
given a phylogenetic correlation matrix (e.g. glmmTMB, brms, MCMCglmm).
With `standardize_cov = "det"` (the default before phyr 1.9.7) or
`"none"`, it is not: multiply the variances by `scale_factors` of the
fitted model first (see "Extracting the variances of random terms" in
the Details of
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md)).

## See also

[`ranef()`](https://daijiang.github.io/phyr/reference/ranef.md) for the
estimates of each level of the random terms.

## Examples

``` r
# community data: abundance of each species at each site
dat <- data.frame(
  site = rep(rownames(comm_a), times = ncol(comm_a)),
  sp = rep(colnames(comm_a), each = nrow(comm_a)),
  freq = unlist(comm_a, use.names = FALSE)
)
dat$shade <- envi$shade[match(dat$site, envi$site)]
phy <- ape::keep.tip(phylotree, unique(dat$sp))
fit <- pglmm(freq ~ shade + (1 | sp__) + (1 | site),
  data = dat, cov_ranef = list(sp = phy)
)
#> boundary (singular) fit: the variances of 1|sp__, 1|site are (close to) zero; see ?pglmm_is_singular

v <- VarCorr(fit)
v
#>           Variance   Std.Dev
#> 1|sp     0.7389079 0.8595975
#> 1|sp__   0.0000000 0.0000000
#> 1|site   0.0000000 0.0000000
#> residual 3.2600851 1.8055706
# proportion of the variance among species that is phylogenetic
v_sp <- v[c("1|sp", "1|sp__"), "Variance"]
v_sp[2] / sum(v_sp)
#> [1] 0
# with standardize_cov = "det" (the default before phyr 1.9.7), the variance
# of 1|sp__ is on another scale: multiply it by its scale factor first
fit_det <- update(fit, standardize_cov = "det")
#> boundary (singular) fit: the variances of 1|sp__, 1|site are (close to) zero; see ?pglmm_is_singular
fit_det$scale_factors
#>     1|sp   1|sp__   1|site 
#> 1.000000 1.513857 1.000000 
VarCorr(fit_det)[c("1|sp", "1|sp__"), "Variance"] * fit_det$scale_factors[c("1|sp", "1|sp__")]
#>      1|sp    1|sp__ 
#> 0.7389079 0.0000000 
```
