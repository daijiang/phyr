# Extract group-level estimates of random effects

Extract group-level estimates of random effects

## Usage

``` r
# S3 method for class 'communityPGLMM'
ranef(object, condVar = FALSE, ...)

# S3 method for class 'ranef.pglmm'
print(x, n = 10L, ...)

# S3 method for class 'ranef.pglmm'
as.data.frame(x, row.names = NULL, optional = FALSE, ...)
```

## Arguments

- object:

  A fitted model with class communityPGLMM.

- condVar:

  Whether to also return the standard errors of the estimates (column
  `se`). With `TRUE`, they include the uncertainty of the estimated
  fixed effects and variances of the random terms, as those of
  `glmmTMB::ranef(condVar = TRUE)`; with `"given"`, they are the
  conditional standard deviations given these estimates, as in `lme4`,
  which are smaller. Only used when `bayes = FALSE`. This needs more
  computation than the estimates themselves for large data sets. Default
  is `FALSE`.

- ...:

  Ignored.

- x:

  Output of `ranef()`.

- n:

  Number of rows to print for each random term.

- row.names, optional:

  Ignored (for compatibility with the generic).

## Value

A named list (of class `ranef.pglmm`) with one data frame for each
random term, in the same order as the random terms of the model. Each
data frame has one row per level, with one or two columns to identify
the level (named after the grouping variables), and a column `estimate`.
For `bayes = FALSE` and `condVar = TRUE`, there is also a column `se`.
For `bayes = TRUE`, there are also columns `sd`, `lower` and `upper`
(posterior standard deviation and 95% credible interval).
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) gives
them in one data frame (see Details).

## Details

Extract the estimates of each level of each random term (e.g. one value
per species for `(1 | sp)`) from a fitted model, similar to
[`lme4::ranef()`](https://rdrr.io/pkg/nlme/man/random.effects.html). To
get the variances of the random terms, use
[`VarCorr()`](https://daijiang.github.io/phyr/reference/VarCorr.md).

For models fitted by maximum likelihood (`bayes = FALSE`), the estimates
are the conditional modes (BLUPs) of the random effects given the data
and the estimated parameters, \\\hat{u}\_k = \sigma_k^2 C_k Z_k' V^{-1}
(y - X\beta)\\. For binomial and poisson models fitted with
`method = "PQL"`, they are the conditional modes of the penalized
quasi-likelihood (PQL) fit, calculated with the working response; they
will be close to, but not the same as, the estimates from models fitted
with a Laplace approximation (e.g.
[`lme4::glmer()`](https://rdrr.io/pkg/lme4/man/glmer.html),
[`glmmTMB::glmmTMB()`](https://rdrr.io/pkg/glmmTMB/man/glmmTMB.html)).
With `method = "Laplace"`, they are the conditional modes of the Laplace
approximation (the same as those of `glmer()` and `glmmTMB()`), and
their conditional standard deviations are from its Hessian. For Bayesian
models (`bayes = TRUE`), the estimates are summaries of the posterior
marginal distributions of the latent random effects.

All estimates are on the scale of the linear predictor. They do not
depend on the standardization of the covariance matrices
(`standardize_cov` of
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md)),
because the estimated variance of the random term absorbs it.

A phylogenetic term such as `(1 | sp__)` is fitted as two random terms
(see [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md)): a
non-phylogenetic one (`1|sp`) and a phylogenetic one (`1|sp__`). They
are reported separately; their sum is the total effect of a species.

Nested terms such as `(1 | sp__@site)` have one value for every
combination of the two grouping variables that was observed in the data.
Only the levels that appear in the data have an estimate (e.g. not the
species that are in the phylogeny but not in the data). Note that the
levels are in the order of their first appearance in the data, not
sorted alphabetically as in `lme4`.

[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) of the
output of `ranef()` gives one long data frame for all the random terms,
as [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) of
[`lme4::ranef()`](https://rdrr.io/pkg/nlme/man/random.effects.html),
with the columns `component` (the name of the random term, as in
`names(ranef(fit))`, e.g. `"1|sp__"`), `grpvar` (its grouping variables,
e.g. `"sp__"`, `"sp"` or `"sp__@site"`, so that the phylogenetic and
non-phylogenetic terms of a species can be told apart), `term` (the
covariate of the term: `"(Intercept)"`, or e.g. `"x"` for
`(0 + x | sp)`; `NA` for `random.effects` lists), `grp` (the level, with
the levels of the two grouping variables of nested terms joined by
`":"`, e.g. `"t1:s1"`, as in `lme4`), `condval` (the estimate) and, when
available, `condsd` (the conditional standard deviation of
`condVar = TRUE`, or the posterior standard deviation of
`bayes = TRUE`); for `bayes = TRUE`, also `lower` and `upper` (95%
credible interval).

## See also

[`VarCorr()`](https://daijiang.github.io/phyr/reference/VarCorr.md) for
the variances of random terms.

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

# one data frame for each random term; (1 | sp__) is fitted as two terms
re <- ranef(fit)
names(re)
#> [1] "1|sp"   "1|sp__" "1|site"
re
#> $`1|sp`
#>                           sp   estimate
#> 1                Acer_rubrum  2.5070362
#> 2       Achillea_millefolium -0.3262581
#> 3            Amelanchier_spp -0.1202004
#> 4        Andropogon_gerardii -0.3777726
#> 5       Anemone_quinquefolia -0.4292870
#> 6  Apocynum_androsaemifolium  0.4464585
#> 7       Aquilegia_canadensis -0.5323159
#> 8          Aralia_nudicaulis  0.6010018
#> 9          Betula_papyrifera -0.4808015
#> 10      Chimaphila_umbellata -0.5838304
#> # ... 5 more rows
#> 
#> $`1|sp__`
#>                           sp estimate
#> 1                Acer_rubrum        0
#> 2       Achillea_millefolium        0
#> 3            Amelanchier_spp        0
#> 4        Andropogon_gerardii        0
#> 5       Anemone_quinquefolia        0
#> 6  Apocynum_androsaemifolium        0
#> 7       Aquilegia_canadensis        0
#> 8          Aralia_nudicaulis        0
#> 9          Betula_papyrifera        0
#> 10      Chimaphila_umbellata        0
#> # ... 5 more rows
#> 
#> $`1|site`
#>     site estimate
#> 1  s3293        0
#> 2  s3294        0
#> 3  s3295        0
#> 4  s3296        0
#> 5  s3297        0
#> 6  s3299        0
#> 7  s3300        0
#> 8  s3301        0
#> 9  s3302        0
#> 10 s3303        0
#> # ... 5 more rows
#> 
head(re[["1|sp__"]])
#>                          sp estimate
#> 1               Acer_rubrum        0
#> 2      Achillea_millefolium        0
#> 3           Amelanchier_spp        0
#> 4       Andropogon_gerardii        0
#> 5      Anemone_quinquefolia        0
#> 6 Apocynum_androsaemifolium        0

# total effect of each species: non-phylogenetic plus phylogenetic
data.frame(
  sp = re[["1|sp"]]$sp,
  estimate = re[["1|sp"]]$estimate + re[["1|sp__"]]$estimate
)
#>                           sp    estimate
#> 1                Acer_rubrum  2.50703623
#> 2       Achillea_millefolium -0.32625814
#> 3            Amelanchier_spp -0.12020037
#> 4        Andropogon_gerardii -0.37777258
#> 5       Anemone_quinquefolia -0.42928703
#> 6  Apocynum_androsaemifolium  0.44645851
#> 7       Aquilegia_canadensis -0.53231591
#> 8          Aralia_nudicaulis  0.60100184
#> 9          Betula_papyrifera -0.48080147
#> 10      Chimaphila_umbellata -0.58383035
#> 11        Clintonia_borealis -0.17171481
#> 12        Comandra_umbellata -0.58383035
#> 13       Comptonia_peregrina  0.18888629
#> 14         Cornus_canadensis -0.06868592
#> 15         Corylus_americana -0.06868592

# with conditional standard deviations of the estimates
head(ranef(fit, condVar = TRUE)[["1|sp__"]])
#>                          sp estimate se
#> 1               Acer_rubrum        0  0
#> 2      Achillea_millefolium        0  0
#> 3           Amelanchier_spp        0  0
#> 4       Andropogon_gerardii        0  0
#> 5      Anemone_quinquefolia        0  0
#> 6 Apocynum_androsaemifolium        0  0

# variances of the random terms
VarCorr(fit)
#>           Variance   Std.Dev
#> 1|sp     0.7389079 0.8595975
#> 1|sp__   0.0000000 0.0000000
#> 1|site   0.0000000 0.0000000
#> residual 3.2600851 1.8055706

# all the random terms in one data frame, as lme4
head(as.data.frame(ranef(fit, condVar = TRUE)))
#>   component grpvar        term                       grp    condval    condsd
#> 1      1|sp     sp (Intercept)               Acer_rubrum  2.5070362 0.5326232
#> 2      1|sp     sp (Intercept)      Achillea_millefolium -0.3262581 0.4553257
#> 3      1|sp     sp (Intercept)           Amelanchier_spp -0.1202004 0.4540754
#> 4      1|sp     sp (Intercept)       Andropogon_gerardii -0.3777726 0.4558176
#> 5      1|sp     sp (Intercept)      Anemone_quinquefolia -0.4292870 0.4563810
#> 6      1|sp     sp (Intercept) Apocynum_androsaemifolium  0.4464585 0.4565845
```
