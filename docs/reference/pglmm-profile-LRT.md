# Testing statistical significance of random effect

`pglmm_profile_LRT` tests statistical significance of one or more random
terms (e.g. the phylogenetic term) of a model fitted with
`bayes = FALSE`, with a likelihood ratio test of their variances.

## Usage

``` r
pglmm_profile_LRT(x, re.number, cpp = TRUE)
```

## Arguments

- x:

  A fitted model with class communityPGLMM with `bayes = FALSE`.

- re.number:

  Which random term to test: positions in `x$ss` (the standard
  deviations of the random terms, in the order of the fit). Can be a
  vector with length \>1.

- cpp:

  Whether to use C++ function for optim. Default is TRUE. Only used by
  the dense code (`sparse = FALSE`, which is the default only for models
  that the sparse code does not support, see `sparse`); ignored if
  `bayes = TRUE`, `sparse = TRUE` or `method = "Laplace"` (and thus for
  the families other than gaussian, binomial and poisson): these models
  are fitted with R code, with the sparse Cholesky factorizations of the
  Matrix package (CHOLMOD).

## Value

A list with the likelihood ratio statistic `LR` (twice the difference of
the log-likelihoods), its degrees of freedom `df`, the p-value `Pr`, and
`method`: `"profile"` (the other parameters estimated again) or
`"conditional"`.

## Details

For models fitted with `sparse = TRUE` (gaussian) or
`method = "Laplace"`, it is a likelihood ratio test: the variances of
the terms `re.number` are set to zero and the other parameters are
estimated again (as for the profile likelihood intervals of
[`confint.communityPGLMM()`](https://daijiang.github.io/phyr/reference/confint.communityPGLMM.md)).
For the other models, the p-values are conditional on the estimates of
the other parameters (which are not estimated again), in contrast to a
standard likelihood ratio test: with other random terms that could take
up the variance tested, this test is anticonservative, and a warning is
given (compare the models fitted with and without the term with
[`anova()`](https://rdrr.io/r/stats/anova.html), or use
[`pglmm_boot_LRT()`](https://daijiang.github.io/phyr/reference/pglmm_boot_LRT.md)).
As a variance of zero is at the boundary of its range, the p-value is
that of a mixture of chi-square distributions with 0 to
`length(re.number)` degrees of freedom, with binomial weights (for one
term, half the p-value of the chi-square test with one degree of
freedom); a statistic of 0 gives a p-value of 1. For several terms,
these weights assume that the variances are estimated about
independently of each other: with terms that share information (e.g.
nested groups, or a phylogenetic term and its non-phylogenetic partner),
the weights differ (e.g. 0.40 instead of 0.25 for a statistic of 0 with
two terms), and the p-value is approximate;
[`pglmm_boot_LRT()`](https://daijiang.github.io/phyr/reference/pglmm_boot_LRT.md)
does not need them. The correlation of an intercept and a slope,
`(1 + x | sp)`, is not defined when one of the two variances is zero,
and is tested with it: one more degree of freedom (for one term, the
mixture of 1 and 2 degrees of freedom of Stram and Lee 1994). The test
of both the intercept and the slope together is conservative (about 1%
of rejections at the 5% level in simulations).

For the families other than gaussian, fitted with `method = "Laplace"`
(the default), the log-likelihoods are the Laplace approximations of the
(restricted) marginal log-likelihood (for `REML = FALSE`, with the fixed
effects at their estimates; for `REML = TRUE`, integrated out).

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
# test of the phylogenetic term 1|sp__ (the second random term)
names(fit$ss)
#> [1] "1|sp"     "1|sp__"   "1|site"   "residual"
pglmm_profile_LRT(fit, re.number = 2)
#> $LR
#> [1] 3.774403e-11
#> 
#> $df
#> [1] 1
#> 
#> $Pr
#> [1] 1
#> 
#> $method
#> [1] "profile"
#> 
```
