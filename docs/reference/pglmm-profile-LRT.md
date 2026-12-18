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
freedom); a statistic of 0 gives a p-value of 1.

For the families other than gaussian, fitted with `method = "Laplace"`
(the default), the log-likelihoods are the Laplace approximations of the
(restricted) marginal log-likelihood (for `REML = FALSE`, with the fixed
effects at their estimates; for `REML = TRUE`, integrated out).
