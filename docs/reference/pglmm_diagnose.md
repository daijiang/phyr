# Check a fitted PGLMM for problems

Collects the checks of a fitted model in one table: the warnings that
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) gave
about the fit (also those missed or suppressed, e.g. in a loop over many
models), and other things worth knowing before interpreting the
estimates, each with the terms concerned and what can be done.

## Usage

``` r
pglmm_diagnose(x)

# S3 method for class 'pglmm_diagnose'
print(x, ...)
```

## Arguments

- x:

  A model fitted by
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) or
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md).

- ...:

  Not used.

## Value

A data frame of class `pglmm_diagnose`, with a row for each result and
the columns `check`, `status` (`"ok"`, `"note"` or `"warning"`), `terms`
(the terms or parameters concerned, separated by commas) and `message`.
Its [`print()`](https://rdrr.io/r/base/print.html) method shows the
warnings first, then the notes.

## Details

The checks (those that apply to the model):

- `"likelihood"`: whether the response has values that the distribution
  does not allow (numbers that are not whole as counts).

- `"convergence"`: whether the optimizer (or INLA) converged.

- `"approximation"`: whether the Laplace approximation can be trusted at
  the estimates.

- `"fixed effects"`: coefficients that the data do not determine, e.g.
  with complete separation, covariates that are nearly linear
  combinations of the others (a variance inflation factor over 100), and
  standard errors without the uncertainty of the variances.

- `"variances"`: variances or correlations at their limits (see
  [`pglmm_is_singular()`](https://daijiang.github.io/phyr/reference/pglmm_is_singular.md)),
  variances that are too large to be real, and grouping variables with
  few levels, whose variances maximum likelihood underestimates. With
  `bayes = TRUE`, variances whose posterior is about their prior.

- `"range and correlation"`: ranges or autocorrelations of spatial and
  temporal terms at their bounds.

- `"dispersion"`: dispersion parameters at a limit, and overdispersion
  that increases the variance of the observations by less than 1%, for
  which a simpler distribution may be enough.

- `"zero inflation"`: coefficients of `ziformula` that the data do not
  determine, and zero inflation estimated at zero.

For hurdle models, the fixed effects and the random terms are checked
with the positive values, which are the only ones that they describe,
and `ziformula` with all observations.

The warnings are those given by
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) about
the estimates of the model itself, not those of later functions (such as
[predict()](https://daijiang.github.io/phyr/reference/predict.communityPGLMM.md)
or tests), of the arguments, or of preliminary fits for initial values.
Models fitted by an earlier version of phyr do not have them: this is a
`"note"`, and the checks that need them are left out.

A `"warning"` means that estimates, standard errors or tests may be
wrong, and a `"note"`, something to know for a fit that is otherwise
fine. A table without warnings does not show that the model is right for
the data: compare the data with simulations of the model
([simulate()](https://daijiang.github.io/phyr/reference/simulate.communityPGLMM.md),
or residuals of the package DHARMa), as in
[`vignette("pglmm-choosing", package = "phyr")`](https://daijiang.github.io/phyr/articles/pglmm-choosing.md).

## See also

[`pglmm_is_singular()`](https://daijiang.github.io/phyr/reference/pglmm_is_singular.md),
[`residuals.communityPGLMM()`](https://daijiang.github.io/phyr/reference/residuals.communityPGLMM.md),
[`simulate.communityPGLMM()`](https://daijiang.github.io/phyr/reference/simulate.communityPGLMM.md)

## Examples

``` r
set.seed(1)
d <- data.frame(site = factor(rep(1:12, each = 10)), x = rnorm(120))
# the species is absent where x is negative
d$present <- as.integer(d$x > 0)
m <- suppressWarnings(pglmm(present ~ x + (1 | site), data = d, family = "binomial"))
#> boundary (singular) fit: the variance of 1|site is (close to) zero; see ?pglmm_is_singular
pglmm_diagnose(m)
#> Checks of the model present ~ x + (1 | site)
#> (binomial, bayes = FALSE)
#> 
#> WARNING, convergence:
#>   The optimizer (nlminb) did not converge: function evaluation limit reached
#>   without convergence (9). Estimates may be unreliable. Consider increasing
#>   maxit.
#> 
#> WARNING, fixed effects ((Intercept), x):
#>   The standard errors of the fixed effects (Intercept), x are huge or not
#>   available: the data may not determine them, e.g. with complete separation
#>   (a predictor, or a combination of them, predicts a response at its bound
#>   perfectly, as all zeros above a value of a covariate). Check the data and
#>   the fixed effects, or simplify the model.
#> 
#> Note, variances (1|site):
#>   The variance is estimated at (close to) zero: the data show little or no
#>   variation of this kind, and the fit without the term should be about the
#>   same (see ?pglmm_is_singular).
#> 
#> No problem found: approximation
#> 
#> (These checks are about the fit, not whether the model is right for the data: see ?pglmm_diagnose)
# the models with warnings among several ones
fits <- list(m = m, m0 = pglmm(present ~ 1 + (1 | site), data = d, family = "binomial"))
#> boundary (singular) fit: the variance of 1|site is (close to) zero; see ?pglmm_is_singular
sapply(fits, function(fit) any(pglmm_diagnose(fit)$status == "warning"))
#>     m    m0 
#>  TRUE FALSE 
```
