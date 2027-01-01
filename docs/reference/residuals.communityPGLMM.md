# Residuals of communityPGLMM objects

Getting different types of residuals for communityPGLMM objects. The
residuals are conditional on the estimated random effects, i.e. the
observed values minus the fitted values (see
[`fitted.communityPGLMM()`](https://daijiang.github.io/phyr/reference/fitted.communityPGLMM.md)).

## Usage

``` r
# S3 method for class 'communityPGLMM'
residuals(
  object,
  type = if (object$family == "gaussian") "response" else "deviance",
  scaled = FALSE,
  ...
)
```

## Arguments

- object:

  A fitted model with class communityPGLMM.

- type:

  Type of residuals:

  - `"response"` (the default for gaussian models): the observed values
    minus the fitted values.

  - `"deviance"` (the default for the other families): the signed square
    roots of the contributions to the deviance (not for gaussian
    models), positive for observations above their means (for
    zero-inflated models, above the mean of the count distribution; for
    beta and ordered beta models, when a larger linear predictor would
    fit the observation better).

  - `"pearson"`: the response residuals divided by the standard
    deviation given by the variance function of the family, times the
    square root of the prior weights (as
    [`stats::glm()`](https://rdrr.io/r/stats/glm.html) and `lme4`): with
    the estimated `theta` of negative binomial models, `phi` of beta and
    beta-binomial models and `zi` of zero-inflated models, but without
    the dispersion of Gamma models. For gaussian models, the response
    residuals times the square root of the prior weights (as `lme4`).
    The sum of their squares divided by the residual degrees of freedom
    is the usual check of overdispersion.

  - `"working"`: the residuals on the scale of the linear predictor,
    \\(y - \mu) / (d\mu / d\eta)\\ (not for zero-inflated families).

  For binomial models with more than one trial, the response is the
  proportion of successes.

- scaled:

  For gaussian models, divide the response and Pearson residuals by the
  residual standard deviation of each observation (\\\sqrt{s2resid /
  w}\\ with prior weights \\w\\), so that both are standardized
  residuals.

- ...:

  Additional arguments, ignored for method compatibility.

## Value

A vector of residuals.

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

# observed values minus fitted values (conditional on random effects)
head(residuals(fit))
#>          1          2          3          4          5          6 
#> -2.7902525 -0.3393941  4.3474590 -2.7630223 -3.6003499 10.7098193 
all.equal(residuals(fit), dat$freq - fitted(fit))
#> [1] TRUE
# divided by the residual standard deviation
head(residuals(fit, scaled = TRUE))
#>          1          2          3          4          5          6 
#> -1.5453578 -0.1879706  2.4078034 -1.5302766 -1.9940233  5.9315429 

# binomial model: deviance (default) or response residuals
dat$pa <- as.numeric(dat$freq > 0)
fit_pa <- pglmm(pa ~ shade + (1 | sp__) + (1 | site),
  data = dat, family = "binomial", cov_ranef = list(sp = phy)
)
#> boundary (singular) fit: the variances of 1|sp, 1|site are (close to) zero; see ?pglmm_is_singular
head(residuals(fit_pa))
#>          1          2          3          4          5          6 
#> -0.9269466  1.2645544  1.1618077 -0.9191233 -1.1761094  0.9643323 
head(residuals(fit_pa, type = "response"))
#>          1          2          3          4          5          6 
#> -0.3492404  0.5504683  0.4907919 -0.3445242 -0.4992341  0.3718451 

# poisson model: a check of overdispersion with the Pearson residuals
fit_p <- pglmm(freq ~ shade + (1 | sp__) + (1 | site),
  data = dat, family = "poisson", cov_ranef = list(sp = phy)
)
#> We add an observation-level random term '1|obs' for poisson and binomial data.
#> boundary (singular) fit: the variances of 1|sp__, 1|site are (close to) zero; see ?pglmm_is_singular
sum(residuals(fit_p, type = "pearson")^2) / df.residual(fit_p)
#> [1] 0.1504429
```
