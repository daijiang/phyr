# Predicted values of PGLMM

`pglmm_predicted_values` calculates the predicted values of Y. By
default, they are on the scale of the linear predictor (i.e. in the
transformed space of the link function, e.g. logit for binomial and log
for poisson models, for the families other than gaussian).

## Usage

``` r
pglmm_predicted_values(
  x,
  gaussian.pred = c("nearest_node", "tip_rm"),
  re.form = NULL,
  type = c("link", "response"),
  ...
)
```

## Arguments

- x:

  A fitted model with class communityPGLMM.

- gaussian.pred:

  When family is gaussian, which type of prediction to calculate? Option
  `nearest_node` (default) gives the fitted values conditional on the
  estimated random effects (i.e. Xb + Zu, with u from
  [`ranef()`](https://daijiang.github.io/phyr/reference/ranef.md)),
  which is the same as
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html) or
  [`predict()`](https://rdrr.io/r/stats/predict.html) of `lme4`. Option
  `tip_rm` gives leave-one-out predictions: each data point is removed,
  then predicted with the remaining ones (i.e. Xb plus the prediction of
  its residual given the residuals of all other data points). With
  `bayes = TRUE`, these are the posterior means given the other data
  points, computed from the fit without refitting it (which needs
  `posterior.sample = TRUE`, the default of
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md)). The
  other families have no `tip_rm` predictions: the argument is not used.
  They have no standard errors or intervals (`se.fit`, `interval`).

- re.form:

  (formula, `NULL`, or `NA`) specify which random effects to condition
  on when predicting. If `NULL`, include all random effects (i.e Xb +
  Zu); if `NA` or `~0`, include no random effects (i.e. Xb); a formula
  of some of the random terms (e.g. `~ (1 | site)`) includes these, as
  [`predict()`](https://rdrr.io/r/stats/predict.html).

- type:

  Whether the predicted values are on the scale of the linear predictor
  (`"link"`, default) or of the response (`"response"`: the mean of the
  response, the inverse link of the linear predictor, times \\1 - zi\\
  for the zero-inflated families).

- ...:

  Not used (nor is the argument `cpp` of older versions of phyr).

## Value

A data frame with column Y_hat (predicted values accounting for both
fixed and random terms, unless `re.form` is `NA` or `~0`).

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

# fitted values conditional on the estimates of random effects: Xb + Zu
head(pglmm_predicted_values(fit))
#>      Y_hat
#> 1 2.790252
#> 2 3.339394
#> 3 3.652541
#> 4 2.763022
#> 5 3.600350
#> 6 4.290181
# leave-one-out predictions
head(pglmm_predicted_values(fit, gaussian.pred = "tip_rm"))
#>      Y_hat
#> 1 2.941798
#> 2 3.357827
#> 3 3.416420
#> 4 2.913088
#> 5 3.795893
#> 6 3.708506
# without random effects: Xb
head(pglmm_predicted_values(fit, re.form = NA))
#>       Y_hat
#> 1 0.2832163
#> 2 0.8323579
#> 3 1.1455048
#> 4 0.2559861
#> 5 1.0933136
#> 6 1.7831444

# binomial model: scale of the linear predictor (logit) or of the response
dat$pa <- as.numeric(dat$freq > 0)
fit_pa <- pglmm(pa ~ shade + (1 | sp__) + (1 | site),
  data = dat, family = "binomial", cov_ranef = list(sp = phy)
)
#> boundary (singular) fit: the variances of 1|sp, 1|site are (close to) zero; see ?pglmm_is_singular
head(pglmm_predicted_values(fit_pa))
#>          Y_hat
#> 1 -0.622379784
#> 2 -0.202563097
#> 3  0.036836501
#> 4 -0.643197141
#> 5 -0.003063432
#> 6  0.524309597
head(pglmm_predicted_values(fit_pa, type = "response"))
#>       Y_hat
#> 1 0.3492404
#> 2 0.4495317
#> 3 0.5092081
#> 4 0.3445242
#> 5 0.4992341
#> 6 0.6281549
```
