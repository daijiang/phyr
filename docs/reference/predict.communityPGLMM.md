# Predict Function for communityPGLMM Model Objects

Predicted values of a fitted model, for the data used to fit the model
or for new data.

## Usage

``` r
# S3 method for class 'communityPGLMM'
predict(
  object,
  newdata = NULL,
  re.form = NULL,
  type = c("link", "response", "conditional", "zprob", "zlink", "prob"),
  allow.new.levels = FALSE,
  se.fit = FALSE,
  interval = c("none", "confidence", "credible"),
  level = 0.95,
  cov_ranef = NULL,
  nsamp = 1000,
  na.action = stats::na.pass,
  ...
)
```

## Arguments

- object:

  A fitted model with class communityPGLMM.

- newdata:

  An optional data frame with the predictors (and the grouping variables
  of random terms, unless `re.form` is `NA` or `~0`) to predict with.
  The response is not needed. If `NULL` (default), predictions are for
  the data used to fit the model, see
  [`pglmm_predicted_values()`](https://daijiang.github.io/phyr/reference/pglmm-predicted-values.md).

- re.form:

  (formula, `NULL`, or `NA`) specify which random effects to condition
  on when predicting. If `NULL`, include all random effects (i.e Xb +
  Zu); if `NA` or `~0`, include no random effects (i.e. Xb); a formula
  with random terms (e.g. `~ (1 | sp__) + (1 | site)`, written as in the
  names of
  [`ranef()`](https://daijiang.github.io/phyr/reference/ranef.md))
  includes these terms only (not the observation-level term `1|obs`;
  without `se.fit` and `interval`).

- type:

  Whether the predicted values are on the scale of the linear predictor
  (`"link"`, default) or of the response (`"response"`: the mean of the
  response, the inverse link of the linear predictor, times \\1 - zi\\
  for the zero-inflated families). For zero-inflated models, as
  `glmmTMB`: `"conditional"`, the mean of the count (or binomial)
  distribution, without the zero inflation (the inverse link of the
  linear predictor; for ordered beta models, the mean of the beta
  distribution, i.e. of the responses between 0 and 1; for other models,
  the same as `"response"`), `"zprob"`, the probability of zero
  inflation `zi`, and `"zlink"`, its logit (these two do not depend on
  `re.form`). For ordinal models, `"response"` and `"conditional"` are
  the mean of the category numbers 1, 2, ..., and `"prob"` gives the
  probability of each category: a matrix with a named column for each
  category, or with `se.fit` or `interval`, a list of such matrices:
  `fit`, and `se.fit`, or `lower` and `upper`, or all of them.

- allow.new.levels:

  Whether to allow levels of grouping variables in `newdata` that were
  not in the data used to fit the model. If `TRUE`, their random effects
  are set to zero, unless they can be predicted from the phylogeny (see
  Details; zero also for missing levels, `NA`, as `lme4`); if `FALSE`
  (default), they give an error (and missing levels give `NA`). Only
  used with `newdata`.

- se.fit:

  Whether to return the standard errors of the predictions (for models
  fitted with `bayes = TRUE`, the posterior standard deviations, see
  Details). For models fitted with `bayes = FALSE`: without random
  effects (`re.form = NA`), they come from the covariance matrix of the
  fixed effects
  ([vcov()](https://daijiang.github.io/phyr/reference/vcov.communityPGLMM.md)).
  With the random effects (`re.form = NULL`, models fitted with the
  sparse code or `method = "Laplace"`), they are the standard errors of
  prediction of the fixed and random effects together (from the mixed
  model equations), with the uncertainty of the estimated variances and
  other parameters, as those of `glmmTMB`; a level of a random term
  without phylogeny that is not in the data, or is missing
  (`allow.new.levels = TRUE`), adds the variance of the term, as does a
  new site of `(1 | sp__@site)` for a species of the phylogeny, and
  other new levels give `NA`. With `type = "response"`, the standard
  errors are on the scale of the response (delta method; for
  zero-inflated models, they include the uncertainty of zi and its
  covariance with the fixed effects, as `glmmTMB`). With
  `newdata = NULL`, the predictions are those of the rows of the data
  used for the fit (the same as without `se.fit`, with the estimates of
  the observation-level term `1|obs` of binomial and poisson models),
  and the standard errors leave out the uncertainty of the estimates of
  `1|obs`.

- interval:

  `"confidence"` for confidence intervals of the predictions (on the
  scale of the linear predictor, transformed with `type = "response"`),
  from the standard errors of `se.fit` (for the mean of zero-inflated
  models, those of its logarithm, from its standard error). For models
  fitted with `bayes = TRUE`, credible intervals from samples of the
  posterior (see Details), also given by `"credible"` (only for these
  models).

- level:

  Confidence (or credible) level of the intervals.

- cov_ranef:

  A named list as `cov_ranef` of
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md), with
  phylogenies (or covariance matrices) that include species of `newdata`
  that are not in the data used to fit the model, to predict their
  random effects from the phylogeny (see Details). Not needed for
  species of the data (e.g. at new sites or in new combinations of
  nested terms): the phylogeny of the fit is used.

- nsamp:

  Number of samples of the posterior used for `se.fit` and `interval` of
  models fitted with `bayes = TRUE`.

- na.action:

  For `newdata`: what to do with its rows whose predictions are missing
  (missing values of the predictors), as
  [`predict()`](https://rdrr.io/r/stats/predict.html) of `lme4`:
  [na.pass](https://rdrr.io/r/stats/na.fail.html) (default) and
  [na.exclude](https://rdrr.io/r/stats/na.fail.html) keep them (`NA`),
  [na.omit](https://rdrr.io/r/stats/na.fail.html) drops them,
  [na.fail](https://rdrr.io/r/stats/na.fail.html) gives an error.

- ...:

  Additional arguments passed to
  [`pglmm_predicted_values()`](https://daijiang.github.io/phyr/reference/pglmm-predicted-values.md)
  when `newdata` is `NULL`, e.g. `gaussian.pred`.

## Value

A matrix with one column (`Y_hat`) and one row for each row of the data
(or of `newdata`), with the columns `lower` and `upper` with
`interval = "confidence"` (or `"credible"`). With `se.fit = TRUE`, a
list with this matrix (`fit`) and the standard errors (`se.fit`). Rows
of `newdata` with missing values in the variables needed have `NA`.

## Details

With `newdata`, the predicted values are the fixed part (Xb) calculated
with the predictors in `newdata`, plus (unless `re.form` is `NA` or
`~0`) the estimates of the random effects (see
[`ranef()`](https://daijiang.github.io/phyr/reference/ranef.md)) of the
levels of the grouping variables in `newdata`:

- For phylogenetic terms such as `(1 | sp__)`, the estimates of both the
  non-phylogenetic and the phylogenetic random terms are added.

- For random slopes such as `(0 + x | sp)`, the estimates are multiplied
  by the values of `x` in `newdata`.

- For nested terms such as `(1 | sp__@site)`, the estimates are those of
  the combinations of levels (e.g. of `sp` and `site`) in `newdata`.

- Levels (or combinations of levels for nested terms) that were not in
  the data used to fit the model have no estimate. They give an error,
  unless `allow.new.levels = TRUE`, in which case their random effects
  are set to zero (the predictions for them are then unconditional on
  these random terms), except the levels of phylogenetic terms that can
  be predicted from the phylogeny (next two points).

- Combinations of nested terms with one phylogeny, such as
  `(1 | sp__@site)`, that were not in the data (a species at a site
  where it was not observed) are predicted from the phylogeny used to
  fit the model, from the estimates of the other species at the same
  site.

- New species of phylogenetic terms (e.g. `(1 | sp__)` and
  `(1 | sp__@site)`) are predicted from the phylogeny when `cov_ranef`
  gives a phylogeny (or covariance matrix) that includes them (the fit
  only keeps the species of its data): their random effects are the best
  linear unbiased predictions from the estimates of the species of the
  data, \\u_s = C\_{sS} C\_{SS}^{-1} u_S\\, with \\S\\ the species of
  the data (at the same site for `(1 | sp__@site)`), and their standard
  errors (`se.fit`) include the variance of \\u_s\\ given \\u_S\\. The
  non-phylogenetic term `(1 | sp)` of a new species still needs
  `allow.new.levels = TRUE`.

- The observation-level random term (`1|obs`), which is added by default
  for poisson and binomial (with more than one trial) models, is always
  set to zero, as the rows of `newdata` are treated as new observations.
  As a result, for these models, predictions with `newdata` being the
  data used to fit the model are different from those without `newdata`.

For models fitted with `bayes = TRUE`, predictions with `newdata` are
calculated in the same way, with the posterior summaries (see
`marginal.summ` of
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md)) of
fixed and random effects. On the scale of the response
(`type = "response"`), they are the inverse link of the posterior mean
of the linear predictor, while the fitted values (and the predictions
without `newdata`) are the posterior means of the inverse link: for the
families other than gaussian, the predictions of `newdata` with the data
of the fit differ from them (e.g. by a few percent for Gamma and
zero-inflated poisson models). With `marginal.summ = "median"` or
`"mode"`, they also differ on the scale of the link (by up to a fifth of
a posterior standard deviation), as the median or mode of a sum (the
linear predictor of an observation) is not the sum of the medians or
modes of its parts.

For models fitted with `bayes = TRUE`, `se.fit` gives the posterior
standard deviations of the predictions, and `interval = "confidence"`
(or its synonym `"credible"`) equal-tailed credible intervals, the
quantiles \\(1 - level) / 2\\ and \\(1 + level) / 2\\, both from `nsamp`
samples of the posterior:

- With the random effects (`re.form = NULL`), samples of the joint
  posterior distribution of the fixed and random effects (as those of
  [`INLA::inla.posterior.sample()`](https://rdrr.io/pkg/INLA/man/posterior.sample.html),
  but much faster; they need a model fitted with
  `posterior.sample = TRUE`, the default), or with `newdata = NULL`, of
  the linear predictor of the observations (with the observation-level
  term `1|obs`). As with `bayes = FALSE`, levels of random terms without
  phylogeny that are not in the data (`allow.new.levels = TRUE`) are
  drawn with the variance of the term (of each sample), new species
  predicted from the phylogeny (`cov_ranef`) include their variance
  given the species of the data, new times or sites whose effect is not
  predicted (set to zero) are drawn with the variance of the term, and
  other new levels of phylogenetic terms give `NA`.

- Without random effects (`re.form = NA`), samples of the fixed effects
  from their posterior marginals with their posterior correlations (as
  [`simulate()`](https://rdrr.io/r/stats/simulate.html) with
  `re.form = NA`), so that the standard deviations are those of the
  posterior covariance matrix of the fixed effects
  ([vcov()](https://daijiang.github.io/phyr/reference/vcov.communityPGLMM.md));
  for the mean of the response of zero-inflated models
  (`type = "response"`), samples of the joint posterior of the fixed
  effects and zi (when the model has them), as zi and the intercept are
  often correlated.

With `type = "response"`, the standard deviations and intervals are
those of the samples transformed to the scale of the response (for the
zero-inflated families, times \\1 - zi\\ with the value of zi of each
sample), not transformed standard errors. The predictions themselves are
those without `se.fit` and `interval` (posterior summaries, not
summaries of the samples). The samples are drawn with seeds from the
random number generator of R: use
[`set.seed()`](https://rdrr.io/r/base/Random.html) for reproducible
intervals. Samples of the joint posterior take a few seconds at most,
except for large models.

Predictions with `newdata` and random effects are only available for
models with random terms specified in the formula (i.e. not via the
argument `random.effects` of
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md)).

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

# predictions for the data used to fit the model
head(predict(fit))
#>      Y_hat
#> 1 2.790252
#> 2 3.339394
#> 3 3.652541
#> 4 2.763022
#> 5 3.600350
#> 6 4.290181

# predictions for new data: the response is not needed
newdat <- data.frame(
  sp = c("Acer_rubrum", "Acer_rubrum", "Achillea_millefolium"),
  site = c("s3293", "s3294", "s3293"),
  shade = c(20, 50, 80)
)
predict(fit, newdata = newdat)
#>      Y_hat
#> 1 2.769830
#> 2 3.450584
#> 3 1.298044
# without random effects (the grouping variables are then not needed)
predict(fit, newdata = newdat, re.form = NA)
#>       Y_hat
#> 1 0.2627936
#> 2 0.9435477
#> 3 1.6243018

# a site (or species) that was not in the data used to fit the model gives
# an error, unless allow.new.levels = TRUE: its random effect is then zero
newdat2 <- data.frame(sp = "Acer_rubrum", site = "a_new_site", shade = 50)
predict(fit, newdata = newdat2, allow.new.levels = TRUE)
#>      Y_hat
#> 1 3.450584

# binomial model: predicted probabilities
dat$pa <- as.numeric(dat$freq > 0)
fit_pa <- pglmm(pa ~ shade + (1 | sp__) + (1 | site),
  data = dat, family = "binomial", cov_ranef = list(sp = phy)
)
#> boundary (singular) fit: the variances of 1|sp, 1|site are (close to) zero; see ?pglmm_is_singular
predict(fit_pa, newdata = newdat, type = "response")
#>       Y_hat
#> 1 0.3457004
#> 2 0.4706441
#> 3 0.4033581

# standard errors and confidence intervals, without and with random effects
predict(fit_pa, newdata = newdat, re.form = NA, se.fit = TRUE)
#> $fit
#>        Y_hat
#> 1 -1.8549299
#> 2 -1.3344960
#> 3 -0.8140621
#> 
#> $se.fit
#>         1         2         3 
#> 0.5047554 0.4380605 0.5226272 
#> 
predict(fit_pa, newdata = newdat, type = "response", interval = "confidence")
#>       Y_hat     lower     upper
#> 1 0.3457004 0.1620966 0.5906673
#> 2 0.4706441 0.2623426 0.6896985
#> 3 0.4033581 0.1847675 0.6684960

# bayes = TRUE: posterior standard deviations and credible intervals
# \donttest{
if (requireNamespace("INLA", quietly = TRUE)) {
  fit_b <- pglmm(pa ~ shade + (1 | sp__) + (1 | site),
    data = dat, family = "binomial", cov_ranef = list(sp = phy), bayes = TRUE
  )
  set.seed(1) # the intervals are from samples of the posterior
  print(predict(fit_b, newdata = newdat, type = "response", interval = "credible"))
  print(predict(fit_b, newdata = newdat, re.form = NA, se.fit = TRUE))
}
#>       Y_hat     lower     upper
#> 1 0.3140599 0.1284658 0.5623941
#> 2 0.4824212 0.2579468 0.7329487
#> 3 0.3610048 0.1213952 0.6783489
#> $fit
#>        Y_hat
#> 1 -1.8386210
#> 2 -1.3016112
#> 3 -0.7646013
#> 
#> $se.fit
#>         1         2         3 
#> 0.5142678 0.4422973 0.5475808 
#> 
# }
```
