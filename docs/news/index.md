# Changelog

## phyr 1.9.9

This version includes the changes of phyr 1.5.0 to 1.9.8 below, which
were released on GitHub only (the previous version on CRAN is 1.1.3).

### Changes in defaults and arguments

- [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) and
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
  fit models by maximum likelihood by default: `REML = FALSE` (it was
  `REML = TRUE`), as `glmmTMB()` and
  [`lme4::glmer()`](https://rdrr.io/pkg/lme4/man/glmer.html)
  ([`lme4::lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html) uses REML by
  default). **The estimates of models fitted without the argument `REML`
  change**, mostly the variances of random terms with few levels, which
  are smaller by maximum likelihood; use `REML = TRUE` for those of
  earlier versions. The log-likelihoods,
  [`AIC()`](https://rdrr.io/r/stats/AIC.html) and
  [`BIC()`](https://rdrr.io/r/stats/AIC.html) of models with different
  fixed effects can now be compared without refitting them, and
  [`drop1()`](https://rdrr.io/r/stats/add1.html) and
  [`step()`](https://rdrr.io/r/stats/step.html) work with the default
  fits. Fits with `bayes = TRUE` do not change, except those with
  `ML.init = TRUE`, which start from the maximum likelihood estimates.
  The default of
  [`cor_phylo()`](https://daijiang.github.io/phyr/reference/cor_phylo.md)
  is still `REML = TRUE`.
- [`AIC()`](https://rdrr.io/r/stats/AIC.html) and
  [`BIC()`](https://rdrr.io/r/stats/AIC.html) of several models give a
  warning when models fitted with `REML = TRUE` have different fixed
  effects, or are compared with models fitted by maximum likelihood:
  these values cannot be compared.
- [`summary()`](https://rdrr.io/r/base/summary.html) and
  [`print()`](https://rdrr.io/r/base/print.html) of models fitted by
  maximum likelihood have a note when a grouping variable has few levels
  (less than 10, or less than 30 species for phylogenetic terms, and 100
  for
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)):
  its variance is underestimated, and `REML = TRUE` is better if it is
  of interest.
- New function
  [`pglmm_control()`](https://daijiang.github.io/phyr/reference/pglmm_control.md),
  and argument `control` of
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) and
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md),
  for the settings of the optimizer and of INLA: `optimizer`, `reltol`,
  `maxit`, `s2.init`, `B.init`, `sparse`, `cpp`, `tol.pql`, `maxit.pql`,
  `ML.init`, `marginal.summ`, `calc.DIC`, `calc.WAIC`, `bayes_options`,
  `posterior.sample`, `return.fitted.marginals`, `sparse_method` and
  `bayes_nested_matrix_as_list`. These arguments still work when given
  directly to
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md), by
  their full names, but are no longer in its list of arguments.
  Arguments given by position after `REML` change: give them by name.
  The help page says which settings are for maximum likelihood, for INLA
  or for both, and a message says when one that is given has no effect
  (e.g. `calc.DIC` with `bayes = FALSE`). Wrong values, such as
  `maxit = 0` or a negative `reltol`, are errors.
- The default of `reltol` is shown as `NULL` (`1e-10`, or `1e-8` with
  derivative-free optimizers): the value `1e-6` shown before was not
  used, except by `bayes = TRUE` with `ML.init = TRUE` and
  `sparse = FALSE`, which now has the same default.
- `tree` and `tree_site`, defunct since 1.9.0, are no longer arguments
  of [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md)
  (they still give an error that explains `cov_ranef`). A misspelled
  argument gives an error with the closest name.
- [`summary()`](https://rdrr.io/r/base/summary.html) says when the
  observation-level term `1|obs` was added by
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md)
  (`add.obs.re = TRUE`), and the message of singular fits explains its
  variance of zero.
- The documentation warns that `(x | sp)` is the random slope alone in
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md), the
  same as `(0 + x | sp)`, and not `(1 + x | sp)` as in lme4 and glmmTMB.
  Its examples use `(0 + x | sp)`.
- New help page
  [`` ?`pglmm-packages` ``](https://daijiang.github.io/phyr/reference/pglmm-packages.md):
  marginal effects, marginal means, effect plots and tables of
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) models
  with other packages.

### New families

- `"ordinal"`: cumulative logit models for ordered categories
  (e.g. cover classes), with the same estimates as
  [`ordinal::clmm()`](https://rdrr.io/pkg/ordinal/man/clmm.html), and
  any number of categories with `bayes = TRUE`. `predict(type = "prob")`
  gives the probability of each category, with standard errors and
  intervals, and `marginaleffects` has `type = "prob"` too.
- `"tweedie"`: for responses with zeros and positive continuous values
  (e.g. biomass per plot), with the same estimates as
  `glmmTMB(family = tweedie())`. The `power` of the variance is
  estimated; there is a warning when it is at 2, the limit where the
  distribution is a Gamma one.
- `"hurdle.Gamma"`: for the same responses, with a separate model of the
  zeros, which can depend on covariates (`ziformula`; also
  `family = "Gamma"` with a `ziformula`), as
  `glmmTMB(family = ziGamma(link = "log"), ziformula = )`.
- The three families work with `bayes = FALSE` and `bayes = TRUE`, all
  the random terms,
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md),
  and the methods of the other families. See
  [`` ?`pglmm-families` ``](https://daijiang.github.io/phyr/reference/pglmm-families.md).

### Checks of fitted models

- New function
  [`pglmm_diagnose()`](https://daijiang.github.io/phyr/reference/pglmm_diagnose.md):
  the checks of a fitted model in one table, with the terms concerned
  and what can be done: convergence, complete separation and collinear
  covariates, variances and correlations at their limits, few levels,
  dispersion parameters, zero inflation and ranges at a limit. It
  includes the warnings given when the model was fitted, also if they
  were suppressed.

- [`pglmm_is_singular()`](https://daijiang.github.io/phyr/reference/pglmm_is_singular.md)
  and the message about singular fits consider the units of the
  covariate of random slopes also with `sparse = FALSE`: with a
  covariate in small units (large numbers), a slope that varied among
  groups was called singular.

### Fixes of issues on GitHub

- [`rr2::R2_resid()`](https://rdrr.io/pkg/rr2/man/R2_resid.html) of
  gaussian models fitted by
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
  no longer depends on the units of the branch lengths of the phylogeny:
  `fit$phy` is on the scale of the standardized covariance matrix, to
  which the phylogenetic variance refers
  ([\#66](https://github.com/daijiang/phyr/issues/66)).
- `pglmm_predicted_values(gaussian.pred = "tip_rm")` gives leave-one-out
  predictions with `bayes = TRUE` too; it returned the fitted values
  without a message
  ([\#50](https://github.com/daijiang/phyr/issues/50)).
- New function
  [`pglmm_posterior_draws()`](https://daijiang.github.io/phyr/reference/pglmm_posterior_draws.md):
  draws from the joint posterior of the parameters of models fitted with
  `bayes = TRUE` ([\#90](https://github.com/daijiang/phyr/issues/90)).
- [`pglmm_plot_ranef()`](https://daijiang.github.io/phyr/reference/pglmm-plot-re.md)
  and
  [`plot_data()`](https://daijiang.github.io/phyr/reference/pglmm-plot-data.md)
  find the species and site variables from the random terms when they
  are not called `sp` and `site`
  ([\#65](https://github.com/daijiang/phyr/issues/65)).
- [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) and
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
  add the observation-level term `1|obs` to zero-inflated poisson models
  and zero-inflated binomial models with trials, as to poisson and
  binomial models ([\#48](https://github.com/daijiang/phyr/issues/48)).
  Overdispersion was taken for zero inflation, with standard errors that
  were too small. **The estimates of these models change**:
  `add.obs.re = FALSE` gives the previous ones (and those of
  `glmmTMB()`). With `bayes = FALSE`, the term is integrated out by
  quadrature, as the Laplace approximation breaks down for it (15% of
  the fits of simulated overdispersed binomial data failed with
  `(1 | sp@site)`). With `bayes = TRUE`, it is not added to
  zero-inflated poisson models with unequal `weights`.

### Changes in results

- [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) with
  the families that have a dispersion parameter (e.g. `"Gamma"` and
  `"beta"`): when it is estimated at its limit, with all the variation
  in the random terms, the optimization is also started from a larger
  dispersion and smaller variances, as it could stop at a local maximum
  of the likelihood.

- Gaussian
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) with
  `sparse = FALSE` and random slopes of a covariate in large units (a
  standard deviation of 100 or more): the optimizers could stop far
  below the maximum of the likelihood (by 20 to 54 units in an example),
  for the derivative-free ones without a warning. The random terms are
  now standardized for the optimization, as they are with
  `sparse = TRUE` (the default).

- `bayes = TRUE`: INLA gets the covariates centred and scaled and the
  response of gaussian models centred, and the results are converted
  back. **Some estimates were wrong, without a warning**: for a gaussian
  response far from zero (variances from a mean of about 1000 residual
  standard deviations, and standard errors of the slopes 2 to 125 times
  too small from 10000), and in the other families for a covariate with
  a mean of 30000 times its standard deviation or more, whose slope was
  near zero. The estimates of the other families also changed with the
  units of the covariates, by up to 0.4 standard errors, and change by
  as much for covariates whose standard deviation is far from 1. There
  is a warning when `bayes_options` has settings with which the data
  cannot be centred and a variable is far from zero.

- `bayes = TRUE`: the default priors of the fixed effects do not depend
  on the zero of the covariates in models with interactions or
  polynomials either. **Interactions with a covariate far from zero were
  shrunk**, e.g. `year * treatment` with a few years around 2020: an
  interaction of 0.25 was 0.08. The prior of each column of the model
  matrix is for its part that the columns before it do not explain; the
  marginal log-likelihoods of models with correlated covariates change.
  The same for the covariates of `ziformula`.

- Interactions with a covariate very far from zero (a mean above about
  100,000 times its standard deviation, e.g. projected coordinates in a
  small plot) with `bayes = FALSE`: the standard errors were wrong, or
  zero.

- [`phylo_signal()`](https://daijiang.github.io/phyr/reference/phylo_signal.md)
  does not test lambda when its likelihood has no maximum: when the
  closest species have the same value without a standard error, also if
  other species have standard errors (the P-value could be 1e-5). There
  is a warning.

- `bayes = TRUE`: the marginal log-likelihood (`logLik`) is the more
  accurate of the two estimates of INLA. **All its values change**: the
  previous ones were too low by about one unit per random term, so that
  Bayes factors favoured models with fewer random terms. The default
  priors of the fixed effects of gaussian models use the standard
  deviation of the response instead of its root mean square, so that
  Bayes factors no longer depend on the origin of the response
  (e.g. degrees C or K).
  [`?pglmm`](https://daijiang.github.io/phyr/reference/pglmm.md)
  explains that models should have the same priors of the random terms
  to be compared.

- `marginaleffects` with the random effects (`re.form = NULL`, its
  default) and a model fitted with `bayes = FALSE` gives a warning: its
  standard errors have the uncertainty of the fixed effects only.

- `tidy(effects = "ran_vals")` of models with `bayes = TRUE` has
  posterior quantiles at all levels (`conf.level`), not only 0.95.

- Clear errors for formulas without a response and for missing values in
  the covariates of `random.effects`, whose covariance matrices can have
  names for their rows only.
  [`rm_sp_noobs()`](https://daijiang.github.io/phyr/reference/rm_sp_noobs.md)
  and
  [`rm_site_noobs()`](https://daijiang.github.io/phyr/reference/rm_site_noobs.md)
  work with missing values.

- `bayes_options = list(diagonal = )`: the marginal log-likelihood was
  wrong, and so was the variance of phylogenetic terms with
  `sparse_method = "flow"`.

- The marginal log-likelihoods of gaussian models with `bayes = TRUE`
  could have an error of `log(100)` in comparisons of models with
  different fixed effects, or with and without `control.fixed`, as the
  scale of the response given to INLA depends on them. They can now
  differ by a constant from those of
  [`INLA::inla()`](https://rdrr.io/pkg/INLA/man/inla.html) (see the
  value `logLik` in
  [`?pglmm`](https://daijiang.github.io/phyr/reference/pglmm.md)).

- Models with `bayes = TRUE` and
  `bayes_options = list(control.fixed = )`: `prec` and `mean` given as
  one value are not applied to the intercept, as in INLA, those given by
  the names of the fixed effects and for the intercept
  (`prec.intercept`, `mean.intercept`) are used (they were ignored), and
  unknown names are an error.

- Nested random slopes with `bayes = TRUE`, e.g. `(x | sp@site)`, had
  one slope per observation instead of one per combination of levels
  with repeated observations, and `(x | sp__@site)` stopped then, as did
  `(1 | sp__@site__)` with `sparse = FALSE`. `(x | sp__:site)` is the
  same as `(x | sp__@site)`.

- Models with names with spaces and a random term with one level per
  observation, which is dropped, can be fitted.

- Terms of a phylogeny nested with times or a mesh
  (e.g. `(1 | sp__@year__)`) with a phylogeny that is not ultrametric:
  the standard errors of the predictions at unknown times or sites used
  the same variance for all the species. `simulate(newdata = )` draws
  values for new species of the phylogeny in these terms, which was an
  error.

- `predict(gaussian.pred = "tip_rm", se.fit = TRUE)` is an error: it
  gave the standard errors of the ordinary predictions with the
  leave-one-out ones. With `allow.new.levels = TRUE`, a missing level of
  a grouping variable has the standard error of a new level instead of
  `NA`.

- [`df.residual()`](https://rdrr.io/r/stats/df.residual.html) of models
  with `bayes = TRUE` counts the estimated correlations, ranges and
  `rho`, as with `bayes = FALSE`.

- [`MuMIn::dredge()`](https://rdrr.io/pkg/MuMIn/man/dredge.html) of
  models with the argument `offset` fitted each model twice, which
  halved the model weights.

- [`ggeffects::ggpredict()`](https://strengejacke.github.io/ggeffects/reference/ggpredict.html)
  of models of `log(y)` and other transformed responses gives
  predictions on the scale of `y`, as with glmmTMB.

- `marginaleffects` and other packages that use
  [`insight::get_data()`](https://easystats.github.io/insight/reference/get_data.html)
  work with
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
  models whose data have a column `sp`.

- [`pglmm_matrix_structure()`](https://daijiang.github.io/phyr/reference/pglmm-matrix-structure.md)
  works with `cpp = FALSE` and with nested terms only.

- [`pglmm_plot_ranef()`](https://daijiang.github.io/phyr/reference/pglmm-plot-re.md)
  and
  [`plot_data()`](https://daijiang.github.io/phyr/reference/pglmm-plot-data.md)
  work with one site or one species.

- [`confint()`](https://rdrr.io/r/stats/confint.html) of gaussian models
  with prior `weights` gave missing limits for the variances, and
  [`pglmm_profile_LRT()`](https://daijiang.github.io/phyr/reference/pglmm-profile-LRT.md)
  wrong likelihood ratios.

- [`confint()`](https://rdrr.io/r/stats/confint.html): the lower limits
  of the correlations of intercepts and slopes, `(1 + x | sp)`, were
  often too close to the estimates. A limit that cannot be found is
  `NA`.

- [`confint()`](https://rdrr.io/r/stats/confint.html) of models with a
  covariate named as a variance (e.g. `residual`) gave the interval of
  one of them for both.

- `pglmm_ar1(~ year, data, group)` with `year` a factor used the codes
  of its levels (1, 2, 3, …) instead of the years, so that gaps between
  years were ignored.

- Deviance residuals of zero-inflated, ordered beta and beta models
  could have the wrong sign for responses between the mean of the
  response and the mean of the saturated model (e.g. counts between
  `(1 - zi) * mu` and `mu`).

- [`simulate()`](https://rdrr.io/r/stats/simulate.html) of models of
  `family = "betabinomial"` without overdispersion (`phi` estimated as
  `Inf`) used a probability of 0.5 for all the observations, also in
  [`pglmm_boot_LRT()`](https://daijiang.github.io/phyr/reference/pglmm_boot_LRT.md)
  and DHARMa residuals.

- Models of `family = "betabinomial"` with numbers of trials that are
  not exact integers because of rounding errors (e.g. `0.29 * 100`,
  which is slightly below 29) had a wrong log-likelihood. Such numbers
  are rounded, and other numbers of trials that are not integers are an
  error for all the binomial families. Factor responses work with
  zero-inflated binomial models.

- `cor_phylo(constrain_d = TRUE)`: for data with little phylogenetic
  signal, `d` could not go below about 4.5e-5, and the fits could be far
  from the maximum of the likelihood (by 9 units or more in simulations,
  with other correlations). They are now those of `constrain_d = FALSE`
  if its `d` are at most 1, and otherwise the best fits with some of
  them at 1.

- [`cor_phylo()`](https://daijiang.github.io/phyr/reference/cor_phylo.md)
  with species separated by very short branches (about 1e-9 or less of
  the height of the phylogeny, e.g. branches of length zero replaced by
  a tiny value): the optimizer could stop far from the maximum of the
  likelihood with a convergence code of 0, with wrong correlations
  (e.g. 0.28 instead of 0.80), or return its starting values with a
  log-likelihood of -1e10. The default of `rcond_threshold` is now
  `1e-16` (it was `1e-10`), and it is an error if the likelihood cannot
  be calculated. Infinite values, variates or covariates that are linear
  combinations of others, and tips joined by branches of length zero
  give clear errors, and the names of variables can have spaces.

- The standard errors of the fixed effects of all the models of
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) and
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
  include the uncertainty of the estimated variances of the random
  terms, with maximum likelihood and with REML, as those of `glmmTMB()`.
  Before, those of gaussian models (except with spatial, temporal or
  correlated terms), of models with sampling variances (`samp_var`) and
  of `method = "PQL"` did not, unlike those of the other families: they
  were too small, by less than 1% in half of our simulated small data
  sets (6 to 20 species), but by more than 15% in one of 20, and up to 3
  times in a few (mostly for the intercept and predictors with a
  phylogenetic signal). The P values,
  [`vcov()`](https://rdrr.io/r/stats/vcov.html),
  [`confint()`](https://rdrr.io/r/stats/confint.html) of the fixed
  effects and the standard errors of `predict(re.form = NA)` change with
  them; the estimates and log-likelihoods do not. The new element
  `B.cov.given` of these fits has the covariance matrix given the
  variances, as reported by lme4, nlme, metafor and phylolm.

- `predict(se.fit = TRUE)` and `predict(interval = "confidence")` with
  the random effects, and `ranef(condVar = TRUE)`, include the
  uncertainty of the estimated variances (and of ranges, `rho` and
  dispersion parameters), and
  [`ranef()`](https://daijiang.github.io/phyr/reference/ranef.md) that
  of the fixed effects too: their standard errors are now those of
  `glmmTMB()`, and larger than before, mostly in small data sets
  (e.g. up to 3 times for the values of sites in data sets of 14 species
  at 8 sites). `ranef(condVar = "given")` gives the conditional standard
  deviations given these estimates, as before and as `lme4`.
  `tidy(effects = "ran_vals")` and `augment(se_fit = TRUE)` change with
  them.

- [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md): in
  rare cases, a fit was not at the maximum of the likelihood, without a
  warning (1.0 log-likelihood units too low for one of about 500
  simulated small gaussian data sets), because
  [`nlminb()`](https://rdrr.io/r/stats/nlminb.html) returned the
  parameters of a rejected step.

- [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) with
  spatial
  ([`pglmm_mesh()`](https://daijiang.github.io/phyr/reference/pglmm_mesh.md))
  or temporal
  ([`pglmm_ar1()`](https://daijiang.github.io/phyr/reference/pglmm_ar1.md))
  terms: the fits stopped more often than they should at a local optimum
  of the likelihood, with a positive `rho` instead of a negative one,
  autocorrelated years instead of independent ones, or the wrong range
  (in 35 of 120 simulated gaussian data sets with one temporal term, by
  up to 2.9 log-likelihood units; in 42 of 193 small data sets with
  phylogenetic, spatial and temporal terms, by up to 0.75). The fits are
  now checked from other values of each range and `rho`, for about a
  third more evaluations of the likelihood; the numbers are 0 of 120 and
  about 14 of 193. Estimates can change in such data sets, always to a
  higher likelihood.

- [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) with a
  mesh and few sites (up to about 40 with the default mesh): non-nested
  spatial terms are estimated with their values at the sites, as nested
  ones, which makes these fits 1.3 to 2.4 times faster with the same
  results.

- [`confint()`](https://rdrr.io/r/stats/confint.html) and
  [`pglmm_profile_LRT()`](https://daijiang.github.io/phyr/reference/pglmm-profile-LRT.md)
  of gaussian models gave wrong results when the response had large or
  small units (e.g. a likelihood ratio of 318 instead of 58 with a
  residual standard deviation of 1000, and intervals of zero width with
  1e-5). They no longer depend on its units.

- `predict(se.fit = TRUE)`,
  [`confint()`](https://rdrr.io/r/stats/confint.html) and
  [`pglmm_profile_LRT()`](https://daijiang.github.io/phyr/reference/pglmm-profile-LRT.md)
  failed (or gave missing limits) with covariates far from zero relative
  to their variation, such as `year + I(year^2)` or coordinates in
  metres. Without an intercept but with a factor (`y ~ 0 + g + x`), the
  estimates of such covariates were inaccurate.

- [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) with
  correlated intercepts and slopes, e.g. `(1 + x | sp__)`: when their
  variances went to zero, the optimization could end slightly too early
  (up to 0.004 log-likelihood units too low, and the intercept off by
  0.05 standard errors, in a gamma model).

- `pglmm(random.effects = )` with `sparse = FALSE` and `bayes = FALSE`:
  terms given as `list(covariate, V)` (random slopes with the covariance
  matrix `V` of the observations) were left out of the model, without a
  message.

- [`predict()`](https://rdrr.io/r/stats/predict.html): new species in
  terms nested with a mesh or
  [`pglmm_ar1()`](https://daijiang.github.io/phyr/reference/pglmm_ar1.md)
  (`(1 | sp__@site__)`, `(1 | sp__@year__)`) are predicted from the
  phylogeny in `cov_ranef`, as those of `(1 | sp__@site)`; their effects
  were set to zero with `allow.new.levels = TRUE`, and an error
  otherwise.

- `predict(se.fit = TRUE)`: the standard errors of new combinations of
  nested terms with a phylogeny that is not ultrametric were too large
  or too small when the species had different numbers of observations
  (by up to 17%). A species of the phylogeny at a new site of
  `(1 | sp__@site)` has a standard error (it was `NA`), and rows with a
  missing group have none.

- [`simulate()`](https://rdrr.io/r/stats/simulate.html) with `newdata`
  uses the prior weights of gaussian models (from the columns of
  `newdata`, with a warning if they are not there).

- [`plot_data()`](https://daijiang.github.io/phyr/reference/pglmm-plot-data.md)
  and
  [`pglmm_plot_ranef()`](https://daijiang.github.io/phyr/reference/pglmm-plot-re.md)
  with several observations of a species at a site (e.g. in several
  years):
  [`plot_data()`](https://daijiang.github.io/phyr/reference/pglmm-plot-data.md)
  shows their mean (it showed the first one, with a warning for each
  site).

- [`pglmm_ar1()`](https://daijiang.github.io/phyr/reference/pglmm_ar1.md)
  with unequal steps between the times (e.g. dates): `rho` could stop at
  an upper limit far below its estimate, with a lower log-likelihood and
  a warning, when two times were much closer than the others. The limit
  was `rho = 0.999` over the smallest step; it now depends on the
  average step and the span of the times. The starting value of `rho`
  depends on the typical step as well. The log-likelihoods are those of
  `ou()` of glmmTMB. Fits to equal steps do not change, except for `rho`
  above 0.999 in series of more than 100 times.

- [`pglmm_plot_ranef()`](https://daijiang.github.io/phyr/reference/pglmm-plot-re.md):
  with
  [`pglmm_ar1()`](https://daijiang.github.io/phyr/reference/pglmm_ar1.md)
  and times whose smallest step is not one unit, the covariance matrix
  of the term shown and returned was wrong (the fit was right).

- [`predict()`](https://rdrr.io/r/stats/predict.html) with `newdata`:
  combinations of nested terms such as `(1 | sp__@site)` that were not
  in the data (a species at a site where it was not observed) are
  predicted from the phylogeny used to fit the model. Before,
  `cov_ranef` had to be given again; without it, they were an error, or
  their random effects were set to zero with `allow.new.levels = TRUE`.

- `bayes = TRUE`, gaussian models: the results no longer depend on the
  units of the response. With small units (a residual standard deviation
  of 0.001 or less), the default prior of INLA made the residual
  variance too large (2 times, and 90 times with 0.0001), and with large
  units (1000 or more) INLA gave wrong variances, or crashed. INLA now
  gets the response divided by a power of ten close to its residual
  standard deviation, and its results are converted back.

- Random slopes no longer depend on the units of their covariate: with
  small units (e.g. a standard deviation of 1e-6), their variance could
  stay at zero, far from the maximum of the likelihood; with large ones
  (1e5), the message about variances at zero was wrong, and the standard
  errors of the fixed effects of non-gaussian models could be.

- [`pglmm_mesh()`](https://daijiang.github.io/phyr/reference/pglmm_mesh.md):
  the default mesh no longer depends on the origin and the units of the
  coordinates, which changed the log-likelihood by up to 0.8 units;
  results of fits with the default mesh change slightly. Coordinates
  over a very small width (e.g. 0.01 units) work.

- Gaussian models with spatial
  ([`pglmm_mesh()`](https://daijiang.github.io/phyr/reference/pglmm_mesh.md))
  or temporal
  ([`pglmm_ar1()`](https://daijiang.github.io/phyr/reference/pglmm_ar1.md))
  terms: the standard errors of the fixed effects include the
  uncertainty of the variances, ranges and `rho`, as those of the other
  families, and are now those of sdmTMB and glmmTMB (they were up to
  1.4% smaller).

- Non-gaussian families: the standard deviations of the random terms are
  at most 100 on the scale of the link function, and those over 10 give
  a warning. When all the presences are in one species, its variance
  went to infinity: an error with `REML = TRUE`, and no warning with
  `REML = FALSE`.

- [`phylo_signal()`](https://daijiang.github.io/phyr/reference/phylo_signal.md)
  stops for a trait with the same value for all species (it returned a
  signal of rounding errors).

- [`confint()`](https://rdrr.io/r/stats/confint.html): with spatial or
  temporal terms, the intervals of the variances could be too narrow,
  when the profile followed a worse local optimum of the range or `rho`;
  the limits are now checked from other starting points as well (e.g. an
  upper limit of 4.5 instead of 1.5). The other limits change by less
  than 1e-4 (relative), except in a few data sets with several optima.

- [`pcd_pred()`](https://daijiang.github.io/phyr/reference/pcd_pred.md)
  (and [`pcd()`](https://daijiang.github.io/phyr/reference/pcd.md)
  without `expectation`): other random draws, so that the expected PSV
  for a given random seed changes within its simulation error, which is
  now smaller for the same `reps`.

- `simulate(re.form = NA)` of the fits with nested terms of a mesh or of
  a phylogeny in data without all the combinations gives other draws (of
  the same distribution) for the same random seed.

- [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) with
  spatial
  ([`pglmm_mesh()`](https://daijiang.github.io/phyr/reference/pglmm_mesh.md))
  and temporal
  ([`pglmm_ar1()`](https://daijiang.github.io/phyr/reference/pglmm_ar1.md))
  terms: the restarts of the optimizer no longer start from an arbitrary
  range or `rho` when the variance of the term is at zero, and find
  better optima in some data sets (in 25 of 288 simulated small poisson
  and binomial data sets, by up to 2 log-likelihood units). The range or
  `rho` of a term with a variance of zero is left out of the covariance
  matrix of the fixed effects, whose standard errors could be too small.

- [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md): no
  more false warnings that the optimizer did not converge when it is at
  the optimum but [`nlminb()`](https://rdrr.io/r/stats/nlminb.html)
  reports a singular or false convergence.

- `bayes = TRUE`: the posterior means of the variances are computed from
  the marginals of the log precisions (INLA’s internal scale) instead of
  those of the precisions, whose long grids had inaccurate tails near
  zero: for poorly identified variances (e.g. an independent term with a
  spatial or phylogenetic partner) the means were too large, by a factor
  of about 3, and in rare fits by up to 1e6. Well identified variances
  change by about 1e-4 relative.

- [`simulate()`](https://rdrr.io/r/stats/simulate.html) with `newdata`
  or some of the terms in `re.form`: the new values of nested terms with
  a phylogeny that is not ultrametric (or with a covariance matrix of
  unequal variances), such as `(1 | sp__@site)`, had the wrong variance
  when the combinations had different numbers of observations (e.g. 0.39
  instead of 1.02).

- A grouping variable called `obs`, `(1 | obs)`, is a random term as
  others: [`simulate()`](https://rdrr.io/r/stats/simulate.html) with
  `newdata` took it for the observation-level term that
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) adds,
  and left it out of gaussian models.

- Zero-inflated binomial and poisson models with `1|obs`
  (`bayes = FALSE`): fits could fail (`NA/NaN gradient evaluation`) with
  many trials, or large counts, when an observed zero is far from the
  predicted value; the search for the mode of the observation-level
  effects now always converges.

- [`predict()`](https://rdrr.io/r/stats/predict.html) for the data of
  the fit gives the linear predictor of the fit. It was computed from
  the fitted means, and therefore bounded for probabilities close to 0
  or 1 (e.g. 36 instead of 59 on the logit scale).

- `predict(re.form = NA, se.fit = TRUE)`: the standard errors were wrong
  for predictors very far from zero relative to their variation (from
  about 1e8 standard deviations).

- [`phylo_signal()`](https://daijiang.github.io/phyr/reference/phylo_signal.md):
  wrong results for traits very far from zero relative to their
  variation (from about 1e6 standard deviations). Blomberg’s K is
  available with a tip on a branch of length zero, unless the covariance
  matrix is singular (two identical species).

- [`cor_phylo()`](https://daijiang.github.io/phyr/reference/cor_phylo.md)
  stops when `variates` and `species` have different lengths (additional
  rows of `variates` were ignored), and when tip labels of the phylogeny
  are duplicated.

- `phylo_beta(index = "pcd", cpp = FALSE)` and `pcd(cpp = FALSE)` with a
  single site with species: missing values, as with `cpp = TRUE`,
  instead of an error.

- [`cor_phylo()`](https://daijiang.github.io/phyr/reference/cor_phylo.md)
  with a phylogeny whose tips have different heights: the times over
  which the variates change independently were exchanged between the
  variates of each pair, so that the covariances between variates with
  different `d` were wrong. **The estimates change for phylogenies that
  are not ultrametric** (e.g. a correlation of 0.53 instead of 0.47 in
  one simulated data set); those of ultrametric ones do not. The
  likelihood and its gradient are also accurate when the product of two
  `d` is close to 1 (Brownian motion), where they were missing or wrong.
  [`?cor_phylo`](https://daijiang.github.io/phyr/reference/cor_phylo.md)
  has the formula of the covariances, and its limits.

- [`phylo_signal()`](https://daijiang.github.io/phyr/reference/phylo_signal.md)
  with standard errors (`se`) that differ among species: the likelihood
  can have several maxima in `sig2`, and the highest one is now used (a
  lower one could be, with a log-likelihood too low by 0.55 units in one
  example). When the standard errors explain all the variation, `sig2`
  and `lambda` are exactly 0 (`lambda` was arbitrary). This search takes
  more time for some traits without signal: up to 1.7 times for the test
  of K with `se`, and 1.3 times for lambda with `se`.

- [`phylo_signal()`](https://daijiang.github.io/phyr/reference/phylo_signal.md):
  for traits with strong signal, the log-likelihood could be too low (by
  more than 0.001 in 31 of 240 simulated traits with Brownian motion,
  and by up to 2.5), when its maximum is very close to the largest
  lambda possible (e.g. within 1e-9). The estimates of lambda change
  little (by less than 0.005), and the test of lambda = 0 does not
  change in practice.

- [`predict()`](https://rdrr.io/r/stats/predict.html) with
  `bayes = TRUE` (`interval` or `se.fit`), and marginaleffects: rows of
  `newdata` with the same new level of a random term (e.g. a new site)
  have the same draws of its effect, and new species related to each
  other have correlated draws. They were independent, so that
  differences between predictions for the same new group varied as if
  they were for different groups. The intervals of single predictions
  change only by their simulation error.

- marginaleffects with zero-inflated models (`bayes = FALSE`): the
  standard errors include the uncertainty of the zero inflation
  (e.g. 0.105 instead of 0.043 for a mean), as those of
  [`predict()`](https://rdrr.io/r/stats/predict.html).

- `predict(type = "response")` of zero-inflated models with a
  probability of zero inflation very close to 1 gives the small mean and
  its interval, instead of 0 and `NaN`.

- emmeans (`vcov.`), ggeffects and marginaleffects (`vcov`) use the
  covariance matrix given by the user; it was ignored without a message.
  Where it cannot be used (`bayes = TRUE`, zero inflation, random
  effects,
  [`parameters::model_parameters()`](https://easystats.github.io/parameters/reference/model_parameters.html)),
  it is an error.

- [`simulate()`](https://rdrr.io/r/stats/simulate.html) with `newdata`
  uses the numbers of trials of `newdata` also when the data of the fit
  had one trial each (it simulated one trial).

- [`pglmm_boot_LRT()`](https://daijiang.github.io/phyr/reference/pglmm_boot_LRT.md)
  works for two binomial models with the same data in different forms
  (`cbind(successes, failures)`, and proportions with `weights`) that
  need complete refits, which all failed.

- [`phylo_signal()`](https://daijiang.github.io/phyr/reference/phylo_signal.md):
  Blomberg’s K was wrong, even negative, with branches shorter than
  about 1e-14 of the height of the tree (K = -2.97 instead of 0.69 in
  one example).

- [`phylo_signal()`](https://daijiang.github.io/phyr/reference/phylo_signal.md)
  with `se` of zero for only one species (or for several with the same
  value): the likelihood has no maximum. There is now a warning, and no
  test of lambda; if there is no local maximum either, an error.

- With `ncores > 1`, on macOS and Windows, the R sessions started for
  the call use the libraries
  ([`.libPaths()`](https://rdrr.io/r/base/libPaths.html)) of the current
  one; they could use another installed version of phyr. There is a
  warning if they still do.

- [`pglmm_heterogeneity()`](https://daijiang.github.io/phyr/reference/pglmm_heterogeneity.md),
  and the heterogeneity in
  [`summary()`](https://rdrr.io/r/base/summary.html), for models with
  `samp_var` and random slopes: the variance of a slope was multiplied
  twice by the mean square of its covariate, so that its variance, `I2`
  and `share` (and those of the other terms) depended on the units of
  the covariate. The fits themselves are not affected.

- DHARMa works with models fitted with `na.action = na.exclude`, and
  `DHARMa::simulateResiduals(simulateREs = "unconditional")` simulates
  new values of the random effects (this argument of DHARMa 0.5.0 was
  ignored). `refit = TRUE` works too.

- `phylo_signal(method = "K")`: randomizations with the same K as the
  data up to rounding errors are counted as ties, e.g. all of them for a
  star phylogeny (P = 1).

- [`pglmm_profile_LRT()`](https://daijiang.github.io/phyr/reference/pglmm-profile-LRT.md)
  of gaussian models fitted with `sparse = FALSE` ignored the offset
  (e.g. a likelihood ratio of 0 instead of 35). `re.number` must be
  different positions: a position given twice counted as two degrees of
  freedom.

- [`anova()`](https://rdrr.io/r/stats/anova.html) and
  [`pglmm_boot_LRT()`](https://daijiang.github.io/phyr/reference/pglmm_boot_LRT.md)
  stop for models with different numbers of trials, weights, sampling
  variances, link functions, or rows left out for missing values; only
  the response and the number of rows were compared.
  [`pglmm_boot_LRT()`](https://daijiang.github.io/phyr/reference/pglmm_boot_LRT.md)
  also stops when the fixed effects of the models are not nested.

- [`pglmm_boot_LRT()`](https://daijiang.github.io/phyr/reference/pglmm_boot_LRT.md):
  refits that do not converge are fitted again from other starting
  values with more iterations, and are left out of the p-value (and
  counted in `n.failed`) if they still do not; they were used as if they
  had converged. A larger model with a lower log-likelihood than the
  smaller one is also fitted again.

- [`phylo_signal()`](https://daijiang.github.io/phyr/reference/phylo_signal.md):
  the likelihood can have a second, very narrow maximum next to the
  largest lambda, when the closest species have almost the same value.
  It was missed when there was another maximum for smaller lambdas
  (e.g. a log-likelihood of -12.8 instead of -9.5, and P = 0.79 instead
  of 0.009, in one simulated trait). When the closest species have
  exactly the same value, the likelihood has no maximum there: another
  maximum is used, or there is a warning. A species with several values
  in `se` is an error (the first one was used), and traits far from
  zero, such as `x + 1e13`, are no longer taken for constant ones.

- [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md):
  [`augment()`](https://generics.r-lib.org/reference/augment.html),
  [`model.matrix()`](https://rdrr.io/r/stats/model.matrix.html) and
  [`weights()`](https://rdrr.io/r/stats/weights.html) give their rows in
  the order of the data, as
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html) and
  [`residuals()`](https://rdrr.io/r/stats/residuals.html). They were in
  the order of the tips of the phylogeny, so that
  [`augment()`](https://generics.r-lib.org/reference/augment.html) put
  the fitted values next to the data of other species.

- `augment(newdata, na.action = na.omit)` gives the rows with
  predictions only; the predictions were recycled over all the rows, or
  it stopped.

- [`update()`](https://rdrr.io/r/stats/update.html) of models fitted
  with the argument `offset`: a new `offset` replaces the previous one
  (both were used), and `offset = NULL` removes it (it was kept).

- [`pglmm_boot_LRT()`](https://daijiang.github.io/phyr/reference/pglmm_boot_LRT.md)
  stops for zero-inflated models whose `ziformula` are not nested.
  Refits of the larger model that stay below the log-likelihood of the
  smaller one are counted as failed.
  [`anova()`](https://rdrr.io/r/stats/anova.html) shows the `ziformula`
  of the models.

- [`pcd()`](https://daijiang.github.io/phyr/reference/pcd.md) and
  `phylo_beta(index = "pcd")`: the PCD of two sites with the same
  species is exactly 0, and its phylogenetic component `NA` (it is 0/0;
  it was infinite, from rounding errors). The values of `expectation`
  are matched by their numbers of species: with those of `psv_bar` in
  another order, the results were wrong with `cpp = TRUE`.

- [`cor_phylo()`](https://daijiang.github.io/phyr/reference/cor_phylo.md):
  very small P-values of the coefficients are no longer exactly 0. The
  bootstrap with `method = "sann"` gives the same results for any number
  of cores.

- Ordered beta models: `predict(type = "response")` is accurate for
  predictions very close to 0 or 1, and their intervals are no longer
  missing or, rarely, without the estimate.

- [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) always
  names the combinations of factor levels whose responses are all 0, or
  all successes, when their fixed effects are in the model. There was no
  warning when the optimizer stopped at a large value (e.g. -37 on the
  logit scale, with a standard error of 200), in about 4% of our
  simulated data sets.

- [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) with
  non-gaussian families and `REML = FALSE` (the default) works when the
  package RTMB is loaded: it stopped with the error
  `unused argument (tol = 0)`.

- [`simulate()`](https://rdrr.io/r/stats/simulate.html) with `newdata`
  stops for weights, sampling variances or numbers of trials that are
  not valid, with their rows. One invalid weight set all of them to one,
  with a warning that they were missing.

- Zero-inflated poisson models with `weights` and the observation-level
  term `1|obs` (added by default, `bayes = FALSE`): the estimates of
  `1|obs`, and so the fitted values, the predictions for the data of the
  fit and their standard errors, were wrong for rows with weights other
  than 1 (e.g. fitted values 17 times too large with a weight of 3). The
  estimates of the parameters and the log-likelihood were right.

- [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) with
  correlated intercepts and slopes, e.g. `(1 + x | sp)`, of a covariate
  far from zero (e.g. raw years): everything is now calculated for the
  covariate minus its mean, and only reported for the covariate as
  given. Fits of non-gaussian families could stop below the maximum of
  the likelihood (1.4 log-likelihood units too low at 1000 standard
  deviations from zero).
  [`confint()`](https://rdrr.io/r/stats/confint.html) could give a wrong
  or missing limit for the variance of the slopes, without a warning;
  the refits of
  [`pglmm_boot_LRT()`](https://daijiang.github.io/phyr/reference/pglmm_boot_LRT.md)
  could stop too early; and the standard errors of the random effects
  and predictions could be those of another maximum of the likelihood.
  The results are now those of the centered covariate (checked up to 1e6
  standard deviations from zero), except the intercept variance and the
  correlation, which are at `x = 0`. This includes covariates with two
  values far from zero, such as the years 2000 and 2001 (but not 0/1),
  whose fit was 13 log-likelihood units too low in one data set. The
  test of the intercept variance by
  [`pglmm_profile_LRT()`](https://daijiang.github.io/phyr/reference/pglmm-profile-LRT.md)
  and the profile intervals of this variance and of the correlation,
  which could be wrong from about 1e5 standard deviations (or `P = 1`),
  are right too; if the likelihood cannot be computed accurately, they
  are `NA` with a warning.
  [`pglmm_is_singular()`](https://daijiang.github.io/phyr/reference/pglmm_is_singular.md)
  also finds pairs that are singular at the mean of the covariate. These
  fits are also 2 to 3 times faster.

- [`pglmm_profile_LRT()`](https://daijiang.github.io/phyr/reference/pglmm-profile-LRT.md)
  and the profile intervals of
  [`confint()`](https://rdrr.io/r/stats/confint.html) for the variances
  of random slopes, e.g. `(x | sp)`, depended on the units of the
  covariate, because a very small variance was used instead of zero.
  They were wrong with large units, from standard deviations of about
  10,000 (e.g. areas, or times in seconds): in one simulated data set, P
  = 0.12 with a covariate in seconds instead of 0.002 in days, and for a
  slope without variance, P could be close to zero. The estimates were
  right.

- [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md)
  stopped (“system is computationally singular”) with correlated slopes
  of covariates with a very large mean, such as dates in seconds.

### New features

- Models with `bayes = TRUE`: `simulate(newdata = )`, from the joint
  posterior, and `predict(type = "zprob")` and `"zlink"` with a constant
  zero inflation.

- New family `"ordbeta"` (`bayes = FALSE` and `bayes = TRUE`): ordered
  beta regression (Kubinec 2023) for proportions that can be exactly 0
  or 1, such as percent cover with absences, as
  `glmmTMB(family = ordbeta())`, with the same estimates and
  log-likelihoods. The cutpoints are the elements `cutzero` and `cutone`
  of the fit. [`fitted()`](https://rdrr.io/r/stats/fitted.values.html)
  and `predict(type = "response")` give the mean of the response with
  its values of 0 and 1, with standard errors that include the
  uncertainty of the cutpoints.

- A warning when the precision `phi` of beta (and ordered beta) models
  is at the limit of its range: the random effects then fit the values
  between 0 and 1 almost exactly, and the estimates are not reliable.

- `pglmm(ziformula = )` with covariates (and offsets) is also available
  with `bayes = TRUE`, for the poisson and binomial families (the
  likelihoods `0poisson` and `0binomial` of INLA, up to 10 coefficients;
  not for the negative binomial).
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`confint()`](https://rdrr.io/r/stats/confint.html),
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html),
  [`predict()`](https://rdrr.io/r/stats/predict.html) (also
  `type = "zprob"` and `"zlink"`) and
  [`simulate()`](https://rdrr.io/r/stats/simulate.html) support it.

- [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md):
  correlated random intercepts and slopes, `(1 + x | sp)` (as `lme4`)
  and `(1 + x | sp__)` (one correlation for the phylogenetic values and
  one for the non-phylogenetic values), for all families, with
  `bayes = FALSE` and `bayes = TRUE`. With `bayes = FALSE`, the fit does
  not depend on where the covariate is zero (e.g. raw years); with
  `bayes = TRUE`, its mean should be near zero (an error over 10
  standard deviations).
  [`VarCorr()`](https://daijiang.github.io/phyr/reference/VarCorr.md),
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`confint()`](https://rdrr.io/r/stats/confint.html),
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html),
  [`predict()`](https://rdrr.io/r/stats/predict.html) (also for new
  species), [`simulate()`](https://rdrr.io/r/stats/simulate.html),
  [`pglmm_profile_LRT()`](https://daijiang.github.io/phyr/reference/pglmm-profile-LRT.md)
  and [`anova()`](https://rdrr.io/r/stats/anova.html) include the
  correlations. `(1 + x | sp)` was an error before; `(x | sp)` is still
  the slope alone. When a correlation is estimated at -1 or 1, a message
  suggests `bayes = TRUE` or independent terms. See the section
  “Correlated intercepts and slopes” of
  [`?pglmm`](https://daijiang.github.io/phyr/reference/pglmm.md).

- [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) shows
  a message, once per session, for random intercepts and slopes with a
  covariate far from zero (a mean of more than one standard deviation),
  which should be centered: the fit of independent terms,
  `(1 | sp) + (x | sp)`, depends on where `x` is zero, and so do the
  intercept variance and the correlation of `(1 + x | sp)` (with
  `bayes = TRUE`, also its fit). `options(phyr.center.hint = FALSE)`
  turns it off.

- [`anova()`](https://rdrr.io/r/stats/anova.html) warns when a model has
  a lower log-likelihood than the same model with less terms (a fit at a
  local optimum);
  [`?pglmm`](https://daijiang.github.io/phyr/reference/pglmm.md) says
  what to do.

- `pglmm(repulsion = TRUE)` shows a message for terms on which it has no
  effect, such as `(1 | site@sp__)` (a single value is for the variable
  before `@`): write `(1 | sp__@site)`.

- New messages: a mesh or
  [`pglmm_ar1()`](https://daijiang.github.io/phyr/reference/pglmm_ar1.md)
  in `cov_ranef` that no term uses (`(1 | site)` instead of
  `(1 | site__)`); new sites without coordinates in
  `predict(allow.new.levels = TRUE)`; coordinates of
  [`pglmm_mesh()`](https://daijiang.github.io/phyr/reference/pglmm_mesh.md)
  that are not numbers or are infinite; and fits of zero-inflated models
  at a degenerate solution of the Laplace approximation, with standard
  errors near zero. [`summary()`](https://rdrr.io/r/base/summary.html)
  shows `NA` for the range or `rho` of a term with a variance of zero,
  which is not defined.

- [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) names
  the combinations of factor levels whose responses are all 0, or all
  successes (e.g. `body_region = back and sex = female (all 0)` with
  `body_region * sex`), when complete separation makes a fit fail or
  gives huge standard errors; it already did for the levels of single
  factors.

- [`?pglmm_ar1`](https://daijiang.github.io/phyr/reference/pglmm_ar1.md)
  and the vignette “Phylogenetic, spatial and temporal models with
  pglmm()” show
  [`pglmm_ar1()`](https://daijiang.github.io/phyr/reference/pglmm_ar1.md)
  for sites along a line (a transect, a river or a gradient of
  elevation), and
  [`?pglmm_mesh`](https://daijiang.github.io/phyr/reference/pglmm_mesh.md)
  says how to use longitudes and latitudes (project them first) and
  matrices of distances.

- A smooth term of mgcv in the formula, e.g. `s(x)`, gives an error that
  suggests a spline in the fixed effects, `splines::ns(x, 3)` (it was
  `could not find function "s"`). The vignette “Usage of pglmm()” has an
  example of non-linear effects.

- Spatial random terms:
  [`pglmm_mesh()`](https://daijiang.github.io/phyr/reference/pglmm_mesh.md)
  builds a mesh over the locations of the sites, given in `cov_ranef` as
  a phylogeny
  (`cov_ranef = list(site = pglmm_mesh(~ X + Y, data = d, group = "site"))`
  with `(1 | site__)`). The term is a Gaussian field with a Matern
  covariance (the SPDE approach of INLA and sdmTMB, with a sparse
  precision matrix), whose variance and range are estimated (or the
  range fixed, `pglmm_mesh(range = )`). It works for gaussian models,
  the other families with the Laplace approximation (whose standard
  errors of the fixed effects include the uncertainty of the range), and
  `bayes = TRUE` (the SPDE model of INLA, with a penalized complexity
  prior on the range, `prior.range`); with nested terms
  (`(1 | sp@site__)`, species-specific fields; `(1 | sp__@site__)`,
  fields correlated by the phylogeny, not yet with `bayes = TRUE`) and
  slopes (`(x | site__)`). The spatial terms of a mesh share one range
  by default (`pglmm_mesh(share_range = TRUE)`, as sdmTMB), so that
  likelihood ratio tests of their variances (e.g. of
  `(1 | sp__@site__)`) are close to their level (6.5 to 7% at 5% in
  simulations, instead of 12% with one range per term).
  [`summary()`](https://rdrr.io/r/base/summary.html) shows the ranges;
  [`ranef()`](https://daijiang.github.io/phyr/reference/ranef.md) gives
  the field at the sites,
  [`predict()`](https://rdrr.io/r/stats/predict.html) and
  [`simulate()`](https://rdrr.io/r/stats/simulate.html) at new sites
  from their locations, and
  [`confint()`](https://rdrr.io/r/stats/confint.html) profile (or
  credible) intervals of the ranges. Log-likelihoods are those of sdmTMB
  with the same mesh, with faster fits. The default mesh extends a whole
  diameter of the sites beyond them, with coarse outer triangles, so
  that the variance of the field at the sites stays its nominal one for
  ranges up to about that diameter. See the section “Spatial random
  terms” of
  [`vignette("pglmm")`](https://daijiang.github.io/phyr/articles/pglmm.md).

- Temporal random terms:
  [`pglmm_ar1()`](https://daijiang.github.io/phyr/reference/pglmm_ar1.md)
  gives the times of the levels of a grouping variable, in `cov_ranef`
  (`cov_ranef = list(year = pglmm_ar1())` with `(1 | year__)`), for an
  AR1 (Ornstein-Uhlenbeck) process over time with correlation
  `rho^|t - t'|` between levels, whose variance and `rho` are estimated
  (or `rho` fixed, `pglmm_ar1(rho = )`). Times can be unequally spaced
  (negative `rho` only for steps in whole units) and in any unit
  (e.g. dates in days: `rho` is then per day, estimated over the
  smallest step). As spatial terms, it works for gaussian models, the
  other families with the Laplace approximation, and `bayes = TRUE`
  (INLA’s `ar1` model, for times in whole units), with a sparse
  precision matrix. Log-likelihoods are those of glmmTMB’s `ar1()`;
  [`summary()`](https://rdrr.io/r/base/summary.html) shows `rho`,
  [`confint()`](https://rdrr.io/r/stats/confint.html) gives its profile
  (or credible) interval, and
  [`predict()`](https://rdrr.io/r/stats/predict.html) uses the times of
  [`pglmm_ar1()`](https://daijiang.github.io/phyr/reference/pglmm_ar1.md)
  for levels without data.

- Nested temporal terms: `(1 | sp@year__)`, `(1 | site@year__)` (a
  process over time for each species or site, as `ar1(year + 0 | sp)` of
  glmmTMB, with the same log-likelihoods) and `(1 | sp__@year__)`
  (closely related species change in similar ways over time), for all
  families, with `bayes = FALSE` and `bayes = TRUE`, predictions at
  other times, and data without all the combinations (the parameters are
  then estimated without the values that no observation needs, with the
  same likelihood: 2.4 times faster with 10% of the combinations of 1000
  species and 40 years). The temporal terms of a variable have one `rho`
  by default (`pglmm_ar1(share_rho = )`).

- Space-time terms: `(1 | site__@year__)` with
  [`pglmm_mesh()`](https://daijiang.github.io/phyr/reference/pglmm_mesh.md)
  for the sites and
  [`pglmm_ar1()`](https://daijiang.github.io/phyr/reference/pglmm_ar1.md)
  for the years, a spatial field that changes over time, whose variance,
  range and `rho` are estimated together (each can also be fixed, or
  shared with the other terms of its variable: `share_range`,
  `share_rho`), for all families, with `bayes = FALSE` and
  `bayes = TRUE`. The log-likelihoods, estimates and standard errors are
  those of the AR1 spatiotemporal fields of sdmTMB with the same mesh.
  [`predict()`](https://rdrr.io/r/stats/predict.html) gives the field at
  new sites and other times.

- `bayes = TRUE` with `sparse_method = "flow"`:
  [`offset()`](https://rdrr.io/r/stats/offset.html) is now available.

- Errors, warnings and messages start with a colored symbol (a red `x`,
  a yellow `!` or a cyan `i`) in consoles that support colors;
  `options(phyr.color = FALSE)` turns it off. Their text and classes do
  not change.

- Models fitted with `bayes = TRUE` work with emmeans, marginaleffects
  and effects (also
  [`ggeffects::ggemmeans()`](https://strengejacke.github.io/ggeffects/reference/ggpredict.html)
  and
  [`ggeffects::ggeffect()`](https://strengejacke.github.io/ggeffects/reference/ggpredict.html)),
  which stopped before. emmeans and marginaleffects use samples of the
  posterior, the same ones each time, and give credible intervals
  without p-values, as for brms models (they need the coda and collapse
  packages for this).

- `tidy(exponentiate = TRUE)` gives odds ratios or ratios of means, with
  their intervals, as broom.mixed. The argument was ignored without a
  message, so that
  e.g. `gtsummary::tbl_regression(fit, exponentiate = TRUE)` showed the
  coefficients on the scale of the link function.

- [`tidy()`](https://generics.r-lib.org/reference/tidy.html) and
  [`glance()`](https://generics.r-lib.org/reference/glance.html) methods
  for
  [`cor_phylo()`](https://daijiang.github.io/phyr/reference/cor_phylo.md):
  the coefficients, the phylogenetic signals or the correlations as a
  data frame, with their bootstrap intervals (`conf.int = TRUE`), and
  [`nobs()`](https://rdrr.io/r/stats/nobs.html) for
  [`phylo_signal()`](https://daijiang.github.io/phyr/reference/phylo_signal.md).

- [`pglmm_boot_LRT()`](https://daijiang.github.io/phyr/reference/pglmm_boot_LRT.md)
  reports the number of simulated data sets that needed a second fit of
  a model (`n.retried`).

- `tidy(effects = "ran_vals")` gives the values of the random effects,
  and [`augment()`](https://generics.r-lib.org/reference/augment.html)
  the data with the fitted values and residuals, or predictions to new
  data, as broom.mixed.

- [`parameters::model_parameters()`](https://easystats.github.io/parameters/reference/model_parameters.html)
  works with
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md)
  models, and with it
  [`sjPlot::tab_model()`](https://strengejacke.github.io/sjPlot/reference/tab_model.html)
  and
  [`sjPlot::plot_model()`](https://strengejacke.github.io/sjPlot/reference/plot_model.html);
  modelsummary gives a name to each random term.

### Faster

- `predict(se.fit = TRUE)` with new species: 1.3 to 1.7 times faster
  with 1500 species, because the rows of `newdata` are prepared once for
  the predictions and their standard errors. It is much faster when new
  species are on the other side of the root of the phylogeny from the
  species of the data (12 to 0.06 seconds with 1200 species in one
  simulated data set).
- [`phylo_beta()`](https://daijiang.github.io/phyr/reference/phylo_beta.md):
  1.4 to 1.9 times faster for many sites (600 sites and 300 species:
  0.03 to 0.06 seconds). `simulate(re.form = NA)` with `newdata` and a
  nested term such as `(1 | sp__@site)` works site by site, without the
  covariance matrix of all the combinations, and the standard errors of
  [`predict()`](https://rdrr.io/r/stats/predict.html) for many new
  species need less memory; same results.
- [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) with
  spatial
  ([`pglmm_mesh()`](https://daijiang.github.io/phyr/reference/pglmm_mesh.md))
  or temporal
  ([`pglmm_ar1()`](https://daijiang.github.io/phyr/reference/pglmm_ar1.md))
  terms: the checks for better local optima of each range and `rho` stop
  when they return to the solution already found, which makes these fits
  about 5 to 25% faster with the same results (log-likelihoods within
  0.001 in 2332 simulated data sets).
- Models fitted with `bayes = TRUE`:
  [`predict()`](https://rdrr.io/r/stats/predict.html) with
  `se.fit = TRUE` or `interval`, `simulate(full = TRUE)` and
  [`ranef()`](https://daijiang.github.io/phyr/reference/ranef.md) of
  spatial terms draw from the joint posterior with sparse matrices in R
  instead of starting the INLA program for each of its 15 to 80
  configurations, e.g. 0.1 instead of 12 seconds with 100 species, and 3
  instead of 29 seconds with 1000 species and a nested term (6,000
  observations). The draws have the same distribution, but are not the
  same numbers for a given seed.
- [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) with a
  mesh and a term such as `(1 | sp__@site__)`: the model with all the
  nodes of the mesh is no longer built only to decide that the one with
  the sites is faster (e.g. 25 instead of 30 seconds with 60 species, 80
  sites and 7,680 observations); same results.
- [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) with
  nested terms and thousands of species: the matrices are ordered in two
  ways before the factorizations, and the one with fewer operations is
  used, with the same likelihood and estimates (2000 species at 20
  sites: 10.7 s to 6 s for a binomial model, 6.2 s to 3.2 s for a
  gaussian one).
- [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md): fits
  of small data sets are up to 8 times faster (560 observations of 40
  species, `(1 | sp) + (1 | site)`: 0.11 s to 0.013 s for a gaussian
  model, 0.13 s to 0.03 s for a poisson one): the choice between sparse
  and dense factorizations ran garbage collections that took most of
  their time.
- Fits of
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) with
  nested terms of a mesh, or of a phylogeny in data without all the
  combinations, do not build nor keep the precision matrix of all the
  nodes any more: fits with a mesh are 1.2 to 1.6 times faster and 8 to
  39 times smaller (100 species at 100 sites: 213 MB to 5.5 MB).
  `ranef(condVar = TRUE)` of fits with `sp__@site__` is about 10 times
  faster, and `simulate(re.form = NA)` takes hundredths of a second
  instead of up to 20 seconds. `predict(se.fit = TRUE)` of these fits
  does not need the matrix either, also for new sites and combinations,
  and is 7 to 10 times faster for fits with `sp__@site__`.
- [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) with
  nested terms of a mesh (`(1 | sp__@site__)`, `(1 | sp@site__)`) in
  data without all the combinations: the parameters are estimated
  without the values of the field that no observation needs, with the
  same likelihood and estimates: fits are up to 2 times (`sp__@site__`)
  and 6 times (`sp@site__`) faster with 10% of the combinations, and
  bootstrap refits as much.
- [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) with a
  nested term of a phylogeny (`(1 | sp__@site)`, `(1 | site@sp__)`), for
  all families, when many species are not observed at many sites: the
  parameters are estimated with the phylogeny pruned at each site to the
  species observed there, with the same likelihood and estimates: fits,
  [`confint()`](https://rdrr.io/r/stats/confint.html) and bootstrap
  refits are about 2 times faster with 30% of the combinations, and up
  to 4 times with 10% (300 species at 200 sites: 2.5 s to 0.65 s).
- Gaussian
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) with a
  nested term (`(1 | sp__@site)`, `(1 | sp@site__)` with a covariance
  matrix, …) and complete data (all combinations of the two variables,
  with the same number of observations, and random intercepts of these
  variables only): the variances are estimated with the eigenvectors of
  the covariance matrix instead of sparse factorizations, with the same
  likelihood: fits are 4 to 9 times faster (300 species at 50 sites: 2.3
  s to 0.25 s), and [`confint()`](https://rdrr.io/r/stats/confint.html)
  and bootstrap refits more.
- [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) with
  nested terms of a mesh: the matrix of all the nodes is not factorized
  any more; the random effects of the nodes are computed from those at
  the sites (40 species at 60 sites: 4.6 s to 2.9 s).
- [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) with
  nested terms of a mesh (`(1 | sp@site__)`, `(1 | sp__@site__)`): the
  parameters are estimated with the values of the fields at the sites
  instead of all the nodes of the mesh, which is an exact reduction (the
  likelihood and the estimates are the same): fits are 3 to 22 times
  faster (e.g. 40 species at 60 sites, gaussian: 81 s to 5 s), and
  [`confint()`](https://rdrr.io/r/stats/confint.html) and bootstrap
  refits 20 to 40 times.
- [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md):
  faster fits, with the same estimates: 2 to 4 times for non-gaussian
  families (Laplace approximation), and up to 4 times for gaussian ones.
  The optimizer now uses the average information matrix of the variances
  (and of the range and `rho` of spatial and temporal terms) as its
  Hessian, which needs a single solve; the search for the mode of the
  random effects starts from its predicted value, and uses a
  factorization for several steps close to the mode.
- [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md): the
  log densities of the binomial (all links), beta, beta-binomial,
  negative binomial and zero-inflated families and their derivatives are
  computed in C++ (with the same results): fits are 3 to 4.5 times
  faster for `"beta"` and 2 to 3 times for `"betabinomial"`, and up to
  1.4 times for zero-inflated families.
- Crossed models with many levels in both terms
  (e.g. `(1 | sp__) + (1 | site)` with hundreds of species and sites),
  whose sparse factorizations are nearly dense, are fitted with dense
  factorizations when a timing at the start shows them to be faster: 1.5
  to 3.3 times faster for such models (e.g. 15.8 to 4.8 seconds with 200
  species at 1000 sites). `options(phyr.dense = TRUE)` or `FALSE` forces
  the choice.
- [`confint()`](https://rdrr.io/r/stats/confint.html): the profiles of
  the variances use the slopes of the profile and a Hessian carried from
  one point to the next, with 5 to 9 times fewer evaluations of the
  likelihood for models with nested terms: 1000 species at 50 sites with
  20% of the combinations, 13 s to 2 s (gaussian) and 22 s to 3.3 s
  (poisson); about 2 times faster for small data sets.
- [`pcd_pred()`](https://daijiang.github.io/phyr/reference/pcd_pred.md)
  and [`pcd()`](https://daijiang.github.io/phyr/reference/pcd.md): the
  expected PSV is averaged over all the pairs of species of each random
  community, and computed along the phylogeny without its covariance
  matrix: 3000 species and 20 sites, 12 s to 0.2 s; 5000 species and 50
  sites, 72 s to 0.5 s.
- Fits of
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) with
  `sparse = TRUE` or `method = "Laplace"` do not keep the matrices that
  can be built again: fits are about half as large (a million
  observations: 355 to 183 MB for a gaussian model; 300,000
  observations: 177 to 80 MB for a binomial one). The methods that need
  them (e.g. standard errors of predictions) build them, which takes a
  fraction of a second for 300,000 observations.
- [`simulate()`](https://rdrr.io/r/stats/simulate.html) with `newdata`
  draws the values of independent random effects without their
  covariance matrix (1500 levels: 2.5 times faster), and
  `phylo_alpha(index = "mntd")` is 2 times faster, with the same
  results.
- `pglmm(repulsion = TRUE)` with thousands of species: the diagonal of
  the inverse of the covariance matrix is computed in one pass along the
  phylogeny (fits of 8000 species at 2 sites: 0.6 s to 0.12 s, with the
  same estimates).
- [`pcd_pred()`](https://daijiang.github.io/phyr/reference/pcd_pred.md)
  with a phylogeny does not compute its correlation matrix any more
  (3000 species: 3 to 4 times faster), and the randomizations of
  `phylo_signal(method = "K")` without `se` are 1.5 to 2 times faster.
- [`predict()`](https://rdrr.io/r/stats/predict.html) with `newdata`:
  new species of `(1 | sp__@site)` at sites with the same species of the
  fit are predicted together (10 new species at 40 sites with 500
  species each: 0.12 s to 0.01 s), and the terms of the fixed effects
  are kept in the fitted model instead of computed from its data in each
  call (20 predictions with splines or polynomials and 30,000
  observations: 0.09 s to 0.01 s), which also makes marginaleffects
  faster.
- `ranef(condVar = TRUE)` of gaussian models: 1.3 to 2.1 times faster
  with nested terms or many fixed effects.
- Negative binomial models with large counts: up to 1.3 times faster
  with counts of 100,000.

### Bug fixes

- Models with `bayes = TRUE`: the standard errors of predictions, and
  simulations, of nested phylogenetic terms (`sp__@site`) at new sites
  were `NA`; predictions were wrong with `correlation.matrix = FALSE` in
  `control.fixed`.
- [`pglmm_heterogeneity()`](https://daijiang.github.io/phyr/reference/pglmm_heterogeneity.md)
  gave wrong, or negative, statistics for a response or covariates very
  far from zero, and
  [`pglmm_boot_LRT()`](https://daijiang.github.io/phyr/reference/pglmm_boot_LRT.md)
  and [`anova()`](https://rdrr.io/r/stats/anova.html) accepted models
  that are not nested for a covariate very far from zero.
- `predict(se.fit = TRUE)` and `simulate(full = TRUE)` of models fitted
  with `bayes = TRUE` and `sparse_method = "flow"` failed when no random
  term had a phylogeny.
- `bayes = TRUE` with correlated intercepts and slopes: when the
  installed INLA cannot run models defined in R (it is built for another
  version of R), the error says so, with the alternatives.
- [`performance::r2()`](https://easystats.github.io/performance/reference/r2.html)
  stops and points to
  [`rr2::R2()`](https://rdrr.io/pkg/rr2/man/R2.html): it gave the
  squared correlation of the data and the fitted values, as for a model
  without random terms.
- `ziformula`: a warning when the standard errors of its coefficients
  are smaller than possible, i.e. smaller than if the zeros from zero
  inflation were known. With `bayes = TRUE`, the credible intervals were
  ten times too narrow, without a warning, for some 0/1 data; with
  `repulsion = TRUE`, some fits are at a degenerate solution.
  `ML.init = TRUE` does not start INLA from such fits.
- `bayes = TRUE`: `bayes_options = list(quantiles = )` was an error
  after the fit; `predict(se.fit = TRUE)` and `interval` at new times or
  sites of
  [`pglmm_ar1()`](https://daijiang.github.io/phyr/reference/pglmm_ar1.md)
  and
  [`pglmm_mesh()`](https://daijiang.github.io/phyr/reference/pglmm_mesh.md)
  terms were `NA`; `marginal.summ = "mode"` gave warnings about `NaN`;
  [`plot_bayes()`](https://daijiang.github.io/phyr/reference/plot_bayes.md)
  shows the coefficients of `ziformula`.
- [`pglmm_mesh()`](https://daijiang.github.io/phyr/reference/pglmm_mesh.md)
  with coordinates named as other variables of the data (e.g. a
  covariate `x` and a response `y`):
  [`predict()`](https://rdrr.io/r/stats/predict.html) took these as the
  locations of the sites, an error. They are not used, with a message.
- Gaussian models of
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) whose
  residual variance is estimated at (nearly) zero: the optimizer could
  stop short of the optimum (in 12 of 120 simulated data sets, by up to
  1 log-likelihood unit); it now starts again from another scale.
- [`confint()`](https://rdrr.io/r/stats/confint.html) of gaussian models
  whose residual variance is estimated at (nearly) zero, e.g. with one
  observation for each level of a nested term, gave missing limits and a
  warning about a larger log-likelihood, from rounding errors.
- `random.effects` taken from a model fitted with the sparse code
  (without covariance matrices): a clear error instead of “missing value
  where TRUE/FALSE needed”.
- [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) with
  `family = "Gamma"` or `"beta"`: when a random term can take (nearly)
  all the residual variation (e.g. one observation per level of a nested
  term), the dispersion goes to zero, and the standard errors of the
  fixed effects could be wrong without a warning (in our simulations, in
  about 1 of 5 of such fits, and up to 14 times too small), because the
  search for the mode of the random effects stopped early. The fits now
  also find the optimum inside when there is one, and the Hessian of the
  standard errors, of all families, is checked, and computed again when
  it is not accurate.
- [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md):
  models with a response that is a call and no fixed term,
  e.g. `log(y) ~ (1 | sp)` or `cbind(k, n - k) ~ (1 | sp)`, no longer
  stop with “object ‘y’ not found” (nor `update(fit, . ~ . - x)`, which
  gives such formulas).
- [`pglmm_plot_ranef()`](https://daijiang.github.io/phyr/reference/pglmm-plot-re.md)
  ([`pglmm_plot_re()`](https://daijiang.github.io/phyr/reference/pglmm-plot-re.md))
  works with spatial
  ([`pglmm_mesh()`](https://daijiang.github.io/phyr/reference/pglmm_mesh.md))
  and temporal
  ([`pglmm_ar1()`](https://daijiang.github.io/phyr/reference/pglmm_ar1.md))
  terms, whose covariance matrices are those at the estimated range and
  `rho` (it stopped with “object ‘Vphy’ not found”), and draws the
  phylogeny of the sites with `add.tree.site = TRUE` (an error when the
  simulated images were shown). The species and sites of these images
  are in the order of the tips of the phylogenies beside them (they were
  not when the tips of the phylogeny were numbered in another order).
- `binomial(link = "cloglog")` with `method = "Laplace"`: the
  derivatives of the log density lost their accuracy for linear
  predictors above about 15, and were not available below -745 (rare
  values, met at bad starting points).
- `method = "Laplace"`: a search for the mode of the random effects that
  ends far from it (after a bad start, e.g. with expected counts of
  1e28) starts again from zero, instead of giving the optimizer a wrong
  log-likelihood.
- `method = "Laplace"`: a warning when the approximation breaks down at
  the estimates, mostly in zero-inflated models with few rows per group,
  some of them with only zeros (the log-likelihood is then too high, and
  the standard errors are too small or not available). These fits had
  other warnings (e.g. about complete separation), or none.

### Documentation

- [`` ?`pglmm-bayes` ``](https://daijiang.github.io/phyr/reference/pglmm-bayes.md)
  explains that the lower credible limits of small variances are too
  high in INLA, and that they do not show that a random term is needed;
  [`?simulate.communityPGLMM`](https://daijiang.github.io/phyr/reference/simulate.communityPGLMM.md),
  that DHARMa works with `bayes = TRUE`, and which parameters are fixed
  in the simulations.
- [`?pglmm`](https://daijiang.github.io/phyr/reference/pglmm.md) has a
  section on spatial and temporal terms, and
  [`?phyr`](https://daijiang.github.io/phyr/reference/phyr-package.md)
  lists all the options of the package (`phyr.ncores` and `phyr.dense`
  were missing).
  [`?pglmm_mesh`](https://daijiang.github.io/phyr/reference/pglmm_mesh.md)
  said that the standard errors of gaussian models leave out the
  uncertainty of the range: they include it.
- The vignette “Performance benchmark” has the times of this version,
  and new comparisons with glmmTMB and sdmTMB for small data, all
  families, and models of space and time.
- New vignette, “Phylogenetic, spatial and temporal models with
  pglmm()”: the spatial, temporal and space-time terms (moved from
  “Usage of pglmm()”), and a model with phylogeny, space and time in
  incomplete data, with the choice of its terms, predictions at new
  sites and maps. “Usage of pglmm()” is in the order of an analysis:
  fitting models, using the fitted models, special cases.

## phyr 1.9.8

### Changes in results

- [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md): the
  restarts for the local optima of a phylogenetic term and its
  non-phylogenetic partner (e.g. `1|sp__` and `1|sp`) could miss a
  better optimum when one of the two variances was at or near zero (in a
  re-run of the simulations of Williams et al. 2025, 12 of 14,580 data
  sets, with log-likelihoods lower than those of glmmTMB by up to 1.5).
  These restarts now also start from larger variances, and a variance at
  zero is checked with a few iterations instead of one evaluation.
  Estimates can change in such data sets (always to a higher
  likelihood); fits are up to 20% slower for small data sets.
- `bayes = TRUE`: the default prior of the variances is now
  `prior = "pc.prior.auto"`, a weakly informative penalized complexity
  prior on their standard deviations, for all families (for random
  slopes, per unit of the covariate). INLA’s default prior, which made
  the posteriors of poorly identified variances collapse onto about
  1e-4, is `prior = "inla.default"`; use it to reproduce earlier
  results.
- `bayes = TRUE`: the fixed effects no longer have shrinking priors: the
  intercept has a flat prior, and the other coefficients a normal prior
  with a standard deviation of `100 s / sd(x)`.
  `bayes_options = list(control.fixed = list(prec = 0.001, prec.intercept = 1e-4))`
  gives the former priors.
- `bayes = TRUE`, non-gaussian families: the variational Bayes
  correction of INLA applies to the same random variables with all code
  paths (the levels of the terms with at most 30 levels), so the random
  effects of these models can change slightly.
- `bayes = TRUE`, zero-inflated families with `repulsion = TRUE`:
  `ML.init = TRUE` and `control.inla = list(cmin = 0)` by default, which
  makes these fits faster and more stable.
- `REML = TRUE`, non-gaussian families: the standard errors of the fixed
  effects include the uncertainty of the variances and dispersion
  parameters, as glmmTMB (they were 3 to 4% too small for zero-inflated
  models).
- [`confint()`](https://rdrr.io/r/stats/confint.html): the profile
  intervals are computed with a looser inner tolerance, and each limit
  starts from the fit, so intervals can change in the last digits (in
  our tests by less than 1e-4 relative). For zero-inflated models, whose
  Laplace approximation can depend on the starting point, they can
  change more, and the warning that the profile found a larger
  log-likelihood may now appear.
- [`cor_phylo()`](https://daijiang.github.io/phyr/reference/cor_phylo.md):
  the default optimizer is now `method = "lbfgs"`, with the analytic
  gradient of the log-likelihood; estimates can change slightly (to as
  high or higher log-likelihoods). The bootstrap data are drawn before
  the replicates are fitted, so bootstrap results differ from earlier
  versions for the same seed; `method = "bobyqa"` gives the earlier
  fits.
- [`cor_phylo()`](https://daijiang.github.io/phyr/reference/cor_phylo.md):
  the log-likelihood (and AIC, BIC) are those of the data in their
  units, not of the standardized variates; the estimates do not change.
- [`simulate()`](https://rdrr.io/r/stats/simulate.html) of
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) and
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
  fits returns a data frame with one column per simulation, as for
  [`lm()`](https://rdrr.io/r/stats/lm.html) and `lme4`, and restores the
  random number generator when `seed` is given. Use
  [`as.matrix()`](https://rdrr.io/r/base/matrix.html) for a matrix.
- The results of
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) have
  the same form for all code paths: `convcode` is 0 on success; `s2n`
  and `s2r` are `numeric(0)` when there are no such terms; `B.se` and
  `B.cov` are named; variances at the lower bound are reported as 0.
- [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
  no longer warns when the rows of the data are not in the order of the
  tips (they are put in that order for the fit, and results are in the
  order of the data).

### New features

- `pglmm(ziformula = )`: the probability of zero inflation can depend on
  covariates, as in `glmmTMB()`, for `poisson`, `nbinomial` and
  `binomial` (logit link) models and the zero-inflated families (for
  `bayes = TRUE`, since phyr 1.9.9). The coefficients are in `zi.coef`,
  with `zi.se` and `zi.cov`;
  [`predict()`](https://rdrr.io/r/stats/predict.html),
  [`simulate()`](https://rdrr.io/r/stats/simulate.html),
  [`confint()`](https://rdrr.io/r/stats/confint.html),
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html),
  [`anova()`](https://rdrr.io/r/stats/anova.html), the likelihood ratio
  tests, emmeans (`component = "zi"`) and ggeffects support them.
- `family = "zeroinflated.binomial"` with `bayes = FALSE`.
- `samp_var` argument: known sampling variances of gaussian
  observations, for phylogenetic meta-analyses (as
  [`metafor::rma.mv()`](https://wviechtb.github.io/metafor/reference/rma.mv.html),
  and much faster with large phylogenies), and
  [`pglmm_heterogeneity()`](https://daijiang.github.io/phyr/reference/pglmm_heterogeneity.md)
  (I2 of each term, phylogenetic heritability, test of residual
  heterogeneity), also shown by
  [`summary()`](https://rdrr.io/r/base/summary.html).
- `subset`, `na.action`, `contrasts`, `offset` and zero `weights`, as in
  [`lm()`](https://rdrr.io/r/stats/lm.html),
  [`glm()`](https://rdrr.io/r/stats/glm.html) and `lme4`.
- Random terms with more than two grouping factors (`(1 | a/b/c)`,
  `(1 | a:b:c)`), slopes without intercept written as in lme4
  (`(x - 1 | sp)`), formulas given as strings, and
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md)
  without `data` (variables from the environment of the formula).
- glmmTMB family objects and names (`nbinom2()`, `beta_family()`,
  `betabinomial()`, `Gamma(link = "log")`).
- `bayes = TRUE`: all the families of `bayes = FALSE` (Gamma, beta,
  beta-binomial, the probit and cloglog links), `ML.init = TRUE` and
  prior `weights` for all families, repulsion with the sparse code,
  `B.cov` as the posterior covariance matrix, `confint(level = )` at any
  level, and [`predict()`](https://rdrr.io/r/stats/predict.html) with
  posterior standard deviations and credible intervals
  (`interval = "credible"`), also in
  [`ggeffects::ggpredict()`](https://strengejacke.github.io/ggeffects/reference/ggpredict.html).
- [`update()`](https://rdrr.io/r/stats/update.html) method,
  [`weights()`](https://rdrr.io/r/stats/weights.html),
  [`extractAIC()`](https://rdrr.io/r/stats/extractAIC.html) (so
  [`drop1()`](https://rdrr.io/r/stats/add1.html) and
  [`step()`](https://rdrr.io/r/stats/step.html) work with ML fits),
  `as.data.frame(ranef())`, and ggeffects (`ggpredict()`,
  `predict_response()`) and insight support.
- [`confint()`](https://rdrr.io/r/stats/confint.html),
  [`pglmm_boot_LRT()`](https://daijiang.github.io/phyr/reference/pglmm_boot_LRT.md)
  and `cor_phylo(boot = )` run in parallel with `ncores` (new for
  [`confint()`](https://rdrr.io/r/stats/confint.html) and
  [`cor_phylo()`](https://daijiang.github.io/phyr/reference/cor_phylo.md);
  default `getOption("phyr.ncores", 1)`): forked processes on Linux, R
  sessions on macOS and Windows, or a plan of the future package. The
  results do not depend on how they are run.
- Errors and warnings name the function you called, and all conditions
  have classes (`phyr_error`, `phyr_warning`, `phyr_message`, and
  `phyr_message_hint`, `phyr_message_rows_dropped`,
  `phyr_message_obs_term`, `phyr_message_boundary`,
  `phyr_warning_species_dropped` for routine notices), so they can be
  caught or muffled.
- [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) checks
  the data before fitting, with clear errors for missing species,
  mismatched labels (e.g. “sp 1” vs “sp1”), malformed `cov_ranef`,
  infinite values, and responses that the family cannot take.

### Faster

- [`confint()`](https://rdrr.io/r/stats/confint.html) is 1.2 to 1.6
  times faster on one core, and about 2 to 3 times faster with 4 cores.
- [`cor_phylo()`](https://daijiang.github.io/phyr/reference/cor_phylo.md)
  is 3 to 9 times faster with the new default `method = "lbfgs"`.

### Bug fixes

- `pglmm_boot_LRT(ncores > 1)` crashed on macOS with Apple’s Accelerate
  BLAS (forked processes); it now uses R sessions there.
- `cor_phylo(boot = )` gave different results depending on whether
  future.apply was installed.
- `pglmm(method = "Laplace", repulsion = TRUE)`: the mode of the random
  effects could be a saddle point, giving wrong estimates without a
  warning.
- `simulate(newdata = )` of models with repulsion drew from the
  phylogenetic covariance matrix instead of its inverse.
- Maximum likelihood Laplace fits could stop at a worse local optimum (a
  variance at zero); they now restart from the corners as the first
  stage did.
- Zero-inflated and beta models no longer fail from the default starting
  values, and beta models fitted by REML no longer stop at the starting
  values.
- Standard errors of negative binomial models of very large counts,
  deviance residuals of beta and beta-binomial models, and the standard
  errors of the mean of zero-inflated models (which now include the
  uncertainty of `zi`) were wrong.
- [`phylo_signal()`](https://daijiang.github.io/phyr/reference/phylo_signal.md)
  matched a named vector given with `data` by position, not by name.
- [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
  used covariates found outside `data` in the wrong order when the rows
  were not in the order of the tips, and fitted the random terms of a
  formula given as a string.
- `random.effects` lists: random terms in the formula were silently
  ignored (now an error), and the phylogenetic and non-phylogenetic
  terms were not paired for the restarts.
- [`anova()`](https://rdrr.io/r/stats/anova.html) and
  [`pglmm_boot_LRT()`](https://daijiang.github.io/phyr/reference/pglmm_boot_LRT.md)
  refit the data of the fit, not the data object as it is when they are
  called.
- Binary responses with case weights no longer get an observation-level
  term; observation-level terms written as `(1 | id)` are recognized.
- `bayes = TRUE`: binomial responses given as
  [`cbind()`](https://rdrr.io/r/base/cbind.html) of expressions, columns
  of the data with the names of internal objects, the order of the
  initial values with `sparse = FALSE`, the names and columns of the
  credible intervals, the `Pvalue` column of
  [`fixef()`](https://daijiang.github.io/phyr/reference/fixef.md)
  (removed: it was not a p-value), samples that ignored
  [`set.seed()`](https://rdrr.io/r/base/Random.html),
  `simulate(re.form = NA)` with correlated fixed effects, and several
  smaller issues.
- [`cor_phylo()`](https://daijiang.github.io/phyr/reference/cor_phylo.md):
  covariance matrices with columns not in the order of their rows,
  settings given as variables, and covariates or measurement errors of
  variables that are not variates.
- Loading phyr no longer attaches INLA; code that used INLA after
  loading only phyr needs
  [`library(INLA)`](https://rdrr.io/r/base/library.html).
- Many clearer errors, e.g. for `cov_ranef` that is not a named list of
  phylogenies or covariance matrices, duplicated tip labels, unrooted
  phylogenies (a warning), `repulsion` of the wrong length, and distance
  matrices given to the diversity functions.

### Documentation

- [`?pglmm`](https://daijiang.github.io/phyr/reference/pglmm.md) is
  shorter: the details of the families, of how models are fitted and of
  the Bayesian fits are in the new topics
  [`?"pglmm-families"`](https://daijiang.github.io/phyr/reference/pglmm-families.md),
  [`?"pglmm-engines"`](https://daijiang.github.io/phyr/reference/pglmm-engines.md)
  and
  [`?"pglmm-bayes"`](https://daijiang.github.io/phyr/reference/pglmm-bayes.md).
  All help pages have examples.
- The vignette “Usage of pglmm()” starts with the data and a first
  model; the README no longer lists the changes of each version (see
  this file).
- [`?pglmm`](https://daijiang.github.io/phyr/reference/pglmm.md), the
  vignette and the README say when to use `bayes = TRUE`: both fits give
  similar estimates, and `bayes = FALSE` is faster at all sizes, so use
  INLA for posterior distributions, not for large data.

## phyr 1.9.7

phyr 1.9.7 was released on GitHub only, as phyr 1.5.0 to 1.9.3 below.
This section lists the changes since 1.9.3. Some results change: see
“Changes in results” first.

### Changes in results

- [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md),
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
  and
  [`prep_dat_pglmm()`](https://daijiang.github.io/phyr/reference/prep_dat_pglmm.md):
  `standardize_cov` is now `"diag"` (the new default), `"det"` or
  `"none"`. With `"diag"`, each covariance matrix of `cov_ranef` (and
  the covariance matrix of each phylogeny) is divided by its mean
  diagonal; for an ultrametric tree, this is its correlation matrix,
  `ape::vcv(tree, corr = TRUE)`. The default was to divide it by its
  maximum and scale it to a determinant of one (now `"det"`), whose mean
  diagonal grows with the number of species (about 4 for 20 species, in
  the hundreds for a few thousand), so that the variance of `1|sp__`
  shrank with the size of the tree and was not comparable with that of
  `1|sp` or with glmmTMB, brms and MCMCglmm without multiplying it by
  `scale_factors`. The variances of terms with a covariance matrix
  (`s2r`, `s2n`,
  [`VarCorr()`](https://daijiang.github.io/phyr/reference/VarCorr.md),
  [`confint()`](https://rdrr.io/r/stats/confint.html),
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html)) are now
  the variances of an average level, and their `scale_factors` are 1.
  The log-likelihood, AIC, fixed effects,
  [`ranef()`](https://daijiang.github.io/phyr/reference/ranef.md) and
  predictions do not change. With `repulsion = TRUE`, the inverse of the
  matrix is also scaled to a mean diagonal of one. Use
  `standardize_cov = "det"` to reproduce earlier results, Ives and
  Helmus (2011) and pez; `TRUE` and `FALSE` still work, as `"det"` and
  `"none"`. The variances on the new scale change the meaning of
  `s2.init` for these terms with `sparse = FALSE`, and of priors on them
  with `bayes = TRUE`.
- [`pglmm_profile_LRT()`](https://daijiang.github.io/phyr/reference/pglmm-profile-LRT.md):
  `LR` is now the likelihood ratio statistic, twice the difference of
  the log-likelihoods (it was the difference itself, while the p-value
  was computed from twice that). For several variances tested at once
  (`re.number` of length \> 1), the p-value comes from the
  chi-bar-square mixture of chi-square distributions with 0 to `df`
  degrees of freedom, instead of a chi-square with `df` degrees of
  freedom; it is 1 only for a statistic of zero. The result has the
  `method` of the test (`"conditional"` or `"profile"`), and the printed
  summary says which. Conditional tests of a model with other random
  terms warn that they are anticonservative.
- [`pglmm_boot_LRT()`](https://daijiang.github.io/phyr/reference/pglmm_boot_LRT.md):
  statistics below 1e-6 count as zero, so that an observed statistic of
  zero gives a p-value of 1.
- [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md):
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
  [`residuals()`](https://rdrr.io/r/stats/residuals.html),
  [`predict()`](https://rdrr.io/r/stats/predict.html),
  [`simulate()`](https://rdrr.io/r/stats/simulate.html) and
  [`model.frame()`](https://rdrr.io/r/stats/model.frame.html) return
  values in the order of the rows of the data, named by species (they
  were in the order of the tips of the phylogeny). DHARMa residuals use
  them together, and are unchanged. The elements of the fit (`Y`, `X`,
  `mu`, `data`, and
  [`pglmm_predicted_values()`](https://daijiang.github.io/phyr/reference/pglmm-predicted-values.md))
  stay in the order of the tips.
- `bayes = TRUE`: the variances of the random terms summarize the
  posteriors of the variances (1 / precision): their means and modes
  were 1 / the means and modes of the precisions, which are smaller.
  With the default priors (`prior = "inla.default"`), a warning says
  when the posterior of a variance is about its prior (log-gamma(1,
  5e-5) on the precision, which puts most of its weight on variances
  near 1e-4), so that the estimate is set by the prior;
  `prior = "pc.prior.auto"` (gaussian and binomial models) or
  `"pc.prior"` are weakly informative alternatives. The dispersion
  parameter of negative binomial models and the probability of zero
  inflation are summarized from their own posteriors.
  [`simulate()`](https://rdrr.io/r/stats/simulate.html) draws the means
  from the marginals of the linear predictor.
- [`logLik()`](https://rdrr.io/r/stats/logLik.html) of PQL fits
  (`method = "PQL"`, or `sparse = FALSE` for binomial and poisson
  models) warns that it cannot be used to compare models, e.g. in
  [`AIC()`](https://rdrr.io/r/stats/AIC.html) and
  [`BIC()`](https://rdrr.io/r/stats/AIC.html): it is the log-likelihood
  of the working gaussian model.
- [`sigma()`](https://rdrr.io/r/stats/sigma.html) gives the dispersion
  parameter as [`glmmTMB::sigma()`](https://rdrr.io/r/stats/sigma.html):
  `theta` for negative binomial models, `phi` for beta and beta-binomial
  models, and 1 for binomial, poisson and zero-inflated poisson models.
- `s2.init` values of zero are raised to 1e-4 (a variance of zero cannot
  move away from it); negative and missing values are an error. `B.init`
  of the wrong length is an error (before, it was ignored, or failed
  later).
- Fixed effects are estimated for centered and scaled columns of the
  model matrix by all engines (sparse and dense, gaussian, Laplace and
  PQL), and transformed back to the scale of the data (coefficients,
  their covariance and the REML log-likelihood). Estimates do not
  change, except for covariates with a large mean (e.g. years,
  coordinates in meters), where the Laplace standard errors were wrong
  by orders of magnitude and other fits failed. Unused levels of factors
  are dropped, as by [`lm()`](https://rdrr.io/r/stats/lm.html) and lme4.
- The dense code (`sparse = FALSE`) uses a relative tolerance of 1e-10
  by default, and its default `s2.init` for gaussian models is relative
  to the residual variance (an absolute one could stop at a worse
  optimum for responses with a large scale). Dense PQL warns when its
  iterations do not converge. PQL fits no longer count a residual
  variance for binomial and poisson models (one fewer degree of freedom
  in [`logLik()`](https://rdrr.io/r/stats/logLik.html),
  [`AIC()`](https://rdrr.io/r/stats/AIC.html) and
  [`BIC()`](https://rdrr.io/r/stats/AIC.html)).
- [`cor_phylo()`](https://daijiang.github.io/phyr/reference/cor_phylo.md):
  - `d = lower_d + exp(par)`, so that `lower_d` is a lower bound of the
    phylogenetic signal; before, the optimizers could cross it, and
    different optimizers stopped at different places near it.
  - BIC uses log(n) (it used log(n / pi)).
  - Intercepts and their standard errors are on the scale of the data
    (they were mean(X) + b0, and ignored the covariances with the
    slopes, an error inherited from
    [`ape::corphylo()`](https://rdrr.io/pkg/ape/man/corphylo.html)), and
    estimates with covariates on any variate but the last are matched to
    the right names. Bootstrap data are simulated on the scale of the
    data (the slopes were shrunk by 1 / sd(U)).
  - Constant covariates are dropped with a message (they crashed it),
    and tips of the phylogeny without data are dropped with a message.
- `match_comm_tree(comm_2 = )`: the phylogeny keeps the species of
  either community (the union), and both communities get columns for all
  its tips.
  [`pcd_pred()`](https://daijiang.github.io/phyr/reference/pcd_pred.md)
  returns the species pool, and
  [`pcd()`](https://daijiang.github.io/phyr/reference/pcd.md) checks
  that the species of `comm` are in it.
- [`pcd()`](https://daijiang.github.io/phyr/reference/pcd.md) and
  [`pcd_pred()`](https://daijiang.github.io/phyr/reference/pcd_pred.md)
  use the covariances of the whole phylogeny, as
  [`psv()`](https://daijiang.github.io/phyr/reference/psd.md) (before,
  they pruned the phylogeny to the species of the communities, so a
  phylogeny and its var-cov matrix gave different PCD); the species pool
  is all columns of `comm`.
  [`pcd()`](https://daijiang.github.io/phyr/reference/pcd.md) no longer
  prints its progress by default (`verbose = FALSE`).
- [`psd()`](https://daijiang.github.io/phyr/reference/psd.md) names the
  expected variance of PSR `PSR_vars` (both were named `vars`).
- [`phylo_signal()`](https://daijiang.github.io/phyr/reference/phylo_signal.md):
  lambda of trees that are not ultrametric is searched up to 1, as in
  phytools (it stopped at an artificial limit).
- Pearson residuals (`residuals(type = "pearson")`) use the variance
  function of the family with its estimated dispersion, including the
  overdispersion of beta-binomial models (which those of glmmTMB do
  not); new working residuals.
- [`simulate()`](https://rdrr.io/r/stats/simulate.html) returns
  proportions for binomial proportions given with weights, as lme4 (it
  returned numbers of successes, so that DHARMa residuals were wrong).
- [`anova()`](https://rdrr.io/r/stats/anova.html) refits REML models by
  ML whenever the models do not all use REML (it compared a restricted
  log-likelihood with an ML one when the fixed effects were the same).
- `predict(newdata = )` uses the contrasts of the fit (it used the
  current `options("contrasts")`).

### New features

- `predict(newdata = , cov_ranef = )`: species of phylogenetic terms
  (`(1 | sp__)`, `(x | sp__)`, `(1 | sp__@site)`, …) that were not in
  the data are predicted from the phylogeny: the best linear unbiased
  predictions from the random effects of the species of the data, with
  their standard errors (`se.fit = TRUE`), instead of zero. `cov_ranef`
  gives a phylogeny (or covariance matrix) with the species of the fit
  and the new ones.
- [`predict()`](https://rdrr.io/r/stats/predict.html) and
  [`simulate()`](https://rdrr.io/r/stats/simulate.html) accept `re.form`
  formulas with some of the random terms (e.g. `~ (1 | site)`, written
  as in the names of
  [`ranef()`](https://daijiang.github.io/phyr/reference/ranef.md)):
  predictions with these terms only, and simulations conditional on them
  with new values of the others.
- `simulate(newdata = )` (models fitted with `bayes = FALSE`): responses
  for the rows of `newdata`, conditional on the estimated random effects
  (`re.form = NULL`), with new values of the random effects of the
  levels of `newdata` drawn with their covariances, including the
  phylogenetic ones (`re.form = NA`), or conditional on some terms.
- Offsets in gaussian models (sparse and dense code), as `lmer()`: the
  model is fitted to y - offset, and the offset is included in the
  fitted values, predictions and simulations.
- `tidy(labels = "broom.mixed")`: standard deviations of the random
  terms named as by broom.mixed (`group`, `sd__(Intercept)`,
  `sd__Observation`), to combine results of phyr and lme4 or glmmTMB.
- [`sigma()`](https://rdrr.io/r/stats/sigma.html) and
  [`deviance()`](https://rdrr.io/r/stats/deviance.html) methods;
  [`glance()`](https://generics.r-lib.org/reference/glance.html) gives
  `sigma` for all families.
- [`nobs()`](https://rdrr.io/r/stats/nobs.html) is the number of rows
  used in the fit. The printed summary gives the numbers of observations
  and of levels of the grouping variables.
- [`pglmm_plot_ranef()`](https://daijiang.github.io/phyr/reference/pglmm-plot-re.md)
  accepts a fitted model as its first argument, and works with
  `bayes = TRUE, sparse = TRUE` fits.
- Package help page
  ([`?phyr`](https://daijiang.github.io/phyr/reference/phyr-package.md)),
  documenting the options of phyr.

### Clearer errors and messages

- Messages for rows dropped because of missing values, and for the ML
  refits of REML models in
  [`pglmm_boot_LRT()`](https://daijiang.github.io/phyr/reference/pglmm_boot_LRT.md).
- Errors that name the problem:
  - aliased columns of the model matrix;
  - complete separation of binomial data;
  - levels of factors of the fixed effects whose responses are all 0 (or
    all successes) in binomial, beta-binomial, poisson and negative
    binomial models;
  - non-integer binomial successes;
  - zero-inflated binomial models with `bayes = FALSE` (they need
    `bayes = TRUE`);
  - `family` that is neither a string nor a family object (with a hint
    when the data frame was given as the second argument of
    [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md));
  - models without fixed effects; the `level` of prediction intervals;
    the length of `s2.init`; `re.number` of
    [`pglmm_profile_LRT()`](https://daijiang.github.io/phyr/reference/pglmm-profile-LRT.md),
    which is now required.
- [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) drops
  rows with missing weights, and
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
  drops rows with missing predictors (and their tips).
- Covariance matrices are standardized without a warning.
- [`phylo_signal()`](https://daijiang.github.io/phyr/reference/phylo_signal.md)
  stops with a message for K with zero-length tip branches and no `se`
  (it returned NA).
- [`psv()`](https://daijiang.github.io/phyr/reference/psd.md) and the
  functions using
  [`align_comm_V()`](https://daijiang.github.io/phyr/reference/align_comm_V.md)
  stop for duplicated tip labels or duplicated names of covariance
  matrices.

### Other bug fixes

- `bayes = TRUE`: [`simulate()`](https://rdrr.io/r/stats/simulate.html)
  adds residual errors to gaussian models, draws new random effects with
  `re.form = NA` and includes offsets; zero-inflated models:
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
  `predict(type = "response")` and
  [`residuals()`](https://rdrr.io/r/stats/residuals.html) use the mean
  of the response, and [`family()`](https://rdrr.io/r/stats/family.html)
  works;
  [`plot_bayes()`](https://daijiang.github.io/phyr/reference/plot_bayes.md)
  works for negative binomial and zero-inflated models;
  `predict(newdata = )` works with `sparse = TRUE`.
- [`pglmm_is_singular()`](https://daijiang.github.io/phyr/reference/pglmm_is_singular.md)
  flagged gaussian fits of responses with a large scale.
- The log-likelihood of PQL fits was -Inf for counts above 170 and NaN
  for large linear predictors.
- [`predict()`](https://rdrr.io/r/stats/predict.html) without `newdata`
  gives the same fit with and without `se.fit` and `interval`.

### Removed and internal changes

- [`communityPGLMM.profile.LRT()`](https://daijiang.github.io/phyr/reference/phyr-defunct.md),
  [`communityPGLMM.matrix.structure()`](https://daijiang.github.io/phyr/reference/phyr-defunct.md)
  and
  [`communityPGLMM.predicted.values()`](https://daijiang.github.io/phyr/reference/phyr-defunct.md),
  removed after CRAN phyr 1.1.3, are defunct, with errors naming their
  replacements.
- Requires Matrix \>= 1.6-0 and ape \>= 5.5. utils and parallel are in
  Imports; four unused suggested packages were dropped, and broom.mixed
  is suggested.
- Tests that compare with other packages (lme4, glmmTMB, phylolm) are
  skipped on CRAN.

## phyr 1.9.3

- Clearer errors for covariance matrices in `cov_ranef` (and
  phylogenies) that cannot be used. Instead of only saying that the
  matrix is not positive definite, the error says why, in plain words,
  names the levels at fault, and suggests a fix:
  - levels with identical rows (e.g. species with the same trait values,
    or tips joined by branches of length zero);
  - levels that are (almost) combinations of others (e.g. a Gaussian
    kernel, or `T %*% t(T)` with fewer traits than species);
  - matrices that are not valid covariance matrices (e.g. similarities
    computed as 1 - distance);
  - matrices that are not symmetric, or that have missing values or
    variances of zero.

  Phylogenies with tips joined by branches of length zero now get this
  error too. Before, they gave “A covariance matrix in cov_ranef is not
  positive definite” without naming the variable.
- Covariance matrices in `cov_ranef` and `random.effects` that are not
  symmetric are now an error. Before, a matrix that was not symmetric
  but otherwise usable was accepted, and only its upper triangle was
  used.
- [`tidy()`](https://generics.r-lib.org/reference/tidy.html) and
  [`glance()`](https://generics.r-lib.org/reference/glance.html) methods
  for the results of
  [`phylo_signal()`](https://daijiang.github.io/phyr/reference/phylo_signal.md),
  which return them as one-row data frames:
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) gives the
  estimate of lambda or K with the statistic, p-value and name of its
  test, and
  [`glance()`](https://generics.r-lib.org/reference/glance.html) gives
  the number of species, `sig2`, the log-likelihoods and the number of
  randomizations. The columns are the same for lambda and K, so the
  results of several traits can be combined with
  [`rbind()`](https://rdrr.io/r/base/cbind.html).
- [`cor_phylo()`](https://daijiang.github.io/phyr/reference/cor_phylo.md)
  is faster and finds the optimum more reliably:
  - The log-likelihood is computed from one Cholesky factorization of
    the covariance matrix, instead of inverting it and computing two LU
    decompositions, and the covariance matrix is built once per pair of
    variates, with fewer powers: each evaluation is 4 to 15 times
    faster, with the same value to rounding. `rcond_threshold` now
    applies to the reciprocal condition number estimated from the
    Cholesky factor, and covariance matrices that are not positive
    definite are rejected; before, a fit could end on such a matrix, and
    bootstrapping then failed with “Choleski decomposition failed during
    bootstrapping-matrices setup”.
  - The default `method` is now `"bobyqa"` (it was `"nelder-mead-r"`),
    and the new argument `restart = TRUE` restarts the optimizer from
    its solution, alternating with another method, until the
    log-likelihood stops improving, also for bootstrap replicates. One
    run of either optimizer could stop far from the optimum: in
    simulations, Nelder-Mead stopped 56 log-likelihood units below it
    with 500 species, and at the iteration limit 278 units below it with
    three variates, and bobyqa gave a correlation of 0.08 instead of
    0.46 with 50 species. With restarts, both reach the optimum. Results
    can change: fits that had converged change in their last digits, and
    fits that had not converged can change a lot.
    `restart = FALSE, method = "nelder-mead-r"` gives the fits of
    earlier versions (and of
    [`ape::corphylo()`](https://rdrr.io/pkg/ape/man/corphylo.html)).
  - 500 species and two variates: 105 s before, 4.5 s now; on the
    simulation of the example of
    [`ape::corphylo()`](https://rdrr.io/pkg/ape/man/corphylo.html) with
    500 species, 45.6 s before, 5.2 s now, and 18.5 s with
    [`ape::corphylo()`](https://rdrr.io/pkg/ape/man/corphylo.html); 20
    bootstrap replicates of 50 species: 6 s before, with 4 that did not
    converge, and 3.1 s now, all converged.
- New
  [`phylo_alpha()`](https://daijiang.github.io/phyr/reference/phylo_alpha.md):
  several phylogenetic alpha diversity indices of each site in one call,
  as one data frame: Faith’s PD, phylogenetic endemism (PE, Rosauer et
  al. 2009), MPD, MNTD, VPD (variance of pairwise distances), PSV, PSR,
  PSE and PSC (`index`; PD, MPD and MNTD by default, all with
  `index = "all"`). `abundance = TRUE` weights MPD, MNTD and VPD by
  species abundances; abundance-weighted MPD uses pairs of different
  species (de Bello et al. 2016), unlike
  `picante::mpd(abundance.weighted = TRUE)`, which also counts each
  species with itself. `standardize = TRUE` adds the null mean, standard
  deviation and standardized effect size (`_mean`, `_sd`, `_ses`): exact
  for PD, MPD, PSV and PSR (as
  [`pd()`](https://daijiang.github.io/phyr/reference/pd.md) and
  [`mpd()`](https://daijiang.github.io/phyr/reference/mpd.md)), and for
  the other indices from `reps` randomizations that shuffle species
  across the pool (picante’s “taxa.labels” null model; `MNTD_ses` is
  minus NTI). 99 randomizations of MNTD and PE for 1000 sites of a
  4000-species pool take 8 s
  ([`picante::ses.mntd()`](https://rdrr.io/pkg/picante/man/ses.mntd.html):
  4 s for 100 sites). `tree` can be a phylogeny, a var-cov matrix (all
  but PD) or a distance matrix (MPD, MNTD, VPD). The values are those of
  [`pd()`](https://daijiang.github.io/phyr/reference/pd.md),
  [`mpd()`](https://daijiang.github.io/phyr/reference/mpd.md),
  [`psd()`](https://daijiang.github.io/phyr/reference/psd.md) and
  [`picante::mntd()`](https://rdrr.io/pkg/picante/man/mntd.html); all
  indices for 1000 sites of a 4000-species pool, with exact standardized
  values, take 0.4 s
  ([`picante::mntd()`](https://rdrr.io/pkg/picante/man/mntd.html) alone:
  0.5 s for 100 sites). For phylogenetic diversity based on Hill
  numbers, see the hillR package.
- New
  [`phylo_beta()`](https://daijiang.github.io/phyr/reference/phylo_beta.md):
  phylogenetic beta diversity between each pair of sites (`dist`
  objects) or among all sites (`pairwise = FALSE`), for one or several
  indices in one call (`index`, or `index = "all"`):
  - `"phylosor"` (the default): 1 - PhyloSor, from the branch lengths
    sites share (rooted PD); with `partition = TRUE`, its turnover and
    nestedness components (Leprieur et al. 2012). The values of
    [`betapart::phylo.beta.pair()`](https://rdrr.io/pkg/betapart/man/phylo.beta.pair.html)
    and
    [`betapart::phylo.beta.multi()`](https://rdrr.io/pkg/betapart/man/phylo.beta.multi.html),
    and of
    [`picante::phylosor()`](https://rdrr.io/pkg/picante/man/phylosor.html)
    (which returns PhyloSor, a similarity). With `abundance = TRUE`,
    each branch is weighted by the abundance of the species below it:
    the phylogenetic Bray-Curtis dissimilarity, with its balanced
    variation and abundance gradient components (Baselga 2013; as
    [`betapart::beta.pair.abund()`](https://rdrr.io/pkg/betapart/man/beta.pair.abund.html)
    and
    [`betapart::beta.multi.abund()`](https://rdrr.io/pkg/betapart/man/beta.multi.abund.html)
    on a star phylogeny).
  - `"unifrac"`: unweighted UniFrac, with the same partition; the values
    of betapart (`index.family = "jaccard"`) and
    [`picante::unifrac()`](https://rdrr.io/pkg/picante/man/unifrac.html).
    With `abundance = TRUE`, the (normalized) weighted UniFrac of
    Lozupone et al. (2007), on relative abundances (the values of
    [`GUniFrac::GUniFrac()`](https://rdrr.io/pkg/GUniFrac/man/GUniFrac.html),
    `d_1`, on the phylogeny pruned to the species of the community
    data), without components or a multiple-site version.
  - `"pcd"`: PCD from
    [`pcd()`](https://daijiang.github.io/phyr/reference/pcd.md)
    (arguments such as `expectation` and `reps` are passed to it), with
    all sites in the result (NA for sites without species), and with
    `partition = TRUE` its compositional and phylogenetic components
    (PCDc and PCDp, whose product is PCD).

  Several indices give a named list of `dist` objects
  (e.g. `phylosor_turnover`, `phylosor_nestedness`, `phylosor`,
  `unifrac`), or with `long = TRUE` one data frame with a row per pair
  of sites. One pass over the tree gives the shared branch lengths of
  all pairs of sites for both PhyloSor and UniFrac (betapart and picante
  prune the tree for each pair): 0.004 s for 100 sites of a 2000-species
  pool (betapart 14 s, picante 11 s), and 0.5 s for 500 sites of a
  20000-species pool, with or without abundances (PhyloMeasures,
  presence/absence only: 30 s).
- New article, *Phylogenetic diversity: alpha and beta*
  ([`vignette("phylo-diversity")`](https://daijiang.github.io/phyr/articles/phylo-diversity.md)):
  which index to use for what, standardized effect sizes and null
  models, abundance weighting, and rooted versus pruned phylogenies for
  beta diversity.
- New [`pd()`](https://daijiang.github.io/phyr/reference/pd.md): Faith’s
  phylogenetic diversity (PD) of each site, rooted (with the branches to
  the root, the default, as
  [`picante::pd()`](https://rdrr.io/pkg/picante/man/pd.html)) or
  unrooted (`include.root = FALSE`), and, by default, its exact mean and
  standard deviation when the species of a site are drawn at random from
  the species pool, and its standardized effect size (`PD_ses`). The
  moments are computed from the phylogeny, in time proportional to the
  number of distinct clade sizes squared plus the sum of the depths of
  the edges, instead of from randomizations
  ([`picante::ses.pd()`](https://rdrr.io/pkg/picante/man/ses.pd.html):
  115 s for 20 sites of a 2000-species pool with 999 runs;
  [`pd()`](https://daijiang.github.io/phyr/reference/pd.md): 0.005 s,
  and 0.6 s for 500 sites of a 20000-species pool). Tested against all
  possible communities of small pools; the same values as
  [`picante::pd()`](https://rdrr.io/pkg/picante/man/pd.html) and, for
  unrooted PD, as the PhyloMeasures package. Sites whose PD cannot vary
  (e.g. one species on an ultrametric tree) get a standard deviation of
  zero and a `PD_ses` of NA, instead of one from rounding errors.
- New [`mpd()`](https://daijiang.github.io/phyr/reference/mpd.md): mean
  pairwise phylogenetic distance (MPD) of each site and, by default, its
  exact mean and standard deviation when the species of a site are drawn
  at random from the species pool, its standardized effect size
  (`MPD_ses`) and the net relatedness index (`NRI = -MPD_ses`). This
  replaces randomizations
  (e.g. [`picante::ses.mpd()`](https://rdrr.io/pkg/picante/man/ses.mpd.html),
  38 s for 50 sites of a 4000-species pool with 999 runs) by exact
  values (0.3 s for 500 sites), the same as those of the PhyloMeasures
  package (Tsirogiannis & Sandel 2016), which is no longer on CRAN.
  `tree` can be a phylogeny, a var-cov matrix or a distance matrix.
- The expected variances of PSV and PSR (`vars` in
  [`psv()`](https://daijiang.github.io/phyr/reference/psd.md),
  [`psr()`](https://daijiang.github.io/phyr/reference/psd.md) and
  [`psd()`](https://daijiang.github.io/phyr/reference/psd.md)) were
  wrong, and are now exact. The formula of Helmus et al. (2007, eq. 3
  and Appendix B, eq. B4), also used by
  [`picante::psv()`](https://rdrr.io/pkg/picante/man/psd.html), counts
  only part of the covariances between pairs of species that share a
  species (in B4, only pairs sharing their first species), so the
  variance depended on the order of the species (by a factor of 2 in an
  example with 10 of 40 species), and was too small or too large: for
  the example data `comm_a`, the standard deviations were 25-30% too
  small, so that standardized effects looked stronger than they are. The
  new variances equal the variances over all possible communities of
  each richness, do not depend on the order of the species, and also
  hold with `scale.vcv = FALSE` (before, the variance assumed a diagonal
  of ones, and could be negative). The values of PSV, PSR, PSE and PSC
  do not change.
- [`psv()`](https://daijiang.github.io/phyr/reference/psd.md),
  [`psr()`](https://daijiang.github.io/phyr/reference/psd.md),
  [`pse()`](https://daijiang.github.io/phyr/reference/psd.md),
  [`psc()`](https://daijiang.github.io/phyr/reference/psd.md),
  [`psd()`](https://daijiang.github.io/phyr/reference/psd.md) and
  [`psv.spp()`](https://daijiang.github.io/phyr/reference/psd.md) are
  faster, and give the same values as before (to about 1e-13):
  - [`psc()`](https://daijiang.github.io/phyr/reference/psd.md) is in
    C++ (43 s before, 1.7 s now, for 4000 species x 1000 sites); it gets
    a `cpp` argument, like the other functions (`cpp = FALSE` runs the
    original R code).
  - [`psd()`](https://daijiang.github.io/phyr/reference/psd.md) builds
    the var-cov matrix of the phylogeny once and computes all metrics in
    one pass over it (80 s before, 1.6 s now, for 4000 species x 1000
    sites). Before, it built the matrix four times and computed PSV
    twice.
  - [`psv.spp()`](https://daijiang.github.io/phyr/reference/psd.md) gets
    the PSV of each site without each species from the sums of the site
    (8.7 s before, 0.01 s now, for 500 species x 200 sites).
  - The expected variances of PSV use memory proportional to the number
    of species instead of making several copies of the var-cov matrix.
- [`psv()`](https://daijiang.github.io/phyr/reference/psd.md) and co.
  check their input and give clear errors instead of wrong values or
  obscure errors:
  - missing values (`NA`) in the community data are an error naming the
    sites. Before, they gave “negative length vectors are not allowed”
    ([`psv()`](https://daijiang.github.io/phyr/reference/psd.md),
    [`pse()`](https://daijiang.github.io/phyr/reference/psd.md)) or a
    value with `SR = NA`
    ([`psc()`](https://daijiang.github.io/phyr/reference/psd.md)).
    Negative values are an error.
  - community data or covariance matrices without species names, and no
    species in common with the phylogeny, are errors. Before, all values
    were `NA`.
  - species of the community data that are not in the phylogeny are
    dropped with a message (before, silently).
  - covariance matrices given as `tree` must be square and symmetric.
- Bug fixes in
  [`psv()`](https://daijiang.github.io/phyr/reference/psd.md) and co.:
  - a covariance matrix given as `tree` is now scaled to correlations
    when `scale.vcv = TRUE` (the default), as a phylogeny is. Before, it
    was used as given, so `psv(comm, vcv(tree))` was not bounded by 1
    and differed from `psv(comm, tree)`.
  - with phylogenies of more than 5000 tips, `prune.tree = FALSE`
    silently pruned the phylogeny, which measures covariances from the
    common ancestor of the species in the community data instead of from
    the root, and changes PSV, PSE and PSC (by up to 0.5 in an example
    with species of one clade). Now the phylogeny is pruned and the
    covariances are shifted by the depth of that ancestor, which gives
    exactly the matrix of the whole phylogeny (see
    [`align_comm_V()`](https://daijiang.github.io/phyr/reference/align_comm_V.md)),
    for phylogenies of any size, without building the var-cov matrix of
    all tips.
  - one site given as a vector named by species gave an error with
    `cpp = TRUE` (“invalid ‘row.names’ length”), and
    [`psd()`](https://daijiang.github.io/phyr/reference/psd.md) gave an
    error with `cpp = FALSE`. Some small data sets (two sites, three
    species) also gave this error.
- [`pcd()`](https://daijiang.github.io/phyr/reference/pcd.md) is about
  10 times faster and
  [`pcd_pred()`](https://daijiang.github.io/phyr/reference/pcd_pred.md)
  2 to 4 times faster, with the same values (and the same random draws)
  as before. [`pcd()`](https://daijiang.github.io/phyr/reference/pcd.md)
  factors the var-cov matrix of each site once, instead of inverting two
  matrices for each pair of sites; both use Cholesky factors instead of
  inverses.
- [`pcd()`](https://daijiang.github.io/phyr/reference/pcd.md) and
  [`pcd_pred()`](https://daijiang.github.io/phyr/reference/pcd_pred.md)
  work with species that have identical rows in the var-cov matrix
  (e.g. tips joined by branches of length zero), which count as one
  species in the conditional covariances (the limit of very short
  branches). Before, they stopped with “inv(): matrix is singular”.
- [`pcd()`](https://daijiang.github.io/phyr/reference/pcd.md) checks
  that `expectation` has an expected PSV for the number of species of
  every site, and says which numbers are missing. Before, it gave
  “as_scalar(): expected 1x1 matrix” or compared only the number of
  values.
- [`pcd()`](https://daijiang.github.io/phyr/reference/pcd.md) and
  [`pcd_pred()`](https://daijiang.github.io/phyr/reference/pcd_pred.md)
  scale a var-cov matrix given as `tree` to correlations, as they do
  with the var-cov matrix of a phylogeny, drop species that are not in
  it with a message (before, “subscript out of bounds”), and stop with a
  clear error for missing values in the community data.

## phyr 1.9.1

phyr 1.9.1 adds the families `"beta"` and `"betabinomial"`,
zero-inflated poisson and negative binomial models with `bayes = FALSE`,
and the probit and complementary log-log links for binomial models;
standard errors and confidence intervals of predictions; support of car,
multcomp, lmtest, MuMIn and ggeffects; clearer errors for common
mistakes; and faster fits (gaussian models about 1.5 times, the Laplace
approximation 1.2 to 1.4 times, and
[`pglmm_boot_LRT()`](https://daijiang.github.io/phyr/reference/pglmm_boot_LRT.md)),
with the same estimates.

### New features

- The families `"zeroinflated.poisson"` and `"zeroinflated.nbinomial"`
  are also available with `bayes = FALSE` (they needed `bayes = TRUE`):
  with a probability of zero inflation `zi` that is the same for all
  observations, as `glmmTMB(ziformula = ~1)`, estimated with the other
  parameters with the Laplace approximation. The estimates are those of
  glmmTMB (log-likelihoods within 1e-6 with 300 and 1000 species), and
  the fits are 2 to 4 times faster.
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html) and
  `predict(type = "response")` give the mean of the response, (1 - zi)
  times the mean of the count distribution. The Laplace code now
  estimates several dispersion parameters (here 1 / theta and the odds
  of zero inflation).

- New family `"beta"` for proportions strictly between 0 and 1
  (e.g. percent cover), with its precision `phi` estimated, as
  `glmmTMB(family = beta_family())`: the estimates are those of glmmTMB
  (log-likelihoods within 4e-9 with 300 and 1000 species), and the fits
  are up to about 2.5 times faster.

- New family `"betabinomial"` for overdispersed binomial data (successes
  out of trials), with its precision `phi` estimated, as
  `glmmTMB(family = betabinomial())`: the estimates are those of glmmTMB
  (log-likelihoods within 1e-8 with 300 and 1000 species), and the fits
  are about 5 to 10 times faster.

- Binomial models with the probit and complementary log-log links:
  `family = binomial(link = "probit")` or `binomial(link = "cloglog")`
  (with `method = "Laplace"`). With `offset(log(area))`, the cloglog
  link models presence/absence from plots of different sizes or sampling
  efforts. The estimates are those of `glmmTMB()` (log-likelihoods
  within 1e-9 with 300 and 1000 species).

- [`predict()`](https://rdrr.io/r/stats/predict.html) gives standard
  errors (`se.fit = TRUE`) and confidence intervals
  (`interval = "confidence"`) of the predictions of models fitted with
  `bayes = FALSE`: without random effects (`re.form = NA`), from the
  covariance matrix of the fixed effects (the same as `glmmTMB()`); with
  the random effects (models fitted with the sparse code or the Laplace
  approximation), the standard errors of prediction of the fixed and
  random effects together, from the mixed model equations (conditional
  on the estimated variances, as `ranef(condVar = TRUE)`). With
  `type = "response"`, they are on the scale of the response (delta
  method).

- Fits with `bayes = FALSE` are faster: about 1.5 times for gaussian
  models and 1.2 to 1.4 times for the Laplace approximation (300 and
  1000 species), with the same estimates. The positions in the sparse
  Cholesky factor of the entries of its inverse that the gradients need
  are found once per model instead of at each evaluation, and the loops
  over the entries of the sparse matrices (group sums, values of the
  matrix to factorize, products with the design matrix of the random
  effects) are in C++.

- [`pglmm_boot_LRT()`](https://daijiang.github.io/phyr/reference/pglmm_boot_LRT.md)
  is faster (by about 15% to 35%): the simulated data sets are refitted
  without rebuilding the random terms, the precision matrices and the
  symbolic factorization of the sparse code (only the response changes),
  and without the covariance matrix of the fixed effects, which the test
  does not need. The simulated statistics are the same as with refits
  from the calls (within 1e-6). Models fitted with `sparse = FALSE`, by
  PQL or with a derivative-free optimizer are still refitted from their
  calls.

- More packages work with
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md)
  models: [`car::Anova()`](https://rdrr.io/pkg/car/man/Anova.html),
  [`car::linearHypothesis()`](https://rdrr.io/pkg/car/man/linearHypothesis.html)
  and [`car::vif()`](https://rdrr.io/pkg/car/man/vif.html),
  [`multcomp::glht()`](https://rdrr.io/pkg/multcomp/man/glht.html),
  [`lmtest::lrtest()`](https://rdrr.io/pkg/lmtest/man/lrtest.html),
  MuMIn’s `dredge()`, `model.sel()` and `model.avg()` (a `makeArgs()`
  method keeps the random terms of the global model in the submodels),
  and ggeffects through emmeans (see
  [`` ?`pglmm-packages` ``](https://daijiang.github.io/phyr/reference/pglmm-packages.md)).

- [`summary()`](https://rdrr.io/r/base/summary.html) of models fitted by
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) and
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
  now returns an object (with the table of the fixed effects in
  `$coefficients`, as [`summary()`](https://rdrr.io/r/base/summary.html)
  of [`lm()`](https://rdrr.io/r/stats/lm.html) and lme4 models) that is
  printed by its [`print()`](https://rdrr.io/r/base/print.html) method,
  instead of printing the summary and returning `NULL`; the printed
  output is the same.

- Clearer errors for common mistakes: species (or levels) that are not
  in the phylogeny or covariance matrix of `cov_ranef` are listed, with
  a hint when they differ from the tip labels only in spaces vs
  underscores or capitalization; a phylogenetic term without its
  phylogeny in `cov_ranef` says which name is needed; binomial responses
  that are not 0/1 (or successes and failures, or proportions with
  weights), and binomial and poisson responses that are all 0 (or all
  successes) give an error before fitting; a random term whose grouping
  variable has a single level gives an error (as in lme4); variables of
  the formula that are not in the data are named; a misspelled family
  gets a suggestion; and a nested term without phylogeny with one
  observation per combination of its grouping variables
  (e.g. `(1 | sp@site)` with one observation per species and site),
  which is an observation-level term, is dropped from the model for
  gaussian data (its variance is confounded with the residual variance)
  and binary data (it cannot be estimated), with a warning and a message
  (with `bayes = FALSE`), and gives a warning for families with a
  dispersion parameter (it overlaps it); for poisson and binomial data
  with trials, it is the observation-level term, and `1|obs` is not
  added (as before). A factor or logical response of binomial models is
  taken as in [`glm()`](https://rdrr.io/r/stats/glm.html) (the first
  level of a factor is a failure).

## phyr 1.9.0

phyr 1.9.0 fits all models of
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) with one
engine, the sparse code: also models with covariance matrices in
`cov_ranef` (those of phylogenies are converted back to the
phylogenies), with lists in `random.effects`, and with `bayes = TRUE`.
It adds prior weights, a parametric bootstrap test of nested models
([`pglmm_boot_LRT()`](https://daijiang.github.io/phyr/reference/pglmm_boot_LRT.md)),
a message for fits at the boundary, and methods for the emmeans,
marginaleffects and effects packages, and it removes or deprecates old
names. The maximum likelihood estimates of models with random terms in
the formula and phylogenies are the same as with phyr 1.5.0.

### Breaking changes

- [`communityPGLMM.profile.LRT()`](https://daijiang.github.io/phyr/reference/phyr-defunct.md),
  [`communityPGLMM.matrix.structure()`](https://daijiang.github.io/phyr/reference/phyr-defunct.md)
  and
  [`communityPGLMM.predicted.values()`](https://daijiang.github.io/phyr/reference/phyr-defunct.md),
  deprecated since phyr 1.0.3, were removed: use
  [`pglmm_profile_LRT()`](https://daijiang.github.io/phyr/reference/pglmm-profile-LRT.md),
  [`pglmm_matrix_structure()`](https://daijiang.github.io/phyr/reference/pglmm-matrix-structure.md)
  and
  [`pglmm_predicted_values()`](https://daijiang.github.io/phyr/reference/pglmm-predicted-values.md).
- The arguments `tree` and `tree_site` of
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) and
  [`pglmm_plot_ranef()`](https://daijiang.github.io/phyr/reference/pglmm-plot-re.md),
  deprecated since 2019, are defunct (an error): give the phylogenies in
  `cov_ranef`, e.g. `cov_ranef = list(sp = tree, site = tree_site)`. The
  arguments `sp` and `site` of
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md), which
  were not used, were removed.
- [`communityPGLMM()`](https://daijiang.github.io/phyr/reference/phyr-deprecated.md),
  [`communityPGLMM.show.re()`](https://daijiang.github.io/phyr/reference/phyr-deprecated.md)
  and
  [`communityPGLMM.plot.re()`](https://daijiang.github.io/phyr/reference/phyr-deprecated.md)
  are deprecated (they still work, with a warning): use
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) and
  [`pglmm_plot_ranef()`](https://daijiang.github.io/phyr/reference/pglmm-plot-re.md)
  (or
  [`pglmm_plot_re()`](https://daijiang.github.io/phyr/reference/pglmm-plot-re.md)).
  The class of fitted models is still `communityPGLMM`.
- One engine for all models: `sparse = NULL` (the default) now uses the
  sparse code for all models with random terms, also with covariance
  matrices (not phylogenies) in `cov_ranef`, with `random.effects`
  lists, and, with `bayes = TRUE`, with covariance matrices,
  `random.effects` and `ML.init = TRUE`. Only `bayes = TRUE` with
  `repulsion = TRUE`, and a singular covariance matrix of the
  observations in `random.effects`, still use the dense code;
  `sparse = FALSE` is kept as a reference. The fits are the same as
  those of the dense code (for gaussian models, log-likelihoods within
  about 1e-8), but INLA fits with `bayes = TRUE` can differ slightly.
- [`ranef()`](https://daijiang.github.io/phyr/reference/ranef.md),
  [`predict()`](https://rdrr.io/r/stats/predict.html) with `newdata` and
  [`simulate()`](https://rdrr.io/r/stats/simulate.html) with
  `re.form = NA` now work with models fitted with `bayes = TRUE` and the
  sparse code (they needed `sparse = FALSE`), with the same results as
  with the dense INLA model; with `sparse_method = "flow"`, the
  summaries of
  [`ranef()`](https://daijiang.github.io/phyr/reference/ranef.md) other
  than the posterior mean come from samples of the joint posterior.
- Binomial and poisson models with `random.effects` are now fitted with
  the Laplace approximation by default, as models with random terms in
  the formula (they were fitted with PQL); use `method = "PQL"` for the
  previous estimates. No observation-level term is added to them:
  `random.effects` gives all the random terms.
- With `bayes = TRUE`, `ML.init = TRUE` now takes the initial values
  from the fit by maximum likelihood with the sparse code, with the
  Laplace approximation for binomial and poisson models (instead of
  PQL); INLA can then end at another mode of the posterior.
- Covariance matrices in `cov_ranef` that are not positive definite now
  give a clear error (they failed before, with an unclear one).
- A covariance matrix in `cov_ranef` or `random.effects` that is the
  covariance matrix of a phylogeny (e.g. `ape::vcv(tree)`, to numerical
  precision) is converted back to that phylogeny, and fitted with its
  sparse precision matrix, as fast as with the phylogeny (e.g. 1.5 s
  instead of 35 s for 1000 species and 10 sites), with a message
  suggesting to give the phylogeny instead. Other covariance matrices
  are used through their (dense) inverse, with a message that this is
  slow for many levels (`options(phyr.matrix.hint = FALSE)` turns both
  off).

### New features

- New
  [`pglmm_boot_LRT()`](https://daijiang.github.io/phyr/reference/pglmm_boot_LRT.md):
  a parametric bootstrap likelihood ratio test of two nested models (as
  [`pbkrtest::PBmodcomp()`](https://rdrr.io/pkg/pbkrtest/man/pb__modcomp.html)
  for lme4 models), which does not rely on the chi-square distribution
  of the likelihood ratio. In simulations of binary data with
  phylogenetic signal (100 species, 15 sites), the Wald test of a fixed
  effect rejected a true null hypothesis in 8.6% to 9.8% of the data
  sets and the chi-square likelihood ratio test in 10.6% to 11.2%,
  instead of 5%; the bootstrap test rejected it in 4% (of 100 data
  sets).
- [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) and
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
  show a message when the fit is at the boundary (singular): when the
  variance of a random term is estimated at, or very close to, zero, as
  [`lme4::lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html) does. The new
  [`pglmm_is_singular()`](https://daijiang.github.io/phyr/reference/pglmm_is_singular.md)
  tells whether a fit is at the boundary, and which terms are. Use
  `options(phyr.boundary.message = FALSE)` to turn the message off.
- [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) and
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
  take prior `weights`, given as in
  [`lm()`](https://rdrr.io/r/stats/lm.html) and
  [`glm()`](https://rdrr.io/r/stats/glm.html) (a column of `data` or a
  vector). For gaussian models, the residual variance of an observation
  is divided by its weight, as in
  [`lme4::lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html); for binomial
  models, the response is a proportion and the weights are the numbers
  of trials, as in [`glm()`](https://rdrr.io/r/stats/glm.html) (the same
  model as `cbind(successes, failures)`); for poisson, negative binomial
  and Gamma models, the weights multiply the log-likelihood of each
  observation, as in [`glm()`](https://rdrr.io/r/stats/glm.html),
  `glmer()` and `glmmTMB()`. The estimates and log-likelihoods are those
  of `lmer()`, `glmer()` and `glmmTMB()` (within 1e-8 in the
  log-likelihood). Weights are available with `bayes = FALSE`, for
  gaussian models fitted with the sparse code and for the other families
  with `method = "Laplace"` (the defaults, also with covariance matrices
  in `cov_ranef` and with `random.effects`), and with `bayes = TRUE`
  (INLA’s `scale` for gaussian models, `Ntrials` for binomial models and
  `weights` for poisson and negative binomial models; not for the
  zero-inflated families). Note that `glmmTMB()` multiplies the
  log-likelihood of gaussian models by the weights instead, so its fits
  of weighted gaussian models differ from those of `lmer()` and
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md).
- Models fitted by
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) and
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
  (with `bayes = FALSE`) work with the emmeans, marginaleffects and
  effects packages: estimated marginal means and contrasts
  ([`emmeans::emmeans()`](https://rvlenth.github.io/emmeans/reference/emmeans.html)),
  marginal effects, comparisons and predictions
  ([`marginaleffects::avg_slopes()`](https://rdrr.io/pkg/marginaleffects/man/slopes.html),
  `avg_comparisons()`, `predictions()`), and effect plots
  ([`effects::Effect()`](https://rdrr.io/pkg/effects/man/effect.html),
  [`effects::allEffects()`](https://rdrr.io/pkg/effects/man/effect.html)).
  They use the fixed effects and their covariance matrix, with the
  random effects at zero (with marginaleffects, use `re.form = NA` for
  that; by default its predictions include the estimated random
  effects); the results are those of `lmer()` and `glmer()` fits of the
  same model. Until marginaleffects knows the class of phyr models, set
  `options(marginaleffects_model_classes = "communityPGLMM")` before
  using it. New methods [`terms()`](https://rdrr.io/r/stats/terms.html)
  and [`model.matrix()`](https://rdrr.io/r/stats/model.matrix.html) give
  the terms and the design matrix of the fixed effects.

## phyr 1.5.0

phyr 1.5.0 fits phylogenetic generalized linear mixed models with large
phylogenies (tens of thousands of species) through sparse matrices, fits
binomial and poisson models with the Laplace approximation by default
(with the same estimates as
[`lme4::glmer()`](https://rdrr.io/pkg/lme4/man/glmer.html) and
`glmmTMB()`), adds the negative binomial and Gamma families, offsets,
confidence intervals and model comparison, and works with the standard
methods of R model objects. It also adds
[`phylo_signal()`](https://daijiang.github.io/phyr/reference/phylo_signal.md),
which estimates Pagel’s lambda and Blomberg’s K with known measurement
error in time linear in the number of species.

### Breaking changes

- The default of `sparse` in
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) and
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
  is now `NULL`: the sparse code (`sparse = TRUE`, see below) is used
  whenever it supports the model (random terms in the formula,
  phylogenies in `cov_ranef`, and with `bayes = TRUE`, `ML.init = FALSE`
  and `repulsion = FALSE`), and the dense code otherwise. Both fit the
  same model; the estimates can differ slightly, as the optimizers
  differ. Use `sparse = FALSE` for the previous behavior. With
  `bayes = TRUE`,
  [`ranef()`](https://daijiang.github.io/phyr/reference/ranef.md),
  [`predict()`](https://rdrr.io/r/stats/predict.html) with `newdata` and
  [`simulate()`](https://rdrr.io/r/stats/simulate.html) with
  `re.form = NA` need `sparse = FALSE` for now.
- Binomial and poisson models with `bayes = FALSE` are now fitted with
  the Laplace approximation (`method = "Laplace"`) by default, instead
  of penalized quasi-likelihood (PQL), which underestimates the
  variances of random terms (and shrinks the fixed effects) for binary
  data and small counts. Their estimates change, and their
  log-likelihood (and [`AIC()`](https://rdrr.io/r/stats/AIC.html),
  [`anova()`](https://rdrr.io/r/stats/anova.html),
  [`pglmm_profile_LRT()`](https://daijiang.github.io/phyr/reference/pglmm-profile-LRT.md))
  is now that of the Laplace approximation, as for `glmer()` and
  `glmmTMB()`. Use `method = "PQL"` for the previous fits; models with
  `random.effects` are still fitted with PQL by default.
- [`ranef()`](https://daijiang.github.io/phyr/reference/ranef.md) now
  returns the estimates of each level of each random term (e.g. one
  value per species for `(1 | sp)`), as
  [`lme4::ranef()`](https://rdrr.io/pkg/nlme/man/random.effects.html):
  conditional modes for `bayes = FALSE` (with their conditional standard
  deviations with `condVar = TRUE`), posterior summaries for
  `bayes = TRUE`. The table of variances and standard deviations that
  [`ranef()`](https://daijiang.github.io/phyr/reference/ranef.md) used
  to return is returned by the new
  [`VarCorr()`](https://daijiang.github.io/phyr/reference/VarCorr.md)
  method: replace `ranef(fit)` with `VarCorr(fit)` in existing code.
- The restricted log-likelihood of gaussian models fitted with
  `REML = TRUE` ([`logLik()`](https://rdrr.io/r/stats/logLik.html), and
  so [`AIC()`](https://rdrr.io/r/stats/AIC.html) and
  [`BIC()`](https://rdrr.io/r/stats/AIC.html)) no longer includes
  `log|X'X| / 2`: it is now that of
  [`lme4::lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html), `glmmTMB()`
  and [`nlme::lme()`](https://rdrr.io/pkg/nlme/man/lme.html), so that it
  can be compared with these packages. The estimates do not change. The
  same for
  [`cor_phylo()`](https://daijiang.github.io/phyr/reference/cor_phylo.md)
  with `REML = TRUE`, whose restricted log-likelihood no longer includes
  `log(p (n - 1)) / 2`.
- The BIC of models fitted with `bayes = FALSE` (element `BIC`, printed
  by [`summary()`](https://rdrr.io/r/base/summary.html) and
  [`print()`](https://rdrr.io/r/base/print.html)) is now the usual
  `-2 logLik + k log(n)`, the same as
  [`stats::BIC()`](https://rdrr.io/r/stats/AIC.html) and lme4; it used
  `k (log(n) - log(pi))`, which penalized each parameter `log(pi)` less.
- Fitted models no longer include `iV` (the n by n inverse of the
  covariance matrix), which needed a lot of memory and time for large
  data sets; use the new function
  [`pglmm_iV()`](https://daijiang.github.io/phyr/reference/pglmm_iV.md)
  to calculate it.
- Fitted values of gaussian models (`bayes = FALSE`) are corrected,
  which changes
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
  [`residuals()`](https://rdrr.io/r/stats/residuals.html),
  [`predict()`](https://rdrr.io/r/stats/predict.html) and
  [`simulate()`](https://rdrr.io/r/stats/simulate.html):
  `gaussian.pred = "nearest_node"` (default) now gives the values
  conditional on the estimated random effects (Xb + Zu), as lme4 (it
  used an approximation that was not correct with crossed or
  phylogenetic terms), and `gaussian.pred = "tip_rm"` now includes the
  fixed effects (it returned only the leave-one-out prediction of the
  residuals).
- [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md):
  `add.obs.re = TRUE` (the default, as documented) now adds the
  observation-level term `1|obs` for poisson data and binomial data with
  more than one trial; the argument used to be ignored, so the
  phylogenetic variance also absorbed any overdispersion. Use
  `add.obs.re = FALSE` for the previous estimates.
- `repulsion = TRUE` (a single value) now inverts only the phylogenies
  of species in nested terms (e.g. `sp` in `(1 | sp__@site__)`), as in
  Ives and Helmus (2011, Appendix A); it also inverted the phylogeny of
  sites. Use one value for each phylogeny,
  e.g. `repulsion = c(TRUE, TRUE)` for `(1 | sp__@site__)`, for the
  previous model.
- [`pglmm_profile_LRT()`](https://daijiang.github.io/phyr/reference/pglmm-profile-LRT.md)
  is now a likelihood ratio test for models fitted with `sparse = TRUE`
  (gaussian) or `method = "Laplace"`: the other parameters are estimated
  again with the tested variances at zero (they were kept at their
  estimates), which changes its values. The test of phylogenetic signal
  of
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
  (`LRT`) uses it.
- The log-likelihood of models fitted with `bayes = TRUE` is now the
  marginal log-likelihood of the model: INLA leaves out half the log
  determinant of the precision matrix of each random term (`Cmatrix` of
  its `generic0` model), which is now added back. This changes it for
  nested terms, `standardize_cov = FALSE`, covariance matrices in
  `random.effects` and `bayes_options = list(diagonal = ...)`; DIC, WAIC
  and the estimates do not change.

### New features

- New
  [`phylo_signal()`](https://daijiang.github.io/phyr/reference/phylo_signal.md)
  estimates Pagel’s lambda or Blomberg’s K, optionally with known
  standard errors of the species means. The trait and its standard
  errors can be columns of a data frame or tibble
  (`phylo_signal(mass, phy, se = mass_se, data = d, species = sp)`, or
  with the species as row names), as well as named vectors. It fits the
  same models as
  [`phytools::phylosig()`](https://rdrr.io/pkg/phytools/man/phylosig.html)
  with `se` (with a likelihood-ratio test for lambda and a randomization
  test for K), but computes the likelihood in time linear in the number
  of species with the three-point algorithm (Ho & Ane 2014, implemented
  in C++), so it handles trees with tens of thousands of tips: lambda
  with measurement error for 1,000 species takes about 0.03 s instead of
  over 2 minutes with
  [`phytools::phylosig()`](https://rdrr.io/pkg/phytools/man/phylosig.html).
  The lambda search is deterministic (a grid over \[0, maximum lambda\],
  then refined) rather than from random starting values.
- Sparse matrices for large phylogenies (`sparse = TRUE`, the default
  when possible): models are fitted with the sparse precision matrix of
  the phylogeny (including its internal nodes) and sparse Cholesky
  factorizations, instead of the dense covariance matrix of the species,
  so that time and memory grow about linearly with the number of
  species. This works for all families, with nested terms
  (e.g. `(1 | sp__@site)`), `repulsion`, and transformed trees (e.g. OU
  with a fixed alpha, Pagel’s lambda); covariance matrices in
  `cov_ranef` are used through their inverses with `method = "Laplace"`.
  For example, binomial and poisson models with 5000 species at 20 sites
  are fitted by maximum likelihood in about 5 seconds, about 135 times
  faster than `glmmTMB()` and with a sixth of its memory, with the same
  estimates. Large models with phylogenies fitted with `sparse = FALSE`
  show a one-time message suggesting `sparse = TRUE`
  (`options(phyr.sparse.hint = FALSE)` turns it off).
- `sparse = TRUE` also works with `bayes = TRUE`, with the new argument
  `sparse_method`: `"precision"` (default), a latent field over all
  nodes of the phylogeny (giving the posterior of the ancestral states
  too), or `"flow"`, the phylogenetic flow representation of the phyf
  and fibre packages (independent rates of evolution on the branches,
  giving the posterior of the rate of each branch). Both give the same
  estimates as `sparse = FALSE`; the estimates of nodes or rates are in
  `bayes_sparse$latent` of the fitted model.
- New argument `method` of
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) and
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
  for models with `bayes = FALSE`: `"Laplace"` (default), the Laplace
  approximation of the marginal likelihood, as
  [`lme4::glmer()`](https://rdrr.io/pkg/lme4/man/glmer.html)
  (`nAGQ = 1`) and `glmmTMB()`, with the same estimates and
  log-likelihood, or `"PQL"`. With `REML = TRUE` (the default), the
  fixed effects are integrated out as in `glmmTMB(REML = TRUE)`. It
  supports nested terms, `repulsion` and the observation-level term
  `1|obs`.
- New family `"nbinomial"`: the negative binomial distribution for
  overdispersed counts (log link, variance `mu + mu^2 / theta`), with
  the same estimates and log-likelihood as `glmmTMB(family = nbinom2)`,
  and the dispersion `theta` estimated with the other parameters
  (element `theta` of the fitted model; `theta = Inf` is the poisson
  model). With `bayes = TRUE`, the families `"nbinomial"` and
  `"zeroinflated.nbinomial"` are fitted by INLA.
- New family `"Gamma"` (or `"gamma"`, `bayes = FALSE`): the Gamma
  distribution with the log link for positive continuous responses
  (e.g. biomass), with the same estimates and log-likelihood as
  `glmmTMB(family = Gamma(link = "log"))`, and the shape parameter
  estimated with the other parameters (element `shape`).
- [`offset()`](https://rdrr.io/r/stats/offset.html) terms in the formula
  (e.g. `+ offset(log(effort))`) are supported with `method = "Laplace"`
  (binomial, poisson, negative binomial and Gamma models), with the same
  estimates as `glmmTMB()`;
  [`predict()`](https://rdrr.io/r/stats/predict.html),
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html) and
  [`simulate()`](https://rdrr.io/r/stats/simulate.html) include them,
  also for models fitted with `bayes = TRUE`.
- New [`confint()`](https://rdrr.io/r/stats/confint.html) method: Wald
  intervals of the fixed effects, and profile likelihood intervals of
  the variances of the random terms (and of the residual variance), as
  `confint(method = "profile")` of lme4, for models fitted with
  `sparse = TRUE` (gaussian) or `method = "Laplace"` (the credible
  intervals of INLA for `bayes = TRUE`). They agree with those of
  `lmer()` and `glmer()` to about 1e-5, include zero when the data are
  consistent with no variance for a term, and show how well the data
  separate the variances of a phylogenetic term and its non-phylogenetic
  partner (e.g. `1|sp__` and `1|sp`).
- New [`anova()`](https://rdrr.io/r/stats/anova.html) method: likelihood
  ratio tests of nested models fitted with `bayes = FALSE` (and
  `method = "Laplace"` for binomial and poisson models), refitting
  models fitted with `REML = TRUE` by maximum likelihood when their
  fixed effects differ (as lme4).
- New methods [`vcov()`](https://rdrr.io/r/stats/vcov.html),
  [`coef()`](https://rdrr.io/r/stats/coef.html) (the fixed effects as a
  named vector),
  [`df.residual()`](https://rdrr.io/r/stats/df.residual.html),
  [`formula()`](https://rdrr.io/r/stats/formula.html) (with the random
  terms), [`logLik()`](https://rdrr.io/r/stats/logLik.html) (so that
  [`AIC()`](https://rdrr.io/r/stats/AIC.html) and
  [`BIC()`](https://rdrr.io/r/stats/AIC.html) work), and
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) and
  [`glance()`](https://generics.r-lib.org/reference/glance.html)
  (generics of the broom packages, so that broom.mixed and
  [`mice::pool()`](https://amices.org/mice/reference/pool.html) work,
  e.g. to combine fits with several candidate phylogenies with Rubin’s
  rules). Fitted models keep their call, so that
  [`update()`](https://rdrr.io/r/stats/update.html) works.
- [`predict()`](https://rdrr.io/r/stats/predict.html) supports
  `newdata`, with or without random effects (`re.form`), for models with
  `bayes = FALSE` or `TRUE`; levels not in the data need
  `allow.new.levels = TRUE` (random effects of zero).
- [`simulate()`](https://rdrr.io/r/stats/simulate.html) with
  `re.form = NA` or `~0` works for models with `bayes = FALSE` (also
  with `sparse = TRUE`, except with `repulsion`). Residual diagnostics
  with DHARMa
  ([`DHARMa::simulateResiduals()`](https://florianhartig.github.io/DHARMa/reference/simulateResiduals.html))
  work with all families (see
  [`?simulate.communityPGLMM`](https://daijiang.github.io/phyr/reference/simulate.communityPGLMM.md)).
- [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
  is now built on the formula interface of
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md)
  (fitting `(1 | sp__)` without the non-phylogenetic term `(1 | sp)`,
  which is confounded with the residual variance with one row per
  species), with the same estimates as before. It gains the arguments
  `sparse`, `method`, `standardize_cov`, `calc.WAIC`, `bayes_options`,
  `posterior.sample` and `return.fitted.marginals`; the fitted model
  also has class `communityPGLMM`, so that all the methods of
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) work;
  the test of phylogenetic signal mentioned in the documentation is
  returned (`LRT`) and printed by
  [`summary()`](https://rdrr.io/r/base/summary.html); rows with a
  missing response are dropped (with their tips). The elements of
  earlier versions (`phy`, `vcv.phy`, `s2n`, …) are kept; `vcv.phy` is
  `NULL` with `sparse = TRUE`.
- New argument `standardize_cov` of
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) and
  [`prep_dat_pglmm()`](https://daijiang.github.io/phyr/reference/prep_dat_pglmm.md):
  with `standardize_cov = FALSE`, the covariance matrices of `cov_ranef`
  are used as given (a phylogeny gives `ape::vcv(tree)`) instead of
  standardized to have a determinant of one. Fitted models return
  `scale_factors`, the mean diagonal of each standardized covariance
  matrix: multiply the variances of terms with a covariance matrix by
  them before comparing them with other terms or with other software
  (explained in
  [`?pglmm`](https://daijiang.github.io/phyr/reference/pglmm.md),
  [`?VarCorr`](https://daijiang.github.io/phyr/reference/VarCorr.md) and
  [`?summary.communityPGLMM`](https://daijiang.github.io/phyr/reference/summary.communityPGLMM.md)).
- Random terms of the formula are parsed and checked by a single
  function for all code paths, with the same rules and error messages
  (e.g. for unknown grouping variables, `(1 + x | sp)` and
  `(log(x) | sp)`). Interactions of grouping factors as in lme4,
  e.g. `(1 | sp:site)` or `(1 | site/sp)`, are fitted as nested terms
  such as `(1 | sp@site)`, and grouping variables can have `__` inside
  their names. Fitted models keep the parsed terms (`re_terms`).
- The documentation of
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) has a
  new section on why a phylogenetic term such as `(1 | sp__)` or
  `(x | sp__)` also fits its non-phylogenetic partner, and the vignette
  “Usage of pglmm()” shows the new features.
- [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) shows
  a message (once per session) suggesting
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
  when a phylogenetic term has one row per species
  (`options(phyr.compare.hint = FALSE)` turns it off).
- On a Mac where R uses the reference BLAS library,
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) shows
  a message (once per session, for models with at least 1000
  observations) with the command to switch R to Apple’s Accelerate,
  which can make large models several times faster
  (`options(phyr.blas.hint = FALSE)` turns it off).
- [`pcd()`](https://daijiang.github.io/phyr/reference/pcd.md) and
  [`match_comm_tree()`](https://daijiang.github.io/phyr/reference/match_comm_tree.md)
  work with a community matrix (not only a data frame).

### Speed and memory

- With `bayes = FALSE`, the variances are estimated with
  [`nlminb()`](https://rdrr.io/r/stats/nlminb.html) and analytic
  gradients of the likelihood (sparse gaussian models, the PQL
  iterations of binomial and poisson models, and the Laplace
  approximation, including the dispersion of negative binomial and Gamma
  models), from the selected inverse of supernodal sparse Cholesky
  factorizations (new C++ code, with BLAS). The optimization is also
  restarted from the “corners” where a phylogenetic term (e.g. `1|sp__`)
  or its non-phylogenetic partner (`1|sp`) has all their variance, as
  the likelihood can have a local optimum in between. The
  derivative-free optimizers are still available with
  `optimizer = "subplex"` (or `"nelder-mead-nlopt"`, `"bobyqa"`).
- The variances (and, for maximum likelihood, the fixed effects divided
  by their standard errors) are optimized on scales where they are
  comparable, so that [`nlminb()`](https://rdrr.io/r/stats/nlminb.html)
  no longer stops early with large phylogenies or badly scaled data. The
  standard errors of the fixed effects of Laplace fits (`REML = FALSE`)
  are computed from differences of the analytic gradient, and agree with
  those of glmmTMB to about 1e-5.
- The dense code (`sparse = FALSE`) is also faster for large data sets:
  quantities that do not depend on the parameters are calculated once,
  the block structure of nested terms is used with non-nested terms too,
  and the observation-level term `1|obs` is no longer a dense nested
  term.
- `ranef(condVar = TRUE)`,
  [`pglmm_iV()`](https://daijiang.github.io/phyr/reference/pglmm_iV.md)
  and `pglmm_predicted_values(gaussian.pred = "tip_rm")` use the sparse
  factorization of the fit (and work for models fitted with
  `sparse = TRUE` or `method = "Laplace"`).
- Fitted models no longer keep the sparse factorization (e.g. 82 MB
  instead of 266 MB with 5000 species at 20 sites).

### Bug fixes

- Fixed bugs that gave wrong results silently:
  - a covariance matrix (not a phylogeny) in `cov_ranef` with the same
    names as the levels of the data, but in a different order, was not
    reordered.
  - with `cpp = TRUE`, models with nested terms that are not
    block-diagonal (e.g. `(1 | sp__@site) + (1 | sp@site__)`, or nested
    terms only with unbalanced data sorted by site) could be fitted as
    if they were.
  - [`offset()`](https://rdrr.io/r/stats/offset.html) in the formula was
    ignored when `bayes = FALSE`.
  - [`cor_phylo()`](https://daijiang.github.io/phyr/reference/cor_phylo.md):
    measurement errors were assigned to the wrong species when the rows
    of the data were not in the order of the tips of the phylogeny.
  - [`psv()`](https://daijiang.github.io/phyr/reference/psd.md) and
    [`psr()`](https://daijiang.github.io/phyr/reference/psd.md) with
    `cpp = FALSE` gave wrong results for abundances not larger than one
    (e.g. relative abundances).
  - a factor as the covariate of a random slope, e.g. `(f | sp)`, was
    used as its integer codes; random slopes now need numeric
    covariates.
  - `(1 | sp) + (1 | sp__)` fitted `1|sp` twice; the extra term is now
    dropped with a message.
  - binomial and poisson models with a nested term without phylogeny
    such as `(1 | sp@site)` added a second observation-level term with
    unbalanced data.
- Rows with missing values in the response, the fixed effects, the
  grouping variables or the covariates of random slopes are dropped by
  all code paths (with `sparse = FALSE`, they could give a different
  model or an error).
- [`predict()`](https://rdrr.io/r/stats/predict.html) and
  [`pglmm_predicted_values()`](https://daijiang.github.io/phyr/reference/pglmm-predicted-values.md)
  of models fitted with `bayes = TRUE` follow `type` (the default is the
  scale of the linear predictor, as documented) and `re.form`;
  [`simulate()`](https://rdrr.io/r/stats/simulate.html) of these models
  uses the number of trials of binomial data.
- `residuals(scaled = TRUE)` works for gaussian models; binomial models
  with more than one trial use the proportion of successes.
- [`pglmm_profile_LRT()`](https://daijiang.github.io/phyr/reference/pglmm-profile-LRT.md)
  works for models with nested terms only.
- Nested random terms without a covariance matrix, e.g. `(1 | sp@site)`,
  no longer fail when `cov_ranef` is not given.
- With `sparse = TRUE`, phylogenies with internal branches of length
  zero are collapsed to polytomies as documented (they gave an error).
- With `bayes = TRUE` and `bayes_nested_matrix_as_list = TRUE`,
  `repulsion = TRUE` was ignored.
- `pglmm_compare(bayes = TRUE)` returns the INLA model (`inla.model`).
- [`plot_bayes()`](https://daijiang.github.io/phyr/reference/plot_bayes.md)
  failed when the posterior of the precision of a random term has a long
  right tail (e.g. a variance near zero); the standard deviations are
  now sampled from the posteriors of the log precisions. It also no
  longer uses functions deprecated in ggplot2 4.0.

### Other changes

- lme4 and the packages used only by the plotting functions (dplyr,
  tidyr, gridExtra, latticeExtra) are now suggested instead of imported;
  mvtnorm is no longer used; MASS (for the starting values of negative
  binomial models) and generics (for
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) and
  [`glance()`](https://generics.r-lib.org/reference/glance.html)) are
  imported. phyr now needs R \>= 4.1.

## phyr 1.1.2

- pglmm_profile_LRT() now works with gaussian models.

## phyr 1.1.1

- Added parallel computing support for
  [`cor_phylo()`](https://daijiang.github.io/phyr/reference/cor_phylo.md)
  when bootstrapping is needed.

## phyr 1.1.0

CRAN release: 2020-12-18

- Added a `NEWS.md` file to track changes to the package.
- Change function names to follow style of tidyverse (thus a minor
  version bump)
  - change `pglmm.compare` to `pglmm_compare`
  - change multiple functions of pglmm to follow the `_` style

## phyr 1.2.0

- Improved speed of
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md).
