# Changelog

## phyr (development version)

### Changes in results

- `bayes = TRUE`: the default prior of the variances of the random terms
  is now `prior = "pc.prior.auto"`, a weakly informative penalized
  complexity prior on their standard deviations (for gaussian models,
  P(sd \> 3 s) = 0.01, with s the residual standard deviation of the
  linear model of the fixed effects; for the other families, P(sd \> 1)
  = 0.1 on the scale of the link function, which is now also used for
  poisson, negative binomial, beta, zero-inflated and the other
  families, where `"pc.prior.auto"` switched to the default prior of
  INLA with a warning). The default prior of INLA
  (`prior = "inla.default"`, the default before), log-gamma(1, 5e-5) on
  the precisions, puts most of its weight on variances near 1e-4, onto
  which the posteriors of the variances that the data do not tell from
  zero collapse. In simulations of
  `y ~ x + (1|sp__) + (1|site) + (1|sp__@site)` (with repulsion; 30 data
  sets each of 50 species by 20 sites and 200 by 30, gaussian, and 100
  by 20, binomial), the variance of `1|sp__` collapsed in 6 of 30 data
  sets of 50 species, and the nested variance of binomial models in 16
  of 30, with credible intervals covering the true variances 30-90% of
  the time; with `"pc.prior.auto"`, none collapsed, the intervals
  covered them 90-97% of the time for the species and site variances (as
  the profile likelihood intervals of `bayes = FALSE`), and the slope of
  the binomial models was less biased (0.481 instead of 0.465, for 0.5).
  The posterior means of well-estimated variances can be somewhat larger
  (e.g. 1.22 instead of 0.84 for a variance of 1 of `1|sp__` with 200
  species, whose posterior is wide and skewed to the right; REML: 0.96).
  Use `prior = "inla.default"` to reproduce earlier results. The
  residual variance of gaussian models keeps the default prior of INLA.

- `bayes = TRUE`: the priors of the fixed effects no longer shrink them.
  Only the intercept had a vague prior (normal with a precision of
  1e-4); the other coefficients had INLA’s default, normal with a
  standard deviation of 31.6, which shrank the effects of covariates in
  small units (a slope of 500000 per unit came out as 0.4, while the
  maximum likelihood estimate was 500051), and, with
  `sparse_method = "flow"`, the intercept too. The intercept now has a
  flat prior (INLA’s default), and each other coefficient (also the
  columns of [`poly()`](https://rdrr.io/r/stats/poly.html),
  [`splines::ns()`](https://rdrr.io/r/splines/ns.html) and other terms
  of several columns) a normal prior with a standard deviation of 100 s
  / sd(x), with s the root mean square of the response of gaussian
  models and 1 for the other families: flat compared with any plausible
  effect, whatever the units of the covariates, but proper. Fixed
  effects of well-scaled covariates change little; the marginal
  likelihood (`logLik`) changes with the priors.
  `bayes_options = list(control.fixed = list(prec = 0.001, prec.intercept = 1e-4))`
  gives the former priors.

- `bayes = TRUE`, families other than gaussian: INLA corrects the
  posterior means of the random effects of small terms by variational
  Bayes (the terms with at most 30 values), so that the sparse code,
  whose phylogenetic terms also hold the internal nodes, corrected
  different terms than the dense code (`sparse = FALSE`), and their
  random effects and fitted values differed by up to 7% of a posterior
  standard deviation (the variances agreed). The correction is now that
  of the same random variables with all the code paths: the levels in
  the data of the terms with at most 30 levels (with
  `sparse_method = "flow"`, all the branches of these terms), and not
  the others (which the dense code partly corrected). The random effects
  and fitted values of the sparse code (the default) change for models
  with terms of at most 30 levels, and those of the dense code for
  models with terms of more.

- `bayes = TRUE`, `prior = "pc.prior.auto"` (the default): the prior of
  random slopes (e.g. `x|sp__`) does not depend on the units of the
  covariate. Their standard deviation is per unit of the covariate, so
  that the bound of the prior (`P(sd > 3 s) = 0.01` for gaussian models,
  `P(sd > 1) = 0.1` for the others) is divided by the root mean square
  of the covariate; with the same bound as for intercepts, the variance
  of the slope of a covariate in units 1000 times smaller collapsed onto
  zero (3e-6 instead of 1.1 per unit of the covariate), and the fixed
  effect moved by 80%. `prior = "pc.prior"` keeps the bound given
  (`prior_mu`) for all terms.

- `bayes = TRUE`, zero-inflated families with `repulsion = TRUE`: unless
  given, `ML.init = TRUE` (INLA starts from the fit by maximum
  likelihood) and `control.inla = list(cmin = 0)` (INLA’s negative
  Hessian of the likelihood is at least zero). From the default starting
  values, INLA could take minutes and end in a mode far from that of the
  posterior (e.g. a nested variance of 20.8 where the fit by REML gives
  0.24, at a marginal likelihood 8000 units lower), and its posterior
  means varied with the number of points of the integration over the
  hyperparameters (e.g. 0.24 or 0.51), because the log density of a zero
  of these families is not concave and the contrasts of sister species
  have large variances under repulsion. With 200 species and 25 sites,
  these fits now take about 10 s instead of 30 to 110 s, at the mode of
  the posterior, and are close to those of `bayes = FALSE` in most runs
  (INLA, with several threads, does not give the same result at each
  run: in one of four runs of a zero-inflated binomial model, `zi` was
  0.335 instead of 0.295). With 500 species and 30 sites they still take
  one to four minutes.

- [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) with
  `REML = TRUE`, families other than gaussian (`bayes = FALSE`): the
  standard errors and covariance matrix of the fixed effects (`B.se`,
  [`vcov()`](https://rdrr.io/r/stats/vcov.html)) include the uncertainty
  of the estimated variances of the random terms and of the dispersion
  parameters (the probability of zero inflation, the overdispersion of
  `nbinomial`), as the REML fits of glmmTMB: `B.cov` + J V J’, with V
  the covariance matrix of these parameters from the Hessian of the
  restricted log-likelihood and J the derivatives of the fixed effects
  with respect to them. They were conditional on these estimates, which
  mattered most for zero-inflated models, whose zero inflation is
  correlated with the intercept: their standard errors were 3 to 4%
  smaller than glmmTMB’s (they now agree to 1e-5). Maximum likelihood
  fits already accounted for it.

- [`cor_phylo()`](https://daijiang.github.io/phyr/reference/cor_phylo.md):
  the log-likelihood (and the AIC and BIC) are those of the data, in
  their units: they were those of the standardized variates (each
  divided by its standard deviation; with REML, also the covariates),
  and could not be compared with other software or models of the data
  (they differed by `n * sum(log(sd))`, for ML). The estimates do not
  change. Checked against the likelihood maximized by brute force (ML
  and REML).

- [`simulate()`](https://rdrr.io/r/stats/simulate.html) of
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) and
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
  fits returns a data frame, as
  [`simulate()`](https://rdrr.io/r/stats/simulate.html) of
  [`lm()`](https://rdrr.io/r/stats/lm.html) and `lme4`: one column per
  simulation (`sim_1`, `sim_2`, …), the rows named as those of the data
  (or of `newdata`), and the state of the random number generator (or
  `seed`) in the attribute `"seed"`; with `seed`, the state of the
  random number generator is restored afterwards (it was left at
  `set.seed(seed)`). It returned a matrix: use
  [`as.matrix()`](https://rdrr.io/r/base/matrix.html) for one.

### New features

- `pglmm(ziformula = )`: the probability of zero inflation can depend on
  covariates, as in `glmmTMB()`: `zi = plogis(Z g)`, with `Z` the model
  matrix of a one-sided formula (fixed effects only,
  e.g. `ziformula = ~ depth + habitat`) and its coefficients estimated
  with the other parameters by the Laplace approximation
  (`bayes = FALSE`, ML or REML, sparse and dense code), with analytic
  gradients. It is available for the `poisson`, `nbinomial` and
  `binomial` (logit link) families, which become zero-inflated (as
  `glmmTMB(family = poisson, ziformula = ~ x)`), and for the
  zero-inflated families; `ziformula = ~1` is a constant `zi` (the
  zero-inflated families, also with `bayes = TRUE`) and `~0` none. The
  fit has the coefficients in `zi.coef` (logit scale), with `zi.cov` and
  `zi.se` from the Hessian (shown by
  [`summary()`](https://rdrr.io/r/base/summary.html)), and the
  probability of each observation in `zi`;
  `predict(newdata, type = "response")` (with intervals),
  `simulate(newdata)` and the ggeffects methods compute `zi` for the
  rows of `newdata`, and
  [`anova()`](https://rdrr.io/r/stats/anova.html),
  [`confint()`](https://rdrr.io/r/stats/confint.html),
  [`pglmm_profile_LRT()`](https://daijiang.github.io/phyr/reference/pglmm-profile-LRT.md)
  and
  [`pglmm_boot_LRT()`](https://daijiang.github.io/phyr/reference/pglmm_boot_LRT.md)
  work with these models. The estimates are those of glmmTMB with the
  phylogeny as `propto()`: log-likelihoods within 1e-6, coefficients and
  standard errors of the zero inflation within 1e-5, for zero-inflated
  poisson, negative binomial and binomial models of 300 and 1000 species
  x 20 sites, 3 to 4 times faster than glmmTMB at 1000 species (5 s
  against 16 to 21 s).

- `family = "zeroinflated.binomial"` is also available with
  `bayes = FALSE` (it needed `bayes = TRUE`): the binomial distribution
  (logit link) with a probability of zero inflation `zi` the same for
  all observations, fitted with the Laplace approximation; the estimates
  are those of `glmmTMB(family = binomial, ziformula = ~1)` (logLik,
  fixed effects and `zi` within 1e-6 to 1e-4 in the tests, also with a
  phylogenetic term). The response is given as for binomial models
  ([`cbind()`](https://rdrr.io/r/base/cbind.html), proportions with the
  numbers of trials as `weights`, or 0/1), and `ML.init = TRUE` of
  `bayes = TRUE` uses this fit.

- `pglmm(bayes = TRUE)` fits binomial models with the probit and
  complementary log-log links (`family = binomial(link = "probit")` or
  `binomial(link = "cloglog")`, as with `bayes = FALSE`), given to the
  binomial likelihood of INLA (`control.link`); they were an error.

- `pglmm(bayes = TRUE)`: `ML.init = TRUE` is available for all the
  families of `bayes = FALSE` (it was only for gaussian, binomial and
  poisson models; also with `sparse = FALSE`, for random terms in the
  formula), with the warnings of that maximum likelihood fit silenced
  (it only gives starting values); prior `weights` are available for the
  zero-inflated families (they were an error): the numbers of trials of
  zero-inflated binomial proportions, and the weights of the
  log-likelihood of the zero-inflated poisson and negative binomial
  observations, as with `bayes = FALSE`.

- `pglmm(bayes = TRUE)` fits Gamma, beta and beta-binomial models
  (`family = "Gamma"`, `"beta"`, `"betabinomial"`), with the likelihoods
  of INLA and the parameters of `bayes = FALSE`: the Gamma shape
  (`shape`, the precision parameter of INLA), and the precision `phi` of
  the beta and beta-binomial distributions (for the beta-binomial, from
  the overdispersion of INLA, `rho = 1 / (1 + phi)`), with their
  credible intervals (`shape.ci`, `phi.ci`). Their estimates are those
  of `bayes = FALSE` (fixed effects and dispersion within a few percent
  in the tests). Prior `weights` are the numbers of trials of
  beta-binomial models (with proportions as response) and multiply the
  log-likelihood of Gamma and beta observations, as with
  `bayes = FALSE`.

- `bayes = TRUE`: `B.se` holds the posterior standard deviations of the
  fixed effects, and `B.cov` their posterior covariance matrix (it was
  their correlation matrix, documented as a covariance matrix, and its
  names with `sparse_method = "flow"` were `inla_X1`, `inla_X2`, …), so
  that [`vcov()`](https://rdrr.io/r/stats/vcov.html) works, and
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) gives the
  posterior standard deviations as `std.error`.

- `confint(level = )` of models fitted with `bayes = TRUE`: credible
  intervals at any level, from the posterior marginals of the fixed
  effects and of the log precisions of the random terms (only 95%
  intervals were available).

- `pglmm(bayes = TRUE, repulsion = TRUE)` uses the sparse code
  (`sparse = NULL`, the default; it used the dense INLA model, which
  inverts the covariance matrix of all observations, so that its time
  grew with their cube). With repulsion, the precision matrix of a
  phylogeny is its (dense) covariance matrix, which INLA cannot take as
  a sparse matrix; it is written as a field over the branches, with a
  precision proportional to the length of each branch and a stiff
  penalty at each internal node that makes the value of its branch the
  sum of those of its children (the precision matrix of the tips is then
  the covariance matrix of the phylogeny, to about 1e-4, and their
  covariance matrix to about 1e-6). The fits agree with the dense INLA
  model, and are 2 times (100 species by 30 sites) to 30 times (400
  species by 30 sites) faster; 3000 species by 30 sites take about a
  minute. This also works with `sparse_method = "flow"` (the terms with
  repulsion are given to INLA with their precision matrix), for
  repulsion on species, sites or both (`(1 | sp__@site__)`), and with
  `ML.init` (which now fits the maximum likelihood model with repulsion)
  and `simulate(re.form = NA)`.

- `sparse_method`: the documentation says that `"flow"` is slower than
  `"precision"` (about the same up to 1000 species, 1.5 to 3.5 times
  slower for 5000 to 20000 species or community models, 60 times for a
  ladder-like phylogeny of 1000 species).

- [`ggeffects::ggpredict()`](https://strengejacke.github.io/ggeffects/reference/ggpredict.html)
  and
  [`ggeffects::predict_response()`](https://strengejacke.github.io/ggeffects/reference/predict_response.html)
  (with its default `margin = "mean_reference"`) work with
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) and
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
  models: phyr has methods for the generic `get_predictions()` of
  ggeffects and for the generics `find_formula()`, `get_data()` and
  `model_info()` of insight, as these packages have for `glmmTMB()`
  models. With `type = "fixed"` (the default), the predictions of the
  fixed effects with confidence intervals (those of `glmmTMB()` and
  `lme4` models fitted to the same data); with `type = "random"`,
  conditional on the levels of the random terms in the grid; with
  `type = "zero_inflated"`, the mean of zero-inflated models times
  `1 - zi`. They failed with “replacement has … rows, data has …”, as
  ggeffects did not know that these are mixed models.

- [`weights()`](https://rdrr.io/r/stats/weights.html) gives the prior
  weights of
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) and
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
  fits (it was `NULL`), and
  [`extractAIC()`](https://rdrr.io/r/stats/extractAIC.html) the number
  of parameters and the AIC of maximum likelihood fits (`REML = FALSE`,
  `method = "Laplace"`), so that
  [`drop1()`](https://rdrr.io/r/stats/add1.html) and
  [`step()`](https://rdrr.io/r/stats/step.html) compare models with
  different fixed effects (they failed with “no applicable method for
  ‘extractAIC’”); REML and PQL fits, whose log-likelihoods cannot be
  compared, are an error (for REML fits, it says to refit them with
  `REML = FALSE`).

- [`predict()`](https://rdrr.io/r/stats/predict.html) of models fitted
  with `bayes = TRUE` gives posterior standard deviations
  (`se.fit = TRUE`) and credible intervals (`interval = "confidence"`,
  or its synonym `interval = "credible"`, at any `level`), in the format
  of `bayes = FALSE` (the columns `Y_hat`, `lower` and `upper`, and the
  list with `fit` and `se.fit`); they were an error. They come from
  `nsamp` (new argument, default 1000) samples of the posterior: with
  the random effects (`re.form = NULL`), of the joint posterior of the
  fixed and random effects
  ([`INLA::inla.posterior.sample()`](https://rdrr.io/pkg/INLA/man/posterior.sample.html),
  which needs `posterior.sample = TRUE`, the default), or without
  `newdata` of the linear predictor of the observations, for the dense
  and sparse codes and both `sparse_method`s; without random effects
  (`re.form = NA`), of the fixed effects from their posterior marginals
  with their posterior correlations, so that the standard deviations of
  `X b` are those of [`vcov()`](https://rdrr.io/r/stats/vcov.html)
  (within 1% with 10000 samples; those of `inla.posterior.sample()` were
  up to 2% larger), and fits with `posterior.sample = FALSE` have them
  too. The intervals are the quantiles of the samples, on the scale of
  the response with `type = "response"` (of the transformed samples, and
  for the zero-inflated families of `(1 - zi) mu` with the `zi` of each
  sample from the joint posterior, as zi and the intercept are
  correlated, 0.4 in an example); the predictions are unchanged
  (posterior summaries). As with `bayes = FALSE`, new levels of terms
  without phylogeny (`allow.new.levels = TRUE`) are drawn with the
  variance of the term of each sample, new species predicted from
  `cov_ranef` include their variance given the species of the data, and
  other new levels of phylogenetic terms give `NA`. In the tests and
  examples, the posterior standard deviations of the fitted linear
  predictor are those of INLA (mean ratio 0.996), and the intervals of
  gaussian and binomial models are within 0.1 standard errors of those
  of `bayes = FALSE` without random effects, and 5 to 15% wider with
  them (`bayes = FALSE` is conditional on the estimated variances).
  [`ggeffects::ggpredict()`](https://strengejacke.github.io/ggeffects/reference/ggpredict.html)
  of these models gets these credible intervals (it gave the predictions
  without intervals).

- [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) of the
  output of
  [`ranef()`](https://daijiang.github.io/phyr/reference/ranef.md) gives
  the estimates of all the random terms in one long data frame, as
  [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) of
  [`lme4::ranef()`](https://rdrr.io/pkg/nlme/man/random.effects.html):
  one row per level of each term, with the columns `component` (the name
  of the term, e.g. `"1|sp__"`), `grpvar` (its grouping variables,
  e.g. `"sp__"`, `"sp"` or `"sp__@site"`), `term` (`"(Intercept)"` or
  the covariate of a random slope), `grp` (the level; for nested terms
  the levels of the two grouping variables joined by `":"`), `condval`
  (the estimate), `condsd` (the conditional standard deviation of
  `condVar = TRUE`, or the posterior standard deviation of
  `bayes = TRUE`) and, for `bayes = TRUE`, `lower` and `upper` (95%
  credible interval). The values and standard deviations are those of
  `lme4` for the same model.

- `family` of
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) and
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
  accepts the family objects and names of glmmTMB for its families,
  matched by their names and links (glmmTMB is not needed):
  [`glmmTMB::nbinom2()`](https://rdrr.io/pkg/glmmTMB/man/nbinom2.html)
  and `"nbinom2"` are `"nbinomial"`,
  [`glmmTMB::beta_family()`](https://rdrr.io/pkg/glmmTMB/man/nbinom2.html)
  and `"beta_family"` are `"beta"`,
  [`glmmTMB::betabinomial()`](https://rdrr.io/pkg/glmmTMB/man/nbinom2.html)
  is `"betabinomial"`, and `Gamma(link = "log")` is `"Gamma"` (as
  before), with `bayes = FALSE` and `bayes = TRUE`. Other links
  (e.g. `nbinom2(link = "sqrt")`,
  [`Gamma()`](https://rdrr.io/r/stats/family.html) with its default
  inverse link),
  [`glmmTMB::nbinom1()`](https://rdrr.io/pkg/glmmTMB/man/nbinom2.html)
  and `MASS::negative.binomial(theta)`, whose `theta` is fixed (that of
  `"nbinomial"` is estimated), are errors that say what to use.

- `na.action` argument of
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) and
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md),
  as in [`lm()`](https://rdrr.io/r/stats/lm.html) and `lme4`: `na.omit`
  (or `NULL`, the default, which does not depend on
  `options("na.action")`: the rows with missing values are dropped, as
  before), `na.exclude` (they are dropped from the fit, and
  [`residuals()`](https://rdrr.io/r/stats/residuals.html),
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
  [`predict()`](https://rdrr.io/r/stats/predict.html) and
  [`simulate()`](https://rdrr.io/r/stats/simulate.html) of the data give
  `NA` for them, so that their values have one row per row of `data`, as
  with [`naresid()`](https://rdrr.io/r/stats/nafns.html)), or `na.fail`
  (an error, before the fit, if a row has missing values). The fitted
  model stores the rows not used as `na.action` (their indices in
  `data`, named by its row names, with class `"omit"` or `"exclude"`),
  as [`lm()`](https://rdrr.io/r/stats/lm.html). All the code paths
  (`bayes = FALSE` and `TRUE`, sparse and dense, `random.effects` lists)
  are supported.

- `subset` argument of
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) and
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md),
  as in [`lm()`](https://rdrr.io/r/stats/lm.html) and `lme4`: an
  expression evaluated in `data` (e.g. `subset = site != "s1"`), a
  logical vector, or the indices or row names of the rows to use. It is
  applied before everything else (after the `weights` are evaluated for
  all the rows), so that the fit is that of the rows given (the same
  estimates as with `data[subset, ]`), and is kept in the call for
  [`update()`](https://rdrr.io/r/stats/update.html),
  [`anova()`](https://rdrr.io/r/stats/anova.html) and the bootstrap
  tests.

- `contrasts` argument of
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) and
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md),
  as in [`lm()`](https://rdrr.io/r/stats/lm.html) and `lme4`: a named
  list of the contrasts of the factors of the fixed effects (a function,
  its name or a matrix, e.g. `contrasts = list(f = "contr.sum")`), set
  on the factors of the data of the fit after their unused levels are
  dropped (character and logical variables are made factors), so that
  all the code paths (`bayes = FALSE` and `TRUE`),
  `predict(newdata = )`,
  [`model.matrix()`](https://rdrr.io/r/stats/model.matrix.html) and
  emmeans use them. The fixed effects, their standard errors and the
  log-likelihood are those of `lme4::lmer(contrasts = )`.

- `samp_var` argument of
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) and
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md):
  known sampling variances of gaussian observations, for phylogenetic
  meta-analyses (effect sizes with their sampling variances) and species
  means with their standard errors (square them). A column of `data`
  (`samp_var = vi`, or `"vi"`) or a vector with one value per row. The
  model is y = X b + Z u + e + m, with m ~ N(0, diag(v)) for the known
  variances v and a residual e whose variance is estimated (it can be
  zero), as
  `metafor::rma.mv(yi, vi, random = list(..., ~ 1 | obs), R = ...)`;
  with `add.obs.re = FALSE`, no residual (as `rma.mv()` without
  `~ 1 | obs`). The variances of the random terms are then absolute
  ones. Fitted by ML or REML with the sparse code (the variance step of
  the sparse PQL code, with the weights 1 / v and the residual as an
  observation-level variance, and the fixed effects profiled out by
  generalized least squares), with the methods of the other fits
  ([`ranef()`](https://daijiang.github.io/phyr/reference/ranef.md),
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
  [`predict()`](https://rdrr.io/r/stats/predict.html),
  [`residuals()`](https://rdrr.io/r/stats/residuals.html),
  [`simulate()`](https://rdrr.io/r/stats/simulate.html),
  [`confint()`](https://rdrr.io/r/stats/confint.html),
  [`pglmm_profile_LRT()`](https://daijiang.github.io/phyr/reference/pglmm-profile-LRT.md),
  [`pglmm_boot_LRT()`](https://daijiang.github.io/phyr/reference/pglmm_boot_LRT.md),
  and `subset`, `na.action` and `contrasts`). The log-likelihoods, fixed
  effects and variances are those of `rma.mv()` (with
  `control = list(REMLf = FALSE)`), to 1e-9, 1e-7 and 1e-6; with 1000
  species and 2475 effect sizes, the fit takes 0.5 s (27 s with
  `rma.mv()`). Not yet available with `sparse = FALSE`, `bayes = TRUE`
  or `weights`.

- [`pglmm_heterogeneity()`](https://daijiang.github.io/phyr/reference/pglmm_heterogeneity.md),
  also shown by [`summary()`](https://rdrr.io/r/base/summary.html) of
  models with `samp_var`: the heterogeneity of a (phylogenetic)
  meta-analysis, as Nakagawa and Santos (2012) and metafor: the typical
  sampling variance (n - p) / tr(P), the I2 of each random term and of
  the residual (its variance over the total with the typical sampling
  variance, adding up to the total I2), the share of each term in the
  variance of all the terms (for the phylogenetic term, the phylogenetic
  heritability H2), and the test of residual heterogeneity QE = y’ P y
  with n - p degrees of freedom. They agree with `rma.mv()` (QE and the
  typical sampling variance to 1e-10, I2 to the precision of the
  variances).

- [`update()`](https://rdrr.io/r/stats/update.html) method
  ([`update.communityPGLMM()`](https://daijiang.github.io/phyr/reference/update.communityPGLMM.md)),
  as that of `lme4`: the call is evaluated in the environment of the
  formula, then in the global environment, then where
  [`update()`](https://rdrr.io/r/stats/update.html) is called, so that
  models fitted inside functions can be updated
  ([`update.default()`](https://rdrr.io/r/stats/update.html) gave an
  error, or silently used another data set of the same name where
  [`update()`](https://rdrr.io/r/stats/update.html) was called).

- Zero-inflated models (`bayes = FALSE`), as `glmmTMB`:
  `predict(type = "zprob")` (the probability of zero inflation),
  `"zlink"` (its logit) and `"conditional"` (the mean of the count
  distribution, without zero inflation), with `se.fit` and `interval`;
  [`confint()`](https://rdrr.io/r/stats/confint.html) (Wald intervals,
  rows `"zi~(Intercept)"`, …, `parm = "zi"`) and
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) (rows of
  the component `"zi"`, with a column `component`) give the coefficients
  of zero inflation, also the intercept `logit(zi)` of a constant zi.

- `ziformula` can have an offset (e.g. `~ x + offset(o)` or
  `~ 1 + offset(o)`), as in `glmmTMB`.

- `weights` of
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) and
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
  can be 0 (it was an error): the rows with weights of 0 are not used in
  the fit, with a message, as rows with missing values (`na.action`; not
  an error with `na.fail`). The log-likelihoods are those of the data
  without these rows, and those of `glmmTMB()` with the weights of 0.

- `offset` argument of
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) and
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md),
  as in [`glm()`](https://rdrr.io/r/stats/glm.html) and `lme4`: an
  expression of columns of `data` (`offset = log(area)`), the name of a
  column, or a vector with one value per row. It is added to the formula
  as an [`offset()`](https://rdrr.io/r/stats/offset.html) term
  ([`formula()`](https://rdrr.io/r/stats/formula.html) shows it), so
  that all the code paths, `predict(newdata = )` (which uses the offset
  of `newdata`, as [`glm()`](https://rdrr.io/r/stats/glm.html)), refits,
  [`update()`](https://rdrr.io/r/stats/update.html) and
  [`anova()`](https://rdrr.io/r/stats/anova.html) use it; a vector is
  kept with the rows of the data (with `subset` and missing values). The
  log-likelihoods are those of `glmer(offset = )`.

- Random terms with more than two grouping factors, as in `lme4`:
  `(1 | a/b/c)` (`(1 | a) + (1 | b:a) + (1 | c:b:a)`) and `(1 | a:b:c)`
  (they were an error, “Nested terms have two grouping variables”). The
  factors without a phylogeny of a term are combined into their
  interaction (the column `c.b.a` of the data of the fit, with the
  levels `"1:2:1"`, …), so that `(1 | sp__:b:a)` is the nested term
  `(1 | sp__@b.a)`; [`formula()`](https://rdrr.io/r/stats/formula.html)
  writes the term `(1 | c:b:a)`, and
  [`update()`](https://rdrr.io/r/stats/update.html), refits and
  [`predict()`](https://rdrr.io/r/stats/predict.html) or
  [`simulate()`](https://rdrr.io/r/stats/simulate.html) with `newdata`
  make the column. The fits are those of `lmer()` (log-likelihoods
  within 1e-6, ML and REML).

- [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md)
  without `data` (or with `data = NULL`) takes the variables of the
  formula, the grouping variables of the random terms included, and of
  the `ziformula` from the environment of the formula, as
  [`lm()`](https://rdrr.io/r/stats/lm.html) and `lme4` (the grouping
  variables were not found: “The grouping variable sp of the random term
  (1 \| sp\_\_) is not in the data”).
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
  without data says that it needs data with the species as row names (it
  failed with an error about `cov_ranef`).

### Bug fixes

- `bayes = TRUE`: binomial responses given as
  [`cbind()`](https://rdrr.io/r/base/cbind.html) of expressions
  (e.g. `cbind(n - failures, failures)`) fitted the first variable of
  the expression (`n`) as the numbers of successes, without an error;
  INLA now gets the evaluated response, as
  [`glm()`](https://rdrr.io/r/stats/glm.html) and `bayes = FALSE`.
  Factor and logical responses of binomial models (the first level or
  `FALSE` a failure) failed, and transformed responses such as `log(y)`
  are also evaluated before they are given to INLA.
- `bayes = TRUE`: columns of the data named `diagonal`, `pcprior`,
  `s2.init`, `inla_Cmat` or as other objects of the model given to INLA
  replaced them, since INLA looks for the arguments of its model terms
  in the data first (e.g. a column `diagonal` changed the estimated
  variances, and `pcprior` gave an error). They are now in one object
  with a reserved name, and INLA gets the columns of the model matrix
  (as `inla_X1`, `inla_X2`, …), the response and the offset, not the
  data.
- `bayes = TRUE, ML.init = TRUE` with `sparse = FALSE`: the maximum
  likelihood variances were given to INLA as initial values in the wrong
  order when a nested term came before a term with one value per level
  in the formula (e.g. `(1 | sp__@site) + (1 | site)`), so that each
  started from the variance of another term. (With the sparse code, the
  default, they were in the right order.)
- [`simulate()`](https://rdrr.io/r/stats/simulate.html) of models fitted
  with `bayes = TRUE`: works for `sparse_method = "flow"` (it was not
  available); with `re.form = NA`, for `random.effects` lists without
  names with the dense code (it could not find the terms); and for fits
  with `return.fitted.marginals = FALSE`, by drawing from the joint
  posterior as with `full = TRUE` (it failed with a cryptic error;
  without the posterior samples either, the error says what to refit).
- `bayes = TRUE`: the samples of the joint posterior
  (`simulate(full = TRUE)`, and the summaries of the random effects of
  `sparse_method = "flow"` other than their means in
  [`ranef()`](https://daijiang.github.io/phyr/reference/ranef.md))
  follow the seed of R
  ([`set.seed()`](https://rdrr.io/r/base/Random.html),
  `simulate(seed = )`); INLA drew them with a random seed, so that they
  differed at each call.
- `predict(newdata = )` of models fitted with `sparse_method = "flow"`
  uses the exact posterior means of the random effects, without sampling
  the joint posterior (it drew 1000 samples per phylogenetic term,
  e.g. 20 seconds for a model with two such terms; now 0.02 seconds),
  and [`ranef()`](https://daijiang.github.io/phyr/reference/ranef.md)
  draws the samples of all these terms at once (twice faster with two
  terms).
- `bayes = TRUE`: the credible intervals of the variances (`s2r.ci`,
  `s2n.ci`, `s2resid.ci`) are named by term (their rows were “Precision
  for …”), and their columns are `0.025quant` and `0.975quant` (they
  held the 2.5% and 97.5% quantiles of the variances under the names
  `0.975quant` and `0.025quant`). The printed summaries of zero-inflated
  models give the zero-inflation probability once (it was printed
  twice).
- [`fixef()`](https://daijiang.github.io/phyr/reference/fixef.md) of
  models fitted with `bayes = TRUE` gives the posterior standard
  deviations of the fixed effects (`Std.Error`) with their credible
  intervals; its `Pvalue` column, 0.04 when the 95% credible interval
  excluded zero and 0.6 otherwise, was not a p-value and is gone.
- `bayes = TRUE`: the default prior of gaussian models with `weights`
  (`prior = "pc.prior.auto"`) uses the residual standard deviation of
  the weighted linear model (it used the unweighted one); `H` of
  binomial models with more than one trial is the proportions minus the
  fitted probabilities (it was the numbers of successes minus the
  probabilities); [`simulate()`](https://rdrr.io/r/stats/simulate.html)
  of poisson and negative binomial models with `weights` warns that it
  ignores them, as with `bayes = FALSE`.
- `bayes = TRUE`: `prior` and `marginal.summ` are checked before the
  model is fitted (a misspelled value gave an error from INLA after the
  fit, or a cryptic one); `s2.init` should have one value or one per
  random term (and the residual variance of gaussian models): other
  lengths were used silently, with the values of some terms given to
  others, and one value gave missing initial values to all terms but the
  first.
- `bayes = TRUE`: `H` of zero-inflated models is the response minus the
  fitted values, `(1 - zi)` times the means of the count (or binomial)
  part, as [`fitted()`](https://rdrr.io/r/stats/fitted.values.html) (it
  was the response minus the means of the count part, whose mean was
  below zero).
- `simulate(re.form = NA)` of models fitted with `bayes = TRUE` (with
  the default `full = FALSE`) draws the fixed effects with their
  posterior correlations (`B.cov`, through a Gaussian copula on their
  posterior marginals); they were drawn independently, so that the
  variance of the simulated responses was wrong when the fixed effects
  are correlated (twice too large with an uncentred covariate). The
  documentation of `full` says that with `re.form = NULL`, the means of
  the observations are drawn from their own marginals.
- [`plot_bayes()`](https://daijiang.github.io/phyr/reference/plot_bayes.md):
  works when a random term has the name of a fixed effect (e.g. a random
  slope `x` of a `random.effects` list); it failed with `sort = TRUE`
  (“factor level is duplicated”), and plotted twice the samples of both
  with `sort = FALSE`.
- [`df.residual()`](https://rdrr.io/r/stats/df.residual.html) of models
  fitted with `bayes = TRUE` counts the dispersion parameters (`theta`
  of negative binomial models, `zi` of zero-inflated models), as
  documented and as with `bayes = FALSE`.
- `bayes = TRUE`, smaller fixes: zero-inflated models store the name of
  the family given (`zeroinflated.poisson`, as with `bayes = FALSE`; it
  was the name used by INLA, `zeroinflatedpoisson1`), and their summary
  says “zero-inflated” once; with `random.effects` lists without names
  (`sparse = FALSE`), the variances (`ss`),
  [`plot_bayes()`](https://daijiang.github.io/phyr/reference/plot_bayes.md)
  and the warning about the prior name the terms as
  [`VarCorr()`](https://daijiang.github.io/phyr/reference/VarCorr.md)
  (“non-nested 1”, …; they had no names, or were labelled 1, 2, … and
  `inla_effects[["1"]]`); with `sparse_method = "flow"` and
  `marginal.summ = "mode"`, the estimates of
  [`ranef()`](https://daijiang.github.io/phyr/reference/ranef.md) are
  the modes of the posterior samples (they were their medians);
  `marginal.summ` documents that with “median” or “mode”, the
  predictions of the data and those of `newdata` with the same data
  differ, and that those of the flow are from samples.
- Gamma and beta models (`bayes = FALSE`) whose variances are estimated
  at or near zero no longer give the warnings “CHOLMOD warning ‘matrix
  not positive definite’” and “NaNs produced”: the Laplace approximation
  treats a matrix of the mode that is not positive definite (at a bad
  start, where eta and the weights overflow) as a failed start, and
  seeks the mode again from zero random effects (CHOLMOD only warned,
  and the factor was used); the beta density uses `plogis(-eta)` for
  `1 - mu` (which was 0 for `eta > 37`), and the points of the line
  search where it is not defined are rejected without a warning. The
  estimates are unchanged.
- `bayes = TRUE`: covariates with non-syntactic names (`` `my x` ``) and
  terms such as `splines::ns(x, 2)` were an error from INLA (“object ‘my
  x’ not found”, “attempt to set an attribute on NULL”); INLA now gets
  the columns of the model matrix, as `bayes = FALSE`.
- Deviance residuals (the default of
  [`residuals()`](https://rdrr.io/r/stats/residuals.html)) of beta and
  beta-binomial models were 0 for many observations (e.g. 89 of 300):
  the log density of the saturated model was taken at a mean equal to
  the response, where it is not at its maximum for these distributions
  (with their precision `phi`), and can be below that at the fitted
  mean; it is now the maximum over the mean.
- Infinite values in the response or the covariates (e.g. `log(y)` with
  zeros) are an error naming them; the sparse code (the default for
  gaussian models) returned a fit of `NaN` with `convcode` 0, and the
  others errors such as “NA/NaN/Inf in foreign function call”. Negative
  binomial models of a response that is 0 for all observations are an
  error, as poisson models (they gave an intercept of -52 and a positive
  log-likelihood, without a warning).
- Contrasts set on a factor of the fixed effects
  (e.g. `contrasts(f) <- contr.sum(3)`) are used, as by
  [`lm()`](https://rdrr.io/r/stats/lm.html) and `lme4`; they were
  dropped with the unused levels of the factors, so that the fixed
  effects were those of treatment contrasts. When the factor has unused
  levels, these are dropped with its contrasts, with a warning.
  `predict(newdata = )` no longer warns “contrasts dropped from factor”.
- With `random.effects`, random terms in the formula are an error: they
  were silently not fitted (e.g. `y ~ x + (1 | site)` with the terms of
  species in `random.effects` fitted only the latter). `cov_ranef`,
  which is not used with `random.effects`, gives a warning.
- Observation-level terms written as in `lme4`, `(1 | id)` with one
  level of `id` per observation, are recognized as nested ones such as
  `(1 | sp@site)`: poisson and binomial models no longer add `1|obs` as
  well (the two split the variance between them), and they are dropped
  with a warning from gaussian models (whose residual variance they are
  confounded with) and binary data. A grouping variable named `obs` (not
  one level per observation) is an error when `1|obs` is added, instead
  of being replaced by `1|obs` (`sparse = FALSE`) or fitted under the
  same name. Binary data given as `cbind(y, 1 - y)` or with weights of 1
  no longer get `1|obs`, as documented.
- Zero-inflated models, and beta models of proportions near 0 or 1
  (`bayes = FALSE`), no longer fail from the default starting values
  (“NA/NaN gradient evaluation”; 7 of 20 simulated zero-inflated poisson
  data sets, without phylogeny, which `glmmTMB` fitted): the log density
  of a zero of these families is not concave, so that the matrix of the
  Newton steps of the search for the mode of the random effects was not
  positive definite at the start; these steps use the observed
  information bounded below by zero where it is negative (the
  log-likelihood, at the mode, uses the exact one). The fits are those
  of `glmmTMB` (log-likelihoods within 1e-7 in 40 zero-inflated poisson,
  15 zero-inflated binomial and 10 beta fits). With Matrix 1.7, whose
  factorization gives an error instead of a warning for a matrix that is
  not positive definite, the start from zero random effects is tried
  again as intended. The message of a failed fit of binomial data says
  that complete separation is one of the possible causes.
- Maximum likelihood fits with the Laplace approximation
  (`REML = FALSE`) restart the joint estimation of the fixed effects,
  the variances and the dispersion from the corners of the pairs of
  terms (e.g. `1|sp` and `1|sp__`) and inside the variances at zero, as
  the first stage did: zero-inflated negative binomial fits could stop,
  with `convcode` 0, at an optimum with the variance of `1|sp__` at
  zero, 0.4 to 0.7 below the maximum (2 of 20 simulated data sets; the
  fits are now those of `glmmTMB`).
- Standard errors of negative binomial (and zero-inflated negative
  binomial) models of counts above 1e6 came from second differences of
  the log-likelihood (e.g. 13% too small), as the derivative in the
  dispersion was missing for these counts; it is computed with
  [`digamma()`](https://rdrr.io/r/base/Special.html), and the standard
  errors are those of `glmmTMB`.
- `cov_ranef` is checked before the fit, with clear errors: a phylogeny
  not in a list (`cov_ranef = tree`), a list without names, a
  `multiPhylo` (several phylogenies), a distance matrix (`dist`, not a
  covariance matrix) or another kind of object gave errors such as
  “object ‘Vphy’ not found” or “cov_ranef has edge, edge.length,
  tip.label, Nnode”; a data frame of numbers is taken as a matrix. The
  dense code (`sparse = FALSE`) no longer reads the elements of
  `cov_ranef` that no phylogenetic term uses (they gave errors such as
  “undefined columns selected”), as the sparse code.
- Factor and logical responses of binomial models are accepted by the
  dense PQL code (`method = "PQL", sparse = FALSE`), as by the other
  code paths (the first level, or `FALSE`, a failure; it failed with
  “Estimation of B failed.”); with the other families, they are an
  error.
- The check of complete separation (a level of a factor whose responses
  are all 0, or all successes) looks only at the factors with a main
  effect: a factor only in an interaction (e.g. `x + f:x`, slopes by
  level) stopped the fit, whose estimates are finite.
- Covariates that are not in `data` but in the environment of the
  formula (e.g. a vector `z` in `y ~ x + z`) are added to the data
  before its rows are dropped or reordered:
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) failed
  with “variable lengths differ” when rows with missing values were
  dropped, and
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
  used them in the order of the rows as given, not in that of the data
  resorted to match the phylogeny, so that their estimates were wrong
  (e.g. a slope of -0.35 instead of 0.91) when the rows of `data` were
  not in the order of the tips.
- `simulate(re.form = <formula>)` (some of the random terms) of the data
  of the fit uses the prior weights and the numbers of trials of the
  fit, as with `re.form = NULL` or `NA`: the residual variance of
  weighted gaussian models was that of a weight of 1, binomial
  proportions with the numbers of trials as weights were an error
  (“simulate() with newdata needs the numbers of trials”), and the other
  prior weights were ignored without the warning.
- `pglmm_predicted_values(re.form = <formula>)` gives the predictions
  with these random terms, as
  [`predict()`](https://rdrr.io/r/stats/predict.html); it took any
  `re.form` other than `NULL` as `NA` (no random terms).
- [`simulate()`](https://rdrr.io/r/stats/simulate.html) of
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
  fits with `newdata` takes the species from the row names of `newdata`,
  as [`predict()`](https://rdrr.io/r/stats/predict.html) (it failed with
  “newdata does not have the variables of the random term”), and names
  the rows of the simulations as those of `newdata`.
- Loading phyr no longer attaches INLA (it put the package, with its 397
  functions, at the second position of the search path, which packages
  must not change): phyr calls the functions of INLA with `INLA::`. Code
  that used functions of INLA after loading only phyr needs
  [`library(INLA)`](https://rdrr.io/r/base/library.html).
- `bayes = TRUE`: hyperparameters of the likelihood (the residual
  precision of gaussian models, the dispersion, the zero inflation)
  fixed in `bayes_options$control.family` are an error: the estimates of
  the other hyperparameters were read in their place (e.g. a zero
  inflation of 156, the precision of a random term). Counts that are not
  integers, or negative, are an error for poisson, negative binomial,
  binomial and beta-binomial models (INLA crashed after a retry), and
  `B` is named by the fixed effects, as with `bayes = FALSE` (it had no
  names).
- `bayes = TRUE`: models with nested terms of slopes
  (e.g. `x|sp__@site`), which only the dense code fits, use it by
  default; they failed with “Nested random term for slope is not allowed
  yet” unless `sparse = FALSE` was given. With `bayes = FALSE`, the
  error says that these terms need `bayes = TRUE`.
- `s2.init` of the dense code (`sparse = FALSE`) has one value or one
  per random term, as with the sparse code: other lengths were recycled
  or cut without a warning. For gaussian models, all the code paths
  accept one more value, which is not used, so that `ss^2` of a fit (the
  ratios of the variances to the residual variance, then the residual
  variance) can be given (the sparse code gave an error).
- [`anova()`](https://rdrr.io/r/stats/anova.html) of models given as
  objects (e.g. `do.call(anova, list(m1, m2))`) names them `MODEL1`,
  `MODEL2`, … (as `lme4`): the row names of the table were the deparsed
  fits, thousands of characters long.
- [`pglmm_boot_LRT()`](https://daijiang.github.io/phyr/reference/pglmm_boot_LRT.md)
  gives the first error of the refits of the simulated data sets that
  failed, in its error (when none could be fitted) and in its warning
  (when more than 5% failed); it said only that the models could not be
  fitted.
- Random slopes written as in `lme4` without an intercept,
  `(-1 + x | sp)`, `(x - 1 | sp)` and `(x + 0 | sp)`, are `x|sp`, as
  `(0 + x | sp)` was (they were errors such as “The covariate x - 1 …
  must be a column of data”). Grouping variables and covariates of
  random terms with non-syntactic names (`` (1 | `my sp`) ``) are an
  error asking to rename them; it said that they were not in the data.
- `repulsion` of the wrong length is an error that says how many values
  are needed and for which terms (“The number of repulsion terms
  specified is not correct: please double check”). Phylogenies that are
  unrooted (not ultrametric, with a basal trichotomy, e.g. from maximum
  likelihood) give a warning: their basal node is taken as the root,
  which sets the covariances of the species; root them first.
- [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) of PQL fits note
  that their log-likelihood (that of the gaussian model of the working
  response) cannot be used to compare models, and
  [`glance()`](https://generics.r-lib.org/reference/glance.html) gives
  the warning of [`logLik()`](https://rdrr.io/r/stats/logLik.html) for
  them; both gave the values without a word.
- `ranef(condVar = TRUE)`, `predict(se.fit = TRUE)` and the other
  conditional variances of Laplace fits with a negative weight (where
  the log density of an observation is not concave, e.g. a zero count of
  a beta-binomial model with a large fitted mean) no longer give the
  warning “NaNs produced” (from a log-determinant that they do not use);
  the values are unchanged.
- `simulate(re.form = NA)` of models fitted with
  `bayes = TRUE, sparse = FALSE` no longer shows the message of
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) that a
  covariance matrix of `random.effects` is that of a phylogeny, which
  should be given instead.
- `bayes = TRUE`: `B.init` gives a warning that it is not used (INLA
  finds the fixed effects from its own initial values; it was ignored
  without a word), except with `ML.init = TRUE` for binomial, gaussian
  and poisson models, where it starts the fit by maximum likelihood. The
  credible interval of the zero inflation (`zi.ci`) is named `zi`, as
  with `bayes = FALSE` (it had INLA’s name, e.g. “zero-probability
  parameter for zero-inflated poisson_1”).
- Clearer errors: formulas given as strings (`"y ~ x + (1 | sp__)"`, as
  in `lme4`) are converted to formulas by
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) and
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md);
  the family is checked before the weights, so that a misspelled family
  with weights gets the error of the family; a phylogeny given as the
  third argument (`family`, e.g. `pglmm(f, d, tree)`) gets an error
  saying to give it in `cov_ranef`.
- Families other than gaussian (`bayes = FALSE`): the search for the
  mode of the random effects starts from zero random effects when that
  is better than the previous mode. After a trial point with variances
  near zero, the previous mode was a bad start (extreme linear
  predictors, with weights of about zero), and the search stopped there:
  beta models fitted by REML often stopped at the starting values (a
  variance of 0.25 and a log-likelihood of about -2e5) without a
  warning.
- Binomial models with a binary response (0/1, logical or factor) and
  `weights` (case weights) no longer get the observation-level term
  `1|obs`: any weight other than 1 was taken as numbers of trials, and
  the variance of `1|obs`, which cannot be estimated with all-or-nothing
  outcomes, was absurd (and the fixed effects with it). They now agree
  with `glmer()`. Proportions with weights (numbers of trials) still get
  it.
- [`anova()`](https://rdrr.io/r/stats/anova.html) (refits of REML fits
  by ML) and
  [`pglmm_boot_LRT()`](https://daijiang.github.io/phyr/reference/pglmm_boot_LRT.md)
  (refits from the call) refit the models with the data of the fit (the
  rows used, with their weights and sampling variances), as `refitML()`
  of `lme4`: they evaluated the call again, and used the data object as
  it was then, so that data changed (or replaced by another object of
  the same name) since the fit silently changed the test. Models with
  `random.effects` lists, still refitted from the data of the call, give
  an error if it has changed.
- `random.effects` lists with the sparse code (the default): a
  phylogenetic term and its non-phylogenetic partner (the same groups,
  e.g. a covariance matrix of the phylogeny and an identity matrix for
  the same species) are paired by their content, so that the restarts
  for the local optima of these nearly confounded terms are run. They
  were paired by name, which list terms do not have, and the fit could
  stop at a worse local optimum than the formula or `sparse = FALSE`
  (e.g. the phylogenetic variance at zero), without a warning.
- [`confint()`](https://rdrr.io/r/stats/confint.html) (profile intervals
  of the variances) of models whose variances are all estimated at zero
  (e.g. poisson models with `add.obs.re = FALSE`): the intervals were
  \[0, 0\], since the first step of the profiles was a tenth of the
  typical standard deviation of the terms, zero there. They now agree
  with `lme4`.
- Zero-inflated models (`bayes = FALSE`): the standard errors and
  confidence intervals of the mean `(1 - zi) mu`
  (`predict(type = "response", se.fit = TRUE)` or
  `interval = "confidence"`, and the zero-inflated types of ggeffects)
  include the uncertainty of `zi` and its covariance with the fixed
  effects (delta method, as `glmmTMB`; the intervals are those of the
  logarithm of the mean). They had `zi` fixed at its estimate, and were
  up to 30% too small. The fit keeps the covariance matrix of the fixed
  effects and the coefficients of zero inflation (`zi.Bcov`, and
  `zi.logit.var` for a constant `zi`).
- `predict(newdata)` and `simulate(newdata)` of models with a
  `ziformula`: the variables of the `ziformula` must be in `newdata` (an
  error otherwise). They were taken from the environment of the formula,
  e.g. a variable of the same name in the global environment, without a
  warning.
  [`insight::find_formula()`](https://easystats.github.io/insight/reference/find_formula.html)
  gives the `ziformula` (`zero_inflated`) and
  [`insight::get_data()`](https://easystats.github.io/insight/reference/get_data.html)
  its variables, so that ggeffects predictions of the zero-inflated
  types work with them.
- `emmeans(component = "zi")` gives the estimated marginal means of the
  zero inflation (logit scale, as `glmmTMB`); `component` was ignored,
  and the means were those of the conditional model. Other components
  (e.g. `"response"`) give an error.
- `random.effects` lists work with `subset`, and with missing values in
  the variables of a `ziformula` (their vectors and matrices, for the
  rows of the data given, are subset with the data; both gave an error);
  variables of a `ziformula` found outside the data (in the environment
  of the formula) are subset with the data by `subset` (an error).
- `bayes = TRUE` with nested terms given to INLA as lists
  (`bayes_nested_matrix_as_list = TRUE`, or a singular nested matrix):
  the levels of `1|sp@site__` were labeled with the wrong grouping
  variables in
  [`ranef()`](https://daijiang.github.io/phyr/reference/ranef.md)
  (species as sites and sites as species), and `predict(newdata)` did
  not find them. The columns of
  [`ranef()`](https://daijiang.github.io/phyr/reference/ranef.md) are in
  the order of the term.
- Families other than gaussian (`bayes = FALSE`): a warning when the
  standard errors of fixed effects are huge or not available, e.g. with
  complete separation by a covariate (the fit reported convergence, with
  standard errors of 1e12, without a warning of phyr).
- Methods, as [`lm()`](https://rdrr.io/r/stats/lm.html) and `lme4`:
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html) and
  [`residuals()`](https://rdrr.io/r/stats/residuals.html) are named by
  the row names of the data;
  [`weights()`](https://rdrr.io/r/stats/weights.html) gives the numbers
  of trials of binomial models (also of `cbind(successes, failures)`; it
  gave ones) and is padded with `NA` with `na.action = na.exclude`;
  `residuals(type = "deviance")` of gaussian models gives the response
  residuals (an error); `predict(newdata)` has `na.action` (`na.omit`
  drops the rows with missing predictions, `na.fail` stops; it was
  ignored), and with `allow.new.levels = TRUE`, missing levels of
  grouping variables get the random effect of a new level, zero (`NA`);
  `vcov(full = TRUE)` of zero-inflated models gives the covariance
  matrix of the fixed effects and the coefficients of zero inflation (as
  `glmmTMB`), and arguments that were silently ignored give a warning
  (`vcov(full = TRUE)` of other models, `confint(method = )`) or an
  error (`model.matrix(type = "random")`); `subset = TRUE` (or `FALSE`)
  is recycled, as by [`lm()`](https://rdrr.io/r/stats/lm.html);
  `predict(newdata)` of models with contrasts on a logical variable no
  longer warns that it is not a factor; `anova(refit = FALSE)` of REML
  and ML fits says so.
- `simulate(newdata = )`: for models with known sampling variances
  (`samp_var`), the sampling variances of the rows of `newdata` (its
  variable of `samp_var`) are added to the residual variance (they were
  ignored, so that models with `add.obs.re = FALSE` simulated no noise;
  without the variable, a warning); for binomial proportions with the
  numbers of trials as `weights`, the numbers of trials are taken from
  the variable of the weights in `newdata`, and proportions are
  simulated (an error before, which asked for
  `cbind(successes, failures)`).
- [`insight::get_data()`](https://easystats.github.io/insight/reference/get_data.html)
  (used by ggeffects and marginaleffects) gives the variables of the
  model as for [`lm()`](https://rdrr.io/r/stats/lm.html), `lme4` and
  `glmmTMB` models: the columns of the data (e.g. `x` and `o` for
  `log(x + 5) + offset(log(o))`) of the fixed effects, the response, the
  `ziformula`, the weights and the grouping variables; it gave the
  columns of the model frame (`log(x + 5)`, `offset(log(o))`), so that
  ggeffects could not vary `x`.
- Phylogenies and covariance matrices with duplicated tip labels (or row
  names) give an error, in `cov_ranef` of
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) and
  `phy` of
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md):
  the rows of the data were matched to the first of them, without a
  warning.
- Clearer errors for responses that the families cannot take: character
  responses (they were coerced to `NA`, with a warning, and the fit
  failed with “missing value where TRUE/FALSE needed” or used only the
  other rows), matrices other than `cbind(successes, failures)` of
  binomial models (“non-conformable arguments”), constant gaussian
  responses (the fit had standard errors of 0) and data without a
  complete row (an error about a grouping variable with a single level).
  Non-integer responses of poisson models give one warning (there was
  one of [`dpois()`](https://rdrr.io/r/stats/Poisson.html) for each
  observation).

### Documentation

- [`?pglmm`](https://daijiang.github.io/phyr/reference/pglmm.md)
  (argument `bayes`), the vignette “Usage of pglmm()” and the README say
  when to use `bayes = TRUE`: both fits give similar estimates for all
  the families, and `bayes = FALSE` was faster at all the sizes we tried
  (2 to 5 times for most families, with 5000 to 100,000 observations;
  the vignette “Performance benchmark” has the times), so the size of
  the data is not a reason to use INLA; use it for posterior
  distributions (credible intervals of all the parameters, DIC and
  WAIC).
- The help pages and vignettes were brought up to date with the families
  and methods added since phyr 1.9.0:
  e.g. [`?pglmm`](https://daijiang.github.io/phyr/reference/pglmm.md)
  lists all the families in its Value and the elements `phi`, `zi`,
  `WAIC`, `df`, `prior.weights` and `offset`, corrects the equations of
  its Details, says that `1|obs` is not added for binary data and which
  arguments are only used by PQL, and no longer says that `bayes = TRUE`
  with `repulsion` uses dense matrices;
  [`?pglmm_compare`](https://daijiang.github.io/phyr/reference/pglmm_compare.md),
  [`confint()`](https://rdrr.io/r/stats/confint.html),
  [`pglmm_profile_LRT()`](https://daijiang.github.io/phyr/reference/pglmm-profile-LRT.md),
  [`pglmm_boot_LRT()`](https://daijiang.github.io/phyr/reference/pglmm_boot_LRT.md),
  [`logLik()`](https://rdrr.io/r/stats/logLik.html),
  [`sigma()`](https://rdrr.io/r/stats/sigma.html),
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html),
  [`fixef()`](https://daijiang.github.io/phyr/reference/fixef.md),
  [`VarCorr()`](https://daijiang.github.io/phyr/reference/VarCorr.md),
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
  [`predict()`](https://rdrr.io/r/stats/predict.html) and
  [`simulate()`](https://rdrr.io/r/stats/simulate.html) describe all the
  families (e.g. the means `(1 - zi) * mu` of the zero-inflated
  families, the prior weights that
  [`simulate()`](https://rdrr.io/r/stats/simulate.html) ignores) and the
  results with `bayes = TRUE`; the data sets `phylotree` and `oldfield`
  are described as they are.
- The example of
  [`?pglmm`](https://daijiang.github.io/phyr/reference/pglmm.md) that
  tests a random term of the bipartite model fits both models from the
  default starting values, and tests the term with
  [`anova()`](https://rdrr.io/r/stats/anova.html) and
  [`pglmm_profile_LRT()`](https://daijiang.github.io/phyr/reference/pglmm-profile-LRT.md)
  (which halves the p-value for the boundary). It started the full model
  from the estimates of the reduced one, given as `s2.init` divided by
  the residual variance a second time (the elements of `ss` of gaussian
  models are already relative to the residual standard deviation); even
  with the right values (`ss^2`), the full model could stay at the
  optimum of the reduced one (the same log-likelihood, a p-value of 1),
  as the reduced fit had a residual variance near 0. It shows `s2.init`
  with the estimates by REML as starting values of the fit by maximum
  likelihood. `prior = "pc.prior.auto"` documents that it shrinks large
  variances on the scale of the link function of the families other than
  gaussian (in simulations of binary data, a phylogenetic variance of 3
  came out as 2.4 on average, and 3.2 by maximum likelihood).
  [`?predict.communityPGLMM`](https://daijiang.github.io/phyr/reference/predict.communityPGLMM.md)
  says how the predictions of `newdata` on the scale of the response of
  `bayes = TRUE` fits differ from the fitted values, and
  `?"pglmm-terms"` and the README that
  [`performance::r2()`](https://easystats.github.io/performance/reference/r2.html)
  and
  [`performance::icc()`](https://easystats.github.io/performance/reference/icc.html)
  give wrong values or `NULL`
  ([`rr2::R2()`](https://rdrr.io/pkg/rr2/man/R2.html) gives R2 of these
  models).

## phyr 1.9.7

phyr 1.9.7 is the first release on CRAN since phyr 1.1.3; it includes
the changes of phyr 1.5.0 to 1.9.3 below (which were released on GitHub
only). This section lists the changes since 1.9.3. Some results change:
see “Changes in results” first.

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
  and ggeffects through emmeans (see `?pglmm-terms`).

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
