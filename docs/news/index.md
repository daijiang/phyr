# Changelog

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
  `multcomp::glht()`,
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

- `communityPGLMM.profile.LRT()`, `communityPGLMM.matrix.structure()`
  and `communityPGLMM.predicted.values()`, deprecated since phyr 1.0.3,
  were removed: use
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
  ([`DHARMa::simulateResiduals()`](https://rdrr.io/pkg/DHARMa/man/simulateResiduals.html))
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

- pglmm_profile_LRT() now works with guassian models.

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
