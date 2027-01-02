# Settings of the optimizer and of INLA for pglmm()

The technical arguments of
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) and
[`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md),
which most models do not need: the optimizer, its tolerances and
starting values, and what INLA computes. They are given as
`control = pglmm_control(...)`, as `lmerControl()` of lme4 and
`glmmTMBControl()` of glmmTMB. They can also be given directly to
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md), as in
earlier versions of phyr: `pglmm(..., s2.init = 0.1)` is the same as
`pglmm(..., control = pglmm_control(s2.init = 0.1))`.

## Usage

``` r
pglmm_control(
  optimizer = NULL,
  reltol = NULL,
  maxit = 500,
  cpp = TRUE,
  tol.pql = 10^-6,
  maxit.pql = 200,
  s2.init = NULL,
  B.init = NULL,
  sparse = NULL,
  ML.init = NULL,
  marginal.summ = "mean",
  calc.DIC = TRUE,
  calc.WAIC = TRUE,
  bayes_options = NULL,
  posterior.sample = TRUE,
  return.fitted.marginals = TRUE,
  sparse_method = c("precision", "flow"),
  bayes_nested_matrix_as_list = FALSE
)
```

## Arguments

- optimizer:

  Optimizer to use. Options: `"lbfgs"` (L-BFGS with analytic gradient;
  default for Gaussian, also available for binomial/Poisson),
  `"nelder-mead-nlopt"` (default for binomial/Poisson), `"bobyqa"`,
  `"Nelder-Mead"`, `"subplex"`, or `"nlminb"` (the same as `"lbfgs"`).
  `"Nelder-Mead"` is from the stats package; all others are from the
  nloptr package. With `sparse = TRUE`, the default (and `"lbfgs"`) is
  [`nlminb()`](https://rdrr.io/r/stats/nlminb.html) with the analytic
  gradient of the likelihood (see `sparse`); `"subplex"`,
  `"nelder-mead-nlopt"`, `"Nelder-Mead"` (both the Nelder-Mead algorithm
  of nloptr) and `"bobyqa"` are derivative-free, and the optimizer is
  restarted from its solution until the likelihood does not improve (for
  gaussian models; for binomial and poisson models, each PQL iteration
  already starts the optimizer from the previous solution). Ignored if
  `bayes = TRUE` or `method = "Laplace"`.

- reltol:

  The relative tolerance for convergence of the optimizer. The default,
  `NULL`, is `1e-10` (`1e-8` with the derivative-free optimizers of
  `sparse = TRUE`), for each run of the optimizer, including each PQL
  iteration of binomial and poisson models. With `bayes = TRUE`, it is
  only used by the maximum likelihood fit of `ML.init` with
  `sparse = FALSE`.

- maxit:

  The maximum number of iterations of the optimizer (with
  `method = "Laplace"`, of iterations and of evaluations of
  [`nlminb()`](https://rdrr.io/r/stats/nlminb.html)).

- cpp:

  Whether to use C++ function for optim. Default is TRUE. Only used by
  the dense code (`sparse = FALSE`, which is the default only for models
  that the sparse code does not support, see `sparse`); ignored if
  `bayes = TRUE`, `sparse = TRUE` or `method = "Laplace"` (and thus for
  the families other than gaussian, binomial and poisson): these models
  are fitted with R code, with the sparse Cholesky factorizations of the
  Matrix package (CHOLMOD).

- tol.pql:

  A control parameter dictating the tolerance for convergence in the PQL
  estimates of the mean components of the GLMM. Ignored if
  `family = "gaussian"`, `bayes = TRUE`, or `method = "Laplace"`.

- maxit.pql:

  A control parameter dictating the maximum number of iterations in the
  PQL estimates of the mean components of the GLMM. Ignored if
  `family = "gaussian"`, `bayes = TRUE`, or `method = "Laplace"`.

- s2.init:

  An array of initial estimates of s2 for each random effect that scales
  the variance. If `s2.init` is not provided, with `bayes = FALSE`, the
  variances multiplied by their `scale_factors` start at 0.25
  (`method = "Laplace"` and PQL with the sparse code) and, for gaussian
  models with the sparse code, the ratios of the variances (multiplied
  by their `scale_factors`) to the residual variance at 1 (with
  `sparse = FALSE`, at `1 / q` for `q` random terms). Several values are
  in the order of `ss` of the fitted model: the nested terms after the
  others. With `bayes = TRUE`, they are the variance of the residuals of
  [`lm`](https://rdrr.io/r/stats/lm.html) (gaussian) or
  [`glm`](https://rdrr.io/r/stats/glm.html) (the other families) without
  random terms, divided by the number of random terms (see also
  `ML.init`). A better approach might be to run
  [`lmer`](https://rdrr.io/pkg/lme4/man/lmer.html) and use the output
  random effects for `s2.init`. For `family = "gaussian"` and
  `bayes = FALSE`, the model is parameterized with the variances of
  random terms relative to the residual variance (see `ss` in the Value
  section of
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md)), and
  `s2.init` gives the starting values of these ratios, one value or one
  per random term; it can also have a last value, which is not used, so
  that `ss^2` of a fit (the ratios, then the residual variance) can be
  given. The values must be finite and non-negative; values below `1e-4`
  (e.g. 0) are raised to `1e-4`, since the optimizers cannot move a
  variance away from 0. With `bayes = TRUE`, `s2.init` has one value
  (used for all terms) or one per random term, in the order of the
  formula (including `1|obs` when it is added), and for gaussian models
  a last one for the residual variance.

- B.init:

  Initial estimates of \\B\\, a matrix containing regression
  coefficients in the model for the fixed effects. This matrix must have
  `dim(B.init) = c(p + 1, 1)`, where `p` is the number of predictor
  (independent) variables (an error is given otherwise); the first
  element of `B` corresponds to the intercept, and the remaining
  elements correspond in order to the predictor (independent) variables
  in the formula. If `B.init` is not provided, these are estimated using
  [`lm`](https://rdrr.io/r/stats/lm.html) or
  [`glm`](https://rdrr.io/r/stats/glm.html) assuming no phylogenetic
  signal. A better approach might be to run
  [`lmer`](https://rdrr.io/pkg/lme4/man/lmer.html) and use the output
  fixed effects for `B.init`. It is not used with `bayes = TRUE` (a
  warning is given): INLA starts the fixed effects from its own initial
  values (`s2.init` and `ML.init` give the initial values of the
  variances), except that with `ML.init = TRUE`, it starts the fit by
  maximum likelihood of binomial, gaussian and poisson models.

- sparse:

  Whether to fit the model with the sparse precision matrices of the
  phylogenies (`TRUE`) or with the dense covariance matrices (`FALSE`).
  The default, `NULL`, is `TRUE` for all models with random terms (in
  the formula or in `random.effects`), except when a covariance matrix
  of the observations in `random.effects` is singular (see
  `random.effects`). Both give the same model; the time and memory of
  the sparse code grow about linearly with the number of species, so
  that models with thousands of species can be fitted. `sparse = FALSE`
  is kept as a reference. See
  [pglmm-engines](https://daijiang.github.io/phyr/reference/pglmm-engines.md)
  for how the models are fitted.

- ML.init:

  Only relevant if `bayes = TRUE`. Should maximum likelihood estimates
  be calculated and used as initial values for the Bayesian model fit?
  Sometimes this can be helpful, but it may not help (INLA can then find
  another mode of the posterior); thus, the default, `NULL`, is `FALSE`,
  except for zero-inflated models with `repulsion` and ordered beta
  models (see
  [pglmm-bayes](https://daijiang.github.io/phyr/reference/pglmm-bayes.md)).
  The estimates are those of the fit with `bayes = FALSE` and the sparse
  code (with the Laplace approximation for the families other than
  gaussian), for all families; with `sparse = FALSE`, of the dense code
  for gaussian models, of PQL for binomial and poisson models, and of
  the sparse code for the other families (only with random terms in the
  formula). The fit uses the `REML` of the model.

- marginal.summ:

  Summary statistic to use for the estimate of coefficients when doing a
  Bayesian PGLMM (when `bayes = TRUE`). Options are: "mean", "median",
  or "mode", referring to different characterizations of the central
  tendency of the Bayesian posterior marginal distributions. Ignored if
  `bayes = FALSE`. With "median" or "mode",
  [`predict()`](https://rdrr.io/r/stats/predict.html) of the data used
  for the fit (the summary of the linear predictor of each observation)
  differs from `predict(newdata = )` of the same data (the sum of the
  summaries of its parts: fixed and random effects), as the median and
  mode of a sum are not the sums of the medians and modes. With
  `sparse_method = "flow"`, the medians and modes of the random effects
  ([`ranef()`](https://daijiang.github.io/phyr/reference/ranef.md), and
  [`predict()`](https://rdrr.io/r/stats/predict.html) with `newdata`)
  are those of samples of the posterior: use
  [`set.seed()`](https://rdrr.io/r/base/Random.html) to reproduce them.

- calc.DIC:

  Should the Deviance Information Criterion be calculated and returned
  when doing a Bayesian PGLMM? Ignored if `bayes = FALSE`.

- calc.WAIC:

  Should the WAIC be calculated and returned when doing a Bayesian
  PGLMM? Ignored if `bayes = FALSE`.

- bayes_options:

  Additional options to pass to INLA when `bayes = TRUE`. A named list
  where the names correspond to parameters in the `inla` function. One
  special option is `diagonal`: if an element in the list is named
  `diagonal`, INLA adds its value to the diagonal of every
  random-effects precision matrix, which can help with numerical
  stability when the model is ill-conditioned (try
  `list(diagonal = 1e-4)` if you see many warnings; it is not used for
  the terms with a phylogeny of `sparse_method = "flow"`). To use
  multiple CPU cores, pass `list(num.threads = 4)` (or however many
  cores are available); this is often the single most effective way to
  speed up INLA. Any `control.compute` entries supplied here override
  the defaults set by `posterior.sample` and `return.fitted.marginals`.
  The priors of the fixed effects (`control.fixed`) are normal: flat for
  the intercept, and for each other column \\x_j\\ of the model matrix
  with a standard deviation of \\100 s / sd(x_j)\\, where \\x_j\\ is the
  part of the column that the columns before it do not explain (for the
  columns of a factor and its interactions, the main effects they
  contain), so that the priors do not depend on the zero or the units of
  the covariates, also with interactions (e.g. `year * treatment`) and
  polynomials, and with \\s\\ the standard deviation of the response for
  gaussian models (its root mean square without an intercept) and 1 (the
  scale of the link function) for the other families; this is flat
  compared with any plausible effect, whatever the units of the
  covariates, but proper, so that marginal likelihoods of models with
  different fixed effects can be compared (with the same priors of the
  random terms, see the value `logLik` of
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md)). INLA
  gets the covariates centred, scaled and orthogonal and the response of
  gaussian models centred, and the results are converted back: INLA is
  not accurate for variables far from zero. They are not centred with a
  prior of the intercept (`prec.intercept`), which is for all the
  covariates at zero, and given as they are with `lincomb`,
  `control.lincomb`, `control.mode` or `selection`, with a warning if a
  variable is far from zero.
  `control.fixed = list(prec = , prec.intercept = )` sets other
  precisions, those of the coefficients themselves: with an interaction,
  those of the main effects are for the other covariate at zero, so that
  covariates far from zero (e.g. years) should be centred before,
  `year - mean(year)` (as in INLA: `prec` for all the fixed effects but
  the intercept, or a list with their names, e.g.
  `prec = list(x = 1, default = 0.01)`; `mean` and `mean.intercept` are
  their means). For zero-inflated models with `repulsion`,
  `control.inla = list(cmin = 0)` is set unless `control.inla$cmin` is
  given (see `ML.init`).

- posterior.sample:

  Logical (default `TRUE`). Only used when `bayes = TRUE`. When `TRUE`,
  INLA stores the full joint posterior configuration
  (`control.compute = list(config = TRUE)`), which
  [`simulate`](https://rdrr.io/r/stats/simulate.html) needs with
  `full = TRUE` (or without `return.fitted.marginals`), and
  [`ranef()`](https://daijiang.github.io/phyr/reference/ranef.md) with
  `sparse_method = "flow"` for the summaries other than the posterior
  mean. Set to `FALSE` to skip this storage and speed up fitting when
  posterior simulation is not needed.

- return.fitted.marginals:

  Logical (default `TRUE`). Only used when `bayes = TRUE`. When `TRUE`,
  INLA computes and returns the marginal posterior distributions of all
  fitted values
  (`control.compute = list(return.marginals.predictor = TRUE)`), which
  [`simulate`](https://rdrr.io/r/stats/simulate.html) with
  `full = FALSE` draws from (without them, it draws from the joint
  posterior, as with `full = TRUE`). Set to `FALSE` to skip this
  computation and speed up fitting when simulation is not needed. If
  both `posterior.sample` and `return.fitted.marginals` are `FALSE`,
  INLA runs at maximum speed but
  [`simulate()`](https://rdrr.io/r/stats/simulate.html) will not work on
  the fitted model.

- sparse_method:

  With `sparse = TRUE` and `bayes = TRUE`, how the phylogenetic terms
  are given to INLA: `"precision"` (default), as a latent field over all
  the nodes of the phylogeny, or `"flow"`, as independent rates of
  evolution on the branches (the same model, with the posterior of the
  rates). See
  [pglmm-bayes](https://daijiang.github.io/phyr/reference/pglmm-bayes.md).

- bayes_nested_matrix_as_list:

  For `bayes = TRUE` and `sparse = FALSE`, prepare the nested terms as a
  list of length 4 as the old way? Ignored with the sparse code (the
  default); only used to reproduce results of the earlier dense code.

## Value

A list of the settings, of class `pglmm_control`.

## Details

For
[`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md),
`s2.init` is 1 by default (unless `samp_var` is given; `s2.init = NULL`
uses the defaults of
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md)), and
`sparse_method` and `bayes_nested_matrix_as_list` are not available.

## Which settings are used by each fit

- **Maximum likelihood (`bayes = FALSE`)**: `optimizer`, `reltol`,
  `maxit`, `cpp`, `tol.pql` and `maxit.pql`.

- **Both**: `s2.init`, `B.init` and `sparse`.

- **INLA (`bayes = TRUE`)**: `ML.init`, `marginal.summ`, `calc.DIC`,
  `calc.WAIC`, `bayes_options`, `posterior.sample`,
  `return.fitted.marginals`, `sparse_method` and
  `bayes_nested_matrix_as_list`.

With `ML.init = TRUE`, INLA starts from a maximum likelihood fit, which
uses `B.init` and `maxit` (and the other settings of maximum likelihood
with `sparse = FALSE`).
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) shows a
message when a setting that is not the default has no effect because it
is for the other kind of fit.

## See also

[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md);
[pglmm-engines](https://daijiang.github.io/phyr/reference/pglmm-engines.md)
and
[pglmm-bayes](https://daijiang.github.io/phyr/reference/pglmm-bayes.md)
for how the models are fitted.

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
# another optimizer, and other starting values of the variances
fit2 <- update(fit, control = pglmm_control(optimizer = "bobyqa", s2.init = 0.1))
#> boundary (singular) fit: the variances of 1|sp__, 1|site are (close to) zero; see ?pglmm_is_singular
c(logLik(fit), logLik(fit2))
#> [1] -463.3201 -463.3201

# the same, with the arguments given directly
fit3 <- update(fit, optimizer = "bobyqa", s2.init = 0.1)
#> boundary (singular) fit: the variances of 1|sp__, 1|site are (close to) zero; see ?pglmm_is_singular
logLik(fit3)
#> 'log Lik.' -463.3201 (df=6)
```
