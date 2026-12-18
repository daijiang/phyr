# Phylogenetic Generalized Linear Mixed Model for Comparative Data

`pglmm_compare` fits regressions of phylogenetic comparative data (one
observation per species) for all the families of
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md)
(gaussian, binomial, poisson, negative binomial, Gamma, beta,
beta-binomial and zero-inflated), estimating regression coefficients
with approximate standard errors. It simultaneously estimates the
strength of phylogenetic signal in the residuals and gives an
approximate likelihood ratio test for the hypothesis that there is no
signal (returned as `LRT`, see Details). Therefore, when applied without
predictor (independent) variables, it gives a test for phylogenetic
signal. `pglmm_compare` is a wrapper for `pglmm` tailored for
comparative data in which each value of the response (dependent)
variable corresponds to a single tip on a phylogenetic tree. If there
are multiple measures for each species, `pglmm` will be helpful.

## Usage

``` r
pglmm_compare(
  formula,
  family = "gaussian",
  data = list(),
  phy,
  REML = TRUE,
  optimizer = NULL,
  add.obs.re = TRUE,
  verbose = FALSE,
  cpp = TRUE,
  bayes = FALSE,
  reltol = 10^-6,
  maxit = 500,
  tol.pql = 10^-6,
  maxit.pql = 200,
  marginal.summ = "mean",
  calc.DIC = TRUE,
  prior = "pc.prior.auto",
  prior_alpha = 0.1,
  prior_mu = 1,
  ML.init = FALSE,
  s2.init = 1,
  B.init = NULL,
  calc.WAIC = TRUE,
  bayes_options = NULL,
  posterior.sample = TRUE,
  return.fitted.marginals = TRUE,
  sparse = NULL,
  standardize_cov = c("diag", "det", "none"),
  method = c("Laplace", "PQL"),
  weights = NULL,
  na.action = NULL,
  subset = NULL,
  contrasts = NULL,
  samp_var = NULL,
  offset = NULL
)

# S3 method for class 'pglmm_compare'
predict(object, newdata = NULL, ...)

# S3 method for class 'pglmm_compare'
residuals(object, ...)

# S3 method for class 'pglmm_compare'
fitted(object, ...)

# S3 method for class 'pglmm_compare'
simulate(object, nsim = 1, seed = NULL, ...)

# S3 method for class 'pglmm_compare'
model.frame(formula, ...)
```

## Arguments

- formula:

  A two-sided linear formula object describing the fixed-effects of the
  model; for example, Y ~ X. Binomial data can be either
  presence/absence, or a two-column array of 'successes' and 'failures'.
  The phylogenetic random term is added automatically; the formula must
  not have random terms. Offsets (e.g. `+ offset(log(area))`) are
  supported for gaussian models, with `method = "Laplace"` and with
  `bayes = TRUE` (not with `method = "PQL"`).

- family:

  Either "gaussian" for a Linear Mixed Model, or "binomial", "poisson",
  "nbinomial" (negative binomial), "Gamma", "beta", "betabinomial",
  "zeroinflated.poisson", "zeroinflated.nbinomial" or
  "zeroinflated.binomial" for Generalized Linear Mixed Models, as a
  character string or a family object (e.g. `binomial(link = "probit")`,
  or
  [`glmmTMB::nbinom2()`](https://rdrr.io/pkg/glmmTMB/man/nbinom2.html)
  for "nbinomial", as for
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md)); all
  are available with `bayes = FALSE` and `bayes = TRUE`. See the
  argument `family` of
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) for
  the links and the parameters of each family. Binomial data can be
  either presence/absence, a two-column array of 'successes' and
  'failures', or proportions with the numbers of trials as `weights`.
  The zero-inflated families add a zero inflation parameter, the
  probability that the response is an extra zero; the rest of the
  parameters of the model then reflect the "non-zero" part of the model.

- data:

  A data frame containing the variables named in formula. It must has
  the tip labels of the phylogeny as row names; if they are not in the
  same order, the model is fitted with the rows in the order of the tip
  labels (the element `data` of the fit), but
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
  [`residuals()`](https://rdrr.io/r/stats/residuals.html),
  [`predict()`](https://rdrr.io/r/stats/predict.html) (without
  `newdata`), [`simulate()`](https://rdrr.io/r/stats/simulate.html) and
  [`model.frame()`](https://rdrr.io/r/stats/model.frame.html) give their
  values in the order of the rows of `data`, named by species. Rows with
  missing values in the response, the predictors or the weights are
  dropped, with their species from the phylogeny, and with a message.

- phy:

  A phylogenetic tree as an object of class "phylo".

- REML:

  Whether REML or ML is used for model fitting the random effects.
  Ignored if `bayes = TRUE`. For the families other than gaussian, with
  `method = "Laplace"` (the default), `REML = TRUE` integrates the fixed
  effects out of the likelihood with the Laplace approximation too (as
  `glmmTMB(REML = TRUE)`); use `REML = FALSE` for maximum likelihood
  estimates, comparable with
  [`lme4::glmer()`](https://rdrr.io/pkg/lme4/man/glmer.html) and
  `glmmTMB()`.

- optimizer:

  Optimizer to use. Options: `"lbfgs"` (L-BFGS with analytic gradient;
  default for Gaussian, also available for binomial/Poisson),
  `"nelder-mead-nlopt"` (default for binomial/Poisson), `"bobyqa"`,
  `"Nelder-Mead"`, or `"subplex"`. `"Nelder-Mead"` is from the stats
  package; all others are from the nloptr package. With `sparse = TRUE`,
  the default (and `"lbfgs"`) is
  [`nlminb()`](https://rdrr.io/r/stats/nlminb.html) with the analytic
  gradient of the likelihood (see `sparse`); `"subplex"`,
  `"nelder-mead-nlopt"`, `"Nelder-Mead"` (both the Nelder-Mead algorithm
  of nloptr) and `"bobyqa"` are derivative-free, and the optimizer is
  restarted from its solution until the likelihood does not improve (for
  gaussian models; for binomial and poisson models, each PQL iteration
  already starts the optimizer from the previous solution). Ignored if
  `bayes = TRUE` or `method = "Laplace"`.

- add.obs.re:

  Whether to add an observation-level random term `1|obs` for Poisson
  data and binomial data with more than one trial (a non-phylogenetic
  variance, which accounts for overdispersion). The default is `TRUE`,
  as in [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md):
  without it, overdispersion is absorbed by the phylogenetic variance,
  which inflates the phylogenetic signal and its test. It is not used
  for gaussian data (the residual variance plays this role) or binary
  data. Earlier versions ignored this argument, so set
  `add.obs.re = FALSE` to get their estimates.

- verbose:

  If `TRUE`, the model deviance and running estimates of `s2` and `B`
  are plotted each iteration during optimization.

- cpp:

  Whether to use C++ function for optim. Default is TRUE. Only used by
  the dense code (`sparse = FALSE`, which is the default only for models
  that the sparse code does not support, see `sparse`); ignored if
  `bayes = TRUE`, `sparse = TRUE` or `method = "Laplace"` (and thus for
  the families other than gaussian, binomial and poisson): these models
  are fitted with R code, with the sparse Cholesky factorizations of the
  Matrix package (CHOLMOD).

- bayes:

  Whether to fit a Bayesian version of the PGLMM using `r-inla` (see the
  argument `bayes` of
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) for
  when to use it).

- reltol:

  A control parameter dictating the relative tolerance for convergence
  in the optimization; see
  [`optim`](https://rdrr.io/r/stats/optim.html). By default `1e-10`
  (`1e-8` with the derivative-free optimizers of `sparse = TRUE`;
  `1e-6`, the value in the usage, with `sparse = FALSE`), for each run
  of the optimizer, including each PQL iteration of binomial and poisson
  models; with `bayes = TRUE`, the maximum likelihood fit of `ML.init`
  uses the default of `bayes = FALSE`. With `method = "Laplace"`, the
  relative tolerance of
  [`nlminb()`](https://rdrr.io/r/stats/nlminb.html) (default `1e-10`);
  `maxit` is then its maximum number of iterations and evaluations.

- maxit:

  A control parameter dictating the maximum number of iterations in the
  optimization; see [`optim`](https://rdrr.io/r/stats/optim.html).

- tol.pql:

  A control parameter dictating the tolerance for convergence in the PQL
  estimates of the mean components of the GLMM. Ignored if
  `family = "gaussian"`, `bayes = TRUE`, or `method = "Laplace"`.

- maxit.pql:

  A control parameter dictating the maximum number of iterations in the
  PQL estimates of the mean components of the GLMM. Ignored if
  `family = "gaussian"`, `bayes = TRUE`, or `method = "Laplace"`.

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

- prior:

  The prior of the variances of the random terms. Only used if
  `bayes = TRUE`. There are currently four options: "pc.prior.auto" (the
  default since the version after phyr 1.9.7), a penalized complexity
  prior ([Simpson et al. 2017](https://arxiv.org/abs/1403.4630v3)) on
  the standard deviation of each random term, with parameters chosen
  from the data: for gaussian models, \\P(sd \> 3 s) = 0.01\\, with
  \\s\\ the residual standard deviation of the linear model of the fixed
  effects ([`lm()`](https://rdrr.io/r/stats/lm.html)); for the other
  families, \\P(sd \> 1) = 0.1\\ on the scale of the link function. The
  standard deviation is the square root of the variance of the term
  (`s2r` or `s2n`): with `standardize_cov = "diag"` (the default), that
  of a level of a term with a covariance matrix (whose mean diagonal is
  one); with `"det"` or `"none"`, that of a level is
  `sqrt(scale_factors)` times larger. For random slopes (e.g. `x|sp__`),
  whose standard deviation is per unit of the covariate, the bound (\\3
  s\\ or 1) is divided by the root mean square of the covariate, so that
  the prior does not depend on its units (as for intercepts, on the
  scale of the response). It is weakly informative: it shrinks the
  variances that the data do not support towards zero, but not onto it.
  It also shrinks large variances on the scale of the link function of
  the other families when the data say little about them: in simulations
  of binary data of 40 species at 10 sites with a phylogenetic variance
  of 3 (on the logit scale), its posterior means averaged 2.4, while the
  maximum likelihood estimates averaged 3.2; when such variances are
  expected, set the bound with `prior = "pc.prior"` and `prior_mu` (e.g.
  `prior_mu = 5` gave 3.7). "inla.default" uses the default priors of
  `INLA` (the default of
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md)
  before), log-gamma(1, 5e-5) on the precisions, which puts most of its
  weight on variances near 1e-4: when the data do not tell a variance
  from zero (e.g. `1|sp` and `1|sp__` with few species, or nested terms
  with binary data), its posterior collapses onto it, and a warning says
  so. In simulations of `y ~ x + (1|sp__) + (1|site) + (1|sp__@site)`,
  "pc.prior.auto" avoided these collapses, and its 95\\ 90-97\\
  "inla.default", 30-90\\ and `prior_alpha`, \\P(sd \> mu) = alpha\\
  (see `INLA::inla.doc("pc.prec")`), the same for all terms (for random
  slopes, the sd per unit of the covariate); "uninformative" sets a very
  flat one, \\P(sd \> 100) = 0.99\\ (generally not recommended, but it
  may give estimates closer to the maximum likelihood estimates). The
  residual variance of gaussian models keeps the default prior of INLA
  with all options.

- prior_alpha:

  Only used if `bayes = TRUE` and `prior = "pc.prior"`, in which case it
  sets the alpha parameter of `INLA`'s complexity penalizing prior for
  the random effects. The prior is an exponential distribution where
  prob(sd \> mu) = alpha, where sd is the standard deviation of the
  random effect.

- prior_mu:

  Only used if `bayes = TRUE` and `prior = "pc.prior"`, in which case it
  sets the mu parameter of `INLA`'s complexity penalizing prior for the
  random effects. The prior is an exponential distribution where prob(sd
  \> mu) = alpha, where sd is the standard deviation of the random
  effect.

- ML.init:

  Only relevant if `bayes = TRUE`. Should maximum likelihood estimates
  be calculated and used as initial values for the Bayesian model fit?
  Sometimes this can be helpful, but it may not help (INLA can then find
  another mode of the posterior); thus, we set the default to `FALSE`.
  The estimates are those of the fit with `bayes = FALSE` and the sparse
  code (with the Laplace approximation for the families other than
  gaussian), for all families; with `sparse = FALSE`, of the dense code
  for gaussian models, of PQL for binomial and poisson models, and of
  the sparse code for the other families (only with random terms in the
  formula). Zero-inflated models with `repulsion` use it unless
  `ML.init` is given, and INLA then uses a negative Hessian of the
  likelihood of at least zero (`control.inla = list(cmin = 0)`, unless
  given in `bayes_options`): from the default starting values, INLA
  could take minutes and end in a mode far from that of the posterior
  (e.g. a nested variance of 20 instead of 0.2), and its posterior means
  varied, because the log density of a zero of these families is not
  concave and the contrasts of sister species have large variances under
  repulsion.

- s2.init:

  Initial estimate of s2 (default 1; `NULL` uses the defaults of
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md)).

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
  `list(diagonal = 1e-4)` if you see many warnings). To use multiple CPU
  cores, pass `list(num.threads = 4)` (or however many cores are
  available); this is often the single most effective way to speed up
  INLA. Any `control.compute` entries supplied here override the
  defaults set by `posterior.sample` and `return.fitted.marginals`. The
  priors of the fixed effects (`control.fixed`) are normal: flat for the
  intercept, and for each other column \\x_j\\ of the model matrix with
  a standard deviation of \\100 s / sd(x_j)\\, with \\s\\ the root mean
  square of the response for gaussian models and 1 (the scale of the
  link function) for the other families; this is flat compared with any
  plausible effect, whatever the units of the covariates, but proper, so
  that marginal likelihoods of models with different fixed effects can
  be compared. `control.fixed = list(prec = , prec.intercept = )` sets
  other precisions. For zero-inflated models with `repulsion`,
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

- sparse:

  Whether to fit the model with the sparse precision matrix of the
  phylogeny, which is much faster for large phylogenies (see Details and
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md)). The
  default, `NULL`, is `TRUE` (it was `FALSE` before phyr 1.5.0);
  `sparse = FALSE` uses the dense covariance matrix, returned in
  `vcv.phy`, for gaussian models, `method = "PQL"` and `bayes = TRUE`
  (`method = "Laplace"` always uses the sparse precision matrix).

- standardize_cov:

  How the covariance matrices of `cov_ranef` (and those of phylogenies,
  `ape::vcv(tree)`) are standardized before fitting (see
  "Standardization of the covariance matrices" in the Details of
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md)):
  `"diag"` (the default) to a mean diagonal of one (for an ultrametric
  tree, its correlation matrix), so that the variances of the random
  terms are the variances of an average level, on the same scale as
  those of terms without covariance matrix (such as `1|sp`) and as those
  of other software; `"det"`, divided by the largest element and then to
  a determinant of one (the default before phyr 1.9.7, which reproduces
  earlier results, Ives and Helmus 2011 and `pez`); `"none"`, as given
  (a phylogeny on the scale of its branch lengths). `TRUE` and `FALSE`,
  the values of earlier versions, are `"det"` and `"none"`. The
  likelihood, the fixed effects, the random effects of
  [`ranef()`](https://daijiang.github.io/phyr/reference/ranef.md) and
  the predictions do not depend on this choice; only the scale of the
  variances of the terms with covariance matrices (and of their
  `s2.init` with `sparse = FALSE`) does. Not used when `random.effects`
  is given.

- method:

  For binomial and poisson data, `"Laplace"` (default since phyr 1.5.0)
  or `"PQL"` (the default of earlier versions): see Details and
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md). The
  other families (negative binomial, Gamma, beta, beta-binomial and the
  zero-inflated ones) are always fitted with `"Laplace"`.

- weights:

  Optional prior weights, as in
  [`lm()`](https://rdrr.io/r/stats/lm.html) and
  [`glm()`](https://rdrr.io/r/stats/glm.html): a column of `data` (e.g.
  `weights = w`, or `"w"`) or a vector with one value per row of `data`,
  zero or positive. The rows with weights of 0 are not used in the fit
  (as [`glm()`](https://rdrr.io/r/stats/glm.html); they are left out as
  rows with missing values, see `na.action`, but are not an error with
  `na.fail`). For gaussian models, the residual variance of an
  observation is the residual variance divided by its weight (as
  [`lme4::lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html)); for
  binomial models, the response is a proportion and the weights are the
  numbers of trials (as [`glm()`](https://rdrr.io/r/stats/glm.html));
  for the other families, the weights multiply the log-likelihood of
  each observation (as [`glm()`](https://rdrr.io/r/stats/glm.html) and
  `glmmTMB()`). Available with `bayes = FALSE`, for gaussian models
  fitted with the sparse code (the default) and for the other families
  with `method = "Laplace"` (the default), and with `bayes = TRUE`,
  where INLA scales the precision of gaussian observations by the
  weights (its `scale`), uses them as the numbers of trials of binomial,
  beta-binomial and zero-inflated binomial observations (`Ntrials`), and
  multiplies the log-likelihood of the observations of the other
  families by them (its `weights`, which INLA describes as
  experimental).

- na.action:

  What to do with the rows of `data` with missing values (in the
  response, the fixed effects, the variables of the random terms or the
  weights), as in [`lm()`](https://rdrr.io/r/stats/lm.html) and `lme4`:
  [na.omit](https://rdrr.io/r/stats/na.fail.html) (or `NULL`, the
  default, which does not depend on `options("na.action")`) drops them,
  with a message giving their number;
  [na.exclude](https://rdrr.io/r/stats/na.fail.html) drops them too, and
  [`residuals()`](https://rdrr.io/r/stats/residuals.html),
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
  [`predict()`](https://rdrr.io/r/stats/predict.html) and
  [`simulate()`](https://rdrr.io/r/stats/simulate.html) of the data
  (without `newdata`) give `NA` for them, so that their values have one
  row per row of `data` (as with
  [`naresid()`](https://rdrr.io/r/stats/nafns.html));
  [na.fail](https://rdrr.io/r/stats/na.fail.html) gives an error if a
  row has missing values. The function or its name (`"na.exclude"`). The
  rows not used are in the element `na.action` of the fitted model
  (their indices in `data`, named by its row names, with class `"omit"`
  or `"exclude"`), as for [`lm()`](https://rdrr.io/r/stats/lm.html). The
  estimates are the same with `na.omit` and `na.exclude`. For
  `pglmm_compare()`, the rows are species, in the order of the rows of
  `data`.

- subset:

  An optional vector giving the rows of `data` to use, as in
  [`lm()`](https://rdrr.io/r/stats/lm.html): an expression evaluated in
  `data` (e.g. `subset = site != "s1"`), a logical vector with one value
  per row of `data` (`NA` is `FALSE`), or the indices or row names of
  the rows. It is applied before everything else (after `weights` are
  evaluated for all the rows), so that the fit is that of
  `data[subset, ]`: the levels of the grouping variables and the
  covariance matrices are those of the rows used. With
  `pglmm_compare()`, the species left out are dropped from the
  phylogeny.

- contrasts:

  An optional named list of the contrasts of the factors of the fixed
  effects (also those of `ziformula`, as in `glmmTMB()`), as in
  [`lm()`](https://rdrr.io/r/stats/lm.html) and `lme4` (`contrasts.arg`
  of [`model.matrix()`](https://rdrr.io/r/stats/model.matrix.html)): for
  each factor, a contrast function (e.g. `contr.sum`), its name
  (`"contr.sum"`) or a matrix, e.g. `contrasts = list(f = "contr.sum")`.
  They are set on the factors of the data used for the fit (character
  and logical variables are made factors; after the unused levels are
  dropped), as with `contrasts(f) <- contr.sum(3)`, so that
  `predict(newdata = )`,
  [`model.matrix()`](https://rdrr.io/r/stats/model.matrix.html), emmeans
  and the other methods use them too. Without them, the contrasts set on
  the factors, or else those of `options("contrasts")`, are used.

- samp_var:

  Optional known sampling variances of gaussian observations (e.g. of
  effect sizes in a phylogenetic meta-analysis, or the squared standard
  errors of species means): a column of `data` (e.g. `samp_var = vi`, or
  `"vi"`) or a vector with one positive value per row of `data`. The
  model is \\y = X\beta + Zu + e + m\\, with \\m \sim N(0, diag(v))\\
  for the known variances \\v\\ and the residual \\e \sim N(0,
  \sigma^2_e I)\\, whose variance is estimated (it can be zero), as
  `metafor::rma.mv(yi, vi, random = list(..., ~ 1 | obs))`. With
  `add.obs.re = FALSE`, the model has no residual variance, as
  `rma.mv()` without `~ 1 | obs` (an observation-level term such as
  `(1 | obs)` in the formula is then kept, as the residual). The
  variances of the random terms are then absolute ones (and `s2.init`
  gives the starting values of the variances of the terms, then of the
  residual). Available for gaussian models fitted with the sparse code
  and `bayes = FALSE`, not with `weights`. For standard errors (e.g. of
  species means), give their squares (`samp_var = se^2`). The sampling
  errors of the rows are assumed independent; for correlated ones (a
  full sampling variance-covariance matrix `V`, e.g. effect sizes
  sharing a control group), use
  [`metafor::rma.mv()`](https://wviechtb.github.io/metafor/reference/rma.mv.html).
  [`summary()`](https://rdrr.io/r/base/summary.html) of these models
  shows the heterogeneity statistics of
  [`pglmm_heterogeneity()`](https://daijiang.github.io/phyr/reference/pglmm_heterogeneity.md)
  (I2 of each term and the test of residual heterogeneity).

- offset:

  Optional offset of the linear predictor, as in
  [`glm()`](https://rdrr.io/r/stats/glm.html) and
  [`lme4::glmer()`](https://rdrr.io/pkg/lme4/man/glmer.html): an
  expression of columns of `data` (e.g. `offset = log(area)`), the name
  of a column, or a vector with one value per row of `data`. It is the
  same as an [`offset()`](https://rdrr.io/r/stats/offset.html) term of
  the formula, to which it is added (`y ~ x + offset(log(area))`, as
  [`formula()`](https://rdrr.io/r/stats/formula.html) of the fit shows
  it), so that `predict(newdata = )` uses the offset of the rows of
  `newdata` (a vector of values is not known for `newdata`: an error).
  It is the offset of the conditional model; the `ziformula` can have
  its own [`offset()`](https://rdrr.io/r/stats/offset.html) terms.

- object:

  A fitted model with class pglmm_compare.

- newdata:

  An optional data frame of species to predict for, as for
  [`predict.communityPGLMM()`](https://daijiang.github.io/phyr/reference/predict.communityPGLMM.md).
  The species are the row names of `newdata` (or its column `sp`), which
  must be tip labels of `phy`; with `re.form = NA`, they are not needed.

- ...:

  Additional arguments passed to
  [`predict.communityPGLMM()`](https://daijiang.github.io/phyr/reference/predict.communityPGLMM.md).

- nsim, seed:

  As for
  [`simulate.communityPGLMM()`](https://daijiang.github.io/phyr/reference/simulate.communityPGLMM.md).

## Value

An object of class `c("pglmm_compare", "communityPGLMM")`: all the
elements returned by
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) (see its
Value section), and:

- formula:

  the formula for fixed effects, as given

- phy:

  the phylogeny, with the tips not in the data dropped

- vcv.phy:

  a list with the (standardized) covariance matrix of the species in the
  order of the rows of the data, `covar`; `NULL` with `sparse = TRUE`

- LRT:

  for `bayes = FALSE`, the test of phylogenetic signal: a list with the
  likelihood ratio statistic `LR` (twice the difference of the
  log-likelihoods), `df`, the p-value `Pr` and `method` (see Details)

- sp_var:

  the name of the column of species added to the data

The elements most often used are:

- B, B.se, B.cov, B.zscore, B.pvalue:

  estimates of the regression coefficients, their approximate standard
  errors, covariance matrix, Z scores and p-values (if `bayes = TRUE`,
  `B.se` and `B.cov` are the posterior standard deviations and
  covariance matrix, and `B.zscore` and `B.pvalue` are `NULL`)

- B.ci:

  credible intervals of the regression coefficients if `bayes = TRUE`

- s2n:

  the phylogenetic variance `s2` (and the variance of `1|obs` if
  `add.obs.re = TRUE`)

- s2resid:

  for gaussian data, the residual variance

- s2n.ci, s2resid.ci:

  credible intervals of the variances if `bayes = TRUE`

- logLik, AIC, BIC:

  the (restricted, if `REML = TRUE`) log-likelihood and the information
  criteria; with `bayes = TRUE`, `logLik` is the marginal
  log-likelihood, and `DIC` and `WAIC` are returned

- H, mu, Y, X:

  residuals, predicted mean values (binomial and poisson data), response
  and design matrix, as in
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md)

- convcode, niter:

  convergence code and number of iterations of the optimizer

- inla.model:

  the model fitted by `inla`, if `bayes = TRUE`

## Details

`pglmm_compare` in the package `phyr` is similar to `binaryPGLMM` in the
package `ape`, although it has much broader functionality, including
accepting more than just binary data, implementing Bayesian analyses,
etc.

For non-Gaussian data, the function estimates parameters for the model

\$\$Pr(Y = 1) = \theta \$\$ \$\$\theta = inverse.link(b0 + b1 \* x1 + b2
\* x2 + \dots + \epsilon)\$\$ \$\$\epsilon ~ Gaussian(0, s2 \* V) \$\$

where \\V\\ is a covariance matrix derived from a phylogeny (typically
under the assumption of Brownian motion evolution). Although
mathematically there is no requirement for \\V\\ to be ultrametric,
forcing \\V\\ into ultrametric form can aide in the interpretation of
the model. This is especially true for binary data, because in
regression for binary dependent variables, only the off-diagonal
elements (i.e., covariances) of matrix \\V\\ are biologically meaningful
(see Ives & Garland 2014). The function converts a phylo tree object
into a covariance matrix, and standardizes it as set by
`standardize_cov` (see
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md)): by
default (`"diag"`), to a mean diagonal of one (for an ultrametric tree,
its correlation matrix), so that `s2` is the phylogenetic variance of an
average species, on the same scale as `s2resid`; `"det"` (the default
before phyr 1.9.7) gives a determinant of one, as in
[`ape::binaryPGLMM()`](https://rdrr.io/pkg/ape/man/binaryPGLMM.html).
Although mathematically not required, it is a very good idea to
standardize the predictor (independent) variables to have mean 0 and
variance 1. This will make the function more robust and improve the
interpretation of the regression coefficients.

For Gaussian data, the function estimates parameters for the model

\$\$Y = b0 + b1 \* x1 + b2 \* x2 + \dots + \epsilon)\$\$ \$\$\epsilon ~
Gaussian(0, s2 \* V + s2resid \* I) \$\$

where \\s2resid \* I\\ gives the non-phylogenetic residual variance.
Note that this is equivalent to a model with Pagel's lambda
transformation.

`pglmm_compare(Y ~ X, data = data, phy = phy)` fits the same model as
`pglmm(Y ~ X + (1 | sp__), data = data, cov_ranef = list(sp = phy))`
with a column `sp` of species (the row names of `data`), but without the
non-phylogenetic random term `(1 | sp)` that
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) adds
with `(1 | sp__)`: with one row per species, that term would be
confounded with the residual variance (gaussian data) or with the
observation-level random term (binomial and poisson data). The
phylogenetic random term is named `1|sp__` in the output of methods such
as [`VarCorr()`](https://daijiang.github.io/phyr/reference/VarCorr.md)
and [`ranef()`](https://daijiang.github.io/phyr/reference/ranef.md). (If
`data` already has a column `sp` that is not the species, the column
`species` or `.sp` is used instead; its name is in `sp_var`.)

The returned object has class `c("pglmm_compare", "communityPGLMM")`, so
the methods for models fitted by
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) can be
used: [`fixef()`](https://daijiang.github.io/phyr/reference/fixef.md),
[`ranef()`](https://daijiang.github.io/phyr/reference/ranef.md) (the
estimates of the phylogenetic random effect of each species, with
`condVar = TRUE` for their standard deviations),
[`VarCorr()`](https://daijiang.github.io/phyr/reference/VarCorr.md),
[`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
[`residuals()`](https://rdrr.io/r/stats/residuals.html),
[`predict()`](https://rdrr.io/r/stats/predict.html) (with `newdata`, the
species are the row names of `newdata`),
[`simulate()`](https://rdrr.io/r/stats/simulate.html),
[`logLik()`](https://rdrr.io/r/stats/logLik.html) and
[`AIC()`](https://rdrr.io/r/stats/AIC.html) (`bayes = FALSE`),
[`pglmm_profile_LRT()`](https://daijiang.github.io/phyr/reference/pglmm-profile-LRT.md)
and
[`pglmm_iV()`](https://daijiang.github.io/phyr/reference/pglmm_iV.md).

**Test of phylogenetic signal.** For models fitted with `bayes = FALSE`,
the element `LRT` is `pglmm_profile_LRT(fit, re.number = 1)`: a
likelihood ratio test of the hypothesis that the phylogenetic variance
`s2` is zero. `LR` is twice the difference between the log-likelihood of
the fit and that of the model with `s2 = 0`. For gaussian models fitted
with `sparse = TRUE` and the other families fitted with
`method = "Laplace"` (the defaults), the other parameters are estimated
again with `s2 = 0` (`method = "profile"`); for gaussian models with
`sparse = FALSE` and PQL fits, the test is conditional on their
estimates (`method = "conditional"`; the residual variance of gaussian
models is estimated again). As `s2 = 0` is on the boundary of the
parameter space, the p-value `Pr` is half of the p-value of a chi-square
distribution with one degree of freedom. For the families other than
gaussian, the log-likelihood is the Laplace approximation of the
log-likelihood (with `method = "Laplace"`, the default, and the only
method for the families other than binomial and poisson) or the
approximate log-likelihood of the penalized quasi-likelihood fit (with
`method = "PQL"`). It is printed by
[`summary()`](https://rdrr.io/r/base/summary.html).

**Binary and count data.** With `method = "Laplace"` (the default),
binomial and poisson models are fitted with the Laplace approximation of
the likelihood instead of penalized quasi-likelihood (PQL), which
underestimates the phylogenetic variance (and with it the phylogenetic
signal) for binary data; see the argument `method` of
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md). The
estimates are then the same as those of `glmmTMB()` with a phylogenetic
covariance matrix (`propto()`), with `REML = FALSE`.

**Large phylogenies.** With `sparse = TRUE`, the model is fitted with
the sparse precision matrix of the phylogeny (including its internal
nodes) instead of the dense covariance matrix of the species; the
likelihood is the same, but time and memory grow about linearly with the
number of species, so data with tens of thousands of species can be
fitted. See the argument `sparse` of
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) for
details. The covariance matrix `vcv.phy` is then not formed (it is
`NULL`); the same with `method = "Laplace"`.

## References

Ives, A. R. and Helmus, M. R. (2011) Generalized linear mixed models for
phylogenetic analyses of community structure. *Ecological Monographs*,
**81**, 511–525.

Ives, A. R. and Garland, T., Jr. (2014) Phylogenetic regression for
binary dependent variables. Pages 231–261 *in* L. Z. Garamszegi, editor.
*Modern Phylogenetic Comparative Methods and Their Application in
Evolutionary Biology*. Springer-Verlag, Berlin Heidelberg.

## See also

[`pglmm`](https://daijiang.github.io/phyr/reference/pglmm.md); package
ape and its function `binaryPGLMM`; package phylolm and its function
`phyloglm`; package MCMCglmm

## Author

Anthony R. Ives

## Examples

``` r

## Illustration of `pglmm_compare` with simulated data

# Generate random phylogeny

library(ape)

n <- 100
phy <- compute.brlen(rtree(n=n), method = "Grafen", power = 1)

# Generate random data and standardize to have mean 0 and variance 1
X1 <- rTraitCont(phy, model = "BM", sigma = 1)
X1 <- (X1 - mean(X1))/var(X1)

# Simulate binary Y
sim.dat <- data.frame(Y = array(0, dim = n), X1 = X1, row.names = phy$tip.label)
sim.dat$Y <- ape::binaryPGLMM.sim(Y ~ X1, phy = phy, data=sim.dat, s2 = 1,
                             B = matrix(c(0, .25), nrow = 2, ncol = 1), 
                             nrep = 1)$Y

# Fit model
fit <- pglmm_compare(Y ~ X1, family = "binomial", phy = phy, data = sim.dat)
fit
#> Generalized linear mixed model for binomial data fit by Laplace approximation (restricted maximum likelihood)
#> 
#> Formula: Y ~ X1
#> 
#> logLik    AIC    BIC 
#> -64.42 134.85 142.66 
#> 
#> Phylogenetic random effects variance (s2):
#>    Variance Std.Dev
#> s2    4.076   2.019
#> 
#> Number of species: 100
#> 
#> Test of phylogenetic signal (H0: s2 = 0, likelihood ratio test):
#>        LR        df        Pr 
#> 1.220e+01 1.000e+00 2.387e-04 
#> 
#> Fixed effects:
#>                Value Std.Error  Zscore Pvalue
#> (Intercept) -0.55658   1.09242 -0.5095 0.6104
#> X1           0.81631   0.52078  1.5675 0.1170
#> 

# test of phylogenetic signal (also printed above)
fit$LRT
#> $LR
#> [1] 12.2021
#> 
#> $df
#> [1] 1
#> 
#> $Pr
#> [1] 0.0002386783
#> 
#> $method
#> [1] "profile"
#> 
# methods of pglmm() models
fixef(fit)
#>                  Value Std.Error    Zscore    Pvalue
#> (Intercept) -0.5565818  1.092421 -0.509494 0.6104060
#> X1           0.8163082  0.520779  1.567475 0.1170036
VarCorr(fit)
#>        Variance  Std.Dev
#> 1|sp__ 4.076217 2.018964
head(ranef(fit, condVar = TRUE)[["1|sp__"]])
#>    sp   estimate        se
#> 1 t17 -1.0173818 0.7977098
#> 2 t27 -1.0174330 0.7977095
#> 3 t48 -0.4828661 0.7019497
#> 4 t50 -0.4426093 0.7020458
#> 5  t4 -0.4891126 0.7026035
#> 6 t35 -0.4485403 0.7026903
predict(fit, newdata = sim.dat[1:3, ], type = "response")
#>         Y_hat
#> t17 0.4951525
#> t27 0.4963952
#> t48 0.5675239

# the same model fitted by PQL with the dense covariance matrix (the defaults
# before phyr 1.5.0; PQL underestimates the phylogenetic variance of binary data)
fit_pql <- pglmm_compare(Y ~ X1, family = "binomial", phy = phy, data = sim.dat,
                         method = "PQL", sparse = FALSE)
cbind(Laplace = fit$B[, 1], PQL = fit_pql$B[, 1])
#>                Laplace        PQL
#> (Intercept) -0.5565818 -0.5221819
#> X1           0.8163082  0.7609501

# maximum likelihood estimates (REML = FALSE), as glmmTMB()
fit_ml <- pglmm_compare(Y ~ X1, family = "binomial", phy = phy, data = sim.dat,
                        REML = FALSE)
fit_ml
#> Generalized linear mixed model for binomial data fit by Laplace approximation (maximum likelihood)
#> 
#> Formula: Y ~ X1
#> 
#> logLik    AIC    BIC 
#> -65.47 136.94 144.76 
#> 
#> Phylogenetic random effects variance (s2):
#>    Variance Std.Dev
#> s2    2.572   1.604
#> 
#> Number of species: 100
#> 
#> Test of phylogenetic signal (H0: s2 = 0, likelihood ratio test):
#>       LR       df       Pr 
#> 7.333359 1.000000 0.003384 
#> 
#> Fixed effects:
#>                Value Std.Error  Zscore  Pvalue  
#> (Intercept) -0.56419   0.89488 -0.6305 0.52839  
#> X1           0.80547   0.48857  1.6486 0.09922 .
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 

# Compare with `binaryPGLMM`, whose s2 is on the scale of a covariance matrix
# with a determinant of one (standardize_cov = "det")
ape::binaryPGLMM(Y ~ X1, phy = phy, data = sim.dat)
#> 
#> 
#> Call:Y ~ X1
#> <environment: 0x793a6a1930>
#> 
#> Random effect (phylogenetic signal s2):
#>     s2       Pr
#> 1 2.93 3.59e-07
#> 
#> Fixed effects:
#>                Value Std.Error  Zscore  Pvalue  
#> (Intercept) -0.52218   0.93461 -0.5587 0.57635  
#> X1           0.76095   0.45726  1.6642 0.09608 .
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 

# Compare with `phyloglm`
if (requireNamespace("phylolm", quietly = TRUE)) {
  summary(phylolm::phyloglm(Y ~ X1, phy = phy, data = sim.dat))
}
#> Registered S3 methods overwritten by 'phylolm':
#>   method         from 
#>   logLik.phylolm MuMIn
#>   nobs.phylolm   MuMIn
#> 
#> Call:
#> phylolm::phyloglm(formula = Y ~ X1, data = sim.dat, phy = phy)
#>        AIC     logLik Pen.logLik 
#>     133.43     -63.71     -62.36 
#> 
#> Method: logistic_MPLE
#> Mean tip height: 1
#> Parameter estimate(s):
#> alpha: 1.240348 
#> 
#> Coefficients:
#>             Estimate   StdErr z.value  p.value   
#> (Intercept) -0.48489  0.73861 -0.6565 0.511512   
#> X1           0.94181  0.35724  2.6363 0.008381 **
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Note: Wald-type p-values for coefficients, conditional on alpha=1.240348
#> 

# Compare with `glm` that does not account for phylogeny
summary(glm(Y ~ X1, data = sim.dat, family = "binomial"))
#> 
#> Call:
#> glm(formula = Y ~ X1, family = "binomial", data = sim.dat)
#> 
#> Coefficients:
#>             Estimate Std. Error z value Pr(>|z|)
#> (Intercept) -0.08018    0.20036  -0.400    0.689
#> X1           0.08766    0.19817   0.442    0.658
#> 
#> (Dispersion parameter for binomial family taken to be 1)
#> 
#>     Null deviance: 138.47  on 99  degrees of freedom
#> Residual deviance: 138.27  on 98  degrees of freedom
#> AIC: 142.27
#> 
#> Number of Fisher Scoring iterations: 3
#> 

# Compare with logistf() that does not account
# for phylogeny but is less biased than glm()
if (requireNamespace("logistf", quietly = TRUE)) {
  logistf::logistf(Y ~ X1, data = sim.dat)
}
#> Registered S3 method overwritten by 'logistf':
#>   method       from 
#>   nobs.logistf MuMIn
#> logistf::logistf(formula = Y ~ X1, data = sim.dat)
#> Model fitted by Penalized ML
#> Confidence intervals and p-values by Profile Likelihood 
#> 
#> Coefficients:
#> (Intercept)          X1 
#> -0.07893014  0.08513650 
#> 
#> Likelihood ratio test=0.191053 on 1 df, p=0.6620416, n=100
#> 
```
