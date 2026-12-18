# Phylogenetic Generalized Linear Mixed Model for Community Data

This function fits (phylogenetic) generalized linear mixed models for
binary, count, proportion and continuous data, estimating regression
coefficients with approximate standard errors. It is specifically
designed for community data in which species occur within multiple sites
(locations). A Bayesian version of PGLMM (`bayes = TRUE`) uses the
package `INLA`, which is not on CRAN. If you wish to use this option,
you must first install `INLA` (see <https://www.r-inla.org/>) by running
`install.packages("INLA", repos = c(getOption("repos"), INLA = "https://inla.r-inla-download.org/R/stable"), dep = TRUE)`
in R.

## Usage

``` r
pglmm(
  formula,
  data = NULL,
  family = "gaussian",
  cov_ranef = NULL,
  random.effects = NULL,
  REML = TRUE,
  optimizer = NULL,
  repulsion = FALSE,
  add.obs.re = TRUE,
  verbose = FALSE,
  cpp = TRUE,
  bayes = FALSE,
  s2.init = NULL,
  B.init = NULL,
  reltol = 10^-6,
  maxit = 500,
  tol.pql = 10^-6,
  maxit.pql = 200,
  marginal.summ = "mean",
  calc.DIC = TRUE,
  calc.WAIC = TRUE,
  prior = "pc.prior.auto",
  prior_alpha = 0.1,
  prior_mu = 1,
  ML.init = FALSE,
  tree = NULL,
  tree_site = NULL,
  bayes_options = NULL,
  bayes_nested_matrix_as_list = FALSE,
  posterior.sample = TRUE,
  return.fitted.marginals = TRUE,
  sparse = NULL,
  standardize_cov = c("diag", "det", "none"),
  method = c("Laplace", "PQL"),
  sparse_method = c("precision", "flow"),
  weights = NULL,
  ziformula = NULL,
  na.action = NULL,
  subset = NULL,
  contrasts = NULL,
  samp_var = NULL,
  offset = NULL
)
```

## Arguments

- formula:

  A two-sided linear formula object describing the mixed effects of the
  model.

  To specify that a random term should have phylogenetic covariance
  matrix along with non-phylogenetic one, add `__` (two underscores) at
  the end of the group variable; e.g., `+ (1 | sp__)` will construct two
  random terms, one with phylogenetic covariance matrix and another with
  non-phylogenetic (identity) matrix. In contrast, `__` in the nested
  terms (below) will only create a phylogenetic covariance matrix.
  Nested random terms have the general form `(1|sp__@site__)` which
  represents phylogenetically related species nested within correlated
  sites. This form can be used for bipartite questions. For example,
  species could be phylogenetically related pollinators and sites could
  be phylogenetically related plants, leading to the random effect
  `(1|insects__@plants__)`. If more than one phylogeny is used, remember
  to add all to the argument
  `cov_ranef = list(insects = insect_phylo, plants = plant_phylo)`.
  Phylogenetic correlations can be dropped by removing the `__`
  underscores. Thus, the form `(1|sp@site__)` excludes the phylogenetic
  correlations among species, while the form `(1|sp__@site)` excludes
  the correlations among sites.

  Note that correlated random terms are not allowed. For example,
  `(x|g)` will be the same as `(0 + x|g)` in the
  [`lme4::lmer`](https://rdrr.io/pkg/lme4/man/lmer.html) syntax.
  However, `(x1 + x2|g)` won't work, so instead use `(x1|g) + (x2|g)`,
  or `(x1 + x2||g)`. As the random intercept and slope of
  `(1|g) + (x|g)` are independent, the model depends on where `x` is
  zero: the variance among the levels of `g` is that of the intercept
  plus \\x^2\\ times that of the slope. With a 0/1 covariate (e.g. a
  control and a treatment), the levels then vary more in the treatment
  than in the control by construction. Center continuous covariates of
  random slopes (e.g. `x - mean(x)`) and code two-level factors as -1/+1
  (equal variance in both groups) unless zero is a meaningful reference.
  Covariates of random slopes must be numeric columns of `data`.

  Grouping factors are columns of `data`. Their interactions as in
  `lme4`, e.g. `(1|sp:site)`, are fitted as the nested terms
  `(1|sp@site)`, and `(1|site/sp)` as `(1|site) + (1|sp@site)`. With
  more than two grouping factors, e.g. `(1|a/b/c)`
  (`(1|a) + (1|b:a) + (1|c:b:a)`), the factors without a phylogeny of a
  term are combined into their interaction, a column of the data of the
  fit named as them with dots (`(1|c.b.a)`, whose levels are the
  combinations, e.g. `"1:2:1"`), as `lme4` fits these terms;
  `(1|sp__:b:a)` is the nested term `(1|sp__@b.a)`.

  The formula can have offsets, e.g. `+ offset(log(effort))` for counts
  with different sampling efforts or areas: terms of the linear
  predictor with a known coefficient of one. They are supported for
  gaussian models, with `method = "Laplace"` (the other families) and
  with `bayes = TRUE`, and are included in the predicted values
  ([`predict()`](https://rdrr.io/r/stats/predict.html),
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
  [`simulate()`](https://rdrr.io/r/stats/simulate.html); with `newdata`,
  the offset is calculated from it).

- data:

  A [`data.frame`](https://rdrr.io/r/base/data.frame.html) containing
  the variables named in formula. Without `data`, the variables of the
  formula (with the grouping variables) and of `ziformula` are taken
  from the environment of the formula, as with
  [`lm()`](https://rdrr.io/r/stats/lm.html) and `lme4`. Rows with
  missing values in the response, the fixed effects, the grouping
  variables or the covariates of random slopes (or the weights) are
  dropped before fitting, with a message giving their number; this is
  equivalent to removing those rows from `data` manually before calling
  `pglmm`. As a result, `pglmm(data_with_NAs)` and
  `pglmm(na.omit(data[, vars]))` (with `vars` the variables of the
  model) produce identical estimates. With `random.effects`, the rows
  with missing values in the response or the fixed effects are dropped,
  together with their values in `random.effects`.

- family:

  Either "gaussian" for a Linear Mixed Model, or "binomial", "poisson",
  "nbinomial", "Gamma", "betabinomial", "beta", "zeroinflated.poisson",
  "zeroinflated.nbinomial" or "zeroinflated.binomial" for Generalized
  Linear Mixed Models. "family" should be specified as a character
  string (i.e., quoted), or as a family object (e.g.
  `binomial(link = "cloglog")`). The family objects and names of glmmTMB
  for these families are also accepted (glmmTMB is not needed: they are
  matched by their names and links): `nbinom2()` or `"nbinom2"` for
  `"nbinomial"`, `beta_family()` or `"beta_family"` for `"beta"`,
  `betabinomial()`, and `Gamma(link = "log")` for `"Gamma"` (whose link
  is the log); links other than those of the families of `pglmm()`, the
  other negative binomials of glmmTMB (`nbinom1`) and
  `MASS::negative.binomial(theta)` (whose `theta` is fixed; that of
  `"nbinomial"` is estimated) are errors. For binomial and Poisson data,
  we use the canonical logit and log link functions, respectively, by
  default; binomial models can also have the probit or the complementary
  log-log link, with `family = binomial(link = "probit")` or
  `binomial(link = "cloglog")` (with `bayes = FALSE` and
  `method = "Laplace"`, or with `bayes = TRUE`). The cloglog link is the
  usual one for presence/absence data from plots of different sizes or
  sampling efforts: with `offset(log(area))` in the formula, the
  probability of presence is \\1 - \exp(-\lambda \\ area)\\, as for a
  poisson number of individuals with the rate \\\lambda\\ per unit of
  area. Binomial data can be either presence/absence, or a two-column
  array of 'successes' and 'failures'. For poisson data, and binomial
  data with more than one trial (`cbind(successes, failures)`, or
  proportions with the numbers of trials as `weights`), we add an
  observation-level random term `1|obs` by default via
  `add.obs.re = TRUE` (not for binary data, where it cannot be
  estimated, nor for the other families, whose dispersion parameter
  accounts for overdispersion).

  "nbinomial" is the negative binomial distribution for overdispersed
  counts, with the log link and the variance \\\mu + \mu^2 / \theta\\
  given the random effects (as
  [`lme4::glmer.nb()`](https://rdrr.io/pkg/lme4/man/glmer.nb.html),
  `glmmTMB(family = nbinom2)` and
  [`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html)). Its
  dispersion parameter \\\theta\\ is estimated with the other parameters
  (element `theta` of the fitted model); \\\theta = \infty\\ is the
  poisson distribution. As \\\theta\\ accounts for overdispersion, no
  observation-level random term is added. With `bayes = FALSE`, negative
  binomial models are always fitted with `method = "Laplace"`, with
  starting values from
  [`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html); with
  `bayes = TRUE`, with the nbinomial likelihood of INLA, whose size
  parameter is \\\theta\\ (with INLA's prior, a penalized complexity
  prior, `pc.mgamma(7)`, that shrinks towards the poisson model).

  "Gamma" (or "gamma") is the Gamma distribution for positive continuous
  responses (e.g. biomass, body size, durations), with the log link and
  the variance \\\mu^2 / \nu\\ given the random effects (as
  [`glm()`](https://rdrr.io/r/stats/glm.html),
  [`lme4::glmer()`](https://rdrr.io/pkg/lme4/man/glmer.html) and
  `glmmTMB()` with `family = Gamma(link = "log")`). Its shape parameter
  \\\nu\\ is estimated with the other parameters (element `shape` of the
  fitted model; [`sigma()`](https://rdrr.io/r/stats/sigma.html) of
  `glmmTMB` is \\1/\sqrt{\nu}\\, the coefficient of variation). No
  observation-level random term is added. With `bayes = FALSE`, Gamma
  models are always fitted with `method = "Laplace"`, with starting
  values from [`glm()`](https://rdrr.io/r/stats/glm.html) and
  [`MASS::gamma.shape()`](https://rdrr.io/pkg/MASS/man/gamma.shape.glm.html);
  with `bayes = TRUE`, with the gamma likelihood of INLA, whose
  precision parameter is the shape (with INLA's prior, log-gamma(1,
  0.01) on it).

  "betabinomial" is the beta-binomial distribution for overdispersed
  binomial data (successes out of trials, given as
  `cbind(successes, failures)` or as proportions with the numbers of
  trials as `weights`), with the logit link: the probability of success
  of each observation varies as a beta distribution with mean \\p\\ and
  precision \\\phi\\, so that the variance of the number of successes
  out of \\n\\ trials is \\n p (1 - p) (n + \phi) / (1 + \phi)\\ (as
  `glmmTMB(family = betabinomial())`, whose
  [`sigma()`](https://rdrr.io/r/stats/sigma.html) is \\\phi\\). \\\phi\\
  is estimated with the other parameters (element `phi` of the fitted
  model); \\\phi = \infty\\ is the binomial distribution. As \\\phi\\
  accounts for overdispersion, no observation-level random term is
  added; it is an alternative to the binomial distribution with `1|obs`.
  Its overdispersion cannot be estimated with 0/1 data (one trial per
  observation). With `bayes = FALSE`, only with `method = "Laplace"`;
  with `bayes = TRUE`, with the betabinomial likelihood of INLA, whose
  overdispersion is \\\rho = 1 / (1 + \phi)\\ (with INLA's prior, normal
  with mean 0 and standard deviation 1.6 on the logit of \\\rho\\).

  "beta" is the beta distribution for proportions strictly between 0 and
  1 (e.g. percent cover, relative abundance), with the logit link, mean
  \\\mu\\ and precision \\\phi\\: \\y \sim Beta(\mu \phi, (1 - \mu)
  \phi)\\ and \\Var(y) = \mu (1 - \mu) / (1 + \phi)\\ (as
  `glmmTMB(family = beta_family())`, whose
  [`sigma()`](https://rdrr.io/r/stats/sigma.html) is \\\phi\\). \\\phi\\
  is estimated with the other parameters (element `phi` of the fitted
  model). Responses of exactly 0 or 1 are not allowed: transform them
  (e.g. \\(y (n - 1) + 0.5) / n\\, Smithson and Verkuilen 2006), or use
  "betabinomial" for counts. Prior weights multiply the log density.
  With `bayes = FALSE`, only with `method = "Laplace"`; with
  `bayes = TRUE`, with the beta likelihood of INLA, whose precision
  parameter is \\\phi\\ (with INLA's prior, log-gamma(1, 0.1) on it).

  "zeroinflated.poisson" and "zeroinflated.nbinomial" are the poisson
  and negative binomial distributions with zero inflation: \\y = 0\\
  with the probability `zi`, and from the count distribution with mean
  \\\mu\\ (log link) otherwise, so that the mean of \\y\\ is \\(1 - zi)
  \mu\\. With `bayes = FALSE`, `zi` is the same for all observations (as
  `glmmTMB(ziformula = ~1)`), or depends on covariates (`ziformula`),
  and is estimated with the other parameters (element `zi` of the fitted
  model, and `theta` for the negative binomial), with the Laplace
  approximation;
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html) and
  `predict(type = "response")` give the mean of \\y\\, \\(1 - zi) \mu\\.
  No observation-level random term is added.

  "zeroinflated.binomial" is the binomial distribution (logit link) with
  zero inflation: \\y = 0\\ with the probability `zi`, and from the
  binomial distribution with the probability \\p\\ otherwise, so that
  \\P(y = 0) = zi + (1 - zi) (1 - p)^n\\ for \\n\\ trials and the mean
  proportion of successes is \\(1 - zi) p\\ (as
  `glmmTMB(family = binomial, ziformula = ~1)`). The response is given
  as for binomial models; with 0/1 data, the zero inflation is hardly
  distinguishable from a lower \\p\\. As for the other zero-inflated
  families, with `bayes = FALSE`, `zi` is estimated with the other
  parameters with the Laplace approximation (element `zi` of the fitted
  model). No observation-level random term is added.

  With `bayes = TRUE`, the zero-inflated families are the
  "zeroinflated...1" likelihoods of INLA, with the same parameters (with
  INLA's prior on `zi`, normal with mean -1 and standard deviation 2.2
  on its logit). With `repulsion = TRUE`, these fits are slow (see
  `ML.init`).

- cov_ranef:

  A named list of covariance matrices of random terms. The names should
  be the group variables that are used as random terms with specified
  covariance matrices (without the two underscores, e.g.
  `list(sp = tree1, site = tree2)`). The actual object can be either a
  phylogeny with class "phylo" or a prepared covariance matrix. If it is
  a phylogeny, `pglmm` will prune it and then convert it to a covariance
  matrix assuming Brownian motion evolution. `pglmm` then standardizes
  all covariance matrices as set by `standardize_cov` (by default, to a
  mean diagonal of one), and the estimated variances of these terms are
  on the scale of the standardized matrices (see "Standardization of the
  covariance matrices" in the Details of `pglmm()`). Group variables
  will be converted to factors and all covariance matrices will be
  rearranged so that rows and columns are in the same order as the
  levels of their corresponding group variables.

- random.effects:

  Optional pre-build list of random effects. If `NULL` (the default),
  the function
  [`prep_dat_pglmm`](https://daijiang.github.io/phyr/reference/prep_dat_pglmm.md)
  will prepare the random effects for you from the information in
  `formula`, `data`, and `cov_ranef`. `random.effect` allows a list of
  pre-generated random effects terms to increase flexibility; for
  example, this makes it possible to construct models with both
  phylogenetic correlation and spatio-temporal autocorrelation. In
  preparing `random.effect`, make sure that the orders of rows and
  columns of covariance matrices in the list are the same as their
  corresponding group variables in the data. Also, this should be *a
  list of lists*, e.g.
  `random.effects = list(re1 = list(matrix_a), re2 = list(1, sp = sp, covar = Vsp))`.
  Each element is one random term: `list(x, g, covar)` (one value per
  level of the factor `g`, with covariance matrix `covar`, times the
  covariate `x`, 1 for intercepts), `list(x, g1, covar1, g2)` (one value
  per combination of `g1` and `g2`, with covariance matrix
  `kronecker(I, covar1)`), or `list(V)` (one value per row of the data,
  with covariance matrix `V`). They are fitted with the sparse code (see
  `sparse`), with the inverses of these matrices, which must be positive
  definite; in `list(V)`, rows of `V` that are identical (e.g.
  replicated observations of the same species at the same site) are
  merged into one level, and if `V` is still singular, the dense code is
  used (`sparse = NULL`, not with `method = "Laplace"`). Binomial and
  poisson models with `random.effects` are fitted with the Laplace
  approximation by default (PQL before phyr 1.9.0); no observation-level
  term is added, as `random.effects` gives all the random terms.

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

- repulsion:

  When there are nested random terms specified, `repulsion = FALSE`
  tests for phylogenetic underdispersion while `repulsion = TRUE` tests
  for overdispersion. This argument is a logical vector of length either
  1 or \>1. If its length is 1, it applies to the phylogenies of species
  only (the variable before `@`, e.g. `sp` in `sp__@site` and
  `sp__@site__`): their covariance matrices are either inverted
  (overdispersion) or not, while the phylogenies of sites (after `@`)
  are never inverted. This follows Ives and Helmus (2011, Appendix A),
  where repulsion arises from competition among closely related species.
  If it has more than one element, then you can select which covariance
  matrix in the nested terms to be inverted. Make sure to get the length
  right: for all the terms with `@`, count the number of "\_\_" to
  determine the length of repulsion. For example, `sp__@site` and
  `sp@site__` will each require one element of `repulsion`, while
  `sp__@site__` will take two elements (repulsion for sp and repulsion
  for site). Therefore, if your nested terms are
  `(1|sp__@site) + (1|sp@site__) + (1|sp__@site__)`, then you should set
  the repulsion to be something like `c(TRUE, FALSE, TRUE, TRUE)`
  (length of 4).

- add.obs.re:

  Whether to add an observation-level random term `1|obs` for poisson
  models and binomial models with more than one trial (not for binary
  data, nor for the other families, whose dispersion parameter accounts
  for overdispersion). Normally it would be a good idea to add this to
  account for overdispersion, so `add.obs.re = TRUE` by default. It is
  not added when a nested term without phylogeny already has one level
  per observation, e.g. `(1 | sp@site)` with one observation for each
  species and site (it is then the observation-level term); a nested
  term with a phylogeny, e.g. `(1 | sp__@site)`, does not add
  `(1 | sp@site)`, so `1|obs` is added. Such an observation-level nested
  term cannot be estimated with gaussian data (it is confounded with the
  residual variance) and binary data: with `bayes = FALSE`, it is
  dropped from the model, with a warning and a message; for the families
  with a dispersion parameter (e.g. negative binomial, Gamma, beta), it
  overlaps that parameter, with a warning.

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

  Whether to fit a Bayesian version of the PGLMM with the package `INLA`
  (`TRUE`), or to estimate the parameters by (restricted) maximum
  likelihood (`FALSE`, the default). Both fit the same models, for all
  the families, and give similar estimates: in simulations of
  `y ~ x + (1|sp__) + (1|site) + (1|sp__@site)` (200 species at 25 sites
  to 2000 species at 50 sites, all the families), the fixed effects
  agreed to about 0.02, the nested and dispersion parameters to a few
  percent, and the posterior means of the phylogenetic and site
  variances were up to about 15\\ (their posteriors are skewed to the
  right; with few sites, the site variance more). Choose by what you
  need from the fit, not by the size of the data:

  - `bayes = FALSE` is faster at all the sizes we tried: `bayes = TRUE`
    took 2 to 5 times as long for most families (INLA also has a fixed
    cost of 1 to 2 seconds per fit), e.g. 8 to 45 s versus 35 to 136 s
    for 100,000 observations (2000 species, 50 sites; see the vignette
    "Performance benchmark"), and the ratio did not decrease with the
    size of the data (beta models were the exception, at about the same
    time). Its estimates and log-likelihood are those of `lme4` and
    `glmmTMB`, and it gives REML estimates, likelihood ratio tests
    ([`anova()`](https://rdrr.io/r/stats/anova.html),
    [`pglmm_profile_LRT()`](https://daijiang.github.io/phyr/reference/pglmm-profile-LRT.md),
    [`pglmm_boot_LRT()`](https://daijiang.github.io/phyr/reference/pglmm_boot_LRT.md)),
    profile likelihood intervals of the variances
    ([`confint()`](https://rdrr.io/r/stats/confint.html)), AIC and BIC,
    standard errors of predictions, and simulations for new data and for
    residual diagnostics (DHARMa).

  - `bayes = TRUE` gives posterior distributions: credible intervals of
    all the parameters, including the variances and dispersion
    parameters, with priors (see `prior`) that keep the uncertainty of
    variances that the data hardly identify (where maximum likelihood
    can give a point estimate of zero), the marginal likelihood, DIC and
    WAIC, and posterior simulations. Use it when you want these.

  Large data sets are not a reason to use `bayes = TRUE`: since the
  sparse code (phyr 1.5.0) and the Laplace approximation for all the
  families, the time of `bayes = FALSE` also grows about linearly with
  the number of species. Zero-inflated models with `repulsion = TRUE`
  are much slower with `bayes = TRUE` (e.g. 1 to 4 minutes instead of a
  few seconds for 500 species at 30 sites; see `ML.init`).

- s2.init:

  An array of initial estimates of s2 for each random effect that scales
  the variance. If `s2.init` is not provided, with `bayes = FALSE`, the
  variances multiplied by their `scale_factors` start at 0.25
  (`method = "Laplace"` and PQL with the sparse code) and, for gaussian
  models with the sparse code, the ratios of the variances (multiplied
  by their `scale_factors`) to the residual variance at 1 (with
  `sparse = FALSE`, at `1 / q` for `q` random terms); with
  `bayes = TRUE`, they are the variance of the residuals of
  [`lm`](https://rdrr.io/r/stats/lm.html) (gaussian) or
  [`glm`](https://rdrr.io/r/stats/glm.html) (the other families) without
  random terms, divided by the number of random terms (see also
  `ML.init`). A better approach might be to run
  [`lmer`](https://rdrr.io/pkg/lme4/man/lmer.html) and use the output
  random effects for `s2.init`. For `family = "gaussian"` and
  `bayes = FALSE`, the model is parameterized with the variances of
  random terms relative to the residual variance (see `ss` in the Value
  section), and `s2.init` gives the starting values of these ratios, one
  value or one per random term; it can also have a last value, which is
  not used, so that `ss^2` of a fit (the ratios, then the residual
  variance) can be given. The values must be finite and non-negative;
  values below `1e-4` (e.g. 0) are raised to `1e-4`, since the
  optimizers cannot move a variance away from 0. With `bayes = TRUE`,
  `s2.init` has one value (used for all terms) or one per random term,
  in the order of the formula (including `1|obs` when it is added), and
  for gaussian models a last one for the residual variance.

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

- calc.WAIC:

  Should the WAIC be calculated and returned when doing a Bayesian
  PGLMM? Ignored if `bayes = FALSE`.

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
  `INLA` (the default of `pglmm()` before), log-gamma(1, 5e-5) on the
  precisions, which puts most of its weight on variances near 1e-4: when
  the data do not tell a variance from zero (e.g. `1|sp` and `1|sp__`
  with few species, or nested terms with binary data), its posterior
  collapses onto it, and a warning says so. In simulations of
  `y ~ x + (1|sp__) + (1|site) + (1|sp__@site)`, "pc.prior.auto" avoided
  these collapses, and its 95\\ 90-97\\ "inla.default", 30-90\\ and
  `prior_alpha`, \\P(sd \> mu) = alpha\\ (see
  `INLA::inla.doc("pc.prec")`), the same for all terms (for random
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

- tree, tree_site:

  Defunct (removed in phyr 1.9.0): give the phylogenies in `cov_ranef`,
  e.g. `cov_ranef = list(sp = tree, site = tree_site)`.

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

- bayes_nested_matrix_as_list:

  For `bayes = TRUE` and `sparse = FALSE`, prepare the nested terms as a
  list of length 4 as the old way? Ignored with the sparse code (the
  default); only used to reproduce results of the earlier dense code.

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
  phylogeny (`TRUE`) or with the dense covariance matrices (`FALSE`).
  The default, `NULL`, is `TRUE` for all models with random terms (in
  the formula or in `random.effects`), except when a covariance matrix
  of the observations in `random.effects` is singular (see
  `random.effects`); `sparse = FALSE` is kept as a reference (it was the
  default before phyr 1.5.0, and the default for covariance matrices,
  `random.effects` and `ML.init` before phyr 1.9.0). Both give the same
  model; the estimates can differ slightly, as the optimizers differ
  (for binomial and poisson models fitted by PQL, the log-likelihood
  also depends on the path of the iterations). With `TRUE`, the model is
  fitted with the sparse precision matrix of the phylogeny (which
  includes its internal nodes) and a sparse Cholesky decomposition,
  instead of the dense phylogenetic covariance matrix. This gives the
  same likelihood, but the time and memory needed grow about linearly
  with the number of species, so that models with thousands of species
  can be fitted. Nested terms (e.g. `(1 | sp__@site)`,
  `(1 | sp@site__)`, `(1 | sp__@site__)`, `(1 | sp@site)`) use the
  precision matrix of the Kronecker product of the two covariance
  matrices; their time grows about linearly with the number of species
  and somewhat faster than linearly with the number of sites. With
  `repulsion = TRUE`, the precision matrix of the phylogeny becomes its
  (dense) covariance matrix, which is written with the internal nodes as
  auxiliary variables, and a sparse \\LDL'\\ decomposition of a larger
  (indefinite) matrix is used instead. INLA (`bayes = TRUE`) needs a
  positive definite precision matrix: there, the phylogeny is a field
  over its branches, with a precision proportional to the length of each
  branch, and a stiff penalty at each internal node that makes the value
  of its branch the sum of those of its children (as currents in an
  electrical network, the values of the tips being the sources). The
  precision matrix of the tips is then the covariance matrix of the
  phylogeny (to about \\10^{-4}\\, and their covariance matrix to about
  \\10^{-6}\\), and the matrix is sparse (the dense code,
  `sparse = FALSE`, uses the dense inverse of the covariance matrix of
  all observations, whose time grows with their cube). Binomial and
  poisson models fitted with `method = "PQL"` use the same penalized
  quasi-likelihood (PQL) iterations as with `sparse = FALSE` (same
  updates and convergence rules, `tol.pql` and `maxit.pql`); at each
  iteration, the working weights change only the values of the sparse
  matrix, and the observation-level term `1|obs` is folded into the
  weights. A covariance matrix in `cov_ranef` (or in `random.effects`)
  that is the covariance matrix of a phylogeny (e.g. from
  `ape::vcv(tree)`, to numerical precision) is converted back to that
  phylogeny, whose precision matrix is sparse; other covariance matrices
  (e.g. spatial ones) are used through their inverse, which is dense, so
  their time grows with the cube of the number of levels (e.g. about 35
  s versus 1 s with the phylogeny for 1000 species and 10 sites). Give
  the phylogeny itself when there is one. With `bayes = TRUE`, the model
  is given to INLA with one of the sparse representations of
  `sparse_method`; use `sparse = FALSE` for the dense INLA model of
  earlier versions (see `sparse_method`).

  With `bayes = FALSE`, the variances (for gaussian models, relative to
  the residual variance; for binomial and poisson models fitted with
  `method = "PQL"`, at each PQL iteration) are estimated with
  [`nlminb()`](https://rdrr.io/r/stats/nlminb.html) and the analytic
  gradient of the likelihood, with a relative tolerance `reltol = 1e-10`
  by default. The gradient needs the entries of the inverse of the
  sparse matrix on its pattern (its selected inverse, from the Cholesky
  factor, in C++), which cost about as much as a factorization. As for
  `method = "Laplace"`, the variances are optimized multiplied by their
  `scale_factors`, with a lower bound of zero (in practice \\10^{-12}\\,
  reported as zero). As a phylogenetic term such as `1|sp__` and its
  non-phylogenetic partner `1|sp` are nearly confounded, the likelihood
  can have a local optimum where both variances are positive, and a
  better one where one of them is zero; the optimization is thus also
  started from the two "corners" where one of these variances has their
  sum and the other is zero, and the best solution is kept (each corner
  is first tried with a few iterations, and the optimization goes on
  only if it is then already better). The derivative-free optimizers of
  earlier versions can still be used with `optimizer = "subplex"`,
  `"nelder-mead-nlopt"` or `"bobyqa"` (with `reltol = 1e-8` by default);
  `"lbfgs"` also uses [`nlminb()`](https://rdrr.io/r/stats/nlminb.html)
  and the gradient. `ranef(condVar = TRUE)` uses the selected inverse
  too.

  The sparse precision matrix exists because the trait evolves along the
  branches as a Markov process (the value at a node depends only on its
  parent). This is not limited to Brownian motion: any model that is
  Brownian motion on a tree with transformed branch lengths can be used
  by passing the transformed phylogeny in `cov_ranef`, e.g. an
  Ornstein-Uhlenbeck (OU) model with a fixed \\\alpha\\
  (`phylolm::transf.branch.lengths(tree, model = "OUfixedRoot", parameters = list(alpha = a))$tree`
  or `geiger::rescale(tree, "OU", alpha = a)`), Pagel's \\\lambda\\,
  \\\kappa\\, or \\\delta\\, or early burst. As with `sparse = FALSE`,
  the parameters of these models (e.g. \\\alpha\\) are not estimated by
  `pglmm()`; they can be chosen by fitting the model over a grid of
  values and comparing the log-likelihoods, which is fast with
  `sparse = TRUE`. With `standardize_cov = "diag"` or `"det"`, the
  overall scale of the transformed tree (e.g. \\\sigma^2\\ of the OU
  model) has no effect. The OU transformation is exact for ultrametric
  trees; for non-ultrametric trees, check that it matches the assumption
  about the root. Covariance matrices that cannot be written as a tree
  with non-negative branch lengths (e.g. an arbitrary similarity matrix)
  are used through their (dense) inverse; give the transformed phylogeny
  itself, not its covariance matrix, if it has been rounded.

- standardize_cov:

  How the covariance matrices of `cov_ranef` (and those of phylogenies,
  `ape::vcv(tree)`) are standardized before fitting (see
  "Standardization of the covariance matrices" in the Details of
  `pglmm()`): `"diag"` (the default) to a mean diagonal of one (for an
  ultrametric tree, its correlation matrix), so that the variances of
  the random terms are the variances of an average level, on the same
  scale as those of terms without covariance matrix (such as `1|sp`) and
  as those of other software; `"det"`, divided by the largest element
  and then to a determinant of one (the default before phyr 1.9.7, which
  reproduces earlier results, Ives and Helmus 2011 and `pez`); `"none"`,
  as given (a phylogeny on the scale of its branch lengths). `TRUE` and
  `FALSE`, the values of earlier versions, are `"det"` and `"none"`. The
  likelihood, the fixed effects, the random effects of
  [`ranef()`](https://daijiang.github.io/phyr/reference/ranef.md) and
  the predictions do not depend on this choice; only the scale of the
  variances of the terms with covariance matrices (and of their
  `s2.init` with `sparse = FALSE`) does. Not used when `random.effects`
  is given.

- method:

  For binomial (logit link) and poisson models with `bayes = FALSE`, the
  approximation of the likelihood (the other families, and binomial
  models with the probit or cloglog link, are always fitted with
  `"Laplace"`): `"Laplace"` (default since phyr 1.5.0) for the Laplace
  approximation of the marginal likelihood, as in
  [`lme4::glmer()`](https://rdrr.io/pkg/lme4/man/glmer.html) (with
  `nAGQ = 1`) and `glmmTMB`, or `"PQL"` for penalized quasi-likelihood
  (the default of earlier versions, and with `random.effects` before
  phyr 1.9.0). PQL is known to underestimate the variances of random
  terms, and to shrink the fixed effects towards zero, for binary data
  and counts with small means; the Laplace approximation is much less
  biased, and its log-likelihood approximates the marginal likelihood of
  the model, so that it can be used for likelihood ratio tests
  ([`pglmm_profile_LRT()`](https://daijiang.github.io/phyr/reference/pglmm-profile-LRT.md))
  and AIC (the log-likelihood of PQL is that of a gaussian model of the
  working response). Ignored for gaussian models (their likelihood is
  exact) and with `bayes = TRUE`.

  With `"Laplace"`, the model is always fitted with the precision
  matrices used by `sparse = TRUE`, whatever the value of `sparse`: a
  phylogeny gives the sparse precision matrix of all its nodes, and a
  covariance matrix in `cov_ranef` its (dense) inverse. The time to fit
  a model thus grows about linearly with the number of species, and
  nested terms, `repulsion` and `random.effects` are supported (except a
  singular covariance matrix of the observations, see `random.effects`).
  The mode of the random effects (including the observation-level term
  `1|obs`) is found by Newton iterations. The variances of the random
  terms are estimated first with the fixed effects at the mode (as
  `glmer(nAGQ = 0)`); this is the final fit with `REML = TRUE`, where
  the fixed effects are integrated out (as `glmmTMB(REML = TRUE)`) and
  their covariance matrix is conditional on the variances. With
  `REML = FALSE`, the fixed effects and the variances are then estimated
  jointly (as `glmer(nAGQ = 1)` and `glmmTMB`), and the covariance
  matrix of the fixed effects is from the inverse of the (numerical)
  Hessian of the log-likelihood over the fixed effects and the standard
  deviations of the random terms, as in these packages. The optimizer is
  [`nlminb()`](https://rdrr.io/r/stats/nlminb.html), on the scale of the
  variances multiplied by their `scale_factors` (the variances of an
  average level, with a lower bound of zero; the default starting values
  are 0.25 on this scale), and of the dispersion parameter of the
  families that have one, on a scale where zero is the simpler model
  when there is one (\\1/\theta\\ of negative binomial models, 1/shape
  of Gamma models, \\1/\phi\\ of beta and beta-binomial models, and the
  odds \\zi / (1 - zi)\\ of zero inflation), with analytic gradients,
  restarted from the corners of the variances of phylogenetic terms and
  their partners (see `sparse`); `optimizer`, `tol.pql` and `maxit.pql`
  are not used.
  [`ranef()`](https://daijiang.github.io/phyr/reference/ranef.md) gives
  the conditional modes of the random effects, and `condVar = TRUE`
  their conditional standard deviations from the Hessian of the Laplace
  approximation (conditional on the estimates of the parameters).
  [`pglmm_iV()`](https://daijiang.github.io/phyr/reference/pglmm_iV.md)
  gives the inverse of the covariance matrix of the working response at
  the mode.

  Choosing between them:

  - `"PQL"` (the default of earlier versions): often faster (about 1–3
    times with `sparse = TRUE`), supports every model of binomial (logit
    link) and poisson data (including singular matrices in
    `random.effects`, with `sparse = FALSE`), but no other family, and
    gives the same estimates as earlier versions of phyr. But its
    estimates are biased for binary data: compared with `"Laplace"` (and
    `glmer()`/`glmmTMB`), the fixed effects were about 5–10% closer to
    zero and the variances of random terms about 10–30% smaller in our
    comparisons. For counts, the differences were small (variances a few
    percent smaller). Its log-likelihood is not that of the model, so
    AIC and likelihood ratio tests (including tests for phylogenetic
    signal with
    [`pglmm_profile_LRT()`](https://daijiang.github.io/phyr/reference/pglmm-profile-LRT.md))
    are only rough approximations.

  - `"Laplace"` (default): gives the same estimates and log-likelihood
    as [`lme4::glmer()`](https://rdrr.io/pkg/lme4/man/glmer.html) and
    `glmmTMB` (to optimizer tolerance), much less biased estimates
    (about unbiased fixed effects with `REML = FALSE`, and the least
    biased phylogenetic variance with `REML = TRUE`), and a
    log-likelihood that can be used for AIC and likelihood ratio tests.
    Still much faster than `glmmTMB` for large phylogenies (e.g. 1 s
    versus about 60 s for 2000 species). Use it when the variances of
    random terms, tests of phylogenetic signal, or model comparisons
    matter, especially for binary data. It is an approximation too: for
    binary data with few observations per species, the variances
    (especially the phylogenetic one) remain underestimated with
    `REML = FALSE`, as with any maximum likelihood fit; `REML = TRUE`
    reduces this bias.

- sparse_method:

  With `sparse = TRUE` and `bayes = TRUE`, how the phylogenetic terms
  are given to INLA. `"precision"` (default): as a latent field over all
  nodes of the phylogeny (tips and internal nodes, without the root),
  with the sparse precision matrix of `sparse = TRUE`; the posterior of
  the internal nodes (ancestral states) comes with the fit. `"flow"`: in
  the phylogenetic flow representation of the phyf and fibre packages,
  as independent rates of evolution \\r_b\\ on the branches, \\u_i =
  \sum_b \ell_b r_b\\ for the branches \\b\\ from the root to tip \\i\\,
  with \\r_b \sim N(0, \sigma^2 / \ell_b)\\ and \\\ell_b\\ the
  (standardized) branch lengths. The trait then changes by \\\ell_b
  r_b\\ along each branch, with variance \\\sigma^2 \ell_b\\, so that
  the covariance matrix of the tips is the same as with `"precision"`
  (Brownian motion), and the two give the same model; `"flow"` gives the
  posterior of the rates, on the scale of the trait per unit of branch
  length of the phylogenies in `cov_ranef`. For nested terms with
  phylogenies (e.g. `(1 | sp__@site)`, `(1 | sp__@site__)`), the rates
  are those of the pairs of branches (or of a branch and a level), from
  the row-wise Kronecker product of the two flow matrices, with \\r \sim
  N(0, \sigma^2 / (\ell_1 \ell_2))\\, which gives the covariance matrix
  of the Kronecker product of the two covariance matrices. Terms without
  phylogeny are the same with both methods. The estimates of the rates
  (`"flow"`) or of the nodes of non-nested phylogenetic terms
  (`"precision"`) are in `bayes_sparse$latent` of the fitted model. Both
  methods report the marginal log-likelihood of the model (`logLik`;
  with `"flow"`, INLA's value with the matrix `A` can differ from that
  of `"precision"` by about one unit); `"flow"` is only available with
  `bayes = TRUE` for now. Covariance matrices and the terms of
  `random.effects` are given to INLA with their precision matrices with
  both methods.
  [`ranef()`](https://daijiang.github.io/phyr/reference/ranef.md) gives
  the posterior summaries of the levels in the data (for phylogenies,
  the tips; the internal nodes are in `bayes_sparse$latent`); with
  `"flow"`, the value of a level is a sum of rates, whose posterior mean
  is exact and whose other summaries come from 1000 samples of the joint
  posterior (which needs `posterior.sample = TRUE`). With
  `repulsion = TRUE`, the terms with repulsion are given to INLA with
  their (sparse) precision matrix with both methods (see `sparse`):
  their covariance matrix, the inverse of that of the phylogeny, has no
  sparse flow representation. With `"flow"`, the rates are linked to the
  observations by the matrix `A` of `control.predictor` of INLA (as in
  fibre), so `inla.model` has more fitted values than observations (the
  first ones are those of the observations). `"flow"` is slower: the
  matrix factorized by INLA links each branch to all the branches above
  and below it (instead of each node to its parent only with
  `"precision"`), so its size grows with the number of branches from the
  root to the tips. In our tests, the two took about the same time up to
  1000 species, and `"flow"` was about 1.5 to 3.5 times slower for 5000
  to 20000 species or for community models (species by sites), and 60
  times slower for a very unbalanced (ladder-like) phylogeny of 1000
  species. Use it when the posterior of the rates is of interest.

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

- ziformula:

  Optional one-sided formula of the probability of zero inflation `zi`,
  as in `glmmTMB()`: `zi = plogis(Z g)`, with `Z` the model matrix of
  `ziformula` (fixed effects only) and coefficients `g` estimated with
  the other parameters (with the Laplace approximation). Available for
  the families `"poisson"`, `"nbinomial"` and `"binomial"` (logit link),
  which then become `"zeroinflated.poisson"`, `"zeroinflated.nbinomial"`
  and `"zeroinflated.binomial"` (as
  `glmmTMB(family = poisson, ziformula = ~ x)`), and for these
  zero-inflated families. `NULL` (default): the family as given (a
  constant `zi` for the zero-inflated families); `~1`: a constant `zi`
  (the zero-inflated family, also with `bayes = TRUE`); `~0`: no zero
  inflation (the count family). Formulas with covariates (or an offset,
  e.g. `~ 1 + offset(o)`, a known part of the logit of `zi`, as in
  `glmmTMB`) are only available with `bayes = FALSE`. The fitted model
  has the coefficients in `zi.coef` (logit scale; their covariance
  matrix in `zi.cov`, standard errors in `zi.se`, shown by
  [`summary()`](https://rdrr.io/r/base/summary.html)) and the
  probability of each observation in `zi`;
  `predict(newdata, type = "response")` (and `type = "zprob"`),
  `simulate(newdata)` and the ggeffects methods compute `zi` for the
  rows of `newdata`, which must have the variables of `ziformula`.
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html),
  [`confint()`](https://rdrr.io/r/stats/confint.html) and
  `emmeans(component = "zi")` give the coefficients of zero inflation
  (of a constant zi too). Rows with missing values in the variables of
  `ziformula` are not used.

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
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md),
  the rows are species, in the order of the rows of `data`.

- subset:

  An optional vector giving the rows of `data` to use, as in
  [`lm()`](https://rdrr.io/r/stats/lm.html): an expression evaluated in
  `data` (e.g. `subset = site != "s1"`), a logical vector with one value
  per row of `data` (`NA` is `FALSE`), or the indices or row names of
  the rows. It is applied before everything else (after `weights` are
  evaluated for all the rows), so that the fit is that of
  `data[subset, ]`: the levels of the grouping variables and the
  covariance matrices are those of the rows used. With
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md),
  the species left out are dropped from the phylogeny.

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

## Value

An object (list) of class `communityPGLMM` with the following elements:

- formula:

  the formula for fixed effects

- formula_original:

  the formula for both fixed effects and random effects

- call:

  the call of `pglmm()`, used by
  [`update()`](https://rdrr.io/r/stats/update.html) (and
  [`anova()`](https://rdrr.io/r/stats/anova.html), to refit REML fits by
  maximum likelihood)

- re_terms:

  the random terms of the formula, as a named list (one element per
  term, e.g. `"1|sp"` and `"1|sp__"` for `(1 | sp__)`) with the
  covariate (`lhs`, `"1"` for intercepts), the grouping variables
  (`group`), whether each has a phylogeny or covariance matrix (`phy`),
  and whether the term is nested (`nested`) and, for nested terms,
  whether each covariance matrix is inverted (`repulsion`); `NULL` with
  `random.effects`

- data:

  the dataset

- family:

  the family, as a character string: `"gaussian"`, `"binomial"`,
  `"poisson"`, `"nbinomial"`, `"Gamma"`, `"beta"`, `"betabinomial"`,
  `"zeroinflated.poisson"`, `"zeroinflated.nbinomial"` or
  `"zeroinflated.binomial"`; for binomial models with the probit or
  cloglog link, with the link as its attribute `"link"`

- theta:

  for negative binomial models, the estimate of the dispersion parameter
  \\\theta\\ (`Inf` if the data are not overdispersed: the poisson
  model); for `bayes = TRUE`, its posterior summary, with the credible
  interval in `theta.ci`. It is
  [`sigma()`](https://rdrr.io/r/stats/sigma.html) of
  `glmmTMB(family = nbinom2)` models and `getME(, "glmer.nb.theta")` of
  [`lme4::glmer.nb()`](https://rdrr.io/pkg/lme4/man/glmer.nb.html)
  models.

- shape:

  for Gamma models, the estimate of the shape parameter \\\nu\\ (the
  variance is \\\mu^2 / \nu\\); `1 / sigma()^2` of `glmmTMB()` models
  with `family = Gamma(link = "log")`. For `bayes = TRUE`, its posterior
  summary, with the credible interval in `shape.ci`.

- phi:

  for beta and beta-binomial models, the estimate of the precision
  parameter \\\phi\\; [`sigma()`](https://rdrr.io/r/stats/sigma.html) of
  `glmmTMB()` models. For `bayes = TRUE`, its posterior summary, with
  the credible interval in `phi.ci`.

- zi:

  for the zero-inflated families, the estimate of the probability of
  zero inflation (with `ziformula`, one for each observation). For
  `bayes = TRUE`, its posterior summary, with the credible interval in
  `zi.ci`.

- zi.coef, zi.cov, zi.se, ziformula:

  with a `ziformula` that has covariates: the coefficients of the
  probability of zero inflation (logit scale), their covariance matrix
  and standard errors (as `fixef(m)$zi` and `vcov(m)$zi` of `glmmTMB`),
  and the formula.

- zi.Bcov, zi.logit.var:

  for zero-inflated models (`bayes = FALSE`): the covariance matrix of
  the fixed effects and the coefficients of zero inflation (those of the
  `ziformula`, or `logit(zi)` of a constant zi, whose variance is
  `zi.logit.var`), for the standard errors of the predictions of the
  mean (`predict(type = "response")`).

- samp_var:

  for models with known sampling variances, the sampling variances of
  the observations used (`samp_var.resid`: whether the model has a
  residual variance); see
  [`pglmm_heterogeneity()`](https://daijiang.github.io/phyr/reference/pglmm_heterogeneity.md)

- random.effects:

  the list of random effects

- B:

  estimates of the regression coefficients

- B.se:

  approximate standard errors of the fixed effects regression
  coefficients; with `bayes = TRUE`, their posterior standard
  deviations.

- B.ci:

  approximate Bayesian credible interval of the fixed effects regression
  coefficients. This is set to NULL if `bayes = FALSE`

- B.cov:

  approximate covariance matrix for the fixed effects regression
  coefficients; with `bayes = TRUE`, their posterior covariance matrix
  (the posterior correlations of INLA, with the posterior standard
  deviations `B.se`).

- B.zscore:

  approximate Z scores for the fixed effects regression coefficients.
  This is set to NULL if `bayes = TRUE`

- B.pvalue:

  approximate tests for the fixed effects regression coefficients being
  different from zero. This is set to NULL if `bayes = TRUE`

- ss:

  the parameters that are optimized when fitting the model, one for each
  random term (non-nested terms first, then nested terms). Their meaning
  depends on the model:

  - For gaussian models with `bayes = FALSE`, they are the standard
    deviations of the random terms *relative to the residual standard
    deviation*, i.e. \\\sigma_i / \sigma\_{resid}\\; the residual
    standard deviation itself is listed last. The residual variance is
    profiled out of the likelihood, so only these ratios are optimized
    (this is the same parameterization as `theta` of `lme4` for a term
    such as `(1 | g)`). The variances are `s2r = s2resid * ss^2` and
    `s2n = s2resid * ss^2` for the corresponding elements.

  - For gaussian models with known sampling variances (`samp_var`), they
    are the standard deviations of the random terms themselves, then
    that of the residual (named `residual`; none with
    `add.obs.re = FALSE`): the residual variance cannot be profiled out,
    and can be zero.

  - For the other families with `bayes = FALSE`, and for all models with
    `bayes = TRUE`, they are the standard deviations \\\sigma_i\\ of the
    random terms themselves (`ss^2` equals `s2r` and `s2n`); for
    gaussian models with `bayes = TRUE` the residual standard deviation
    is listed last.

  In all cases, the covariance contribution of the *i*th term is
  \\\sigma_i^2 V\_{i,\rm std}\\, where \\V\_{i,\rm std}\\ is the
  standardized covariance matrix (see `standardize_cov` and Details),
  not the matrix given in `cov_ranef`. For variance inference use `s2r`,
  `s2n`, or `s2resid` (or
  [`VarCorr()`](https://daijiang.github.io/phyr/reference/VarCorr.md));
  do *not* use `ss^2` as a variance estimate for gaussian models.

- s2r:

  variance parameters \\\sigma_i^2\\ for non-nested random effects,
  relative to the standardized covariance matrices (see
  `standardize_cov` and Details). These are the recommended output for
  variance inference. With the default `standardize_cov = "diag"`, they
  are the variances of an average level, comparable across terms;
  otherwise, multiply them by `scale_factors` for that:
  `s2r * scale_factors[names(s2r)]`.

- s2n:

  variance parameters for nested random effects; same scale as `s2r`
  (`s2n * scale_factors[names(s2n)]` for the variance of an average
  observation).

- s2resid:

  for linear mixed models, the residual variance (`NULL` for the other
  families, and for models with `samp_var` and `add.obs.re = FALSE`).
  The residual always uses an identity covariance matrix
  (`scale_factor = 1`), so `s2resid` is directly interpretable without
  any rescaling.

- scale_factors:

  named numeric vector with one entry per random effect term: the mean
  diagonal of the standardized covariance matrix of the term (over its
  levels; over the observations for nested terms), 1 for terms without a
  covariance matrix. `s2r[i] * scale_factors[i]` is the variance of the
  *i*th random effect for an average level, comparable across all terms
  in the model and with other software (see Details). With the default
  `standardize_cov = "diag"`, they are 1 (for nested terms with
  phylogenies that are not ultrametric, or with repulsion, they can
  differ slightly from 1 when the levels have different numbers of
  observations). With `"det"`, they are larger than 1 for phylogenies,
  and grow with the number of species; with `"none"`, they are the mean
  diagonal of the matrices as given.

- s2r.ci:

  Bayesian credible interval for random effects variances for non-nested
  random effects. This is set to NULL if `bayes = FALSE`

- s2n.ci:

  Bayesian credible interval for random effects variances for nested
  random effects. This is set to NULL if `bayes = FALSE`

- s2resid.ci:

  Bayesian credible interval for linear mixed models, the residual
  variance. This is set to NULL if `bayes = FALSE`

- logLik:

  the log-likelihood, restricted (`REML = TRUE`) or not
  (`REML = FALSE`). For gaussian models with `REML = TRUE`, it is the
  restricted log-likelihood of `lmer()`, `glmmTMB()` and
  [`nlme::lme()`](https://rdrr.io/pkg/nlme/man/lme.html) (the likelihood
  integrated over the fixed effects); versions of phyr before 1.5.0
  added \\\log\|X'X\|/2\\ to it. For binomial and poisson models fitted
  with `method = "PQL"`, it is an approximation from the gaussian model
  of the working response; with `method = "Laplace"`, it is the Laplace
  approximation of the (restricted) marginal log-likelihood, the same as
  that of `glmer()` and `glmmTMB()`. If `bayes = TRUE`, this is the
  marginal log-likelihood of INLA

- AIC:

  the AIC calculated with `logLik` (`bayes = FALSE`)

- BIC:

  the BIC calculated with `logLik` (`bayes = FALSE`)

- df:

  the number of parameters (fixed effects, variances and dispersion
  parameters) for `AIC` and `BIC` (`bayes = FALSE`, with the sparse code
  or `method = "Laplace"`)

- method:

  for the families other than gaussian with `bayes = FALSE`, the
  approximation of the likelihood, `"PQL"` or `"Laplace"` (see the
  argument `method`)

- DIC:

  for Bayesian PGLMM, this is the Deviance Information Criterion metric
  of model fit. This is set to NULL if `bayes = FALSE`.

- WAIC:

  for Bayesian PGLMM, the Watanabe-Akaike information criterion (with
  `calc.WAIC = TRUE`). This is set to NULL if `bayes = FALSE`.

- REML:

  whether or not REML is used (`TRUE` or `FALSE`; `NULL` if
  `bayes = TRUE`).

- bayes:

  whether or not a Bayesian model was fit.

- standardize_cov:

  the standardization of the covariance matrices: `"diag"`, `"det"` or
  `"none"` (`TRUE` and `FALSE` given as `"det"` and `"none"`).

- marginal.summ:

  The specified summary statistic used to summarize the Bayesian
  marginal distributions. Only present if `bayes = TRUE`

- s2.init:

  the initial values of the variances that were used (given by
  `s2.init`, or the defaults; with `bayes = TRUE`, those of INLA, e.g.
  from `ML.init`)

- B.init:

  the initial values of the fixed effects that were used

- Y:

  the response (dependent) variable returned in matrix form

- size:

  the number of trials of each observation for the binomial families
  (binomial, beta-binomial and zero-inflated binomial; it is one for
  binary data). This is `NULL` or one for the other families, and for
  models with `bayes = TRUE` unless the numbers of trials are given
  (`cbind(successes, failures)` or `weights`).

- prior.weights:

  the prior weights (`weights`), or `NULL`

- offset:

  the offset of the linear predictor (from
  [`offset()`](https://rdrr.io/r/stats/offset.html) terms of the
  formula), or `NULL`

- X:

  the predictor (independent) variables returned in matrix form
  (including 1s in the first column)

- H:

  the residuals. For linear mixed models, this does not account for
  random terms, i.e. it is similar to
  `Y - predict(merMod, re.form = NA)` for models fitted with lme4. To
  get residuals after accounting for both fixed and random terms, use
  [`residuals()`](https://rdrr.io/r/stats/residuals.html). For the
  generalized linear mixed model, these are the same on the scale of the
  linear predictor (e.g. logit for binomial models): the working
  response at the estimates of the random effects minus the fixed part
  of the linear predictor. With `bayes = TRUE`, the response minus the
  fitted values (their posterior summaries, with the random effects), as
  proportions for binomial data.

- mu:

  predicted mean values for the generalized linear mixed model (i.e.,
  similar to `fitted(merMod)`). Set to NULL for linear mixed models, for
  which we can use
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html).

- nested, Zt, St:

  for the dense code (`sparse = FALSE`, `bayes = FALSE`), the matrices
  of the nested terms, the design matrix of the random effects, and the
  diagonal matrix that maps the variances of the random effects onto it;
  empty or `NULL` with the sparse code and `method = "Laplace"`, and
  with `bayes = TRUE` (`nested` then says which random terms are nested)

- convcode:

  the convergence code of the optimizer
  ([`optim`](https://rdrr.io/r/stats/optim.html),
  [`nlminb()`](https://rdrr.io/r/stats/nlminb.html) or `nloptr`; 0 for
  success). This is set to NULL if `bayes = TRUE`

- niter:

  the number of iterations or evaluations of the likelihood of the
  optimizer. This is set to NULL if `bayes = TRUE`

- sparse:

  for the sparse code and `method = "Laplace"`, what the methods (e.g.
  [`ranef()`](https://daijiang.github.io/phyr/reference/ranef.md),
  [`confint()`](https://rdrr.io/r/stats/confint.html),
  [`predict()`](https://rdrr.io/r/stats/predict.html)) need of the fit:
  the factorization, the estimates of the random effects, and the terms

- bayes_sparse:

  for `bayes = TRUE` with the sparse code, the method of `sparse_method`
  and the posterior summaries of the latent field (`latent`: the
  internal nodes of the phylogenies, or the rates of the branches with
  `"flow"`)

- inla.model:

  Model object fit by underlying `inla` function. Only returned if
  `bayes = TRUE`

## Details

For Gaussian data, `pglmm` analyzes the phylogenetic linear mixed model

\$\$Y = \beta_0 + \beta_1x + b_0 + b_1x + \epsilon\$\$ \$\$b_0 ~
Gaussian(0, \sigma_0^2I\_{sp})\$\$ \$\$b_1 ~ Gaussian(0,
\sigma_1^2V\_{sp})\$\$ \$\$\epsilon ~ Gaussian(0,\sigma^2)\$\$

where \\\beta_0\\ and \\\beta_1\\ are fixed effects, and \\V\_{sp}\\ is
a variance-covariance matrix derived from a phylogeny (typically under
the assumption of Brownian motion evolution). Here, the variation in the
mean (intercept) for each species is given by the random effect \\b_0\\
that is assumed to be independent among species. Variation in species'
responses to predictor variable \\x\\ is given by a random effect
\\b_1\\ that is assumed to depend on the phylogenetic relatedness among
species given by \\V\_{sp}\\; if species are closely related, their
specific responses to \\x\\ will be similar. In the formula, a
phylogenetic term such as `(X|sp__)` adds both the phylogenetic term and
its non-phylogenetic partner (here, a slope independent among species,
`(X|sp)`), so this model, with that extra term, would be specified as

`z <- pglmm(Y ~ X + (1|sp) + (X|sp__), data = data, family = "gaussian", cov_ranef = list(sp = phy))`

(the more usual model of community data has a phylogenetic intercept
too, `Y ~ X + (1|sp__) + (X|sp__)`). The model above, exactly, can be
given with `random.effects`:

`re.1 <- list(1, sp = dat$sp, covar = diag(nspp))`

`re.2 <- list(dat$X, sp = dat$sp, covar = Vsp)`

`z <- pglmm(Y ~ X, data = data, family = "gaussian", random.effects = list(re.1, re.2))`

**Standardization of the covariance matrices.** The covariance matrix
\\V\\ of each term with a phylogeny or a covariance matrix in
`cov_ranef` (\\n \times n\\, for its \\n\\ levels) is standardized
before fitting, as set by `standardize_cov`:

- `"diag"` (the default):

  \\V\_{\rm std} = V / \overline{\rm diag}(V)\\, so that the variance of
  an average level is one. For an ultrametric phylogeny, \\V\_{\rm
  std}\\ is its correlation matrix, `ape::vcv(tree, corr = TRUE)`, the
  matrix usually given to `glmmTMB`, `brms` or `MCMCglmm`.

- `"det"`:

  \\V\\ is divided by its largest element, then by \\\det(V)^{1/n}\\, so
  that \\\det(V\_{\rm std}) = 1\\ (Ives and Helmus 2011, and the `pez`
  package; the default of phyr before 1.9.7, `standardize_cov = TRUE`).
  The first step removes the scale of the branch lengths; the second
  makes the scale depend on the number of levels: the mean diagonal of
  \\V\_{\rm std}\\ grows roughly in proportion to it (for random trees,
  about 4 with 20 species and in the hundreds with a few thousand
  species).

- `"none"`:

  \\V\\ as given (a phylogeny gives `ape::vcv(tree)`, on the scale of
  its branch lengths).

With `repulsion = TRUE`, the covariance matrix of a phylogenetic
variable of a nested term is the inverse of \\V\_{\rm std}\\; with
`"diag"`, this inverse is standardized again to a mean diagonal of one
(with `"det"`, it already has a determinant of one).

**Extracting the variances of random terms.** Two things are easy to get
wrong when the estimated variances are reported, or compared with those
of other software (e.g. `glmmTMB`, `MCMCglmm`, `brms`) or with the
values used to simulate data:

1.  **Use `s2r`, `s2n` and `s2resid` (or
    [`VarCorr()`](https://daijiang.github.io/phyr/reference/VarCorr.md)),
    not `ss^2`.** For gaussian models fitted with `bayes = FALSE`, `ss`
    holds the standard deviations of the random terms *relative to the
    residual standard deviation* (`s2r = s2resid * ss^2`), so `ss^2` is
    not a variance; it is too large by a factor of `1 / s2resid` (see
    `ss` in Value).

2.  **The variance of a term with a covariance matrix is on the scale of
    the standardized matrix.** The model is fitted as \\\sigma^2 V\_{\rm
    std}\\, so `s2r` and `s2n` are relative to \\V\_{\rm std}\\. With
    the default `standardize_cov = "diag"`, this is the variance of an
    average level: the variances of `1|sp__` and `1|sp` are on the same
    scale, and comparable with those of software given a phylogenetic
    correlation matrix. With `"det"` or `"none"`, they are not: multiply
    the variance of each term by the mean diagonal of its standardized
    matrix, which the fitted model returns as `scale_factors` (1 for
    terms without a covariance matrix and for the residual, and for
    terms with one under `"diag"`):
    `fit$s2r * fit$scale_factors[names(fit$s2r)]` and
    `fit$s2n * fit$scale_factors[names(fit$s2n)]`. Do this before
    comparing the variances of different terms (e.g. to calculate the
    proportion of the variance among species that is phylogenetic) or
    comparing them with other software.

The estimates of fixed effects, the likelihood, and the group-level
estimates of
[`ranef()`](https://daijiang.github.io/phyr/reference/ranef.md) do not
depend on the standardization.

The fixed part of the formula is that of
[`lm()`](https://rdrr.io/r/stats/lm.html) (factors, interactions and
functions of the predictors, coded by
[`model.matrix()`](https://rdrr.io/r/stats/model.matrix.html)). Although
mathematically this is not required, centering and scaling continuous
predictors (e.g. to mean 0 and variance 1) often makes the fit more
robust and the coefficients easier to interpret, and covariates of
random slopes should be centered (see `formula`).

For binary generalized linear mixed models (`family = 'binomial'`), the
function estimates parameters for the model of the form, for example,

\$\$y = \beta_0 + \beta_1x + b_0 + b_1x\$\$ \$\$Y ~
Bernoulli(logit^{-1}(y))\$\$ \$\$b_0 ~ Gaussian(0,
\sigma_0^2I\_{sp})\$\$ \$\$b_1 ~ Gaussian(0, \sigma_1^2V\_{sp})\$\$

where \\\beta_0\\ and \\\beta_1\\ are fixed effects, and \\V\_{sp}\\ is
a variance-covariance matrix derived from a phylogeny (typically under
the assumption of Brownian motion evolution).

`z <- pglmm(Y ~ X + (1|sp) + (X|sp__), data = data, family = "binomial", cov_ranef = list(sp = phy))`

The other families (argument `family`) have the same linear predictor,
with their own link function and distribution of the response.

## Speed

Models with `bayes = FALSE` spend most of their time in linear algebra
(BLAS and LAPACK), so the BLAS library that R uses matters a lot for
large data sets. The reference BLAS that R uses by default on some
systems is much slower than optimized ones. On a Mac, R comes with a
version that uses Apple's Accelerate (see 'Which BLAS is used and how
can it be changed?' in the R for macOS FAQ,
<https://cran.r-project.org/bin/macosx/RMacOSX-FAQ.html>, and the
section about BLAS in the manual 'R Installation and Administration').
`pglmm()` shows a message once per session when a model with at least
1000 observations is fitted on a Mac with the reference BLAS; use
`options(phyr.blas.hint = FALSE)` to turn it off.
`extSoftVersion()["BLAS"]` shows the BLAS library that R uses.

For large models with a phylogeny (at least 2000 observations or 300
tips) fitted with `sparse = FALSE`, `pglmm()` shows a message once per
session suggesting `sparse = TRUE`; use
`options(phyr.sparse.hint = FALSE)` to turn it off.

When a covariance matrix in `cov_ranef` (or in `random.effects`) is that
of a phylogeny, `pglmm()` recovers the phylogeny and uses its sparse
precision matrix, and shows a message once per session suggesting to
give the phylogeny instead; for other covariance matrices (with at least
100 levels in `random.effects`), it shows a message once per session
that their dense inverse is slow. Use
`options(phyr.matrix.hint = FALSE)` to turn them off.

When the variance of a random term is estimated at (or very close to)
zero, `pglmm()` shows a message, as
[`lme4::lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html) does: see
[`pglmm_is_singular()`](https://daijiang.github.io/phyr/reference/pglmm_is_singular.md);
use `options(phyr.boundary.message = FALSE)` to turn it off.

## Phylogenetic and non-phylogenetic terms

A phylogenetic term such as `(1 | sp__)` fits two terms, `1|sp__`, with
the phylogenetic covariance matrix, and `1|sp`, independent among
species; a random slope `(x | sp__)` likewise fits `x|sp__` and `x|sp`.
The variation among species is thus split between a part that follows
the phylogeny (Brownian motion) and a part specific to each species
(e.g. local adaptation, plasticity or measurement differences), and the
data decide which is more important: either variance can be estimated as
zero. Fitting the phylogenetic term alone (as with a single `propto()`
term in glmmTMB) assumes that all the differences among species follow
the phylogeny: the species-specific variation is then forced into the
phylogenetic variance (or the residuals), which can distort it and the
standard errors of the fixed effects. The ratio of the phylogenetic
variance to the sum of the two (with `standardize_cov = "det"` or
`"none"`, both multiplied by their `scale_factors`) is a measure of
phylogenetic signal, as Pagel's lambda (see the examples of
[`VarCorr()`](https://daijiang.github.io/phyr/reference/VarCorr.md)).

The two terms are nearly confounded, and with few species or few rows
per species, the data may not separate them well, even when their sum is
well estimated.
[confint()](https://daijiang.github.io/phyr/reference/confint.communityPGLMM.md)
gives profile likelihood intervals of the two variances, which are then
both wide, and
[`pglmm_profile_LRT()`](https://daijiang.github.io/phyr/reference/pglmm-profile-LRT.md)
tests whether a term is needed (its p-value is halved, as a variance of
zero is at the boundary of its range). The likelihood can also have a
local optimum with both variances positive and a better one with one of
them at zero, which the default optimizer of `sparse = TRUE` and
`method = "Laplace"` checks (see `sparse`). The one case where the
non-phylogenetic term cannot be estimated is comparative data, with one
row per species (next section).

## Comparative data

A phylogenetic term such as `(1 | sp__)` also adds the non-phylogenetic
term `(1 | sp)`. With comparative data (one row per species), that term
is confounded with the residual variance (or with the observation-level
term `1|obs`); use
[`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md),
which fits the model with the phylogenetic term only. `pglmm()` shows a
message once per session when each level of the grouping variable of a
(non-nested) phylogenetic term has only one row; use
`options(phyr.compare.hint = FALSE)` to turn it off.

## References

Li, D., R. Dinnage, L. A. Nell, M. R. Helmus and A. R. Ives. 2020. phyr:
An R package for phylogenetic species-distribution modelling in
ecological communities. Methods in Ecology and Evolution 11:1455-1463.
[doi:10.1111/2041-210X.13471](https://doi.org/10.1111/2041-210X.13471)

Ives, A. R. and M. R. Helmus. 2011. Generalized linear mixed models for
phylogenetic analyses of community structure. Ecological Monographs
81:511-525.

Ives A. R. 2018. Mixed and phylogenetic models: a conceptual
introduction to correlated data. https://leanpub.com/correlateddata.

Rafferty, N. E., and A. R. Ives. 2013. Phylogenetic trait-based analyses
of ecological networks. Ecology 94:2321-2333.

Simpson, Daniel, et al. 2017. Penalising model component complexity: A
principled, practical approach to constructing priors. Statistical
science 32(1): 1-28.

Li, D., Ives, A. R., & Waller, D. M. 2017. Can functional traits account
for phylogenetic signal in community composition? New Phytologist,
214(2), 607-618.

Li, D. and A. R. Ives. 2017. The statistical need to include phylogeny
in trait-based analyses of community composition. Methods in Ecology and
Evolution 8:1192-1199.
[doi:10.1111/2041-210X.12767](https://doi.org/10.1111/2041-210X.12767)

## Author

Anthony R. Ives, Daijiang Li, Russell Dinnage

## Examples

``` r
## Structure of examples:
# First, a (brief) description of model types, and how they are specified
# - these are *not* to be run 'as-is'; they show how models should be organised
# Second, a run-through of how to simulate, and then analyse, data
# - these *are* to be run 'as-is'; they show how to format and work with data

# \donttest{
#############################################
### Brief summary of models and their use ###
#############################################
## Model structures from Ives & Helmus (2011)
if (FALSE) {
  # dat = data set for regression (note: must have a column "sp" and a column "site")
  # phy = phylogeny of class "phylo"
  # repulsion = to test phylogenetic repulsion or not

  # Model 1 (Eq. 1)
  z <- pglmm(freq ~ sp + (1 | site) + (1 | sp__@site),
    data = dat, family = "binomial",
    cov_ranef = list(sp = phy), REML = TRUE, verbose = TRUE, s2.init = .1
  )

  # Model 2 (Eq. 2)
  z <- pglmm(freq ~ sp + X + (1 | site) + (X | sp__),
    data = dat, family = "binomial",
    cov_ranef = list(sp = phy), REML = TRUE, verbose = TRUE, s2.init = .1
  )

  # Model 3 (Eq. 3)
  z <- pglmm(freq ~ sp * X + (1 | site) + (1 | sp__@site),
    data = dat, family = "binomial",
    cov_ranef = list(sp = phy), REML = TRUE, verbose = TRUE, s2.init = .1
  )

  ## Model structure from Rafferty & Ives (2013) (Eq. 3)
  # dat = data set
  # phyPol = phylogeny for pollinators (pol)
  # phyPlt = phylogeny for plants (plt)

  z <- pglmm(
    freq ~ pol * X + (1 | pol__) + (1 | plt__) + (1 | pol__@plt) +
      (1 | pol@plt__) + (1 | pol__@plt__),
    data = dat, family = "binomial",
    cov_ranef = list(pol = phyPol, plt = phyPlt),
    REML = TRUE, verbose = TRUE, s2.init = .1
  )
}

#####################################################
### Detailed analysis showing covariance matrices ###
#####################################################

# This is the example from section 4.3 in Ives, A. R. (2018) Mixed
# and phylogenetic models: a conceptual introduction to correlated data.

library(ape)

# Investigating covariance matrices for different types of model structure
nspp <- 6
nsite <- 4

# Simulate a phylogeny that has a lot of phylogenetic signal (power = 1.3)
phy <- compute.brlen(rtree(n = nspp), method = "Grafen", power = 1.3)

# Simulate species means
sd.sp <- 1
mean.sp <- rTraitCont(phy, model = "BM", sigma = sd.sp^2)

# Replicate values of mean.sp over sites
Y.sp <- rep(mean.sp, times = nsite)

# Simulate site means
sd.site <- 1
mean.site <- rnorm(nsite, sd = sd.site)

# Replicate values of mean.site over sp
Y.site <- rep(mean.site, each = nspp)

# Compute a covariance matrix for phylogenetic attraction
sd.attract <- 1
Vphy <- vcv(phy)

# Standardize the phylogenetic covariance matrix to have determinant = 1.
# (For an explanation of this standardization, see subsection 4.3.1 in Ives (2018))
Vphy <- Vphy / (det(Vphy)^(1 / nspp))

# Construct the overall covariance matrix for phylogenetic attraction.
# (For an explanation of Kronecker products, see subsection 4.3.1 in the book)
V <- kronecker(diag(nrow = nsite, ncol = nsite), Vphy)
# (a draw from the multivariate normal distribution with covariance matrix
# sd.attract^2 * V, from its Cholesky decomposition)
Y.attract <- array(t(chol(sd.attract^2 * V)) %*% rnorm(nrow(V)))

# Simulate residual errors
sd.e <- 1
Y.e <- rnorm(nspp * nsite, sd = sd.e)

# Construct the dataset
d <- data.frame(
  sp = rep(phy$tip.label, times = nsite),
  site = rep(1:nsite, each = nspp)
)

# Simulate abundance data
d$Y <- Y.sp + Y.site + Y.attract + Y.e

# Analyze the model
pglmm(Y ~ 1 + (1 | sp__) + (1 | site) + (1 | sp__@site), data = d, cov_ranef = list(sp = phy))
#> boundary (singular) fit: the variances of 1|sp__, 1|site are (close to) zero; see ?pglmm_is_singular
#> Linear mixed model fit by restricted maximum likelihood
#> 
#> Formula: Y ~ 1 + (1 | sp__) + (1 | site) + (1 | sp__@site)
#> 
#> logLik    AIC    BIC 
#> -47.12 106.25 113.31 
#> 
#> Random effects:
#>             Variance Std.Dev
#> 1|sp          0.1487  0.3856
#> 1|sp__        0.0000  0.0000
#> 1|site        0.0000  0.0000
#> 1|sp__@site   3.4002  1.8440
#> residual      0.8657  0.9305
#> 
#> Number of observations: 24; groups: sp, 6; site, 4
#> 
#> Fixed effects:
#>                Value Std.Error Zscore Pvalue
#> (Intercept) -0.17353   0.63569 -0.273 0.7849
#> 

# Display random effects: the function `pglmm_plot_ranef()` does what
# the name implies. You can set `show.image = TRUE` and `show.sim.image = TRUE`
# to see the matrices and simulations.
re <- pglmm_plot_ranef(Y ~ 1 + (1 | sp__) + (1 | site) + (1 | sp__@site),
  data = d,
  cov_ranef = list(sp = phy), show.image = FALSE,
  show.sim.image = FALSE
)

#################################################
### Example of a bipartite phylogenetic model ###
#################################################

# Investigating covariance matrices for different types of model structure
nspp <- 20
nsite <- 15

# Simulate a phylogeny that has a lot of phylogenetic signal (power = 1.3)
phy.sp <- compute.brlen(rtree(n = nspp), method = "Grafen", power = 1.3)
phy.site <- compute.brlen(rtree(n = nsite), method = "Grafen", power = 1.3)

# Simulate species means
mean.sp <- rTraitCont(phy.sp, model = "BM", sigma = 1)

# Replicate values of mean.sp over sites
Y.sp <- rep(mean.sp, times = nsite)

# Simulate site means
mean.site <- rTraitCont(phy.site, model = "BM", sigma = 1)

# Replicate values of mean.site over sp
Y.site <- rep(mean.site, each = nspp)

# Generate covariance matrix for phylogenetic attraction among species
sd.sp.attract <- 1
Vphy.sp <- vcv(phy.sp)
Vphy.sp <- Vphy.sp / (det(Vphy.sp)^(1 / nspp))
V.sp <- kronecker(diag(nrow = nsite, ncol = nsite), Vphy.sp)
Y.sp.attract <- array(t(chol(sd.sp.attract^2 * V.sp)) %*% rnorm(nrow(V.sp)))

# Generate covariance matrix for phylogenetic attraction among sites
sd.site.attract <- 1
Vphy.site <- vcv(phy.site)
Vphy.site <- Vphy.site/(det(Vphy.site)^(1/nsite))
V.site <- kronecker(Vphy.site, diag(nrow = nspp, ncol = nspp))
Y.site.attract <- array(t(chol(sd.site.attract^2 * V.site)) %*% rnorm(nrow(V.site)))

# Generate covariance matrix for phylogenetic attraction of species:site interaction
sd.sp.site.attract <- 1
V.sp.site <- kronecker(Vphy.site, Vphy.sp)
Y.sp.site.attract <- array(t(chol(sd.sp.site.attract^2 * V.sp.site)) %*% rnorm(nrow(V.sp.site)))

# Simulate residual error
sd.e <- 0.5
Y.e <- rnorm(nspp*nsite, sd = sd.e)

# Construct the dataset
d <- data.frame(sp = rep(phy.sp$tip.label, times = nsite),
                site = rep(phy.site$tip.label, each = nspp))

# Simulate abundance data
d$Y <- Y.sp + Y.site + Y.sp.attract + Y.site.attract + Y.sp.site.attract + Y.e

# Plot random effects covariance matrices and then add phylogenies
# Note that, if show.image and show.sim are not specified, pglmm_plot_ranef() shows
# the covariance matrices if nspp * nsite < 200 and shows simulations
# if nspp * nsite > 100. The images need the packages gridExtra and latticeExtra.
if (requireNamespace("gridExtra", quietly = TRUE) &&
    requireNamespace("latticeExtra", quietly = TRUE)) {
  re <- pglmm_plot_ranef(Y ~ 1 + (1|sp__) + (1|site__) + (1|sp__@site) +
                      (1|sp@site__) + (1|sp__@site__),
                      data=d, cov_ranef = list(sp = phy.sp, site = phy.site))
}


# This flips the phylogeny to match to covariance matrices
rot.phy.site <- phy.site
for(i in (nsite+1):(nsite+Nnode(phy.site)))
   rot.phy.site <- rotate(rot.phy.site, node = i)

plot(phy.sp, main = "Species", direction = "upward")

plot(rot.phy.site, main = "Site")


# Analyze the simulated data, and test the term (1|sp__@site__), the
# phylogenetic attraction between species and sites (related species are
# more abundant at related sites), with a likelihood ratio test: fit the
# model without the term (mod.r) and with it (mod.f), from the default
# starting values.

mod.r <- pglmm(Y ~ 1 + (1|sp__) + (1|site__) + (1|sp__@site) + (1|sp@site__),
               data = d, cov_ranef = list(sp = phy.sp, site = phy.site))
#> boundary (singular) fit: the variances of 1|sp, 1|site are (close to) zero; see ?pglmm_is_singular
mod.f <- pglmm(Y ~ 1 + (1|sp__) + (1|site__) + (1|sp__@site) + (1|sp@site__) +
               (1|sp__@site__),
               data = d, cov_ranef = list(sp = phy.sp, site = phy.site))
#> boundary (singular) fit: the variance of 1|sp is (close to) zero; see ?pglmm_is_singular
mod.f
#> Linear mixed model fit by restricted maximum likelihood
#> 
#> Formula: Y ~ 1 + (1 | sp__) + (1 | site__) + (1 | sp__@site) + (1 | sp@site__) + (1 | sp__@site__)
#> 
#> logLik    AIC    BIC 
#> -702.1 1422.3 1455.6 
#> 
#> Random effects:
#>               Variance Std.Dev
#> 1|sp           0.00000  0.0000
#> 1|sp__        14.11690  3.7572
#> 1|site         0.73528  0.8575
#> 1|site__       6.29296  2.5086
#> 1|sp__@site    7.86762  2.8049
#> 1|sp@site__    5.16314  2.2723
#> 1|sp__@site__ 26.88733  5.1853
#> residual       0.03877  0.1969
#> 
#> Number of observations: 300; groups: sp, 20; site, 15
#> 
#> Fixed effects:
#>               Value Std.Error Zscore Pvalue
#> (Intercept) 0.14844   3.03855 0.0489  0.961
#> 

# anova() compares the two fits (REML fits with the same fixed effects). Its
# chi-square p-value with 1 df is conservative, since the variance tested is
# 0 under the null hypothesis, at the boundary of its range.
anova(mod.r, mod.f)
#> mod.r: Y ~ 1 + (1 | sp__) + (1 | site__) + (1 | sp__@site) + (1 | sp@site__)
#> mod.f: Y ~ 1 + (1 | sp__) + (1 | site__) + (1 | sp__@site) + (1 | sp@site__) + (1 | sp__@site__)
#> 
#>       npar    AIC    BIC  logLik deviance Chisq Df Pr(>Chisq)    
#> mod.r    8 1465.3 1494.9 -724.63   1449.3                        
#> mod.f    9 1422.3 1455.6 -702.13   1404.3    45  1  1.971e-11 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

# pglmm_profile_LRT() tests the term in the full model: it fits the model
# with the variance of the term at 0, starting from the other estimates of
# mod.f, and halves the p-value for the boundary. pglmm_boot_LRT(mod.f, mod.r)
# gives a parametric bootstrap p-value instead.
pglmm_profile_LRT(mod.f, re.number = which(names(mod.f$ss) == "1|sp__@site__"))
#> $LR
#> [1] 43.30076
#> 
#> $df
#> [1] 1
#> 
#> $Pr
#> [1] 2.347004e-11
#> 
#> $method
#> [1] "profile"
#> 

# s2.init gives starting values of the variances, e.g. the estimates of a
# related fit. For gaussian models, they are the variances of the random
# terms relative to the residual variance, i.e. mod.f$ss^2 (its last element,
# the residual variance, is not used). Here, the fit by maximum likelihood
# starts from the estimates by REML.
mod.f.ml <- pglmm(Y ~ 1 + (1|sp__) + (1|site__) + (1|sp__@site) + (1|sp@site__) +
                  (1|sp__@site__),
                  data = d, cov_ranef = list(sp = phy.sp, site = phy.site),
                  REML = FALSE, s2.init = mod.f$ss^2)
#> boundary (singular) fit: the variance of 1|sp is (close to) zero; see ?pglmm_is_singular
mod.f.ml$logLik
#> [1] -704.1306
# }
```
