# Prepare data for `pglmm`

This function is mainly used within `pglmm` but can also be used
independently to prepare a list of random effects, which then can be
updated by users for more complex models.

## Usage

``` r
prep_dat_pglmm(
  formula,
  data,
  cov_ranef = NULL,
  repulsion = FALSE,
  prep.re.effects = TRUE,
  family = "gaussian",
  add.obs.re = TRUE,
  bayes = FALSE,
  bayes_nested_matrix_as_list = FALSE,
  standardize_cov = c("diag", "det", "none")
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
  covariance matrices" in the Details of
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md)).
  Group variables will be converted to factors and all covariance
  matrices will be rearranged so that rows and columns are in the same
  order as the levels of their corresponding group variables.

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

- prep.re.effects:

  Whether to prepare random effects for users.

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
  is the log); links other than those of the families of
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md), the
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

- bayes_nested_matrix_as_list:

  For `bayes = TRUE` and `sparse = FALSE`, prepare the nested terms as a
  list of length 4 as the old way? Ignored with the sparse code (the
  default); only used to reproduce results of the earlier dense code.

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

## Value

A list with updated formula, random.effects, and updated cov_ranef.
