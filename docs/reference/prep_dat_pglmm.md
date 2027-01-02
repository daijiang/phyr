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

  A random intercept and a random slope are correlated when they are
  written in one term, `(1 + x|g)`, as in `lme4`, and independent in
  two, `(1|g) + (0 + x|g)`. `(1 + x|g__)` estimates two correlations, of
  the phylogenetic and of the non-phylogenetic intercepts and slopes;
  see the section "Correlated intercepts and slopes". Terms with several
  covariates, `(x1 + x2|g)`, are not available; use
  `(0 + x1|g) + (0 + x2|g)`, or `(x1 + x2||g)`.

  **Warning: `(x|g)` is not the same as in `lme4` and `glmmTMB`.** In
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md),
  `(x|g)` is the random slope alone, the same as `(0 + x|g)`; in these
  packages, it also has a random intercept and its correlation with the
  slope, as `(1 + x|g)`. Write `(0 + x|g)` or `(1 + x|g)`, which have
  the same meaning in all of them. The printed formulas and the names of
  the terms of a fit have the short form, e.g. `x|g` for `(0 + x|g)`.

  With the independent random intercept and slope of
  `(1|g) + (0 + x|g)`, the model depends on where `x` is zero: the
  variance among the levels of `g` is that of the intercept plus \\x^2\\
  times that of the slope. With a 0/1 covariate (e.g. a control and a
  treatment), the levels then vary more in the treatment than in the
  control by construction. Center continuous covariates of random slopes
  (e.g. `x - mean(x)`) and code two-level factors as -1/+1 (equal
  variance in both groups) unless zero is a meaningful reference.
  Covariates of random slopes must be numeric columns of `data`.

  Non-linear effects of a covariate are fixed effects such as
  `poly(x, 2)` or `splines::ns(x, 3)` (a natural spline); the smooth
  terms `s(x)` of mgcv are not available.

  Nested random slopes, e.g. `(0 + x|sp@site)` and `(0 + x|sp__@site)`,
  are only available with `bayes = TRUE`.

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
  matrix assuming Brownian motion evolution. (The pruned tree starts at
  the most recent common ancestor of the species in the data. A
  covariance matrix is used as given: that of a larger tree also has the
  branch from the root of that tree to this ancestor, which can change
  the log-likelihood slightly.) `pglmm` then standardizes all covariance
  matrices as set by `standardize_cov` (by default, to a mean diagonal
  of one), and the estimated variances of these terms are on the scale
  of the standardized matrices (see "Standardization of the covariance
  matrices" in the Details of
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md)).
  Group variables will be converted to factors and all covariance
  matrices will be rearranged so that rows and columns are in the same
  order as the levels of their corresponding group variables. An element
  can also be a mesh of the locations of the sites
  ([`pglmm_mesh()`](https://daijiang.github.io/phyr/reference/pglmm_mesh.md)),
  for a spatial term, or the times of the levels
  ([`pglmm_ar1()`](https://daijiang.github.io/phyr/reference/pglmm_ar1.md)),
  for an AR1 temporal term, whose parameters (range, rho) are estimated
  with the variance of the term.

- repulsion:

  When there are nested random terms specified, `repulsion = FALSE`
  tests for phylogenetic underdispersion while `repulsion = TRUE` tests
  for overdispersion. This argument is a logical vector of length either
  1 or \>1. If its length is 1, it applies to the phylogenies of species
  only (the variable before `@`, e.g. `sp` in `sp__@site` and
  `sp__@site__`): their covariance matrices are either inverted
  (overdispersion) or not, while the phylogenies of sites (after `@`)
  are never inverted (a message says when this leaves a term, such as
  `(1 | site@sp__)`, without repulsion). This follows Ives and Helmus
  (2011, Appendix A), where repulsion arises from competition among
  closely related species. If it has more than one element, then you can
  select which covariance matrix in the nested terms to be inverted.
  Make sure to get the length right: for all the terms with `@`, count
  the number of "\_\_" to determine the length of repulsion. For
  example, `sp__@site` and `sp@site__` will each require one element of
  `repulsion`, while `sp__@site__` will take two elements (repulsion for
  sp and repulsion for site). Therefore, if your nested terms are
  `(1|sp__@site) + (1|sp@site__) + (1|sp__@site__)`, then you should set
  the repulsion to be something like `c(TRUE, FALSE, TRUE, TRUE)`
  (length of 4).

- prep.re.effects:

  Whether to prepare random effects for users.

- family:

  Either "gaussian" for a Linear Mixed Model, or "binomial", "poisson",
  "nbinomial", "Gamma", "betabinomial", "beta", "ordbeta", "ordinal",
  "tweedie", "hurdle.Gamma", "zeroinflated.poisson",
  "zeroinflated.nbinomial" or "zeroinflated.binomial" for Generalized
  Linear Mixed Models (see
  [pglmm-families](https://daijiang.github.io/phyr/reference/pglmm-families.md)).
  "family" should be specified as a character string (i.e., quoted), or
  as a family object (e.g. `binomial(link = "cloglog")`). The family
  objects and names of glmmTMB for these families are also accepted
  (glmmTMB is not needed: they are matched by their names and links):
  `nbinom2()` or `"nbinom2"` for `"nbinomial"`, `beta_family()` or
  `"beta_family"` for `"beta"`, `betabinomial()`, `ordbeta()`,
  `tweedie()`, `"ziGamma"` for `"hurdle.Gamma"`, and
  `Gamma(link = "log")` for `"Gamma"` (whose link is the log); links
  other than those of the families of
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
  accounts for overdispersion). The same holds for the zero-inflated
  poisson and binomial families: without `1|obs`, overdispersion of the
  counts that are not extra zeros is taken for zero inflation, and the
  standard errors are too small. See
  [pglmm-families](https://daijiang.github.io/phyr/reference/pglmm-families.md)
  for the parameters, links and likelihoods of each family.

- add.obs.re:

  Whether to add an observation-level random term `1|obs` for poisson
  models and binomial models with more than one trial, zero-inflated or
  not (not for binary data, nor for the other families, whose dispersion
  parameter accounts for overdispersion). Normally it would be a good
  idea to add this to account for overdispersion, so `add.obs.re = TRUE`
  by default. It is not added when a nested term without phylogeny
  already has one level per observation, e.g. `(1 | sp@site)` with one
  observation for each species and site (it is then the
  observation-level term); a nested term with a phylogeny, e.g.
  `(1 | sp__@site)`, does not add `(1 | sp@site)`, so `1|obs` is added.
  (In zero-inflated models with `bayes = FALSE`, leave such a term out
  of the formula: `1|obs` is the same term, estimated more accurately,
  see `method`.) Such an observation-level nested term cannot be
  estimated with gaussian data (it is confounded with the residual
  variance) and binary data: with `bayes = FALSE`, it is dropped from
  the model, with a warning and a message; for the families with a
  dispersion parameter (e.g. negative binomial, Gamma, beta), it
  overlaps that parameter, with a warning.

- bayes:

  Whether to fit the model with the package `INLA` (`TRUE`), or to
  estimate the parameters by (restricted) maximum likelihood (`FALSE`,
  the default). Both fit the same models, for all the families, and give
  similar estimates; `bayes = FALSE` is faster, and `bayes = TRUE` gives
  posterior distributions. See
  [pglmm-bayes](https://daijiang.github.io/phyr/reference/pglmm-bayes.md)
  for when to use each, the priors and the other options.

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
  a determinant of one (as Ives and Helmus 2011 and the `pez` package);
  `"none"`, as given (a phylogeny on the scale of its branch lengths).
  `TRUE` and `FALSE` are `"det"` and `"none"`. The likelihood, the fixed
  effects, the random effects of
  [`ranef()`](https://daijiang.github.io/phyr/reference/ranef.md) and
  the predictions do not depend on this choice; only the scale of the
  variances of the terms with covariance matrices (and of their
  `s2.init` with `sparse = FALSE`) does. Not used when `random.effects`
  is given.

## Value

A list with updated formula, random.effects, and updated cov_ranef.

## Examples

``` r
dat <- data.frame(
  site = rep(rownames(comm_a), times = ncol(comm_a)),
  sp = rep(colnames(comm_a), each = nrow(comm_a)),
  freq = unlist(comm_a, use.names = FALSE)
)
phy <- ape::keep.tip(phylotree, unique(dat$sp))
re <- prep_dat_pglmm(freq ~ 1 + (1 | sp__) + (1 | site), dat, cov_ranef = list(sp = phy))
names(re$random.effects)
#> [1] "1|sp"   "1|sp__" "1|site"
# the list can be extended, then given to pglmm(random.effects = )
fit <- pglmm(freq ~ 1, data = dat, random.effects = re$random.effects)
#> The covariance matrix in random.effects[[2]] is that of a phylogeny: pglmm() recovered the phylogeny and uses its sparse precision matrix. If you have the phylogeny, give it instead (e.g. cov_ranef = list(sp = tree)): this gives the same model, without the conversion. This message is shown once per session; set options(phyr.matrix.hint = FALSE) to turn it off.
#> boundary (singular) fit: the variance of 1|sp__ is (close to) zero; see ?pglmm_is_singular
fit
#> Linear mixed model fit by maximum likelihood
#> 
#> Formula: freq ~ 1
#> 
#> logLik    AIC    BIC 
#> -468.0  946.1  963.1 
#> 
#> Random effects:
#>          Variance Std.Dev
#> 1|sp       0.7438  0.8624
#> 1|sp__     0.0000  0.0000
#> 1|site     0.1304  0.3611
#> residual   3.3016  1.8170
#> 
#> Number of observations: 225
#> 
#> Fixed effects:
#>              Value Std.Error Zscore  Pvalue   
#> (Intercept) 0.8222    0.2701  3.044 0.00233 **
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
```
