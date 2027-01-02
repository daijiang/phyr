# Visualize random terms of communityPGLMMs

Plot variance-cov matrix of random terms; also it is optional to
simulate and visualize data based on these var-cov matrices. The input
can be a communityPGLMM model (by setting argument `x`). If no model has
been fitted, you can also specify data, formula, and family, etc.
without actually fitting the model, which will save time.

## Usage

``` r
pglmm_plot_ranef(
  formula = NULL,
  data = NULL,
  family = "gaussian",
  sp.var = "sp",
  site.var = "site",
  tree = NULL,
  tree_site = NULL,
  repulsion = FALSE,
  x = NULL,
  show.image = TRUE,
  show.sim.image = FALSE,
  random.effects = NULL,
  add.tree.sp = TRUE,
  add.tree.site = FALSE,
  cov_ranef = NULL,
  tree.panel.space = 0.5,
  title.space = 5,
  tree.size = 3,
  ...
)

pglmm_plot_re(
  formula = NULL,
  data = NULL,
  family = "gaussian",
  sp.var = "sp",
  site.var = "site",
  tree = NULL,
  tree_site = NULL,
  repulsion = FALSE,
  x = NULL,
  show.image = TRUE,
  show.sim.image = FALSE,
  random.effects = NULL,
  add.tree.sp = TRUE,
  add.tree.site = FALSE,
  cov_ranef = NULL,
  tree.panel.space = 0.5,
  title.space = 5,
  tree.size = 3,
  ...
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

- sp.var, site.var:

  The names of the variables of the species (y-axis of the image) and of
  the sites (x-axis). By default `"sp"` and `"site"`, or if the data do
  not have these columns, the grouping variables of the random terms: of
  `(1 | species__@plot)`, `species` and `plot`.

- tree, tree_site:

  Defunct: give the phylogenies in `cov_ranef`, e.g.
  `cov_ranef = list(sp = tree, site = tree_site)`.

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

- x:

  A fitted model with class communityPGLMM (it can also be given as the
  first argument).

- show.image:

  Whether to show the images of random effects.

- show.sim.image:

  Whether to show the images of simulated site by sp matrix. This can be
  useful to see how the phylogenetic information were included.

- random.effects:

  Optional pre-built list of random effects. If `NULL` (the default),
  the function
  [`prep_dat_pglmm`](https://daijiang.github.io/phyr/reference/prep_dat_pglmm.md)
  will prepare the random effects for you from the information in
  `formula`, `data`, and `cov_ranef`. `random.effects` allows a list of
  pre-generated random terms, for covariance matrices that a formula
  cannot describe (for autocorrelation in space and time, terms of the
  formula with
  [`pglmm_mesh()`](https://daijiang.github.io/phyr/reference/pglmm_mesh.md)
  and
  [`pglmm_ar1()`](https://daijiang.github.io/phyr/reference/pglmm_ar1.md)
  in `cov_ranef` are easier, and estimate the range and `rho`). In
  preparing `random.effects`, make sure that the orders of rows and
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
  `sparse` in
  [`pglmm_control()`](https://daijiang.github.io/phyr/reference/pglmm_control.md)),
  with the inverses of these matrices, which must be positive definite;
  in `list(V)`, rows of `V` that are identical (e.g. replicated
  observations of the same species at the same site) are merged into one
  level, and if `V` is still singular, the dense code is used
  (`sparse = NULL`, not with `method = "Laplace"`). Binomial and poisson
  models with `random.effects` are fitted with the Laplace approximation
  by default; no observation-level term is added, as `random.effects`
  gives all the random terms.

- add.tree.sp:

  Whether to add a phylogeny of species at the top of the simulated site
  by sp matrix plot, default is TRUE. Needs the package latticeExtra;
  ignored when no image is shown (`show.image = FALSE` and
  `show.sim.image = FALSE`).

- add.tree.site:

  Whether to add a phylogeny of sites at the right of the simulated site
  by sp matrix plot, default is FALSE. As `add.tree.sp`.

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

- tree.panel.space:

  The number of lines between the phylogeny and the matrix plot, if
  add.tree is TRUE.

- title.space:

  The number of lines between the title and the matrix plot, if add.tree
  is TRUE.

- tree.size:

  The height of the phylogeny to be plotted (number of lines), if
  add.tree is TRUE.

- ...:

  Additional arguments for
  [`Matrix::image()`](https://rdrr.io/r/graphics/image.html) or
  [`lattice::levelplot()`](https://rdrr.io/pkg/lattice/man/levelplot.html).
  Common ones are:

  - `useAbs` whether to use absolute values of the matrix; if no
    negative values, this will be set to TRUE if not specified. When
    `useAbs = TRUE` the color scheme will be black-white, otherwise, it
    will be red/blue.

  - `colorkey` whether to draw the scale legend at the right side of
    each plot?

## Value

A list, returned invisibly, with the covariance matrices and simulated
site by species matrices. Individual plots are saved as `plt_re_list`
and `plt_sim_list`. If `show.image` or `show.sim.image` is TRUE, the
corresponding final plot (`plt_re_all_in_one` or `plt_sim_all_in_one`)
can be saved as external file using
[`ggplot2::ggsave`](https://ggplot2.tidyverse.org/reference/ggsave.html)
as it is a grid object.

## Examples

``` r
dat <- data.frame(
  site = rep(rownames(comm_a), times = ncol(comm_a)),
  sp = rep(colnames(comm_a), each = nrow(comm_a)),
  freq = unlist(comm_a, use.names = FALSE)
)
phy <- ape::keep.tip(phylotree, unique(dat$sp))
# the covariance matrices of the random terms, as images
if (requireNamespace("gridExtra", quietly = TRUE)) {
  pglmm_plot_ranef(freq ~ 1 + (1 | sp__) + (1 | site) + (1 | sp__@site),
    data = dat, cov_ranef = list(sp = phy), show.image = TRUE, show.sim.image = FALSE)
}
```
