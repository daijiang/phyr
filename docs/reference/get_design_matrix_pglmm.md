# Design matrices of a model

The response, the design matrix of the fixed effects and those of the
random terms, for the dense code of
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md)
(gaussian, binomial and poisson models).

## Usage

``` r
get_design_matrix(formula, data, random.effects, na.action = NULL)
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

- na.action:

  What to do with missing values, as in
  [`stats::model.frame()`](https://rdrr.io/r/stats/model.frame.html).

## Value

A list of design matrices.

## Examples

``` r
dat <- data.frame(
  site = rep(rownames(comm_a), times = ncol(comm_a)),
  sp = rep(colnames(comm_a), each = nrow(comm_a)),
  freq = unlist(comm_a, use.names = FALSE)
)
phy <- ape::keep.tip(phylotree, unique(dat$sp))
re <- prep_dat_pglmm(freq ~ 1 + (1 | sp__) + (1 | site), dat, cov_ranef = list(sp = phy))
dm <- get_design_matrix(freq ~ 1, dat, re$random.effects)
str(dm, max.level = 1)
#> List of 9
#>  $ St         :Formal class 'dgCMatrix' [package "Matrix"] with 6 slots
#>  $ Zt         :Formal class 'dgCMatrix' [package "Matrix"] with 6 slots
#>  $ X          : num [1:225, 1] 1 1 1 1 1 1 1 1 1 1 ...
#>   ..- attr(*, "dimnames")=List of 2
#>   ..- attr(*, "assign")= int 0
#>  $ Y          : Named int [1:225] 0 3 8 0 0 15 14 0 2 0 ...
#>   ..- attr(*, "names")= chr [1:225] "1" "2" "3" "4" ...
#>  $ nested     : list()
#>  $ q.nonNested: int 3
#>  $ q.Nested   : int 0
#>  $ size       : num [1:225] 1 1 1 1 1 1 1 1 1 1 ...
#>  $ offset     : NULL
```
