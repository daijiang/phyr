# Data with the fitted values and residuals of a pglmm

[`augment()`](https://generics.r-lib.org/reference/augment.html) adds
the fitted values and residuals to the data of a model fitted by
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) or
[`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md),
or the predictions to new data, as
[`broom.mixed::augment()`](https://generics.r-lib.org/reference/augment.html)
for `lme4` and `glmmTMB` models.

## Usage

``` r
# S3 method for class 'communityPGLMM'
augment(
  x,
  data = NULL,
  newdata = NULL,
  type.predict = c("link", "response"),
  type.residuals = NULL,
  se_fit = FALSE,
  ...
)
```

## Arguments

- x:

  A model fitted by
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) or
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md).

- data:

  The data of the fit (one row for each observation used, e.g. to keep
  columns that are not in the model). By default, the variables of the
  model.

- newdata:

  New data to predict, instead of `data`.

- type.predict:

  Scale of `.fitted` and `.fixed`, see `type` of
  [predict()](https://daijiang.github.io/phyr/reference/predict.communityPGLMM.md):
  `"link"` (default, as `broom.mixed`) or `"response"`.

- type.residuals:

  Type of `.resid`, see
  [residuals()](https://daijiang.github.io/phyr/reference/residuals.communityPGLMM.md)
  (by default, its default).

- se_fit:

  Add the standard errors of `.fitted` (`.se.fit`)?

- ...:

  Other arguments of
  [predict()](https://daijiang.github.io/phyr/reference/predict.communityPGLMM.md)
  for `newdata`, e.g. `re.form` and `allow.new.levels`.

## Value

A data frame: the data with the columns `.fitted` (with the random
effects), `.se.fit` (with `se_fit = TRUE`), and for the data of the fit,
`.resid` and `.fixed` (the fitted values without the random effects).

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
head(augment(fit))
#>   freq shade          sp  site  .fitted     .resid    .fixed
#> 1    0  20.9 Acer_rubrum s3293 2.790252 -2.7902525 0.2832163
#> 2    3  45.1 Acer_rubrum s3294 3.339394 -0.3393941 0.8323579
#> 3    8  58.9 Acer_rubrum s3295 3.652541  4.3474590 1.1455048
#> 4    0  19.7 Acer_rubrum s3296 2.763022 -2.7630223 0.2559861
#> 5    0  56.6 Acer_rubrum s3297 3.600350 -3.6003499 1.0933136
#> 6   15  87.0 Acer_rubrum s3299 4.290181 10.7098193 1.7831444
```
