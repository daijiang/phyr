# Extracting the Model Frame from a communityPGLMM Model object

Extracting the Model Frame from a communityPGLMM Model object

## Usage

``` r
# S3 method for class 'communityPGLMM'
model.frame(formula, ...)
```

## Arguments

- formula:

  a model [`formula`](https://rdrr.io/r/stats/formula.html) or
  [`terms`](https://rdrr.io/r/stats/terms.html) object or an R object.

- ...:

  for `model.frame` methods, a mix of further arguments such as `data`,
  `na.action`, `subset` to pass to the default method. Any additional
  arguments (such as `offset` and `weights` or other named arguments)
  which reach the default method are used to create further columns in
  the model frame, with parenthesised names such as `"(offset)"`.

  For `get_all_vars`, further named columns to include in the model
  frame.

## Value

A data frame with the variables of the fixed-effects formula.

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
head(model.frame(fit))
#>   freq shade
#> 1    0  20.9
#> 2    3  45.1
#> 3    8  58.9
#> 4    0  19.7
#> 5    0  56.6
#> 6   15  87.0
```
