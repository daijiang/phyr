# Tidy and glance methods for cor_phylo

Methods of the generics
[`tidy()`](https://generics.r-lib.org/reference/tidy.html) and
[`glance()`](https://generics.r-lib.org/reference/glance.html) (package
generics, used by broom) for the results of
[`cor_phylo()`](https://daijiang.github.io/phyr/reference/cor_phylo.md),
to get them as data frames.

## Usage

``` r
# S3 method for class 'cor_phylo'
tidy(
  x,
  component = c("coefficients", "signal", "correlations"),
  conf.int = FALSE,
  conf.level = 0.95,
  ...
)

# S3 method for class 'cor_phylo'
glance(x, ...)
```

## Arguments

- x:

  An object of class "cor_phylo", from
  [`cor_phylo()`](https://daijiang.github.io/phyr/reference/cor_phylo.md).

- component:

  The parameters to give, see Details.

- conf.int:

  Whether to add confidence intervals.

- conf.level:

  Their confidence level.

- ...:

  Ignored.

## Value

A data frame.

## Details

[`tidy()`](https://generics.r-lib.org/reference/tidy.html) gives one row
for each parameter of a `component` of the model:

- `"coefficients"`: `term`, `estimate`, `std.error`, `statistic` and
  `p.value`.

- `"signal"`: `term` (the variate) and `estimate`, its phylogenetic
  signal d.

- `"correlations"`: `term1` and `term2` (the pair of variates) and
  `estimate`.

With `conf.int = TRUE`, the columns `conf.low` and `conf.high` have the
bootstrap intervals of
[`boot_ci()`](https://daijiang.github.io/phyr/reference/boot_ci.md) when
the model was fitted with `boot` larger than zero. Without bootstrap,
only the coefficients have intervals, from their standard errors.

[`glance()`](https://generics.r-lib.org/reference/glance.html) gives one
row: `logLik`, `AIC`, `BIC`, `converged`, `iterations`, and the numbers
of bootstrap replicates (`boot`) and of those that did not converge
(`boot.failed`), which are left out of the intervals.

## Examples

``` r
set.seed(1)
phy <- ape::rcoal(30, tip.label = paste0("t", 1:30))
d <- data.frame(species = phy$tip.label, a = rnorm(30), b = rnorm(30))
fit <- cor_phylo(~ a + b, ~ species, phy, data = d)
tidy(fit, conf.int = TRUE)
#>   term    estimate std.error  statistic   p.value   conf.low conf.high
#> 1  a_0  0.09732423 0.1860653  0.5230648 0.6009292 -0.2673571 0.4620056
#> 2  b_0 -0.14080023 0.1734355 -0.8118303 0.4168890 -0.4807276 0.1991272
tidy(fit, component = "correlations")
#>   term1 term2    estimate
#> 1     a     b -0.05096519
glance(fit)
#>      logLik      AIC      BIC converged iterations boot boot.failed
#> 1 -81.40994 176.8199 186.6283      TRUE         67    0           0
```
