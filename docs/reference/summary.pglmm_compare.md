# Summary information of fitted pglmm_compare model

Summary information of fitted pglmm_compare model

## Usage

``` r
# S3 method for class 'pglmm_compare'
summary(object, digits = max(3, getOption("digits") - 3), ...)

# S3 method for class 'summary.pglmm_compare'
print(x, digits = x$digits, ...)
```

## Arguments

- object:

  A fitted model with class pglmm_compare.

- digits:

  Minimal number of significant digits for printing, as in
  [`print.default`](https://rdrr.io/r/base/print.default.html).

- ...:

  Additional arguments, currently ignored.

- x:

  Output of [`summary()`](https://rdrr.io/r/base/summary.html).

## Value

An object of class `summary.pglmm_compare`, printed by its
[`print()`](https://rdrr.io/r/base/print.html) method: a list with the
fitted model (`fit`), the table of the fixed effects (`coefficients`)
and `digits`.

## Examples

``` r
phy <- ape::rcoal(50, tip.label = paste0("t", 1:50))
d <- data.frame(x = rnorm(50), row.names = phy$tip.label)
d$y <- 0.5 * d$x + ape::rTraitCont(phy)
fit <- pglmm_compare(y ~ x, data = d, phy = phy)
summary(fit)
#> Linear mixed model fit by restricted maximum likelihood
#> 
#> Formula: y ~ x
#> 
#>  logLik     AIC     BIC 
#>   99.33 -190.66 -183.01 
#> 
#> Phylogenetic random effects variance (s2):
#>           Variance   Std.Dev
#> s2       2.620e-02 1.619e-01
#> residual 1.782e-10 1.335e-05
#> 
#> Number of species: 50
#> 
#> Test of phylogenetic signal (H0: s2 = 0, likelihood ratio test):
#>        LR        df        Pr 
#> 2.215e+02 1.000e+00 2.155e-50 
#> 
#> Fixed effects:
#>                 Value Std.Error  Zscore Pvalue    
#> (Intercept) 0.0478108 0.1001658   0.477  0.633    
#> x           0.5005408 0.0007459 671.070 <2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
```
