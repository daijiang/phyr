# Print summary information of fitted model

Print summary information of fitted model

## Usage

``` r
# S3 method for class 'pglmm_compare'
print(x, digits = max(3, getOption("digits") - 3), ...)
```

## Arguments

- x:

  A fitted pglmm_compare.

- digits:

  Minimal number of significant digits for printing, as in
  [`print.default`](https://rdrr.io/r/base/print.default.html).

- ...:

  Additional arguments, currently ignored.

## Value

`x`, invisibly.

## Examples

``` r
phy <- ape::rcoal(50, tip.label = paste0("t", 1:50))
d <- data.frame(x = rnorm(50), row.names = phy$tip.label)
d$y <- 0.5 * d$x + ape::rTraitCont(phy)
fit <- pglmm_compare(y ~ x, data = d, phy = phy)
print(fit, digits = 3)
#> Linear mixed model fit by restricted maximum likelihood
#> 
#> Formula: y ~ x
#> 
#> logLik    AIC    BIC 
#>    109   -209   -202 
#> 
#> Phylogenetic random effects variance (s2):
#>          Variance  Std.Dev
#> s2       2.91e-02 1.71e-01
#> residual 1.63e-10 1.28e-05
#> 
#> Number of species: 50
#> 
#> Test of phylogenetic signal (H0: s2 = 0, likelihood ratio test):
#>       LR       df       Pr 
#> 1.76e+02 1.00e+00 1.59e-40 
#> 
#> Fixed effects:
#>               Value Std.Error Zscore Pvalue    
#> (Intercept) 0.06828   0.10918   0.63   0.53    
#> x           0.50048   0.00157 319.12 <2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
```
