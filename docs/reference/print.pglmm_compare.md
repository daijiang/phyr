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
#> Linear mixed model fit by maximum likelihood
#> 
#> Formula: y ~ x
#> 
#> logLik    AIC    BIC 
#>    105   -202   -194 
#> 
#> Phylogenetic random effects variance (s2):
#>          Variance  Std.Dev
#> s2       8.50e-03 9.22e-02
#> residual 1.64e-09 4.05e-05
#> 
#> Number of species: 50
#> (maximum likelihood underestimates variances with few levels (species, 50):
#>  use REML = TRUE if they are of interest)
#> 
#> Test of phylogenetic signal (H0: s2 = 0, likelihood ratio test):
#>       LR       df       Pr 
#> 1.03e+02 1.00e+00 1.49e-24 
#> 
#> Fixed effects:
#>                Value Std.Error Zscore Pvalue    
#> (Intercept) -0.03202   0.04555   -0.7   0.48    
#> x            0.50201   0.00304  165.2 <2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
```
