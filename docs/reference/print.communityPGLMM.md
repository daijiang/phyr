# Print summary information of fitted model

Print summary information of fitted model

## Usage

``` r
# S3 method for class 'communityPGLMM'
print(x, digits = max(3, getOption("digits") - 3), ...)
```

## Arguments

- x:

  A fitted communityPGLMM model.

- digits:

  Minimal number of significant digits for printing, as in
  [`print.default`](https://rdrr.io/r/base/print.default.html).

- ...:

  Additional arguments, currently ignored.

## Value

`x`, invisibly.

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
print(fit, digits = 3)
#> Linear mixed model fit by maximum likelihood
#> 
#> Formula: freq ~ shade + (1 | sp__) + (1 | site)
#> 
#> logLik    AIC    BIC 
#>   -463    939    959 
#> 
#> Random effects:
#>          Variance Std.Dev
#> 1|sp        0.739    0.86
#> 1|sp__      0.000    0.00
#> 1|site      0.000    0.00
#> residual    3.260    1.81
#> 
#> Number of observations: 225; groups: sp, 15; site, 15
#> (maximum likelihood underestimates variances with few levels (sp, 15):
#>  use REML = TRUE if they are of interest)
#> 
#> Fixed effects:
#>                Value Std.Error Zscore  Pvalue    
#> (Intercept) -0.19104   0.39234  -0.49 0.62631    
#> shade        0.02269   0.00673   3.37 0.00074 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
```
