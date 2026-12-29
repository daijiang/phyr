# Fitted values for communityPGLMM

Fitted values on the scale of the response, conditional on the estimated
random effects.

## Usage

``` r
# S3 method for class 'communityPGLMM'
fitted(object, ...)
```

## Arguments

- object:

  A fitted model with class communityPGLMM.

- ...:

  Additional arguments passed to
  [`pglmm_predicted_values()`](https://daijiang.github.io/phyr/reference/pglmm-predicted-values.md)
  for gaussian models fitted with `bayes = FALSE` (e.g.
  `gaussian.pred`).

## Value

Fitted values: the means of the response, i.e. mu, the inverse link of
the linear predictor (for binomial models, the probabilities of
success), for the zero-inflated families \\(1 - zi) \mu\\, the mean of
the zero-inflated distribution, and for ordered beta models, the mean of
the response with its values of 0 and 1.

## Examples

``` r
# community data: presence or absence of each species at each site
dat <- data.frame(
  site = rep(rownames(comm_a), times = ncol(comm_a)),
  sp = rep(colnames(comm_a), each = nrow(comm_a)),
  freq = unlist(comm_a, use.names = FALSE)
)
dat$pa <- as.numeric(dat$freq > 0)
dat$shade <- envi$shade[match(dat$site, envi$site)]
phy <- ape::keep.tip(phylotree, unique(dat$sp))

# gaussian model: fixed part plus the estimates of random effects
fit <- pglmm(freq ~ shade + (1 | sp__) + (1 | site),
  data = dat, cov_ranef = list(sp = phy)
)
#> boundary (singular) fit: the variances of 1|sp__, 1|site are (close to) zero; see ?pglmm_is_singular
head(fitted(fit))
#>        1        2        3        4        5        6 
#> 2.790252 3.339394 3.652541 2.763022 3.600350 4.290181 

# binomial model: fitted probabilities
fit_pa <- pglmm(pa ~ shade + (1 | sp__) + (1 | site),
  data = dat, family = "binomial", cov_ranef = list(sp = phy)
)
#> boundary (singular) fit: the variances of 1|sp, 1|site are (close to) zero; see ?pglmm_is_singular
head(fitted(fit_pa))
#>         1         2         3         4         5         6 
#> 0.3492404 0.4495317 0.5092081 0.3445242 0.4992341 0.6281549 
```
