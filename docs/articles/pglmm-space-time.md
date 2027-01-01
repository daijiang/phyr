# Phylogenetic, spatial and temporal models with pglmm()

Observations of species at sites and in years are rarely independent:
related species respond alike, nearby sites share conditions that were
not measured, and so do successive years.
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) has
random terms for the three, which can be in the same model. This
vignette goes through the spatial, the temporal and the space-time
terms, then fits [one model with all of them](#combined). The
phylogenetic terms, families, tests and other tools that apply to all
the models are in the vignette [Usage of
pglmm()](https://daijiang.github.io/phyr/articles/pglmm.md).

``` r

library(phyr)
```

The spatial and temporal terms are new in phyr 1.9.9 and
**experimental**: we compared their fits with those of sdmTMB and
glmmTMB, but their defaults (e.g. of the mesh) and arguments may still
change.

## The terms

A name with two underscores, such as `sp__`, `site__` or `year__`, has a
covariance structure given in `cov_ranef`: a phylogeny for species, a
mesh over the locations for sites, an AR1 process for years. As with
phylogenies, `(1 | site__)` and `(1 | year__)` also include the
independent effects `1|site` and `1|year`.

| Term | `cov_ranef` | What it is for |
|----|----|----|
| `(1 | sp__)`, `(0 + x | sp__)` | `sp = tree` | related species have similar means, or responses to `x` |
| `(1 | site__)` | `site = pglmm_mesh()` | nearby sites are alike, for all the species |
| `(1 | site__)` | `site = pglmm_ar1(~ km, ...)` | the same, for sites along a line |
| `(1 | year__)` | `year = pglmm_ar1()` | successive years are alike, for all the species and sites |
| `(1 | sp@site__)` | `site` | each species has its own spatial distribution |
| `(1 | sp__@site__)` | `sp`, `site` | the same, and related species have similar distributions |
| `(1 | sp__@site)` | `sp` | related species are found at the same sites (sites are independent) |
| `(1 | sp@year__)` | `year` | each species has its own changes over time |
| `(1 | sp__@year__)` | `sp`, `year` | the same, and related species change in similar ways |
| `(1 | site__@year__)` | `site`, `year` | a spatial pattern that changes over the years |

There are no terms of three variables (species, sites and years). The
data are in the long format, one row per observation, and need not have
all the combinations.

## Spatial terms (`pglmm_mesh()`)

Sites close to each other are often more alike than distant ones, beyond
what the covariates explain. A spatial term treats the sites as a
phylogenetic term treats the species: `(1 | site__)` with
`cov_ranef = list(site = pglmm_mesh(...))` fits `1|site__`, a Gaussian
field over space with a Matern covariance (smoothness 1), and `1|site`,
independent among sites. The variance and the range of the field (the
distance at which the correlation is about 0.13) are estimated. The
field is that of the SPDE approach ([Lindgren et
al. 2011](https://doi.org/10.1111/j.1467-9868.2011.00777.x), the model
of INLA and sdmTMB):
[`pglmm_mesh()`](https://daijiang.github.io/phyr/reference/pglmm_mesh.md)
builds a triangular mesh over the locations of the sites (with the
fmesher package), over which the precision matrix of the field is
sparse, so that models with thousands of sites stay fast. Each site has
one location.

The data below have 20 species at 100 sites, with a spatial field of
range about 3 in a 10 x 10 square:

``` r

set.seed(2)
nsp2 <- 20
nsite2 <- 100
phy2 <- ape::rcoal(nsp2, tip.label = paste0("sp", 1:nsp2))
sites <- data.frame(site = paste0("s", 1:nsite2), X = runif(nsite2, 0, 10), Y = runif(nsite2, 0, 10))
d2 <- merge(expand.grid(sp = phy2$tip.label, site = sites$site, stringsAsFactors = FALSE), sites)
d2$x <- rnorm(nrow(d2))
V_site <- exp(-as.matrix(dist(sites[, c("X", "Y")])) / 1.5)
surface <- as.vector(t(chol(V_site)) %*% rnorm(nsite2))[match(d2$site, sites$site)]
u_sp <- rnorm(nsp2, sd = 0.5)[match(d2$sp, phy2$tip.label)]
d2$y <- 0.3 * d2$x + surface + u_sp + rnorm(nrow(d2))
d2$count <- rpois(nrow(d2), exp(-0.5 + 0.3 * d2$x + surface + u_sp))
```

The mesh takes the locations from the data (`~ X + Y`, one location per
level of `group`); `plot(mesh)` shows it. A model can have phylogenetic
and spatial terms together:

``` r

mesh <- pglmm_mesh(~ X + Y, data = d2, group = "site")
mesh
#> Mesh of 100 sites with 635 nodes; range estimated (shared by its terms)
fit_sp <- pglmm(y ~ x + (1 | sp__) + (1 | site__), data = d2, cov_ranef = list(sp = phy2, site = mesh))
summary(fit_sp)
#> Linear mixed model fit by maximum likelihood
#> 
#> Formula: y ~ x + (1 | sp__) + (1 | site__)
#> 
#> logLik    AIC    BIC 
#>  -2990   5996   6040 
#> 
#> Random effects:
#>          Variance Std.Dev
#> 1|sp      0.26845  0.5181
#> 1|sp__    0.11096  0.3331
#> 1|site    0.08464  0.2909
#> 1|site__  0.72088  0.8490
#> residual  1.00578  1.0029
#> 
#> Range of the spatial terms (estimated):
#>          Range
#> 1|site__ 3.317
#> 
#> Number of observations: 2000; groups: sp, 20; site, 100
#> (maximum likelihood underestimates variances with few levels (sp, 20):
#>  use REML = TRUE if they are of interest)
#> 
#> Fixed effects:
#>               Value Std.Error Zscore Pvalue    
#> (Intercept) 0.24367   0.38271  0.637  0.524    
#> x           0.27768   0.02295 12.098 <2e-16 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

[`ranef()`](https://daijiang.github.io/phyr/reference/ranef.md) gives
the values of the field at the sites, and
[`predict()`](https://rdrr.io/r/stats/predict.html) those at new sites
from their locations (the columns of the formula of
[`pglmm_mesh()`](https://daijiang.github.io/phyr/reference/pglmm_mesh.md);
the non-spatial term `1|site` of a new site is zero with
`allow.new.levels = TRUE`).
[`confint()`](https://rdrr.io/r/stats/confint.html) gives profile
likelihood intervals of the variance and of the range:

``` r

head(ranef(fit_sp)[["1|site__"]])
#>   site   estimate
#> 1   s1 -0.7156847
#> 2  s10 -0.9377788
#> 3 s100 -0.1922904
#> 4  s11 -0.1175263
#> 5  s12 -0.9362634
#> 6  s13  0.7077234
new_sites <- data.frame(sp = "sp1", site = c("a", "b"), X = c(2, 8), Y = c(2, 8), x = 0)
predict(fit_sp, newdata = new_sites, allow.new.levels = TRUE)
#>       Y_hat
#> 1 0.4119659
#> 2 0.4105136
confint(fit_sp, parm = c("1|site__", "1|site__:range"))
#>                    2.5 %   97.5 %
#> 1|site__       0.4022139 1.700126
#> 1|site__:range 2.0614301 6.485282
```

The other families are fitted by the Laplace approximation
(`method = "Laplace"`, the default), with the same estimates and
standard errors as sdmTMB:

``` r

fit_sp_pois <- pglmm(count ~ x + (1 | sp__) + (1 | site__), data = d2, family = "poisson",
                     cov_ranef = list(sp = phy2, site = mesh))
#> We add an observation-level random term '1|obs' for poisson and binomial data.
#> boundary (singular) fit: the variance of 1|obs is (close to) zero. 1|obs, the term that pglmm() adds for overdispersion, at zero means that the data have none (add.obs.re = FALSE leaves it out); see ?pglmm_is_singular
summary(fit_sp_pois)
#> Generalized linear mixed model for poisson data fit by Laplace approximation (maximum likelihood)
#> 
#> Formula: count ~ x + (1 | sp__) + (1 | site__)
#> 
#> logLik    AIC    BIC 
#>  -2289   4594   4639 
#> 
#> Random effects:
#>          Variance Std.Dev
#> 1|sp      0.25085  0.5009
#> 1|sp__    0.07852  0.2802
#> 1|site    0.10971  0.3312
#> 1|site__  0.56580  0.7522
#> 1|obs     0.00000  0.0000
#> (1|obs: observation-level term for overdispersion, added by add.obs.re = TRUE)
#> 
#> Range of the spatial terms (estimated):
#>          Range
#> 1|site__  3.19
#> 
#> Number of observations: 2000; groups: sp, 20; site, 100
#> (maximum likelihood underestimates variances with few levels (sp, 20):
#>  use REML = TRUE if they are of interest)
#> 
#> Fixed effects:
#>                Value Std.Error Zscore Pvalue    
#> (Intercept) -0.29646   0.33983 -0.872  0.383    
#> x            0.29960   0.02172 13.793 <2e-16 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

With the same mesh, the log-likelihoods are those of sdmTMB (gaussian,
poisson and binomial models, ML and REML, to 1e-6 or better) and the
estimates agree to 5 or 6 digits, with fits faster than those of sdmTMB.
Some options:

- The range can be fixed instead of estimated, with
  `pglmm_mesh(range = )`, e.g. when the data hardly estimate it
  ([`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) warns
  when the estimate is at its bound) or to compare a few ranges by their
  log-likelihood.
- The default mesh has edges of about a fifteenth of the diameter of the
  sites (the diagonal of the rectangle around them; `max.edge`); they
  should be shorter than about a fifth of the range. A coarser mesh is
  faster, a finer one more accurate for short ranges.
- Nested terms give each species its own field: `(1 | sp@site__)`
  independent fields with the same variance and range, and
  `(1 | sp__@site__)` fields correlated among species by the phylogeny.
  Their time grows with the number of species times the number of nodes
  of the mesh. Random slopes such as `(0 + x | site__)` give an effect
  of `x` that varies smoothly in space.
- The spatial terms of a mesh (e.g. `(1 | site__)` and
  `(1 | sp__@site__)`) share one range by default, with their own
  variances, as `share_range` of sdmTMB: the likelihood ratio test of
  the variance of `(1 | sp__@site__)` (phylogenetic signal in the
  spatial distributions of the species) then adds no other parameter. In
  simulations with 20 species at 50 sites, it rejected 6.5 to 7% of the
  null data sets at the 5% level, as the same test without space
  (`(1 | sp__@site)`);
  [`pglmm_boot_LRT()`](https://daijiang.github.io/phyr/reference/pglmm_boot_LRT.md)
  gives an exact level. With `pglmm_mesh(share_range = FALSE)`, each
  term has its own range, and the test rejected 12%, since the range of
  the nested term exists only under the alternative. With
  `bayes = TRUE`, each spatial term has its own range (INLA cannot share
  one).
- `method = "PQL"` and known sampling variances (`samp_var`) are not
  available with spatial terms yet.

With `bayes = TRUE`, the spatial term is the SPDE model of INLA, with
penalized complexity priors on its standard deviation (that of the other
terms) and on its range (`prior.range` of
[`pglmm_mesh()`](https://daijiang.github.io/phyr/reference/pglmm_mesh.md),
by default P(range \< a twentieth of the diameter of the sites) = 0.05,
a weak prior towards smooth fields).
[`summary()`](https://rdrr.io/r/base/summary.html) and
[`confint()`](https://rdrr.io/r/stats/confint.html) give the posterior
of the range with the variances, and
[`ranef()`](https://daijiang.github.io/phyr/reference/ranef.md),
[`predict()`](https://rdrr.io/r/stats/predict.html) and
[`simulate()`](https://rdrr.io/r/stats/simulate.html) work as with
`bayes = FALSE`. Nested terms with a phylogeny (`(1 | sp__@site__)`) are
not available with `bayes = TRUE` yet; `(1 | sp@site__)` is.

``` r

fit_sp_b <- pglmm(count ~ x + (1 | sp__) + (1 | site__), data = d2, family = "poisson",
                  cov_ranef = list(sp = phy2, site = mesh), bayes = TRUE)
summary(fit_sp_b)
confint(fit_sp_b, parm = c("1|site__", "1|site__:range"), level = 0.9)
```

### Longitudes and latitudes

The coordinates of a mesh should be distances, e.g. in km. A degree of
longitude is shorter than a degree of latitude away from the equator (79
and 111 km at 45 degrees), so project longitudes and latitudes first,
e.g. to the UTM zone of the sites (here 16N, EPSG code 32616):

``` r

points <- sf::st_as_sf(d, coords = c("long", "lat"), crs = 4326)
d[c("X", "Y")] <- sf::st_coordinates(sf::st_transform(points, 32616)) / 1000 # km
```

### Sites along a line

For sites on a transect, a coast, a river without branches, or a
gradient of elevation or depth, no mesh is needed:
[`pglmm_ar1()`](https://daijiang.github.io/phyr/reference/pglmm_ar1.md),
made for times (see the next section), takes their positions instead.
The correlation between two sites is `rho^distance`, the exponential
covariance `exp(-distance / scale)` with `scale = -1 / log(rho)`:

``` r

set.seed(7)
transect <- data.frame(site = paste0("s", 1:60), km = sort(runif(60, 0, 100)))
d6 <- merge(expand.grid(site = transect$site, sp = paste0("sp", 1:8), stringsAsFactors = FALSE), transect)
along <- t(chol(exp(-as.matrix(dist(transect$km)) / 15))) %*% rnorm(60) # scale: 15 km
d6$x <- rnorm(nrow(d6))
d6$y <- 0.3 * d6$x + along[match(d6$site, transect$site)] + rnorm(nrow(d6))
fit_line <- pglmm(y ~ x + (1 | sp) + (1 | site__), data = d6,
                  cov_ranef = list(site = pglmm_ar1(~ km, data = d6, group = "site")))
#> boundary (singular) fit: the variance of 1|sp is (close to) zero; see ?pglmm_is_singular
rho <- fit_line$spatial$rho
c(rho = rho[[1]], scale = -1 / log(rho[[1]]))
#>       rho     scale 
#> 0.8922307 8.7695780
-1 / log(confint(fit_line, parm = "1|site__:rho")) # the interval of the scale
#>                 2.5 %   97.5 %
#> 1|site__:rho 3.575589 47.14433
```

One transect of 60 sites says little about the scale, as the wide
interval shows.

### Distances of other kinds

For distances along the branches of a river, or travel times, give a
covariance matrix of the sites. A matrix of distances is not one: it is
zero for a site with itself, and largest for the sites that are the
least alike. Convert it, e.g. with `exp(-D / scale)`. The matrix is
fixed, so choose `scale` by the log-likelihood:

``` r

D <- as.matrix(dist(transect$km))
dimnames(D) <- list(transect$site, transect$site)
scales <- c(2, 5, 10, 15, 20, 40, 80)
logliks <- sapply(scales, function(scale) {
  logLik(pglmm(y ~ x + (1 | sp) + (1 | site__), data = d6, cov_ranef = list(site = exp(-D / scale))))
})
#> The covariance matrix cov_ranef$site is not that of a phylogeny (to numerical precision), so pglmm() uses its dense inverse, which is slow with many levels. If it comes from a phylogeny (e.g. with transformed branch lengths), give the phylogeny instead (e.g. cov_ranef = list(sp = tree)), which is much faster. This message is shown once per session; set options(phyr.matrix.hint = FALSE) to turn it off.
#> boundary (singular) fit: the variance of 1|sp is (close to) zero; see ?pglmm_is_singular
#> boundary (singular) fit: the variance of 1|sp is (close to) zero; see ?pglmm_is_singular
#> boundary (singular) fit: the variance of 1|sp is (close to) zero; see ?pglmm_is_singular
#> boundary (singular) fit: the variance of 1|sp is (close to) zero; see ?pglmm_is_singular
#> boundary (singular) fit: the variance of 1|sp is (close to) zero; see ?pglmm_is_singular
#> boundary (singular) fit: the variance of 1|sp is (close to) zero; see ?pglmm_is_singular
#> boundary (singular) fit: the variance of 1|sp is (close to) zero; see ?pglmm_is_singular
rbind(scale = scales, logLik = logliks)
#>             [,1]      [,2]      [,3]      [,4]      [,5]      [,6]      [,7]
#> scale     2.0000    5.0000   10.0000   15.0000   20.0000   40.0000   80.0000
#> logLik -685.0834 -680.3779 -679.7127 -680.0645 -680.4434 -681.3998 -682.1863
```

The standard errors do not include the uncertainty of `scale`, and AIC
does not count it. With such distances, also check that the eigenvalues
of the matrix are positive (`eigen(V)$values`): not all of them give a
valid covariance matrix. For ordinary distances,
[`pglmm_mesh()`](https://daijiang.github.io/phyr/reference/pglmm_mesh.md)
and
[`pglmm_ar1()`](https://daijiang.github.io/phyr/reference/pglmm_ar1.md)
are better, as they estimate the range.

## Temporal terms (`pglmm_ar1()`)

Years (or other times) close to each other are often more alike too.
`(1 | year__)` with `cov_ranef = list(year = pglmm_ar1())` fits
`1|year__`, an AR1 (Ornstein-Uhlenbeck) process over time, with
correlation `rho^|t - t'|` between the effects of two years, and
`1|year`, independent among years; the variance and `rho` are estimated
(or `rho` fixed, `pglmm_ar1(rho = )`). The times are those of the levels
(numbers, e.g. years), or given to
[`pglmm_ar1()`](https://daijiang.github.io/phyr/reference/pglmm_ar1.md)
(a named vector, or a column of the data); they can be unequally spaced,
and `rho` can be negative when the steps are whole numbers. As for
spatial terms, the precision matrix of the process is sparse, and the
log-likelihoods are those of glmmTMB’s `ar1()`.

``` r

set.seed(3)
years <- 1991:2020
d3 <- expand.grid(sp = paste0("sp", 1:10), year = years, stringsAsFactors = FALSE)
v_year <- as.vector(arima.sim(list(ar = 0.7), n = length(years), sd = sqrt(1 - 0.7^2)))
d3$x <- rnorm(nrow(d3))
d3$y <- 0.3 * d3$x + v_year[d3$year - 1990] + rnorm(10, sd = 0.5)[match(d3$sp, paste0("sp", 1:10))] + rnorm(nrow(d3))
fit_ar <- pglmm(y ~ x + (1 | sp) + (1 | year__), data = d3, cov_ranef = list(year = pglmm_ar1()))
summary(fit_ar)
#> Linear mixed model fit by maximum likelihood
#> 
#> Formula: y ~ x + (1 | sp) + (1 | year__)
#> 
#> logLik    AIC    BIC 
#> -459.8  933.6  959.5 
#> 
#> Random effects:
#>          Variance Std.Dev
#> 1|sp      0.31003  0.5568
#> 1|year    0.08248  0.2872
#> 1|year__  0.71148  0.8435
#> residual  0.96262  0.9811
#> 
#> Correlation of the AR1 terms (rho) (estimated):
#>             rho
#> 1|year__ 0.6286
#> 
#> Number of observations: 300; groups: sp, 10; year, 30
#> 
#> Fixed effects:
#>               Value Std.Error Zscore   Pvalue    
#> (Intercept) 0.01088   0.36346  0.030    0.976    
#> x           0.31022   0.05912  5.247 1.55e-07 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
confint(fit_ar, parm = c("1|year__", "1|year__:rho"))
#>                  2.5 %    97.5 %
#> 1|year__     0.1508334 3.2111477
#> 1|year__:rho 0.2227414 0.9703708
```

With 30 years, `rho` and the variance are not well separated: the data
cannot exclude a `rho` near one with a large variance (nearly a random
walk), so that the profile intervals are wide.

Times without data (gaps, or years after the data) can be given to
[`pglmm_ar1()`](https://daijiang.github.io/phyr/reference/pglmm_ar1.md),
e.g. `pglmm_ar1(times = setNames(1991:2025, 1991:2025))`:
[`ranef()`](https://daijiang.github.io/phyr/reference/ranef.md) then
gives the process at all of them, and
[`predict()`](https://rdrr.io/r/stats/predict.html) uses them for new
years. Temporal terms work for the families of spatial terms (gaussian,
and the others with the Laplace approximation), with phylogenetic and
spatial terms in the same model
(e.g. `(1 | sp__) + (1 | site__) + (1 | year__)`), and with
`bayes = TRUE` (INLA’s `ar1` model, for times in whole units).

Each species (or site) can also have its own changes over time:
`(1 | sp@year__)` for independent species, and with a phylogeny,
`(1 | sp__@year__)`, where closely related species change in similar
ways. All the temporal terms of `year` have the same `rho` by default
(`pglmm_ar1(share_rho = FALSE)` for one per term).

``` r

set.seed(4)
tree3 <- ape::rcoal(20, tip.label = paste0("sp", 1:20))
d4 <- expand.grid(sp = tree3$tip.label, year = 2001:2015, stringsAsFactors = FALSE)
# changes over time of the species, similar in related species
change <- t(chol(ape::vcv(tree3, corr = TRUE))) %*% matrix(rnorm(20 * 15), 20) %*%
  chol(0.7^abs(outer(1:15, 1:15, "-")))
d4$x <- rnorm(nrow(d4))
d4$y <- 0.3 * d4$x + change[cbind(match(d4$sp, tree3$tip.label), d4$year - 2000)] + rnorm(nrow(d4), sd = 0.7)
d4 <- d4[runif(nrow(d4)) < 0.6, ] # species are not observed every year
fit_ar2 <- pglmm(y ~ x + (1 | sp__) + (1 | sp__@year__), data = d4,
                 cov_ranef = list(sp = tree3, year = pglmm_ar1()))
summary(fit_ar2)
#> Linear mixed model fit by maximum likelihood
#> 
#> Formula: y ~ x + (1 | sp__) + (1 | sp__@year__)
#> 
#> logLik    AIC    BIC 
#> -221.8  457.6  479.8 
#> 
#> Random effects:
#>               Variance Std.Dev
#> 1|sp           0.02988  0.1729
#> 1|sp__         0.35585  0.5965
#> 1|sp__@year__  1.20843  1.0993
#> residual       0.43203  0.6573
#> 
#> Correlation of the AR1 terms (rho) (estimated):
#>                  rho
#> 1|sp__@year__ 0.7905
#> 
#> Number of observations: 177; groups: sp, 20; year, 15
#> (maximum likelihood underestimates variances with few levels (sp, 20):
#>  use REML = TRUE if they are of interest)
#> 
#> Fixed effects:
#>               Value Std.Error Zscore Pvalue  
#> (Intercept) 0.17472   0.62738  0.278 0.7806  
#> x           0.14131   0.06037  2.341 0.0192 *
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

## Space-time terms

With a mesh for the sites, `(1 | site__@year__)` is a space-time term: a
spatial field that changes over the years, with its variance, range and
`rho` (the AR1 spatiotemporal fields of sdmTMB, with the same
likelihood). The sites can be visited every year, some years only, or
once each.

``` r

set.seed(5)
sites5 <- data.frame(site = paste0("s", 1:60), X = runif(60, 0, 100), Y = runif(60, 0, 100))
d5 <- merge(expand.grid(site = sites5$site, year = 2001:2010), sites5)
field <- t(chol(exp(-as.matrix(dist(sites5[c("X", "Y")])) / 20))) %*% matrix(rnorm(600), 60) %*%
  chol(0.7^abs(outer(1:10, 1:10, "-")))
d5$x <- rnorm(nrow(d5))
d5$y <- 0.3 * d5$x + field[cbind(match(d5$site, sites5$site), d5$year - 2000)] + rnorm(nrow(d5), sd = 0.5)
d5 <- d5[runif(nrow(d5)) < 0.7, ] # sites are not visited every year
fit_st <- pglmm(y ~ x + (1 | site__@year__), data = d5,
                cov_ranef = list(site = pglmm_mesh(~ X + Y, data = d5, group = "site"),
                                 year = pglmm_ar1(times = setNames(2001:2011, 2001:2011))))
summary(fit_st)
#> Linear mixed model fit by maximum likelihood
#> 
#> Formula: y ~ x + (1 | site__@year__)
#> 
#> logLik    AIC    BIC 
#> -524.3 1060.6 1084.8 
#> 
#> Random effects:
#>                 Variance Std.Dev
#> 1|site__@year__   0.8288  0.9104
#> residual          0.2264  0.4758
#> 
#> Range of the spatial terms (estimated):
#>                 Range
#> 1|site__@year__ 25.49
#> 
#> Correlation of the AR1 terms (rho) (estimated):
#>                    rho
#> 1|site__@year__ 0.7182
#> 
#> Number of observations: 419; groups: site, 60; year, 10
#> 
#> Fixed effects:
#>               Value Std.Error Zscore Pvalue    
#> (Intercept) 0.11338   0.16967  0.668  0.504    
#> x           0.39460   0.03686 10.706 <2e-16 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
# the next year, at a new location
predict(fit_st, newdata = data.frame(site = "new", X = 50, Y = 50, year = 2011, x = 0), se.fit = TRUE)
#> $fit
#>         Y_hat
#> 1 -0.08948183
#> 
#> $se.fit
#>         1 
#> 0.7611959
```

## Phylogeny, space and time in one model

This example simulates counts of 25 species at 60 sites over 10 years.
Related species have similar mean abundances, responses to temperature
and spatial distributions; nearby sites and successive years are alike.
Fifty of the sites were sampled in the first nine years, and only 20% of
their combinations of species, site and year were observed:

``` r

set.seed(11)
nsp <- 25
nsite <- 60
tree <- ape::rcoal(nsp, tip.label = paste0("sp", 1:nsp))
sites <- data.frame(site = paste0("s", 1:nsite), X = runif(nsite, 0, 100), Y = runif(nsite, 0, 100))
L_sp <- t(chol(ape::vcv(tree, corr = TRUE)))
L_site <- t(chol(exp(-as.matrix(dist(sites[c("X", "Y")])) / 20)))
sp_mean <- 0.6 * L_sp %*% rnorm(nsp)
sp_slope <- 0.3 + 0.4 * L_sp %*% rnorm(nsp)
site_effect <- 0.6 * L_site %*% rnorm(nsite)
year_effect <- 0.5 * as.vector(arima.sim(list(ar = 0.7), 10, sd = sqrt(1 - 0.7^2)))
distribution <- 0.8 * L_sp %*% matrix(rnorm(nsp * nsite), nsp) %*% t(L_site)

all_cells <- merge(expand.grid(sp = tree$tip.label, site = sites$site, year = 2011:2020,
                               stringsAsFactors = FALSE), sites)
i <- match(all_cells$sp, tree$tip.label)
j <- match(all_cells$site, sites$site)
all_cells$temp <- rnorm(nrow(all_cells))
log_mean <- 0.3 + sp_slope[i] * all_cells$temp + sp_mean[i] + site_effect[j] +
  year_effect[all_cells$year - 2010] + distribution[cbind(i, j)]
all_cells$count <- rpois(nrow(all_cells), exp(log_mean))
sampled <- all_cells$site %in% sites$site[1:50] & all_cells$year < 2020
observed <- sampled & runif(nrow(all_cells)) < 0.2
counts <- all_cells[observed, ]
nrow(counts)
#> [1] 2213
```

### Choosing the terms

Start from the design and the question, not from all the possible terms:

1.  The grouping variables of the design: species, sites and years, here
    with their covariances, and the random slopes of the covariate of
    interest, `(0 + temp | sp__)`. Without the slopes, the standard
    error of the effect of `temp` ignores that species respond
    differently.
2.  Then the interaction that the question is about: do related species
    have similar distributions, `(1 | sp__@site__)`, or similar changes
    over time, `(1 | sp__@year__)`?
3.  Compare the models, and leave out the interactions that the data do
    not support.

``` r

cov <- list(sp = tree,
            site = pglmm_mesh(~ X + Y, data = counts, group = "site"),
            year = pglmm_ar1(times = setNames(2011:2020, 2011:2020))) # with 2020, to predict it
# (0 + temp | sp__): random slopes alone, the same as (temp | sp__) in pglmm()
fit1 <- pglmm(count ~ temp + (1 | sp__) + (0 + temp | sp__) + (1 | site__) + (1 | year__),
              data = counts, family = "poisson", cov_ranef = cov)
#> We add an observation-level random term '1|obs' for poisson and binomial data.
#> boundary (singular) fit: the variances of temp|sp, 1|site are (close to) zero; see ?pglmm_is_singular
fit2 <- update(fit1, . ~ . + (1 | sp__@site__))
#> We add an observation-level random term '1|obs' for poisson and binomial data.
#> boundary (singular) fit: the variance of temp|sp is (close to) zero; see ?pglmm_is_singular
fit3 <- update(fit2, . ~ . + (1 | sp__@year__))
#> We add an observation-level random term '1|obs' for poisson and binomial data.
#> boundary (singular) fit: the variance of temp|sp is (close to) zero; see ?pglmm_is_singular
anova(fit1, fit2, fit3)
#> fit1: count ~ temp + (1 | sp__) + (temp | sp__) + (1 | site__) + (1 | year__)
#> fit2: count ~ temp + (1 | sp__) + (temp | sp__) + (1 | site__) + (1 | year__) + (1 | sp__@site__)
#> fit3: count ~ temp + (1 | sp__) + (temp | sp__) + (1 | site__) + (1 | year__) + (1 | sp__@site__) + (1 | sp__@year__)
#> 
#>      npar    AIC    BIC  logLik deviance    Chisq Df Pr(>Chisq)    
#> fit1   13 9656.3 9730.4 -4815.2   9630.3                           
#> fit2   14 9158.4 9238.2 -4565.2   9130.4 499.9481  1     <2e-16 ***
#> fit3   15 9160.2 9245.8 -4565.1   9130.2   0.1197  1     0.7294    
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

The distributions of the species differ and follow the phylogeny
(`fit2`), while the data do not support species-specific changes over
time (`fit3`; none were simulated). The chosen model:

``` r

summary(fit2)
#> Generalized linear mixed model for poisson data fit by Laplace approximation (maximum likelihood)
#> 
#> Formula: count ~ temp + (1 | sp__) + (temp | sp__) + (1 | site__) + (1 | year__) + (1 | sp__@site__)
#> 
#> logLik    AIC    BIC 
#>  -4565   9158   9238 
#> 
#> Random effects:
#>               Variance Std.Dev
#> 1|sp          0.001923 0.04386
#> 1|sp__        0.310051 0.55682
#> temp|sp       0.000000 0.00000
#> temp|sp__     0.089408 0.29901
#> 1|site        0.007274 0.08529
#> 1|site__      0.118083 0.34363
#> 1|year        0.015991 0.12645
#> 1|year__      0.229408 0.47897
#> 1|sp__@site__ 0.464179 0.68131
#> 1|obs         0.005446 0.07380
#> (1|obs: observation-level term for overdispersion, added by add.obs.re = TRUE)
#> 
#> Range of the spatial terms (estimated):
#>               Range
#> 1|site__      28.45
#> 1|sp__@site__ 28.45
#> 
#> Correlation of the AR1 terms (rho) (estimated):
#>             rho
#> 1|year__ 0.8663
#> (1|site__, 1|sp__@site__: one range, site:range in confint())
#> 
#> Number of observations: 2213; groups: sp, 25; site, 50; year, 9
#> (maximum likelihood underestimates variances with few levels (sp, 25; year, 9):
#>  use REML = TRUE if they are of interest)
#> 
#> Fixed effects:
#>              Value Std.Error Zscore  Pvalue   
#> (Intercept) 0.8590    0.5527  1.554 0.12012   
#> temp        0.4920    0.1893  2.599 0.00934 **
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

Variances at or near zero are common in such models, for example for the
independent part `1|site` of a spatial term; the terms need not be
removed. The spatial (or temporal) and the independent parts are often
hard to separate, so look at their sum first.

### What the terms add to the predictions

To see what the spatial and temporal terms are worth, compare the
predictions with the counts that were left out: the other combinations
at the sampled sites, and the ten sites without any data. The model
`fit0` has the phylogeny, and independent sites and years:

``` r

fit0 <- pglmm(count ~ temp + (1 | sp__) + (0 + temp | sp__) + (1 | site) + (1 | year),
              data = counts, family = "poisson", cov_ranef = cov["sp"])
#> We add an observation-level random term '1|obs' for poisson and binomial data.
#> boundary (singular) fit: the variance of temp|sp is (close to) zero; see ?pglmm_is_singular
# the mean poisson deviance of the predictions (smaller is better)
prediction_error <- function(fit, new) {
  mu <- predict(fit, newdata = new, type = "response", allow.new.levels = TRUE)[, 1]
  mean(2 * (ifelse(new$count > 0, new$count * log(new$count / mu), 0) - new$count + mu))
}
at_sampled <- all_cells[sampled & !observed, ]
at_new <- all_cells[!all_cells$site %in% counts$site & all_cells$year < 2020, ]
sapply(list(fit0 = fit0, fit1 = fit1, fit2 = fit2), function(fit) {
  c("sampled sites" = prediction_error(fit, at_sampled), "new sites" = prediction_error(fit, at_new))
})
#>                   fit0     fit1     fit2
#> sampled sites 1.949164 1.949909 1.358065
#> new sites     4.233744 3.208415 2.801160
```

At the sampled sites, the spatial and temporal main effects (`fit1`) add
nothing: the independent site and year effects are estimated just as
well from the data of each site and year. The gain comes from the
distributions of the species (`fit2`). At new sites, where independent
effects can only be set to zero, both help. So use a mesh when you
predict at new locations, or when the species have their own
distributions; for the effect of a covariate at well sampled sites,
`(1 | site)` may be enough.

### Maps of the species

Predictions on a grid of locations give maps. Here are four species in
2020, a year without data, whose effect comes from the AR1 process:

``` r

some <- tree$tip.label[c(1, 2, 12, 25)]
grid <- expand.grid(X = seq(2, 98, by = 4), Y = seq(2, 98, by = 4), sp = some, stringsAsFactors = FALSE)
grid$site <- paste("new", grid$X, grid$Y)
grid$year <- 2020
grid$temp <- 0
grid$count <- predict(fit2, newdata = grid, type = "response", allow.new.levels = TRUE)[, 1]
library(ggplot2)
#> Warning: package 'ggplot2' was built under R version 4.6.1
ggplot(grid, aes(X, Y)) +
  geom_raster(aes(fill = count)) +
  geom_point(data = sites[1:50, ], size = 0.6, colour = "white") +
  scale_fill_viridis_c(trans = "log10") +
  facet_wrap(~ factor(sp, some)) +
  coord_equal()
```

![](pglmm-space-time_files/figure-html/combined-map-1.png)

The points are the sampled sites. `se.fit = TRUE` gives the standard
errors of the predictions, which are larger far from the sampled sites.

## Practical advice

- **Number of levels.** Five years or ten sites say little about a range
  or `rho`: use independent effects, `(1 | year)` or `(1 | site)`, or
  fixed effects. [`confint()`](https://rdrr.io/r/stats/confint.html)
  shows how well a range or `rho` is estimated.
- **Missing combinations are not a problem.** Only the observed ones are
  used, and fits are faster than with complete data.
- **Time.** `(1 | sp__@site__)` takes the most time, as it has a spatial
  field for each species: fit the models without it first.
- **Tests.** The p-value of a variance is conservative, as zero is at
  the boundary of its range.
- **Associations among species that neither the phylogeny nor the
  covariates explain** (latent factors, as in joint species distribution
  models) are not available in phyr; see for example the packages gllvm
  and Hmsc.
