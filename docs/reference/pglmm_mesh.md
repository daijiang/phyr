# Mesh for a spatial random term of pglmm()

Builds a triangular mesh over the locations of the sites, for a spatial
random term of
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) such as
`(1 | site__)`, given as `cov_ranef = list(site = pglmm_mesh(...))`. The
term is then a Gaussian field with a Matern covariance (smoothness 1)
over space, whose variance and range are estimated by
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) (with
the sparse precision matrix of the SPDE approach of Lindgren et al.
2011). Each site has one location. Gaussian models (`sparse = TRUE`) and
the other families fitted by the Laplace approximation
(`method = "Laplace"`, the default; e.g. poisson, binomial, negative
binomial) can use it, and the Bayesian fits of INLA (`bayes = TRUE`, see
below); not yet `method = "PQL"`, sampling variances (`samp_var`), or
repulsion in nested terms with the mesh. The standard errors of the
fixed effects include the uncertainty of the variances and the range, as
those of sdmTMB.

## Usage

``` r
pglmm_mesh(
  coords,
  data = NULL,
  group = NULL,
  mesh = NULL,
  max.edge = NULL,
  cutoff = NULL,
  offset = NULL,
  range = NULL,
  prior.range = NULL,
  share_range = TRUE
)
```

## Arguments

- coords:

  The locations of the sites: a matrix or data frame with two numeric
  columns (e.g. x and y) and the names of the sites as row names; or a
  one-sided formula such as `~ x + y`, with `data` and `group`.

- data, group:

  With a formula as `coords`: the data (e.g. those of
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md)) and
  the name of its column of the sites. Each site must have a single
  location.

- mesh:

  A mesh made with
  [`fmesher::fm_mesh_2d()`](https://inlabru-org.github.io/fmesher/reference/fm_mesh_2d.html)
  (or
  [`INLA::inla.mesh.2d()`](https://rdrr.io/pkg/INLA/man/inla.mesh.2d.html))
  to use instead of the default one.

- max.edge, cutoff, offset:

  Arguments of
  [`fmesher::fm_mesh_2d()`](https://inlabru-org.github.io/fmesher/reference/fm_mesh_2d.html)
  for the default mesh: the largest length of the edges of the triangles
  (inside the domain of the sites, and in its extension), the smallest
  distance between nodes, and the width of the extension. By default,
  `max.edge` is a fifteenth of the diameter of the sites (and in the
  extension, three times that or half the diameter, whichever is
  larger), `cutoff` a fifth of `max.edge`, and `offset` a tenth of the
  diameter and the whole diameter (the fine inner and the coarse outer
  extension, against the inflated variance of the field near the
  boundary of the mesh, which grows with the range). The mesh should
  have edges shorter than about a fifth of the range, and the extension
  should be at least as wide as the range. The time of the fits grows
  quickly with the number of nodes, above all with nested terms (e.g.
  `(1 | sp__@site__)`, one field per node of the phylogeny): a coarser
  mesh is much faster, as long as its edges stay short relative to the
  estimated range. The default mesh does not depend on the origin and
  the units of the coordinates, but fits with different meshes are
  different approximations of the same model, whose log-likelihoods can
  differ by a few tenths: give the same `pglmm_mesh()` object to models
  to compare.

- range:

  A fixed range of the field (the distance at which the correlation is
  about 0.13), not estimated; `NULL` (default): estimated.

- prior.range:

  For `bayes = TRUE`: the penalized complexity prior of the range,
  `c(r0, p)` with P(range \< r0) = p (Fuglstad et al. 2019), which
  shrinks the field towards a large range (a smooth field); `NULL`
  (default): `r0` a twentieth of the diameter of the sites and
  `p = 0.05`, a weak prior.

- share_range:

  If `TRUE` (default), the spatial terms of the grouping variable of the
  mesh (e.g. `1|site__` and `1|sp@site__`) have one range, estimated
  with their variances; if `FALSE`, each term has its own range. (Terms
  of two grouping variables have their own ranges, even with the same
  mesh.)

## Value

An object of class `pglmm_mesh`.

## Details

In the fitted model, [`summary()`](https://rdrr.io/r/base/summary.html)
gives the range (the distance at which the correlation of the field is
about 0.13),
[`ranef()`](https://daijiang.github.io/phyr/reference/ranef.md) the
values of the field at the sites (with `condVar = TRUE`, their
conditional standard deviations), and
[`confint()`](https://rdrr.io/r/stats/confint.html) a profile interval
of the range (row `"1|site__:range"`) with those of the variances.
[`predict()`](https://rdrr.io/r/stats/predict.html) and
[`simulate()`](https://rdrr.io/r/stats/simulate.html) with `newdata`
give the field at new sites from their locations: the columns of the
formula of `coords` (or named as the columns of `coords`) in `newdata`,
or sites given to `pglmm_mesh()` without data. The non-spatial term of
the sites, `(1 | site)`, has no value at new sites: use
`allow.new.levels = TRUE` (its effect is then zero). Refits (e.g.
[`pglmm_boot_LRT()`](https://daijiang.github.io/phyr/reference/pglmm_boot_LRT.md))
estimate the range again.

The mesh can also be one of the variables of a nested term:
`(1 | sp@site__)` gives each species its own spatial field (independent,
with the same variance and range), and `(1 | sp__@site__)` fields that
are correlated among species by their phylogeny (the covariance matrix
is the Kronecker product of those of the phylogeny and of the field; a
tree for `site__` in `cov_ranef` gives the same term with a phylogeny of
the sites). With the times of
[`pglmm_ar1()`](https://daijiang.github.io/phyr/reference/pglmm_ar1.md),
`(1 | site__@year__)` is a field that changes over time (a space-time
term). By default (`share_range = TRUE`, as in sdmTMB), all the spatial
terms of the grouping variable of the mesh in `cov_ranef` (e.g.
`1|site__`, `1|sp@site__` and `1|sp__@site__` with
`cov_ranef = list(site = mesh)`) have the same range, with their own
variances: each species' field is then the sum of independent parts with
one spatial scale, and the likelihood ratio test of a variance (e.g.
that of `1|sp__@site__`, phylogenetic signal in the spatial
distributions of the species) adds no other parameter. In simulations
(20 species, 50 sites) it rejected 6.5 to 7% of null data sets at the 5%
level, as the test of `1|sp__@site` without space; with a range of its
own, which exists only under the alternative, 12%.
[`pglmm_boot_LRT()`](https://daijiang.github.io/phyr/reference/pglmm_boot_LRT.md)
gives an exact level. With `share_range = FALSE`, each spatial term has
its own range. Slopes such as `(0 + x | site__)` give a spatially
varying effect of `x`. The time to fit a nested term grows with the
number of species (or of nodes of the phylogeny) times the number of
nodes of the mesh: a coarser mesh (larger `max.edge`) makes it much
faster.

With `bayes = TRUE`, the spatial term is the SPDE model of INLA
([`INLA::inla.spde2.pcmatern()`](https://rdrr.io/pkg/INLA/man/inla.spde2.pcmatern.html),
the same field), with penalized complexity priors: for its standard
deviation, that of the other random terms (see `prior` in
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md)), and
for its range, `prior.range` (Fuglstad et al. 2019).
[`summary()`](https://rdrr.io/r/base/summary.html) and
[`confint()`](https://rdrr.io/r/stats/confint.html) then give the
posterior mean (or `marginal.summ`) of the range and its credible
interval, and
[`ranef()`](https://daijiang.github.io/phyr/reference/ranef.md),
[`predict()`](https://rdrr.io/r/stats/predict.html) (with new sites from
their locations) and
[`simulate()`](https://rdrr.io/r/stats/simulate.html) work as for the
other terms. Nested terms of a mesh and an independent variable
(`(1 | sp@site__)`, replicates of the field) are available, not yet
those of a mesh and a phylogeny (`(1 | sp__@site__)`). INLA cannot share
one range between terms: with `bayes = TRUE`, each spatial term has its
own range (with a message when `share_range = TRUE`). Spatial terms and
`sparse_method = "flow"` can be used together.

## Coordinates and distances

The coordinates should be in the same unit of distance in the two
directions, e.g. km. Do not give longitudes and latitudes: away from the
equator, a degree of longitude is shorter than one of latitude (79 and
111 km at 45 degrees). Project them first, e.g. to the UTM zone of the
sites:
`xy <- sf::st_coordinates(sf::st_transform(sf::st_as_sf(d, coords = c("long", "lat"), crs = 4326), 32616)) / 1000`.

For distances that are not those of a map (along the branches of a
river, or travel times), `cov_ranef` can have a covariance matrix of the
sites made from the matrix `D` of their distances,
`cov_ranef = list(site = exp(-D / scale))`, with the names of the sites
as row and column names. `D` itself is not a covariance matrix. `scale`
is not estimated: compare the log-likelihoods of several values (and
count it as a parameter in AIC). With such distances, the matrix may not
be a valid covariance matrix: check that its eigenvalues are positive.
For sites along a line, see
[`pglmm_ar1()`](https://daijiang.github.io/phyr/reference/pglmm_ar1.md).

## References

Lindgren F, Rue H, Lindstrom J (2011). An explicit link between Gaussian
fields and Gaussian Markov random fields: the stochastic partial
differential equation approach. Journal of the Royal Statistical Society
B 73: 423-498.

Fuglstad GA, Simpson D, Lindgren F, Rue H (2019). Constructing priors
that penalize the complexity of Gaussian random fields. Journal of the
American Statistical Association 114: 445-452.

## See also

The vignette "Phylogenetic, spatial and temporal models with pglmm()"

## Examples

``` r
# \donttest{
if (requireNamespace("fmesher", quietly = TRUE)) {
  set.seed(1)
  xy <- data.frame(site = paste0("s", 1:60), X = runif(60, 0, 10), Y = runif(60, 0, 10))
  d <- merge(expand.grid(sp = paste0("sp", 1:5), site = xy$site), xy)
  d$x <- rnorm(nrow(d))
  d$y <- 0.5 * d$x + sin(d$X / 2) + rnorm(5)[as.integer(factor(d$sp))] + rnorm(nrow(d))
  mesh <- pglmm_mesh(~ X + Y, data = d, group = "site")
  fit <- pglmm(y ~ x + (1 | sp) + (1 | site__), data = d, cov_ranef = list(site = mesh))
  print(summary(fit))
  print(head(ranef(fit)[["1|site__"]]))
  # a new site, from its location
  predict(fit, newdata = data.frame(sp = "sp1", site = "new", X = 5, Y = 5, x = 0),
          allow.new.levels = TRUE)
}
#> boundary (singular) fit: the variance of 1|site is (close to) zero; see ?pglmm_is_singular
#> Linear mixed model fit by maximum likelihood
#> 
#> Formula: y ~ x + (1 | sp) + (1 | site__)
#> 
#> logLik    AIC    BIC 
#> -466.0  946.1  972.0 
#> 
#> Random effects:
#>          Variance Std.Dev
#> 1|sp       2.0628  1.4363
#> 1|site     0.0000  0.0000
#> 1|site__   0.7249  0.8514
#> residual   1.1109  1.0540
#> 
#> Range of the spatial terms (estimated):
#>          Range
#> 1|site__ 12.49
#> 
#> Number of observations: 300; groups: sp, 5; site, 60
#> (maximum likelihood underestimates variances with few levels (sp, 5):
#>  use REML = TRUE if they are of interest)
#> 
#> Fixed effects:
#>                Value Std.Error Zscore   Pvalue    
#> (Intercept) -0.65108   0.88347 -0.737    0.461    
#> x            0.42922   0.06398  6.708 1.97e-11 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#>   site   estimate
#> 1   s1  0.9378157
#> 2  s10  0.6017229
#> 3  s11  0.8168990
#> 4  s12  0.9294140
#> 5  s13 -0.2892578
#> 6  s14  1.0986564
#>       Y_hat
#> 1 -2.311915
# }
```
