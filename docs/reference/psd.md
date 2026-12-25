# Phylogenetic Species Diversity Metrics

Calculate the bounded phylogenetic biodiversity metrics: phylogenetic
species variability, richness, evenness and clustering for one or
multiple communities.

## Usage

``` r
psv(
  comm,
  tree,
  compute.var = TRUE,
  scale.vcv = TRUE,
  prune.tree = FALSE,
  cpp = TRUE
)

psr(
  comm,
  tree,
  compute.var = TRUE,
  scale.vcv = TRUE,
  prune.tree = FALSE,
  cpp = TRUE
)

pse(comm, tree, scale.vcv = TRUE, prune.tree = FALSE, cpp = TRUE)

psc(comm, tree, scale.vcv = TRUE, prune.tree = FALSE, cpp = TRUE)

psv.spp(comm, tree, scale.vcv = TRUE, prune.tree = FALSE, cpp = TRUE)

psd(
  comm,
  tree,
  compute.var = TRUE,
  scale.vcv = TRUE,
  prune.tree = FALSE,
  cpp = TRUE
)
```

## Arguments

- comm:

  Community data matrix, site as rows and species as columns, site names
  as row names. Abundances or presence/absence (0/1); a vector of one
  site, named by species, also works. PSV, PSR and PSC use
  presence/absence (any value above zero is a presence), PSE uses
  abundances. Missing values (NA) and negative values are not allowed.
  Species not in `tree` are dropped with a message.

- tree:

  A phylo tree object with class "phylo" or a phylogenetic covariance
  matrix with species names as column names.

- compute.var:

  Logical, default is TRUE, computes the expected variances for PSV and
  PSR for each community.

- scale.vcv:

  Logical, default is TRUE, scale the phylogenetic covariance matrix to
  bound the metric between 0 and 1 (i.e. correlations). This also
  applies when `tree` is a covariance matrix.

- prune.tree:

  Logical, default is FALSE, prune the phylogeny before converting to
  var-cov matrix? Pruning and then converting VS converting then
  subsetting may have different var-cov matrix resulted. With FALSE,
  large phylogenies are still pruned internally, with an exact
  correction, so they do not need a var-cov matrix of all their tips
  (see
  [`align_comm_V`](https://daijiang.github.io/phyr/reference/align_comm_V.md)).

- cpp:

  Logical, default is TRUE, whether to use cpp for internal
  calculations. `cpp = FALSE` uses the original R code, which is much
  slower.

## Value

Returns a data frame of the respective phylogenetic species diversity
metric values, one row per site, with species richness `SR` and, with
`compute.var = TRUE`, the expected variance `vars` of PSV (for `psv`) or
PSR (for `psr`); `psd` gives both, as `vars` (PSV) and `PSR_vars` (PSR).
`psv.spp` returns a named vector.

## Details

*Phylogenetic species variability (PSV)* quantifies how phylogenetic
relatedness decreases the variance of a hypothetical unselected/neutral
trait shared by all species in a community. The expected value of PSV is
statistically independent of species richness, is one when all species
in a community are unrelated (i.e., a star phylogeny) and approaches
zero as species become more related. PSV is the mean pairwise
phylogenetic distance (MPD) on another scale: with `scale.vcv = FALSE`,
PSV is MPD / 2 on any phylogeny; with `scale.vcv = TRUE`, PSV is MPD /
(2T) on an ultrametric phylogeny of height T, so that both have the same
standardized effect sizes. They differ only on phylogenies that are not
ultrametric, where the scaling weights pairs of species differently. The
expected variance of PSV for any community of a particular species
richness, when its species are drawn at random from the species pool
(the species in `comm`), is computed exactly (`vars`); its expected
value is the PSV of the pool. See
[`mpd`](https://daijiang.github.io/phyr/reference/mpd.md) for MPD and
its standardized effect size. To address how individual species
contribute to the mean PSV of a data set, the function `psv.spp` gives
signed proportions of the total deviation from the mean PSV that occurs
when all species are removed from the data set one at a time. The
absolute values of these “species effects” tend to positively correlate
with species prevalence.

`psd` computes all the metrics from one var-cov matrix, so it is faster
than calling `psv`, `psc`, `psr` and `pse` one by one.

## Note

These metrics are bounded either between zero and one (PSV, PSE, PSC) or
zero and species richness (PSR); but the metrics asymptotically approach
zero as relatedness increases. Communities with fewer than two species
get NA. The data sets need not be species-community data sets but may be
any community data set with an associated phylogeny.

## Names of arguments and columns

`psv()`, `psr()`, `pse()`, `psc()` and `psd()` keep the names of
picante: the columns `PSVs`, `PSR`, `PSEs`, `PSCs` and `vars` (and
`PSR_vars` of `psd()`), and the argument `compute.var`, which gives the
expected variances under the null model (not standardized effect sizes).
[`pd()`](https://daijiang.github.io/phyr/reference/pd.md) and
[`mpd()`](https://daijiang.github.io/phyr/reference/mpd.md) use instead
`standardize = TRUE` (the default) for the mean, standard deviation and
standardized effect size under the null model (e.g. `MPD_mean`,
`MPD_sd`, `MPD_ses`).
[`phylo_alpha()`](https://daijiang.github.io/phyr/reference/phylo_alpha.md)
computes all these indices in one call, with the same names for all of
them (`PSV`, `PSV_mean`, `PSV_sd`, `PSV_ses`, ...); its `standardize` is
`FALSE` by default, as the indices without exact null moments need
randomizations. The standardized effect size of PSV is
`(PSVs - PSV of the pool) / sqrt(vars)`, the `PSV_ses` of
`phylo_alpha(standardize = TRUE)`.

## References

Helmus M.R., Bland T.J., Williams C.K. & Ives A.R. 2007. Phylogenetic
measures of biodiversity. American Naturalist, 169, E68-E83

## See also

[`phylo_alpha`](https://daijiang.github.io/phyr/reference/phylo_alpha.md)
(all the indices, with standardized effect sizes),
[`mpd`](https://daijiang.github.io/phyr/reference/mpd.md),
[`pd`](https://daijiang.github.io/phyr/reference/pd.md)

## Author

Matthew Helmus <mrhelmus@gmail.com>

## Examples

``` r
psv(comm = comm_a, tree = phylotree)
#>            PSVs SR        vars
#> s3293        NA  1          NA
#> s3294 0.7294797  5 0.005139302
#> s3295 0.7937525  6 0.003593001
#> s3296 0.8998803  4 0.007865495
#> s3297 0.7831887  4 0.007865495
#> s3299 0.7664551  5 0.005139302
#> s3300 0.8085234  6 0.003593001
#> s3301 0.7167665  2 0.033698666
#> s3302 0.6987934  4 0.007865495
#> s3303 0.8083833  2 0.033698666
#> s3304 0.7645509  3 0.013764950
#> s3307 0.8534491  5 0.005139302
#> s3308 0.6796509  5 0.005139302
#> s3309 0.7469461  3 0.013764950
#> s3311 0.7706318  5 0.005139302
```
