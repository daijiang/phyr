# Mean pairwise phylogenetic distance (MPD) and its exact standardized effect size (NRI)

Calculate the mean pairwise phylogenetic distance (MPD) among the
species of each site and, with `standardize = TRUE`, its exact mean and
standard deviation when the species of a site are drawn at random from
the species pool, the standardized effect size (`MPD_ses`) and the net
relatedness index (NRI).

## Usage

``` r
mpd(comm, tree, standardize = TRUE, prune.tree = FALSE, cpp = TRUE)
```

## Arguments

- comm:

  Community data matrix, site as rows and species as columns, site names
  as row names; any value above zero is a presence (for MPD weighted by
  abundances, see `phylo_alpha(abundance = TRUE)`). A vector of one
  site, named by species, also works. Species not in `tree` are dropped
  with a message.

- tree:

  A phylogeny (class "phylo"), a phylogenetic var-cov matrix, or a
  phylogenetic distance matrix (with zeros on its diagonal, e.g. from
  [`ape::cophenetic.phylo()`](https://rdrr.io/pkg/ape/man/cophenetic.phylo.html));
  matrices need species names as column names.

- standardize:

  Logical, default is TRUE: compute the mean and standard deviation of
  MPD under the null model, `MPD_ses` and NRI.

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

A data frame with one row per site: `MPD`, species richness `SR` and,
with `standardize = TRUE`, `MPD_mean` and `MPD_sd` (mean and standard
deviation of MPD under the null model), `MPD_ses` (standardized effect
size) and `NRI`. NA for sites with fewer than two species (and `MPD_ses`
and NRI for sites with all species of the pool, whose MPD does not
vary).

## Details

MPD is the mean of the phylogenetic (patristic) distances between all
pairs of species of a site, and it is twice the PSV computed from the
unscaled phylogenetic var-cov matrix: `mpd(comm, tree)$MPD` equals
`2 * psv(comm, tree, scale.vcv = FALSE)$PSVs`, for any phylogeny.

The null model draws the `SR` species of a site uniformly at random,
without replacement, from the species pool, keeping species richness (as
the "taxa.labels" or "richness" null models of randomization approaches
do). The pool is the set of species that are columns of `comm` and are
in `tree`: to use all the tips of the phylogeny as the pool, give `comm`
a column for each tip (with zeros for species absent from all sites).
The mean of MPD under this null model is the MPD of the pool, whatever
the richness of the site, and its variance is computed exactly
(Tsirogiannis & Sandel 2016 give the same values with algorithms on the
tree), instead of being estimated from randomizations as
[`picante::ses.mpd()`](https://rdrr.io/pkg/picante/man/ses.mpd.html)
does, which is slow and inexact. `MPD_ses = (MPD - MPD_mean) / MPD_sd`
and `NRI = -MPD_ses` (Webb et al. 2002): a positive NRI means species
more closely related than expected by chance (phylogenetic clustering).
The null distribution of MPD is skewed for small numbers of species, so
`MPD_ses` is not normally distributed there.

## References

Webb C.O., Ackerly D.D., McPeek M.A. & Donoghue M.J. 2002. Phylogenies
and community ecology. Annual Review of Ecology and Systematics, 33,
475-505.

Tsirogiannis C. & Sandel B. 2016. PhyloMeasures: a package for computing
phylogenetic biodiversity measures and their statistical moments.
Ecography, 39, 709-714.

## See also

[`psv`](https://daijiang.github.io/phyr/reference/psd.md),
[`pd`](https://daijiang.github.io/phyr/reference/pd.md),
[`phylo_alpha`](https://daijiang.github.io/phyr/reference/phylo_alpha.md)
(all the indices, with the same names; see the section on names in
[`psd`](https://daijiang.github.io/phyr/reference/psd.md))

## Examples

``` r
mpd(comm_a, phylotree)
#>            MPD SR MPD_mean   MPD_sd    MPD_ses        NRI
#> s3293       NA  1       NA       NA         NA         NA
#> s3294 225.5983  5 258.2422 22.17047 -1.4724051  1.4724051
#> s3295 245.4753  6 258.2422 18.53751 -0.6887079  0.6887079
#> s3296 278.2963  4 258.2422 27.42747  0.7311666 -0.7311666
#> s3297 242.2083  4 258.2422 27.42747 -0.5845930  0.5845930
#> s3299 237.0333  5 258.2422 22.17047 -0.9566287  0.9566287
#> s3300 250.0433  6 258.2422 18.53751 -0.4422873  0.4422873
#> s3301 221.6667  2 258.2422 56.77133 -0.6442614  0.6442614
#> s3302 216.1083  4 258.2422 27.42747 -1.5361936  1.5361936
#> s3303 250.0000  2 258.2422 56.77133 -0.1451831  0.1451831
#> s3304 236.4444  3 258.2422 36.28357 -0.6007623  0.6007623
#> s3307 263.9370  5 258.2422 22.17047  0.2568643 -0.2568643
#> s3308 210.1883  5 258.2422 22.17047 -2.1674741  2.1674741
#> s3309 231.0000  3 258.2422 36.28357 -0.7508146  0.7508146
#> s3311 238.3250  5 258.2422 22.17047 -0.8983681  0.8983681
```
