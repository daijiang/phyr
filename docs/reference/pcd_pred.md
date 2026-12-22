# Predicted PCD with species pool

This function will calculate expected PCD from one or two sets of
communities (depends on the species pool)

## Usage

``` r
pcd_pred(comm_1, comm_2 = NULL, tree, reps = 10^3, cpp = TRUE)
```

## Arguments

- comm_1:

  A site by species dataframe or matrix, with sites as rows and species
  as columns.

- comm_2:

  An optional second site by species data frame. It should have the same
  number of rows as comm_1. This can be useful if we want to calculate
  temporal beta diversity, i.e. changes of the same site over time.
  Because data of the same site are not independent, setting comm_2 will
  use both communities as species pool to calculate expected PCD.

- tree:

  The phylogeny for all species, with "phylo" as class; or a var-cov
  matrix with species names as column names (scaled to a correlation
  matrix, as the var-cov matrix of a phylogeny is).

- reps:

  Number of random draws, default is 1000 times. A draw is a random
  community of each species richness and a random pair of species of the
  pool, as in Ives & Helmus (2010). With `cpp = TRUE`, the average over
  all the pairs of species is computed for each random community, with
  the same expected value and much less variation, so that fewer
  communities (at least 30) give estimates at least as precise as `reps`
  draws.

- cpp:

  Whether to use loops written with c++, default is TRUE. If you came
  across with errors, try to set cpp = FALSE. This normally will run
  without errors, but slower. The random draws of the two differ, so
  that the same seed gives different (equally valid) estimates of
  `psv_bar`. With `cpp = TRUE` and more than 500 species, so do a
  phylogeny (the fastest) and its var-cov matrix.

## Value

A list with species richness of the pool (`nsp_pool`), expected PSV
(`psv_bar`), PSV of the pool (`psv_pool`), the unique numbers of species
richness across sites (`nsr`), and the species of the pool (`sp_pool`,
used by [`pcd()`](https://daijiang.github.io/phyr/reference/pcd.md) to
check its communities).

## Details

The species pool is all the species (columns) of `comm_1` (and `comm_2`)
that are in `tree`, also those that are absent from all sites, as for
[`psv()`](https://daijiang.github.io/phyr/reference/psd.md): add columns
of zeros to include species of a regional pool. The correlation matrix
of the species is computed from the whole phylogeny (from its root), so
that a phylogeny and its var-cov matrix give the same results.

## Examples

``` r
# the expected PCD of random pairs of sites, used by pcd()
pp <- pcd_pred(comm_a, tree = phylotree, reps = 100)
str(pp)
#> List of 5
#>  $ nsp_pool: int 15
#>  $ psv_bar : Named num [1:6] 0.765 0.496 0.436 0.552 0.696 ...
#>   ..- attr(*, "names")= chr [1:6] "1" "5" "6" "4" ...
#>  $ psv_pool: num 0.835
#>  $ nsr     : num [1:6] 1 5 6 4 2 3
#>  $ sp_pool : chr [1:15] "Achillea_millefolium" "Aralia_nudicaulis" "Apocynum_androsaemifolium" "Chimaphila_umbellata" ...
```
