# Create phylogenetic var-cov matrix based on phylogeny and community data

This function will remove species from community data that are not in
the phylogeny. It will also remove tips from the phylogeny that are not
in the community data. And then convert the phylogeny to a Var-cov
matrix.

## Usage

``` r
align_comm_V(comm, tree, prune.tree = FALSE, scale.vcv = TRUE)
```

## Arguments

- comm:

  A site by species data frame or matrix, with site names as row names
  and species names as column names.

- tree:

  A phylogeny with "phylo" as class; or a phylogenetic var-covar matrix
  with species names as column names.

- prune.tree:

  Whether to prune the tree first then use vcv.phylo function. Default
  is FALSE: the var-cov matrix of the whole phylogeny, for the species
  in `comm`. Pruning first measures the covariances from the most recent
  common ancestor of the species in `comm` instead of from the root of
  `tree`.

- scale.vcv:

  Whether to scale vcv to a correlation matrix. This also applies when
  `tree` is a var-covar matrix.

## Value

A list of the community data and the phylogenetic var-cov matrix.

## Details

With the default `prune.tree = FALSE`, the matrix is the one of the
whole phylogeny, restricted to the species of the community data. It is
computed from the phylogeny pruned to these species and shifted by the
depth of their most recent common ancestor, which gives exactly the same
matrix without building the matrix of all tips: large phylogenies need
no more memory than the species in the community data.

## Examples

``` r
x <- align_comm_V(comm_a, phylotree)
str(x, max.level = 1)
#> List of 2
#>  $ Cmatrix: num [1:15, 1:15] 1 0.383 0.323 0.283 0.243 ...
#>   ..- attr(*, "dimnames")=List of 2
#>  $ comm   :'data.frame': 15 obs. of  15 variables:
```
