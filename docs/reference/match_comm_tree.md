# Match phylogeny with community data

Removes the species of the community data that are not in the phylogeny,
and the tips of the phylogeny that are not in the community data; the
columns of the community data are then in the order of the tips.

## Usage

``` r
match_comm_tree(comm, tree, comm_2 = NULL)
```

## Arguments

- comm:

  A site by species data frame (or matrix), with site names as row
  names.

- tree:

  A phylogeny with "phylo" as class.

- comm_2:

  Another optional site by species data frame, e.g. the species pool of
  [`pcd()`](https://daijiang.github.io/phyr/reference/pcd.md). The
  phylogeny then keeps the species of `comm` or `comm_2` (the union,
  that are in the phylogeny), and both community data sets get the same
  columns, those of the tips: a species that is in only one of them gets
  a column of zeros in the other, with a message.

## Value

A list of the community data (`comm`, and `comm_2` if given) and the
phylogeny.

## Examples

``` r
x <- match_comm_tree(comm_a, phylotree)
#> Dropping tips from the phylogeny that are not in the community data
dim(x$comm)
#> [1] 15 15
ape::Ntip(x$tree)
#> [1] 15
```
