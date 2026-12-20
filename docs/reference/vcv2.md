# Create phylogenetic var-cov matrix

This function will convert a phylogeny to a Var-cov matrix.

## Usage

``` r
vcv2(phy, corr = FALSE)
```

## Arguments

- phy:

  A phylogeny with "phylo" as class.

- corr:

  Whether to return a correlation matrix instead of Var-cov matrix.
  Default is FALSE.

## Value

A phylogenetic var-cov matrix.

## Examples

``` r
V <- vcv2(phylotree)
V[1:3, 1:3]
#>                      Achillea_millefolium Antennaria_spp Aralia_nudicaulis
#> Achillea_millefolium            154.62962      138.86006          59.21297
#> Antennaria_spp                  138.86006      154.62962          59.21297
#> Aralia_nudicaulis                59.21297       59.21297         154.62962
vcv2(phylotree, corr = TRUE)[1:3, 1:3]
#>                      Achillea_millefolium Antennaria_spp Aralia_nudicaulis
#> Achillea_millefolium            1.0000000      0.8980172         0.3829342
#> Antennaria_spp                  0.8980172      1.0000000         0.3829342
#> Aralia_nudicaulis               0.3829342      0.3829342         1.0000000
```
