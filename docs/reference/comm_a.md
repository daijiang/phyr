# Example community data

A data frame with site names as row names, species names as column
names, cells are the abundance of each species at each site.

## Usage

``` r
comm_a
```

## Format

A data frame with 15 sites and 15 species.

## Examples

``` r
dim(comm_a)
#> [1] 15 15
comm_a[1:5, 1:5]
#>       Acer_rubrum Achillea_millefolium Amelanchier_spp Andropogon_gerardii
#> s3293           0                    0               0                   0
#> s3294           3                    0               1                   0
#> s3295           8                    0               0                   0
#> s3296           0                    1               0                   5
#> s3297           0                    1               0                   0
#>       Anemone_quinquefolia
#> s3293                    0
#> s3294                    0
#> s3295                    0
#> s3296                    0
#> s3297                    3
```
