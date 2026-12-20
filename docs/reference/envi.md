# Example environmental data

A data frame of site environmental variables.

## Usage

``` r
envi
```

## Format

A data frame with 15 rows (sites) and 5 columns: `site` (the site names,
as the row names of `comm_a`), and 4 variables: `sand` (sand
proportion), `shade` (canopy shade proportion), `precip`
(precipitation), and `tmin` (minimum temperature).

## Examples

``` r
head(envi)
#>    site  sand shade   precip       tmin
#> 1 s3293 80.75  20.9 1.902397  0.1288019
#> 2 s3294 83.36  45.1 1.902397  0.1288019
#> 3 s3295 88.83  58.9 1.922669 -0.1061756
#> 4 s3296 91.24  19.7 1.922669 -0.1061756
#> 5 s3297 90.04  56.6 1.922669 -0.1061756
#> 6 s3299 81.87  87.0 1.899665  0.1736423
```
