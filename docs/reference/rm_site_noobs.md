# Remove sites that have no observations of any species

Removes the sites (rows) that have no observations of any species.

## Usage

``` r
rm_site_noobs(df, warn = FALSE)
```

## Arguments

- df:

  A data frame in wide form, i.e. site by species data frame, with site
  names as row names.

- warn:

  Whether to warn when any site has no species? Default is `FALSE`.

## Value

A site by species data frame.

## Author

Daijiang Li

## Examples

``` r
comm <- comm_a
comm[1, ] <- 0
dim(rm_site_noobs(comm))
#> [1] 14 15
```
