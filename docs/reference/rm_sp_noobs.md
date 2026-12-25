# Remove species that are not observed in any site

Removes the species (columns) that have no observations in any site.

## Usage

``` r
rm_sp_noobs(df, warn = FALSE)
```

## Arguments

- df:

  A data frame in wide form, i.e. site by species data frame, with site
  names as row names.

- warn:

  Whether to warn when any species does not occur in at least one site?
  Default is `FALSE`.

## Value

A site by species data frame.

## Author

Daijiang Li

## Examples

``` r
comm <- comm_a
comm[, 1] <- 0
dim(rm_sp_noobs(comm))
#> [1] 15 14
```
