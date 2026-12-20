# Generic method to output bootstrap confidence intervals from an object

Implemented only for `cor_phylo` objects thus far.

## Usage

``` r
boot_ci(mod, ...)
```

## Arguments

- mod:

  A `cor_phylo` object.

- ...:

  Additional arguments.

## Value

A list of confidence intervals.

## Examples

``` r
set.seed(1)
phy <- ape::rcoal(30, tip.label = paste0("t", 1:30))
d <- data.frame(species = phy$tip.label, a = rnorm(30), b = rnorm(30))
cp <- cor_phylo(~ a + b, ~ species, phy, data = d, boot = 20)
boot_ci(cp)
#> $corrs
#>            a         b
#> a  1.0000000 0.4262704
#> b -0.4729198 1.0000000
#> 
#> $d
#>   lower      upper
#> a 1e-07 0.07147494
#> b 1e-07 0.06891950
#> 
#> $B0
#>          lower     upper
#> a_0 -0.2969826 0.3224723
#> b_0 -0.3293713 0.1018051
#> 
#> $B_cov
#>             a_0        b_0
#> a_0  0.02168295 0.01458658
#> b_0 -0.01805678 0.02108113
#> 
```
