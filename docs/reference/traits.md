# Example species traits data

A data frame of species functional traits.

## Usage

``` r
traits
```

## Format

A data frame with 18 rows (species) and 4 columns: `sp` (the species
names, as the tip labels of `phylotree` and the columns of `comm_a`,
which has 15 of these species), and 3 traits: `sla` (specific leaf
area), `veg.height` (vegetative height), and `disp.mode` (seed dispersal
mode, a factor).

## Examples

``` r
head(traits)
#>                          sp      sla veg.height  disp.mode
#> 1               Acer_rubrum 294.0000  170.50000       Wind
#> 2      Achillea_millefolium 144.9583   58.73333       Wind
#> 3 Apocynum_androsaemifolium 293.0000   71.67000       Wind
#> 4       Comptonia_peregrina 199.9000   65.48000 Unassisted
#> 5         Corylus_americana 308.0000  175.25000     Animal
#> 6      Aquilegia_canadensis 340.8963   65.12143 Unassisted
```
