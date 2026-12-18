# Faith's phylogenetic diversity (PD) and its exact standardized effect size

Calculate Faith's phylogenetic diversity (PD) of each site and, with
`standardize = TRUE`, its exact mean and standard deviation when the
species of a site are drawn at random from the species pool, and its
standardized effect size (`PD_ses`).

## Usage

``` r
pd(comm, tree, include.root = TRUE, standardize = TRUE)
```

## Arguments

- comm:

  Community data matrix, site as rows and species as columns, site names
  as row names; abundances or presence/absence (any value above zero is
  a presence). A vector of one site, named by species, also works.
  Species not in `tree` are dropped with a message.

- tree:

  A phylogeny of class "phylo". If it has no branch lengths, all
  branches have length one.

- include.root:

  Logical, default is TRUE: include the branches between the species of
  a site and the root of `tree`. FALSE gives unrooted PD.

- standardize:

  Logical, default is TRUE: compute the mean and standard deviation of
  PD under the null model, and `PD_ses`.

## Value

A data frame with one row per site: `PD`, species richness `SR` and,
with `standardize = TRUE`, `PD_mean` and `PD_sd` (mean and standard
deviation of PD under the null model) and `PD_ses`, the standardized
effect size. `PD_ses` is NA for sites whose PD does not vary under the
null model (no species, all species of the pool, one species for
unrooted PD, or one species on an ultrametric tree for rooted PD).

## Details

PD is the sum of the lengths of the branches that connect the species of
a site (Faith 1992). With `include.root = TRUE` (the default, as in
[`picante::pd()`](https://rdrr.io/pkg/picante/man/pd.html)), these are
the branches between the species and the root of `tree`; with
`include.root = FALSE`, the branches of the smallest subtree that spans
the species (unrooted PD, as in the PhyloMeasures package), so that a
site with one species has a PD of zero. The root edge of `tree`
(`tree$root.edge`) is not included.

The null model draws the `SR` species of a site uniformly at random,
without replacement, from the species pool, keeping species richness (as
the "taxa.labels" or "richness" null models of randomization approaches
do). The pool is the set of species that are columns of `comm` and are
tips of `tree`: to use all the tips of the phylogeny as the pool, give
`comm` a column for each tip (with zeros for species absent from all
sites). The mean and variance of PD under this null model are computed
exactly from the phylogeny (for rooted PD, see e.g. O'Dwyer et al. 2012;
for unrooted PD, Tsirogiannis & Sandel 2016 give the same values),
instead of being estimated from randomizations as
[`picante::ses.pd()`](https://rdrr.io/pkg/picante/man/ses.pd.html) does,
which is slow and inexact. `PD_ses = (PD - PD_mean) / PD_sd` (the
phylogenetic diversity index, PDI): negative values mean species more
closely related than expected by chance (less PD for their number). The
null distribution of PD is skewed for small numbers of species, so
`PD_ses` is not normally distributed there.

## References

Faith D.P. 1992. Conservation evaluation and phylogenetic diversity.
Biological Conservation, 61, 1-10.

O'Dwyer J.P., Kembel S.W. & Green J.L. 2012. Phylogenetic diversity
theory sheds light on the structure of microbial communities. PLoS
Computational Biology, 8, e1002832.

Tsirogiannis C. & Sandel B. 2016. PhyloMeasures: a package for computing
phylogenetic biodiversity measures and their statistical moments.
Ecography, 39, 709-714.

## See also

[`mpd`](https://daijiang.github.io/phyr/reference/mpd.md),
[`psv`](https://daijiang.github.io/phyr/reference/psd.md),
[`phylo_beta`](https://daijiang.github.io/phyr/reference/phylo_beta.md),
[`phylo_alpha`](https://daijiang.github.io/phyr/reference/phylo_alpha.md)
(all the indices, with the same names; see the section on names in
[`psd`](https://daijiang.github.io/phyr/reference/psd.md))

## Examples

``` r
pd(comm_a, phylotree)
#>             PD SR  PD_mean    PD_sd      PD_ses
#> s3293 154.6296  1 154.6296  0.00000          NA
#> s3294 561.1213  5 616.9847 61.47795 -0.90867458
#> s3295 655.6759  6 717.5665 68.00239 -0.91012368
#> s3296 555.2592  4 511.8613 52.94967  0.81960657
#> s3297 462.2546  4 511.8613 52.94967 -0.93686566
#> s3299 597.7963  5 616.9847 61.47795 -0.31211912
#> s3300 720.4546  6 717.5665 68.00239  0.04247066
#> s3301 265.4630  2 283.7507 28.38567 -0.64426126
#> s3302 456.4546  4 511.8613 52.94967 -1.04640345
#> s3303 279.6296  2 283.7507 28.38567 -0.14518306
#> s3304 384.2963  3 401.3355 42.20701 -0.40370491
#> s3307 635.4259  5 616.9847 61.47795  0.29996441
#> s3308 500.2463  5 616.9847 61.47795 -1.89886713
#> s3309 376.1296  3 401.3355 42.20701 -0.59719532
#> s3311 558.7546  5 616.9847 61.47795 -0.94717066
```
