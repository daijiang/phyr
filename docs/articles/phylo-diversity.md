# Phylogenetic diversity: alpha and beta

phyr computes the common phylogenetic diversity indices of communities,
with two functions for most uses:

- [`phylo_alpha()`](https://daijiang.github.io/phyr/reference/phylo_alpha.md):
  the diversity of each site (alpha diversity), several indices in one
  call, with their standardized effect sizes;
- [`phylo_beta()`](https://daijiang.github.io/phyr/reference/phylo_beta.md):
  the dissimilarity between sites (beta diversity), between each pair of
  sites or among all sites.

The functions for single indices
([`pd()`](https://daijiang.github.io/phyr/reference/pd.md),
[`mpd()`](https://daijiang.github.io/phyr/reference/mpd.md),
[`psv()`](https://daijiang.github.io/phyr/reference/psd.md),
[`psr()`](https://daijiang.github.io/phyr/reference/psd.md),
[`pse()`](https://daijiang.github.io/phyr/reference/psd.md),
[`psc()`](https://daijiang.github.io/phyr/reference/psd.md),
[`psd()`](https://daijiang.github.io/phyr/reference/psd.md),
[`pcd()`](https://daijiang.github.io/phyr/reference/pcd.md)) give the
same values. This article shows which index to use for what, and how to
read the results. The examples use `comm_a`, the abundances of 15 plant
species in 15 sites, and `phylotree`, their phylogeny.

``` r

library(phyr)
comm_a[1:4, 1:4]
#>       Acer_rubrum Achillea_millefolium Amelanchier_spp Andropogon_gerardii
#> s3293           0                    0               0                   0
#> s3294           3                    0               1                   0
#> s3295           8                    0               0                   0
#> s3296           0                    1               0                   5
```

The community data have sites as rows and species as columns, named as
the tips of the phylogeny; values above zero are presences. Species that
are not in the phylogeny are dropped, with a message.

## Alpha diversity

``` r

x <- phylo_alpha(comm_a, phylotree)
head(x)
#>       SR  PD MPD MNTD
#> s3293  1 155  NA   NA
#> s3294  5 561 226  187
#> s3295  6 656 245  167
#> s3296  4 555 278  261
#> s3297  4 462 242  172
#> s3299  5 598 237  208
```

The indices measure different things:

| Index | What it measures | Weighted by abundances |
|:---|:---|:---|
| `PD` | Faith’s phylogenetic diversity: the total length of the branches of the species of a site (to the root of the phylogeny, or with `include.root = FALSE` only those that connect them) | no |
| `PE` | phylogenetic endemism: PD with each branch divided by the number of sites with species below it, so that branches restricted to few sites count more | no |
| `MPD` | mean pairwise distance between the species of a site: relatedness across the whole phylogeny (deep structure) | with `abundance = TRUE` |
| `MNTD` | mean distance from each species to its nearest relative in the site: relatedness near the tips (shallow structure) | with `abundance = TRUE` |
| `VPD` | variance of the pairwise distances: how regular the spacing of the species on the phylogeny is | with `abundance = TRUE` |
| `PSV` | phylogenetic species variability (0 to 1 with `scale.vcv = TRUE`): like MPD, from the phylogenetic covariances | no |
| `PSR` | phylogenetic species richness: `PSV * SR`, richness discounted by relatedness | no |
| `PSE` | phylogenetic species evenness: PSV with abundances | always |
| `PSC` | phylogenetic species clustering: like MNTD, from the covariances | no |

The default gives PD, MPD and MNTD; `index` chooses others, and
`index = "all"` gives all of them:

``` r

phylo_alpha(comm_a, phylotree, index = c("pd", "pe", "mpd", "mntd"))[1:4, ]
#>       SR  PD    PE MPD MNTD
#> s3293  1 155  15.0  NA   NA
#> s3294  5 561  70.5 226  187
#> s3295  6 656 149.9 245  167
#> s3296  4 555 292.6 278  261
```

PD grows with the number of species; on average, MPD and PSV do not.

PSV and MPD are the same index on different scales. MPD is twice the PSV
of the unscaled phylogenetic covariances
(`psv(comm, tree, scale.vcv = FALSE)`), and on an ultrametric phylogeny
of height T, the PSV of the default scaled covariances is MPD / (2T),
with the same standardized effect size. They differ only on phylogenies
that are not ultrametric, where the scaling weights pairs of species
differently. In the same way, PSC and MNTD both measure how close each
species is to its nearest relative in the site. So there is no need to
report both of a pair: MPD and MNTD, in units of branch length, are the
more common choice, and PSV, between 0 and 1, is easier to compare
between phylogenies. PE depends on all the sites of the data: the sum of
PE over sites is the PD of all the sites together, divided among them.
Sites with fewer than two species have no MPD, MNTD, PSV, PSE or PSC,
and sites with fewer than three species have no VPD.

With `abundance = TRUE`, MPD, MNTD and VPD weight species by their
abundances. Abundance-weighted MPD averages over pairs of different
species (de Bello et al. 2016);
`picante::mpd(abundance.weighted = TRUE)` also counts each species
paired with itself, at distance zero, which makes its values smaller.

``` r

phylo_alpha(comm_a, phylotree, index = c("mpd", "mntd"), abundance = TRUE)[1:4, ]
#>       SR MPD MNTD
#> s3293  1  NA   NA
#> s3294  5 232  193
#> s3295  6 268  210
#> s3296  4 295  273
```

The phylogeny can also be a phylogenetic var-cov matrix (all indices but
PD and PE) or a distance matrix (MPD, MNTD and VPD), e.g. from
functional traits.

For phylogenetic diversity based on Hill numbers (Chao et al. 2010),
which weights branches by the abundances below them, with an order `q`
that sets how much rare species count, see
[`hillR::hill_phylo()`](https://rdrr.io/pkg/hillR/man/hill_phylo.html)
in the hillR package.

### Standardized effect sizes

Most indices depend on species richness: a site with more species has
more PD, whatever their relatedness. To ask whether the species of a
site are more or less related than expected for their number, compare
each index with its values when the species of the site are drawn at
random from the species pool, keeping richness. `standardize = TRUE`
adds the mean (`_mean`) and standard deviation (`_sd`) of each index
under this null model, and the standardized effect size
`_ses = (value - mean) / sd`:

``` r

x <- phylo_alpha(comm_a, phylotree, index = c("pd", "mpd", "psv"),
                 standardize = TRUE)
x[1:4, c("SR", "PD", "PD_ses", "MPD", "MPD_ses", "PSV_ses")]
#>       SR  PD PD_ses MPD MPD_ses PSV_ses
#> s3293  1 155     NA  NA      NA      NA
#> s3294  5 561 -0.909 226  -1.472  -1.472
#> s3295  6 656 -0.910 245  -0.689  -0.689
#> s3296  4 555  0.820 278   0.731   0.731
```

Negative values mean species more closely related than expected
(phylogenetic clustering), and positive values less related than
expected (overdispersion). The net relatedness index of Webb et
al. (2002) is `NRI = -MPD_ses` (given by
[`mpd()`](https://daijiang.github.io/phyr/reference/mpd.md)), and the
nearest taxon index is `NTI = -MNTD_ses`.

For PD, MPD, PSV and PSR, the mean and standard deviation are exact,
computed from the phylogeny: no randomizations, no random error, and
fast for large data (e.g. PD of 500 sites of a 20000-species pool in
under a second). The other indices have no exact values, and `reps` sets
the number of randomizations that estimate them. A randomization
shuffles the species of the pool, with their abundances, in the same way
in all sites (picante’s “taxa.labels” null model):

``` r

set.seed(1)
x <- phylo_alpha(comm_a, phylotree, index = c("mntd", "pe"),
                 standardize = TRUE, reps = 199)
x[1:4, c("SR", "MNTD", "MNTD_ses", "PE", "PE_ses")]
#>       SR MNTD MNTD_ses    PE PE_ses
#> s3293  1   NA       NA  15.0  0.130
#> s3294  5  187   -0.376  70.5 -1.385
#> s3295  6  167   -0.873 149.9 -0.342
#> s3296  4  261    0.893 292.6  1.598
```

Without `reps`, these indices get no standardized values, with a
message.

The species pool is the set of species in the columns of the community
data. To draw from all the species of the phylogeny instead, give the
community data a column of zeros for each species that is in no site.
The null distributions are skewed for sites with few species, so
standardized effect sizes there are not normal deviates: compare them
between sites rather than with 1.96. A site with all the species of the
pool cannot differ from the null model, and its standardized effect size
is NA.

## Beta diversity

[`phylo_beta()`](https://daijiang.github.io/phyr/reference/phylo_beta.md)
gives dissimilarities between sites. PhyloSor and UniFrac go from 0 (the
same lineages) to 1 (no shared branch); PCD is relative to its expected
value, and can be larger than 1:

``` r

d <- phylo_beta(comm_a, phylotree)
as.matrix(d)[1:4, 1:4]
#>       s3293 s3294 s3295 s3296
#> s3293 0.000 0.568 0.877 0.859
#> s3294 0.568 0.000 0.382 0.734
#> s3295 0.877 0.382 0.000 0.695
#> s3296 0.859 0.734 0.695 0.000
```

The indices are

- `"phylosor"` (the default): one minus PhyloSor (Bryant et al. 2008),
  the phylogenetic Sorensen dissimilarity: the branch length that two
  sites do not share, divided by their total branch length counting
  shared branches twice;
- `"unifrac"`: unweighted UniFrac (Lozupone & Knight 2005), the fraction
  of the branch length of two sites that is not shared (a Jaccard
  dissimilarity);
- `"pcd"`: the phylogenetic community dissimilarity of Ives & Helmus
  (2010), relative to its expected value for random sites of the same
  richness, from
  [`pcd()`](https://daijiang.github.io/phyr/reference/pcd.md); it is 1
  on average for random sites and can exceed 1.

Several indices, or `index = "all"`, give a list; `long = TRUE` gives
one data frame with a row per pair of sites, e.g. to model distance
decay:

``` r

b <- phylo_beta(comm_a, phylotree, index = c("phylosor", "unifrac"), long = TRUE)
head(b)
#>   site1 site2 phylosor unifrac
#> 1 s3293 s3294    0.568   0.724
#> 2 s3293 s3295    0.877   0.934
#> 3 s3293 s3296    0.859   0.924
#> 4 s3293 s3297    0.838   0.912
#> 5 s3293 s3299    0.589   0.741
#> 6 s3293 s3300    0.886   0.939
```

With `partition = TRUE`, PhyloSor and UniFrac are split into turnover,
the replacement of lineages between sites, and nestedness, the
difference in PD between sites whose lineages are nested (Leprieur et
al. 2012); the values are those of the betapart package. PCD is split
into its compositional and phylogenetic parts, whose product (not sum)
is PCD.

``` r

p <- phylo_beta(comm_a, phylotree, partition = TRUE)
names(p)
#> [1] "phylosor_turnover"   "phylosor_nestedness" "phylosor"
```

With `pairwise = FALSE`, the multiple-site versions of PhyloSor and
UniFrac (and their parts) measure the dissimilarity among all sites:

``` r

phylo_beta(comm_a, phylotree, c("phylosor", "unifrac"), partition = TRUE,
           pairwise = FALSE)
#>   phylosor_turnover phylosor_nestedness            phylosor    unifrac_turnover 
#>              0.7456              0.0776              0.8232              0.8543 
#>  unifrac_nestedness             unifrac 
#>              0.0488              0.9030
```

### Abundances

With `abundance = TRUE`, each branch counts with the abundances of the
species below it in each site:

- PhyloSor becomes a phylogenetic Bray-Curtis dissimilarity, which on a
  star phylogeny is the Bray-Curtis dissimilarity; it is split into
  balanced changes in abundance and abundance gradients (Baselga 2013);
- UniFrac becomes the (normalized) weighted UniFrac of Lozupone et
  al. (2007), on the relative abundances of each site, without parts or
  multiple-site version.

PCD always uses presence/absence.

``` r

w <- phylo_beta(comm_a, phylotree, c("phylosor", "unifrac"), abundance = TRUE)
as.matrix(w$unifrac)[1:4, 1:4]
#>       s3293 s3294 s3295 s3296
#> s3293 0.000 0.524 0.818 0.875
#> s3294 0.524 0.000 0.375 0.738
#> s3295 0.818 0.375 0.000 0.702
#> s3296 0.875 0.738 0.702 0.000
```

### Rooted and pruned phylogenies

The branches of a site go to the root of the phylogeny given, as in
picante and betapart. Software for microbial communities, such as
GUniFrac and phyloseq, usually prunes the phylogeny to the species of
the data first, so that the branches above their common ancestor, which
all sites share, do not count. To get their values, prune the phylogeny
yourself:

``` r

tree <- ape::keep.tip(phylotree, colnames(comm_a))
d2 <- phylo_beta(comm_a, tree, "unifrac", abundance = TRUE)
```

For phylogenetic beta diversity based on Hill numbers, see
[`hillR::hill_phylo_parti_pairwise()`](https://rdrr.io/pkg/hillR/man/hill_phylo_parti_pairwise.html).

## References

Baselga A. 2013. Separating the two components of abundance-based
dissimilarity: balanced changes in abundance vs. abundance gradients.
Methods in Ecology and Evolution, 4, 552-557.

Bryant J.A. et al. 2008. Microbes on mountainsides: contrasting
elevational patterns of bacterial and plant diversity. PNAS, 105,
11505-11511.

Chao A., Chiu C.-H. & Jost L. 2010. Phylogenetic diversity measures
based on Hill numbers. Philosophical Transactions of the Royal Society
B, 365, 3599-3609.

de Bello F. et al. 2016. Functional diversity through the mean trait
dissimilarity: resolving shortcomings with existing paradigms and
algorithms. Oecologia, 180, 933-940.

Faith D.P. 1992. Conservation evaluation and phylogenetic diversity.
Biological Conservation, 61, 1-10.

Helmus M.R., Bland T.J., Williams C.K. & Ives A.R. 2007. Phylogenetic
measures of biodiversity. American Naturalist, 169, E68-E83.

Ives A.R. & Helmus M.R. 2010. Phylogenetic metrics of community
similarity. American Naturalist, 176, E128-E142.

Leprieur F. et al. 2012. Quantifying phylogenetic beta diversity:
distinguishing between “true” turnover of lineages and phylogenetic
diversity gradients. PLoS ONE, 7, e42760.

Li D. 2018. hillR: taxonomic, functional, and phylogenetic diversity and
similarity through Hill Numbers. Journal of Open Source Software, 3,
1041.

Lozupone C. & Knight R. 2005. UniFrac: a new phylogenetic method for
comparing microbial communities. Applied and Environmental Microbiology,
71, 8228-8235.

Lozupone C.A., Hamady M., Kelley S.T. & Knight R. 2007. Quantitative and
qualitative beta diversity measures lead to different insights into
factors that structure microbial communities. Applied and Environmental
Microbiology, 73, 1576-1585.

Rosauer D., Laffan S.W., Crisp M.D., Donnellan S.C. & Cook L.G. 2009.
Phylogenetic endemism: a new approach for identifying geographical
concentrations of evolutionary history. Molecular Ecology, 18,
4061-4072.

Webb C.O., Ackerly D.D., McPeek M.A. & Donoghue M.J. 2002. Phylogenies
and community ecology. Annual Review of Ecology and Systematics, 33,
475-505.
