# Phylogenetic alpha diversity: PD, PE, MPD, MNTD, VPD, PSV, PSR, PSE and PSC

Calculate several phylogenetic alpha diversity indices of each site in
one call, optionally weighted by abundances, with their standardized
effect sizes: exact for PD, MPD, PSV and PSR, and from randomizations
for the others.

## Usage

``` r
phylo_alpha(
  comm,
  tree,
  index = c("pd", "mpd", "mntd"),
  abundance = FALSE,
  standardize = FALSE,
  reps = 0,
  include.root = TRUE,
  scale.vcv = TRUE,
  prune.tree = FALSE
)
```

## Arguments

- comm:

  Community data matrix, site as rows and species as columns, site names
  as row names; abundances or presence/absence (any value above zero is
  a presence). A vector of one site, named by species, also works.
  Species not in `tree` are dropped with a message.

- tree:

  A phylogeny of class "phylo", a phylogenetic var-cov matrix, or a
  phylogenetic distance matrix (with zeros on its diagonal, e.g. from
  [`ape::cophenetic.phylo()`](https://rdrr.io/pkg/ape/man/cophenetic.phylo.html));
  matrices need species names as column names. If the phylogeny has no
  branch lengths, all branches have length one.

- index:

  Indices to compute, among `"pd"`, `"pe"`, `"mpd"`, `"mntd"`, `"vpd"`,
  `"psv"`, `"psr"`, `"pse"` and `"psc"`, or `"all"`. Default: `"pd"`,
  `"mpd"` and `"mntd"` (among those `tree` allows).

- abundance:

  Logical, default is FALSE: TRUE weights MPD, MNTD and VPD by the
  abundances of the species.

- standardize:

  Logical, default is FALSE: TRUE adds the mean, standard deviation and
  standardized effect size of the indices under the null model: exact
  for PD, MPD (with `abundance = FALSE`), PSV and PSR, and for the
  others from `reps` randomizations.
  ([`pd()`](https://daijiang.github.io/phyr/reference/pd.md) and
  [`mpd()`](https://daijiang.github.io/phyr/reference/mpd.md) give their
  exact values by default;
  [`psv()`](https://daijiang.github.io/phyr/reference/psd.md) and
  [`psr()`](https://daijiang.github.io/phyr/reference/psd.md) give the
  expected variances, with `compute.var`: see the section on names in
  [`psd`](https://daijiang.github.io/phyr/reference/psd.md).)

- reps:

  Number of randomizations for the standardized values of the indices
  without exact ones (PE, MNTD, VPD, PSE, PSC, and MPD with
  `abundance = TRUE`), with `standardize = TRUE`. Default is 0: no
  standardized values for these indices (e.g. 999 gives them).

- include.root:

  Logical, default is TRUE: PD includes the branches between the species
  and the root of `tree`. FALSE gives unrooted PD.

- scale.vcv:

  Logical, default is TRUE, scale the phylogenetic covariance matrix to
  bound the metric between 0 and 1 (i.e. correlations). This also
  applies when `tree` is a covariance matrix.

- prune.tree:

  Logical, default is FALSE, prune the phylogeny before converting to
  var-cov matrix? Pruning and then converting VS converting then
  subsetting may have different var-cov matrix resulted. With FALSE,
  large phylogenies are still pruned internally, with an exact
  correction, so they do not need a var-cov matrix of all their tips
  (see
  [`align_comm_V`](https://daijiang.github.io/phyr/reference/align_comm_V.md)).

## Value

A data frame with one row per site: species richness `SR` and, in this
order, `PD`, `PE`, `MPD`, `MNTD`, `VPD`, `PSV`, `PSR`, `PSE` and `PSC`
(those asked for), each followed by its `_mean`, `_sd` and `_ses` with
`standardize = TRUE` (when it has them). MPD, MNTD, PSV, PSR, PSE and
PSC are NA for sites with fewer than two species, VPD for sites with
fewer than three. `_ses` is NA when the index does not vary under the
null model (e.g. for a site with all species of the pool).

## Details

The indices are

- `"pd"`:

  Faith's phylogenetic diversity, the total length of the branches that
  connect the species of a site, with the branches to the root of `tree`
  (`include.root = TRUE`) or without them (see
  [`pd`](https://daijiang.github.io/phyr/reference/pd.md)).

- `"pe"`:

  phylogenetic endemism (Rosauer et al. 2009), the sum over the branches
  between the species of a site and the root of `tree` of the length of
  each branch divided by its range, the number of sites of `comm` with
  species below it: the PD of a site, with each branch weighted by how
  restricted it is to the site. It depends on all sites of `comm` (the
  study area), uses presence/absence, and always includes the branches
  to the root.

- `"mpd"`:

  mean pairwise distance, the mean of the phylogenetic distances between
  the pairs of different species of a site (Webb et al. 2002; see
  [`mpd`](https://daijiang.github.io/phyr/reference/mpd.md)).

- `"mntd"`:

  mean nearest taxon distance, the mean over the species of a site of
  the distance to the nearest other species of the site (Webb et al.
  2002).

- `"vpd"`:

  variance of pairwise distances, the variance of the distances between
  pairs of different species, a measure of phylogenetic regularity (with
  denominator the number of pairs minus one, as
  [`var()`](https://rdrr.io/r/stats/cor.html)).

- `"psv"`, `"psr"`, `"pse"`, `"psc"`:

  phylogenetic species variability, richness, evenness and clustering
  (Helmus et al. 2007; see
  [`psd`](https://daijiang.github.io/phyr/reference/psd.md)), computed
  from the phylogenetic var-cov matrix (scaled to correlations with
  `scale.vcv = TRUE`).

The default computes PD, MPD and MNTD, and `index = "all"` all of the
indices, among those `tree` allows: a var-cov matrix as `tree` gives all
but PD and PE, a distance matrix only MPD, MNTD and VPD.

PSV and MPD measure the same thing. With `scale.vcv = FALSE`, PSV is MPD
/ 2, on any phylogeny. With `scale.vcv = TRUE` (the default), the
var-cov matrix of an ultrametric phylogeny of height T is divided by T,
so that PSV is MPD / (2T), and `PSV_ses` equals `MPD_ses`. Only on
phylogenies that are not ultrametric do they differ: the scaling divides
the covariance of each pair of species by the geometric mean of their
distances to the root, which weights the pairs differently. Likewise,
PSC and MNTD both measure the relatedness of each species to its closest
relative in the site, from the covariances and the distances. For
phylogenetic diversity based on Hill numbers (Chao et al. 2010), which
weights branches by the abundances below them with an order `q`, see
[`hillR::hill_phylo()`](https://rdrr.io/pkg/hillR/man/hill_phylo.html)
(Li 2018).

With `abundance = TRUE`, MPD, MNTD and VPD are weighted by the
abundances of the species: each pair of species by the product of their
abundances for MPD and VPD, and each species by its abundance for MNTD
(as `picante::mntd(abundance.weighted = TRUE)`). The pairs are those of
different species, so that abundance-weighted MPD is a mean of distances
between species (de Bello et al. 2016);
`picante::mpd(abundance.weighted = TRUE)` also counts each species
paired with itself, at distance zero, which makes its values smaller.
PSE always uses abundances; PD, PE, PSV, PSR and PSC always use
presence/absence.

With `standardize = TRUE`, the indices get their mean, standard
deviation and standardized effect size (`_mean`, `_sd`, `_ses`) under a
null model that draws the species of a site at random from the species
pool, the species of `comm` that are in `tree`. For PD, MPD (without
abundances), PSV and PSR, these are exact (see
[`pd`](https://daijiang.github.io/phyr/reference/pd.md) and
[`mpd`](https://daijiang.github.io/phyr/reference/mpd.md)). `MPD_ses` is
minus the net relatedness index (NRI), and `PSR_ses` equals `PSV_ses`,
as PSR is PSV times species richness. The other indices have no exact
moments: with `reps` above zero, theirs are estimated from `reps`
randomizations that shuffle the species of `comm` across the pool, with
their abundances (the "taxa.labels" null model of
[`picante::ses.mntd()`](https://rdrr.io/pkg/picante/man/ses.mntd.html),
with the pool of `comm`), and `MNTD_ses` is minus the nearest taxon
index (NTI). Set the random seed for reproducible values. As the same
species are shuffled in all sites, each randomization keeps species
richness, the abundances of each site, and the range of each species;
for PE, the ranges of the branches change.

The values are those of
[`pd`](https://daijiang.github.io/phyr/reference/pd.md),
[`mpd`](https://daijiang.github.io/phyr/reference/mpd.md) and
[`psd`](https://daijiang.github.io/phyr/reference/psd.md), computed from
one var-cov matrix of the species instead of one per function.

## References

Faith D.P. 1992. Conservation evaluation and phylogenetic diversity.
Biological Conservation, 61, 1-10.

Rosauer D., Laffan S.W., Crisp M.D., Donnellan S.C. & Cook L.G. 2009.
Phylogenetic endemism: a new approach for identifying geographical
concentrations of evolutionary history. Molecular Ecology, 18,
4061-4072.

Webb C.O., Ackerly D.D., McPeek M.A. & Donoghue M.J. 2002. Phylogenies
and community ecology. Annual Review of Ecology and Systematics, 33,
475-505.

Helmus M.R., Bland T.J., Williams C.K. & Ives A.R. 2007. Phylogenetic
measures of biodiversity. American Naturalist, 169, E68-E83.

de Bello F., Carmona C.P., Leps J., Szava-Kovats R. & Partel M. 2016.
Functional diversity through the mean trait dissimilarity: resolving
shortcomings with existing paradigms and algorithms. Oecologia, 180,
933-940.

Chao A., Chiu C.-H. & Jost L. 2010. Phylogenetic diversity measures
based on Hill numbers. Philosophical Transactions of the Royal Society
B, 365, 3599-3609.

Li D. 2018. hillR: taxonomic, functional, and phylogenetic diversity and
similarity through Hill Numbers. Journal of Open Source Software, 3,
1041.

## See also

[`pd`](https://daijiang.github.io/phyr/reference/pd.md),
[`mpd`](https://daijiang.github.io/phyr/reference/mpd.md),
[`psd`](https://daijiang.github.io/phyr/reference/psd.md),
[`phylo_beta`](https://daijiang.github.io/phyr/reference/phylo_beta.md);
[`hillR::hill_phylo()`](https://rdrr.io/pkg/hillR/man/hill_phylo.html)
for Hill numbers

## Examples

``` r
phylo_alpha(comm_a, phylotree)
#>       SR       PD      MPD     MNTD
#> s3293  1 154.6296       NA       NA
#> s3294  5 561.1213 225.5983 186.5933
#> s3295  6 655.6759 245.4753 166.9877
#> s3296  4 555.2592 278.2963 260.8148
#> s3297  4 462.2546 242.2083 171.6250
#> s3299  5 597.7963 237.0333 207.7333
#> s3300  6 720.4546 250.0433 212.7167
#> s3301  2 265.4630 221.6667 221.6667
#> s3302  4 456.4546 216.1083 191.0750
#> s3303  2 279.6296 250.0000 250.0000
#> s3304  3 384.2963 236.4444 222.8889
#> s3307  5 635.4259 263.9370 222.7852
#> s3308  5 500.2463 210.1883 144.3633
#> s3309  3 376.1296 231.0000 212.0000
#> s3311  5 558.7546 238.3250 175.9000
phylo_alpha(comm_a, phylotree, index = c("pd", "mpd", "psv"), standardize = TRUE)
#>       SR       PD  PD_mean    PD_sd      PD_ses      MPD MPD_mean   MPD_sd
#> s3293  1 154.6296 154.6296  0.00000          NA       NA       NA       NA
#> s3294  5 561.1213 616.9847 61.47795 -0.90867458 225.5983 258.2422 22.17047
#> s3295  6 655.6759 717.5665 68.00239 -0.91012368 245.4753 258.2422 18.53751
#> s3296  4 555.2592 511.8613 52.94967  0.81960657 278.2963 258.2422 27.42747
#> s3297  4 462.2546 511.8613 52.94967 -0.93686566 242.2083 258.2422 27.42747
#> s3299  5 597.7963 616.9847 61.47795 -0.31211912 237.0333 258.2422 22.17047
#> s3300  6 720.4546 717.5665 68.00239  0.04247066 250.0433 258.2422 18.53751
#> s3301  2 265.4630 283.7507 28.38567 -0.64426126 221.6667 258.2422 56.77133
#> s3302  4 456.4546 511.8613 52.94967 -1.04640345 216.1083 258.2422 27.42747
#> s3303  2 279.6296 283.7507 28.38567 -0.14518306 250.0000 258.2422 56.77133
#> s3304  3 384.2963 401.3355 42.20701 -0.40370491 236.4444 258.2422 36.28357
#> s3307  5 635.4259 616.9847 61.47795  0.29996441 263.9370 258.2422 22.17047
#> s3308  5 500.2463 616.9847 61.47795 -1.89886713 210.1883 258.2422 22.17047
#> s3309  3 376.1296 401.3355 42.20701 -0.59719532 231.0000 258.2422 36.28357
#> s3311  5 558.7546 616.9847 61.47795 -0.94717066 238.3250 258.2422 22.17047
#>          MPD_ses       PSV  PSV_mean     PSV_sd    PSV_ses
#> s3293         NA        NA        NA         NA         NA
#> s3294 -1.4724051 0.7294797 0.8350348 0.07168893 -1.4724051
#> s3295 -0.6887079 0.7937525 0.8350348 0.05994164 -0.6887081
#> s3296  0.7311666 0.8998803 0.8350348 0.08868762  0.7311668
#> s3297 -0.5845930 0.7831887 0.8350348 0.08868762 -0.5845929
#> s3299 -0.9566287 0.7664551 0.8350348 0.07168893 -0.9566288
#> s3300 -0.4422873 0.8085234 0.8350348 0.05994164 -0.4422872
#> s3301 -0.6442614 0.7167665 0.8350348 0.18357196 -0.6442614
#> s3302 -1.5361936 0.6987934 0.8350348 0.08868762 -1.5361937
#> s3303 -0.1451831 0.8083833 0.8350348 0.18357196 -0.1451831
#> s3304 -0.6007623 0.7645509 0.8350348 0.11732412 -0.6007622
#> s3307  0.2568643 0.8534491 0.8350348 0.07168893  0.2568640
#> s3308 -2.1674741 0.6796509 0.8350348 0.07168893 -2.1674741
#> s3309 -0.7508146 0.7469461 0.8350348 0.11732412 -0.7508146
#> s3311 -0.8983681 0.7706318 0.8350348 0.07168893 -0.8983680
phylo_alpha(comm_a, phylotree, index = c("mpd", "mntd", "vpd"), abundance = TRUE)
#>       SR      MPD     MNTD        VPD
#> s3293  1       NA       NA         NA
#> s3294  5 231.5550 193.0704   823.4156
#> s3295  6 267.9037 209.6160  2261.8627
#> s3296  4 294.9146 273.3580   787.1760
#> s3297  4 232.1585 148.2500 10329.6174
#> s3299  5 241.2174 205.0111   353.3316
#> s3300  6 232.5398 199.7517  1251.1826
#> s3301  2 221.6667 221.6667         NA
#> s3302  4 207.4088 182.6571  1348.5268
#> s3303  2 250.0000 250.0000         NA
#> s3304  3 239.8333 225.6000   465.1255
#> s3307  5 280.4071 226.1735  1693.5826
#> s3308  5 226.9907 173.7231  1626.8381
#> s3309  3 224.0909 201.1429  1208.3057
#> s3311  5 256.6136 216.8333  1513.8755
set.seed(1)
phylo_alpha(comm_a, phylotree, index = "all", standardize = TRUE, reps = 99)
#>       SR       PD  PD_mean    PD_sd      PD_ses        PE   PE_mean     PE_sd
#> s3293  1 154.6296 154.6296  0.00000          NA  15.01922  14.97560  1.336239
#> s3294  5 561.1213 616.9847 61.47795 -0.90867458  70.54798  91.28260 14.759507
#> s3295  6 655.6759 717.5665 68.00239 -0.91012368 149.93055 155.80015 22.511354
#> s3296  4 555.2592 511.8613 52.94967  0.81960657 292.56705 218.51107 51.760247
#> s3297  4 462.2546 511.8613 52.94967 -0.93686566  99.87292 111.25570 22.411826
#> s3299  5 597.7963 616.9847 61.47795 -0.31211912  88.07104  84.61642 12.121646
#> s3300  6 720.4546 717.5665 68.00239  0.04247066 139.61974 136.64079 21.443092
#> s3301  2 265.4630 283.7507 28.38567 -0.64426126 125.85256 104.53824 38.236043
#> s3302  4 456.4546 511.8613 52.94967 -1.04640345  51.55255  58.76518  7.520574
#> s3303  2 279.6296 283.7507 28.38567 -0.14518306  28.01505  31.29001  3.758024
#> s3304  3 384.2963 401.3355 42.20701 -0.40370491  52.79421  57.16168  7.795404
#> s3307  5 635.4259 616.9847 61.47795  0.29996441 130.07907 107.02052 18.382578
#> s3308  5 500.2463 616.9847 61.47795 -1.89886713  71.52616 101.50168 13.290842
#> s3309  3 376.1296 401.3355 42.20701 -0.59719532  58.73268  55.83375  9.366916
#> s3311  5 558.7546 616.9847 61.47795 -0.94717066 113.31736 158.30475 41.683598
#>            PE_ses      MPD MPD_mean   MPD_sd    MPD_ses     MNTD MNTD_mean
#> s3293  0.03264784       NA       NA       NA         NA       NA        NA
#> s3294 -1.40483131 225.5983 258.2422 22.17047 -1.4724051 186.5933  206.1726
#> s3295 -0.26073953 245.4753 258.2422 18.53751 -0.6887079 166.9877  193.2346
#> s3296  1.43075020 278.2963 258.2422 27.42747  0.7311666 260.8148  219.7364
#> s3297 -0.50789167 242.2083 258.2422 27.42747 -0.5845930 171.6250  216.2520
#> s3299  0.28499593 237.0333 258.2422 22.17047 -0.9566287 207.7333  206.5272
#> s3300  0.13892365 250.0433 258.2422 18.53751 -0.4422873 212.7167  188.8763
#> s3301  0.55744043 221.6667 258.2422 56.77133 -0.6442614 221.6667  259.2325
#> s3302 -0.95905364 216.1083 258.2422 27.42747 -1.5361936 191.0750  216.0073
#> s3303 -0.87145951 250.0000 258.2422 56.77133 -0.1451831 250.0000  264.2659
#> s3304 -0.56026170 236.4444 258.2422 36.28357 -0.6007623 222.8889  244.0984
#> s3307  1.25436958 263.9370 258.2422 22.17047  0.2568643 222.7852  208.2741
#> s3308 -2.25535170 210.1883 258.2422 22.17047 -2.1674741 144.3633  211.4948
#> s3309  0.30948598 231.0000 258.2422 36.28357 -0.7508146 212.0000  223.6141
#> s3311 -1.07925875 238.3250 258.2422 22.17047 -0.8983681 175.9000  205.3372
#>        MNTD_sd    MNTD_ses       VPD VPD_mean   VPD_sd    VPD_ses       PSV
#> s3293       NA          NA        NA       NA       NA         NA        NA
#> s3294 46.86364 -0.41779180 1131.1988 3337.057 2744.340 -0.8037848 0.7294797
#> s3295 39.15542 -0.67032699 5631.3740 3418.177 2279.373  0.9709676 0.7937525
#> s3296 43.13694  0.95227875 1158.9790 2920.258 3335.308 -0.5280708 0.8998803
#> s3297 49.74744 -0.89707229 7479.0604 3094.546 3716.787  1.1796517 0.7831887
#> s3299 44.23042  0.02726897  414.8260 3311.785 2923.658 -0.9908679 0.7664551
#> s3300 37.06859  0.64314197 1744.0997 3624.197 2238.088 -0.8400466 0.8085234
#> s3301 60.40568 -0.62189265        NA       NA       NA         NA 0.7167665
#> s3302 45.27885 -0.55063882 1517.9107 3062.835 3581.690 -0.4313394 0.6987934
#> s3303 47.27148 -0.30178655        NA       NA       NA         NA 0.8083833
#> s3304 40.11186 -0.52875860  551.2598 1921.897 4020.761 -0.3408900 0.7645509
#> s3307 42.95307  0.33783635 1889.6677 3197.351 2864.414 -0.4565274 0.8534491
#> s3308 36.28914 -1.84990518 3746.9444 2865.092 2474.793  0.3563337 0.6796509
#> s3309 53.61032 -0.21663841 1082.9999 3965.165 6454.141 -0.4465606 0.7469461
#> s3311 40.19418 -0.73237536 4981.1674 3186.980 2797.399  0.6413770 0.7706318
#>        PSV_mean     PSV_sd    PSV_ses      PSR PSR_mean    PSR_sd    PSR_ses
#> s3293        NA         NA         NA       NA       NA        NA         NA
#> s3294 0.8350348 0.07168893 -1.4724051 3.647398 4.175174 0.3584446 -1.4724051
#> s3295 0.8350348 0.05994164 -0.6887081 4.762515 5.010209 0.3596499 -0.6887081
#> s3296 0.8350348 0.08868762  0.7311668 3.599521 3.340139 0.3547505  0.7311668
#> s3297 0.8350348 0.08868762 -0.5845929 3.132755 3.340139 0.3547505 -0.5845929
#> s3299 0.8350348 0.07168893 -0.9566288 3.832276 4.175174 0.3584446 -0.9566288
#> s3300 0.8350348 0.05994164 -0.4422872 4.851140 5.010209 0.3596499 -0.4422872
#> s3301 0.8350348 0.18357196 -0.6442614 1.433533 1.670070 0.3671439 -0.6442614
#> s3302 0.8350348 0.08868762 -1.5361937 2.795174 3.340139 0.3547505 -1.5361937
#> s3303 0.8350348 0.18357196 -0.1451831 1.616767 1.670070 0.3671439 -0.1451831
#> s3304 0.8350348 0.11732412 -0.6007622 2.293653 2.505104 0.3519724 -0.6007622
#> s3307 0.8350348 0.07168893  0.2568640 4.267246 4.175174 0.3584446  0.2568640
#> s3308 0.8350348 0.07168893 -2.1674741 3.398255 4.175174 0.3584446 -2.1674741
#> s3309 0.8350348 0.11732412 -0.7508146 2.240838 2.505104 0.3519724 -0.7508146
#> s3311 0.8350348 0.07168893 -0.8983680 3.853159 4.175174 0.3584446 -0.8983680
#>             PSE  PSE_mean     PSE_sd    PSE_ses       PSC  PSC_mean    PSC_sd
#> s3293        NA        NA         NA         NA        NA        NA        NA
#> s3294 0.6932785 0.7760860 0.08605418 -0.9622720 0.6033557 0.6666658 0.1515351
#> s3295 0.7544516 0.7158840 0.08387551  0.4598198 0.5399601 0.6248304 0.1266103
#> s3296 0.8123398 0.7001470 0.09654474  1.1620807 0.8433533 0.7105250 0.1394847
#> s3297 0.6783115 0.7391662 0.11117405 -0.5473824 0.5549551 0.6992581 0.1608600
#> s3299 0.6478204 0.6889367 0.07976418 -0.5154737 0.6717126 0.6678126 0.1430205
#> s3300 0.6456529 0.7004497 0.07274625 -0.7532591 0.6878264 0.6107378 0.1198625
#> s3301 0.5375749 0.6286777 0.14649281 -0.6218927 0.7167665 0.8382369 0.1953237
#> s3302 0.6204776 0.7606760 0.08404518 -1.6681309 0.6178473 0.6984667 0.1464106
#> s3303 0.7185629 0.7595667 0.13587012 -0.3017865 0.8083833 0.8545125 0.1528539
#> s3304 0.7444886 0.8192439 0.10054782 -0.7434798 0.7207185 0.7893001 0.1297030
#> s3307 0.7220993 0.6580045 0.08328009  0.7696292 0.7203832 0.6734611 0.1388902
#> s3308 0.6406055 0.7423418 0.06340649 -1.6045106 0.4668036 0.6838754 0.1173421
#> s3309 0.4879995 0.5447226 0.09117814 -0.6221123 0.6855090 0.7230635 0.1733507
#> s3311 0.7099132 0.7058471 0.08869523  0.0458433 0.5687785 0.6639647 0.1299692
#>           PSC_ses
#> s3293          NA
#> s3294 -0.41779181
#> s3295 -0.67032702
#> s3296  0.95227885
#> s3297 -0.89707225
#> s3299  0.02726894
#> s3300  0.64314201
#> s3301 -0.62189271
#> s3302 -0.55063882
#> s3303 -0.30178655
#> s3304 -0.52875856
#> s3307  0.33783625
#> s3308 -1.84990517
#> s3309 -0.21663844
#> s3311 -0.73237532
```
