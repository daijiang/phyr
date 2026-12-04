# Phylogenetic beta diversity: PhyloSor, UniFrac, weighted UniFrac and PCD

Calculate phylogenetic dissimilarities between each pair of sites (or
among all sites), one or several in one call: 1 - PhyloSor (Bryant et
al. 2008) and its abundance-weighted version, unweighted UniFrac
(Lozupone & Knight 2005) and weighted UniFrac (Lozupone et al. 2007),
and the phylogenetic community dissimilarity (PCD, Ives & Helmus 2010);
and optionally their components. `index = "all"` computes all of them.

## Usage

``` r
phylo_beta(
  comm,
  tree,
  index = "phylosor",
  abundance = FALSE,
  partition = FALSE,
  pairwise = TRUE,
  long = FALSE,
  ...
)
```

## Arguments

- comm:

  Community data matrix, site as rows and species as columns, site names
  as row names; abundances or presence/absence (any value above zero is
  a presence). Species not in `tree` are dropped with a message.

- tree:

  A phylogeny of class "phylo". If it has no branch lengths, all
  branches have length one. With `index = "pcd"` only, also a
  phylogenetic var-cov matrix (see
  [`pcd`](https://daijiang.github.io/phyr/reference/pcd.md)).

- index:

  One or several of `"phylosor"` (the default), `"unifrac"` and `"pcd"`,
  or `"all"` for all of them.

- abundance:

  Logical, default is FALSE: TRUE weights the branches by the abundances
  of the species below them, for abundance-weighted PhyloSor and
  weighted UniFrac (see the section on abundance-weighted indices). PCD
  always uses presence/absence.

- partition:

  Logical, default is FALSE: also return the components of the
  dissimilarities.

- pairwise:

  Logical, default is TRUE: dissimilarities between each pair of sites.
  FALSE gives the multiple-site dissimilarities among all sites; not for
  weighted UniFrac (UniFrac with `abundance = TRUE`) and PCD.

- long:

  Logical, default is FALSE: return the pairwise dissimilarities as one
  data frame with a row per pair of sites, instead of `dist` objects.
  Not used with `pairwise = FALSE`.

- ...:

  With `index = "pcd"`, arguments passed to
  [`pcd`](https://daijiang.github.io/phyr/reference/pcd.md) (e.g.
  `expectation`, `reps`, `cpp`, `verbose`, which is FALSE by default
  here).

## Value

With `pairwise = TRUE`, for one index without `partition`, a `dist`
object of dissimilarities between sites; otherwise a named list of
`dist` objects (see the section on several indices): the components are
`turnover` and `nestedness` for PhyloSor and UniFrac, `balanced` and
`gradient` for abundance-weighted PhyloSor, and `compositional` and
`phylogenetic` for PCD. With `long = TRUE`, a data frame of them, a row
per pair of sites. With `pairwise = FALSE`, a number, or a named vector
for several values. The dissimilarity is NA between two sites without
species (and the components when one site has no species, as they are
then 0/0; and PCD for any site without species).

## PhyloSor and UniFrac

For sites i and j, let `a` be the total length of the branches shared by
i and j, and `b` and `c` the lengths of the branches only in i and only
in j. The branches of a site are those between its species and the root
of `tree` (rooted PD, as in `pd(include.root = TRUE)`), so that `a + b`
is the PD of i and `a + b + c` the PD of the two sites together. The
dissimilarities are

- `index = "phylosor"`: `(b + c) / (2a + b + c)`, that is 1 - PhyloSor,
  with PhyloSor `= 2a / (2a + b + c)` the phylogenetic Sorensen
  similarity
  ([`picante::phylosor()`](https://rdrr.io/pkg/picante/man/phylosor.html)
  returns PhyloSor itself);

- `index = "unifrac"`: `(b + c) / (a + b + c)`, the unweighted UniFrac,
  the fraction of the branch length of the two sites that is not shared
  (a phylogenetic Jaccard dissimilarity).

With `partition = TRUE`, the dissimilarity (`total`) is split into
`turnover`, the replacement of lineages (`min(b, c) / (a + min(b, c))`
for PhyloSor, the phylogenetic Simpson dissimilarity, and
`2 min(b, c) / (a + 2 min(b, c))` for UniFrac), and
`nestedness = total - turnover`, the difference in PD between sites
whose lineages are nested (Baselga 2010, 2012; Leprieur et al. 2012).
With `pairwise = FALSE`, the multiple-site versions of these indices are
computed among all sites. The values are those of
[`betapart::phylo.beta.pair()`](https://rdrr.io/pkg/betapart/man/phylo.beta.pair.html)
and
[`betapart::phylo.beta.multi()`](https://rdrr.io/pkg/betapart/man/phylo.beta.multi.html)
(`index.family = "sorensen"` for PhyloSor, `"jaccard"` for UniFrac),
computed with one pass over the tree instead of a pruned tree for each
pair of sites.

## Abundance-weighted PhyloSor and weighted UniFrac

With `abundance = TRUE`, each branch gets, in each site, the abundance
of the species of the site below it, `x_i` in site i, and the lengths
above become sums over branches of the branch length times
`a = min(x_i, x_j)`, `b = x_i - min(x_i, x_j)` and
`c = x_j - min(x_i, x_j)`. (With presence/absence data, the abundance of
a branch is then the number of species of the site below it.)

- `index = "phylosor"` with `abundance = TRUE` gives the phylogenetic
  Bray-Curtis dissimilarity `(b + c) / (2a + b + c)` on the abundances
  as given, which reduces to the Bray-Curtis dissimilarity on a star
  phylogeny with branches of equal lengths. With `partition = TRUE`, it
  is split into `balanced` variation in abundance and abundance
  `gradient` components (Baselga 2013; the formulas are those of the
  turnover and nestedness components above), and `pairwise = FALSE`
  gives their multiple-site versions, as
  [`betapart::beta.pair.abund()`](https://rdrr.io/pkg/betapart/man/beta.pair.abund.html)
  and
  [`betapart::beta.multi.abund()`](https://rdrr.io/pkg/betapart/man/beta.multi.abund.html)
  (`index.family = "bray"`) do for species.

- `index = "unifrac"` with `abundance = TRUE` gives the (normalized)
  weighted UniFrac of Lozupone et al. (2007): the Bray-Curtis form above
  (not the Jaccard form of unweighted UniFrac) on relative abundances
  (the abundances of each site divided by their sum), which is the sum
  over branches of the branch length times the difference between the
  proportions of the individuals of the two sites below it, divided by
  the mean distance from the root to the individuals of both sites. It
  has no components and no multiple-site version.

Software for microbial communities (e.g.
[`GUniFrac::GUniFrac()`](https://rdrr.io/pkg/GUniFrac/man/GUniFrac.html),
`d_1`) usually prunes the phylogeny to the species of the community data
first, so that the branches below the root of the phylogeny and above
the common ancestor of these species do not count. To get their values,
prune it yourself: `ape::keep.tip(tree, colnames(comm))`. This also
changes PhyloSor and unweighted UniFrac, by removing branches all sites
share.

## Several indices

With several indices (or `index = "all"`), or with `partition = TRUE`,
the result is a list of `dist` objects named by index, with the
components of an index before its total: e.g. `phylosor_turnover`,
`phylosor_nestedness`, `phylosor`, `unifrac`. `abundance = TRUE` applies
to PhyloSor and UniFrac; PCD always uses presence/absence. Weighted
UniFrac has no components, so it only gives its total; with
`pairwise = FALSE`, weighted UniFrac and PCD, which have no
multiple-site version, are NA (with a message). PhyloSor and unweighted
UniFrac come from the same pass over the tree, so asking for both costs
about the same as one. With `long = TRUE`, the dissimilarities are
columns of one data frame with a row per pair of sites (`site1`,
`site2`), e.g. for models of distance decay.

## PCD

`index = "pcd"` gives the phylogenetic community dissimilarity of Ives &
Helmus (2010) computed by
[`pcd`](https://daijiang.github.io/phyr/reference/pcd.md): how much of
the phylogenetic variation of the species of a site is not predicted by
the species of the other site, relative to its expected value for random
sites of the same richness. PCD uses presence/absence and has no
multiple-site version. Its expected values come from random draws (see
[`pcd_pred`](https://daijiang.github.io/phyr/reference/pcd_pred.md)), so
it is slower than the other indices and changes between calls unless the
random seed is set or `expectation` given; arguments in `...` are passed
to [`pcd()`](https://daijiang.github.io/phyr/reference/pcd.md), e.g.
`expectation` (the result of
[`pcd_pred()`](https://daijiang.github.io/phyr/reference/pcd_pred.md))
or `reps`. With `partition = TRUE`, the components are `compositional`
(PCDc, the Sorensen dissimilarity relative to its expected value) and
`phylogenetic` (PCDp): note that `total = compositional * phylogenetic`,
a product, not a sum. PCD is 1 for random sites of the expected richness
and can exceed 1. Unlike PhyloSor and UniFrac, which measure the branch
lengths that sites share, PCD works with the phylogenetic covariances,
so `tree` can also be a var-cov matrix.

## References

Bryant J.A., Lamanna C., Morlon H., Kerkhoff A.J., Enquist B.J. & Green
J.L. 2008. Microbes on mountainsides: contrasting elevational patterns
of bacterial and plant diversity. Proceedings of the National Academy of
Sciences, 105, 11505-11511.

Lozupone C. & Knight R. 2005. UniFrac: a new phylogenetic method for
comparing microbial communities. Applied and Environmental Microbiology,
71, 8228-8235.

Lozupone C.A., Hamady M., Kelley S.T. & Knight R. 2007. Quantitative and
qualitative beta diversity measures lead to different insights into
factors that structure microbial communities. Applied and Environmental
Microbiology, 73, 1576-1585.

Baselga A. 2010. Partitioning the turnover and nestedness components of
beta diversity. Global Ecology and Biogeography, 19, 134-143.

Baselga A. 2012. The relationship between species replacement,
dissimilarity derived from nestedness, and nestedness. Global Ecology
and Biogeography, 21, 1223-1232.

Baselga A. 2013. Separating the two components of abundance-based
dissimilarity: balanced changes in abundance vs. abundance gradients.
Methods in Ecology and Evolution, 4, 552-557.

Leprieur F., Albouy C., De Bortoli J., Cowman P.F., Bellwood D.R. &
Mouillot D. 2012. Quantifying phylogenetic beta diversity:
distinguishing between "true" turnover of lineages and phylogenetic
diversity gradients. PLoS ONE, 7, e42760.

Ives A.R. & Helmus M.R. 2010. Phylogenetic metrics of community
similarity. The American Naturalist, 176, E128-E142.

## See also

[`pd`](https://daijiang.github.io/phyr/reference/pd.md),
[`pcd`](https://daijiang.github.io/phyr/reference/pcd.md),
[`phylo_alpha`](https://daijiang.github.io/phyr/reference/phylo_alpha.md);
[`hillR::hill_phylo_parti_pairwise()`](https://rdrr.io/pkg/hillR/man/hill_phylo_parti_pairwise.html)
for phylogenetic beta diversity based on Hill numbers

## Examples

``` r
phylo_beta(comm_a, phylotree)
#>           s3293     s3294     s3295     s3296     s3297     s3299     s3300
#> s3294 0.5679234                                                            
#> s3295 0.8766812 0.3817711                                                  
#> s3296 0.8592372 0.7338041 0.6945688                                        
#> s3297 0.8380151 0.6554613 0.6704393 0.4503670                              
#> s3299 0.5889838 0.1702666 0.3413422 0.8198040 0.8039944                    
#> s3300 0.8858099 0.3000212 0.2833098 0.7670513 0.4399080 0.2518425          
#> s3301 0.2638307 0.6258588 0.8915191 0.8782463 0.8626858 0.6417539 0.8986468
#> s3302 0.4939172 0.1728782 0.5758808 0.6541256 0.6191113 0.2864514 0.4627233
#> s3303 0.2878465 0.4195555 0.7020482 0.5808712 0.5283281 0.5457061 0.7213475
#> s3304 0.4261563 0.4642481 0.7142463 0.4047619 0.3393673 0.5752852 0.7310019
#> s3307 0.6085601 0.1963605 0.3022483 0.7644571 0.8107137 0.2202601 0.4451877
#> s3308 0.5277590 0.3042851 0.6812710 0.4701503 0.3613763 0.4738280 0.5795509
#> s3309 0.8582046 0.4470432 0.4266272 0.8232647 0.8036589 0.2276012 0.3139978
#> s3311 0.8599269 0.3424040 0.3805663 0.6692807 0.3179860 0.4884711 0.2112894
#>           s3301     s3302     s3303     s3304     s3307     s3308     s3309
#> s3294                                                                      
#> s3295                                                                      
#> s3296                                                                      
#> s3297                                                                      
#> s3299                                                                      
#> s3300                                                                      
#> s3301                                                                      
#> s3302 0.5716142                                                            
#> s3303 0.4326482 0.2402239                                                  
#> s3304 0.5240402 0.3348098 0.1576481                                        
#> s3307 0.6567176 0.3110425 0.5643879 0.5909580                              
#> s3308 0.5961140 0.2475086 0.2828869 0.1310847 0.4912623                    
#> s3309 0.8826993 0.3775294 0.7489791 0.7835302 0.4876611 0.6288587          
#> s3311 0.8787627 0.4652079 0.5826187 0.6093255 0.5045898 0.5997713 0.6174829
phylo_beta(comm_a, phylotree, index = "unifrac", partition = TRUE)
#> $unifrac_turnover
#>           s3293     s3294     s3295     s3296     s3297     s3299     s3300
#> s3294 0.0000000                                                            
#> s3295 0.8073132 0.4958811                                                  
#> s3296 0.8073132 0.8455315 0.8002045                                        
#> s3297 0.8073132 0.7643768 0.7511632 0.5663848                              
#> s3299 0.0000000 0.2504496 0.4726482 0.8967963 0.8734033                    
#> s3300 0.8073132 0.3342216 0.3973158 0.8455315 0.4417410 0.2979991          
#> s3301 0.0000000 0.5890748 0.8961189 0.8961189 0.8961189 0.5890748 0.8961189
#> s3302 0.0000000 0.1447936 0.6516793 0.7629056 0.7629056 0.2992848 0.4701886
#> s3303 0.0000000 0.2260078 0.6681808 0.5447186 0.5447186 0.4463062 0.6681808
#> s3304 0.0000000 0.5085659 0.7603438 0.4281169 0.4281169 0.6276062 0.7603438
#> s3307 0.0000000 0.2504496 0.4509695 0.8554775 0.8734033 0.3273660 0.5796130
#> s3308 0.0000000 0.4151565 0.7743261 0.6120904 0.5020216 0.5940495 0.6550192
#> s3309 0.8614672 0.4745203 0.3519517 0.8771490 0.8771490 0.0000000 0.0000000
#> s3311 0.8073132 0.5085883 0.4926626 0.8011315 0.3958904 0.6400110 0.1771209
#>           s3301     s3302     s3303     s3304     s3307     s3308     s3309
#> s3294                                                                      
#> s3295                                                                      
#> s3296                                                                      
#> s3297                                                                      
#> s3299                                                                      
#> s3300                                                                      
#> s3301                                                                      
#> s3302 0.5890748                                                            
#> s3303 0.5890748 0.0000000                                                  
#> s3304 0.5890748 0.4281169 0.0000000                                        
#> s3307 0.5890748 0.2992848 0.4463062 0.6276062                              
#> s3308 0.5890748 0.3490341 0.0000000 0.0000000 0.5940495                    
#> s3309 0.9237180 0.4745203 0.8274372 0.8771490 0.4745203 0.7241834          
#> s3311 0.8961189 0.5767955 0.5447186 0.6847717 0.6400110 0.7312592 0.6881974
#> 
#> $unifrac_nestedness
#>              s3293        s3294        s3295        s3296        s3297
#> s3294 0.7244274422                                                    
#> s3295 0.1269756551 0.0567011051                                       
#> s3296 0.1169768154 0.0009356351 0.0195542662                          
#> s3297 0.1045564369 0.0275006933 0.0515470019 0.0546538586             
#> s3299 0.7413339120 0.0405381217 0.0363079673 0.0041842501 0.0179458246
#> s3300 0.1321345100 0.1273419668 0.0442141069 0.0226394254 0.1692813843
#> s3301 0.4175095915 0.1808060435 0.0465299335 0.0390580602 0.0301627408
#> s3302 0.6612376831 0.1499994087 0.0791892002 0.0279964144 0.0018489442
#> s3303 0.4470198682 0.3651004752 0.1567644247 0.1901562694 0.1466619298
#> s3304 0.5976291324 0.1255453444 0.0729627260 0.1481542411 0.0786406409
#> s3307 0.7566520019 0.0778134833 0.0132250457 0.0110293852 0.0220598565
#> s3308 0.6908929977 0.0514363710 0.0360976381 0.0275044688 0.0288768238
#> s3309 0.0622250639 0.1433510048 0.2461403065 0.0259176406 0.0139939561
#> s3311 0.1173757100 0.0015472419 0.0586565065 0.0007476021 0.0866428278
#>              s3299        s3300        s3301        s3302        s3303
#> s3294                                                                 
#> s3295                                                                 
#> s3296                                                                 
#> s3297                                                                 
#> s3299                                                                 
#> s3300 0.1043558855                                                    
#> s3301 0.1927158210 0.0504992869                                       
#> s3302 0.1460509348 0.1624987540 0.1383482374                          
#> s3303 0.2597867107 0.1699388332 0.0149090722 0.3873879053             
#> s3304 0.1027823812 0.0842559769 0.0986238847 0.0735422799 0.2723592686
#> s3307 0.0336391580 0.0364837235 0.2037188872 0.1752116591 0.2752384775
#> s3308 0.0489400524 0.0787981093 0.1578818540 0.0477705065 0.4410160791
#> s3309 0.3708063522 0.4779273872 0.0139774691 0.0736050568 0.0290385841
#> s3311 0.0163283541 0.1717459573 0.0393507046 0.0582104696 0.1915531397
#>              s3304        s3307        s3308        s3309
#> s3294                                                    
#> s3295                                                    
#> s3296                                                    
#> s3297                                                    
#> s3299                                                    
#> s3300                                                    
#> s3301                                                    
#> s3302                                                    
#> s3303                                                    
#> s3304                                                    
#> s3307 0.1152895118                                       
#> s3308 0.2317858296 0.0648048284                          
#> s3309 0.0014795019 0.1810875294 0.0479630234             
#> s3311 0.0724716022 0.0307230255 0.0185621063 0.0753134221
#> 
#> $unifrac
#>           s3293     s3294     s3295     s3296     s3297     s3299     s3300
#> s3294 0.7244274                                                            
#> s3295 0.9342889 0.5525822                                                  
#> s3296 0.9242900 0.8464671 0.8197587                                        
#> s3297 0.9118697 0.7918775 0.8027102 0.6210386                              
#> s3299 0.7413339 0.2909878 0.5089562 0.9009806 0.8913491                    
#> s3300 0.9394477 0.4615636 0.4415299 0.8681709 0.6110224 0.4023550          
#> s3301 0.4175096 0.7698808 0.9426488 0.9351769 0.9262816 0.7817906 0.9466182
#> s3302 0.6612377 0.2947930 0.7308685 0.7909020 0.7647545 0.4453358 0.6326874
#> s3303 0.4470199 0.5911083 0.8249452 0.7348748 0.6913805 0.7060929 0.8381196
#> s3304 0.5976291 0.6341113 0.8333065 0.5762712 0.5067576 0.7303886 0.8445997
#> s3307 0.7566520 0.3282631 0.4641946 0.8665069 0.8954631 0.3610052 0.6160967
#> s3308 0.6908930 0.4665929 0.8104238 0.6395949 0.5308985 0.6429895 0.7338173
#> s3309 0.9236922 0.6178713 0.5980920 0.9030666 0.8911429 0.3708064 0.4779274
#> s3311 0.9246889 0.5101356 0.5513191 0.8018791 0.4825332 0.6563393 0.3488669
#>           s3301     s3302     s3303     s3304     s3307     s3308     s3309
#> s3294                                                                      
#> s3295                                                                      
#> s3296                                                                      
#> s3297                                                                      
#> s3299                                                                      
#> s3300                                                                      
#> s3301                                                                      
#> s3302 0.7274230                                                            
#> s3303 0.6039839 0.3873879                                                  
#> s3304 0.6876987 0.5016592 0.2723593                                        
#> s3307 0.7927937 0.4744965 0.7215447 0.7428958                              
#> s3308 0.7469567 0.3968046 0.4410161 0.2317858 0.6588543                    
#> s3309 0.9376955 0.5481253 0.8564758 0.8786285 0.6556078 0.7721464          
#> s3311 0.9354696 0.6350060 0.7362717 0.7572433 0.6707340 0.7498213 0.7635108
#> 
phylo_beta(comm_a, phylotree, index = c("phylosor", "unifrac"), pairwise = FALSE)
#>  phylosor   unifrac 
#> 0.8232123 0.9030351 
phylo_beta(comm_a, phylotree, abundance = TRUE, partition = TRUE)
#> $phylosor_balanced
#>            s3293      s3294      s3295      s3296      s3297      s3299
#> s3294 0.00000000                                                       
#> s3295 0.67688620 0.28334730                                            
#> s3296 0.67688620 0.66907254 0.64937528                                 
#> s3297 0.67688620 0.62526350 0.60369082 0.49995918                      
#> s3299 0.00000000 0.20813772 0.26520707 0.77589422 0.69348505           
#> s3300 0.67688620 0.23131736 0.21322094 0.65338374 0.37061677 0.16027545
#> s3301 0.00000000 0.17919162 0.68685627 0.76904194 0.77550900 0.51763472
#> s3302 0.00000000 0.23754919 0.34082978 0.37554407 0.38212662 0.25251583
#> s3303 0.00000000 0.07679641 0.52805388 0.48646708 0.49508983 0.39878442
#> s3304 0.00000000 0.27338442 0.48632334 0.31817966 0.32335332 0.46657723
#> s3307 0.00000000 0.15916168 0.22661550 0.68668716 0.70299458 0.29878350
#> s3308 0.00000000 0.29706587 0.61513820 0.61172955 0.53161733 0.55098157
#> s3309 0.75664675 0.31272884 0.07420958 0.65439781 0.62806761 0.00000000
#> s3311 0.67688620 0.28903592 0.30034133 0.70851548 0.46489386 0.24114252
#>            s3300      s3301      s3302      s3303      s3304      s3307
#> s3294                                                                  
#> s3295                                                                  
#> s3296                                                                  
#> s3297                                                                  
#> s3299                                                                  
#> s3300                                                                  
#> s3301 0.68685627                                                       
#> s3302 0.19543627 0.60628746                                            
#> s3303 0.52805388 0.26946108 0.26946109                                 
#> s3304 0.48632334 0.37131737 0.32335331 0.00000000                      
#> s3307 0.33440909 0.37131737 0.26745937 0.17315568 0.35212095           
#> s3308 0.52271304 0.17919162 0.26387940 0.00000000 0.00000000 0.56458316
#> s3309 0.00000000 0.79544914 0.37555177 0.69483236 0.70339045 0.10809239
#> s3311 0.18767067 0.68685627 0.30791703 0.45125747 0.44024549 0.51210021
#>            s3308      s3309
#> s3294                      
#> s3295                      
#> s3296                      
#> s3297                      
#> s3299                      
#> s3300                      
#> s3301                      
#> s3302                      
#> s3303                      
#> s3304                      
#> s3307                      
#> s3308                      
#> s3309 0.60651842           
#> s3311 0.57498848 0.27145510
#> 
#> $phylosor_gradient
#>              s3293        s3294        s3295        s3296        s3297
#> s3294 8.000000e-01                                                    
#> s3295 2.908024e-01 2.559474e-01                                       
#> s3296 2.734040e-01 4.727535e-02 7.917333e-02                          
#> s3297 2.692615e-01 3.747365e-02 1.056825e-01 2.174091e-02             
#> s3299 9.354839e-01 4.263874e-01 1.649535e-01 9.604534e-02 1.420435e-01
#> s3300 3.022677e-01 4.139060e-01 1.766239e-01 1.485498e-01 2.916654e-01
#> s3301 6.000000e-01 3.156955e-01 2.042242e-01 1.154790e-01 1.047625e-01
#> s3302 7.500000e-01 9.530635e-02 3.042324e-01 1.643305e-01 1.373052e-01
#> s3303 5.000000e-01 4.616018e-01 3.432335e-01 3.081198e-01 2.885201e-01
#> s3304 6.666667e-01 2.076045e-01 2.996447e-01 2.807495e-01 2.537425e-01
#> s3307 9.000000e-01 3.002994e-01 4.738290e-09 7.074807e-02 7.920145e-02
#> s3308 8.571429e-01 1.278062e-01 7.216159e-02 1.553082e-02 3.903189e-02
#> s3309 1.825149e-01 8.590890e-02 4.272879e-01 9.094794e-02 8.265164e-02
#> s3311 2.827246e-01 1.777410e-01 8.231279e-02 3.238717e-02 8.232403e-02
#>              s3299        s3300        s3301        s3302        s3303
#> s3294                                                                 
#> s3295                                                                 
#> s3296                                                                 
#> s3297                                                                 
#> s3299                                                                 
#> s3300 1.176620e-09                                                    
#> s3301 3.688676e-01 2.394629e-01                                       
#> s3302 4.646523e-01 5.001342e-01 1.073761e-01                          
#> s3303 4.919037e-01 3.861377e-01 1.043627e-01 2.922156e-01             
#> s3304 3.810163e-01 3.669119e-01 6.985362e-02 1.127744e-01 2.500000e-01
#> s3307 1.574159e-01 1.494184e-01 4.100104e-01 3.380957e-01 6.013413e-01
#> s3308 1.775189e-01 1.886948e-01 4.345456e-01 2.208362e-01 6.250000e-01
#> s3309 6.216216e-01 6.216216e-01 5.578660e-02 2.019174e-09 1.220671e-01
#> s3311 2.529525e-01 2.707764e-01 1.812937e-01 2.516665e-01 3.658284e-01
#>              s3304        s3307        s3308        s3309
#> s3294                                                    
#> s3295                                                    
#> s3296                                                    
#> s3297                                                    
#> s3299                                                    
#> s3300                                                    
#> s3301                                                    
#> s3302                                                    
#> s3303                                                    
#> s3304                                                    
#> s3307 3.779295e-01                                       
#> s3308 4.444444e-01 8.164066e-02                          
#> s3309 4.943493e-02 4.116497e-01 1.180445e-01             
#> s3311 2.798773e-01 5.739998e-02 3.035797e-02 2.649254e-01
#> 
#> $phylosor
#>           s3293     s3294     s3295     s3296     s3297     s3299     s3300
#> s3294 0.8000000                                                            
#> s3295 0.9676886 0.5392947                                                  
#> s3296 0.9502902 0.7163479 0.7285486                                        
#> s3297 0.9461477 0.6627371 0.7093733 0.5217001                              
#> s3299 0.9354839 0.6345251 0.4301606 0.8719396 0.8355286                    
#> s3300 0.9791539 0.6452234 0.3898448 0.8019336 0.6622822 0.1602755          
#> s3301 0.6000000 0.4948871 0.8910804 0.8845210 0.8802715 0.8865023 0.9263191
#> s3302 0.7500000 0.3328555 0.6450622 0.5398746 0.5194318 0.7171682 0.6955705
#> s3303 0.5000000 0.5383982 0.8712874 0.7945868 0.7836099 0.8906881 0.9141916
#> s3304 0.6666667 0.4809889 0.7859681 0.5989292 0.5770958 0.8475935 0.8532352
#> s3307 0.9000000 0.4594611 0.2266155 0.7574352 0.7821960 0.4561994 0.4838274
#> s3308 0.8571429 0.4248721 0.6872998 0.6272604 0.5706492 0.7285005 0.7114079
#> s3309 0.9391617 0.3986377 0.5014975 0.7453458 0.7107192 0.6216216 0.6216216
#> s3311 0.9596108 0.4667769 0.3826541 0.7409026 0.5472179 0.4940950 0.4584471
#>           s3301     s3302     s3303     s3304     s3307     s3308     s3309
#> s3294                                                                      
#> s3295                                                                      
#> s3296                                                                      
#> s3297                                                                      
#> s3299                                                                      
#> s3300                                                                      
#> s3301                                                                      
#> s3302 0.7136636                                                            
#> s3303 0.3738238 0.5616767                                                  
#> s3304 0.4411710 0.4361278 0.2500000                                        
#> s3307 0.7813278 0.6055551 0.7744970 0.7300504                              
#> s3308 0.6137372 0.4847156 0.6250000 0.4444444 0.6462238                    
#> s3309 0.8512357 0.3755518 0.8168994 0.7528254 0.5197421 0.7245629          
#> s3311 0.8681500 0.5595836 0.8170858 0.7201227 0.5695002 0.6053464 0.5363805
#> 
phylo_beta(comm_a, phylotree, index = "unifrac", abundance = TRUE)
#>           s3293     s3294     s3295     s3296     s3297     s3299     s3300
#> s3294 0.5243114                                                            
#> s3295 0.8183171 0.3750804                                                  
#> s3296 0.8751098 0.7379631 0.7024106                                        
#> s3297 0.8352314 0.6521225 0.6801777 0.5379425                              
#> s3299 0.7447904 0.3175569 0.2763696 0.7863547 0.7183764                    
#> s3300 0.7860360 0.2731850 0.2464072 0.7303769 0.5871454 0.1602755          
#> s3301 0.1791916 0.5243114 0.8183171 0.8751098 0.8352314 0.7447904 0.7860360
#> s3302 0.6928999 0.2991146 0.5131858 0.5388993 0.4923887 0.4426809 0.3721181
#> s3303 0.2694611 0.4075090 0.7154397 0.6056487 0.6006778 0.6763797 0.6616473
#> s3304 0.4587305 0.3885749 0.6911882 0.4953493 0.5006097 0.6521282 0.6393898
#> s3307 0.7667949 0.3879042 0.2266155 0.7280395 0.7328554 0.3305326 0.3716344
#> s3308 0.4049378 0.3479070 0.6910933 0.6276506 0.5688603 0.6345104 0.6026602
#> s3309 0.8009923 0.4179111 0.4307251 0.7906325 0.7102497 0.2348161 0.2429284
#> s3311 0.7659880 0.3955437 0.3795900 0.7285499 0.5622003 0.4038288 0.3517904
#>           s3301     s3302     s3303     s3304     s3307     s3308     s3309
#> s3294                                                                      
#> s3295                                                                      
#> s3296                                                                      
#> s3297                                                                      
#> s3299                                                                      
#> s3300                                                                      
#> s3301                                                                      
#> s3302 0.6928999                                                            
#> s3303 0.2694611 0.4234389                                                  
#> s3304 0.4587305 0.3695466 0.1892695                                        
#> s3307 0.7667949 0.4509135 0.6998522 0.6844163                              
#> s3308 0.4049378 0.4618889 0.2172575 0.1323012 0.6740893                    
#> s3309 0.8009923 0.3755518 0.7246117 0.7123242 0.3834064 0.6893786          
#> s3311 0.7659880 0.5005740 0.6367006 0.6124491 0.5567712 0.6156757 0.5658714
set.seed(1)
head(phylo_beta(comm_a, phylotree, index = "all", long = TRUE, reps = 100))
#> Dropping tips from the phylogeny that are not in the community data
#>   site1 site2  phylosor   unifrac       pcd
#> 1 s3293 s3294 0.5679234 0.7244274 0.9781296
#> 2 s3293 s3295 0.8766812 0.9342889 1.1644848
#> 3 s3293 s3296 0.8592372 0.9242900 1.1474093
#> 4 s3293 s3297 0.8380151 0.9118697 1.1523071
#> 5 s3293 s3299 0.5889838 0.7413339 0.9943969
#> 6 s3293 s3300 0.8858099 0.9394477 1.1696856
```
