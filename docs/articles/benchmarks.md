# Performance benchmark

## Benchmark for phylogenetic diversity functions

All the benchmarks of this vignette were run in December 2026 with phyr
1.9.9, on a MacBook Pro (Apple M1 Pro, 32 GB of memory) with R 4.6.0 and
Apple’s Accelerate BLAS library. Those of this section are compared with
picante 1.8.4 and betapart 1.6.1. Times are elapsed seconds per call;
calls of less than a second were repeated and their mean taken.

### Simulated data

Community data: `nsite` sites and `nspp` species (with a random tree),
each species present in a site with probability `p`, with abundances of
1 plus a Poisson variable of mean 2.

``` r

library(phyr)
sim <- function(nspp, nsite, p = 0.2, seed = 1) {
  set.seed(seed)
  tree <- ape::rtree(nspp)
  comm <- matrix(rbinom(nspp * nsite, 1, p) * (1 + rpois(nspp * nsite, 2)), nsite, nspp,
                 dimnames = list(paste0("site_", 1:nsite), tree$tip.label))
  list(tree = tree, comm = comm, pa = (comm > 0) * 1)
}
```

### PSV family and PCD

``` r

s <- sim(2000, 100)
psv(s$pa, s$tree)      # picante::psv(s$pa, s$tree)
pse(s$comm, s$tree)    # picante::pse(s$comm, s$tree)
psc(s$pa, s$tree)      # picante::psc(s$pa, s$tree)
psd(s$comm, s$tree)    # picante::psd(s$comm, s$tree)
s <- sim(500, 30)
pcd(s$pa, s$tree, reps = 1000)  # picante::pcd(s$pa, s$tree, reps = 1000)
```

| Function | Species | Sites | phyr | picante |
|----|---:|---:|---:|---:|
| [`psv()`](https://daijiang.github.io/phyr/reference/psd.md) | 500 | 100 | 0.0047 | 0.67 |
| [`pse()`](https://daijiang.github.io/phyr/reference/psd.md) | 500 | 100 | 0.0037 | 0.009 |
| [`psc()`](https://daijiang.github.io/phyr/reference/psd.md) | 500 | 100 | 0.0031 | 0.042 |
| [`psd()`](https://daijiang.github.io/phyr/reference/psd.md) | 500 | 100 | 0.0044 | 1.36 |
| [`psv()`](https://daijiang.github.io/phyr/reference/psd.md) | 2000 | 100 | 0.024 | 33.5 |
| [`pse()`](https://daijiang.github.io/phyr/reference/psd.md) | 2000 | 100 | 0.026 | 0.12 |
| [`psc()`](https://daijiang.github.io/phyr/reference/psd.md) | 2000 | 100 | 0.032 | 0.38 |
| [`psd()`](https://daijiang.github.io/phyr/reference/psd.md) | 2000 | 100 | 0.037 | 66.8 |
| [`pcd()`](https://daijiang.github.io/phyr/reference/pcd.md) | 100 | 30 | 0.0032 | 1.06 |
| [`pcd()`](https://daijiang.github.io/phyr/reference/pcd.md) | 500 | 30 | 0.033 | 14.4 |

Time (seconds).
[`psv()`](https://daijiang.github.io/phyr/reference/psd.md) and
[`psd()`](https://daijiang.github.io/phyr/reference/psd.md) also compute
the expected variances of PSV and PSR, which take most of the time of
picante. PSV, PSE and PSC are the same as those of picante, within
3e-15; the expected variances are not, as those of picante are wrong
(see [`?psv`](https://daijiang.github.io/phyr/reference/psd.md)).

### Standardized effect sizes of PD, MPD and MNTD

[`pd()`](https://daijiang.github.io/phyr/reference/pd.md) and
[`mpd()`](https://daijiang.github.io/phyr/reference/mpd.md) compute the
mean and standard deviation of PD and MPD under the null model exactly,
from the phylogeny; picante estimates them from randomizations (999
here). For MNTD, which has no exact values,
[`phylo_alpha()`](https://daijiang.github.io/phyr/reference/phylo_alpha.md)
uses randomizations too, with the same null model (`"taxa.labels"`).

``` r

s <- sim(1000, 100, p = 0.1)
D <- ape::cophenetic.phylo(s$tree)
pd(s$pa, s$tree)                                  # picante::ses.pd(s$pa, s$tree, runs = 999)
mpd(s$pa, s$tree)                                 # picante::ses.mpd(s$pa, D, runs = 999)
phylo_alpha(s$pa, s$tree, "mntd", standardize = TRUE,
            reps = 999)                           # picante::ses.mntd(s$pa, D, runs = 999)
```

| Index | Species | Sites |   phyr | picante |
|-------|--------:|------:|-------:|--------:|
| PD    |     500 |   100 | 0.0039 |    86.2 |
| PD    |    1000 |   100 | 0.0075 |     172 |
| MPD   |     500 |   100 | 0.0026 |    4.78 |
| MPD   |    1000 |   100 | 0.0069 |    12.9 |
| MNTD  |     500 |   100 |   0.51 |    12.9 |
| MNTD  |    1000 |   100 |   1.36 |    30.6 |

Time (seconds). PD, MPD and MNTD are the same as those of picante,
within 6e-14; for PD and MPD, phyr is 1,800 to 23,000 times faster, and
its standardized effect sizes have no random error.

### Beta diversity

[`phylo_beta()`](https://daijiang.github.io/phyr/reference/phylo_beta.md)
gets the shared branch lengths of all pairs of sites from one pass over
the phylogeny, and computes PhyloSor and UniFrac with their turnover and
nestedness parts from them; picante and betapart prune the phylogeny for
each pair of sites.

``` r

s <- sim(2000, 100, p = 0.1)
phylo_beta(s$pa, s$tree, c("phylosor", "unifrac"), partition = TRUE)
picante::phylosor(s$pa, s$tree)
picante::unifrac(s$pa, s$tree)
betapart::phylo.beta.pair(s$pa, s$tree)
```

| Species | Sites | phyr (both, with parts) | picante PhyloSor | picante UniFrac | betapart PhyloSor (with parts) |
|---:|---:|---:|---:|---:|---:|
| 500 | 100 | 0.0032 | 5.89 | 5.87 | 5.99 |
| 2000 | 100 | 0.011 | 30.8 | 30.6 | 30.5 |

Time (seconds). The values are the same, within 2e-16 (1 - PhyloSor for
picante, which returns the similarity).

### Large data

phyr only, as picante and betapart would take hours:

``` r

s <- sim(20000, 500, p = 0.01)
pd(s$pa, s$tree)
phylo_beta(s$pa, s$tree, c("phylosor", "unifrac"), partition = TRUE)
phylo_beta(s$comm, s$tree, c("phylosor", "unifrac"), abundance = TRUE)
s <- sim(4000, 1000, p = 0.02)
mpd(s$pa, s$tree)
psd(s$comm, s$tree)
phylo_alpha(s$comm, s$tree, "all", standardize = TRUE)
phylo_alpha(s$comm, s$tree, "all", standardize = TRUE, reps = 999)
```

| Function | Species | Sites | phyr |
|----|---:|---:|---:|
| [`pd()`](https://daijiang.github.io/phyr/reference/pd.md), with exact standardized effect sizes | 20,000 | 500 | 0.40 |
| [`phylo_beta()`](https://daijiang.github.io/phyr/reference/phylo_beta.md), PhyloSor and UniFrac with parts | 20,000 | 500 | 0.33 |
| [`phylo_beta()`](https://daijiang.github.io/phyr/reference/phylo_beta.md), abundance-weighted PhyloSor and weighted UniFrac | 20,000 | 500 | 0.50 |
| [`mpd()`](https://daijiang.github.io/phyr/reference/mpd.md), with exact standardized effect sizes | 4000 | 1000 | 0.13 |
| [`psd()`](https://daijiang.github.io/phyr/reference/psd.md), with expected variances | 4000 | 1000 | 0.14 |
| [`phylo_alpha()`](https://daijiang.github.io/phyr/reference/phylo_alpha.md), all 9 indices, exact standardized effect sizes | 4000 | 1000 | 0.40 |
| [`phylo_alpha()`](https://daijiang.github.io/phyr/reference/phylo_alpha.md), all 9 indices, with 999 randomizations for PE, MNTD, VPD, PSE and PSC | 4000 | 1000 | 102 |

Time (seconds).

## Benchmark for `pglmm()`

The benchmarks below were run on the same computer, with lme4 2.1.0 and
glmmTMB 1.1.15.2. Each model was fitted once, in a new R session, one at
a time; times are elapsed seconds, and memory is the largest amount of
physical memory that the R session used at once (its maximum resident
set size; about 0.25 GB with the packages loaded and small data).

This vignette is about speed. For why phylogenetic random terms matter
(without them, tests of the effects of traits on community composition
reject a true null hypothesis far too often), see Li, D. & Ives, A. R.
(2017) The statistical need to include phylogeny in trait-based analyses
of community composition. *Methods in Ecology and Evolution*, 8,
1192–1199,
[doi:10.1111/2041-210X.12767](https://doi.org/10.1111/2041-210X.12767).

### Simulated data

Community data: `nsp` species (with a coalescent tree) at 20 sites, with
80% of the combinations of species and sites observed, a covariate `x`,
and phylogenetic and non-phylogenetic variation among species, variation
among sites, and phylogenetic variation of species within sites. The
phylogenetic effects are simulated along the tree (Brownian motion), so
that large trees do not need the covariance matrix of the species.

``` r

sim_data <- function(nsp, nsite = 20, seed = 1) {
  set.seed(seed)
  phy <- ape::rcoal(nsp, tip.label = paste0("sp", 1:nsp))
  h <- max(ape::node.depth.edgelength(phy))
  bm <- function(sd) ape::rTraitCont(phy, sigma = sd / sqrt(h))[phy$tip.label]
  d <- expand.grid(sp = phy$tip.label, site = paste0("s", 1:nsite), stringsAsFactors = FALSE)
  d <- d[sort(sample(nrow(d), round(0.8 * nrow(d)))), ]
  i <- match(d$sp, phy$tip.label)
  j <- match(d$site, paste0("s", 1:nsite))
  u_phy <- bm(0.5)
  u_sp <- rnorm(nsp, sd = 0.3)
  u_site <- rnorm(nsite, sd = 0.5)
  u_nested <- sapply(1:nsite, function(k) bm(0.3)) # one column per site
  d$x <- rnorm(nrow(d))
  eta <- 0.3 * d$x + u_phy[i] + u_sp[i] + u_site[j] + u_nested[cbind(i, j)]
  d$y <- eta + rnorm(nrow(d))
  d$pa <- rbinom(nrow(d), 1, plogis(eta - 0.5))
  d$count <- rpois(nrow(d), exp(eta - 0.5))
  list(d = d, phy = phy)
}
```

### Comparison with lme4 and glmmTMB

Models without phylogeny, `(1 | sp) + (1 | site)`, fitted by maximum
likelihood with
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md),
[`lme4::lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html) and
[`lme4::glmer()`](https://rdrr.io/pkg/lme4/man/glmer.html), and
`glmmTMB()`:

``` r

s <- sim_data(5000)
d <- s$d
pglmm(pa ~ x + (1 | sp) + (1 | site), data = d, family = "binomial", REML = FALSE,
      add.obs.re = FALSE)
lme4::glmer(pa ~ x + (1 | sp) + (1 | site), data = d, family = "binomial")
glmmTMB::glmmTMB(pa ~ x + (1 | sp) + (1 | site), data = d, family = "binomial")
```

| Species | Observations | Family   | phyr | lme4 | glmmTMB |
|--------:|-------------:|----------|-----:|-----:|--------:|
|    1000 |       16,000 | gaussian | 0.12 | 0.12 |    0.79 |
|    1000 |       16,000 | binomial | 0.28 | 1.50 |    0.90 |
|    1000 |       16,000 | poisson  | 0.30 | 1.52 |    0.73 |
|    2000 |       32,000 | gaussian | 0.16 | 0.24 |    1.53 |
|    2000 |       32,000 | binomial | 0.43 | 3.24 |    1.72 |
|    2000 |       32,000 | poisson  | 0.53 | 3.27 |    1.35 |
|    5000 |       80,000 | gaussian | 0.45 | 0.60 |    4.03 |
|    5000 |       80,000 | binomial | 1.14 | 9.26 |    4.23 |
|    5000 |       80,000 | poisson  | 1.39 | 10.5 |    4.25 |

Time (seconds). With 5000 species, the R sessions used 0.5 to 0.6 GB of
memory with phyr and lme4, and 0.9 to 1.2 GB with glmmTMB. The three
packages give the same estimates: the log-likelihoods agree to 1e-7 and
the slopes to 4e-6, and the standard errors of the slopes of phyr and
glmmTMB to 4e-7 (relative). Those of lme4 agree to 1e-4, except for
binomial models, where they are up to 1.6% smaller (they are computed
differently).

Models with a phylogenetic term, `(1 | sp__) + (1 | site)` in phyr,
which is `(1 | sp) + propto(0 + sp | g, C) + (1 | site)` in glmmTMB
(with `g` a factor with one level and `C` the phylogenetic covariance
matrix); lme4 cannot fit phylogenetic terms:

``` r

s <- sim_data(5000)
d <- s$d
pglmm(pa ~ x + (1 | sp__) + (1 | site), data = d, family = "binomial",
      cov_ranef = list(sp = s$phy), REML = FALSE, add.obs.re = FALSE)
d$spf <- factor(d$sp, levels = s$phy$tip.label)
d$g <- factor(1)
C <- ape::vcv(s$phy)
glmmTMB::glmmTMB(pa ~ x + (1 | spf) + propto(0 + spf | g, C) + (1 | site),
                 data = d, family = "binomial")
```

| Species | Observations | Family | phyr | glmmTMB | phyr memory (GB) | glmmTMB memory (GB) |
|---:|---:|----|---:|---:|---:|---:|
| 300 | 4,800 | gaussian | 0.11 | 1.05 | 0.2 | 0.5 |
| 300 | 4,800 | binomial | 0.30 | 1.26 | 0.3 | 0.5 |
| 300 | 4,800 | poisson | 0.29 | 0.93 | 0.3 | 0.5 |
| 1000 | 16,000 | gaussian | 0.20 | 11.7 | 0.3 | 2.1 |
| 1000 | 16,000 | binomial | 0.60 | 10.9 | 0.3 | 2.0 |
| 1000 | 16,000 | poisson | 0.56 | 11.6 | 0.3 | 2.0 |
| 2000 | 32,000 | gaussian | 0.33 | 73.6 | 0.3 | 6.6 |
| 2000 | 32,000 | binomial | 1.29 | 65.8 | 0.4 | 7.2 |
| 2000 | 32,000 | poisson | 1.42 | 63.4 | 0.4 | 7.2 |
| 5000 | 80,000 | gaussian | 0.96 | 792 | 0.6 | 13.1 |
| 5000 | 80,000 | binomial | 3.19 | 701 | 0.7 | 9.6 |
| 5000 | 80,000 | poisson | 3.17 | 718 | 0.7 | 10.7 |

Time (seconds) and memory. glmmTMB works with the dense covariance
matrix of the species, so its time and memory grow much faster than the
number of species, while phyr uses the sparse precision matrix of the
phylogeny (`sparse = TRUE`, the default): with 5000 species, phyr is
about 220 to 820 times faster, with less than a tenth of the memory. The
estimates are the same: log-likelihoods within 6e-7, slopes within 3e-6,
and standard errors within 2e-7 (relative).

### Large phylogenies

The full model of the simulated data,
`y ~ x + (1 | sp__) + (1 | site) + (1 | sp__@site)`, fitted by REML,
with the Laplace approximation for binomial and poisson models and the
sparse code:

``` r

s <- sim_data(10000)
pglmm(pa ~ x + (1 | sp__) + (1 | site) + (1 | sp__@site), data = s$d,
      family = "binomial", cov_ranef = list(sp = s$phy), REML = TRUE)
```

| Species | Observations | gaussian | binomial | poisson | Memory (GB) |
|--------:|-------------:|---------:|---------:|--------:|------------:|
|    1000 |       16,000 |     2.17 |     4.63 |    3.52 |  0.4 to 0.5 |
|    2000 |       32,000 |     3.72 |     6.01 |    6.59 |  0.7 to 0.9 |
|    5000 |       80,000 |     8.89 |     17.1 |    20.3 |  1.2 to 1.9 |
|   10000 |      160,000 |     22.8 |     32.0 |    49.4 |  2.2 to 2.9 |

Time (seconds) and memory: time and memory grow about linearly with the
number of species. The nested term `(1 | sp__@site)` (the phylogeny of
the species within each site) is the most costly: without it, the models
with 5000 species of the previous section took 1 to 3 seconds (fitted by
maximum likelihood).

### Dense and sparse code

The same full model, fitted with the sparse code (the default) and with
the dense code (`sparse = FALSE`, the covariance matrices of the
species), and the binomial model by penalized quasi-likelihood
(`method = "PQL"`) and with the Laplace approximation (the default):

| Species | Observations | gaussian, dense | gaussian, sparse | binomial PQL, sparse | binomial Laplace, sparse | Memory, gaussian dense (GB) | Memory, gaussian sparse (GB) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 50 | 800 | 0.38 | 0.15 | 0.21 | 0.30 | 0.3 | 0.2 |
| 100 | 1,600 | 1.72 | 0.25 | 0.82 | 0.96 | 0.5 | 0.2 |
| 200 | 3,200 | 9.51 | 0.46 | 1.27 | 0.82 | 1.5 | 0.3 |
| 400 | 6,400 | 70.0 | 0.96 | 2.88 | 1.44 | 3.3 | 0.3 |
| 1000 | 16,000 |  | 2.17 | 4.43 | 4.63 |  | 0.4 |

Time (seconds) and memory. The dense code was not run with 1000 species,
for which we expect it to need about 20 GB. With up to 400 species, the
dense and the sparse code give the same fits (log-likelihoods within
1e-7, slopes and standard errors within 2e-7, and variances within
3e-5). Use the sparse code for all but the smallest data.

### Small data, all families, and models of space and time

Most data sets are smaller. The table shows the time of phyr (seconds),
and in parentheses how many times longer glmmTMB took (sdmTMB with the
same mesh for the last two models; it has no zero-inflated families, for
which only the time of phyr is given; ordinal models are compared with
[`ordinal::clmm()`](https://rdrr.io/pkg/ordinal/man/clmm.html), ML only,
for the first model), as medians of 12 fits (6 simulated data sets of
400 to 700 observations, ML and REML, one thread). The models are
`(1 | sp) + (1 | site)`; the same with `(0 + x | sp)`;
`(1 | sp__) + (1 | site)`; the same with `(1 | sp__@site)`;
`(1 | sp) + (1 | year__)`; `(1 | sp) + (1 | sp@year__)`; `(1 | site__)`
and `(1 | site__@year__)`, with 40 species (10 and 2 for the last two):

| Family | no phylogeny | slopes | phylogeny | nested | years | years per species | space | space-time |
|----|---:|---:|---:|---:|---:|---:|---:|---:|
| gaussian | 0.01 (3.6) | 0.01 (3.7) | 0.03 (2.3) | 0.10 (2.8) | 0.04 (1.9) | 0.04 (2.0) | 0.10 (6.3) | 0.17 (43) |
| binomial | 0.02 (1.8) | 0.03 (2.0) | 0.09 (0.9) | 0.20 (1.3) | 0.09 (0.9) | 0.11 (1.0) | 0.19 (3.5) | 0.27 (23) |
| poisson | 0.02 (1.6) | 0.03 (1.9) | 0.10 (0.7) | 0.21 (1.5) | 0.09 (0.8) | 0.11 (0.9) | 0.21 (3.0) | 0.30 (24) |
| nbinomial | 0.03 (3.4) | 0.04 (3.4) | 0.09 (1.6) | 0.25 (1.6) | 0.10 (2.0) | 0.15 (1.5) | 0.22 (3.9) | 0.35 (24) |
| Gamma | 0.03 (1.8) | 0.04 (1.9) | 0.08 (1.0) | 0.25 (1.4) | 0.11 (0.9) | 0.15 (0.9) | 0.26 (2.6) | 0.37 (21) |
| beta | 0.04 (4.3) | 0.05 (4.1) | 0.09 (2.2) | 0.35 (1.4) | 0.13 (2.2) | 0.17 (1.7) | 0.31 (3.1) | 0.48 (19) |
| betabinomial | 0.03 (9.7) | 0.04 (9.8) | 0.12 (2.8) | 0.28 (2.6) | 0.13 (4.8) | 0.15 (4.5) | 0.23 (5.3) | 0.35 (24) |
| ordbeta | 0.05 (3.7) | 0.06 (3.9) | 0.12 (1.9) | 0.36 (1.5) | 0.14 (2.2) | 0.18 (1.8) | 0.34 (3.8) | 0.45 (26) |
| ordinal | 0.03 (15) | 0.03 | 0.09 | 0.20 | 0.11 | 0.15 | 0.24 | 0.35 |
| tweedie | 0.04 (2.5) | 0.04 (2.9) | 0.13 (1.1) | 0.28 (1.6) | 0.14 (1.2) | 0.18 (1.2) | 0.24 (4.1) | 0.33 (28) |
| hurdle.Gamma | 0.04 (1.5) | 0.05 (1.4) | 0.09 (0.8) | 0.31 (1.0) | 0.12 (0.7) | 0.18 (0.8) | 0.31 | 0.48 |
| zeroinflated.poisson | 0.03 (1.8) | 0.04 (1.8) | 0.12 (0.7) | 0.28 (1.1) | 0.13 (0.7) | 0.14 (0.9) | 0.34 | 0.38 |
| zeroinflated.nbinomial | 0.05 (2.2) | 0.06 (2.1) | 0.15 (1.2) | 0.36 (1.2) | 0.16 (1.4) | 0.20 (1.3) | 0.38 | 0.57 |

phyr was slower only for some models with a phylogenetic term of 40
species or a temporal term (by at most 0.05 seconds). The ordinal,
Tweedie and hurdle Gamma models were run later; in their 174 pairs of
fits, one had a higher log-likelihood with phyr (by 0.2), and the others
were the same. For the other families, of the 912 pairs of fits, 902 had
the same log-likelihood (within 1e-3) and the same estimates (slopes
within 0.002 standard errors). In three, phyr had a higher
log-likelihood (by 0.1 to 0.9). In six, the range of the spatial term
was at the lower bound of phyr (twice the edges of the mesh, with a
warning; sdmTMB has no bound), with log-likelihoods up to 0.6 lower, and
in one the correlation between years was at its upper bound (0.002
lower).

### Maximum likelihood and Bayesian fits

The model `y ~ x + (1 | sp__) + (1 | site) + (1 | sp__@site)`, fitted by
REML (`bayes = FALSE, REML = TRUE`) and with INLA (`bayes = TRUE`, with
its defaults: `prior = "pc.prior.auto"`, `posterior.sample = TRUE` and
`return.fitted.marginals = TRUE`), for each family, with all the
combinations of species and sites observed. These were run with INLA
25.10.19 (with its default of 10 threads); the data were simulated with
phylogenetic (variance 0.5), species (0.25), site (0.16) and nested
phylogenetic (0.3) effects, a slope of 0.5, and the dispersion
parameters `theta = 2`, `shape = 3`, `phi = 8` (beta and ordered beta)
and 4 (beta-binomial), and `zi = 0.3`:

``` r

fit_reml <- pglmm(y ~ x + (1 | sp__) + (1 | site) + (1 | sp__@site), data = d,
                  family = "nbinomial", cov_ranef = list(sp = phy), REML = TRUE)
fit_bayes <- pglmm(y ~ x + (1 | sp__) + (1 | site) + (1 | sp__@site), data = d,
                   family = "nbinomial", cov_ranef = list(sp = phy), bayes = TRUE)
```

| Family                 |    200 × 25 |    500 × 30 |   1000 × 40 |   2000 × 50 |
|------------------------|------------:|------------:|------------:|------------:|
| gaussian               | 0.15 / 4.54 | 0.47 / 8.45 | 1.04 / 19.6 | 8.36 / 51.2 |
| binomial               | 0.89 / 4.84 | 2.77 / 10.1 | 7.50 / 24.7 | 18.4 / 58.9 |
| poisson                | 0.93 / 5.26 | 3.10 / 11.9 | 6.90 / 25.8 | 21.5 / 74.6 |
| nbinomial              | 1.30 / 5.49 | 3.35 / 13.3 | 8.04 / 32.7 | 22.7 / 87.6 |
| Gamma                  | 1.12 / 5.98 | 3.74 / 20.8 | 9.29 / 51.1 |             |
| beta                   | 1.85 / 6.13 | 6.45 / 17.5 | 15.4 / 37.5 |             |
| betabinomial           | 1.03 / 5.90 | 4.05 / 15.1 | 10.4 / 31.9 |             |
| ordbeta                | 1.76 / 8.82 | 6.69 / 23.3 | 14.5 / 52.5 |             |
| ordinal                | 1.13 / 11.0 | 3.52 / 28.1 | 8.98 / 78.2 |             |
| tweedie                | 1.29 / 6.07 | 3.92 / 12.5 | 9.27 / 28.8 |             |
| hurdle.Gamma           | 1.87 / 6.66 | 5.41 / 17.6 | 12.8 / 35.9 |             |
| zeroinflated.poisson   | 1.30 / 5.86 | 3.57 / 17.1 | 12.4 / 40.9 |  22.9 / 110 |
| zeroinflated.nbinomial | 1.73 / 6.55 | 5.07 / 20.6 | 11.8 / 52.3 |             |
| zeroinflated.binomial  | 1.12 / 6.44 | 3.68 / 21.9 | 9.19 / 42.8 |             |

Time (seconds, REML / `bayes = TRUE`) for species × sites (5000 to
100,000 observations). `bayes = TRUE` took 2 to 6 times as long (8 to 10
times for ordinal models, whose observations are two binary data for
INLA, and 18 to 30 times for gaussian models with up to 1000 species,
whose REML fits with complete data need no factorizations), and the
ratio did not decrease with the size of the data. The estimates were
similar: the slopes agreed within 0.02, and the nested variances within
7%. The posterior means of the phylogenetic and site variances were
within 13% of the REML estimates (most site variances were larger, as
their posteriors are skewed to the right) in 33 of the 38 data sets; in
the other five (gaussian, Gamma and beta-binomial models), one of them
differed by 13 to 41%, in either direction.

With `repulsion = TRUE` and 500 species at 30 sites, REML took 3.5 to
8.3 seconds, and `bayes = TRUE` 2 to 5 times as long (10 to 33 seconds;
the slowest were ordered beta and zero-inflated negative binomial
models).

## Benchmark for `phylo_signal()`

[`phylo_signal()`](https://daijiang.github.io/phyr/reference/phylo_signal.md)
estimates Pagel’s lambda or Blomberg’s K of a trait, optionally with
known standard errors of the species means. It is compared here with
[`phytools::phylosig()`](https://rdrr.io/pkg/phytools/man/phylosig.html),
[`geiger::fitContinuous()`](https://rdrr.io/pkg/geiger/man/fitContinuous.html),
[`phylosignal::phyloSignal()`](https://rdrr.io/pkg/phylosignal/man/phylosignalStats.html),
[`picante::phylosignal()`](https://rdrr.io/pkg/picante/man/phylosignal.html),
[`phylolm::phylolm()`](https://rdrr.io/pkg/phylolm/man/phylolm.html),
[`caper::pgls()`](https://rdrr.io/pkg/caper/man/pgls.html) and
[`nlme::gls()`](https://rdrr.io/pkg/nlme/man/gls.html) with
[`ape::corPagel()`](https://rdrr.io/pkg/ape/man/corPagel.html). Only
phytools and geiger also fit lambda with known standard errors
(`phylolm(..., measurement_error = TRUE)` estimates an unknown error
variance instead, a different model), and only phytools fits K with
them.

The benchmarks were run on the same computer as the others, with
phytools 2.5.2, geiger 2.0.12, phylosignal 1.3.1, picante 1.8.4, phylolm
2.6.5, caper 1.0.4 and nlme 3.1.172, on one core.

### Simulated data

A coalescent tree, a trait that evolved by Brownian motion along the
tree with its branches transformed by Pagel’s lambda, and, for the fits
with measurement error, standard errors between 0.05 and 0.6 with the
corresponding noise added to the trait:

``` r

sim_trait <- function(n, lambda, se = TRUE, seed = 1) {
  set.seed(seed)
  phy <- ape::rcoal(n)
  tl <- phylolm::transf.branch.lengths(phy, "lambda", parameters = list(lambda = lambda))$tree
  x <- ape::rTraitCont(tl, sigma = 1)[phy$tip.label]
  s <- NULL
  if (se) {
    s <- setNames(runif(n, 0.05, 0.6), phy$tip.label)
    x <- x + rnorm(n, 0, s)
  }
  list(phy = phy, x = x, se = s,
       data = data.frame(sp = phy$tip.label, x = unname(x), row.names = phy$tip.label))
}
d <- sim_trait(1000, lambda = 0.6)
```

### Pagel’s lambda

The same model fitted with each package (without `se` for the packages
that do not take it):

``` r

phylo_signal(x, d$phy, se = se, data = cbind(d$data, se = d$se), species = sp)
phytools::phylosig(d$phy, d$x, method = "lambda", se = d$se)
geiger::fitContinuous(d$phy, d$x, SE = d$se, model = "lambda")
phylosignal::phyloSignal(phylobase::phylo4d(d$phy, tip.data = d$data["x"]), methods = "Lambda")
phylolm::phylolm(x ~ 1, data = d$data, phy = d$phy, model = "lambda")
caper::pgls(x ~ 1, caper::comparative.data(d$phy, d$data, "sp"), lambda = "ML")
nlme::gls(x ~ 1, data = d$data, method = "ML",
          correlation = ape::corPagel(0.5, d$phy, form = ~sp, fixed = FALSE))
```

| Species | phyr | phyr, `se` | geiger | geiger, `se` | phylolm | phylosignal | nlme | phytools | phytools, `se` | caper |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1000 | \< 0.01 | 0.03 | 2.0 | 1.0 | 0.06 | 1.8 | 3.9 | 6.3 | 103 | 54 |
| 2000 | \< 0.01 | 0.06 | 2.5 | 2.4 | 0.15 | 9.9 | 43 | 34 | 571 | 237 |
| 5000 | \< 0.01 | 0.15 | 4.9 | 4.5 | 0.30 | 266 | 669 | 356 |  |  |
| 20000 | 0.02 | 0.39 | 22.8 | 15.3 | 1.21 |  |  |  |  |  |

Time (seconds) for one fit, without tests; empty cells were not run, as
the previous size took more than two minutes. phyr, geiger and phylolm
compute the likelihood in time linear in the number of species (without
the covariance matrix of the species); the other packages use the dense
covariance matrix, and their time grows with its cube.

To compare the estimates, the lambda of each package is scored on the
same profile log-likelihood (the likelihood of the model maximized over
the variance and the mean, at that lambda), the one all packages
maximize:

``` r

prof_loglik <- function(lambda, x, phy, se = NULL) {
  C <- ape::vcv(phy)[names(x), names(x)]
  Cl <- lambda * C + (1 - lambda) * diag(diag(C))
  M <- if (is.null(se)) 0 else diag(se[names(x)]^2)
  ll <- function(log_sig2) {
    V <- exp(log_sig2) * Cl + M
    iV <- solve(V)
    a <- sum(iV %*% x) / sum(iV)
    r <- x - a
    -0.5 * (sum(r * (iV %*% r)) + determinant(V)$modulus + length(x) * log(2 * pi))
  }
  optimise(ll, c(-20, 10), maximum = TRUE)$objective
}
```

Across 80 simulated data sets (lambda of 0, 0.3, 0.7 and 1, 10 data sets
each, with 100 and 300 species), the number of data sets where the
estimate of each package is below the maximum (the highest of the valid
estimates of all packages) by more than 0.001 and by more than 1:

| Without measurement error | phyr | geiger | phylolm | caper | phytools | phylosignal | nlme |
|----|---:|---:|---:|---:|---:|---:|---:|
| Failed | 0 | 0 | 0 | 0 | 0 | 0 | 19 |
| Not valid (lambda below 0 or too large) | 0 | 0 | 0 | 0 | 0 | 0 | 9 |
| Below by \> 0.001 | 0 | 11 | 20 | 20 | 37 | 38 | 1 |
| Below by \> 1 | 0 | 1 | 2 | 2 | 9 | 9 | 0 |
| Largest difference | 0 | 2.3 | 2.4 | 2.4 | 9.4 | 8.9 | 0.004 |
| Median time, 300 species (s) | 0.001 | 0.94 | 0.02 | 2.3 | 0.35 | 0.10 | 0.26 |

The estimates agree on average, and all the differences above 0.01 are
in data sets with lambda = 1, where the maximum can be slightly above 1:
lambda can be as large as the height of the tree over the height of its
deepest internal node (for these trees, about 1.00002), and without
measurement error the likelihood rises steeply in that narrow interval,
with a maximum that can be within 1e-9 of its end. geiger, phylolm and
caper keep lambda below 1; phytools and phylosignal search up to the end
with one call to [`optimize()`](https://rdrr.io/r/stats/optimize.html),
whose precision (about 1e-4) is coarser than the interval.
[`phylo_signal()`](https://daijiang.github.io/phyr/reference/phylo_signal.md)
also searches the logarithm of the distance to the largest lambda. nlme
did not converge in 19 data sets, and does not bound lambda: it returned
values below 0 in 8 others, and above the largest lambda in one (where
the covariance matrix is not valid).

| With measurement error                     |     phyr |   geiger | phytools |
|--------------------------------------------|---------:|---------:|---------:|
| Below by \> 0.001                          |        0 |       10 |       15 |
| Below by \> 1                              |        0 |        0 |       13 |
| Largest difference                         |        0 |     0.02 |      137 |
| Mean lambda, true lambda 0 (300 species)   | \< 0.001 | \< 0.001 |    0.200 |
| Mean lambda, true lambda 0.3 (300 species) |    0.202 |    0.202 |    0.378 |
| Median time, 300 species (s)               |    0.018 |     0.54 |      5.5 |

With measurement error, phytools stopped at a local maximum near lambda
= 1 in 13 of the 80 data sets (32 to 137 units of log-likelihood below
the maximum), which biases its mean estimate upwards. The small
differences of geiger are data sets with lambda = 1, whose maximum is
above 1.
[`phylo_signal()`](https://daijiang.github.io/phyr/reference/phylo_signal.md)
evaluates the profile likelihood on a grid of lambda between 0 and the
maximum before refining the best value, so it does not depend on
starting values. For each lambda, it also searches a grid of the
variance, as the likelihood can have several maxima when the standard
errors differ among species.

### Blomberg’s K

``` r

d <- sim_trait(2000, lambda = 0.8, se = FALSE)
phylo_signal(d$x, d$phy, method = "K", nsim = 999)
phytools::phylosig(d$phy, d$x, method = "K", test = TRUE, nsim = 999)
picante::phylosignal(d$x[d$phy$tip.label], d$phy, reps = 999)
phylosignal::phyloSignal(phylobase::phylo4d(d$phy, tip.data = d$data["x"]),
                         methods = "K", reps = 999)
```

| Species | phyr | phylosignal | picante | phytools |
|--------:|-----:|------------:|--------:|---------:|
|     500 | 0.02 |        0.09 |    0.33 |      1.1 |
|    1000 | 0.03 |        0.39 |     2.0 |      4.2 |
|    2000 | 0.06 |         3.2 |    15.9 |     19.4 |

Time (seconds) for K and its randomization test with 999 randomizations,
without measurement error. The four packages give the same K (to 8
significant digits), and P-values that agree within the error of the
randomizations. With measurement error (`se`), K and its test took 0.34
seconds with phyr and 34 seconds with phytools for 300 species (the same
K), and 0.8 and 3.5 seconds with phyr for 1000 and 5000 species.

## Benchmark for `cor_phylo()`

The benchmarks below were run on the same computer, with ape 5.8.1.
[`ape::corphylo()`](https://rdrr.io/pkg/ape/man/corphylo.html) runs
Nelder-Mead once.
[`cor_phylo()`](https://daijiang.github.io/phyr/reference/cor_phylo.md)
computes the log-likelihood from one Cholesky factorization instead of
inverting the covariance matrix, by default uses its analytic gradient
(`method = "lbfgs"`), and restarts the optimizer from its solution until
the log-likelihood stops improving (`restart = TRUE`). For comparison,
it was also run with Nelder-Mead once
(`method = "nelder-mead-r", restart = FALSE`), as ape does.

### Simulated data

Two correlated variates (correlation 0.7) evolving as Ornstein-Uhlenbeck
processes (`d = c(0.3, 0.95)`) along a coalescent tree of `n` species,
with measurement errors (standard errors 0.2 and 1) and a covariate of
the second variate, as in the example of
[`ape::corphylo()`](https://rdrr.io/pkg/ape/man/corphylo.html):

``` r

library(ape)
sim_cp <- function(n, seed = 1) {
  set.seed(seed)
  phy <- rcoal(n, tip.label = 1:n)
  trt_names <- paste0("par", 1:2)
  R <- matrix(c(1, 0.7, 0.7, 1), nrow = 2, ncol = 2)
  d <- c(0.3, 0.95)
  B2 <- 1
  Se <- c(0.2, 1)
  M <- matrix(Se, nrow = n, ncol = 2, byrow = TRUE)
  colnames(M) <- trt_names
  p <- length(d)
  Vphy <- vcv(phy)
  Vphy <- Vphy/max(Vphy)
  Vphy <- Vphy/exp(determinant(Vphy)$modulus[1]/n)
  tau <- diag(Vphy) - Vphy
  C <- matrix(0, nrow = p * n, ncol = p * n)
  for (i in 1:p) for (j in 1:p) {
    Cd <- (d[i]^tau * (d[j]^t(tau)) * (1 - (d[i] * d[j])^Vphy))/(1 - d[i] * d[j])
    C[(n * (i - 1) + 1):(i * n), (n * (j - 1) + 1):(j * n)] <- R[i, j] * Cd
  }
  V <- C + diag(as.numeric(matrix(M^2, ncol = 1)))
  X <- matrix(t(chol(V)) %*% rnorm(2 * n), n, p)
  colnames(X) <- trt_names
  rownames(X) <- rownames(M) <- phy$tip.label
  U <- list(cbind(rnorm(n, mean = 2, sd = 10)))
  names(U) <- trt_names[2]
  X[, 2] <- X[, 2] + B2[1] * U[[1]][, 1] - B2[1] * mean(U[[1]][, 1])
  U2 <- list(NULL, matrix(U[[1]][, 1], nrow = n, ncol = 1,
                          dimnames = list(phy$tip.label, "par2")))
  list(phy = phy, X = X, U = U, U2 = U2, M = M)
}
s <- sim_cp(500)
cor_phylo(variates = s$X, covariates = s$U, meas_errors = s$M,
          phy = s$phy, species = s$phy$tip.label)
corphylo(X = s$X, SeM = s$M, U = s$U2, phy = s$phy, method = "Nelder-Mead")
```

| Species |  phyr | phyr, one run of Nelder-Mead |  ape |
|--------:|------:|-----------------------------:|-----:|
|      50 | 0.020 |                        0.020 | 0.22 |
|     200 |  0.25 |                         0.49 | 5.02 |
|     500 |  3.67 |                         6.37 | 19.4 |

Time (seconds). The estimated correlations of ape are those of phyr with
one run of Nelder-Mead within 0.004. The default of
[`cor_phylo()`](https://daijiang.github.io/phyr/reference/cor_phylo.md)
reaches a log-likelihood at least as high as one run of Nelder-Mead
(higher by up to 2e-4), with estimates that differ by up to 0.003. With
50 species, 20 bootstrap replicates took 0.43 s, and all converged.

### Restarts

On other data, one run of an optimizer can stop far from the optimum.
With the simulation of the tests (`R` with correlations of 0.6, Brownian
motion, measurement errors of 0.2, a covariate of the second variate),
one run of Nelder-Mead stopped at its iteration limit, and one run of
L-BFGS at a worse local optimum with three variates, while L-BFGS with
restarts (the default) and bobyqa with restarts reach the same
log-likelihood (within 0.003):

| Species | Variates | Nelder-Mead, one run: below the optimum | L-BFGS, one run: below the optimum | time, Nelder-Mead, one run | time, L-BFGS, one run | time, default |
|---:|---:|---:|---:|---:|---:|---:|
| 200 | 2 | 30.5 | 0 | 1.66 | 0.35 | 0.46 |
| 500 | 2 | 0.005 | 0 | 12.7 | 2.18 | 3.06 |
| 200 | 3 | 197.5 | 215.1 | 3.82 | 1.17 | 2.34 |

Time (seconds), and units of log-likelihood below the optimum.
