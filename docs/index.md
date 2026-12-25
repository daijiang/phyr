# phyr

phyr fits phylogenetic generalized linear mixed models for communities
and comparative data
([`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md),
[`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)),
estimates correlations among traits accounting for phylogeny
([`cor_phylo()`](https://daijiang.github.io/phyr/reference/cor_phylo.md)),
measures phylogenetic signal
([`phylo_signal()`](https://daijiang.github.io/phyr/reference/phylo_signal.md)),
and computes phylogenetic diversity metrics of communities
([`phylo_alpha()`](https://daijiang.github.io/phyr/reference/phylo_alpha.md),
[`phylo_beta()`](https://daijiang.github.io/phyr/reference/phylo_beta.md)).
See the [articles](https://daijiang.github.io/phyr/articles/) for
examples, and the
[NEWS](https://daijiang.github.io/phyr/news/index.html) for the changes
of each version.

# Installation

To install the released version from CRAN:

``` r

install.packages("phyr")
```

To install the development version:

``` r

options(repos = c(
  phyr = 'https://daijiang.r-universe.dev',
  CRAN = 'https://cloud.r-project.org'))
install.packages('phyr')

# or
remotes::install_github("daijiang/phyr")
```

Bayesian models (`pglmm(bayes = TRUE)`) need the INLA package, which is
not on CRAN:

``` r

install.packages("INLA", repos = c(getOption("repos"),
  INLA = "https://inla.r-inla-download.org/R/stable"), dep = TRUE)
```

# Main functions

The phyr package has four groups of functions:

1.  community phylogenetic diversity metrics:
    [`phylo_alpha()`](https://daijiang.github.io/phyr/reference/phylo_alpha.md)
    (PD, phylogenetic endemism, MPD, MNTD, VPD, PSV, PSR, PSE, PSC, with
    exact or randomized standardized effect sizes) and
    [`phylo_beta()`](https://daijiang.github.io/phyr/reference/phylo_beta.md)
    (PhyloSor, UniFrac, weighted UniFrac and PCD, with their turnover
    and nestedness parts), and functions for single indices (`pd`,
    `mpd`, `psv`, `psr`, `pse`, `psc`, `pcd`, etc.), in C++. See the
    article [“Phylogenetic diversity: alpha and
    beta”](https://daijiang.github.io/phyr/articles/phylo-diversity.html).
2.  models to estimate correlation between functional traits while
    accounting for phylogenetic relationships (`cor_phylo`), which was
    included in the `ape` package originally. It has new syntax, much
    improved performance (C++), and an option for bootstrapping.
3.  phylogenetic generalized linear mixed models (`pglmm`), which was
    originally included in the `pez` package. It has a model formula
    syntax similar to that of `lme4`, maximum likelihood fits with
    sparse matrices that scale to tens of thousands of species, and a
    Bayesian model fitting framework based on INLA.
    - Gaussian, binomial (logit, probit and cloglog links), poisson,
      negative binomial (`"nbinomial"`), Gamma, beta, beta-binomial, and
      zero-inflated poisson, negative binomial and binomial families,
      with maximum likelihood (the Laplace approximation for the
      non-gaussian families) or with INLA (`bayes = TRUE`); the maximum
      likelihood estimates are those of
      [`lme4::glmer()`](https://rdrr.io/pkg/lme4/man/glmer.html) and
      `glmmTMB()` (see the table of families in the vignette [“Usage of
      pglmm()”](https://daijiang.github.io/phyr/articles/pglmm.html)).
    - Random terms that follow phylogenies (one or two, also nested in
      sites), autocorrelation in space
      ([`pglmm_mesh()`](https://daijiang.github.io/phyr/reference/pglmm_mesh.md))
      and time
      ([`pglmm_ar1()`](https://daijiang.github.io/phyr/reference/pglmm_ar1.md)),
      and both (e.g. a spatial field that changes over years, or the
      distributions of related species), in one model.
    - Random slopes, independent of the intercepts, `(x | sp__)`, or
      correlated with them, `(1 + x | sp__)`.
    - Zero inflation that depends on covariates (`ziformula`), and known
      sampling variances for phylogenetic meta-analyses (`samp_var`).
    - Confidence intervals
      ([`confint()`](https://rdrr.io/r/stats/confint.html)), model
      comparison ([`anova()`](https://rdrr.io/r/stats/anova.html),
      [`pglmm_profile_LRT()`](https://daijiang.github.io/phyr/reference/pglmm-profile-LRT.md),
      and the parametric bootstrap
      [`pglmm_boot_LRT()`](https://daijiang.github.io/phyr/reference/pglmm_boot_LRT.md)),
      predictions ([`predict()`](https://rdrr.io/r/stats/predict.html),
      also for new data), simulations
      ([`simulate()`](https://rdrr.io/r/stats/simulate.html), e.g. for
      residual diagnostics with DHARMa), and the methods of the broom
      packages
      ([`tidy()`](https://generics.r-lib.org/reference/tidy.html),
      [`glance()`](https://generics.r-lib.org/reference/glance.html)).
    - PGLMM for comparative data
      ([`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)),
      which was originally from
      [`ape::binaryPGLMM()`](https://rdrr.io/pkg/ape/man/binaryPGLMM.html)
      but has more features.
    - We hope the model formula proposed here can be used to standardize
      PGLMMs set up across different tools (e.g. `brms` for Stan).
4.  phylogenetic signal of a trait (`phylo_signal`): Pagel’s lambda and
    Blomberg’s K, optionally with known standard errors of the species
    means (as
    [`phytools::phylosig()`](https://rdrr.io/pkg/phytools/man/phylosig.html)),
    computed in time linear in the number of species.

# Usage examples of `pglmm()`

[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) uses a
syntax similar to that of
[`lme4::lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html) to specify
random terms: add `__` (two underscores) at the end of a grouping
variable (e.g. `sp`) to specify both phylogenetic and non-phylogenetic
random terms; use `(1|sp__@site)` to specify a nested term (i.e. the
species phylogenetic matrix `V_sp` nested within the diagonal of site
matrix `I_site`) to test phylogenetic overdispersion or underdispersion.
This should be the most commonly used one and is equal to
`kronecker(I_site, V_sp)`.

We can also use a second phylogeny for bipartite questions. For example,
`(1|parasite@host__)` will be converted to
`kronecker(V_host, I_parasite)`; `(1|parasite__@host__)` will be
converted to `kronecker(V_host, V_parasite)`.

For details about the model formula, see
[`?phyr::pglmm`](https://daijiang.github.io/phyr/reference/pglmm.md) and
the vignette [“Usage of
pglmm()”](https://daijiang.github.io/phyr/articles/pglmm.html). Models
with spatial and temporal random terms are in the vignette
[“Phylogenetic, spatial and temporal models with
pglmm()”](https://daijiang.github.io/phyr/articles/pglmm-space-time.html).
More application examples can be found in [Ives 2018 Chapter
4](https://leanpub.com/correlateddata).

``` r

library(phyr)
```

``` r

# community data: abundance of each species at each site, with environmental
# variables of the sites
dat <- data.frame(
  site = rep(rownames(comm_a), times = ncol(comm_a)),
  sp = rep(colnames(comm_a), each = nrow(comm_a)),
  freq = unlist(comm_a, use.names = FALSE)
)
dat <- merge(dat, envi, by = "site")
dat$pa <- as.numeric(dat$freq > 0)
head(dat)
##    site                   sp freq  sand shade   precip      tmin pa
## 1 s3293          Acer_rubrum    0 80.75  20.9 1.902397 0.1288019  0
## 2 s3293    Betula_papyrifera    0 80.75  20.9 1.902397 0.1288019  0
## 3 s3293 Achillea_millefolium    0 80.75  20.9 1.902397 0.1288019  0
## 4 s3293 Chimaphila_umbellata    0 80.75  20.9 1.902397 0.1288019  0
## 5 s3293      Amelanchier_spp    0 80.75  20.9 1.902397 0.1288019  0
## 6 s3293  Andropogon_gerardii    0 80.75  20.9 1.902397 0.1288019  0
# the phylogeny of the species in the data
phy <- ape::keep.tip(phylotree, unique(dat$sp))
# phy-LMM
test1 <- pglmm(freq ~ 1 + shade + (1|sp__) + (1|site) + (1|sp__@site),
               data = dat, family = "gaussian", REML = FALSE,
               cov_ranef = list(sp = phy))
## boundary (singular) fit: the variances of 1|sp__, 1|site, 1|sp__@site are (close to) zero; see ?pglmm_is_singular
test1
## Linear mixed model fit by maximum likelihood
## 
## Formula: freq ~ 1 + shade + (1 | sp__) + (1 | site) + (1 | sp__@site)
## 
## logLik    AIC    BIC 
## -463.3  940.6  964.6 
## 
## Random effects:
##             Variance Std.Dev
## 1|sp          0.7389  0.8596
## 1|sp__        0.0000  0.0000
## 1|site        0.0000  0.0000
## 1|sp__@site   0.0000  0.0000
## residual      3.2601  1.8056
## 
## Number of observations: 225; groups: sp, 15; site, 15
## 
## Fixed effects:
##                 Value Std.Error Zscore  Pvalue    
## (Intercept) -0.191042  0.392341 -0.487 0.62631    
## shade        0.022692  0.006725  3.374 0.00074 ***
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
# confidence intervals: Wald for the fixed effects, profile likelihood for the variances
confint(test1)
##                    2.5 %     97.5 %
## (Intercept) -0.960017430 0.57793258
## shade        0.009510629 0.03587298
## 1|sp         0.000000000 1.93744857
## 1|sp__       0.000000000 2.71511595
## 1|site       0.000000000 0.20698003
## 1|sp__@site  0.000000000 0.71705349
## residual     2.542156349 3.97221208
# phy-GLMM (Laplace approximation)
test2 <- pglmm(pa ~ 1 + shade + (1|sp__) + (1|site) + (1|sp__@site),
               data = dat, family = "binomial", REML = FALSE,
               cov_ranef = list(sp = phy))
## boundary (singular) fit: the variances of 1|sp, 1|site, 1|sp__@site are (close to) zero; see ?pglmm_is_singular
test2
## Generalized linear mixed model for binomial data fit by Laplace approximation (maximum likelihood)
## 
## Formula: pa ~ 1 + shade + (1 | sp__) + (1 | site) + (1 | sp__@site)
## 
## logLik    AIC    BIC 
## -123.3  258.5  279.0 
## 
## Random effects:
##             Variance Std.Dev
## 1|sp          0.0000  0.0000
## 1|sp__        0.7711  0.8781
## 1|site        0.0000  0.0000
## 1|sp__@site   0.0000  0.0000
## 
## Number of observations: 225; groups: sp, 15; site, 15
## 
## Fixed effects:
##                 Value Std.Error Zscore   Pvalue    
## (Intercept) -2.201886  0.613814 -3.587 0.000334 ***
## shade        0.017348  0.008948  1.939 0.052536 .  
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
# is the phylogenetic nested term needed? likelihood ratio test
test2a <- pglmm(pa ~ 1 + shade + (1|sp__) + (1|site),
                data = dat, family = "binomial", REML = FALSE,
                cov_ranef = list(sp = phy))
## boundary (singular) fit: the variances of 1|sp, 1|site are (close to) zero; see ?pglmm_is_singular
anova(test2a, test2)
## test2a: pa ~ 1 + shade + (1 | sp__) + (1 | site)
## test2: pa ~ 1 + shade + (1 | sp__) + (1 | site) + (1 | sp__@site)
## 
##        npar    AIC    BIC  logLik deviance Chisq Df Pr(>Chisq)
## test2a    5 256.51 273.59 -123.25   246.51                    
## test2     6 258.51 279.00 -123.25   246.51     0  1          1
# bipartite
set.seed(42)
tree_site <- ape::rtree(n = length(unique(dat$site)), tip.label = sort(unique(dat$site)))
z_bipartite <- pglmm(freq ~ 1 + shade + (1|sp__) + (1|site__) +
                       (1|sp__@site) + (1|sp@site__) + (1|sp__@site__),
                     data = dat, family = "gaussian", REML = TRUE,
                     cov_ranef = list(sp = phy, site = tree_site))
## boundary (singular) fit: the variances of 1|sp, 1|site, 1|site__, 1|sp__@site, 1|sp@site__, 1|sp__@site__ are (close to) zero; see ?pglmm_is_singular
z_bipartite
## Linear mixed model fit by restricted maximum likelihood
## 
## Formula: freq ~ 1 + shade + (1 | sp__) + (1 | site__) + (1 | sp__@site) + (1 | sp@site__) + (1 | sp__@site__)
## 
## logLik    AIC    BIC 
## -467.4  954.8  989.0 
## 
## Random effects:
##               Variance Std.Dev
## 1|sp             0.000   0.000
## 1|sp__           1.173   1.083
## 1|site           0.000   0.000
## 1|site__         0.000   0.000
## 1|sp__@site      0.000   0.000
## 1|sp@site__      0.000   0.000
## 1|sp__@site__    0.000   0.000
## residual         3.266   1.807
## 
## Number of observations: 225; groups: sp, 15; site, 15
## 
## Fixed effects:
##                 Value Std.Error Zscore   Pvalue    
## (Intercept) -0.272173  0.567401 -0.480 0.631452    
## shade        0.022692  0.006731  3.371 0.000748 ***
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

# Large phylogenies

With phylogenies in `cov_ranef`,
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) uses the
sparse precision matrix of the phylogeny (`sparse = TRUE`, the default
when possible), so that time and memory grow about linearly with the
number of species. For example, binomial and poisson models with 5000
species at 20 sites (80,000 observations) are fitted by maximum
likelihood in about 3 seconds, with the same estimates as `glmmTMB()`,
which needs about 11 minutes for these models:

``` r

nsp <- 5000
phy <- ape::rcoal(nsp, tip.label = paste0("sp", 1:nsp))
d <- expand.grid(sp = phy$tip.label, site = paste0("s", 1:20))
d$x <- rnorm(nrow(d))
d$y <- rbinom(nrow(d), 1, plogis(0.3 * d$x))
fit <- pglmm(y ~ x + (1 | sp__) + (1 | site), data = d, family = "binomial",
             cov_ranef = list(sp = phy), REML = FALSE)
```

# Citation

Li, D., Dinnage, R., Nell, L. A., Helmus, M. R., & Ives, A. R. (2020).
phyr: An R package for phylogenetic species-distribution modelling in
ecological communities. *Methods in Ecology and Evolution*, 11,
1455-1463. <https://doi.org/10.1111/2041-210X.13471>
(`citation("phyr")`)

# Licenses

Licensed under the [GPL-3
license](https://www.gnu.org/licenses/gpl-3.0.en.html).

# Contributing

Contributions are welcome. You can provide comments and feedback or ask
questions by filing an issue on GitHub
[here](https://github.com/daijiang/phyr/issues) or making pull requests.

# Code of conduct

Please note that the ‘phyr’ project is released with a [Contributor Code
of
Conduct](https://github.com/daijiang/phyr/blob/master/CODE_OF_CONDUCT.md).
By contributing to this project, you agree to abide by its terms.
