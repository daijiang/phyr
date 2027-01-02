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

The articles and examples below are for the development version. Since
phyr 1.9.9,
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) and
[`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
fit models by maximum likelihood by default (`REML = FALSE`; earlier
versions, including the one on CRAN, use `REML = TRUE`). Use
`REML = TRUE` when the variances of the random terms are the question,
or to get the results of earlier versions.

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
      negative binomial (`"nbinomial"`), Gamma, beta, ordered beta,
      beta-binomial, ordinal (cumulative logit), Tweedie, hurdle Gamma,
      and zero-inflated poisson, negative binomial and binomial
      families, with maximum likelihood (the Laplace approximation for
      the non-gaussian families) or with INLA (`bayes = TRUE`); the
      maximum likelihood estimates are those of
      [`lme4::glmer()`](https://rdrr.io/pkg/lme4/man/glmer.html),
      `glmmTMB()` and
      [`ordinal::clmm()`](https://rdrr.io/pkg/ordinal/man/clmm.html)
      (see the table of families in the vignette [“Usage of
      pglmm()”](https://daijiang.github.io/phyr/articles/pglmm.html)).
    - Random terms that follow phylogenies (one or two, also nested in
      sites), autocorrelation in space
      ([`pglmm_mesh()`](https://daijiang.github.io/phyr/reference/pglmm_mesh.md))
      and time
      ([`pglmm_ar1()`](https://daijiang.github.io/phyr/reference/pglmm_ar1.md)),
      and both (e.g. a spatial field that changes over years, or the
      distributions of related species), in one model.
    - Random slopes, independent of the intercepts, `(0 + x | sp__)`, or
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
converted to `kronecker(V_host, V_parasite)` (see the example of a
bipartite model in
[`?phyr::pglmm`](https://daijiang.github.io/phyr/reference/pglmm.md)).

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

As an example, we simulate the biomass and the presence of 60 species at
40 sites, which depend on the shade of the sites. Related species have
similar average values, and similar values at the same site. All the
random terms have a standard deviation of 1, except the non-phylogenetic
differences among species and the sites (0.7); the slope of shade is
0.5.

``` r

set.seed(5)
nsp <- 60
nsite <- 40
phy <- ape::rcoal(nsp, tip.label = paste0("sp", 1:nsp))
dat <- expand.grid(sp = phy$tip.label, site = paste0("site", 1:nsite))
dat$shade <- rnorm(nsite)[dat$site]
# random effects: species (phylogenetic and not), sites, and species within sites
L <- t(chol(ape::vcv(phy, corr = TRUE)))
species <- L %*% rnorm(nsp) + rnorm(nsp, sd = 0.7)
site <- rnorm(nsite, sd = 0.7)
sp_in_site <- L %*% matrix(rnorm(nsp * nsite), nsp)
eta <- 0.5 * dat$shade + species[dat$sp] + site[dat$site] + c(sp_in_site)
dat$biomass <- 1 + eta + rnorm(nrow(dat))
dat$pres <- rbinom(nrow(dat), 1, plogis(eta))
```

A linear mixed model, with confidence intervals, and a test of the
phylogenetic nested term:

``` r

fit <- pglmm(biomass ~ shade + (1 | sp__) + (1 | site) + (1 | sp__@site),
             data = dat, cov_ranef = list(sp = phy))
fit
## Linear mixed model fit by maximum likelihood
## 
## Formula: biomass ~ shade + (1 | sp__) + (1 | site) + (1 | sp__@site)
## 
## logLik    AIC    BIC 
##  -3773   7559   7600 
## 
## Random effects:
##             Variance Std.Dev
## 1|sp          0.5278  0.7265
## 1|sp__        0.7319  0.8555
## 1|site        0.3552  0.5960
## 1|sp__@site   1.0206  1.0103
## residual      1.0151  1.0075
## 
## Number of observations: 2400; groups: sp, 60; site, 40
## 
## Fixed effects:
##              Value Std.Error Zscore   Pvalue    
## (Intercept) 1.6826    0.5844  2.879 0.003988 ** 
## shade       0.5137    0.1505  3.413 0.000642 ***
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
# Wald intervals for the fixed effects, profile likelihood for the variances
confint(fit)
##                  2.5 %    97.5 %
## (Intercept) 0.53715096 2.8280147
## shade       0.21871873 0.8087385
## 1|sp        0.33656438 0.8425152
## 1|sp__      0.01626059 3.4348986
## 1|site      0.04753343 0.8646775
## 1|sp__@site 0.76530179 1.3461711
## residual    0.95141004 1.0839743
# do related species have similar biomass at the same site? likelihood ratio test
fit0 <- pglmm(biomass ~ shade + (1 | sp__) + (1 | site),
              data = dat, cov_ranef = list(sp = phy))
anova(fit0, fit)
## fit0: biomass ~ shade + (1 | sp__) + (1 | site)
## fit: biomass ~ shade + (1 | sp__) + (1 | site) + (1 | sp__@site)
## 
##      npar    AIC    BIC  logLik deviance  Chisq Df Pr(>Chisq)    
## fit0    6 7859.2 7893.9 -3923.6   7847.2                         
## fit     7 7559.2 7599.7 -3772.6   7545.2 301.99  1  < 2.2e-16 ***
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

A generalized linear mixed model for the presences:

``` r

pglmm(pres ~ shade + (1 | sp__) + (1 | site) + (1 | sp__@site),
      data = dat, family = "binomial", cov_ranef = list(sp = phy))
## Generalized linear mixed model for binomial data fit by Laplace approximation (maximum likelihood)
## 
## Formula: pres ~ shade + (1 | sp__) + (1 | site) + (1 | sp__@site)
## 
## logLik    AIC    BIC 
##  -1366   2745   2780 
## 
## Random effects:
##             Variance Std.Dev
## 1|sp          0.4811  0.6936
## 1|sp__        1.0104  1.0052
## 1|site        0.3631  0.6026
## 1|sp__@site   0.9290  0.9638
## 
## Number of observations: 2400; groups: sp, 60; site, 40
## 
## Fixed effects:
##              Value Std.Error Zscore Pvalue  
## (Intercept) 0.8280    0.6769  1.223 0.2213  
## shade       0.4202    0.1648  2.549 0.0108 *
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

More examples are in the articles:

- [“Usage of
  pglmm()”](https://daijiang.github.io/phyr/articles/pglmm.html):
  families, random slopes, Bayesian fits, model comparison, predictions
  and residual diagnostics
- [“Phylogenetic, spatial and temporal models with
  pglmm()”](https://daijiang.github.io/phyr/articles/pglmm-space-time.html)
- [“pglmm example with empirical
  data”](https://daijiang.github.io/phyr/articles/phyr_example_empirical.html)
- [“Plotting the random terms of pglmm()
  models”](https://daijiang.github.io/phyr/articles/plot-re.html)
- [“Phylogenetic signal and correlations of
  traits”](https://daijiang.github.io/phyr/articles/trait-models.html):
  [`phylo_signal()`](https://daijiang.github.io/phyr/reference/phylo_signal.md)
  and
  [`cor_phylo()`](https://daijiang.github.io/phyr/reference/cor_phylo.md)
- [“Performance
  benchmark”](https://daijiang.github.io/phyr/articles/benchmarks.html):
  speed, and comparisons with other packages

# Large phylogenies

With phylogenies in `cov_ranef`,
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) uses the
sparse precision matrix of the phylogeny (`sparse = TRUE`, the default
when possible), so that time and memory grow about linearly with the
number of species. For example, binomial and poisson models with 5000
species at 20 sites (80,000 observations) are fitted by maximum
likelihood in about 3 seconds, with the same estimates as `glmmTMB()`
(same model and Laplace approximation), which needs about 12 minutes;
see the
[benchmarks](https://daijiang.github.io/phyr/articles/benchmarks.html).
Simulated data of this size:

``` r

set.seed(1)
nsp <- 5000
nsite <- 20
phy <- ape::rcoal(nsp, tip.label = paste0("sp", 1:nsp))
d <- expand.grid(sp = phy$tip.label, site = paste0("s", 1:nsite))
d <- d[sample(nrow(d), 0.8 * nrow(d)), ] # not all the species at all the sites
d$x <- rnorm(nrow(d))
species <- ape::rTraitCont(phy, sigma = 0.5)[as.character(d$sp)]
site <- rnorm(nsite, sd = 0.5)[d$site]
d$y <- rbinom(nrow(d), 1, plogis(0.3 * d$x + species + site))
fit <- pglmm(y ~ x + (1 | sp__) + (1 | site), data = d, family = "binomial",
             cov_ranef = list(sp = phy))
```

# Citation

Li, D., Dinnage, R., Nell, L. A., Helmus, M. R., & Ives, A. R. (2020).
phyr: An R package for phylogenetic species-distribution modelling in
ecological communities. *Methods in Ecology and Evolution*, 11,
1455-1463. <https://doi.org/10.1111/2041-210X.13471>
(`citation("phyr")`)

# Licenses

Licensed under the [GPL-3
license](https://cran.r-project.org/web/licenses/GPL-3).

# Contributing

Contributions are welcome. You can provide comments and feedback or ask
questions by filing an issue on GitHub
[here](https://github.com/daijiang/phyr/issues) or making pull requests.

# Code of conduct

Please note that the ‘phyr’ project is released with a [Contributor Code
of
Conduct](https://github.com/daijiang/phyr/blob/master/CODE_OF_CONDUCT.md).
By contributing to this project, you agree to abide by its terms.
