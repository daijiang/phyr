# phyr

# What’s new in the development version

- **Zero inflation that depends on covariates**
  (`ziformula = ~ z + hab`, as in `glmmTMB()`), for poisson, negative
  binomial and binomial models fitted by maximum likelihood, with the
  estimates of glmmTMB.
- **Phylogenetic meta-analysis**: known sampling variances of effect
  sizes (`samp_var = vi`) in gaussian models, with the estimates of
  [`metafor::rma.mv()`](https://wviechtb.github.io/metafor/reference/rma.mv.html)
  (and much faster with large phylogenies), and the heterogeneity
  statistics (I2 of each term, the phylogenetic heritability, the test
  of residual heterogeneity) in
  [`summary()`](https://rdrr.io/r/base/summary.html) and
  [`pglmm_heterogeneity()`](https://daijiang.github.io/phyr/reference/pglmm_heterogeneity.md).
- **Credible intervals of predictions** with `bayes = TRUE`
  (`predict(interval = "credible")`, also in
  [`ggeffects::ggpredict()`](https://strengejacke.github.io/ggeffects/reference/ggpredict.html)).
- **`subset`, `na.action` and `contrasts`** arguments, as in
  [`lm()`](https://rdrr.io/r/stats/lm.html) and `lme4`; glmmTMB family
  objects (e.g. `nbinom2()`); `as.data.frame(ranef())`.
- **REML standard errors** of the fixed effects of non-gaussian models
  include the uncertainty of the variances (as glmmTMB); they were 3 to
  4% too small for zero-inflated models.
- **All families with `bayes = TRUE`**: Gamma, beta and beta-binomial
  models, and the probit and complementary log-log links of binomial
  models, with prior `weights` and `ML.init = TRUE` for all families;
  models with repulsion use the sparse code.
- **`family = "zeroinflated.binomial"` with `bayes = FALSE`** (Laplace
  approximation), with the estimates of
  `glmmTMB(family = binomial, ziformula = ~1)`.
- **When to use `bayes = TRUE`**: both fits give similar estimates, and
  maximum likelihood (`bayes = FALSE`) is faster at all sizes (2 to 5
  times for most families); use INLA for posterior distributions, not
  for large data (see
  [`?pglmm`](https://daijiang.github.io/phyr/reference/pglmm.md) and the
  vignette [“Usage of
  pglmm()”](https://daijiang.github.io/phyr/articles/pglmm.html)).
- **A weakly informative default prior** for the variances with
  `bayes = TRUE` (`prior = "pc.prior.auto"`); `prior = "inla.default"`
  gives the earlier results. See the
  [NEWS](https://daijiang.github.io/phyr/news/index.html).

# What’s new in phyr 1.9.7

phyr 1.9.7 is the first release on CRAN since phyr 1.1.3, and includes
the changes of phyr 1.5.0 to 1.9.3 below.

- **Variances on the scale of an average species.** Covariance matrices
  are standardized to a mean diagonal of one
  (`standardize_cov = "diag"`, the new default), so that the variance of
  `1|sp__` is comparable with that of `1|sp`, and with glmmTMB, brms and
  MCMCglmm. `standardize_cov = "det"` gives the earlier results.
- **Predictions for new species** from the phylogeny
  (`predict(newdata = , cov_ranef = )`), `re.form` formulas with some of
  the random terms, and `simulate(newdata = )`.
- Offsets in gaussian models,
  [`sigma()`](https://rdrr.io/r/stats/sigma.html) and
  [`deviance()`](https://rdrr.io/r/stats/deviance.html) methods, and
  `tidy(labels = "broom.mixed")`.

# What’s new in phyr 1.9.3

- **Phylogenetic diversity in one call.**
  [`phylo_alpha()`](https://daijiang.github.io/phyr/reference/phylo_alpha.md)
  gives PD, phylogenetic endemism, MPD, MNTD, VPD, PSV, PSR, PSE and PSC
  of each site, with standardized effect sizes that are exact for PD,
  MPD, PSV and PSR (no randomizations) and from randomizations for the
  others.
  [`phylo_beta()`](https://daijiang.github.io/phyr/reference/phylo_beta.md)
  gives PhyloSor, UniFrac (unweighted or weighted) and PCD, with their
  turnover and nestedness parts, between pairs of sites or among all
  sites. Both are much faster than picante and betapart (e.g. thousands
  of times for standardized PD and for PhyloSor); see the article
  *Phylogenetic diversity: alpha and beta*.
- **New [`pd()`](https://daijiang.github.io/phyr/reference/pd.md) and
  [`mpd()`](https://daijiang.github.io/phyr/reference/mpd.md)**, with
  exact null means and standard deviations, and **correct expected
  variances of PSV and PSR**, which were wrong in earlier versions (and
  in picante).
- **[`cor_phylo()`](https://daijiang.github.io/phyr/reference/cor_phylo.md)
  is faster and more reliable**: 4 to 20 times faster, and by default it
  restarts the optimizer from its solution, which reaches the optimum
  where one run could stop far from it. Fits can change; see the
  [NEWS](https://daijiang.github.io/phyr/news/index.html).

# What’s new in phyr 1.9.1

- **More families.** `"beta"` for proportions (e.g. percent cover),
  `"betabinomial"` for overdispersed binomial data, zero-inflated
  poisson and negative binomial models with `bayes = FALSE`, and the
  probit and complementary log-log links for binomial models
  (e.g. presence/absence from plots of different sizes, with
  `offset(log(area))`). The estimates are those of `glmmTMB()`.
- **Uncertainty of predictions.**
  [`predict()`](https://rdrr.io/r/stats/predict.html) gives standard
  errors (`se.fit = TRUE`) and confidence intervals
  (`interval = "confidence"`).
- **Other packages.**
  [`car::Anova()`](https://rdrr.io/pkg/car/man/Anova.html),
  [`multcomp::glht()`](https://rdrr.io/pkg/multcomp/man/glht.html),
  [`lmtest::lrtest()`](https://rdrr.io/pkg/lmtest/man/lrtest.html),
  MuMIn’s `dredge()`, emmeans, marginaleffects and ggeffects
  (`ggpredict()`, `predict_response()`, `ggemmeans()`) work with
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) models
  ([`performance::r2()`](https://easystats.github.io/performance/reference/r2.html)
  does not: use [`rr2::R2()`](https://rdrr.io/pkg/rr2/man/R2.html); see
  `?"pglmm-terms"`).
- **Faster fits.** Gaussian models are about 1.5 times faster and the
  Laplace approximation 1.2 to 1.4 times, with the same estimates, and
  [`pglmm_boot_LRT()`](https://daijiang.github.io/phyr/reference/pglmm_boot_LRT.md)
  refits the simulated data sets without rebuilding the model.
- **Clearer errors** for common mistakes, such as species that are not
  in the phylogeny.

# What’s new in phyr 1.9.0

- **One engine for all models.** Covariance matrices in `cov_ranef`,
  lists in `random.effects` and Bayesian models (`bayes = TRUE`) are now
  also fitted with the sparse code; a covariance matrix that comes from
  a phylogeny is converted back to the phylogeny, so it is as fast.
- **Prior weights** (`weights`), for all families, also with
  `bayes = TRUE`.
- **Better tests for binary data.**
  [`pglmm_boot_LRT()`](https://daijiang.github.io/phyr/reference/pglmm_boot_LRT.md)
  gives a parametric bootstrap test of nested models, which keeps its
  nominal error rate where Wald and chi-square tests reject a true null
  hypothesis too often.
- **Other packages.** Estimated marginal means and contrasts (emmeans),
  marginal effects (marginaleffects) and effect plots (effects) work
  with [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md)
  models.
- **Fits at the boundary.** A message when a variance is estimated at
  zero, and
  [`pglmm_is_singular()`](https://daijiang.github.io/phyr/reference/pglmm_is_singular.md).

Some names were removed or deprecated (e.g. the arguments `tree` and
`tree_site`), and binomial and poisson models with `random.effects` are
now fitted with the Laplace approximation: see the
[NEWS](https://daijiang.github.io/phyr/news/index.html).

# What’s new in phyr 1.5.0

phyr 1.5.0 is a major update of
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md), and
adds
[`phylo_signal()`](https://daijiang.github.io/phyr/reference/phylo_signal.md):

- **Large phylogenies.** Models are fitted with the sparse precision
  matrix of the phylogeny (`sparse = TRUE`, the default when possible),
  so time and memory grow about linearly with the number of species. A
  binomial model with 5000 species at 20 sites (80,000 observations) is
  fitted in about 6 seconds, versus about 11 minutes for `glmmTMB()`,
  with the same estimates
  ([benchmarks](https://daijiang.github.io/phyr/articles/benchmarks.html)).
- **Laplace approximation by default.** Binomial and poisson models are
  fitted with the Laplace approximation instead of PQL, with the same
  estimates and log-likelihood as
  [`lme4::glmer()`](https://rdrr.io/pkg/lme4/man/glmer.html) and
  `glmmTMB()`.
- **More families.** Negative binomial (`"nbinomial"`) for overdispersed
  counts and `"Gamma"` for positive continuous responses, and
  [`offset()`](https://rdrr.io/r/stats/offset.html) terms in the
  formula.
- **Inference.** Profile likelihood confidence intervals of the
  variances ([`confint()`](https://rdrr.io/r/stats/confint.html)),
  likelihood ratio tests of nested models
  ([`anova()`](https://rdrr.io/r/stats/anova.html)), and a full profile
  likelihood ratio test of each random term
  ([`pglmm_profile_LRT()`](https://daijiang.github.io/phyr/reference/pglmm-profile-LRT.md)).
- **Standard model methods.**
  [`VarCorr()`](https://daijiang.github.io/phyr/reference/VarCorr.md),
  [`ranef()`](https://daijiang.github.io/phyr/reference/ranef.md) (one
  estimate per level, as lme4),
  [`fixef()`](https://daijiang.github.io/phyr/reference/fixef.md),
  [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`vcov()`](https://rdrr.io/r/stats/vcov.html),
  [`logLik()`](https://rdrr.io/r/stats/logLik.html)/[`AIC()`](https://rdrr.io/r/stats/AIC.html)/[`BIC()`](https://rdrr.io/r/stats/AIC.html),
  [`predict()`](https://rdrr.io/r/stats/predict.html) with `newdata`,
  [`simulate()`](https://rdrr.io/r/stats/simulate.html) (residual
  diagnostics with DHARMa),
  [`update()`](https://rdrr.io/r/stats/update.html), and
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html)/[`glance()`](https://generics.r-lib.org/reference/glance.html)
  for broom.mixed and
  [`mice::pool()`](https://amices.org/mice/reference/pool.html), e.g. to
  combine fits with several candidate phylogenies.
- **Sparse Bayesian models.** `bayes = TRUE` also uses the sparse
  precision matrix, either as a latent field over all nodes of the
  phylogeny (giving the posterior of ancestral states) or as a
  phylogenetic flow (giving the posterior of the rate of each branch).
- **Phylogenetic signal.**
  [`phylo_signal()`](https://daijiang.github.io/phyr/reference/phylo_signal.md)
  estimates Pagel’s lambda and Blomberg’s K, optionally with known
  standard errors of the species means, in time linear in the number of
  species: with 1000 species and measurement error, lambda takes 0.03
  seconds instead of about 2 minutes with
  [`phytools::phylosig()`](https://rdrr.io/pkg/phytools/man/phylosig.html),
  and it reaches the maximum likelihood where other packages can stop
  short
  ([benchmarks](https://daijiang.github.io/phyr/articles/benchmarks.html)).
  The trait can be a column of a data frame.

Some defaults and outputs changed
(e.g. [`ranef()`](https://daijiang.github.io/phyr/reference/ranef.md)
now returns per-level estimates; the variances are in
[`VarCorr()`](https://daijiang.github.io/phyr/reference/VarCorr.md)).
See the [NEWS](https://daijiang.github.io/phyr/news/index.html) for the
breaking changes, and the vignette [“Usage of
pglmm()”](https://daijiang.github.io/phyr/articles/pglmm.html) for
examples.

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
    article *Phylogenetic diversity: alpha and beta*.
2.  models to estimate correlation between functional traits while
    accounting for phylogenetic relationships (`cor_phylo`), which was
    included in the `ape` package originally. It has new syntax, much
    improved performance (C++), and bootstrapping option.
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

`pglmm` use similar syntax as
[`lme4::lmer`](https://rdrr.io/pkg/lme4/man/lmer.html) to specify random
terms: add `__` (two underscores) at the end of grouping variable
(e.g. `sp`) to specify both phylogenetic and non-phylogenetic random
terms; use `(1|sp__@site)` to specify nested term (i.e. species
phylogenetic matrix `V_sp` nested within the diagonal of site matrix
`I_site`) to test phylogenetic overdispersion or underdispersion. This
should be the most commonly used one and is equal to
`kronecker(I_site, V_sp)`.

We can also use a second phylogeny for bipartite questions. For example,
`(1|parasite@host__)` will be converted to
`kronecker(V_host, I_parasite)`; `(1|parasite__@host__)` will be
converted to `kronecker(V_host, V_parasite)`.

For details about model formula, see documentation
[`?phyr::pglmm`](https://daijiang.github.io/phyr/reference/pglmm.md) and
the vignette “Usage of pglmm()”. More application examples can be found
in [Ives 2018 Chapter 4](https://leanpub.com/correlateddata).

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
##                  Value  Std.Error  Zscore    Pvalue    
## (Intercept) -0.1910424  0.3923414 -0.4869 0.6263086    
## shade        0.0226918  0.0067252  3.3741 0.0007405 ***
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
# confidence intervals: Wald for the fixed effects, profile likelihood for the variances
confint(test1)
##                    2.5 %     97.5 %
## (Intercept) -0.960017447 0.57793260
## shade        0.009510629 0.03587298
## 1|sp         0.000000000 1.93744853
## 1|sp__       0.000000000 2.71511479
## 1|site       0.000000000 0.20698144
## 1|sp__@site  0.000000000 0.71705350
## residual     2.542157590 3.97221767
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
##                  Value  Std.Error  Zscore    Pvalue    
## (Intercept) -2.2018860  0.6138137 -3.5872 0.0003342 ***
## shade        0.0173478  0.0089481  1.9387 0.0525362 .  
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
##                  Value  Std.Error  Zscore    Pvalue    
## (Intercept) -0.2721731  0.5674007 -0.4797 0.6314521    
## shade        0.0226918  0.0067309  3.3713 0.0007482 ***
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
likelihood in about 6 seconds, with the same estimates as `glmmTMB()`,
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

# Licenses

Licensed under the [GPL-3
license](https://www.gnu.org/licenses/gpl-3.0.en.html).

# Contributing

Contributions are welcome. You can provide comments and feedback or ask
questions by filing an issue on Github
[here](https://github.com/daijiang/phyr/issues) or making pull requests.

# Code of conduct

Please note that the ‘phyr’ project is released with a [Contributor Code
of
Conduct](https://github.com/daijiang/phyr/blob/master/CODE_OF_CONDUCT.md).
By contributing to this project, you agree to abide by its terms.
