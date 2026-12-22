# Usage of pglmm()

The purpose of this vignette is *not* to provide detailed explanation of
model set up and results. For this purpose, please read the
documentation of
[`?phyr::pglmm`](https://daijiang.github.io/phyr/reference/pglmm.md) and
the chapter 4 of [Ives 2018](https://leanpub.com/correlateddata). It
shows how models are fitted and how to work with the fits, with
simulated data. What changed between versions is in the
[NEWS](https://daijiang.github.io/phyr/news/index.html).

Why include phylogenetic random terms at all? When related species
respond alike, the species are not independent replicates, and models
without the phylogeny can reject a true null hypothesis (e.g. no effect
of a trait on community composition) far too often; see [Li & Ives
(2017)](https://doi.org/10.1111/2041-210X.12767), The statistical need
to include phylogeny in trait-based analyses of community composition,
*Methods in Ecology and Evolution* 8: 1192-1199.

## Example data and a first model

The examples below use simulated data: 60 species at 15 sites, with
phylogenetic and non-phylogenetic variation among species. Phylogenies
are given in `cov_ranef`, named by the grouping variable of the
phylogenetic terms (`sp__` uses `cov_ranef$sp`).

``` r

library(phyr)
set.seed(1)
nsp <- 60
nsite <- 15
phy <- ape::rcoal(nsp, tip.label = paste0("sp", 1:nsp))
d <- expand.grid(sp = phy$tip.label, site = paste0("s", 1:nsite), stringsAsFactors = FALSE)
d$x <- rnorm(nrow(d))
i <- match(d$sp, phy$tip.label)
j <- match(d$site, unique(d$site))
C <- ape::vcv(phy)
C <- C / max(diag(C))
u_phy <- as.vector(t(chol(C)) %*% rnorm(nsp, sd = 0.6))
eta <- 0.3 * d$x + u_phy[i] + rnorm(nsp, sd = 0.4)[i] + rnorm(nsite, sd = 0.5)[j]
d$y <- eta + rnorm(nrow(d))
d$effort <- runif(nrow(d), 0.5, 2)
d$count <- rnbinom(nrow(d), mu = d$effort * exp(eta), size = 2)
```

## Phylogenetic and non-phylogenetic terms

A phylogenetic term such as `(1 | sp__)` fits two terms: `1|sp__`, with
the phylogenetic covariance matrix, and `1|sp`, independent among
species (random slopes `(x | sp__)` likewise fit `x|sp__` and `x|sp`).
The variation among species is split between a part that follows the
phylogeny and a part specific to each species, and the data decide which
is more important (see the section “Phylogenetic and non-phylogenetic
terms” of
[`?pglmm`](https://daijiang.github.io/phyr/reference/pglmm.md)).

``` r

fit <- pglmm(y ~ x + (1 | sp__) + (1 | site), data = d, cov_ranef = list(sp = phy))
summary(fit)
#> Linear mixed model fit by restricted maximum likelihood
#> 
#> Formula: y ~ x + (1 | sp__) + (1 | site)
#> 
#> logLik    AIC    BIC 
#>  -1386   2784   2813 
#> 
#> Random effects:
#>          Variance Std.Dev
#> 1|sp      0.12880  0.3589
#> 1|sp__    0.09775  0.3126
#> 1|site    0.40625  0.6374
#> residual  1.11889  1.0578
#> 
#> Number of observations: 900; groups: sp, 60; site, 15
#> 
#> Fixed effects:
#>                Value Std.Error Zscore Pvalue    
#> (Intercept) -0.49407   0.26762 -1.846 0.0649 .  
#> x            0.30553   0.03443  8.875 <2e-16 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

The covariance matrix of a phylogeny is standardized to a mean diagonal
of one (for an ultrametric tree, its correlation matrix;
`standardize_cov = "diag"`, the default), so the variance of `1|sp__` is
that of an average species, on the same scale as the variance of `1|sp`
and as the variances reported by glmmTMB, brms or MCMCglmm with the
phylogenetic correlation matrix. The proportion of the variance among
species that is phylogenetic, a measure of phylogenetic signal, is then:

``` r

v <- VarCorr(fit)
v_sp <- v[c("1|sp", "1|sp__"), "Variance"]
v_sp[2] / sum(v_sp)
#> [1] 0.4314616
```

With `standardize_cov = "det"` (as in Ives and Helmus 2011), the matrix
has a determinant of one instead, and the variances of terms with a
covariance matrix must be multiplied by `fit$scale_factors` before they
are compared with other terms.

## Families

The families of
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) (and
[`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)),
with what each supports. With `bayes = FALSE` (the default), models are
fitted by maximum likelihood (`REML = FALSE`) or restricted maximum
likelihood (`REML = TRUE`, the default); the estimates are those of the
package in the last column (checked in the tests of phyr, also for
nested phylogenetic terms such as `(1 | sp__@site)`, which those
packages fit only with the full covariance matrix of the observations).

| `family =` | Response | Link | Estimated dispersion (element of the fit) | `bayes = FALSE` | `bayes = TRUE` | Same estimates as |
|----|----|----|----|----|----|----|
| `"gaussian"` | continuous | identity | residual variance (`s2resid`) | exact likelihood | yes | [`lme4::lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html), `glmmTMB()` |
| `"binomial"` | 0/1, `cbind(successes, failures)`, or proportions with the numbers of trials as `weights` | logit; probit and cloglog with `binomial(link = "probit")` and `binomial(link = "cloglog")` | none (an observation-level term is added for data with trials) | Laplace (default); PQL with `method = "PQL"` (logit only) | yes | [`lme4::glmer()`](https://rdrr.io/pkg/lme4/man/glmer.html), `glmmTMB()` |
| `"poisson"` | counts | log | none (an observation-level term is added) | Laplace (default); PQL with `method = "PQL"` | yes | [`lme4::glmer()`](https://rdrr.io/pkg/lme4/man/glmer.html), `glmmTMB()` |
| `"nbinomial"` | overdispersed counts | log | `theta` (variance `mu + mu^2 / theta`) | Laplace | yes | `glmmTMB(family = nbinom2)` |
| `"Gamma"` | positive continuous (e.g. biomass) | log | `shape` | Laplace | yes | `glmmTMB(family = Gamma(link = "log"))` |
| `"betabinomial"` | overdispersed successes out of trials ([`cbind()`](https://rdrr.io/r/base/cbind.html), or proportions with `weights`) | logit | `phi` (precision) | Laplace | yes | `glmmTMB(family = betabinomial())` |
| `"beta"` | proportions strictly between 0 and 1 (e.g. cover) | logit | `phi` (precision) | Laplace | yes | `glmmTMB(family = beta_family())` |
| `"zeroinflated.poisson"` | counts with excess zeros | log | `zi` (probability of zero inflation: the same for all observations, or depending on covariates with `ziformula`) | Laplace | yes (constant `zi`) | `glmmTMB(family = poisson, ziformula = )` |
| `"zeroinflated.nbinomial"` | overdispersed counts with excess zeros | log | `theta`, `zi` | Laplace | yes (constant `zi`) | `glmmTMB(family = nbinom2, ziformula = )` |
| `"zeroinflated.binomial"` | successes out of trials (or 0/1) with excess zeros | logit | `zi` | Laplace | yes (constant `zi`) | `glmmTMB(family = binomial, ziformula = )` |

Notes:

- Prior `weights` divide the residual variance of gaussian models (as
  `lmer()`), are the numbers of trials of binomial, beta-binomial and
  zero-inflated binomial models (with proportions as response), and
  multiply the log-likelihood of each observation for the other families
  (as [`glm()`](https://rdrr.io/r/stats/glm.html) and `glmmTMB()`), with
  `bayes = FALSE` and `bayes = TRUE`.
- An observation-level random term `1|obs` is added to poisson models
  and binomial models with trials (`add.obs.re = TRUE`) to account for
  overdispersion; the families with a dispersion parameter do not need
  it. A nested term without phylogeny with one observation per
  combination of its grouping variables (e.g. `(1 | sp@site)`) is such a
  term: it replaces `1|obs`, and is dropped (with a warning) when it
  cannot be estimated (gaussian and binary data).
- For the zero-inflated families,
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html) and
  `predict(type = "response")` give the mean of the response,
  `(1 - zi) * mu`; the random terms act on the count part. `ziformula`
  (see below) lets `zi` depend on covariates; `family = "poisson"`,
  `"nbinomial"` or `"binomial"` with a `ziformula` are the zero-inflated
  families.
- `family` also accepts the family objects and names of glmmTMB for
  these families
  (e.g. [`glmmTMB::nbinom2()`](https://rdrr.io/pkg/glmmTMB/man/nbinom2.html),
  [`glmmTMB::beta_family()`](https://rdrr.io/pkg/glmmTMB/man/nbinom2.html),
  `Gamma(link = "log")`).
- Gaussian models can have known sampling variances (`samp_var`, for
  phylogenetic meta-analyses; see below).
- All families take random slopes, nested terms (with `repulsion`),
  covariance matrices in `cov_ranef`, `random.effects` lists and
  [`offset()`](https://rdrr.io/r/stats/offset.html) terms, and work with
  the methods listed at the end of this vignette.

## Families and offsets

Counts with more variation than the poisson distribution can be fitted
with the negative binomial family (`"nbinomial"`, with its dispersion
`theta` estimated), and different sampling efforts with an offset:

``` r

fit_nb <- pglmm(count ~ x + offset(log(effort)) + (1 | sp__) + (1 | site),
                data = d, family = "nbinomial", cov_ranef = list(sp = phy))
fit_nb
#> Generalized linear mixed model for negative binomial data fit by Laplace approximation (restricted maximum likelihood)
#> 
#> Formula: count ~ x + offset(log(effort)) + (1 | sp__) + (1 | site)
#> 
#> logLik    AIC    BIC 
#>  -1244   2501   2529 
#> 
#> Dispersion parameter of the negative binomial distribution (theta):
#> theta 
#> 2.271 
#> 
#> Random effects:
#>        Variance Std.Dev
#> 1|sp     0.1542  0.3926
#> 1|sp__   0.1284  0.3584
#> 1|site   0.4073  0.6382
#> 
#> Number of observations: 900; groups: sp, 60; site, 15
#> 
#> Fixed effects:
#>                Value Std.Error Zscore   Pvalue    
#> (Intercept) -0.48763   0.29487 -1.654   0.0982 .  
#> x            0.21311   0.03973  5.364 8.15e-08 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

Positive continuous responses (e.g. biomass) can be fitted with
`family = "Gamma"` (log link).

Prior weights are given with `weights`, as in
[`lm()`](https://rdrr.io/r/stats/lm.html) and
[`glm()`](https://rdrr.io/r/stats/glm.html): for gaussian models, the
residual variance of an observation is divided by its weight (as
[`lme4::lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html)); for binomial
models, the response is a proportion and the weights are the numbers of
trials; for the other families, the weights multiply the log-likelihood
of each observation. For example, with a column `w` of weights in `d`:

``` r

pglmm(y ~ x + (1 | sp__) + (1 | site), data = d, cov_ranef = list(sp = phy), weights = w)
```

## How models are fitted

With `bayes = FALSE`, the binomial, poisson and other non-gaussian
families are fitted with the Laplace approximation of the likelihood
(see the table above for the packages with the same estimates).

With `REML = TRUE` (the default), the standard errors of the fixed
effects of these models include the uncertainty of the estimated
variances and dispersion parameters (as glmmTMB).

Binomial and poisson models can also be fitted by penalized
quasi-likelihood with `method = "PQL"`, which underestimates the
variances of random terms for binary data and small counts. With
`bayes = TRUE`, models are fitted by INLA.

When the model has phylogenies (`cov_ranef = list(sp = phy)`),
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) uses the
sparse precision matrix of the phylogeny (including its internal nodes)
instead of the dense covariance matrix of the species (`sparse = NULL`,
the default, which is `sparse = TRUE` whenever possible). Both give the
same model, but time and memory then grow about linearly with the number
of species.

## Zero inflation that depends on covariates (`ziformula`)

Counts with more zeros than the poisson or negative binomial
distribution allows (e.g. a species absent from sites it cannot live in)
can be fitted with zero-inflated families. Each observation is a
“structural” zero with probability `zi`, and a draw from the count
distribution (which can also be zero) with probability `1 - zi`.
`ziformula` is a logistic regression of `zi` on covariates, as in
`glmmTMB()`: with `ziformula = ~ z + hab`,

`logit(zi) = g0 + g1 * z + g2 * (hab == "open")`

so that `g1` is the change of the log-odds of a structural zero for one
unit of `z` (`exp(g1)` is an odds ratio), and `g2` the difference
between the open habitat and the reference level (forest). The formula
has fixed effects only; `~ 1` is a constant `zi` (the zero-inflated
family) and `~ 0` no zero inflation.

``` r

set.seed(2)
d$hab <- factor(c("forest", "open")[rbinom(nsite, 1, 0.5) + 1][j]) # habitat of each site
d$z <- rnorm(nrow(d))
zi <- plogis(-1 + 0.8 * d$z + 1.2 * (d$hab == "open"))
d$abund <- ifelse(runif(nrow(d)) < zi, 0, rpois(nrow(d), exp(0.5 + eta)))
fit_zi <- pglmm(abund ~ x + (1 | sp__) + (1 | site), data = d, family = "poisson",
                ziformula = ~ z + hab, cov_ranef = list(sp = phy))
summary(fit_zi)
#> Generalized linear mixed model for zero-inflated poisson data fit by Laplace approximation (restricted maximum likelihood)
#> 
#> Formula: abund ~ x + (1 | sp__) + (1 | site)
#> 
#> logLik    AIC    BIC 
#>  -1074   2164   2202 
#> 
#> Zero-inflation model (logit link): ~z + hab
#>             Estimate Std.Error Zscore   Pvalue    
#> (Intercept)  -0.9742    0.2134 -4.565 4.99e-06 ***
#> z             0.7608    0.1136  6.699 2.10e-11 ***
#> habopen       1.0590    0.2475  4.279 1.88e-05 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> Random effects:
#>        Variance Std.Dev
#> 1|sp    0.19907  0.4462
#> 1|sp__  0.09211  0.3035
#> 1|site  0.38541  0.6208
#> 
#> Number of observations: 900; groups: sp, 60; site, 15
#> 
#> Fixed effects:
#>               Value Std.Error Zscore   Pvalue    
#> (Intercept) 0.06337   0.27014  0.235    0.815    
#> x           0.26934   0.03719  7.241 4.44e-13 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

The table “Zero-inflation model (logit link)” has the coefficients of
`zi`; `fit_zi$zi` has the probability of each observation, and
`predict(newdata = , type = "response")` gives the mean `(1 - zi) * mu`
for new data. The estimates, standard errors and log-likelihood are
those of
`glmmTMB(abund ~ x + propto(0 + sp | g, C) + (1 | sp) + (1 | site), ziformula = ~ z + hab, family = poisson)`,
which is several times slower. Covariates in `ziformula` need
`bayes = FALSE`.

## Known sampling variances: phylogenetic meta-analysis (`samp_var`)

In a meta-analysis, each row of the data is an effect size (e.g. a log
response ratio or Hedges’ g, from
[`metafor::escalc()`](https://wviechtb.github.io/metafor/reference/escalc.html))
with its sampling variance, one row per effect size: a species can have
several rows (from several studies, populations or traits). `samp_var`
gives these known variances (a column of `data`, or `samp_var = se^2`
for standard errors), and the model is

`y = X b + Z u + e + m`, with `m ~ N(0, diag(samp_var))` and the
residual `e` estimated (it can be zero)

as
`metafor::rma.mv(yi, vi, random = list(~ 1 | sp, ~ 1 | sp_phy, ~ 1 | study, ~ 1 | obs), R = list(sp_phy = C))`,
with the same estimates, but with the sparse phylogenetic code (with
1000 species and 2475 effect sizes, 0.5 seconds instead of 27 seconds).

``` r

set.seed(3)
n_es <- sample(1:4, nsp, replace = TRUE) # number of effect sizes of each species
ma <- data.frame(sp = rep(phy$tip.label, n_es))
ma$study <- paste0("st", sample(1:25, nrow(ma), replace = TRUE))
ma$temp <- rnorm(nrow(ma))
ma$vi <- runif(nrow(ma), 0.02, 0.4) # known sampling variances
u_study <- setNames(rnorm(25, sd = 0.2), paste0("st", 1:25))
ma$yi <- 0.2 + 0.3 * ma$temp + u_phy[match(ma$sp, phy$tip.label)] + u_study[ma$study] +
  rnorm(nrow(ma), sd = 0.2) + rnorm(nrow(ma), sd = sqrt(ma$vi))
fit_ma <- pglmm(yi ~ temp + (1 | sp__) + (1 | study), data = ma,
                cov_ranef = list(sp = phy), samp_var = vi)
summary(fit_ma)
#> Linear mixed model fit by restricted maximum likelihood
#> 
#> Formula: yi ~ temp + (1 | sp__) + (1 | study)
#> 
#> logLik    AIC    BIC 
#> -123.0  257.9  276.4 
#> 
#> Random effects:
#>           Variance Std.Dev
#> 1|sp     0.0009891 0.03145
#> 1|sp__   0.2429275 0.49288
#> 1|study  0.0436150 0.20884
#> residual 0.0000000 0.00000
#> 
#> Heterogeneity (known sampling variances; typical sampling variance 0.1274):
#>           Variance    I2  share
#> 1|sp     0.0009891  0.2%   0.3%
#> 1|sp__   0.2429275 58.5%  84.5%
#> 1|study  0.0436150 10.5%  15.2%
#> residual 0.0000000  0.0%   0.0%
#> total    0.2875317 69.3% 100.0%
#> Test of residual heterogeneity: QE(df = 159) = 447.7, p-value < 2.2e-16
#> 
#> Number of observations: 161; groups: sp, 60; study, 25
#> 
#> Fixed effects:
#>               Value Std.Error Zscore   Pvalue    
#> (Intercept) -0.3381    0.3175 -1.065    0.287    
#> temp         0.2087    0.0317  6.584 4.59e-11 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

The variances of the random terms are absolute ones (the residual
variance is a parameter like the others, and can be zero).
[`summary()`](https://rdrr.io/r/base/summary.html) adds the
heterogeneity statistics of
[`pglmm_heterogeneity()`](https://daijiang.github.io/phyr/reference/pglmm_heterogeneity.md),
as in metafor and Nakagawa and Santos (2012):

- the typical sampling variance, `(n - p) / tr(P)`;
- `I2` of each term: its variance over the total variance of the effect
  sizes (with the typical sampling variance), so that the `I2` of the
  terms add up to the total `I2`, the proportion of the variation that
  is not sampling error;
- `share`: the proportion of the variance of all the terms; for
  `1|sp__`, the phylogenetic heritability `H2`;
- `QE`: the test of residual heterogeneity (whether the effect sizes
  vary more than their sampling variances).

Notes:

- With one effect size per species, the non-phylogenetic term `1|sp` is
  confounded with the residual: use
  `pglmm_compare(yi ~ temp, data = , phy = , samp_var = vi)` (or
  `add.obs.re = FALSE`); the same holds for species means with their
  standard errors in comparative analyses (`samp_var = se^2`).
- `add.obs.re = FALSE` fits no residual variance (as `rma.mv()` without
  `~ 1 | obs`).
- The sampling errors of the rows are assumed independent; for
  correlated ones (a full variance-covariance matrix of the sampling
  errors, e.g. effect sizes that share a control group), use
  [`metafor::rma.mv()`](https://wviechtb.github.io/metafor/reference/rma.mv.html).
- `samp_var` is for gaussian models (effect sizes are analysed on a
  scale where they are about normal); for counts and proportions, the
  family already includes the sampling variance: fit the raw data with
  that family.

## Data arguments: `subset`, `na.action` and `contrasts`

As in [`lm()`](https://rdrr.io/r/stats/lm.html) and `lme4`, `subset`
selects rows of `data` (the fit is that of `data[subset, ]`, with the
levels and phylogeny of the rows used), `na.action` says what to do with
missing values (`na.omit`, the default, drops them with a message; with
`na.exclude`, [`residuals()`](https://rdrr.io/r/stats/residuals.html),
[`fitted()`](https://rdrr.io/r/stats/fitted.values.html) and
[`predict()`](https://rdrr.io/r/stats/predict.html) have `NA` for these
rows; `na.fail` gives an error), and `contrasts` sets the contrasts of
factors (also those of `ziformula`):

``` r

fit_s <- pglmm(y ~ x + hab + (1 | sp__) + (1 | site), data = d, cov_ranef = list(sp = phy),
               subset = x > -1, contrasts = list(hab = "contr.sum"))
fixef(fit_s)
#>                   Value  Std.Error     Zscore       Pvalue
#> (Intercept) -0.51859971 0.25589901 -2.0265796 4.270542e-02
#> x            0.31937957 0.04940846  6.4640659 1.019265e-10
#> hab1        -0.09585104 0.16330464 -0.5869462 5.572399e-01
```

## Confidence intervals

[`confint()`](https://rdrr.io/r/stats/confint.html) gives Wald intervals
for the fixed effects and profile likelihood intervals for the variances
(as `confint(method = "profile")` of lme4). They show how well the data
separate the phylogenetic and non-phylogenetic variances: when the two
are hard to separate, both intervals are wide, and include zero.

``` r

confint(fit)
#>                   2.5 %     97.5 %
#> (Intercept) -1.01860989 0.03046052
#> x            0.23805031 0.37299987
#> 1|sp         0.06455979 0.23166409
#> 1|sp__       0.01389962 0.59281220
#> 1|site       0.20103914 0.97022062
#> residual     1.01750269 1.23421302
```

## Comparing models

[`anova()`](https://rdrr.io/r/stats/anova.html) compares nested models
with likelihood ratio tests. Models with different fixed effects fitted
with `REML = TRUE` are refitted by maximum likelihood. When the models
differ by a variance, the p-value is conservative (a variance of zero is
at the boundary of its range);
[`pglmm_profile_LRT()`](https://daijiang.github.io/phyr/reference/pglmm-profile-LRT.md)
tests a random term with the p-value halved.

``` r

fit0 <- pglmm(y ~ x + (1 | sp) + (1 | site), data = d)
anova(fit0, fit)
#> fit0: y ~ x + (1 | sp) + (1 | site)
#> fit: y ~ x + (1 | sp__) + (1 | site)
#> 
#>      npar    AIC    BIC  logLik deviance  Chisq Df Pr(>Chisq)   
#> fit0    5 2792.2 2816.2 -1391.1   2782.2                        
#> fit     6 2784.4 2813.2 -1386.2   2772.4 9.8333  1   0.001714 **
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
pglmm_profile_LRT(fit, re.number = which(names(fit$ss) == "1|sp__"))
#> $LR
#> [1] 9.833294
#> 
#> $df
#> [1] 1
#> 
#> $Pr
#> [1] 0.0008569058
#> 
#> $method
#> [1] "profile"
```

These tests rely on the chi-square distribution of the likelihood ratio,
which can be a poor approximation with few levels of the random terms or
few effectively independent species: in simulations of binary data with
phylogenetic signal (100 species, 15 sites), the Wald test of a fixed
effect rejected a true null hypothesis in about 9% of the data sets and
the likelihood ratio test of
[`anova()`](https://rdrr.io/r/stats/anova.html) in about 11%, instead of
5%.
[`pglmm_boot_LRT()`](https://daijiang.github.io/phyr/reference/pglmm_boot_LRT.md)
gives a parametric bootstrap test instead (as
[`pbkrtest::PBmodcomp()`](https://rdrr.io/pkg/pbkrtest/man/pb__modcomp.html)),
from refits of both models to responses simulated from the smaller one;
it rejected the true null hypothesis in 4% of the data sets:

``` r

fit_x0 <- pglmm(y ~ 1 + (1 | sp__) + (1 | site), data = d, cov_ranef = list(sp = phy))
pglmm_boot_LRT(fit, fit_x0, nsim = 500, seed = 1, ncores = 4)
```

## Marginal means, marginal effects and effect plots

Models fitted with `bayes = FALSE` work with the emmeans (estimated
marginal means and contrasts), marginaleffects (slopes, comparisons and
predictions averaged over the data) and effects (effect plots) packages.
They use the fixed effects and their covariance matrix, with the random
effects at zero, as for lme4 models (for marginaleffects, use
`re.form = NA` for that; by default, its predictions include the
estimated random effects). Until marginaleffects knows the class of phyr
models, set an option first:

``` r

emmeans::emmeans(fit, ~ 1, at = list(x = c(-1, 0, 1)))
options(marginaleffects_model_classes = "communityPGLMM")
marginaleffects::avg_slopes(fit_nb, variables = "x", re.form = NA)
plot(effects::Effect("x", fit_nb))
```

## Residual diagnostics

The DHARMa package calculates scaled residuals from simulations of the
fitted model ([`simulate()`](https://rdrr.io/r/stats/simulate.html)). It
warns that the class of the model is not among those it lists, but the
residuals are correct.

``` r

res <- suppressWarnings(DHARMa::simulateResiduals(fit_nb, n = 250))
plot(res)
```

![](pglmm_files/figure-html/dharma-1.png)

## Phylogenetic uncertainty

To account for the uncertainty of the phylogeny, the model can be fitted
with several candidate trees (e.g. from the posterior distribution of a
Bayesian phylogenetic analysis) and the estimates combined with Rubin’s
rules, treating the trees as imputations of the unknown phylogeny.
[`tidy()`](https://generics.r-lib.org/reference/tidy.html) and
[`glance()`](https://generics.r-lib.org/reference/glance.html) (generics
of the broom packages) make
[`mice::pool()`](https://amices.org/mice/reference/pool.html) work with
these models:

``` r

trees <- replicate(50, ape::rcoal(nsp, tip.label = phy$tip.label), simplify = FALSE)
fits <- lapply(trees, function(tr) {
  pglmm(y ~ x + (1 | sp__) + (1 | site), data = d, cov_ranef = list(sp = tr))
})
summary(mice::pool(mice::as.mira(fits)))
```

## Spatial random terms (`pglmm_mesh()`)

Sites close to each other are often more alike than distant ones, beyond
what the covariates explain. A spatial term treats the sites as a
phylogenetic term treats the species: `(1 | site__)` with
`cov_ranef = list(site = pglmm_mesh(...))` fits `1|site__`, a Gaussian
field over space with a Matern covariance (smoothness 1), and `1|site`,
independent among sites. The variance and the range of the field (the
distance at which the correlation is about 0.13) are estimated. The
field is that of the SPDE approach ([Lindgren et
al. 2011](https://doi.org/10.1111/j.1467-9868.2011.00777.x), the model
of INLA and sdmTMB):
[`pglmm_mesh()`](https://daijiang.github.io/phyr/reference/pglmm_mesh.md)
builds a triangular mesh over the locations of the sites (with the
fmesher package), over which the precision matrix of the field is
sparse, so that models with thousands of sites stay fast. Each site has
one location.

The data below have 20 species at 100 sites, with a spatial field of
range about 3 in a 10 x 10 square:

``` r

set.seed(2)
nsp2 <- 20
nsite2 <- 100
phy2 <- ape::rcoal(nsp2, tip.label = paste0("sp", 1:nsp2))
sites <- data.frame(site = paste0("s", 1:nsite2), X = runif(nsite2, 0, 10), Y = runif(nsite2, 0, 10))
d2 <- merge(expand.grid(sp = phy2$tip.label, site = sites$site, stringsAsFactors = FALSE), sites)
d2$x <- rnorm(nrow(d2))
V_site <- exp(-as.matrix(dist(sites[, c("X", "Y")])) / 1.5)
surface <- as.vector(t(chol(V_site)) %*% rnorm(nsite2))[match(d2$site, sites$site)]
u_sp <- rnorm(nsp2, sd = 0.5)[match(d2$sp, phy2$tip.label)]
d2$y <- 0.3 * d2$x + surface + u_sp + rnorm(nrow(d2))
d2$count <- rpois(nrow(d2), exp(-0.5 + 0.3 * d2$x + surface + u_sp))
```

The mesh takes the locations from the data (`~ X + Y`, one location per
level of `group`); `plot(mesh)` shows it. A model can have phylogenetic
and spatial terms together:

``` r

mesh <- pglmm_mesh(~ X + Y, data = d2, group = "site")
mesh
#> Mesh of 100 sites with 635 nodes; range estimated (shared by its terms)
fit_sp <- pglmm(y ~ x + (1 | sp__) + (1 | site__), data = d2, cov_ranef = list(sp = phy2, site = mesh))
summary(fit_sp)
#> Linear mixed model fit by restricted maximum likelihood
#> 
#> Formula: y ~ x + (1 | sp__) + (1 | site__)
#> 
#> logLik    AIC    BIC 
#>  -2993   6001   6046 
#> 
#> Random effects:
#>          Variance Std.Dev
#> 1|sp      0.26408  0.5139
#> 1|sp__    0.15906  0.3988
#> 1|site    0.08594  0.2932
#> 1|site__  0.76094  0.8723
#> residual  1.00631  1.0032
#> 
#> Range of the spatial terms (estimated):
#>          Range
#> 1|site__ 3.471
#> 
#> Number of observations: 2000; groups: sp, 20; site, 100
#> 
#> Fixed effects:
#>               Value Std.Error Zscore Pvalue    
#> (Intercept) 0.27164   0.41746  0.651  0.515    
#> x           0.27766   0.02296 12.094 <2e-16 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

[`ranef()`](https://daijiang.github.io/phyr/reference/ranef.md) gives
the values of the field at the sites, and
[`predict()`](https://rdrr.io/r/stats/predict.html) those at new sites
from their locations (the columns of the formula of
[`pglmm_mesh()`](https://daijiang.github.io/phyr/reference/pglmm_mesh.md);
the non-spatial term `1|site` of a new site is zero with
`allow.new.levels = TRUE`).
[`confint()`](https://rdrr.io/r/stats/confint.html) gives profile
likelihood intervals of the variance and of the range:

``` r

head(ranef(fit_sp)[["1|site__"]])
#>   site   estimate
#> 1   s1 -0.7386110
#> 2  s10 -0.9527296
#> 3 s100 -0.2042638
#> 4  s11 -0.1293523
#> 5  s12 -0.9524125
#> 6  s13  0.6965336
new_sites <- data.frame(sp = "sp1", site = c("a", "b"), X = c(2, 8), Y = c(2, 8), x = 0)
predict(fit_sp, newdata = new_sites, allow.new.levels = TRUE)
#>       Y_hat
#> 1 0.4138334
#> 2 0.4128312
confint(fit_sp, parm = c("1|site__", "1|site__:range"))
#>                    2.5 %   97.5 %
#> 1|site__       0.4135395 2.103550
#> 1|site__:range 2.1135071 7.511414
```

The other families are fitted by the Laplace approximation
(`method = "Laplace"`, the default), whose standard errors of the fixed
effects include the uncertainty of the range (as those of sdmTMB):

``` r

fit_sp_pois <- pglmm(count ~ x + (1 | sp__) + (1 | site__), data = d2, family = "poisson",
                     cov_ranef = list(sp = phy2, site = mesh))
#> We add an observation-level random term '1|obs' for poisson and binomial data.
#> boundary (singular) fit: the variance of 1|obs is (close to) zero; see ?pglmm_is_singular
summary(fit_sp_pois)
#> Generalized linear mixed model for poisson data fit by Laplace approximation (restricted maximum likelihood)
#> 
#> Formula: count ~ x + (1 | sp__) + (1 | site__)
#> 
#> logLik    AIC    BIC 
#>  -2292   4600   4645 
#> 
#> Random effects:
#>          Variance Std.Dev
#> 1|sp       0.2449  0.4949
#> 1|sp__     0.1268  0.3562
#> 1|site     0.1108  0.3328
#> 1|site__   0.5993  0.7741
#> 1|obs      0.0000  0.0000
#> 
#> Range of the spatial terms (estimated):
#>          Range
#> 1|site__ 3.356
#> 
#> Number of observations: 2000; groups: sp, 20; site, 100
#> 
#> Fixed effects:
#>                Value Std.Error Zscore Pvalue    
#> (Intercept) -0.23163   0.37531 -0.617  0.537    
#> x            0.29944   0.02171 13.790 <2e-16 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

With the same mesh, the log-likelihoods are those of sdmTMB (gaussian,
poisson and binomial models, ML and REML, to 1e-6 or better) and the
estimates agree to 5 or 6 digits, with fits faster than those of sdmTMB.
Some options:

- The range can be fixed instead of estimated, with
  `pglmm_mesh(range = )`, e.g. when the data hardly estimate it
  ([`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) warns
  when the estimate is at its bound) or to compare a few ranges by their
  log-likelihood.
- The default mesh has edges of about a fifteenth of the diameter of the
  sites (the diagonal of the rectangle around them; `max.edge`); they
  should be shorter than about a fifth of the range. A coarser mesh is
  faster, a finer one more accurate for short ranges.
- Nested terms give each species its own field: `(1 | sp@site__)`
  independent fields with the same variance and range, and
  `(1 | sp__@site__)` fields correlated among species by the phylogeny.
  Their time grows with the number of species times the number of nodes
  of the mesh. Random slopes such as `(x | site__)` give an effect of
  `x` that varies smoothly in space.
- The spatial terms of a mesh (e.g. `(1 | site__)` and
  `(1 | sp__@site__)`) share one range by default, with their own
  variances, as `share_range` of sdmTMB: the likelihood ratio test of
  the variance of `(1 | sp__@site__)` (phylogenetic signal in the
  spatial distributions of the species) then adds no other parameter. In
  simulations with 20 species at 50 sites, it rejected 6.5 to 7% of the
  null data sets at the 5% level, as the same test without space
  (`(1 | sp__@site)`);
  [`pglmm_boot_LRT()`](https://daijiang.github.io/phyr/reference/pglmm_boot_LRT.md)
  gives an exact level. With `pglmm_mesh(share_range = FALSE)`, each
  term has its own range, and the test rejected 12%, since the range of
  the nested term exists only under the alternative. With
  `bayes = TRUE`, each spatial term has its own range (INLA cannot share
  one).
- `method = "PQL"` and known sampling variances (`samp_var`) are not
  available with spatial terms yet.

With `bayes = TRUE`, the spatial term is the SPDE model of INLA, with
penalized complexity priors on its standard deviation (that of the other
terms) and on its range (`prior.range` of
[`pglmm_mesh()`](https://daijiang.github.io/phyr/reference/pglmm_mesh.md),
by default P(range \< a twentieth of the diameter of the sites) = 0.05,
a weak prior towards smooth fields).
[`summary()`](https://rdrr.io/r/base/summary.html) and
[`confint()`](https://rdrr.io/r/stats/confint.html) give the posterior
of the range with the variances, and
[`ranef()`](https://daijiang.github.io/phyr/reference/ranef.md),
[`predict()`](https://rdrr.io/r/stats/predict.html) and
[`simulate()`](https://rdrr.io/r/stats/simulate.html) work as with
`bayes = FALSE`. Nested terms with a phylogeny (`(1 | sp__@site__)`) are
not available with `bayes = TRUE` yet; `(1 | sp@site__)` is.

``` r

fit_sp_b <- pglmm(count ~ x + (1 | sp__) + (1 | site__), data = d2, family = "poisson",
                  cov_ranef = list(sp = phy2, site = mesh), bayes = TRUE)
summary(fit_sp_b)
confint(fit_sp_b, parm = c("1|site__", "1|site__:range"), level = 0.9)
```

## Temporal random terms (`pglmm_ar1()`)

Years (or other times) close to each other are often more alike too.
`(1 | year__)` with `cov_ranef = list(year = pglmm_ar1())` fits
`1|year__`, an AR1 (Ornstein-Uhlenbeck) process over time, with
correlation `rho^|t - t'|` between the effects of two years, and
`1|year`, independent among years; the variance and `rho` are estimated
(or `rho` fixed, `pglmm_ar1(rho = )`). The times are those of the levels
(numbers, e.g. years), or given to
[`pglmm_ar1()`](https://daijiang.github.io/phyr/reference/pglmm_ar1.md)
(a named vector, or a column of the data); they can be unequally spaced,
and `rho` can be negative when the steps are whole numbers. As for
spatial terms, the precision matrix of the process is sparse, and the
log-likelihoods are those of glmmTMB’s `ar1()`.

``` r

set.seed(3)
years <- 1991:2020
d3 <- expand.grid(sp = paste0("sp", 1:10), year = years, stringsAsFactors = FALSE)
v_year <- as.vector(arima.sim(list(ar = 0.7), n = length(years), sd = sqrt(1 - 0.7^2)))
d3$x <- rnorm(nrow(d3))
d3$y <- 0.3 * d3$x + v_year[d3$year - 1990] + rnorm(10, sd = 0.5)[match(d3$sp, paste0("sp", 1:10))] + rnorm(nrow(d3))
fit_ar <- pglmm(y ~ x + (1 | sp) + (1 | year__), data = d3, cov_ranef = list(year = pglmm_ar1()))
summary(fit_ar)
#> Linear mixed model fit by restricted maximum likelihood
#> 
#> Formula: y ~ x + (1 | sp) + (1 | year__)
#> 
#> logLik    AIC    BIC 
#> -461.7  937.5  963.4 
#> 
#> Random effects:
#>          Variance Std.Dev
#> 1|sp       0.3200  0.5657
#> 1|year     0.1437  0.3790
#> 1|year__   0.7646  0.8744
#> residual   0.9661  0.9829
#> 
#> Correlation of the AR1 terms (rho) (estimated):
#>             rho
#> 1|year__ 0.7286
#> 
#> Number of observations: 300; groups: sp, 10; year, 30
#> 
#> Fixed effects:
#>                 Value Std.Error Zscore   Pvalue    
#> (Intercept) -0.001266  0.427361 -0.003    0.998    
#> x            0.310063  0.059240  5.234 1.66e-07 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
confint(fit_ar, parm = c("1|year__", "1|year__:rho"))
#>                  2.5 %   97.5 %
#> 1|year__     0.1744538 315.1331
#> 1|year__:rho 0.2596110   0.9990
```

With 30 years, `rho` and the variance are not well separated: the data
cannot exclude a `rho` near one with a large variance (nearly a random
walk), so that the profile intervals are wide.

Times without data (gaps, or years after the data) can be given to
[`pglmm_ar1()`](https://daijiang.github.io/phyr/reference/pglmm_ar1.md),
e.g. `pglmm_ar1(times = setNames(1991:2025, 1991:2025))`:
[`ranef()`](https://daijiang.github.io/phyr/reference/ranef.md) then
gives the process at all of them, and
[`predict()`](https://rdrr.io/r/stats/predict.html) uses them for new
years. Temporal terms work for the families of spatial terms (gaussian,
and the others with the Laplace approximation), with phylogenetic and
spatial terms in the same model
(e.g. `(1 | sp__) + (1 | site__) + (1 | year__)`), and with
`bayes = TRUE` (INLA’s `ar1` model, for times in whole units).

Each species (or site) can also have its own changes over time:
`(1 | sp@year__)` for independent species, and with a phylogeny,
`(1 | sp__@year__)`, where closely related species change in similar
ways. All the temporal terms of `year` have the same `rho` by default
(`pglmm_ar1(share_rho = FALSE)` for one per term).

``` r

set.seed(4)
tree3 <- ape::rcoal(20, tip.label = paste0("sp", 1:20))
d4 <- expand.grid(sp = tree3$tip.label, year = 2001:2015, stringsAsFactors = FALSE)
# changes over time of the species, similar in related species
change <- t(chol(ape::vcv(tree3, corr = TRUE))) %*% matrix(rnorm(20 * 15), 20) %*%
  chol(0.7^abs(outer(1:15, 1:15, "-")))
d4$x <- rnorm(nrow(d4))
d4$y <- 0.3 * d4$x + change[cbind(match(d4$sp, tree3$tip.label), d4$year - 2000)] + rnorm(nrow(d4), sd = 0.7)
d4 <- d4[runif(nrow(d4)) < 0.6, ] # species are not observed every year
fit_ar2 <- pglmm(y ~ x + (1 | sp__) + (1 | sp__@year__), data = d4,
                 cov_ranef = list(sp = tree3, year = pglmm_ar1()))
summary(fit_ar2)
#> Linear mixed model fit by restricted maximum likelihood
#> 
#> Formula: y ~ x + (1 | sp__) + (1 | sp__@year__)
#> 
#> logLik    AIC    BIC 
#> -223.2  460.4  482.6 
#> 
#> Random effects:
#>               Variance Std.Dev
#> 1|sp           0.02584  0.1608
#> 1|sp__         0.54853  0.7406
#> 1|sp__@year__  1.19073  1.0912
#> residual       0.43485  0.6594
#> 
#> Correlation of the AR1 terms (rho) (estimated):
#>                  rho
#> 1|sp__@year__ 0.7854
#> 
#> Number of observations: 177; groups: sp, 20; year, 15
#> 
#> Fixed effects:
#>               Value Std.Error Zscore Pvalue  
#> (Intercept) 0.18215   0.68988  0.264 0.7918  
#> x           0.14009   0.06056  2.313 0.0207 *
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

With a mesh for the sites, `(1 | site__@year__)` is a space-time term: a
spatial field that changes over the years, with its variance, range and
`rho` (the AR1 spatiotemporal fields of sdmTMB, with the same
likelihood). The sites can be visited every year, some years only, or
once each.

``` r

set.seed(5)
sites5 <- data.frame(site = paste0("s", 1:60), X = runif(60, 0, 100), Y = runif(60, 0, 100))
d5 <- merge(expand.grid(site = sites5$site, year = 2001:2010), sites5)
field <- t(chol(exp(-as.matrix(dist(sites5[c("X", "Y")])) / 20))) %*% matrix(rnorm(600), 60) %*%
  chol(0.7^abs(outer(1:10, 1:10, "-")))
d5$x <- rnorm(nrow(d5))
d5$y <- 0.3 * d5$x + field[cbind(match(d5$site, sites5$site), d5$year - 2000)] + rnorm(nrow(d5), sd = 0.5)
d5 <- d5[runif(nrow(d5)) < 0.7, ] # sites are not visited every year
fit_st <- pglmm(y ~ x + (1 | site__@year__), data = d5,
                cov_ranef = list(site = pglmm_mesh(~ X + Y, data = d5, group = "site"),
                                 year = pglmm_ar1(times = setNames(2001:2011, 2001:2011))))
summary(fit_st)
#> Linear mixed model fit by restricted maximum likelihood
#> 
#> Formula: y ~ x + (1 | site__@year__)
#> 
#> logLik    AIC    BIC 
#> -527.5 1067.1 1091.3 
#> 
#> Random effects:
#>                 Variance Std.Dev
#> 1|site__@year__   0.8476  0.9207
#> residual          0.2314  0.4811
#> 
#> Range of the spatial terms (estimated):
#>                 Range
#> 1|site__@year__ 26.21
#> 
#> Correlation of the AR1 terms (rho) (estimated):
#>                   rho
#> 1|site__@year__ 0.726
#> 
#> Number of observations: 419; groups: site, 60; year, 10
#> 
#> Fixed effects:
#>               Value Std.Error Zscore Pvalue    
#> (Intercept) 0.11105   0.17619   0.63  0.529    
#> x           0.39469   0.03692  10.69 <2e-16 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
# the next year, at a new location
predict(fit_st, newdata = data.frame(site = "new", X = 50, Y = 50, year = 2011, x = 0), se.fit = TRUE)
#> $fit
#>         Y_hat
#> 1 -0.09460806
#> 
#> $se.fit
#>         1 
#> 0.7631962
```

## Maximum likelihood or Bayesian fit (`bayes`)

`bayes = FALSE` (the default) estimates the parameters by (restricted)
maximum likelihood; `bayes = TRUE` fits the same model with INLA. Both
are available for all the families, random slopes, nested terms (with
`repulsion`), covariance matrices in `cov_ranef`, `random.effects`
lists, offsets and prior weights, and give similar estimates. In
simulations of `y ~ x + (1 | sp__) + (1 | site) + (1 | sp__@site)` (200
species at 25 sites to 2000 species at 50 sites, all the families), the
fixed effects agreed to about 0.02, the nested variance and the
dispersion parameters to a few percent, and the posterior means of the
phylogenetic and site variances were up to about 15% larger than the
REML estimates (their posteriors are skewed to the right).

Choose by what you need from the fit, not by the size of the data:

- `bayes = FALSE` is faster at all the sizes we tried, and the gap does
  not close for large data: `bayes = TRUE` took 2 to 6 times as long (up
  to 30 times for gaussian models with complete data), e.g. 7 to 23
  seconds versus 42 to 97 seconds with 2000 species at 50 sites (100,000
  observations; see the vignette “Performance benchmark”). Its estimates
  and log-likelihoods are those of `lme4` and `glmmTMB`, and it gives
  REML, likelihood ratio tests
  ([`anova()`](https://rdrr.io/r/stats/anova.html),
  [`pglmm_profile_LRT()`](https://daijiang.github.io/phyr/reference/pglmm-profile-LRT.md),
  [`pglmm_boot_LRT()`](https://daijiang.github.io/phyr/reference/pglmm_boot_LRT.md)),
  profile likelihood intervals
  ([`confint()`](https://rdrr.io/r/stats/confint.html)), AIC and BIC,
  standard errors of predictions, simulations for new data, and residual
  diagnostics with DHARMa.
- `bayes = TRUE` gives posterior distributions: credible intervals of
  all the parameters (including variances and dispersion parameters),
  with weakly informative priors (`prior = "pc.prior.auto"`) that keep
  the uncertainty of variances that the data hardly identify, where
  maximum likelihood may give an estimate of zero; the marginal
  likelihood, DIC and WAIC; and posterior simulations. Use it when you
  want these.

Predictions of models fitted with `bayes = TRUE` have posterior standard
deviations (`se.fit = TRUE`) and equal-tailed credible intervals
(`interval = "credible"`, at any `level`), from `nsamp` samples of the
joint posterior of the fixed and random effects (with `re.form = NULL`,
the default) or from the posterior of the fixed effects
(`re.form = NA`);
[`ggeffects::ggpredict()`](https://strengejacke.github.io/ggeffects/reference/ggpredict.html)
uses them:

``` r

fit_b <- pglmm(y ~ x + (1 | sp__) + (1 | site), data = d, cov_ranef = list(sp = phy), bayes = TRUE)
predict(fit_b, newdata = d[1:5, ], interval = "credible", level = 0.9)
predict(fit_b, newdata = data.frame(x = c(-1, 0, 1)), re.form = NA, interval = "credible")
```

Zero-inflated models with `repulsion = TRUE` are fragile with INLA: they
start from the maximum likelihood fit (`ML.init = TRUE`, the default for
them) and still take minutes for a few hundred species and tens of sites
(1 to 4 minutes with 500 species at 30 sites, instead of a few seconds
with `bayes = FALSE`).

## Large phylogenies

As an example, with 5000 species at 20 sites (80,000 observations), the
binomial and poisson models `y ~ x + (1 | sp__) + (1 | site)` were
fitted by maximum likelihood in about 3 seconds each, with less than 0.5
GB of memory, while `glmmTMB()` with the same model (a `propto()` term
with the phylogenetic correlation matrix) needed about 11 to 12 minutes
and 12 to 13 GB, with the same estimates (see the vignette “Performance
benchmark”). Nothing special is needed for such models:

``` r

library(phyr)
nsp <- 5000
nsite <- 20
phy <- ape::rcoal(nsp, tip.label = paste0("sp", 1:nsp))
d <- expand.grid(sp = phy$tip.label, site = paste0("s", 1:nsite))
d$x <- rnorm(nrow(d))
d$y <- rbinom(nrow(d), 1, plogis(0.3 * d$x))
fit <- pglmm(y ~ x + (1 | sp__) + (1 | site), data = d, family = "binomial",
             cov_ranef = list(sp = phy))
```

On a Mac, R is several times faster with Apple’s Accelerate BLAS
library: [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md)
shows a message with the command to switch for large models when R uses
its reference BLAS.

## Fit a binomial model with success and failures

To fit a binomial model to a data frame with columns of success and
failures (say named as `yes` and `no`, respectively), use

``` r

pglmm(cbind(yes, no) ~ 1 + x, data = dat, family = 'binomial')
```

## Prepare random terms for complex models that cannot be set up with formula

Sometimes, users may want to prepare their own list of random terms to
fit phylogenetic generalized linear mixed models in more flexible ways.
For example, users may want to add an extra random term on top of those
specified by the model formula. For this, we can extract the list of
random terms generated by the model formula using
[`prep_dat_pglmm()`](https://daijiang.github.io/phyr/reference/prep_dat_pglmm.md)
and then append the one we want to add. See
[`?phyr::prep_dat_pglmm`](https://daijiang.github.io/phyr/reference/prep_dat_pglmm.md)
for details about its arguments. Models with `random.effects` are fitted
with the sparse code (and binomial and poisson models with the Laplace
approximation); covariance matrices that come from a phylogeny are
converted back to it, and identical rows of a covariance matrix of the
observations (e.g. replicated observations of a species at a site) are
merged (see `random.effects` in
[`?pglmm`](https://daijiang.github.io/phyr/reference/pglmm.md)).

## Other functions to work with models fitted with `pglmm()`

All models fitted with
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) have
class of `communityPGLMM`. Here is a list of functions that can be used
with these models.

- [`summary()`](https://rdrr.io/r/base/summary.html),
  [`print()`](https://rdrr.io/r/base/print.html): summary of the fit
- [`fixef()`](https://daijiang.github.io/phyr/reference/fixef.md):
  estimates of fixed effects, with their standard errors and p-values;
  [`coef()`](https://rdrr.io/r/stats/coef.html) and
  [`vcov()`](https://rdrr.io/r/stats/vcov.html): the estimates as a
  vector and their covariance matrix
- [`ranef()`](https://daijiang.github.io/phyr/reference/ranef.md):
  estimates of each level of random terms (e.g. one value per species),
  optionally with their conditional standard deviations
  (`condVar = TRUE`); `as.data.frame(ranef(fit))` gives them in one long
  data frame, as for lme4
- [`VarCorr()`](https://daijiang.github.io/phyr/reference/VarCorr.md):
  variances and standard deviations of random terms (for terms with a
  covariance matrix, on the scale of the standardized matrix: with the
  default `standardize_cov = "diag"`, the variance of an average level)
- [`confint()`](https://rdrr.io/r/stats/confint.html): confidence
  intervals of fixed effects and variances
- [`logLik()`](https://rdrr.io/r/stats/logLik.html),
  [`AIC()`](https://rdrr.io/r/stats/AIC.html),
  [`BIC()`](https://rdrr.io/r/stats/AIC.html),
  [`anova()`](https://rdrr.io/r/stats/anova.html): log-likelihood and
  model comparison
- [`pglmm_profile_LRT()`](https://daijiang.github.io/phyr/reference/pglmm-profile-LRT.md):
  likelihood ratio test of random terms
- [`pglmm_boot_LRT()`](https://daijiang.github.io/phyr/reference/pglmm_boot_LRT.md):
  parametric bootstrap likelihood ratio test of nested models
- [`pglmm_is_singular()`](https://daijiang.github.io/phyr/reference/pglmm_is_singular.md):
  whether the fit is at the boundary (variances estimated at zero)
- [`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
  [`pglmm_predicted_values()`](https://daijiang.github.io/phyr/reference/pglmm-predicted-values.md):
  fitted values
- [`predict()`](https://rdrr.io/r/stats/predict.html): predicted values,
  also for new data (`newdata`), with standard errors and confidence
  intervals (`bayes = FALSE`) or posterior standard deviations and
  credible intervals (`bayes = TRUE`)
- [`pglmm_heterogeneity()`](https://daijiang.github.io/phyr/reference/pglmm_heterogeneity.md):
  I2 of each term and the test of residual heterogeneity of models with
  known sampling variances (`samp_var`)
- [`residuals()`](https://rdrr.io/r/stats/residuals.html): residuals
- [`simulate()`](https://rdrr.io/r/stats/simulate.html): simulated
  responses (e.g. for DHARMa)
- [`update()`](https://rdrr.io/r/stats/update.html): refit with a
  changed formula or arguments
- [`tidy()`](https://generics.r-lib.org/reference/tidy.html),
  [`glance()`](https://generics.r-lib.org/reference/glance.html): data
  frames of the estimates and of the fit (broom and broom.mixed)
- [`terms()`](https://rdrr.io/r/stats/terms.html),
  [`model.matrix()`](https://rdrr.io/r/stats/model.matrix.html): terms
  and design matrix of the fixed effects; with them, the emmeans,
  marginaleffects and effects packages work with these models
- [`pglmm_iV()`](https://daijiang.github.io/phyr/reference/pglmm_iV.md):
  inverse of the covariance matrix of the observations
- [`pglmm_matrix_structure()`](https://daijiang.github.io/phyr/reference/pglmm-matrix-structure.md):
  the whole covariance matrix
- [`pglmm_plot_ranef()`](https://daijiang.github.io/phyr/reference/pglmm-plot-re.md),
  [`pglmm_plot_re()`](https://daijiang.github.io/phyr/reference/pglmm-plot-re.md):
  plot images of the covariance matrices of random terms, see the
  vignette `plot-re`
- [`plot_data()`](https://daijiang.github.io/phyr/reference/pglmm-plot-data.md):
  plot the data used (and optionally predicted) by the fitted model
- [`plot_bayes()`](https://daijiang.github.io/phyr/reference/plot_bayes.md):
  plot posterior distributions of random and fixed effects
  (`bayes = TRUE`)
