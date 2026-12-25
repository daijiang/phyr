# Usage of pglmm()

The purpose of this vignette is *not* to provide detailed explanation of
model set up and results. For this purpose, please read the
documentation of
[`?phyr::pglmm`](https://daijiang.github.io/phyr/reference/pglmm.md) and
the chapter 4 of [Ives 2018](https://leanpub.com/correlateddata). It
shows how models are fitted and how to work with the fits, with
simulated data. Spatial and temporal random terms have their own
vignette, [Phylogenetic, spatial and temporal models with
pglmm()](https://daijiang.github.io/phyr/articles/pglmm-space-time.md).
What changed between versions is in the
[NEWS](https://daijiang.github.io/phyr/news/index.html).

Why include phylogenetic random terms at all? When related species
respond alike, the species are not independent replicates, and models
without the phylogeny can reject a true null hypothesis (e.g. no effect
of a trait on community composition) far too often; see [Li & Ives
(2017)](https://doi.org/10.1111/2041-210X.12767), The statistical need
to include phylogeny in trait-based analyses of community composition,
*Methods in Ecology and Evolution* 8: 1192-1199.

## Fitting models

### Example data and a first model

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

### Phylogenetic, non-phylogenetic and nested terms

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

Nested terms are for combinations of two grouping variables. With
`(1 | sp__@site)`, closely related species have similar abundances at
the same site (phylogenetic attraction; with `repulsion = TRUE`,
different ones), beyond what the other terms explain; `(1 | sp@site)`
has independent values for the combinations. See
[`?pglmm`](https://daijiang.github.io/phyr/reference/pglmm.md) for all
the forms, and the vignette [Phylogenetic, spatial and temporal models
with
pglmm()](https://daijiang.github.io/phyr/articles/pglmm-space-time.md)
for terms of sites and years.

### Correlated intercepts and slopes

`(1 + x | sp__)` also estimates the correlation between the intercepts
and the slopes of the species, as `(1 + x | sp)` of lme4: one for the
phylogenetic values and one for the non-phylogenetic values.
`(1 | sp__) + (x | sp__)` has the same terms, independent.

``` r

fit_cor <- pglmm(y ~ x + (1 + x | sp__) + (1 | site), data = d, cov_ranef = list(sp = phy))
VarCorr(fit_cor)
confint(fit_cor, parm = "1+x|sp__:cor")
# are the correlations needed?
fit_ind <- pglmm(y ~ x + (1 | sp__) + (x | sp__) + (1 | site), data = d, cov_ranef = list(sp = phy))
anova(fit_ind, fit_cor)
```

[`anova()`](https://rdrr.io/r/stats/anova.html) tests the two
correlations together, and their intervals show which one differs from
zero; a wide interval that includes zero is not evidence of no
correlation.

Center `x` first, at its mean or another meaningful value:
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) does not
do it for random slopes. The fit of independent terms depends on where
`x` is zero, and the correlation is between the slopes and the
intercepts at `x = 0`. This applies to `bayes = FALSE` and
`bayes = TRUE`;
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) shows a
message when the mean of `x` is far from zero. Then:

| Situation | Random terms |
|----|----|
| The average effect of `x` is of interest, or there are few species | `(1 | sp__) + (x | sp__)` |
| About 50 species or more | fit both, and compare them with [`anova()`](https://rdrr.io/r/stats/anova.html) |
| The correlation is the question, or predictions are for new species far from the mean of `x` | `(1 + x | sp__)` |

Leaving out the random slope of the covariate of interest, or not
centering it, is usually a more serious problem than leaving out the
correlation. See the section “Correlated intercepts and slopes” of
[`?pglmm`](https://daijiang.github.io/phyr/reference/pglmm.md).

### Families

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
| `"zeroinflated.poisson"` | counts with excess zeros | log | `zi` (probability of zero inflation: the same for all observations, or depending on covariates with `ziformula`) | Laplace | yes | `glmmTMB(family = poisson, ziformula = )` |
| `"zeroinflated.nbinomial"` | overdispersed counts with excess zeros | log | `theta`, `zi` | Laplace | yes (constant `zi`) | `glmmTMB(family = nbinom2, ziformula = )` |
| `"zeroinflated.binomial"` | successes out of trials (or 0/1) with excess zeros | logit | `zi` | Laplace | yes | `glmmTMB(family = binomial, ziformula = )` |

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
  (see [below](#zi)) lets `zi` depend on covariates;
  `family = "poisson"`, `"nbinomial"` or `"binomial"` with a `ziformula`
  are the zero-inflated families.
- `family` also accepts the family objects and names of glmmTMB for
  these families
  (e.g. [`glmmTMB::nbinom2()`](https://rdrr.io/pkg/glmmTMB/man/nbinom2.html),
  [`glmmTMB::beta_family()`](https://rdrr.io/pkg/glmmTMB/man/nbinom2.html),
  `Gamma(link = "log")`).
- Gaussian models can have known sampling variances (`samp_var`, for
  phylogenetic meta-analyses; see [below](#samp-var)).
- All families take random slopes (also [correlated](#correlated) with
  the intercepts), nested terms (with `repulsion`), covariance matrices
  in `cov_ranef`, `random.effects` lists and
  [`offset()`](https://rdrr.io/r/stats/offset.html) terms, and work with
  the methods listed at the end of this vignette.

### Overdispersion, offsets, trials and weights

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

Binomial data with several trials are given as in
[`glm()`](https://rdrr.io/r/stats/glm.html), e.g. with columns `yes` and
`no` of the numbers of successes and failures:

``` r

pglmm(cbind(yes, no) ~ x + (1 | sp__), data = dat, family = "binomial", cov_ranef = list(sp = phy))
```

Prior weights (see the first note above) are given as in
[`lm()`](https://rdrr.io/r/stats/lm.html) and
[`glm()`](https://rdrr.io/r/stats/glm.html), e.g. with a column `w` of
weights in `d`:

``` r

pglmm(y ~ x + (1 | sp__) + (1 | site), data = d, cov_ranef = list(sp = phy), weights = w)
```

### Non-linear effects of covariates

The response to a gradient such as temperature is often not a straight
line. Curves are fixed effects: `poly(x, 2)` for a quadratic, or a
natural spline, `splines::ns(x, 3)`, for other shapes, whose second
argument is the number of coefficients (3 or 4 are enough for most
curves). They work with all the families and methods, and
[`predict()`](https://rdrr.io/r/stats/predict.html) calculates their
basis for new data as in the fit:

``` r

library(splines)
set.seed(5)
d5 <- data.frame(sp = rep(phy$tip.label, each = 8), temp = runif(8 * nsp, 0, 10))
u5 <- as.vector(t(chol(ape::vcv(phy, corr = TRUE))) %*% rnorm(nsp, sd = 0.5))
d5$y <- 2 * exp(-(d5$temp - 6)^2 / 8) + rep(u5, each = 8) + rnorm(nrow(d5), sd = 0.5)
fit_line <- pglmm(y ~ temp + (1 | sp__), data = d5, cov_ranef = list(sp = phy), REML = FALSE)
#> boundary (singular) fit: the variance of 1|sp__ is (close to) zero; see ?pglmm_is_singular
fit_ns <- pglmm(y ~ ns(temp, 4) + (1 | sp__), data = d5, cov_ranef = list(sp = phy), REML = FALSE)
# is the effect a straight line? (which ns() includes)
anova(fit_line, fit_ns)
#> fit_line: y ~ temp + (1 | sp__)
#> fit_ns: y ~ ns(temp, 4) + (1 | sp__)
#> 
#>          npar     AIC     BIC  logLik deviance  Chisq Df Pr(>Chisq)    
#> fit_line    5 1130.01 1150.88 -560.00  1120.01                         
#> fit_ns      8  779.03  812.42 -381.51   763.03 356.98  3  < 2.2e-16 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
# the curve of an average species, with its 95% confidence interval
grid <- data.frame(temp = seq(0, 10, length.out = 101))
curve <- predict(fit_ns, newdata = grid, re.form = NA, interval = "confidence")
plot(d5$temp, d5$y, col = "grey70", pch = 16, cex = 0.6, xlab = "temp", ylab = "y")
matlines(grid$temp, curve, col = "black", lty = c(1, 2, 2))
```

![](pglmm_files/figure-html/spline-1.png)

The coefficients of a spline have no meaning one by one: test the curve
as a whole, as above, and plot it. To compare numbers of coefficients,
use the AIC of fits with `REML = FALSE`. Interactions,
e.g. `ns(temp, 4) * treatment`, give a curve for each treatment. The
smooth terms of mgcv, `s(x)`, are not available.

### How models are fitted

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

### Maximum likelihood or Bayesian fit (`bayes`)

`bayes = FALSE` (the default) estimates the parameters by (restricted)
maximum likelihood; `bayes = TRUE` fits the same model with INLA. Both
are available for all the families, random slopes (also correlated with
the intercepts), nested terms (with `repulsion`), covariance matrices in
`cov_ranef`, `random.effects` lists, offsets and prior weights, and give
similar estimates. In simulations of
`y ~ x + (1 | sp__) + (1 | site) + (1 | sp__@site)` (200 species at 25
sites to 2000 species at 50 sites, all the families), the fixed effects
agreed to about 0.02, the nested variance and the dispersion parameters
to a few percent, and the posterior means of the phylogenetic and site
variances were up to about 15% larger than the REML estimates (their
posteriors are skewed to the right).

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
uses them. They take less than a second for hundreds of species, and a
few seconds for thousands. The samples are random: use
[`set.seed()`](https://rdrr.io/r/base/Random.html) for the same
intervals.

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

## Using the fitted models

### Residual diagnostics

The DHARMa package calculates scaled residuals from simulations of the
fitted model ([`simulate()`](https://rdrr.io/r/stats/simulate.html)). It
warns that the class of the model is not among those it lists, but the
residuals are correct.

``` r

res <- suppressWarnings(DHARMa::simulateResiduals(fit_nb, n = 250))
plot(res)
```

![](pglmm_files/figure-html/dharma-1.png)

### Confidence intervals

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

### Comparing models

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
#> [1] 9.833295
#> 
#> $df
#> [1] 1
#> 
#> $Pr
#> [1] 0.0008569051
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

### Predictions

[`predict()`](https://rdrr.io/r/stats/predict.html) gives the
predictions for new data, with standard errors (`se.fit = TRUE`) or
intervals. With `re.form = NA`, they are those of the fixed effects
only, for an average species and site. By default they include the
estimated random effects, also for a species at a site where it was not
observed, whose nested effect `1|sp__@site` is predicted from its
relatives at this site:

``` r

# add an effect of each species at each site, similar in related species
d$y_nested <- d$y + (t(chol(ape::vcv(phy, corr = TRUE))) %*% matrix(rnorm(nsp * nsite), nsp))[cbind(i, j)]
observed <- d[!(d$sp == "sp1" & d$site == "s1"), ]
fit_nested <- pglmm(y_nested ~ x + (1 | sp__) + (1 | site) + (1 | sp__@site), data = observed, cov_ranef = list(sp = phy))
new <- data.frame(sp = "sp1", site = "s1", x = 0)
predict(fit_nested, newdata = new, interval = "confidence")
#>      Y_hat     lower      upper
#> 1 -1.39582 -2.625759 -0.1658819
predict(fit_nested, newdata = new, re.form = NA, interval = "confidence")
#>       Y_hat     lower      upper
#> 1 -0.720679 -1.541196 0.09983827
```

New species are predicted from the phylogeny too, when `cov_ranef` of
[`predict()`](https://rdrr.io/r/stats/predict.html) gives a phylogeny
that includes them (with `allow.new.levels = TRUE`, as their
non-phylogenetic effect `1|sp` is unknown).

### Marginal means, marginal effects and effect plots

Models fitted with
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) work
with the emmeans (estimated marginal means and contrasts),
marginaleffects (slopes, comparisons and predictions averaged over the
data) and effects (effect plots) packages. They use the fixed effects
and their covariance matrix, with the random effects at zero, as for
lme4 models (for marginaleffects, use `re.form = NA` for that; by
default, its predictions include the estimated random effects). With
`bayes = TRUE`, emmeans and marginaleffects give credible intervals from
samples of the posterior, without p-values. Until marginaleffects knows
the class of phyr models, set an option first:

``` r

emmeans::emmeans(fit, ~ 1, at = list(x = c(-1, 0, 1)))
options(marginaleffects_model_classes = "communityPGLMM")
marginaleffects::avg_slopes(fit_nb, variables = "x", re.form = NA)
plot(effects::Effect("x", fit_nb))
```

### All the functions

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
  intervals of fixed effects, variances, and correlations of intercepts
  and slopes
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
  [`glance()`](https://generics.r-lib.org/reference/glance.html),
  [`augment()`](https://generics.r-lib.org/reference/augment.html): data
  frames of the estimates (with `exponentiate = TRUE`, odds ratios or
  ratios of means), of the fit, and of the data with fitted values and
  residuals (broom and broom.mixed)
- [`terms()`](https://rdrr.io/r/stats/terms.html),
  [`model.matrix()`](https://rdrr.io/r/stats/model.matrix.html): terms
  and design matrix of the fixed effects; with them, the emmeans,
  marginaleffects and effects packages work with these models
  (`bayes = FALSE` or `TRUE`)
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

## Special cases

### Zero inflation that depends on covariates (`ziformula`)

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
which is several times slower. With `bayes = TRUE`, `ziformula` can have
covariates with the poisson and binomial families (not with
`"nbinomial"`, which INLA does not have), and the table has credible
intervals. With 0/1 data, structural zeros are hard to tell from a low
probability of presence: a warning says when the standard errors or
credible intervals of these coefficients are too narrow to be right.

### Known sampling variances: phylogenetic meta-analysis (`samp_var`)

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
- `samp_var` is for gaussian models (effect sizes are analyzed on a
  scale where they are about normal); for counts and proportions, the
  family already includes the sampling variance: fit the raw data with
  that family.

### Data arguments: `subset`, `na.action` and `contrasts`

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

### Phylogenetic uncertainty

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

### Large phylogenies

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

### Random terms that cannot be set up with a formula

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
