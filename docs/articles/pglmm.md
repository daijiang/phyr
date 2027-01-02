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
species (random slopes `(0 + x | sp__)` likewise fit `x|sp__` and
`x|sp`). The variation among species is split between a part that
follows the phylogeny and a part specific to each species, and the data
decide which is more important (see the section “Phylogenetic and
non-phylogenetic terms” of
[`?pglmm`](https://daijiang.github.io/phyr/reference/pglmm.md)).

``` r

fit <- pglmm(y ~ x + (1 | sp__) + (1 | site), data = d, cov_ranef = list(sp = phy))
summary(fit)
#> Linear mixed model fit by maximum likelihood
#> 
#> Formula: y ~ x + (1 | sp__) + (1 | site)
#> 
#> logLik    AIC    BIC 
#>  -1383   2779   2807 
#> 
#> Random effects:
#>          Variance Std.Dev
#> 1|sp      0.13018  0.3608
#> 1|sp__    0.07834  0.2799
#> 1|site    0.39328  0.6271
#> residual  1.11761  1.0572
#> 
#> Number of observations: 900; groups: sp, 60; site, 15
#> 
#> Fixed effects:
#>               Value Std.Error Zscore Pvalue    
#> (Intercept) -0.4898    0.2515 -1.947 0.0515 .  
#> x            0.3055    0.0345  8.856 <2e-16 ***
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
#> [1] 0.3756919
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
`(1 | sp__) + (0 + x | sp__)` has the same terms, independent.

**Warning: `(x | sp)` is not the same as in lme4 and glmmTMB.** In
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md),
`(x | sp)` is the random slope alone, the same as `(0 + x | sp)`. In
these packages, it also has a random intercept and its correlation with
the slope, as `(1 + x | sp)`. Write `(0 + x | sp)` or `(1 + x | sp)`,
which have the same meaning in all of them. The printed formulas and the
names of the terms of a fit have the short form, e.g. `x|sp`.

``` r

fit_cor <- pglmm(y ~ x + (1 + x | sp__) + (1 | site), data = d, cov_ranef = list(sp = phy))
VarCorr(fit_cor)
confint(fit_cor, parm = "1+x|sp__:cor")
# are the correlations needed? (0 + x | sp__) is the same as (x | sp__) in pglmm()
fit_ind <- pglmm(y ~ x + (1 | sp__) + (0 + x | sp__) + (1 | site), data = d, cov_ranef = list(sp = phy))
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
| The average effect of `x` is of interest, or there are few species | `(1 | sp__) + (0 + x | sp__)` |
| About 50 species or more | fit both, and compare them with [`anova()`](https://rdrr.io/r/stats/anova.html) |
| The correlation is the question, or predictions are for new species far from the mean of `x` | `(1 + x | sp__)` |

Leaving out the random slope of the covariate of interest, or not
centering it, is usually a more serious problem than leaving out the
correlation. See the section “Correlated intercepts and slopes” of
[`?pglmm`](https://daijiang.github.io/phyr/reference/pglmm.md).

### Families

For help choosing a family, see [Choosing a model for ecological data
with
pglmm()](https://daijiang.github.io/phyr/articles/pglmm-choosing.md). It
uses a simulated plant survey to check whether counts need zero
inflation, and to analyze individual mass, total biomass with zeros, and
abundance classes.

The families of
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) (and
[`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)),
with what each supports. With `bayes = FALSE` (the default), models are
fitted by maximum likelihood (`REML = FALSE`, the default) or restricted
maximum likelihood (`REML = TRUE`); the estimates are those of the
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
| `"ordbeta"` | proportions with values of exactly 0 or 1 (e.g. cover with absences): ordered beta regression | logit | `phi` (precision), `cutzero` and `cutone` (cutpoints) | Laplace | yes | `glmmTMB(family = ordbeta())` |
| `"ordinal"` | ordered categories (e.g. cover classes): an ordered factor, or whole numbers | logit of the cumulative probabilities | `cutpoints` (the first one is 0) | Laplace | yes | [`ordinal::clmm()`](https://rdrr.io/pkg/ordinal/man/clmm.html) |
| `"tweedie"` | zeros and positive continuous values (e.g. biomass per plot) | log | `phi` and `power` (variance `phi * mu^power`, `1 < power < 2`) | Laplace | yes | `glmmTMB(family = tweedie())` |
| `"hurdle.Gamma"` | zeros and positive continuous values, with a separate model of the zeros | log | `shape`, `zi` (probability of zero, or depending on covariates with `ziformula`) | Laplace | yes | `glmmTMB(family = ziGamma(link = "log"), ziformula = )` |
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
  and binomial models with trials, zero-inflated or not
  (`add.obs.re = TRUE`), to account for overdispersion. `glmer()` and
  `glmmTMB()` do not add it: use `add.obs.re = FALSE` to fit the same
  model. Its variance is at zero, with a message, when the data have no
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
- In zero-inflated poisson and binomial models, overdispersion that is
  not modeled is taken for zero inflation. In simulated counts with an
  observation-level standard deviation of 0.8 and `zi = 0.25`, models
  without `1|obs` estimated `zi` as 0.34, and their 95% confidence
  intervals of the slope covered the true value in 54% of the data sets;
  with `1|obs`, 0.25 and 93%. With `bayes = FALSE`, let
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) add
  `1|obs` rather than writing `(1 | sp@site)` in the formula: the term
  is the same, but `1|obs` is integrated out exactly (by quadrature) in
  these models, where the Laplace approximation can fail.
- `"ordbeta"` has one linear predictor for the probabilities of 0 and 1
  and for the values in between;
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html) and
  `predict(type = "response")` give the mean with the values of 0 and 1.
  If the predictors can affect the presence and the cover where present
  in different ways, fit two models (`"binomial"` for the presence, and
  `"beta"` for the values above zero).
- `"ordinal"` models have an intercept, and their first cutpoint is 0:
  the thresholds of
  [`ordinal::clmm()`](https://rdrr.io/pkg/ordinal/man/clmm.html) are
  `fit$cutpoints` minus the intercept. Positive effects are towards the
  higher categories. `predict(type = "prob")` gives the probability of
  each category;
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html) and
  `predict(type = "response")` give the mean of the category numbers (1,
  2, …).
- `"tweedie"` or `"hurdle.Gamma"`? In Tweedie models, zeros are more
  likely where the mean is small, with one set of effects for both. In
  hurdle Gamma models, the effects in the formula are those of the
  positive values only, and the probability of zero has its own
  covariates (`ziformula`), without random effects. If species or sites
  differ in their probabilities of zero, fit two models, `"binomial"`
  for the presence and `"Gamma"` for the positive values, or a Tweedie
  model. Models fitted to the same response can be compared with
  [`AIC()`](https://rdrr.io/r/stats/AIC.html).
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
#> Generalized linear mixed model for negative binomial data fit by Laplace approximation (maximum likelihood)
#> 
#> Formula: count ~ x + offset(log(effort)) + (1 | sp__) + (1 | site)
#> 
#> logLik    AIC    BIC 
#>  -1242   2495   2524 
#> 
#> Dispersion parameter of the negative binomial distribution (theta):
#> theta 
#> 2.282 
#> 
#> Random effects:
#>        Variance Std.Dev
#> 1|sp     0.1543  0.3929
#> 1|sp__   0.1085  0.3294
#> 1|site   0.3957  0.6291
#> 
#> Number of observations: 900; groups: sp, 60; site, 15
#> 
#> Fixed effects:
#>               Value Std.Error Zscore   Pvalue    
#> (Intercept) -0.5042    0.2797 -1.802   0.0715 .  
#> x            0.2162    0.0400  5.403 6.54e-08 ***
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
fit_line <- pglmm(y ~ temp + (1 | sp__), data = d5, cov_ranef = list(sp = phy))
#> boundary (singular) fit: the variance of 1|sp__ is (close to) zero; see ?pglmm_is_singular
fit_ns <- pglmm(y ~ ns(temp, 4) + (1 | sp__), data = d5, cov_ranef = list(sp = phy))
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

Models are fitted by maximum likelihood by default (`REML = FALSE`,
since phyr 1.9.9; it was `REML = TRUE`), as in `glmmTMB()` and
[`lme4::glmer()`](https://rdrr.io/pkg/lme4/man/glmer.html), so that the
log-likelihoods and AIC of models with different fixed effects can be
compared. The variances estimated by maximum likelihood are a bit too
small, mostly with few levels of the grouping variables: use
`REML = TRUE` when the variances are the question, e.g. to measure
phylogenetic signal. It is the default of
[`lme4::lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html). The standard
errors of the fixed effects include the uncertainty of the estimated
variances and dispersion parameters, for all the families and with both
(as glmmTMB). The element `B.cov.given` of a fit has their covariance
matrix given the variances, as that of lme4. If the uncertainty cannot
be computed (e.g. a fit at a limit of its parameters), a warning says
so, and the standard errors are those given the variances.

Few models need other settings of the optimizer or of INLA. They are the
arguments of
[`pglmm_control()`](https://daijiang.github.io/phyr/reference/pglmm_control.md),
e.g. `pglmm(..., control = pglmm_control(optimizer = "bobyqa", s2.init = 0.1))`,
and can also be given directly to
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md), as in
earlier versions.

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
variances were mostly within 13% of the REML estimates (site variances
often larger, as their posteriors are skewed to the right).

Choose by what you need from the fit, not by the size of the data:

- `bayes = FALSE` is faster at all the sizes we tried, and the gap does
  not close for large data: `bayes = TRUE` took 2 to 6 times as long (up
  to 30 times for gaussian models with complete data), e.g. 8 to 23
  seconds versus 51 to 110 seconds with 2000 species at 50 sites
  (100,000 observations; see the vignette “Performance benchmark”). Its
  estimates and log-likelihoods are those of `lme4` and `glmmTMB`, and
  it gives REML, likelihood ratio tests
  ([`anova()`](https://rdrr.io/r/stats/anova.html),
  [`pglmm_profile_LRT()`](https://daijiang.github.io/phyr/reference/pglmm-profile-LRT.md),
  [`pglmm_boot_LRT()`](https://daijiang.github.io/phyr/reference/pglmm_boot_LRT.md)),
  profile likelihood intervals
  ([`confint()`](https://rdrr.io/r/stats/confint.html)), AIC and BIC.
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
them) and took 19 to 32 seconds with 500 species at 30 sites, instead of
5 to 6 seconds with `bayes = FALSE`.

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
#>                   2.5 %      97.5 %
#> (Intercept) -0.98281476 0.003228362
#> x            0.23790192 0.373131295
#> 1|sp         0.06627431 0.232958394
#> 1|sp__       0.01145448 0.444627040
#> 1|site       0.19707417 0.917457564
#> residual     1.01638322 1.232725077
```

### Comparing models

[`anova()`](https://rdrr.io/r/stats/anova.html) compares nested models
with likelihood ratio tests. Models with different fixed effects fitted
with `REML = TRUE` are refitted by maximum likelihood. When the models
differ by a variance, the p-value is conservative (a variance of zero is
at the boundary of its range);
[`pglmm_profile_LRT()`](https://daijiang.github.io/phyr/reference/pglmm-profile-LRT.md)
tests a random term with the p-value halved. The models must be nested,
and fitted to the same data (observations, response, numbers of trials,
and weights): other data are an error.

``` r

fit0 <- pglmm(y ~ x + (1 | sp) + (1 | site), data = d)
anova(fit0, fit)
#> fit0: y ~ x + (1 | sp) + (1 | site)
#> fit: y ~ x + (1 | sp__) + (1 | site)
#> 
#>      npar    AIC    BIC  logLik deviance  Chisq Df Pr(>Chisq)   
#> fit0    5 2785.7 2809.7 -1387.8   2775.7                        
#> fit     6 2778.6 2807.4 -1383.3   2766.6 9.0584  1   0.002615 **
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
pglmm_profile_LRT(fit, re.number = which(names(fit$ss) == "1|sp__"))
#> $LR
#> [1] 9.05843
#> 
#> $df
#> [1] 1
#> 
#> $Pr
#> [1] 0.001307432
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
it rejected the true null hypothesis in 4% of the data sets. It is also
the test to use for several variances at once, for which the p-value of
[`pglmm_profile_LRT()`](https://daijiang.github.io/phyr/reference/pglmm-profile-LRT.md)
is approximate. Refits that do not converge are tried again from other
starting values, and left out of the p-value if they still fail
(`n.failed`):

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
#>       Y_hat     lower      upper
#> 1 -1.390621 -2.624725 -0.1565181
predict(fit_nested, newdata = new, re.form = NA, interval = "confidence")
#>        Y_hat     lower     upper
#> 1 -0.7190386 -1.480883 0.0428063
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
default, its predictions include the estimated random effects, but not
their uncertainty for models fitted with `bayes = FALSE`: use the
intervals of [`predict()`](https://rdrr.io/r/stats/predict.html) for
these). With `bayes = TRUE`, emmeans and marginaleffects give credible
intervals from samples of the posterior, without p-values. Curves of
predictions, as tables or plots, are given by
[`ggeffects::ggpredict()`](https://strengejacke.github.io/ggeffects/reference/ggpredict.html),
and, without other packages, by
[`predict()`](https://rdrr.io/r/stats/predict.html) with `re.form = NA`;
see
[`` ?`pglmm-packages` ``](https://daijiang.github.io/phyr/reference/pglmm-packages.md).
Until marginaleffects knows the class of phyr models, set an option
first:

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
- [`pglmm_diagnose()`](https://daijiang.github.io/phyr/reference/pglmm_diagnose.md):
  the checks of the fit in one table (convergence, separation, variances
  at zero, …), with what can be done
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
#> We add an observation-level random term '1|obs' for poisson and binomial data.
summary(fit_zi)
#> Generalized linear mixed model for zero-inflated poisson data fit by Laplace approximation (maximum likelihood)
#> 
#> Formula: abund ~ x + (1 | sp__) + (1 | site)
#> 
#> logLik    AIC    BIC 
#>  -1071   2160   2203 
#> 
#> Zero-inflation model (logit link): ~z + hab
#>             Estimate Std.Error Zscore   Pvalue    
#> (Intercept)  -0.9756    0.2225 -4.385 1.16e-05 ***
#> z             0.7617    0.1149  6.630 3.35e-11 ***
#> habopen       1.0604    0.2503  4.237 2.27e-05 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> Random effects:
#>        Variance Std.Dev
#> 1|sp   0.198710 0.44577
#> 1|sp__ 0.075920 0.27554
#> 1|site 0.372855 0.61062
#> 1|obs  0.002447 0.04947
#> (1|obs: observation-level term for overdispersion, added by add.obs.re = TRUE)
#> 
#> Number of observations: 900; groups: sp, 60; site, 15
#> 
#> Fixed effects:
#>               Value Std.Error Zscore   Pvalue    
#> (Intercept) 0.03625   0.25848  0.140    0.888    
#> x           0.26700   0.03753  7.113 1.13e-12 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

The table “Zero-inflation model (logit link)” has the coefficients of
`zi`; `fit_zi$zi` has the probability of each observation, and
`predict(newdata = , type = "response")` gives the mean `(1 - zi) * mu`
for new data. With `add.obs.re = FALSE`, the estimates, standard errors
and log-likelihood are those of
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
#> Linear mixed model fit by maximum likelihood
#> 
#> Formula: yi ~ temp + (1 | sp__) + (1 | study)
#> 
#> logLik    AIC    BIC 
#> -120.2  252.3  270.8 
#> 
#> Random effects:
#>          Variance Std.Dev
#> 1|sp     0.001471 0.03836
#> 1|sp__   0.207059 0.45504
#> 1|study  0.043284 0.20805
#> residual 0.000000 0.00000
#> 
#> Heterogeneity (known sampling variances; typical sampling variance 0.1274):
#>          Variance    I2  share
#> 1|sp     0.001471  0.4%   0.6%
#> 1|sp__   0.207059 54.6%  82.2%
#> 1|study  0.043284 11.4%  17.2%
#> residual 0.000000  0.0%   0.0%
#> total    0.251814 66.4% 100.0%
#> Test of residual heterogeneity: QE(df = 159) = 447.7, p-value < 2.2e-16
#> 
#> Number of observations: 161; groups: sp, 60; study, 25
#> 
#> Fixed effects:
#>                Value Std.Error Zscore  Pvalue    
#> (Intercept) -0.33275   0.29480 -1.129   0.259    
#> temp         0.20821   0.03171  6.565 5.2e-11 ***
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
#> (Intercept) -0.51195127 0.23864436 -2.1452478 3.193304e-02
#> x            0.31922889 0.04938228  6.4644416 1.016736e-10
#> hab1        -0.09577954 0.15500041 -0.6179309 5.366209e-01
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
fitted by maximum likelihood in about 3 seconds each, with less than 1
GB of memory, while `glmmTMB()` with the same model (a `propto()` term
with the phylogenetic correlation matrix) needed about 12 minutes and 10
to 11 GB, with the same estimates (see the vignette “Performance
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
