# Choosing a model for ecological data with pglmm()

Suppose you count plants in wet and dry plots. Nearly half the
species-by-plot counts are zero. Do you need a zero-inflated model? Now
suppose you weigh a plant from each species you found. Should the plots
where you found none contribute a zero to the mass analysis?

We’ll use one simulated survey to answer these questions, and two that
follow from them: how to analyze total biomass with its zeros, and
abundance recorded as classes. The key decisions are **what one
observation represents**, **which observations share a source of
variation** and **what patterns a fitted model should reproduce**. For
model syntax and a full list of options, see [Usage of
pglmm()](https://daijiang.github.io/phyr/articles/pglmm.md).

## What did you record?

The same entry on a field sheet can come from different measurements.
Consider three ways to record 30% cover.

- **Three hits at ten points.** Keep the denominator. Use
  `cbind(hits, trials - hits)` with `"binomial"`. Hit probabilities
  often vary among plots more than the covariates and random terms
  explain. For data with several trials,
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md)
  therefore adds an observation-level random effect by default.
  `"betabinomial"` is an alternative to it.
- **A continuous estimate of 0.30.** Use `"beta"` for values strictly
  between zero and one. If some observations are exactly zero or one,
  `"ordbeta"` allows both endpoints.
- **A cover class spanning 25% to 50%.** Keep the ordered classes and
  use `"ordinal"`. Replacing each class by its midpoint would treat
  classes of very different widths as exact measurements.

For other common measurements, start with the following choices.

| One observation | Starting family | What to check |
|----|----|----|
| A detection in one survey, yes or no | `"binomial"` | A nondetection may be a missed detection. Repeated surveys can help separate occurrence and detection. |
| Number of individuals in a plot | `"poisson"` or `"nbinomial"` | Account for area and look at zeros and large counts together. |
| Mass of an individual | `"Gamma"` | Values must be positive. Does the spread grow in proportion to the mean? |
| Temperature or a quantitative trait | `"gaussian"` | Look for roughly symmetric residuals with similar spread across fitted values. |
| Total biomass including empty plots | `"tweedie"`, `"hurdle.Gamma"`, or separate fits for presence and positive biomass | Do you want to explain presence, amount where present, or their combined mean? |
| An ordered class, such as rare, common or abundant | `"ordinal"` | Are effects similar at all the boundaries between classes? |

With one measurement per species, use
[`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
for a regression such as adult mass against diet. For questions about
how closely relatives resemble each other, see [Phylogenetic signal and
correlations of
traits](https://daijiang.github.io/phyr/articles/trait-models.md). With
observations of many species at multiple sites, we can model both
sources of variation in
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md).

## Are plants more abundant in wet plots?

We survey 30 species in 20 plots. Half the plots are wet (`wet = 1`),
and half are dry (`wet = 0`). Plot area is either one or two square
metres. Each row records a count for a surveyed species in a surveyed
plot. Leave unsurveyed combinations missing. Filling them with zeros
would create absences.

``` r

library(phyr)
set.seed(1)
tree <- ape::rcoal(30)
plots <- data.frame(site = paste0("p", 1:20),
                    wet = rep(0:1, 10), area = rep(c(1, 1, 2, 2), 5))
d <- expand.grid(sp = tree$tip.label, site = plots$site,
                 stringsAsFactors = FALSE)
i <- match(d$sp, tree$tip.label)
j <- match(d$site, plots$site)
d$wet <- plots$wet[j]
d$area <- plots$area[j]

# Related species tend to have similar baseline abundances.
C <- cov2cor(ape::vcv(tree))
shared <- drop(t(chol(C)) %*% rnorm(30, sd = 0.8))
species <- shared + rnorm(30, sd = 0.4)
site <- rnorm(20, sd = 0.3)
mu <- d$area * exp(-0.3 + 0.5 * d$wet + species[i] + site[j])
d$count <- rnbinom(nrow(d), mu = mu, size = 1)
head(d)
#>    sp site wet area count
#> 1 t29   p1   0    1     0
#> 2  t2   p1   0    1     0
#> 3 t10   p1   0    1     1
#> 4  t1   p1   0    1     2
#> 5 t11   p1   0    1     0
#> 6 t15   p1   0    1     0
mean(d$count == 0)
#> [1] 0.4716667
```

We generated the data with **no separate zero process**. The negative
binomial distribution alone produced zeros in 47% of the observations.
In a real survey we would have to find out whether a model without an
extra zero process could reproduce that pattern.

### Which observations are related?

``` r

form <- count ~ wet + offset(log(area)) + (1 | sp__) + (1 | site)
```

- The offset says that doubling plot area doubles the expected count at
  the same density. The coefficient of `wet` therefore compares
  densities. If the response to area is itself of interest, estimate a
  slope for `log(area)` instead.
- Each species occurs on the survey list 20 times. `(1 | sp)` gives each
  species its own baseline. With a phylogeny, `(1 | sp__)` includes
  **both** this independent component and one shared through ancestry.
  Supply the tree in `cov_ranef` and include `(1 | sp__)` once.
- The 30 counts in a plot share local conditions. `(1 | site)` accounts
  for that dependence. Wetness varies among 20 plots, so 600 rows still
  give us only 20 plots for the wet–dry comparison.

This formula assumes a common wet–dry response. If species differ in
that response, consider a random slope such as `(0 + wet | sp__)`
alongside the intercepts. A different question is whether related
species tend to occur together **within a plot** after accounting for
their overall abundances. For that question consider `(1 | sp__@site)`,
which gives each plot its own set of phylogenetically correlated
deviations.

### Which count model reproduces the survey?

Hold the formula and observations fixed. Change how the model describes
the remaining variation.

``` r

fit_counts <- function(family, obs = FALSE) {
  pglmm(form, data = d, family = family, cov_ranef = list(sp = tree),
        add.obs.re = obs, REML = FALSE)
}
models <- list(
  Poisson = fit_counts("poisson"),
  "Poisson + OLRE" = fit_counts("poisson", obs = TRUE),
  NB = fit_counts("nbinomial"),
  "ZI-NB" = fit_counts("zeroinflated.nbinomial")
)
```

The first Poisson fit deliberately switches off the observation-level
random effect (OLRE) that
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) adds by
default for Poisson counts. The second lets each row have its own random
deviation on the log scale. The negative binomial (NB) estimates a
dispersion parameter. Both can accommodate extra variation. The
zero-inflated negative binomial (ZI-NB) also allows an observation to be
forced to zero, for example when a species cannot establish on a
particular substrate.

We simulate repeat counts for the same species and plots. In `re.form`
we name the fitted terms individually, including **both** species terms.
This keeps their estimated effects and those of the plots fixed while
drawing a fresh observation-level effect where applicable. To explore
variation across new realizations of all random effects, use
`re.form = NA`.

``` r

summaries <- function(x) {
  c("Fraction zero" = mean(x == 0),
    "99th percentile" = unname(quantile(x, 0.99)),
    "SD of plot totals" = sd(tapply(x, d$site, sum)))
}
observed <- summaries(d$count)
check_counts <- function(model) {
  sims <- simulate(model, nsim = 199,
                   re.form = ~ (1 | sp) + (1 | sp__) + (1 | site))
  values <- vapply(sims, summaries, numeric(3))
  t(apply(values, 1, quantile, probs = c(0.05, 0.5, 0.95)))
}
set.seed(8)
ranges <- lapply(models, check_counts)
```

``` r

old <- par(mfrow = c(1, 3), mar = c(2, 1, 2, 0.8),
           mgp = c(1.6, 0.45, 0), tcl = -0.25)
layout(matrix(1:3, nrow = 1), widths = c(1.42, 1, 1))
for (k in seq_along(observed)) {
  z <- t(vapply(ranges, function(x) x[k, ], numeric(3)))
  y <- rev(seq_len(nrow(z)))
  par(mar = c(2, if (k == 1) 7 else 1, 2, 0.8))
  plot(range(z, observed[k]), range(y) + c(-0.5, 0.5), type = "n",
       axes = FALSE, xlab = "", ylab = "", main = names(observed)[k],
       cex.main = 0.93)
  axis(1, cex.axis = 0.85)
  if (k == 1) axis(2, at = y, labels = names(models), las = 1,
                   tick = FALSE, cex.axis = 0.85)
  abline(v = observed[k], col = "#AC481D", lty = 2, lwd = 2)
  segments(z[, 1], y, z[, 3], y, lwd = 2, col = "#146B77")
  points(z[, 2], y, pch = 19, col = "#146B77")
}
```

![The vertical dashed line is the observed value. Each dot is the median
of 199 simulations and the horizontal line spans the middle
90%.](pglmm-choosing_files/figure-html/survey-plot-1.png)

The vertical dashed line is the observed value. Each dot is the median
of 199 simulations and the horizontal line spans the middle 90%.

``` r

par(old)
```

The plain Poisson model produces too few zeros and too few large counts,
even though the variation in plot totals looks plausible. Adding an OLRE
corrects the upper tail, but that model still tends to produce too few
zeros. The NB model captures all three summaries. These ranges describe
variation across simulated surveys with the fitted parameters held
fixed.

``` r

round(vapply(models, AIC, numeric(1)), 1)
#>        Poisson Poisson + OLRE             NB          ZI-NB 
#>         2110.7         1856.2         1843.6         1845.6
round(models[["ZI-NB"]]$zi[1], 3)
#> [1] 0
```

The estimated extra-zero probability is zero, so the ZI-NB model is here
the NB model with one more parameter. The NB fit has the lowest AIC and
is adequate for these checks, so we use it to estimate the association
with wetness. In field data, check whether unexplained zeros cluster by
habitat, observer or effort before assigning them a biological cause.

### How large is the wet–dry difference?

``` r

nb <- models$NB
ratio <- exp(coef(nb)["wet"])
ratio
#>      wet 
#> 2.110523
exp(confint(nb, parm = "wet"))
#>        2.5 %   97.5 %
#> wet 1.626436 2.738693
```

At equal area and the same random effects, the model estimates 2.11
times as many individuals in wet plots as in dry plots. This is a ratio
of expected counts. A prediction for one particular plot also depends on
that plot’s conditions.

## Are individual plants larger in wet plots?

Imagine weighing one randomly chosen plant from each species present in
each plot. A species absent from a plot has **no individual to weigh**.
A mass of zero would answer a different question.

We simulate positive dry masses in grams for the observed plants. The
mass model has its own plot and species effects.

``` r

set.seed(42)
plants <- subset(d, count > 0)
b <- rnorm(30, sd = 0.4) + drop(t(chol(C)) %*% rnorm(30, sd = 0.7))
a <- rnorm(20, sd = 0.2)
mass_mean <- exp(1 + 0.3 * d$wet + b[i] + a[j])
plants$mass <- rgamma(nrow(plants), shape = 4,
                      rate = 4 / mass_mean[d$count > 0])

mass <- pglmm(mass ~ wet + (1 | sp__) + (1 | site), data = plants,
              family = "Gamma", cov_ranef = list(sp = tree))
exp(coef(mass)["wet"])
#>      wet 
#> 1.462288
exp(confint(mass, parm = "wet"))
#>        2.5 %   97.5 %
#> wet 1.258057 1.699673
1 / sqrt(mass$shape)
#> [1] 0.5122009
```

The Gamma model uses a log link for the **arithmetic mean** of mass. At
the same values of the random effects, estimated mean individual mass is
46% higher in wet plots. The last line estimates the conditional
coefficient of variation, about 51%. A common shape implies that
doubling the mean also doubles the standard deviation.

A useful check is to divide each mass by its fitted mean. If the
assumption is reasonable, the spread of these ratios should be fairly
similar across small and large fitted means.

``` r

mu_hat <- as.numeric(fitted(mass))
group <- cut(mu_hat, quantile(mu_hat, seq(0, 1, 0.2)), labels = FALSE,
             include.lowest = TRUE)
old <- par(mar = c(3.5, 3.8, 0.6, 0.8), mgp = c(2.3, 0.7, 0), las = 1)
boxplot(plants$mass / mu_hat ~ group, xlab = "Fitted mean mass (quintile)",
        ylab = "Observed / fitted mass", col = "#C3E4DD", border = "#17545F")
abline(h = 1, lty = 2, col = "#AC481D")
```

![The boxes show relative spread by fifth of the fitted means, from the
lightest to the heaviest predicted
plants.](pglmm-choosing_files/figure-html/relative-spread-1.png)

The boxes show relative spread by fifth of the fitted means, from the
lightest to the heaviest predicted plants.

``` r

par(old)
```

The boxes have similar heights here. If the upper tail looks wrong, also
consider a Gaussian model for `log(mass)`. Exponentiating its fitted log
mean gives the conditional median under a lognormal model. To compare
the two approaches, check predictions on the original mass scale. Raw
AIC values from fits to `mass` and `log(mass)` use different response
scales.

## How much biomass does a plot hold, with its zeros?

Now suppose we weigh all the plants of each species in each plot
together. A species that is absent contributes a genuine zero to the
biomass of the plot, so we keep all 600 rows.

``` r

set.seed(7)
# the sum of the masses of `count` plants (zero plants weigh zero)
d$biomass <- rgamma(nrow(d), shape = 4 * d$count, rate = 4 / mass_mean)
form_biomass <- biomass ~ wet + offset(log(area)) + (1 | sp__) + (1 | site)
form_amount <- biomass ~ wet + log(area) + (1 | sp__) + (1 | site)

tweedie <- pglmm(form_biomass, data = d, family = "tweedie",
                 cov_ranef = list(sp = tree))
hurdle <- pglmm(form_amount, data = d, family = "hurdle.Gamma",
                ziformula = ~ wet + log(area), cov_ranef = list(sp = tree))
presence <- pglmm(biomass > 0 ~ wet + log(area) + (1 | sp__) + (1 | site),
                  data = d, family = "binomial", cov_ranef = list(sp = tree))
amount <- pglmm(form_amount, data = subset(d, biomass > 0),
                family = "Gamma", cov_ranef = list(sp = tree))
```

Twice the area holds twice the biomass on average, zeros included, so
the Tweedie model has the offset `log(area)`. This is not so for the
biomass *where a species is present*. A larger plot also has more
species present, often with one plant, and the mean of the positive
values increases by less than the area. The models of the positive
values therefore estimate the effect of `log(area)` (0.33 here, where
the offset would fix it at 1).

These are three descriptions of the same zeros.

- **Tweedie.** Biomass is the sum of a random number of individual
  masses, and a zero is a sum without any term. One set of effects acts
  on mean biomass, and zeros are more likely where the mean is small.
- **Hurdle Gamma.** One model for the probability of zero (`ziformula`)
  and another for the amount where present. The covariates can affect
  each differently, but the random terms act only on the amount.
- **Two fits.** The same split, with random effects of the species and
  plots in both parts.

Do species differ in how often they are absent, and do the models
reproduce those differences?

``` r

absences <- function(y) sd(tapply(y == 0, d$sp, mean))
absences(d$biomass)
#> [1] 0.1643605
sapply(list(Tweedie = tweedie, Hurdle = hurdle, "Two fits" = presence), function(model) {
  quantile(apply(simulate(model, nsim = 999, seed = 1), 2, absences), c(0.05, 0.5, 0.95))
})
#>       Tweedie     Hurdle  Two fits
#> 5%  0.1729477 0.08365397 0.1218028
#> 50% 0.1991361 0.10695632 0.1479360
#> 95% 0.2256689 0.13245254 0.1731719
c(Tweedie = AIC(tweedie), Hurdle = AIC(hurdle), "Two fits" = AIC(presence) + AIC(amount))
#>  Tweedie   Hurdle Two fits 
#> 3054.388 3046.366 3032.631
```

The hurdle model gives every species the same probability of zero in a
given plot, so its simulated species differ too little. The Tweedie
model makes them differ somewhat too much. The simulations of the
presence model, the part of the two fits with the zeros, include the
observed value. (All of them are for the sampled species and plots, with
their fitted random effects.) The two fits describe these data best.
Their AIC values can be added because the likelihood of the hurdle model
is the product of a presence part and an amount part.

The coefficients answer different questions.

``` r

exp(coef(tweedie)["wet"])   # mean biomass, with the zeros
#>     wet 
#> 3.08486
exp(coef(presence)["wet"])  # odds of presence
#>      wet 
#> 2.238835
exp(coef(amount)["wet"])    # mean biomass where present
#>      wet 
#> 2.198513
```

If mean biomass is the target, the Tweedie model gives it with one
coefficient and its interval. To get it from the two fits, multiply the
probability of presence by the mean biomass given presence, and allow
for the uncertainty of both. Separate fits do not estimate a correlation
between the random effects of presence and amount.

## What if abundance was recorded as classes?

A quick survey may record only whether a species is absent, rare, common
or abundant. We know their order, but not the distances between them.

``` r

d$class <- cut(d$count, c(-Inf, 0, 2, 9, Inf), ordered_result = TRUE,
               labels = c("absent", "rare", "common", "abundant"))
table(d$class)
#> 
#>   absent     rare   common abundant 
#>      283      214       93       10
ordinal <- pglmm(class ~ wet + log(area) + (1 | sp__) + (1 | site), data = d,
                 family = "ordinal", cov_ranef = list(sp = tree))
exp(coef(ordinal)["wet"])
#>      wet 
#> 2.541537
exp(confint(ordinal, parm = "wet"))
#>        2.5 %   97.5 %
#> wet 1.779117 3.630682
```

The ratio is an odds ratio. In wet plots, the odds of being above any
given boundary (present rather than absent, or at least common) are
about 2.5 times those in dry plots. The model assumes one ratio for all
the boundaries. To check this, fit binomial models to `class > "absent"`
and `class > "rare"` and compare their coefficients of `wet`. This is a
descriptive check: these fits use the same observations, so their
estimates are not independent.

The probabilities of the classes are easier to report. Here they are for
one square metre, with the random effects at zero.

``` r

new <- data.frame(wet = 0:1, area = 1, row.names = c("dry", "wet"))
round(predict(ordinal, newdata = new, type = "prob", re.form = NA), 2)
#>     absent rare common abundant
#> dry   0.68 0.26   0.06     0.01
#> wet   0.45 0.39   0.14     0.01
```

## Before reporting a result

- **Match estimation to the question.** Use ML (`REML = FALSE`) to
  compare fixed effects on the same observations and response scale.
  Consider REML when estimating variance components, especially in
  Gaussian models. Choose `bayes = TRUE` when you want posterior
  distributions or have informative priors, and check sensitivity to
  those priors.
- **Check the fit.** Run
  [`pglmm_diagnose()`](https://daijiang.github.io/phyr/reference/pglmm_diagnose.md)
  on the fitted model: it lists problems such as convergence failures
  and complete separation, and variances estimated at zero. Ask whether
  the simulations reproduce features that matter for your conclusion.
  For further residual checks, see the [example using
  DHARMa](https://daijiang.github.io/phyr/articles/pglmm.html#residual-diagnostics).
- **State the prediction target.** For a sampled plot,
  [`predict()`](https://rdrr.io/r/stats/predict.html) includes its
  fitted effect by default. With `re.form = NA`,
  [`predict()`](https://rdrr.io/r/stats/predict.html) sets random
  effects to zero. With a log link this generally differs from averaging
  predictions over new plots. For a new-plot question, hold out whole
  plots during validation and use
  [`simulate()`](https://rdrr.io/r/stats/simulate.html) to explore
  variation across new plots.
