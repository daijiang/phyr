# Phylogenetic signal and correlations of traits

Two functions of phyr answer questions about the traits of species, with
one value per species:

- [`phylo_signal()`](https://daijiang.github.io/phyr/reference/phylo_signal.md):
  do related species have similar values of a trait (phylogenetic
  signal)?
- [`cor_phylo()`](https://daijiang.github.io/phyr/reference/cor_phylo.md):
  are two or more traits correlated, given the phylogeny?

Both can use the standard errors of the values (measurement errors),
which matter when the values are means of a few individuals: errors make
species look less similar, and traits less correlated, than they are.

## Data

We simulate two traits of 100 species, which evolved together along the
phylogeny (Brownian motion, with a correlation of 0.7), and their
estimated means with known standard errors:

``` r

library(phyr)
set.seed(2)
phy <- ape::rcoal(100, tip.label = paste0("sp", 1:100))
V <- ape::vcv(phy, corr = TRUE)
truth <- t(chol(V)) %*% matrix(rnorm(200), 100) %*% chol(matrix(c(1, 0.7, 0.7, 1), 2))
dat <- data.frame(sp = phy$tip.label,
                     se_mass = runif(100, 0.1, 0.5),
                     se_height = runif(100, 0.1, 0.5))
dat$mass <- truth[, 1] + rnorm(100, sd = dat$se_mass)
dat$height <- truth[, 2] + rnorm(100, sd = dat$se_height)
```

The rows can be in any order: the species are matched to the tips of the
phylogeny by name. Here we shuffle them, and leave out some species:

``` r

dat <- dat[sample(100, 90), ]
head(dat)
#>      sp se_mass se_height   mass  height
#> 25 sp30   0.457     0.414 -0.851 -1.9181
#> 78 sp87   0.215     0.477  0.654  0.8133
#> 38 sp25   0.203     0.139  0.153 -0.5251
#> 64 sp56   0.499     0.414  1.322 -0.0889
#> 72 sp43   0.281     0.326  0.304  0.7803
#> 89 sp19   0.249     0.248  1.017 -0.0504
```

Tips without data are left out of the phylogeny; a species that is not
in the phylogeny is an error in
[`cor_phylo()`](https://daijiang.github.io/phyr/reference/cor_phylo.md).
Check the names first:

``` r

setdiff(dat$sp, phy$tip.label)
#> character(0)
```

## Phylogenetic signal

Pagel’s lambda is 0 when related species are not more similar than
others, and 1 when the trait follows Brownian motion along the
phylogeny. The test compares the fit with lambda = 0:

``` r

phylo_signal(mass, phy, data = dat, species = sp)
#> 10 tips without data were dropped from phy.
#> Phylogenetic signal (90 species)
#> 
#> lambda          : 0.871
#> sig2            : 1.7
#> logLik          : -76.3
#> LR (lambda = 0) : 72.5, P <2e-16
phylo_signal(mass, phy, se = se_mass, data = dat, species = sp)
#> 10 tips without data were dropped from phy.
#> Phylogenetic signal (90 species)
#> 
#> lambda          : 0.997
#> sig2            : 1.52
#> logLik          : -67.2
#> LR (lambda = 0) : 90.3, P <2e-16
```

Without the standard errors, the differences between close relatives
that are only measurement errors lower the estimate. Blomberg’s K
compares the signal with that expected under Brownian motion (K = 1),
with a randomization test:

``` r

phylo_signal(mass, phy, se = se_mass, data = dat, species = sp, method = "K")
#> 10 tips without data were dropped from phy.
#> Phylogenetic signal (90 species)
#> 
#> K               : 0.649
#> sig2            : 1.57
#> logLik          : -67.2
#> P               : 0.000999 (1000 randomizations)
```

[`tidy()`](https://generics.r-lib.org/reference/tidy.html) gives the
results as a data frame, e.g. for a table of several traits:

``` r

rbind(mass = tidy(phylo_signal(mass, phy, se = se_mass, data = dat, species = sp)),
      height = tidy(phylo_signal(height, phy, se = se_height, data = dat, species = sp)))
#> 10 tips without data were dropped from phy.
#> 10 tips without data were dropped from phy.
#>          term estimate statistic  p.value                             method
#> mass   lambda    0.997      90.3 2.02e-21 Likelihood-ratio test (lambda = 0)
#> height lambda    1.001      75.9 2.92e-18 Likelihood-ratio test (lambda = 0)
```

## Correlation of traits

[`cor_phylo()`](https://daijiang.github.io/phyr/reference/cor_phylo.md)
estimates the correlation of the traits together with the phylogenetic
signal `d` of each (0 for no signal, 1 for Brownian motion; it is the
parameter of an Ornstein-Uhlenbeck process, not Pagel’s lambda, and the
two values are not to be compared):

``` r

fit0 <- cor_phylo(variates = ~ mass + height, species = ~ sp, phy = phy, data = dat)
#> 10 species of the phylogeny without data were dropped: sp46, sp63, sp77, sp37, sp31, ....
fit <- cor_phylo(variates = ~ mass + height, species = ~ sp, phy = phy, data = dat,
                 meas_errors = list(mass ~ se_mass, height ~ se_height))
#> 10 species of the phylogeny without data were dropped: sp46, sp63, sp77, sp37, sp31, ....
fit
#> 
#> Call to cor_phylo:
#> cor_phylo(variates = ~mass + height, species = ~sp, phy = phy, meas_errors = list(mass ~ se_mass, height ~ se_height), data = dat) 
#> 
#> logLik    AIC    BIC 
#>   -108    230    247 
#> 
#> Correlation matrix:
#>         mass height
#> mass   1.000  0.689
#> height 0.689  1.000
#> 
#> Phylogenetic signal (OU process):
#>            d
#> mass   1.005
#> height 0.995
#> 
#> Coefficients:
#>          Estimate     SE Z-score P-value
#> mass_0     0.2685 0.5701    0.47    0.64
#> height_0   0.0224 0.4209    0.05    0.96
```

Compare the correlations without and with the measurement errors:

``` r

c(without = fit0$corrs[1, 2], with = fit$corrs[1, 2])
#> without    with 
#>   0.415   0.689
```

The confidence interval of the correlation is from a parametric
bootstrap: data are simulated from the fit, and fitted again. Use more
replicates (e.g. 1000) for a publication; `ncores` runs them in
parallel.

``` r

set.seed(1)
fit <- cor_phylo(variates = ~ mass + height, species = ~ sp, phy = phy, data = dat,
                 meas_errors = list(mass ~ se_mass, height ~ se_height), boot = 100)
#> 10 species of the phylogeny without data were dropped: sp46, sp63, sp77, sp37, sp31, ....
tidy(fit, component = "correlations", conf.int = TRUE)
#>   term1  term2 estimate conf.low conf.high
#> 1  mass height    0.689    0.346     0.952
```

An interval without 0 means that species with a large mass are also
taller (or smaller, for a negative correlation) than expected from the
phylogeny alone. If one trait is a response and the others are
predictors, use
[`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
instead, which is a regression with the phylogeny and also has families
for binary traits and counts.
