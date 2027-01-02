# Simulate from a communityPGLMM object

Simulate from a communityPGLMM object

## Usage

``` r
# S3 method for class 'communityPGLMM'
simulate(
  object,
  nsim = 1,
  seed = NULL,
  re.form = NULL,
  ntry = 5,
  full = FALSE,
  newdata = NULL,
  allow.new.levels = FALSE,
  cov_ranef = NULL,
  ...
)
```

## Arguments

- object:

  A fitted model object with class 'communityPGLMM'.

- nsim:

  positive integer scalar - the number of responses to simulate.

- seed:

  an optional seed to be used in
  [`set.seed`](https://rdrr.io/r/base/Random.html) immediately before
  the simulation so as to generate a reproducible sample.

- re.form:

  (formula, `NULL`, or `NA`) specify which random effects to condition
  on when predicting. If `NULL`, include all random effects and the
  conditional modes of those random effects will be included in the
  deterministic part of the simulation (i.e Xb + Zu); if `NA` or `~0`,
  condition on none of the random effects: new values of the random
  effects are drawn for each group with the estimated variances of
  random terms; a formula with random terms (as for
  [`predict.communityPGLMM()`](https://daijiang.github.io/phyr/reference/predict.communityPGLMM.md);
  `bayes = FALSE`) conditions on these terms and draws new values of the
  others (with the observation-level term `1|obs` drawn for each
  observation). With `re.form = NA`, simulations are not available yet
  for models with repulsion fitted with `sparse = TRUE` or
  `method = "Laplace"`.

- ntry:

  Number of times to retry simulation in the case of `NA` values. Only
  applies to models fit with `bayes = TRUE`. If there are still `NA`s
  after `ntry` times, the simulated values will be returned (with `NA`s)
  with a warning. If you keep getting `NA`s try rerunning with
  `full = TRUE`, which simulates in a slower but more stable way.

- full:

  If `TRUE`, and the model was fit using `bayes = TRUE`, then the
  simulation will be done with an approximation of the full joint
  posterior (rather than the marginal posterior, which is the default).
  This method is much slower but is often more stable, and is
  technically more accurate. The joint posterior is that of the fixed
  and random effects: the residual variance, the dispersion and zero
  inflation parameters, and the variances of new values of the random
  effects (`re.form = NA`) are fixed at their posterior estimates, for
  `full = TRUE` and `FALSE`. With the default (`full = FALSE`) and
  `re.form = NULL`, the mean of each observation is drawn from its own
  posterior marginal, so that the posterior correlations between
  observations (e.g. of a species) are not kept; with `re.form = NA`,
  the fixed effects are drawn from their marginals with their posterior
  correlations.

- newdata:

  An optional data frame: responses are simulated for its rows, as new
  observations, from the predictions of
  [`predict()`](https://rdrr.io/r/stats/predict.html) with `newdata`
  (with `re.form = NULL`, conditional on the estimates of the random
  effects; with `re.form = NA`, with new values of the random effects of
  the levels of `newdata`, drawn with their covariances; with a formula,
  conditional on its terms and with new values for the others). The
  observation-level term `1|obs` is drawn anew for each row. For
  binomial models, the numbers of trials are taken from the response of
  `newdata` (`cbind(successes, failures)`), or from the variable of the
  weights of proportions; they are needed if the data of the fit had
  more than one trial (otherwise, one trial is the default). For
  gaussian models with prior weights, those of the rows of `newdata` are
  taken from its variable of the weights (one, with a warning, if
  `newdata` does not have it); with known sampling variances
  (`samp_var`), those of the variable of `samp_var` in `newdata` are
  added. For models fitted with `bayes = TRUE`, the fixed effects and
  the random effects of the levels of the fit are drawn from their joint
  posterior (`re.form = NULL`, which needs `posterior.sample = TRUE`, or
  `NA`), and new levels (`allow.new.levels = TRUE`) get new values
  instead of zero.

- allow.new.levels, cov_ranef:

  As for
  [`predict.communityPGLMM()`](https://daijiang.github.io/phyr/reference/predict.communityPGLMM.md)
  (with `newdata`); with `re.form = NA`, the species of phylogenetic
  terms must be in the phylogeny of the fit or in `cov_ranef`.

- ...:

  optional additional arguments (none are used in `.simulateFormula`)

## Value

A data frame of simulated responses, as
[`simulate()`](https://rdrr.io/r/stats/simulate.html) of
[`lm()`](https://rdrr.io/r/stats/lm.html) and `lme4`: one row per
observation (in the order of the data used in the fit, named as its
rows, or of `newdata`) and one column per simulation (`sim_1`, `sim_2`,
...), with the state of the random number generator (or `seed`) in the
attribute `"seed"`. With `seed`, the state of the random number
generator is restored afterwards. (Earlier versions returned a matrix:
use [`as.matrix()`](https://rdrr.io/r/base/matrix.html) for one.)
Binomial responses given as proportions with the numbers of trials as
`weights` are simulated as proportions. Prior weights are used for
gaussian models (the residual variance of an observation is
`s2resid / w`) and as the numbers of trials of the binomial families;
the prior weights that multiply the log-likelihood of the other families
(poisson, negative binomial, Gamma, beta, zero-inflated poisson and
negative binomial) are ignored, with a warning.

## Residual diagnostics with DHARMa

The DHARMa package calculates scaled (quantile) residuals from
simulations of a fitted model, to check the distribution, dispersion and
other assumptions of the model.
[`DHARMa::simulateResiduals()`](https://florianhartig.github.io/DHARMa/reference/simulateResiduals.html)
works with models fitted by
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) with
`bayes = FALSE` or `TRUE` (all families), through
[`simulate()`](https://rdrr.io/r/stats/simulate.html),
[`model.frame()`](https://rdrr.io/r/stats/model.frame.html),
[`family()`](https://rdrr.io/r/stats/family.html) and
[`predict()`](https://rdrr.io/r/stats/predict.html); the simulations are
conditional on the estimated random effects (`re.form = NULL`), or with
`simulateREs = "unconditional"` (DHARMa \>= 0.5.0) or `re.form = NA`,
with new values of them. `refit = TRUE` refits the model to each
simulated data set (not for models fitted with `random.effects`). DHARMa
warns that the class of the model is not among those it supports (a
fixed list in DHARMa); the residuals are nevertheless correct (we
checked the observed responses, the simulations, and the tests of
uniformity and dispersion with simulated data of each family, including
the detection of overdispersion of counts fitted by a poisson model).
With `na.action = na.exclude`, the residuals are those of the rows used
in the fit.

## Examples

``` r
# community data: abundance of each species at each site
dat <- data.frame(
  site = rep(rownames(comm_a), times = ncol(comm_a)),
  sp = rep(colnames(comm_a), each = nrow(comm_a)),
  freq = unlist(comm_a, use.names = FALSE)
)
dat$shade <- envi$shade[match(dat$site, envi$site)]
phy <- ape::keep.tip(phylotree, unique(dat$sp))
fit <- pglmm(freq ~ shade + (1 | sp__) + (1 | site),
  data = dat, cov_ranef = list(sp = phy)
)
#> boundary (singular) fit: the variances of 1|sp__, 1|site are (close to) zero; see ?pglmm_is_singular

# conditional on the estimates of random effects: one column per simulation
sim <- simulate(fit, nsim = 3, seed = 1)
dim(sim)
#> [1] 225   3
head(sim)
#>      sim_1     sim_2       sim_3
#> 1 1.659146 6.0459524  4.52666362
#> 2 3.670975 2.7415119  2.24806081
#> 3 2.143755 0.7536732  2.29316795
#> 4 5.643414 3.1190690 -0.04574418
#> 5 4.195299 4.0755321  0.97524212
#> 6 2.808767 2.5102010  4.39189178

# with new values of random effects, drawn with their estimated variances
sim <- simulate(fit, nsim = 3, seed = 1, re.form = NA)
head(sim)
#>       sim_1      sim_2      sim_3
#> 1 0.3148163  2.0077230  1.3739918
#> 2 1.4043197  2.9346223 -1.3094534
#> 3 3.2023058  4.7305286  2.2812555
#> 4 4.6376495 -0.6704827 -0.3433798
#> 5 3.5830053  0.5498596  0.3615708
#> 6 4.5987704  1.1939116  4.0891485

# residual diagnostics with DHARMa (which warns that the class of the model
# is not among those it lists)
# \donttest{
if (requireNamespace("DHARMa", quietly = TRUE)) {
  res <- suppressWarnings(DHARMa::simulateResiduals(fit, n = 250))
  plot(res)
  DHARMa::testDispersion(res)
}


#> 
#>  DHARMa nonparametric dispersion test via sd of residuals fitted vs.
#>  simulated
#> 
#> data:  simulationOutput
#> dispersion = 1.0417, p-value = 0.704
#> alternative hypothesis: two.sided
#> 
# }
```
