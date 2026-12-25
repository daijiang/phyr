# Families of pglmm()

The families of
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) and
[`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
(argument `family`): their links, dispersion parameters, and the
likelihoods of INLA used with `bayes = TRUE`. The vignette "Usage of
pglmm()" has a table of them.

## Details

"nbinomial" is the negative binomial distribution for overdispersed
counts, with the log link and the variance \\\mu + \mu^2 / \theta\\
given the random effects (as
[`lme4::glmer.nb()`](https://rdrr.io/pkg/lme4/man/glmer.nb.html),
`glmmTMB(family = nbinom2)` and
[`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html)). Its
dispersion parameter \\\theta\\ is estimated with the other parameters
(element `theta` of the fitted model); \\\theta = \infty\\ is the
poisson distribution. As \\\theta\\ accounts for overdispersion, no
observation-level random term is added. With `bayes = FALSE`, negative
binomial models are always fitted with `method = "Laplace"`, with
starting values from
[`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html); with
`bayes = TRUE`, with the nbinomial likelihood of INLA, whose size
parameter is \\\theta\\ (with INLA's prior, a penalized complexity
prior, `pc.mgamma(7)`, that shrinks towards the poisson model).

"Gamma" (or "gamma") is the Gamma distribution for positive continuous
responses (e.g. biomass, body size, durations), with the log link and
the variance \\\mu^2 / \nu\\ given the random effects (as
[`glm()`](https://rdrr.io/r/stats/glm.html),
[`lme4::glmer()`](https://rdrr.io/pkg/lme4/man/glmer.html) and
`glmmTMB()` with `family = Gamma(link = "log")`). Its shape parameter
\\\nu\\ is estimated with the other parameters (element `shape` of the
fitted model; [`sigma()`](https://rdrr.io/r/stats/sigma.html) of
`glmmTMB` is \\1/\sqrt{\nu}\\, the coefficient of variation). No
observation-level random term is added. With `bayes = FALSE`, Gamma
models are always fitted with `method = "Laplace"`, with starting values
from [`glm()`](https://rdrr.io/r/stats/glm.html) and
[`MASS::gamma.shape()`](https://rdrr.io/pkg/MASS/man/gamma.shape.glm.html);
with `bayes = TRUE`, with the gamma likelihood of INLA, whose precision
parameter is the shape (with INLA's prior, log-gamma(1, 0.01) on it).

"betabinomial" is the beta-binomial distribution for overdispersed
binomial data (successes out of trials, given as
`cbind(successes, failures)` or as proportions with the numbers of
trials as `weights`), with the logit link: the probability of success of
each observation varies as a beta distribution with mean \\p\\ and
precision \\\phi\\, so that the variance of the number of successes out
of \\n\\ trials is \\n p (1 - p) (n + \phi) / (1 + \phi)\\ (as
`glmmTMB(family = betabinomial())`, whose
[`sigma()`](https://rdrr.io/r/stats/sigma.html) is \\\phi\\). \\\phi\\
is estimated with the other parameters (element `phi` of the fitted
model); \\\phi = \infty\\ is the binomial distribution. As \\\phi\\
accounts for overdispersion, no observation-level random term is added;
it is an alternative to the binomial distribution with `1|obs`. Its
overdispersion cannot be estimated with 0/1 data (one trial per
observation). With `bayes = FALSE`, only with `method = "Laplace"`; with
`bayes = TRUE`, with the betabinomial likelihood of INLA, whose
overdispersion is \\\rho = 1 / (1 + \phi)\\ (with INLA's prior, normal
with mean 0 and standard deviation 1.6 on the logit of \\\rho\\).

"beta" is the beta distribution for proportions strictly between 0 and 1
(e.g. percent cover, relative abundance), with the logit link, mean
\\\mu\\ and precision \\\phi\\: \\y \sim Beta(\mu \phi, (1 - \mu)
\phi)\\ and \\Var(y) = \mu (1 - \mu) / (1 + \phi)\\ (as
`glmmTMB(family = beta_family())`, whose
[`sigma()`](https://rdrr.io/r/stats/sigma.html) is \\\phi\\). \\\phi\\
is estimated with the other parameters (element `phi` of the fitted
model). Responses of exactly 0 or 1 are not allowed: transform them
(e.g. \\(y (n - 1) + 0.5) / n\\, Smithson and Verkuilen 2006), or use
"betabinomial" for counts. Prior weights multiply the log density. With
`bayes = FALSE`, only with `method = "Laplace"`; with `bayes = TRUE`,
with the beta likelihood of INLA, whose precision parameter is \\\phi\\
(with INLA's prior, log-gamma(1, 0.1) on it).

"zeroinflated.poisson" and "zeroinflated.nbinomial" are the poisson and
negative binomial distributions with zero inflation: \\y = 0\\ with the
probability `zi`, and from the count distribution with mean \\\mu\\ (log
link) otherwise, so that the mean of \\y\\ is \\(1 - zi) \mu\\. With
`bayes = FALSE`, `zi` is the same for all observations (as
`glmmTMB(ziformula = ~1)`), or depends on covariates (`ziformula`), and
is estimated with the other parameters (element `zi` of the fitted
model, and `theta` for the negative binomial), with the Laplace
approximation; [`fitted()`](https://rdrr.io/r/stats/fitted.values.html)
and `predict(type = "response")` give the mean of \\y\\, \\(1 - zi)
\mu\\. The observation-level term `1|obs` is added to zero-inflated
poisson models, as to poisson models (`add.obs.re = FALSE` gives the
model of `glmmTMB()`); it acts on the count part. With `bayes = TRUE`,
it is not added to models with `weights` that are not all one, for which
INLA is not reliable.

"zeroinflated.binomial" is the binomial distribution (logit link) with
zero inflation: \\y = 0\\ with the probability `zi`, and from the
binomial distribution with the probability \\p\\ otherwise, so that
\\P(y = 0) = zi + (1 - zi) (1 - p)^n\\ for \\n\\ trials and the mean
proportion of successes is \\(1 - zi) p\\ (as
`glmmTMB(family = binomial, ziformula = ~1)`). The response is given as
for binomial models; with 0/1 data, the zero inflation is hardly
distinguishable from a lower \\p\\. As for the other zero-inflated
families, with `bayes = FALSE`, `zi` is estimated with the other
parameters with the Laplace approximation (element `zi` of the fitted
model). The observation-level term `1|obs` is added when there is more
than one trial, as to binomial models.

With `bayes = TRUE`, the zero-inflated families are the
"zeroinflated...1" likelihoods of INLA, with the same parameters (with
INLA's prior on `zi`, normal with mean -1 and standard deviation 2.2 on
its logit); with covariates in `ziformula`, they are its "0poisson" and
"0binomial" likelihoods. With `repulsion = TRUE`, these fits are slow
(see `ML.init`).

## See also

[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md),
[pglmm-engines](https://daijiang.github.io/phyr/reference/pglmm-engines.md),
[pglmm-bayes](https://daijiang.github.io/phyr/reference/pglmm-bayes.md)
