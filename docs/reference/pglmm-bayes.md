# Bayesian fits of pglmm() with INLA

When to use `bayes = TRUE` in
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md), the
priors of the variances, the starting values, and how phylogenies are
given to INLA. The arguments named are those of
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) and
[`pglmm_control()`](https://daijiang.github.io/phyr/reference/pglmm_control.md).

## Maximum likelihood or Bayesian fit (`bayes`)

Whether to fit a Bayesian version of the PGLMM with the package `INLA`
(`TRUE`), or to estimate the parameters by (restricted) maximum
likelihood (`FALSE`, the default). Both fit the same models, for all the
families, and give similar estimates: in simulations of
`y ~ x + (1|sp__) + (1|site) + (1|sp__@site)` (200 species at 25 sites
to 2000 species at 50 sites, all the families), the fixed effects agreed
to about 0.02, the nested and dispersion parameters to a few percent,
and the posterior means of the phylogenetic and site variances mostly
within 13% (site variances were often larger, as their posteriors are
skewed to the right). Choose by what you need from the fit, not by the
size of the data:

- `bayes = FALSE` is faster at all the sizes we tried: `bayes = TRUE`
  took 2 to 6 times as long (INLA also has a fixed cost of 1 to 2
  seconds per fit; up to 30 times for gaussian models with complete
  data), e.g. 8 to 23 s versus 51 to 110 s for 100,000 observations
  (2000 species, 50 sites; see the vignette "Performance benchmark"),
  and the ratio did not decrease with the size of the data. Its
  estimates and log-likelihood are those of `lme4` and `glmmTMB`, and it
  gives REML estimates, likelihood ratio tests
  ([`anova()`](https://rdrr.io/r/stats/anova.html),
  [`pglmm_profile_LRT()`](https://daijiang.github.io/phyr/reference/pglmm-profile-LRT.md),
  [`pglmm_boot_LRT()`](https://daijiang.github.io/phyr/reference/pglmm_boot_LRT.md)),
  profile likelihood intervals of the variances
  ([`confint()`](https://rdrr.io/r/stats/confint.html)), AIC and BIC.

- `bayes = TRUE` gives posterior distributions: credible intervals of
  all the parameters, including the variances and dispersion parameters,
  with priors (see `prior`) that keep the uncertainty of variances that
  the data hardly identify (where maximum likelihood can give a point
  estimate of zero), the marginal likelihood, DIC and WAIC, and
  posterior simulations. Use it when you want these. A lower credible
  limit of a variance above zero does not show that the term is needed
  (see below).

Large data sets are not a reason to use `bayes = TRUE`: with the sparse
code and the Laplace approximation for all the families, the time of
`bayes = FALSE` also grows about linearly with the number of species.
With `repulsion = TRUE`, `bayes = TRUE` took 2 to 5 times as long (e.g.
19 to 32 s instead of 5 to 6 s for zero-inflated models with 500 species
at 30 sites).

## Priors (`prior`)

The coefficients of a `ziformula` with covariates (logit scale) have
normal priors: with mean -1 and standard deviation 2.2 for the intercept
(at the means of the covariates), as for a constant `zi`, and with mean
0 and standard deviation 2.5, per standard deviation of the covariate,
for the others.

The correlation of a random intercept and slope, `(1 + x|sp)`, has a
uniform prior between -1 and 1 with all the options; the priors of the
two variances are those of independent terms.

The prior of the variances of the random terms. Only used if
`bayes = TRUE`. There are currently four options: "pc.prior.auto" (the
default), a penalized complexity prior ([Simpson et al.
2017](https://arxiv.org/abs/1403.4630v3)) on the standard deviation of
each random term, with parameters chosen from the data: for gaussian
models, \\P(sd \> 3 s) = 0.01\\, with \\s\\ the residual standard
deviation of the linear model of the fixed effects
([`lm()`](https://rdrr.io/r/stats/lm.html)); for the other families,
\\P(sd \> 1) = 0.1\\ on the scale of the link function. The standard
deviation is the square root of the variance of the term (`s2r` or
`s2n`): with `standardize_cov = "diag"` (the default), that of a level
of a term with a covariance matrix (whose mean diagonal is one); with
`"det"` or `"none"`, that of a level is `sqrt(scale_factors)` times
larger. For random slopes (e.g. `x|sp__`), whose standard deviation is
per unit of the covariate, the bound (\\3 s\\ or 1) is divided by the
root mean square of the covariate, so that the prior does not depend on
its units (as for intercepts, on the scale of the response). It is
weakly informative: it shrinks the variances that the data do not
support towards zero, but not onto it. It also shrinks large variances
on the scale of the link function of the other families when the data
say little about them: in simulations of binary data of 40 species at 10
sites with a phylogenetic variance of 3 (on the logit scale), its
posterior means averaged 2.4, while the maximum likelihood estimates
averaged 3.2; when such variances are expected, set the bound with
`prior = "pc.prior"` and `prior_mu` (e.g. `prior_mu = 5` gave 3.7).
"inla.default" uses the default priors of `INLA`, log-gamma(1, 5e-5) on
the precisions, which puts most of its weight on variances near 1e-4:
when the data do not tell a variance from zero (e.g. `1|sp` and `1|sp__`
with few species, or nested terms with binary data), its posterior
collapses onto it, and a warning says so. In simulations of
`y ~ x + (1|sp__) + (1|site) + (1|sp__@site)`, "pc.prior.auto" avoided
these collapses, and its 95% credible intervals of the variances covered
the true values 90-97% of the time (as the profile likelihood intervals
of `bayes = FALSE`); with "inla.default", 30-90%. "pc.prior" sets the
parameters of this prior with `prior_mu` and `prior_alpha`, \\P(sd \>
mu) = alpha\\ (see `INLA::inla.doc("pc.prec")`), the same for all terms
(for random slopes, the sd per unit of the covariate); "uninformative"
sets a very flat one, \\P(sd \> 100) = 0.99\\ (generally not
recommended, but it may give estimates closer to the maximum likelihood
estimates). The residual variance of gaussian models keeps the default
prior of INLA with all options.

## Credible intervals of small variances

The posterior of a variance has no mass at zero, so that its lower
credible limit is always above zero, also for a term without any effect.
For variances that the data hardly identify, the lower limits of INLA
are also too high: compared with exact posteriors, the probability below
the lower 95% limit was up to 20% instead of 2.5% (the means, medians
and upper limits were close). To test whether a random term is needed,
fit the model with `bayes = FALSE` and use
[`pglmm_profile_LRT()`](https://daijiang.github.io/phyr/reference/pglmm-profile-LRT.md)
or
[`pglmm_boot_LRT()`](https://daijiang.github.io/phyr/reference/pglmm_boot_LRT.md).

## Units of the response (gaussian models)

INLA's default prior of the residual precision and its numerical methods
suit responses with a residual standard deviation around 1. INLA is thus
given the response divided by a power of ten close to its residual
standard deviation (from [`lm()`](https://rdrr.io/r/stats/lm.html) with
the fixed effects), and all its results (also in `inla.model`, except
its call, `inla.model$.args`) are converted back to the units of the
response. Priors given with `prior_mu` are in the units of the response.
With `control.family`, `control.mode`, linear combinations or priors of
the fixed effects in `bayes_options`, whose values are in the units of
the response, the response is given as it is, with a message if its
residual standard deviation is far from 1.

## Starting values (`ML.init`)

Zero-inflated models with `repulsion` use it unless `ML.init` is given,
and INLA then uses a negative Hessian of the likelihood of at least zero
(`control.inla = list(cmin = 0)`, unless given in `bayes_options`): from
the default starting values, INLA could take minutes and end in a mode
far from that of the posterior (e.g. a nested variance of 20 instead of
0.2), and its posterior means varied, because the log density of a zero
of these families is not concave and the contrasts of sister species
have large variances under repulsion.

Ordered beta models (`"ordbeta"`) also use it, unless `ML.init` or
`s2.init` is given: INLA then needs about half of the evaluations or
fewer, with the same results.

Tweedie models (`"tweedie"`) always use it, as the posterior of the
dispersion and the power comes from that fit (see
[pglmm-families](https://daijiang.github.io/phyr/reference/pglmm-families.md)).

## Phylogenetic terms in INLA (`sparse_method`)

With `sparse = TRUE` and `bayes = TRUE`, how the phylogenetic terms are
given to INLA. `"precision"` (default): as a latent field over all nodes
of the phylogeny (tips and internal nodes, without the root), with the
sparse precision matrix of `sparse = TRUE`; the posterior of the
internal nodes (ancestral states) comes with the fit. `"flow"`: in the
phylogenetic flow representation of the phyf and fibre packages, as
independent rates of evolution \\r_b\\ on the branches, \\u_i = \sum_b
\ell_b r_b\\ for the branches \\b\\ from the root to tip \\i\\, with
\\r_b \sim N(0, \sigma^2 / \ell_b)\\ and \\\ell_b\\ the (standardized)
branch lengths. The trait then changes by \\\ell_b r_b\\ along each
branch, with variance \\\sigma^2 \ell_b\\, so that the covariance matrix
of the tips is the same as with `"precision"` (Brownian motion), and the
two give the same model; `"flow"` gives the posterior of the rates, on
the scale of the trait per unit of branch length of the phylogenies in
`cov_ranef`. For nested terms with phylogenies (e.g. `(1 | sp__@site)`,
`(1 | sp__@site__)`), the rates are those of the pairs of branches (or
of a branch and a level), from the row-wise Kronecker product of the two
flow matrices, with \\r \sim N(0, \sigma^2 / (\ell_1 \ell_2))\\, which
gives the covariance matrix of the Kronecker product of the two
covariance matrices. Terms without phylogeny are the same with both
methods. The estimates of the rates (`"flow"`) or of the nodes of
non-nested phylogenetic terms (`"precision"`) are in
`bayes_sparse$latent` of the fitted model. Both methods report the
marginal log-likelihood of the model (`logLik`; with `"flow"`, INLA's
value with the matrix `A` can differ from that of `"precision"` by about
one unit); `"flow"` is only available with `bayes = TRUE` for now.
Covariance matrices and the terms of `random.effects` are given to INLA
with their precision matrices with both methods.
[`ranef()`](https://daijiang.github.io/phyr/reference/ranef.md) gives
the posterior summaries of the levels in the data (for phylogenies, the
tips; the internal nodes are in `bayes_sparse$latent`); with `"flow"`,
the value of a level is a sum of rates, whose posterior mean is exact
and whose other summaries come from 1000 samples of the joint posterior
(which needs `posterior.sample = TRUE`). With `repulsion = TRUE`, the
terms with repulsion are given to INLA with their (sparse) precision
matrix with both methods (see `sparse`): their covariance matrix, the
inverse of that of the phylogeny, has no sparse flow representation.
With `"flow"`, the rates are linked to the observations by the matrix
`A` of `control.predictor` of INLA (as in fibre), so `inla.model` has
more fitted values than observations (the first ones are those of the
observations). `"flow"` is slower: the matrix factorized by INLA links
each branch to all the branches above and below it (instead of each node
to its parent only with `"precision"`), so its size grows with the
number of branches from the root to the tips. In our tests, the two took
about the same time up to 1000 species, and `"flow"` was about 1.5 to
3.5 times slower for 5000 to 20000 species or for community models
(species by sites), and 60 times slower for a very unbalanced
(ladder-like) phylogeny of 1000 species. Use it when the posterior of
the rates is of interest.

## See also

[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md),
[pglmm-families](https://daijiang.github.io/phyr/reference/pglmm-families.md),
[pglmm-engines](https://daijiang.github.io/phyr/reference/pglmm-engines.md)

## Examples

``` r
# \donttest{
if (requireNamespace("INLA", quietly = TRUE)) {
  set.seed(1)
  tree <- ape::rcoal(20, tip.label = paste0("sp", 1:20))
  d <- expand.grid(sp = tree$tip.label, site = paste0("s", 1:8), stringsAsFactors = FALSE)
  d$x <- rnorm(nrow(d))
  d$count <- rpois(nrow(d), exp(0.5 + 0.4 * d$x + rnorm(8, 0, 0.4)[as.integer(factor(d$site))]))
  fit <- pglmm(count ~ x + (1 | sp__) + (1 | site), data = d, family = "poisson",
               cov_ranef = list(sp = tree), bayes = TRUE)
  print(summary(fit)) # posterior summaries, with credible intervals
}
#> We add an observation-level random term '1|obs' for poisson and binomial data.
#> Generalized linear mixed model for poisson data fit by Bayesian INLA
#> 
#> Formula: count ~ x + (1 | sp__) + (1 | site)
#> 
#> marginal logLik             DIC            WAIC 
#>          -276.5           523.8           523.9 
#> 
#> Random effects:
#>        Variance Std.Dev  lower.CI upper.CI
#> 1|sp    0.01080  0.1039 0.0001216  0.05903
#> 1|sp__  0.02221  0.1490 0.0002632  0.12754
#> 1|site  0.24446  0.4944 0.0642907  0.67673
#> 1|obs   0.02619  0.1618 0.0004282  0.12285
#> (1|obs: observation-level term for overdispersion, added by add.obs.re = TRUE)
#> 
#> Number of observations: 160; groups: sp, 20; site, 8
#> 
#> Fixed effects:
#>               Value Std.Error lower.CI upper.CI
#> (Intercept) 0.43976   0.20865  0.01219  0.84914
#> x           0.40606   0.06294  0.28240  0.52940
#> 
# }
```
