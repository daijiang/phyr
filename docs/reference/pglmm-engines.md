# How pglmm() fits models by maximum likelihood

How [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) fits
models with `bayes = FALSE`: the sparse code (argument `sparse`), and
the Laplace approximation and penalized quasi-likelihood (argument
`method`). The arguments named are those of
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) and
[`pglmm_control()`](https://daijiang.github.io/phyr/reference/pglmm_control.md).

## The sparse code (`sparse`)

Whether to fit the model with the sparse precision matrix of the
phylogeny (`TRUE`) or with the dense covariance matrices (`FALSE`). The
default, `NULL`, is `TRUE` for all models with random terms (in the
formula or in `random.effects`), except when a covariance matrix of the
observations in `random.effects` is singular (see `random.effects`);
`sparse = FALSE` is kept as a reference. Both give the same model; the
estimates can differ slightly, as the optimizers differ (for binomial
and poisson models fitted by PQL, the log-likelihood also depends on the
path of the iterations). With `TRUE`, the model is fitted with the
sparse precision matrix of the phylogeny (which includes its internal
nodes) and a sparse Cholesky decomposition, instead of the dense
phylogenetic covariance matrix. This gives the same likelihood, but the
time and memory needed grow about linearly with the number of species,
so that models with thousands of species can be fitted. Nested terms
(e.g. `(1 | sp__@site)`, `(1 | sp@site__)`, `(1 | sp__@site__)`,
`(1 | sp@site)`) use the precision matrix of the Kronecker product of
the two covariance matrices; their time grows about linearly with the
number of species and somewhat faster than linearly with the number of
sites. With `repulsion = TRUE`, the precision matrix of the phylogeny
becomes its (dense) covariance matrix, which is written with the
internal nodes as auxiliary variables, and a sparse \\LDL'\\
decomposition of a larger (indefinite) matrix is used instead. INLA
(`bayes = TRUE`) needs a positive definite precision matrix: there, the
phylogeny is a field over its branches, with a precision proportional to
the length of each branch, and a stiff penalty at each internal node
that makes the value of its branch the sum of those of its children (as
currents in an electrical network, the values of the tips being the
sources). The precision matrix of the tips is then the covariance matrix
of the phylogeny (to about \\10^{-4}\\, and their covariance matrix to
about \\10^{-6}\\), and the matrix is sparse (the dense code,
`sparse = FALSE`, uses the dense inverse of the covariance matrix of all
observations, whose time grows with their cube). Binomial and poisson
models fitted with `method = "PQL"` use the same penalized
quasi-likelihood (PQL) iterations as with `sparse = FALSE` (same updates
and convergence rules, `tol.pql` and `maxit.pql`); at each iteration,
the working weights change only the values of the sparse matrix, and the
observation-level term `1|obs` is folded into the weights. A covariance
matrix in `cov_ranef` (or in `random.effects`) that is the covariance
matrix of a phylogeny (e.g. from `ape::vcv(tree)`, to numerical
precision) is converted back to that phylogeny, whose precision matrix
is sparse; other covariance matrices (e.g. one made from distances; for
sites on a map,
[`pglmm_mesh()`](https://daijiang.github.io/phyr/reference/pglmm_mesh.md)
has a sparse precision matrix) are used through their inverse, which is
dense, so their time grows with the cube of the number of levels (e.g.
about 35 s versus 1 s with the phylogeny for 1000 species and 10 sites).
Give the phylogeny itself when there is one. With `bayes = TRUE`, the
model is given to INLA with one of the sparse representations of
`sparse_method`; `sparse = FALSE` gives the dense INLA model.

With `bayes = FALSE`, the variances (for gaussian models, relative to
the residual variance; for binomial and poisson models fitted with
`method = "PQL"`, at each PQL iteration) are estimated with
[`nlminb()`](https://rdrr.io/r/stats/nlminb.html) and the analytic
gradient of the likelihood, with a relative tolerance `reltol = 1e-10`
by default. The gradient needs the entries of the inverse of the sparse
matrix on its pattern (its selected inverse, from the Cholesky factor,
in C++), which cost about as much as a factorization. As for
`method = "Laplace"`, the variances are optimized multiplied by their
`scale_factors`, with a lower bound of zero (in practice \\10^{-12}\\,
reported as zero). As a phylogenetic term such as `1|sp__` and its
non-phylogenetic partner `1|sp` are nearly confounded, the likelihood
can have a local optimum where both variances are positive, and a better
one where one of them is zero; the optimization is thus also started
from the two "corners" where one of these variances has their sum and
the other is zero, and the best solution is kept (each corner is first
tried with a few iterations, and the optimization goes on only if it is
then already better). Derivative-free optimizers can be used with
`optimizer = "subplex"`, `"nelder-mead-nlopt"` or `"bobyqa"` (with
`reltol = 1e-8` by default); `"lbfgs"` also uses
[`nlminb()`](https://rdrr.io/r/stats/nlminb.html) and the gradient.
`ranef(condVar = TRUE)` uses the selected inverse too.

The sparse precision matrix exists because the trait evolves along the
branches as a Markov process (the value at a node depends only on its
parent). This is not limited to Brownian motion: any model that is
Brownian motion on a tree with transformed branch lengths can be used by
passing the transformed phylogeny in `cov_ranef`, e.g. an
Ornstein-Uhlenbeck (OU) model with a fixed \\\alpha\\
(`phylolm::transf.branch.lengths(tree, model = "OUfixedRoot", parameters = list(alpha = a))$tree`
or `geiger::rescale(tree, "OU", alpha = a)`), Pagel's \\\lambda\\,
\\\kappa\\, or \\\delta\\, or early burst. As with `sparse = FALSE`, the
parameters of these models (e.g. \\\alpha\\) are not estimated by
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md); they
can be chosen by fitting the model over a grid of values and comparing
the log-likelihoods, which is fast with `sparse = TRUE`. With
`standardize_cov = "diag"` or `"det"`, the overall scale of the
transformed tree (e.g. \\\sigma^2\\ of the OU model) has no effect. The
OU transformation is exact for ultrametric trees; for non-ultrametric
trees, check that it matches the assumption about the root. Covariance
matrices that cannot be written as a tree with non-negative branch
lengths (e.g. an arbitrary similarity matrix) are used through their
(dense) inverse; give the transformed phylogeny itself, not its
covariance matrix, if it has been rounded.

## Laplace approximation and PQL (`method`)

For binomial (logit link) and poisson models with `bayes = FALSE`, the
approximation of the likelihood (the other families, and binomial models
with the probit or cloglog link, are always fitted with `"Laplace"`):
`"Laplace"` (default) for the Laplace approximation of the marginal
likelihood, as in
[`lme4::glmer()`](https://rdrr.io/pkg/lme4/man/glmer.html) (with
`nAGQ = 1`) and `glmmTMB`, or `"PQL"` for penalized quasi-likelihood.
PQL is known to underestimate the variances of random terms, and to
shrink the fixed effects towards zero, for binary data and counts with
small means; the Laplace approximation is much less biased, and its
log-likelihood approximates the marginal likelihood of the model, so
that it can be used for likelihood ratio tests
([`pglmm_profile_LRT()`](https://daijiang.github.io/phyr/reference/pglmm-profile-LRT.md))
and AIC (the log-likelihood of PQL is that of a gaussian model of the
working response). Ignored for gaussian models (their likelihood is
exact) and with `bayes = TRUE`.

With `"Laplace"`, the model is always fitted with the precision matrices
used by `sparse = TRUE`, whatever the value of `sparse`: a phylogeny
gives the sparse precision matrix of all its nodes, and a covariance
matrix in `cov_ranef` its (dense) inverse. The time to fit a model thus
grows about linearly with the number of species, and nested terms,
`repulsion` and `random.effects` are supported (except a singular
covariance matrix of the observations, see `random.effects`). The mode
of the random effects (including the observation-level term `1|obs`) is
found by Newton iterations. (In the zero-inflated poisson and binomial
families, `1|obs` is integrated out of the density of each observation
by numerical quadrature instead: the effect of an observed zero can have
two modes, an extra zero or a zero of the count distribution, where the
Laplace approximation breaks down. `weights` then multiply the
integrated log density, as if the rows were repeated, each copy with its
own value of `1|obs`; in the other families, they multiply the log
density given one value of `1|obs` for each row, as in `glmmTMB()`.) The
variances of the random terms are estimated first with the fixed effects
at the mode (as `glmer(nAGQ = 0)`); this is the final fit with
`REML = TRUE`, where the fixed effects are integrated out (as
`glmmTMB(REML = TRUE)`) and their covariance matrix includes the
uncertainty of the variances. With `REML = FALSE`, the fixed effects and
the variances are then estimated jointly (as `glmer(nAGQ = 1)` and
`glmmTMB`), and the covariance matrix of the fixed effects is from the
inverse of the (numerical) Hessian of the log-likelihood over the fixed
effects and the standard deviations of the random terms, as in these
packages. The optimizer is
[`nlminb()`](https://rdrr.io/r/stats/nlminb.html), on the scale of the
variances multiplied by their `scale_factors` (the variances of an
average level, with a lower bound of zero; the default starting values
are 0.25 on this scale), and of the dispersion parameter of the families
that have one, on a scale where zero is the simpler model when there is
one (\\1/\theta\\ of negative binomial models, 1/shape of Gamma models,
\\1/\phi\\ of beta and beta-binomial models, and the odds \\zi / (1 -
zi)\\ of zero inflation), with analytic gradients, restarted from the
corners of the variances of phylogenetic terms and their partners (see
`sparse`); `optimizer`, `tol.pql` and `maxit.pql` are not used.
[`ranef()`](https://daijiang.github.io/phyr/reference/ranef.md) gives
the conditional modes of the random effects, and `condVar = TRUE` their
conditional standard deviations from the Hessian of the Laplace
approximation (conditional on the estimates of the parameters).
[`pglmm_iV()`](https://daijiang.github.io/phyr/reference/pglmm_iV.md)
gives the inverse of the covariance matrix of the working response at
the mode.

Choosing between them:

- `"PQL"`: often faster (about 1–3 times with `sparse = TRUE`), supports
  every model of binomial (logit link) and poisson data (including
  singular matrices in `random.effects`, with `sparse = FALSE`), but no
  other family. But its estimates are biased for binary data: compared
  with `"Laplace"` (and `glmer()`/`glmmTMB`), the fixed effects were
  about 5–10% closer to zero and the variances of random terms about
  10–30% smaller in our comparisons. For counts, the differences were
  small (variances a few percent smaller). Its log-likelihood is not
  that of the model, so AIC and likelihood ratio tests (including tests
  for phylogenetic signal with
  [`pglmm_profile_LRT()`](https://daijiang.github.io/phyr/reference/pglmm-profile-LRT.md))
  are only rough approximations.

- `"Laplace"` (default): gives the same estimates and log-likelihood as
  [`lme4::glmer()`](https://rdrr.io/pkg/lme4/man/glmer.html) and
  `glmmTMB` (to optimizer tolerance), much less biased estimates (about
  unbiased fixed effects with `REML = FALSE`, and the least biased
  phylogenetic variance with `REML = TRUE`), and a log-likelihood that
  can be used for AIC and likelihood ratio tests. Still much faster than
  `glmmTMB` for large phylogenies (e.g. 1 s versus about 60 s for 2000
  species). Use it when the variances of random terms, tests of
  phylogenetic signal, or model comparisons matter, especially for
  binary data. It is an approximation too: for binary data with few
  observations per species, the variances (especially the phylogenetic
  one) remain underestimated with `REML = FALSE`, as with any maximum
  likelihood fit; `REML = TRUE` reduces this bias.

## See also

[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md),
[pglmm-families](https://daijiang.github.io/phyr/reference/pglmm-families.md),
[pglmm-bayes](https://daijiang.github.io/phyr/reference/pglmm-bayes.md)
