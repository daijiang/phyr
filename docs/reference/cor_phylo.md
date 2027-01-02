# Correlations among multiple variates with phylogenetic signal

This function calculates Pearson correlation coefficients for multiple
continuous variates that may have phylogenetic signal, allowing users to
specify measurement error as the standard error of variate values at the
tips of the phylogenetic tree. Phylogenetic signal for each variate is
estimated from the data assuming that variate evolution is given by an
Ornstein-Uhlenbeck process. Thus, the function allows the estimation of
phylogenetic signal in multiple variates while incorporating
correlations among variates. It is also possible to include independent
variables (covariates) for each variate to remove possible confounding
effects. `cor_phylo` returns the correlation matrix for variate values,
estimates of phylogenetic signal for each variate, and regression
coefficients for independent variables affecting each variate.

## Usage

``` r
cor_phylo(variates, species, phy,
          covariates = NULL, 
          meas_errors = NULL,
          data = sys.frame(sys.parent()),
          REML = TRUE, 
          method = c("lbfgs", "bobyqa", "nelder-mead-r",
              "subplex", "nelder-mead-nlopt", "sann"),
          no_corr = FALSE,
          constrain_d = FALSE,
          lower_d = 1e-7,
          rel_tol = 1e-6,
          max_iter = 1000,
          restart = TRUE,
          sann_options = NULL,
          verbose = FALSE,
          rcond_threshold = 1e-16,
          boot = 0,
          keep_boots = c("fail", "none", "all"),
          ncores = getOption("phyr.ncores", 1L))

# S3 method for class 'cor_phylo'
boot_ci(mod, refits = NULL, alpha = 0.05, ...)

# S3 method for class 'cor_phylo'
print(x, digits = max(3, getOption("digits") - 3), ...)
```

## Arguments

- variates:

  A formula or a matrix specifying variates between which correlations
  are being calculated. The formula should be one-sided of the form
  `~ A + B + C` for variate vectors `A`, `B`, and `C` that are present
  in `data`. In the matrix case, the matrix must have `n` rows and `p`
  columns (for `p` variates); if the matrix columns aren't named,
  `cor_phylo` will name them `par_1 ... par_p`.

- species:

  A one-sided formula implicating the variable inside `data`
  representing species, or a vector directly specifying the species. If
  a formula, it must be of the form `~ spp` for the `spp` object
  containing the species information inside `data`. If a vector, it
  gives the species of each row of the variates, and it will be coerced
  to a character vector like `phy`'s tip labels. All species must be in
  `phy`; tips of `phy` without data are dropped with a message.

- phy:

  Either a phylogeny of class `phylo` or a prepared variance-covariance
  matrix (symmetric, with the species as row and column names). If it is
  a phylogeny, we will coerce tip labels to a character vector, and
  convert it to a variance-covariance matrix assuming Brownian motion
  evolution. We will also standardize all var-cov matrices to have
  determinant of one. Species of the phylogeny (or rows and columns of
  the matrix) without data are dropped, with a message. The root of a
  phylogeny is then the common ancestor of the species with data, and
  the intercepts are the values there, while a matrix keeps the original
  root: the standard errors of the intercepts can differ.

- covariates:

  A list specifying covariate(s) for each variate. The list can contain
  only two-sided formulas or matrices. Formulas should be of the typical
  form: `y ~ x1 + x2` or `y ~ x1 * x2`. If using a list of matrices,
  each item must be named (e.g., `list(y = matrix(...))` specifying
  variate `y`'s covariates). If the matrix columns aren't named,
  `cor_phylo` will name them `cov_1 ... cov_q`, where `q` is the total
  number of covariates for all variates. Having factor covariates is not
  supported. Constant covariates (confounded with the intercepts) are
  dropped, with a message. Defaults to `NULL`, which indicates no
  covariates.

- meas_errors:

  A list or matrix containing standard errors for each variate. If a
  list, it must contain only two-sided formulas like those for
  `covariates` (except that you can't have multiple measurement errors
  for a single variate). You can additionally pass an `n`-row matrix
  with column names corresponding to the associated variate names.
  Defaults to `NULL`, which indicates no measurement errors.

- data:

  An optional data frame, list, or environment that contains the
  variables in the model. By default, variables are taken from the
  environment from which `cor_phylo` was called.

- REML:

  Whether REML (versus ML) should be used for model fitting. Defaults to
  `TRUE`.

- method:

  Method of optimization using `nlopt` or
  [`optim`](https://rdrr.io/r/stats/optim.html). Options include
  `"lbfgs"`, `"bobyqa"`, `"nelder-mead-nlopt"`, `"subplex"`,
  `"nelder-mead-r"`, and `"sann"`. The first four are carried out by
  `nlopt`, and the latter two by
  [`optim`](https://rdrr.io/r/stats/optim.html). `"lbfgs"` uses the
  analytic gradient of the log-likelihood; the others are
  derivative-free. See
  <https://nlopt.readthedocs.io/en/latest/NLopt_Algorithms/> for
  information on the `nlopt` algorithms. Defaults to `"lbfgs"`
  (previously `"bobyqa"`, and before that `"nelder-mead-r"`).

- no_corr:

  A single logical for whether to make all correlations zero. Running
  `cor_phylo` with `no_corr = TRUE` is useful for comparing it to the
  same model run with correlations != 0. Defaults to `FALSE`.

- constrain_d:

  If `constrain_d` is `TRUE`, the estimates of `d` are constrained to be
  between `lower_d` and 1: the estimates without the constraint if they
  are at most 1, and otherwise the maximum of the likelihood with some
  of them at 1. This can make estimation more stable and can be tried if
  convergence is problematic. This does not necessarily lead to loss of
  generality of the results, because before using `cor_phylo`, branch
  lengths of `phy` can be transformed so that the "starter" tree has
  strong phylogenetic signal. Defaults to `FALSE`.

- lower_d:

  Lower bound on the phylogenetic signal parameter: \\d\\ is estimated
  as `lower_d + exp(par)`, so that it cannot go below `lower_d` (the
  likelihood keeps increasing as \\d\\ goes to zero for data without
  phylogenetic signal). Defaults to `1e-7`.

- rel_tol:

  A control parameter dictating the relative tolerance for convergence
  in the optimization. Defaults to `1e-6`.

- max_iter:

  A control parameter dictating the maximum number of iterations in the
  optimization. Defaults to `1000`.

- restart:

  Logical: after `method` converges, restart the optimizer from its
  solution, alternating between another method (`"nelder-mead-r"` for
  `"bobyqa"`, `"bobyqa"` for the others) and `method`, until the
  log-likelihood improves by less than `rel_tol` (relative). The
  optimizers can stop far from the optimum on the ridges of this
  likelihood, and a restart resets them: e.g. with 500 species,
  `"nelder-mead-r"` alone stopped at a log-likelihood 56 units below the
  optimum in a simulation, and `"bobyqa"` alone with a correlation of
  0.08 instead of 0.46 in another, while both reached it with restarts.
  Also used for bootstrap replicates. `FALSE` runs `method` once, as
  before. Defaults to `TRUE`.

- sann_options:

  A named list containing the control parameters for SANN minimization.
  This is only relevant if `method == "sann"`. This list can only
  contain the names `"maxit"`, `"temp"`, and/or `"tmax"`, which will
  control the maximum number of iterations, starting temperature, and
  number of function evaluations at each temperature, respectively.
  Defaults to `NULL`, which results in `maxit = 1000`, `temp = 1`, and
  `tmax = 1`. Note that these are different from the defaults for
  [`optim`](https://rdrr.io/r/stats/optim.html).

- verbose:

  If `TRUE`, the model `logLik` and running estimates of the correlation
  coefficients and values of `d` are printed each iteration during
  optimization. Defaults to `FALSE`.

- rcond_threshold:

  Threshold for the reciprocal condition number of two matrices inside
  the log likelihood function. Increasing this threshold makes the
  optimization process more strongly "bounce away" from badly
  conditioned matrices and can help with convergence and with estimates
  that are nonsensical. With species separated by tiny branches, the
  matrices at the maximum of the likelihood are badly conditioned
  themselves, and a threshold above their values stops the optimizer far
  from it. Defaults to `1e-16` (`1e-10` in earlier versions).

- boot:

  Number of parametric bootstrap replicates. Defaults to `0`.

- keep_boots:

  Character specifying when to output data (convergence codes and
  simulated variate data) from bootstrap replicates. This is useful for
  troubleshooting when one or more bootstrap replicates fails to
  converge or outputs ridiculous results. Setting this to `"all"` keeps
  all `boot` parameter sets, `"fail"` keeps sets from replicates that
  failed to converge, and `"none"` keeps no sets. Defaults to `"fail"`.

- ncores:

  Number of cores to fit the bootstrap replicates with: forked processes
  on Linux, R sessions started for the call on macOS and Windows. With
  one core, a plan of the future package is used if one is set (e.g.
  `future::plan("multisession")`, with future.apply installed). The
  default is `getOption("phyr.ncores", 1)`. The simulated data are drawn
  before the replicates are fitted, so that the results are the same
  however they are run.

- mod:

  `cor_phylo` object that was run with the `boot` argument \> 0.

- refits:

  One or more `cp_refits` objects containing refits of `cor_phylo`
  bootstrap replicates. These are used when the original fit did not
  converge. Multiple `cp_refits` objects should be input as a list. For
  a given bootstrap replicate, the original fit's estimates will be used
  when the fit converged. If multiple `cp_refits` objects are input and
  more than one converged for a given replicate, the estimates from the
  first `cp_refits` object that contains a converged fit for that
  replicate will be used. Defaults to `NULL`.

- alpha:

  Alpha used for the confidence intervals. Defaults to `0.05`.

- ...:

  arguments passed to and from other methods.

- x:

  an object of class `cor_phylo`.

- digits:

  the number of digits to be printed.

## Value

`cor_phylo` returns an object of class `cor_phylo`:

- `call`:

  The matched call.

- `corrs`:

  The `p` x `p` matrix of correlation coefficients.

- `d`:

  Values of `d` from the OU process for each variate.

- `B`:

  A matrix of regression-coefficient estimates, SE, Z-scores, and
  P-values, respectively. Rownames indicate which coefficient it refers
  to.

- `B_cov`:

  Covariance matrix for regression coefficients.

- `logLik`:

  The log likelihood for either the restricted likelihood
  (`REML = TRUE`) or the overall likelihood (`REML = FALSE`) of the
  data. The restricted likelihood is the likelihood integrated over the
  coefficients, as in
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md),
  `lme4` and `nlme`; versions of phyr before 1.5.0 (and
  [`ape::corphylo()`](https://rdrr.io/pkg/ape/man/corphylo.html)) added
  \\\log(p(n-1))/2\\ to it. The model is fitted to the standardized
  variates (and covariates), and the log-likelihood is converted to the
  units of the data, so that it can be compared with that of other
  models of the data; in earlier versions, it was that of the
  standardized variates (as in
  [`ape::corphylo()`](https://rdrr.io/pkg/ape/man/corphylo.html)).

- `AIC`:

  AIC for either the restricted likelihood (`REML = TRUE`) or the
  overall likelihood (`REML = FALSE`).

- `BIC`:

  BIC for either the restricted likelihood (`REML = TRUE`) or the
  overall likelihood (`REML = FALSE`), with a penalty of \\\log(n)\\ per
  parameter (\\\log(n/\pi)\\ before phyr 1.9.7, as in
  [`ape::corphylo()`](https://rdrr.io/pkg/ape/man/corphylo.html)).

- `niter`:

  Number of iterations the optimizer used (in all runs, with
  `restart = TRUE`).

- `convcode`:

  Convergence code for the optimizer. This number is `0` on success and
  positive on failure. With `restart = TRUE`, it is `0` if the last
  restart converged without improving the fit, and otherwise the code of
  the best fit.

  1

  : iteration limit reached

  2

  : generic failure code (nlopt optimizers only).

  3

  : invalid arguments (nlopt optimizers only).

  4

  : out of memory (nlopt optimizers only).

  5

  : roundoff errors limited progress (nlopt optimizers only).

  6

  : user-forced termination (nlopt optimizers only).

  10

  : degeneracy of the Nelder-Mead simplex
    ([`stats::optim`](https://rdrr.io/r/stats/optim.html) only).

  For more information on the nlopt return codes, see
  <https://nlopt.readthedocs.io/en/latest/NLopt_Reference/#return-values>.

- `rcond_vals`:

  Reciprocal condition numbers for two matrices inside the log
  likelihood function. These are provided to potentially help guide the
  changing of the `rcond_threshold` parameter. If they are listed as
  `NaN`, then one or more of the matrices contains `NA` before being
  passed through the `rcond` function.

- `bootstrap`:

  A list of bootstrap output, which is simply
  [`list()`](https://rdrr.io/r/base/list.html) if `boot = 0`. If
  `boot > 0`, then the list contains fields for estimates of
  correlations (`corrs`), phylogenetic signals (`d`), coefficients
  (`B0`), and coefficient covariances (`B_cov`), plus a vector of
  convergence codes (`convcodes`). Depending on the value of
  `keep_boots`, this list may also contain a list of matrices containing
  the bootstrapped parameter sets (`mats`). If `keep_boots == "fail"`,
  then `mats` will contain a `<0 x 0 matrix>` for rep(s) that succeed.
  With `mats`, it also contains the inputs of the fit (`inputs`), used
  by
  [`refit_boots()`](https://daijiang.github.io/phyr/reference/refit_boots.md).
  To view bootstrapped confidence intervals, use `boot_ci`.

- `settings`:

  A list of the settings of the fit (`REML`, `method`, `no_corr`,
  `constrain_d`, `lower_d`, `rel_tol`, `max_iter`, `restart`,
  `sann_options`, `verbose`, `rcond_threshold`, `boot`, `keep_boots`).

`boot_ci` returns confidence intervals from the bootstrap replicates
that converged (in the original fit or in `refits`): a list of
confidence intervals with the following fields:

- `corrs`:

  Estimates of correlations. This is a matrix the values above the
  diagonal being the upper limits and values below being the lower
  limits.

- `d`:

  Phylogenetic signals.

- `B0`:

  Coefficient estimates.

- `B_cov`:

  Coefficient covariances.

## Methods (by generic)

- `boot_ci(cor_phylo)`: returns bootstrapped confidence intervals from a
  `cor_phylo` object

- `print(cor_phylo)`: prints `cor_phylo` objects

## Walkthrough

For the case of two variables, the function estimates parameters for the
model of the form, for example,

\$\$X\[1\] = B\[1,0\] + B\[1,1\] \* u\[1,1\] + \epsilon\[1\]\$\$
\$\$X\[2\] = B\[2,0\] + B\[2,1\] \* u\[2,1\] + \epsilon\[2\]\$\$
\$\$\epsilon ~ Gaussian(0, V) \$\$

where \\B\[1,0\]\\, \\B\[1,1\]\\, \\B\[2,0\]\\, and \\B\[2,1\]\\ are
regression coefficients, and \\V\\ is a variance-covariance matrix
containing the correlation coefficient r, parameters of the OU process
\\d1\\ and \\d2\\, and diagonal matrices \\M1\\ and \\M2\\ of
measurement standard errors for \\X\[1\]\\ and \\X\[2\]\\. The matrix
\\V\\ is \\2n x 2n\\, with \\n x n\\ blocks given by

\$\$V\[1,1\] = C\[1,1\](d1) + M1\$\$ \$\$V\[1,2\] = C\[1,2\](d1,d2)\$\$
\$\$V\[2,1\] = C\[2,1\](d1,d2)\$\$ \$\$V\[2,2\] = C\[2,2\](d2) + M2\$\$

where \\C\[i,j\](d1,d2)\\ are derived from `phy` under the assumption of
joint OU evolutionary processes for each variate (see Zheng et al.
2009). This formulation extends in the obvious way to more than two
variates.

With \\h\\ the height of the most recent common ancestor of species k
and l above the root, and \\t_k\\ and \\t_l\\ the lengths of the
branches from it to each of them, element (k, l) of \\C\[i,j\]\\ is
\$\$r\_{ij} d_i^{t_k} d_j^{t_l} (1 - (d_i d_j)^h) / (1 - d_i d_j)\$\$
(when \\d_i d_j = 1\\, the ratio is \\h\\; with \\d_i = d_j = 1\\, the
element is then \\r\_{ij} h\\, Brownian motion), as in Zheng et al.
(2009). It is the covariance of a process in steps of one unit of time,
applied to branches of any length (`phy` is scaled so that the
determinant of its covariance matrix is one). For heights less than one
unit and very different values of \\d\\, it may not be a valid
covariance matrix for some strong correlations; these values of the
parameters are not allowed in the fit, and the estimates of the
correlations can then be limited by it.

## References

Zheng, L., A. R. Ives, T. Garland, B. R. Larget, Y. Yu, and K. F. Cao.
2009. New multivariate tests for phylogenetic signal and trait
correlations applied to ecophysiological phenotypes of nine *Manglietia*
species. *Functional Ecology* **23**:1059–1069.

## Author

Anthony R. Ives, Lucas A. Nell

## Examples

``` r


## Simple example using data without correlations or phylogenetic
## signal. This illustrates the structure of the input data.

set.seed(10)
phy <- ape::rcoal(10, tip.label = 1:10)
data_df <- data.frame(
    species = phy$tip.label,
    # variates:
    par1 = rnorm(10),
    par2 = rnorm(10),
    par3 = rnorm(10),
    # covariate for par2:
    cov2 = rnorm(10, mean = 10, sd = 4),
    # measurement error for par1 and par2, respectively:
    se1 = 0.2,
    se2 = 0.4
)
data_df$par2 <- data_df$par2 + 0.5 * data_df$cov2


cp <- cor_phylo(variates = ~ par1 + par2 + par3,
                covariates = list(par2 ~ cov2),
                meas_errors = list(par1 ~ se1, par2 ~ se2),
                species = ~ species,
                phy = phy,
                data = data_df)

# If you've already created matrices/lists...
X <- as.matrix(data_df[,c("par1", "par2", "par3")])
U <- list(par2 = cbind(cov2 = data_df$cov2))
M <- cbind(par1 = data_df$se1, par2 = data_df$se2)

# ... you can also use those directly
# (notice that I'm inputting an object for `species`
# because I omitted `data`):
cp2 <- cor_phylo(variates = X, species = data_df$species,
                 phy = phy, covariates = U,
                 meas_errors = M)


```
