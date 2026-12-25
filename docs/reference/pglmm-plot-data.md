# Plot the original dataset and predicted values (optional)

Plots a representation of the marginal posterior distribution of model
parameters: the fixed effects, and the standard deviations of the random
terms (and the residual standard deviation of gaussian models), drawn
from the posterior marginals of their log precisions. The dispersion
parameters of the other families (e.g. `theta` of negative binomial
models, `zi` of zero-inflated ones) are not shown. Note this function
requires the packages `ggplot2`, `ggridges`, `dplyr` and `tidyr` to be
installed.

## Usage

``` r
plot_data(
  x,
  sp.var = "sp",
  site.var = "site",
  show.sp.names = FALSE,
  show.site.names = FALSE,
  digits = max(3, getOption("digits") - 3),
  predicted = FALSE,
  ...
)

# S3 method for class 'communityPGLMM'
plot_bayes(x, n_samp = 1000, sort = TRUE, ...)
```

## Arguments

- x:

  A communityPGLMM object fit with `bayes = TRUE`.

- sp.var, site.var:

  The names of the variables of the species (y-axis of the image) and of
  the sites (x-axis). By default `"sp"` and `"site"`, or if the data do
  not have these columns, the grouping variables of the random terms: of
  `(1 | species__@plot)`, `species` and `plot`.

- show.sp.names:

  Whether to print species names as y-axis labels.

- show.site.names:

  Whether to print site names as x-axis labels.

- digits:

  Not used.

- predicted:

  Whether to plot predicted values side by side with observed ones (the
  values of
  [`pglmm_predicted_values()`](https://daijiang.github.io/phyr/reference/pglmm-predicted-values.md),
  on the scale of the linear predictor for the families other than
  gaussian).

- ...:

  Further arguments to pass to or from other methods.

- n_samp:

  Number of samples of the marginal posterior to take in order to
  estimate the posterior density.

- sort:

  Whether to plot different terms in the order of their estimates.
  Default is 'TRUE'.

## Value

A ggplot object

## Note

The underlying plot grid object is returned but invisible. It can be
saved for later uses.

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
if (requireNamespace("gridExtra", quietly = TRUE)) plot_data(fit, predicted = TRUE)
```
