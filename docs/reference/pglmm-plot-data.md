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

- sp.var:

  The variable name of "species"; y-axis of the image.

- site.var:

  The variable name of "site"; x-axis of the image.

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

  Number of sample from the marginal posterior to take in order to
  estimate the posterior density.

- sort:

  Whether to plot different terms in the order of their estimations.
  Default is 'TRUE'.

## Value

A ggplot object

## Note

The underlying plot grid object is returned but invisible. It can be
saved for later uses.
