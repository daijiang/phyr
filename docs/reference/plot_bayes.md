# plot_bayes generic

plot_bayes generic

## Usage

``` r
plot_bayes(x, ...)
```

## Arguments

- x:

  A communityPGLMM object fit with `bayes = TRUE`.

- ...:

  Further arguments to pass to or from other methods.

## Value

A ggplot object

## Examples

``` r
# \donttest{
if (requireNamespace("INLA", quietly = TRUE) && requireNamespace("ggplot2", quietly = TRUE) &&
    requireNamespace("ggridges", quietly = TRUE)) {
  dat <- data.frame(
    site = rep(rownames(comm_a), times = ncol(comm_a)),
    sp = rep(colnames(comm_a), each = nrow(comm_a)),
    freq = unlist(comm_a, use.names = FALSE)
  )
  dat$shade <- envi$shade[match(dat$site, envi$site)]
  phy <- ape::keep.tip(phylotree, unique(dat$sp))
  fit_b <- pglmm(freq ~ shade + (1 | sp__) + (1 | site), data = dat,
    cov_ranef = list(sp = phy), bayes = TRUE)
  plot_bayes(fit_b)
}

# }
```
