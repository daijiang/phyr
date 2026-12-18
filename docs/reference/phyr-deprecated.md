# Deprecated functions in phyr

These functions still work but will be removed in a future version of
phyr; use their replacements:

- `communityPGLMM()`:
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md)

- `communityPGLMM.show.re()` and `communityPGLMM.plot.re()`:
  [`pglmm_plot_ranef()`](https://daijiang.github.io/phyr/reference/pglmm-plot-re.md)
  (or
  [`pglmm_plot_re()`](https://daijiang.github.io/phyr/reference/pglmm-plot-re.md))

The functions
[`communityPGLMM.profile.LRT()`](https://daijiang.github.io/phyr/reference/phyr-defunct.md),
[`communityPGLMM.matrix.structure()`](https://daijiang.github.io/phyr/reference/phyr-defunct.md)
and
[`communityPGLMM.predicted.values()`](https://daijiang.github.io/phyr/reference/phyr-defunct.md)
are defunct: see
[phyr-defunct](https://daijiang.github.io/phyr/reference/phyr-defunct.md).

## Usage

``` r
communityPGLMM(...)

communityPGLMM.show.re(...)

communityPGLMM.plot.re(...)
```

## Arguments

- ...:

  Arguments passed to the replacement function.

## Value

The value of the replacement function.
