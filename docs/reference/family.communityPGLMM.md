# Family Objects for communityPGLMM objects

Family Objects for communityPGLMM objects

## Usage

``` r
# S3 method for class 'communityPGLMM'
family(object, ...)
```

## Arguments

- object:

  the function `family` accesses the `family` objects which are stored
  within objects created by modelling functions (e.g., `glm`).

- ...:

  further arguments passed to methods.

## Value

An object of class `family` (see
[`stats::family()`](https://rdrr.io/r/stats/family.html)), with the
estimated dispersion parameter of the families that have one (e.g. the
`theta` of negative binomial models).
