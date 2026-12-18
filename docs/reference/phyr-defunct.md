# Defunct functions in phyr

These functions, deprecated since phyr 1.0.3, were removed in phyr
1.9.0; they now stop with an error that names their replacement:

- `communityPGLMM.profile.LRT()`:
  [`pglmm_profile_LRT()`](https://daijiang.github.io/phyr/reference/pglmm-profile-LRT.md)

- `communityPGLMM.matrix.structure()`:
  [`pglmm_matrix_structure()`](https://daijiang.github.io/phyr/reference/pglmm-matrix-structure.md)

- `communityPGLMM.predicted.values()`:
  [`pglmm_predicted_values()`](https://daijiang.github.io/phyr/reference/pglmm-predicted-values.md)

## Usage

``` r
communityPGLMM.profile.LRT(...)

communityPGLMM.matrix.structure(...)

communityPGLMM.predicted.values(...)
```

## Arguments

- ...:

  Not used.

## Value

None: these functions stop with an error.
