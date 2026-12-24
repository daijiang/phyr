# phyr: Model-Based Phylogenetic Analysis

Model-based phylogenetic analysis of ecological communities and
comparative data. The main functions are:

- [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) and
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md):
  phylogenetic generalized linear mixed models for communities and for
  comparative data, fitted by maximum likelihood (with sparse matrices
  for large phylogenies) or by Bayesian inference with INLA, also with
  terms for autocorrelation in space
  ([`pglmm_mesh()`](https://daijiang.github.io/phyr/reference/pglmm_mesh.md))
  and time
  ([`pglmm_ar1()`](https://daijiang.github.io/phyr/reference/pglmm_ar1.md)).

- [`cor_phylo()`](https://daijiang.github.io/phyr/reference/cor_phylo.md):
  correlations among traits that account for the phylogeny and
  measurement error.

- [`phylo_signal()`](https://daijiang.github.io/phyr/reference/phylo_signal.md):
  phylogenetic signal of traits (lambda and K).

- Phylogenetic diversity of communities:
  [`psv()`](https://daijiang.github.io/phyr/reference/psd.md) and the
  other bounded metrics,
  [`pd()`](https://daijiang.github.io/phyr/reference/pd.md),
  [`mpd()`](https://daijiang.github.io/phyr/reference/mpd.md),
  [`pcd()`](https://daijiang.github.io/phyr/reference/pcd.md),
  [`phylo_alpha()`](https://daijiang.github.io/phyr/reference/phylo_alpha.md)
  and
  [`phylo_beta()`](https://daijiang.github.io/phyr/reference/phylo_beta.md).

## Options

These options change messages and methods of the package (set them with
[`options()`](https://rdrr.io/r/base/options.html), e.g.
`options(phyr.blas.hint = FALSE)`). The hints, `phyr.boundary.message`
and `phyr.fast_refit` are `TRUE` by default.

- `phyr.blas.hint`:

  a message, once per session, when a large model is fitted on a Mac
  whose R uses the slow reference BLAS (see the section Speed of
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md)).

- `phyr.sparse.hint`:

  a message, once per session, suggesting `sparse = TRUE` for large
  models with a phylogeny fitted with `sparse = FALSE`.

- `phyr.matrix.hint`:

  a message, once per session, when a covariance matrix of `cov_ranef`
  is that of a phylogeny (give the phylogeny instead) or is not (a dense
  precision matrix is used).

- `phyr.compare.hint`:

  a message, once per session, suggesting
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
  for data with one row per species.

- `phyr.boundary.message`:

  the message of
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) and
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
  when a variance is estimated at (or close to) zero (see
  [`pglmm_is_singular()`](https://daijiang.github.io/phyr/reference/pglmm_is_singular.md)).

- `phyr.color`:

  whether errors, warnings and messages of the package start with a
  colored symbol (a red `x`, a yellow `!` or a cyan `i`): by default,
  when the package cli is installed and finds that the console supports
  colors (not in documents, or with the environment variable
  `NO_COLOR`); `TRUE` or `FALSE` forces the choice.

- `phyr.fast_refit`:

  [`pglmm_boot_LRT()`](https://daijiang.github.io/phyr/reference/pglmm_boot_LRT.md)
  refits the models to the simulated responses by reusing their
  matrices; with `FALSE`, it refits them from their calls (slower, for
  checks).

- `phyr.ncores`:

  the default of the argument `ncores` of
  [confint()](https://daijiang.github.io/phyr/reference/confint.communityPGLMM.md),
  [`pglmm_boot_LRT()`](https://daijiang.github.io/phyr/reference/pglmm_boot_LRT.md)
  and
  [`cor_phylo()`](https://daijiang.github.io/phyr/reference/cor_phylo.md)
  (1 if not set).

- `phyr.dense`:

  whether
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) uses
  dense factorizations for models whose sparse factorizations are nearly
  dense (up to `phyr.dense.max` columns, 4000 by default): by default,
  when a timing at the start of the fit shows them to be faster; `TRUE`
  or `FALSE` forces the choice. The estimates are the same.

## References

Li, D., Dinnage, R., Nell, L. A., Helmus, M. R., and Ives, A. R. (2020).
phyr: An R package for phylogenetic species-distribution modelling in
ecological communities. *Methods in Ecology and Evolution*, 11(11),
1455–1463.
[doi:10.1111/2041-210X.13471](https://doi.org/10.1111/2041-210X.13471)

## See also

Useful links:

- <https://daijiang.github.io/phyr/>

- <https://github.com/daijiang/phyr/>

- Report bugs at <https://github.com/daijiang/phyr/issues>

## Author

**Maintainer**: Daijiang Li <daijianglee@gmail.com>
([ORCID](https://orcid.org/0000-0002-0925-3421))

Authors:

- Daijiang Li <daijianglee@gmail.com>
  ([ORCID](https://orcid.org/0000-0002-0925-3421))

- Anthony Ives <arives@wisc.edu>

- Russell Dinnage <r.dinnage@gmail.com>
  ([ORCID](https://orcid.org/0000-0003-0846-2819))

- Lucas A. Nell <lucas@lucasnell.com>
  ([ORCID](https://orcid.org/0000-0003-3209-0517))

- Matthew Helmus <mrhelmus@temple.edu>
