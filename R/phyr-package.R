#' phyr: Model-Based Phylogenetic Analysis
#'
#' Model-based phylogenetic analysis of ecological communities and
#' comparative data. The main functions are:
#' \itemize{
#'   \item \code{\link{pglmm}()} and \code{\link{pglmm_compare}()}:
#'     phylogenetic generalized linear mixed models for communities and for
#'     comparative data, fitted by maximum likelihood (with sparse matrices for
#'     large phylogenies) or by Bayesian inference with INLA, also with terms for
#'     autocorrelation in space (\code{\link{pglmm_mesh}()}) and time
#'     (\code{\link{pglmm_ar1}()}).
#'   \item \code{\link{cor_phylo}()}: correlations among traits that account for
#'     the phylogeny and measurement error.
#'   \item \code{\link{phylo_signal}()}: phylogenetic signal of traits (lambda
#'     and K).
#'   \item Phylogenetic diversity of communities: \code{\link{psv}()} and the
#'     other bounded metrics, \code{\link{pd}()}, \code{\link{mpd}()},
#'     \code{\link{pcd}()}, \code{\link{phylo_alpha}()} and
#'     \code{\link{phylo_beta}()}.
#' }
#'
#' @section Options:
#' These options change messages and methods of the package (set them with
#' [options()], e.g. `options(phyr.blas.hint = FALSE)`). The hints, `phyr.boundary.message` and
#' `phyr.fast_refit` are `TRUE` by default.
#' \describe{
#'   \item{`phyr.blas.hint`}{a message, once per session, when a large model is fitted
#'     on a Mac whose R uses the slow reference BLAS (see the section Speed of [pglmm()]).}
#'   \item{`phyr.sparse.hint`}{a message, once per session, suggesting `sparse = TRUE` for
#'     large models with a phylogeny fitted with `sparse = FALSE`.}
#'   \item{`phyr.matrix.hint`}{a message, once per session, when a covariance matrix of
#'     `cov_ranef` is that of a phylogeny (give the phylogeny instead) or is not (a dense
#'     precision matrix is used).}
#'   \item{`phyr.compare.hint`}{a message, once per session, suggesting [pglmm_compare()]
#'     for data with one row per species.}
#'   \item{`phyr.boundary.message`}{the message of [pglmm()] and [pglmm_compare()] when a
#'     variance is estimated at (or close to) zero (see [pglmm_is_singular()]).}
#'   \item{`phyr.color`}{whether errors, warnings and messages of the package start with a colored
#'     symbol (a red `x`, a yellow `!` or a cyan `i`): by default, when the package cli is installed
#'     and finds that the console supports colors (not in documents, or with the environment
#'     variable `NO_COLOR`); `TRUE` or `FALSE` forces the choice.}
#'   \item{`phyr.fast_refit`}{[pglmm_boot_LRT()] refits the models to the simulated responses
#'     by reusing their matrices; with `FALSE`, it refits them from their calls (slower, for
#'     checks).}
#'   \item{`phyr.ncores`}{the default of the argument `ncores` of [confint()][confint.communityPGLMM],
#'     [pglmm_boot_LRT()] and [cor_phylo()] (1 if not set).}
#'   \item{`phyr.dense`}{whether [pglmm()] uses dense factorizations for models whose sparse
#'     factorizations are nearly dense (up to `phyr.dense.max` columns, 4000 by default): by
#'     default, when a timing at the start of the fit shows them to be faster; `TRUE` or `FALSE`
#'     forces the choice. The estimates are the same.}
#' }
#'
#' @references Li, D., Dinnage, R., Nell, L. A., Helmus, M. R., and Ives, A. R.
#'   (2020). phyr: An R package for phylogenetic species-distribution
#'   modelling in ecological communities. \emph{Methods in Ecology and
#'   Evolution}, 11(11), 1455--1463. \doi{10.1111/2041-210X.13471}
#' @keywords internal
"_PACKAGE"
