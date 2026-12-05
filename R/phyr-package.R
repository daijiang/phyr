#' phyr: Model-Based Phylogenetic Analysis
#'
#' Model-based phylogenetic analysis of ecological communities and
#' comparative data. The main functions are:
#' \itemize{
#'   \item \code{\link{pglmm}()} and \code{\link{pglmm_compare}()}:
#'     phylogenetic generalized linear mixed models for communities and for
#'     comparative data, fitted by maximum likelihood (with sparse matrices for
#'     large phylogenies) or by Bayesian inference with INLA.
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
#' @references Li, D., Dinnage, R., Nell, L. A., Helmus, M. R., and Ives, A. R.
#'   (2020). phyr: An R package for phylogenetic species-distribution
#'   modelling in ecological communities. \emph{Methods in Ecology and
#'   Evolution}, 11(11), 1455--1463. \doi{10.1111/2041-210X.13471}
#' @keywords internal
"_PACKAGE"
