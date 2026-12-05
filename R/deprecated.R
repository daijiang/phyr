#' Deprecated functions in phyr
#'
#' These functions still work but will be removed in a future version of phyr;
#' use their replacements:
#' \itemize{
#'   \item \code{communityPGLMM()}: \code{\link{pglmm}()}
#'   \item \code{communityPGLMM.show.re()} and \code{communityPGLMM.plot.re()}:
#'     \code{\link{pglmm_plot_ranef}()} (or \code{pglmm_plot_re()})
#' }
#' The functions \code{communityPGLMM.profile.LRT()},
#' \code{communityPGLMM.matrix.structure()} and
#' \code{communityPGLMM.predicted.values()} are defunct: see
#' \link{phyr-defunct}.
#'
#' @param ... Arguments passed to the replacement function.
#' @return The value of the replacement function.
#' @name phyr-deprecated
#' @keywords internal
NULL

#' @rdname phyr-deprecated
#' @export
communityPGLMM <- function(...) {
  .Deprecated("pglmm", package = "phyr")
  pglmm(...)
}

#' @rdname phyr-deprecated
#' @export
communityPGLMM.show.re <- function(...) {
  .Deprecated("pglmm_plot_ranef", package = "phyr")
  pglmm_plot_ranef(...)
}

#' @rdname phyr-deprecated
#' @export
communityPGLMM.plot.re <- function(...) {
  .Deprecated("pglmm_plot_ranef", package = "phyr")
  pglmm_plot_ranef(...)
}

#' Defunct functions in phyr
#'
#' These functions, deprecated since phyr 1.0.3, were removed in phyr 1.9.0;
#' they now stop with an error that names their replacement:
#' \itemize{
#'   \item \code{communityPGLMM.profile.LRT()}: \code{\link{pglmm_profile_LRT}()}
#'   \item \code{communityPGLMM.matrix.structure()}: \code{\link{pglmm_matrix_structure}()}
#'   \item \code{communityPGLMM.predicted.values()}: \code{\link{pglmm_predicted_values}()}
#' }
#'
#' @param ... Not used.
#' @return None: these functions stop with an error.
#' @name phyr-defunct
#' @keywords internal
NULL

#' @rdname phyr-defunct
#' @export
communityPGLMM.profile.LRT <- function(...) {
  .Defunct("pglmm_profile_LRT", package = "phyr")
}

#' @rdname phyr-defunct
#' @export
communityPGLMM.matrix.structure <- function(...) {
  .Defunct("pglmm_matrix_structure", package = "phyr")
}

#' @rdname phyr-defunct
#' @export
communityPGLMM.predicted.values <- function(...) {
  .Defunct("pglmm_predicted_values", package = "phyr")
}
