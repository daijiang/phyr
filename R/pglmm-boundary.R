#' Is a fitted PGLMM at the boundary (singular)?
#'
#' A fit is at the boundary (or singular) when the variance of one or more of
#' its random terms is estimated at, or very close to, zero. This is common
#' with phylogenetic models: for a term `(1 | sp__)`, `pglmm()` fits both a
#' phylogenetic term (`1|sp__`) and a non-phylogenetic one (`1|sp`), and the
#' data often support only one of them, so the other is estimated at zero.
#' Such a fit is not wrong, but the likelihood is maximized on the edge of the
#' parameter space: the term could be dropped without changing the fit, and the
#' usual chi-square reference of a likelihood ratio test of that variance is
#' conservative (see [pglmm_profile_LRT()]; [confint.communityPGLMM()] gives a
#' lower limit of zero).
#'
#' `pglmm()` and `pglmm_compare()` show a message when the fit is at the
#' boundary (with `bayes = FALSE`), as `lme4::lmer()` does; use
#' `options(phyr.boundary.message = FALSE)` to turn it off.
#'
#' @param x A model fitted by [pglmm()] or [pglmm_compare()].
#' @param tol Tolerance: a term is at the boundary when its standard deviation
#'   (for an average level, i.e. with the mean diagonal of its covariance
#'   matrix) is smaller than `tol`, relative to the residual standard deviation
#'   for gaussian models (on the scale of the link function for the other
#'   families). The default, `1e-4`, is that of `lme4::isSingular()`.
#' @return `pglmm_is_singular()`: `TRUE` or `FALSE`, with the names of the
#'   terms at the boundary in the attribute `"terms"`. Always `FALSE` for models
#'   fitted with `bayes = TRUE`, which have posterior distributions instead.
#' @export
#' @examples
#' set.seed(1)
#' phy <- ape::rcoal(30, tip.label = paste0("sp", 1:30))
#' d <- expand.grid(sp = phy$tip.label, site = paste0("s", 1:10))
#' d$y <- rnorm(10)[as.integer(d$site)] + rnorm(nrow(d)) # no variation among species
#' m <- pglmm(y ~ 1 + (1 | sp__) + (1 | site), data = d, cov_ranef = list(sp = phy))
#' pglmm_is_singular(m)
pglmm_is_singular <- function(x, tol = 1e-4) {
  b <- pglmm_boundary_terms(x, tol)
  structure(length(b) > 0, terms = b)
}

# Names of the random terms whose standard deviation is below tol (for
# gaussian models, ss is already relative to the residual standard deviation;
# with known sampling variances, it is divided by their root mean square),
# for an average level: multiplied by the square root of the mean variance of
# the levels of the term (the scale factor), which is far from one for
# covariance matrices that are not standardized or for large phylogenies
# standardized to a determinant of one
pglmm_boundary_terms <- function(x, tol = 1e-4) {
  if (isTRUE(x$bayes) || is.null(x$ss)) return(character(0))
  ss <- abs(x$ss)
  ss <- ss[names(ss) != "residual"]
  if (!is.null(x$samp_var)) ss <- ss / sqrt(mean(x$samp_var))
  sf <- rep(1, length(ss))
  if (!is.null(names(ss)) && !is.null(names(x$scale_factors))) {
    m <- x$scale_factors[names(ss)]
    ok <- is.finite(m) & m > 0
    sf[ok] <- m[ok]
  }
  names(ss)[is.finite(ss) & ss * sqrt(sf) < tol]
}

# Message of pglmm() and pglmm_compare() for a fit at the boundary
pglmm_boundary_message <- function(x) {
  if (!isTRUE(getOption("phyr.boundary.message", TRUE))) return(invisible(NULL))
  b <- pglmm_boundary_terms(x)
  if (length(b)) {
    message("boundary (singular) fit: the variance", if (length(b) > 1) "s", " of ",
            paste(b, collapse = ", "), if (length(b) > 1) " are" else " is",
            " (close to) zero; see ?pglmm_is_singular")
  }
  invisible(NULL)
}
