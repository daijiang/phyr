# The fitted model object of pglmm() and pglmm_compare() ----
#
# Each engine builds its list of results and passes it to new_communityPGLMM(),
# which sets the class and records the engine that fitted it, so that methods
# ask pglmm_engine() (or the predicates below) instead of inferring the engine
# from which fields happen to be present.
#
# Engines:
#   "bayes"           INLA (communityPGLMM.bayes())
#   "laplace"         Laplace approximation, sparse or dense (communityPGLMM.glmm.laplace())
#   "sparse_gaussian" sparse gaussian (communityPGLMM.gaussian.sparse())
#   "sparse_sv"       sparse gaussian with known sampling variances (communityPGLMM.gaussian.sparse.sv())
#   "sparse_pql"      sparse PQL (communityPGLMM.glmm.sparse())
#   "dense_gaussian"  dense gaussian (communityPGLMM.gaussian())
#   "dense_pql"       dense PQL (communityPGLMM.glmm())

pglmm_engines <- c("bayes", "laplace", "sparse_gaussian", "sparse_sv", "sparse_pql",
                   "dense_gaussian", "dense_pql")

new_communityPGLMM <- function(results, engine) {
  engine <- match.arg(engine, pglmm_engines)
  results$engine <- engine
  # the same form of the results for all engines: the variances of the nested
  # and non-nested terms as numeric(0) when there are none, and the standard
  # errors and covariance matrix of the fixed effects named as B
  for (k in c("s2n", "s2r")) if (is.null(results[[k]])) results[[k]] <- numeric(0)
  bn <- if (is.matrix(results$B)) rownames(results$B) else names(results$B)
  if (!is.null(bn)) {
    if (is.matrix(results$B.se) && nrow(results$B.se) == length(bn) && is.null(rownames(results$B.se))) {
      rownames(results$B.se) <- bn
    } else if (!is.matrix(results$B.se) && length(results$B.se) == length(bn) &&
               is.null(names(results$B.se))) {
      names(results$B.se) <- bn
    }
    if (is.matrix(results$B.cov) && nrow(results$B.cov) == length(bn) && is.null(dimnames(results$B.cov))) {
      dimnames(results$B.cov) <- list(bn, bn)
    }
  }
  class(results) <- c("communityPGLMM", "pglmm")
  results
}

# The engine of a fitted model (models saved by earlier versions of phyr have
# no engine field: inferred from their fields)
pglmm_engine <- function(x) {
  if (!is.null(x$engine)) return(x$engine)
  if (isTRUE(x$bayes)) return("bayes")
  if (identical(x$method, "Laplace")) return("laplace")
  if (!is.null(x$samp_var)) return("sparse_sv")
  gauss <- identical(x$family, "gaussian")
  if (!is.null(x$sparse)) return(if (gauss) "sparse_gaussian" else "sparse_pql")
  if (gauss) "dense_gaussian" else "dense_pql"
}

pglmm_is_bayes <- function(x) isTRUE(x$bayes)
pglmm_is_pql <- function(x) identical(x$method, "PQL")
pglmm_is_laplace <- function(x) identical(x$method, "Laplace")
# a zero-inflated model (a zero-inflated family, or a ziformula)
pglmm_is_zi <- function(x) pglmm_is_zi_family(x$family)
