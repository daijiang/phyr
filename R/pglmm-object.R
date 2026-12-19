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
