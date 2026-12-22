# Models with nested terms estimated with less random effects -----------------
#
# The nested terms of a mesh (pglmm_field_reduce()) or a phylogeny
# (pglmm_prune_terms()) have the values of all nodes, at each level of the
# other variable. The parameters are estimated without those that the data do
# not need, with the same likelihood, and the setup of the whole terms
# (pglmm_sparse_setup()), whose matrices can have millions of entries, is not
# needed for the fit. The fit keeps its parts only (pglmm_setup_parts()). The
# methods that need the likelihood, the marginal covariance matrix or the
# random effects of the data use the reduced terms again
# (pglmm_field_restore_reduced(), pglmm_likelihood_setup()), and
# pglmm_fit_setup() builds the setup of the whole terms for the others (the
# standard errors of predictions).

# How a model is estimated: reduced (setup and terms with reduced terms; NULL
# if none is), and if NULL, the setup of the terms. terms: from
# pglmm_sparse_terms(lazy = TRUE), complete in the result unless reduced.
# make.setup(terms, factor): the setup of the model for terms
pglmm_reduce <- function(terms, make.setup) {
  if (pglmm_field_reducible(terms)) {
    cache <- new.env(parent = emptyenv())
    completed <- NULL
    full <- function() {
      if (is.null(completed)) completed <<- pglmm_terms_complete(terms)
      make.setup(completed, factor = FALSE)
    }
    reduced <- pglmm_field_reduce(terms, full, make.setup, cache)
    if (!is.null(reduced)) return(list(reduced = reduced, setup = NULL, terms = terms))
    setup <- pglmm_field_not_reduced(full, cache)
    return(list(reduced = NULL, setup = setup, terms = completed))
  }
  pruned <- pglmm_prune_terms(terms)
  if (!is.null(pruned)) {
    pruned <- pglmm_terms_complete(pruned)
    return(list(reduced = list(setup = make.setup(pruned), terms = pruned), setup = NULL, terms = terms))
  }
  terms <- pglmm_terms_complete(terms)
  list(reduced = NULL, setup = make.setup(terms), terms = terms)
}

# The precision matrices (Kronecker products) of the nested terms that
# pglmm_sparse_terms(lazy = TRUE) leaves out
pglmm_terms_complete <- function(terms) {
  lapply(terms, function(z) {
    if (!is.null(z$Q)) return(z)
    if (!is.null(z$field)) {
      z$field <- pglmm_field_kron(z$field$factors[[2]], z$field$factors[[1]])
      z$Q <- pglmm_field_Q(z$field)
    } else {
      z$Q <- pglmm_kron_Q(z$kron.factors)
    }
    z
  })
}

# the precision matrix of a nested term from those of its two variables (the
# first one varies the fastest)
pglmm_kron_Q <- function(factors) {
  Matrix::forceSymmetric(as(Matrix::kronecker(factors[[2]], factors[[1]]), "CsparseMatrix"))
}

# The parts of the setup of a model with the terms terms (lazy ones), at the
# estimates of its fields (those of the reduced setup, with the same
# parameters): Z, the columns of the terms, and for each term its precision
# matrix, as its two factors for nested terms (parts)
pglmm_setup_parts <- function(X, terms, fields, weights = FALSE, prior.weights = NULL) {
  field.of <- vapply(fields, function(f) f$k, 1)
  parts <- lapply(seq_along(terms), function(k) {
    z <- terms[[k]]
    if (is.null(z$field)) {
      return(list(Q = z$Q, kron.factors = if (is.null(z$Q)) z$kron.factors, logdetQ = z$logdetQ, aux = z$aux))
    }
    par <- z$field$par
    par[] <- fields[[match(k, field.of)]]$field$par
    out <- list(logdetQ = z$field$logdet(z$field$factor(par)), aux = z$aux)
    if (identical(z$field$type, "kron")) {
      out$kron.factors <- lapply(z$field$factors, function(f) pglmm_field_Q(f, if (length(f$par)) par else f$par))
    } else {
      out$Q <- pglmm_field_Q(z$field, par)
    }
    out
  })
  Z <- do.call(cbind, lapply(terms, function(z) z$Z))
  term.of.col <- rep(seq_along(terms), vapply(terms, function(z) ncol(z$Z), 1L))
  q <- ncol(Z)
  q.aux <- sum(vapply(parts, function(z) sum(vapply(z$aux, function(a) ncol(a$C), 1L)), 1))
  list(n = nrow(X), p = ncol(X), q = q, qa = q + as.integer(q.aux), Z = Z, term.of.col = term.of.col,
       cols = split(seq_len(q), factor(term.of.col, levels = seq_along(terms))), prior.w = prior.weights,
       weights = weights, parts = parts)
}

# The setup of a fit (object$sparse$pre, without its factorization), built from
# its parts if the fit has only these
pglmm_fit_setup <- function(object) {
  setup <- object$sparse$pre
  if (is.null(setup$parts)) return(setup)
  terms <- lapply(seq_along(setup$parts), function(k) {
    z <- setup$parts[[k]]
    list(Z = setup$Z[, setup$cols[[k]], drop = FALSE], Q = if (is.null(z$Q)) pglmm_kron_Q(z$kron.factors) else z$Q,
         logdetQ = z$logdetQ, aux = z$aux)
  })
  Y <- if (!setup$weights) as.numeric(object$Y) - pglmm_offset(object)
  pglmm_sparse_setup(object$X, Y, terms, weights = setup$weights, prior.weights = setup$prior.w, factor = FALSE)
}

# A setup with the likelihood of a fit at its estimates: that of its reduced
# terms if it was estimated with these, or else that of the fit
pglmm_likelihood_setup <- function(object) {
  reduced <- if (!is.null(object$sparse$pre$parts)) pglmm_field_restore_reduced(object, start = "fit")
  if (is.null(reduced)) pglmm_fit_setup(object) else reduced$setup
}
