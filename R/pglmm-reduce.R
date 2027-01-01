# Models with nested terms estimated with less random effects -----------------
#
# The nested terms of a mesh (pglmm_field_reduce()) or a phylogeny
# (pglmm_prune_terms()) have the values of all nodes, at each level of the
# other variable. The parameters are estimated without those that the data do
# not need, with the same likelihood, and the setup of the whole terms
# (pglmm_sparse_setup()), whose matrices can have millions of entries, is not
# needed for the fit. All fits keep the parts of the setup only
# (pglmm_setup_parts(), pglmm_sparse_keep()). For those with reduced terms, the
# methods that need the likelihood, the marginal covariance matrix, the random
# effects of the data or the standard errors of predictions use the reduced
# terms again (pglmm_field_restore_reduced(), pglmm_likelihood_setup(),
# pglmm_reduced_rows()); pglmm_fit_setup() builds the setup of the whole terms
# for the other fits, or if the reduced terms are not available.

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
    par.values <- z$field$par
    par.values[] <- fields[[match(k, field.of)]]$field$par
    out <- list(logdetQ = z$field$logdet(z$field$factor(par.values)), aux = z$aux)
    if (identical(z$field$type, "kron")) {
      out$kron.factors <- lapply(1:2, function(side) pglmm_field_Q(z$field$factors[[side]], par.values[z$field$par.of[[side]]]))
    } else {
      out$Q <- pglmm_field_Q(z$field, par.values)
    }
    out
  })
  Z <- do.call(cbind, lapply(terms, function(z) z$Z))
  term.of.col <- rep(seq_along(terms), vapply(terms, function(z) ncol(z$Z), 1L))
  n.latent <- ncol(Z)
  q.aux <- sum(vapply(parts, function(z) sum(vapply(z$aux, function(a) ncol(a$C), 1L)), 1))
  list(n = nrow(X), p = ncol(X), q = n.latent, qa = n.latent + as.integer(q.aux), Z = Z, term.of.col = term.of.col,
       cols = split(seq_len(n.latent), factor(term.of.col, levels = seq_along(terms))), prior.w = prior.weights,
       weights = weights, parts = parts)
}

# The setup of a fit (object$sparse$pre, without its factorization), built from
# its parts if the fit has only these
pglmm_fit_setup <- function(object) {
  setup <- object$sparse$pre
  if (is.null(setup$parts)) return(setup)
  term.list <- lapply(seq_along(setup$parts), function(k) {
    z <- setup$parts[[k]]
    list(Z = setup$Z[, setup$cols[[k]], drop = FALSE], Q = if (is.null(z$Q)) pglmm_kron_Q(z$kron.factors) else z$Q,
         logdetQ = z$logdetQ, aux = z$aux)
  })
  Y <- if (!setup$weights) as.numeric(object$Y) - pglmm_offset(object)
  out <- pglmm_sparse_setup(object$X, Y, term.list, weights = setup$weights, prior.weights = setup$prior.w, factor = FALSE)
  if (isTRUE(setup$dense)) {
    out$dense <- TRUE
    out$dense.idx <- pglmm_dense_index(out$M)
  }
  out
}

# What the profiles, refits and standard errors need of a fit: its setup, with the factorization, and
# its fields (NULL without spatial and temporal terms), whose parameters start from the estimates
# (start = "fit") or from the starting values of the fit ("default"). They are those of its reduced
# terms (is.reduced, with these terms in terms) if it was estimated with them, or else those of the
# fit. reduce = FALSE: always those of the fit; fields = FALSE: without the fields
pglmm_fit_restore <- function(object, start = c("default", "fit"), reduce = TRUE, fields = TRUE) {
  start <- match.arg(start)
  reduced <- if (reduce) pglmm_field_restore_reduced(object, start)
  setup <- if (is.null(reduced)) pglmm_sparse_with_L(pglmm_fit_setup(object)) else reduced$setup
  has.fields <- fields && length(object$sparse$fields) > 0
  if (has.fields) fields <- if (is.null(reduced)) pglmm_field_restore(object, setup, start) else reduced$fields
  list(setup = setup, fields = if (has.fields) fields, terms = reduced$terms, is.reduced = !is.null(reduced))
}

# A setup with the likelihood of a fit at its estimates: that of its reduced
# terms if it was estimated with these, or else that of the fit (without the factorization)
pglmm_likelihood_setup <- function(object) {
  reduced <- if (!is.null(object$sparse$pre$parts)) pglmm_field_restore_reduced(object, start = "fit")
  if (is.null(reduced)) pglmm_fit_setup(object) else reduced$setup
}

# New values of a spatial term with the reduced terms of a fit: the values A v
# (rows of A, over all the nodes of the term, each for one node of the other
# variable of nested terms) are K x + e, with x the values of the reduced term
# (its field, with the parameters of the fit) and e independent of x and of
# the data, of variance var (relative to that of the term). parts: those of the
# term in object$sparse$pre$parts. Returns K and var.
pglmm_reduced_rows <- function(field, parts, A) {
  n <- nrow(A)
  A.trip <- Matrix::summary(as(as(A, "generalMatrix"), "CsparseMatrix"))
  A.trip <- A.trip[A.trip$x != 0, ]
  row.var <- numeric(n)
  rows <- sort(unique(A.trip$i))
  # (terms that are not reduced have all their nodes)
  is.reduced <- field$type %in% c("reduced", "pruned") ||
    (identical(field$type, "kron") && any(vapply(field$factors, function(f) identical(f$type, "reduced"), TRUE)))
  if (!is.reduced) return(list(K = A, var = row.var))
  if (!length(rows)) {
    return(list(K = Matrix::sparseMatrix(i = integer(0), j = integer(0), x = numeric(0), dims = c(n, field$n)), var = row.var))
  }
  if (field$type == "reduced") {
    new.part <- field$new.cov(field$par, A[rows, , drop = FALSE])
    new.weights <- pglmm_field_Q(field) %*% new.part$cov
    row.var[rows] <- new.part$var - colSums(as.matrix(new.weights) * new.part$cov)
    n.values <- field$n
    node <- NULL
  } else {
    n1 <- nrow(parts$kron.factors[[1]])
    first <- (A.trip$j - 1L) %% n1 + 1L
    second <- (A.trip$j - 1L) %/% n1 + 1L
    mesh.first <- if (field$type == "pruned") field$mesh.first else identical(field$factors[[1]]$type, "reduced")
    mesh.node <- if (mesh.first) first else second
    other <- if (mesh.first) second else first
    node <- other[match(rows, A.trip$i)]
    stopifnot(other == node[match(A.trip$i, rows)])
    A.mesh <- Matrix::sparseMatrix(i = match(A.trip$i, rows), j = mesh.node, x = A.trip$x,
                                   dims = c(length(rows), nrow(parts$kron.factors[[if (mesh.first) 1 else 2]])))
    if (field$type == "pruned") {
      new.part <- field$new.cov(field$par, A.mesh)
      result <- field$weights(field$par, node, new.part$cov, new.part$var)
      row.var[rows] <- result$var
      # (repeated entries are summed)
      K <- Matrix::sparseMatrix(i = rows[result$row], j = result$col, x = result$x, dims = c(n, field$n))
      return(list(K = K, var = row.var))
    } else {
      mesh <- field$factors[[if (mesh.first) 1 else 2]]
      mesh$par <- field$par[field$par.of[[if (mesh.first) 1 else 2]]]
      new.part <- mesh$new.cov(mesh$par, A.mesh)
      new.weights <- pglmm_field_Q(mesh) %*% new.part$cov
      # the variances of the nodes of the other variable
      Q.other <- parts$kron.factors[[if (mesh.first) 2 else 1]]
      nodes <- unique(node)
      unit <- Matrix::sparseMatrix(i = nodes, j = seq_along(nodes), x = 1, dims = c(nrow(Q.other), length(nodes)))
      var.node <- Matrix::colSums(unit * Matrix::solve(Q.other, unit))[match(node, nodes)]
      row.var[rows] <- var.node * (new.part$var - colSums(as.matrix(new.weights) * new.part$cov))
      n.values <- field$n
    }
  }
  new.weights <- as.matrix(new.weights)
  at <- which(abs(new.weights) > 1e-10, arr.ind = TRUE)
  col.index <- at[, 1]
  if (!is.null(node)) {
    col.index <- if (mesh.first) (node[at[, 2]] - 1) * nrow(new.weights) + col.index else (col.index - 1) * field$factors[[1]]$n + node[at[, 2]]
  }
  list(K = Matrix::sparseMatrix(i = rows[at[, 2]], j = col.index, x = new.weights[at], dims = c(n, n.values)), var = pmax(row.var, 0))
}
