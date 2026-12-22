# Fields reduced to the sites ----
#
# The data depend on the values of a spatial field at the sites only, u = A w
# (w: the values at the nodes of the mesh; A: the rows of its projector matrix
# for the sites), with the covariance matrix A Q^-1 A'. The likelihood is thus
# the same with a field of these values, with the (dense) precision matrix
# (A Q^-1 A')^-1. For nested terms with a mesh (1|sp__@site__), whose random
# effects at all pairs of nodes of the mesh and of the phylogeny make most of
# the time of a fit (580 x 23 = 13340 for 12 species at 40 sites, instead of
# 40 x 23 = 920; their factorizations are 5 to 200 times faster with 40 to
# 150 sites), the parameters are estimated with the reduced fields
# (pglmm_field_reduce()); the fitted model is then that of the mesh, at the
# estimates. Several sites in the same triangles can have linearly dependent
# rows in A, and the covariance matrix is then singular: a basis W of the rows
# is used instead, A = T W (pglmm_mesh_basis()).

# A basis W of the rows of A (sites x nodes), and T with A = T W: for each
# connected component of sites and nodes (the corners of their triangles), the
# distinct rows of A when they are linearly independent, otherwise the nodes
pglmm_mesh_basis <- function(A) {
  A.entries <- as(as(as(A, "generalMatrix"), "CsparseMatrix"), "TsparseMatrix")
  nonzero <- A.entries@x != 0
  i <- A.entries@i[nonzero] + 1L
  j <- match(A.entries@j[nonzero] + 1L, nodes <- sort(unique(A.entries@j[nonzero] + 1L)))
  component <- seq_len(nrow(A)) # of each site: the smallest index of its sites
  repeat {
    of.node <- as.vector(tapply(component[i], factor(j, levels = seq_along(nodes)), min))
    new <- pmin(component, as.vector(tapply(of.node[j], factor(i, levels = seq_along(component)), min)))
    if (identical(new, component)) break
    component <- new
  }
  A <- as.matrix(A[, nodes, drop = FALSE])
  parts <- lapply(split(seq_along(component), component), function(sites) {
    cols <- which(colSums(A[sites, , drop = FALSE] != 0) > 0)
    A.part <- A[sites, cols, drop = FALSE]
    key <- apply(A.part, 1, paste, collapse = " ")
    basis <- A.part[!duplicated(key), , drop = FALSE]
    singular.values <- if (nrow(basis) <= length(cols)) svd(basis, nu = 0, nv = 0)$d else 0
    if (min(singular.values) > 1e-3 * max(singular.values)) {
      list(sites = sites, cols = cols, W = basis, T = diag(nrow(basis))[match(key, unique(key)), , drop = FALSE])
    } else {
      list(sites = sites, cols = cols, W = diag(length(cols)), T = A.part)
    }
  })
  sparse <- function(M) as(as(M, "generalMatrix"), "CsparseMatrix")
  W <- sparse(Matrix::bdiag(lapply(parts, `[[`, "W")))
  T <- sparse(Matrix::bdiag(lapply(parts, `[[`, "T")))
  # (the rows of T in the order of the sites, the columns of W in that of the nodes)
  cols <- unlist(lapply(parts, `[[`, "cols"))
  W <- as(W, "TsparseMatrix")
  W <- Matrix::sparseMatrix(i = W@i + 1L, j = nodes[cols[W@j + 1L]], x = W@x, dims = c(nrow(W), ncol(A.entries)))
  T <- T[order(unlist(lapply(parts, `[[`, "sites"))), , drop = FALSE]
  list(W = W, T = T)
}

# The field W w of the values w of a field with a sparse precision matrix Q
# (pglmm_field_spde()): its covariance matrix is C = W Q^-1 W', and with
# S = Q^-1 W', its precision matrix Qr = C^-1 has the derivatives
#   dQr = -Qr dC Qr = Qr S' dQ S Qr, d log|Qr| = -tr(Qr dC) = tr(Qr S' dQ S)
pglmm_field_reduced <- function(field, W) {
  r <- nrow(W)
  Wt <- Matrix::t(W)
  upper <- which(upper.tri(diag(r), diag = TRUE))
  # (the matrices for the last parameters: used by values(), dvalues(), ...)
  cache <- new.env(parent = emptyenv())
  at <- function(par) {
    if (!identical(cache$par, unname(par))) {
      cache$par <- NULL
      S <- as.matrix(Matrix::solve(field$factor(par), Wt, system = "A"))
      C <- as.matrix(W %*% S)
      R <- chol((C + t(C)) / 2)
      cache$state <- list(C = C, S = S, Q = chol2inv(R), logdet = -2 * sum(log(diag(R))))
      cache$dSS <- NULL
      cache$par <- unname(par)
    }
    cache$state
  }
  # S' dQ S (one parameter)
  dSS <- function(par) {
    state <- at(par)
    if (is.null(cache$dSS)) {
      cache$dSS <- crossprod(state$S, as.matrix(pglmm_field_matrix(field, field$dvalues(par)[, 1]) %*% state$S))
    }
    cache$dSS
  }
  out <- field[c("par", "lower", "upper", "fixed", "what", "natural", "unnatural", "k")]
  if (!is.null(field$share)) out$share <- field$share
  pglmm_field_pattern(c(out, list(
    type = "reduced", n = r, i = as.integer((upper - 1L) %% r), j = as.integer((upper - 1L) %/% r),
    values = function(par) at(par)$Q[upper],
    dvalues = function(par) {
      Q <- at(par)$Q
      matrix((Q %*% dSS(par) %*% Q)[upper], ncol = 1)
    },
    factor = function(par) at(par),
    logdet = function(state) state$logdet,
    dlogdet = function(par, state) if (length(par)) sum(state$Q * dSS(par)) else numeric(0),
    minus.dcov = dSS, # (-dC, for pglmm_field_pruned())
    # the covariances of the values A.new w (rows of A.new) with W w, and the
    # variances of A.new w, for pglmm_reduced_rows()
    new.cov = function(par, A.new) {
      At <- Matrix::t(A.new)
      list(cov = as.matrix(Matrix::crossprod(at(par)$S, At)),
           var = Matrix::colSums(At * Matrix::solve(field$factor(par), At, system = "A")))
    },
    # the values of all nodes of the mesh given those of W w (the columns of
    # U): their conditional means Q^-1 W' (W Q^-1 W')^-1 U
    expand = function(par, U) at(par)$S %*% (at(par)$Q %*% U)
  )))
}

# The reduced field of the mesh of tree.info (pglmm_mesh_tree_info()) for the
# sites (levels) of the data, with the rows T of the sites, computed once for
# all the terms of the mesh; NULL when the basis is as large as the mesh
pglmm_mesh_reduced <- function(tree.info, levels) {
  cache <- tree.info$reduced
  if (is.null(cache$computed)) {
    cache$computed <- TRUE
    basis <- pglmm_mesh_basis(tree.info$A[levels, , drop = FALSE])
    if (nrow(basis$W) < tree.info$field$n) {
      rownames(basis$T) <- levels
      cache$value <- list(field = pglmm_field_reduced(tree.info$field, basis$W), T = basis$T)
    }
  }
  cache$value
}

# The setup (pglmm_sparse_setup(), from the function make.setup of the terms)
# and the terms with the fields reduced to the sites, for the estimation of
# the parameters of a model with nested terms of a mesh; NULL when there are
# none, or when it would not be faster than the setup of the meshes (setup;
# NULL: not checked), from the numbers of operations of their factorizations
# (e.g. with more sites than nodes), or would need too much memory
# (full: a function that gives the setup of the meshes, without its
# factorization)
pglmm_field_reduce <- function(terms, full, make.setup, cache = new.env(parent = emptyenv())) {
  if (!pglmm_field_reducible(terms)) return(NULL)
  terms.reduced <- lapply(terms, function(z) {
    if (is.null(z$reduce)) return(z)
    parts <- z$reduce()
    if (is.null(parts)) return(NULL)
    z[names(parts)] <- parts
    z
  })
  if (any(vapply(terms.reduced, is.null, TRUE))) return(NULL)
  # (changed: terms with less values than those of terms)
  changed <- vapply(seq_along(terms), function(k) !is.null(terms[[k]]$reduce) && ncol(terms.reduced[[k]]$Z) < ncol(terms[[k]]$Z), TRUE)
  if (!any(changed)) return(NULL)
  # pruned temporal terms have a subset of the values of the whole terms, with
  # the same kind of sparse matrix: always faster
  if (all(vapply(terms.reduced[changed], function(z) isTRUE(z$pruned), TRUE))) full <- NULL
  if (sum(vapply(terms.reduced, function(z) if (is.null(z$field)) 0 else length(z$field$i), 1)) > 2e7) return(NULL)
  operations <- function(s) if (is.null(s$L)) s$qa^3 / 3 else sum(as.numeric(s$L@colcount)^2)
  # the setup of the meshes is not built unless it is needed to decide: for the
  # Kronecker products of a mesh and a tree (or a covariance matrix), whose
  # factorizations take 0.6 to 1 times n1^3 n2 operations (n1 nodes of the
  # mesh, n2 of the tree), a tenth of it is used; with independent levels, the
  # factorizations of the mesh of each level
  estimated <- 0
  if (!is.null(full)) {
    estimated <- sum(vapply(terms, function(z) {
      if (is.null(z$field) || !identical(z$field$type, "kron")) return(0)
      is.mesh <- vapply(z$field$factors, function(f) identical(f$type, "spde"), TRUE)
      if (sum(is.mesh) != 1) return(0)
      other <- z$field$factors[[which(!is.mesh)]]
      # (AR1 times: at least those of independent times)
      if (!any(other$i != other$j) || identical(other$type, "ar1")) {
        mesh <- z$field$factors[[which(is.mesh)]]
        L <- Matrix::Cholesky(pglmm_field_Q(mesh), perm = TRUE, LDL = FALSE, super = TRUE)
        return(other$n * sum(as.numeric(L@colcount)^2))
      }
      0.1 * as.numeric(z$field$factors[[which(is.mesh)]]$n)^3 * other$n
    }, 1))
  }
  # (kept in cache$setup, for the models that are not reduced)
  factorized <- function() {
    if (is.null(cache$setup)) cache$setup <- pglmm_sparse_with_L(full())
    cache$setup
  }
  if (!is.null(full)) {
    # (at least those of the dense blocks of each level of the other variable)
    blocks <- vapply(terms.reduced, function(z) {
      if (is.null(z$field) || !identical(z$field$type, "kron")) return(0)
      sizes <- vapply(z$field$factors, function(f) as.numeric(f$n), 1)
      reduced <- vapply(z$field$factors, function(f) identical(f$type, "reduced"), TRUE)
      # (AR1 times: each block with the next one)
      is.ar1 <- vapply(z$field$factors, function(f) identical(f$type, "ar1"), TRUE)
      prod(sizes[!reduced]) * sum(sizes[reduced]^3) / 3 * (if (any(is.ar1)) 7 else 1)
    }, 1)
    if (sum(blocks) > 0.5 * estimated) {
      estimated <- 0
      if (sum(blocks) > 0.5 * operations(factorized())) return(NULL)
    }
  }
  for (k in seq_along(terms.reduced)) {
    field <- terms.reduced[[k]]$field
    if (is.null(field) || !changed[k]) next
    logdetQ <- tryCatch(field$logdet(field$factor(field$par)), error = function(e) NULL)
    if (is.null(logdetQ)) return(NULL) # (a singular covariance matrix)
    terms.reduced[[k]]$Q <- pglmm_field_Q(field)
    terms.reduced[[k]]$logdetQ <- logdetQ
  }
  terms.reduced <- pglmm_terms_complete(terms.reduced)
  setup.reduced <- make.setup(terms.reduced)
  if (!is.null(full) && operations(setup.reduced) > 0.5 * estimated &&
      operations(setup.reduced) > 0.5 * operations(factorized())) {
    return(NULL)
  }
  list(setup = setup.reduced, terms = terms.reduced)
}

# The rows (over the columns of the term) of the rows of newdata for a
# spatial term z of a fit (object$sparse$terms): for non-nested terms, the
# rows of A of their sites (pglmm_field_newdata_A()); for nested terms, the
# row-wise Kronecker product of the rows of the two variables (the column of
# a level or tip, or the rows of A of a site). known: FALSE for rows with a
# site without location, a level not in the fit, or a missing value.
pglmm_field_term_rows <- function(object, z, newdata) {
  if (!isTRUE(z$nested)) return(pglmm_field_newdata_A(object, z, newdata))
  n <- nrow(newdata)
  rows <- lapply(1:2, function(v) {
    g <- z$group[v]
    labels <- z$col.labels[[v]]
    if (is.null(labels)) return(pglmm_field_newdata_A(object, list(group = g, name = z$name), newdata))
    col <- match(as.character(newdata[[g]]), labels)
    known <- !is.na(col)
    list(A = Matrix::sparseMatrix(i = which(known), j = col[known], x = 1, dims = c(n, length(labels))),
         known = known)
  })
  list(A = as(row_kronecker(rows[[1]]$A, rows[[2]]$A), "CsparseMatrix"), known = rows[[1]]$known & rows[[2]]$known)
}

# The message for rows of newdata whose effects of the spatial term z are
# unknown (miss): new sites without location, or levels not in the fit
pglmm_field_rows_msg <- function(object, z, newdata, miss) {
  specs <- lapply(z$group, function(g) object$cov_ranef[[g]])
  if (sum(vapply(specs, inherits, TRUE, "pglmm_field_spec")) > 1) {
    values <- do.call(paste, c(lapply(z$group, function(g) as.character(newdata[[g]][miss])), sep = ":"))
    return(paste0("newdata has combinations of ", paste(z$group, collapse = " and "), " of the space-time term '", z$name,
                  "' at a site that is not in its mesh, or at a time that is not in the fit or in pglmm_ar1(times = ): ",
                  paste(utils::head(unique(values), 5), collapse = ", "), if (length(unique(values)) > 5) ", ...",
                  ". Give the locations of new sites in newdata, and the times with pglmm_ar1(times = ) when fitting the ",
                  "model, or use allow.new.levels = TRUE to set these effects to zero."))
  }
  mesh.group <- z$group[vapply(z$group, function(g) inherits(object$cov_ranef[[g]], "pglmm_field_spec"), TRUE)][1]
  vars <- object$cov_ranef[[mesh.group]]$coord.vars
  values <- do.call(paste, c(lapply(z$group, function(g) as.character(newdata[[g]][miss])), sep = ":"))
  if (inherits(object$cov_ranef[[mesh.group]], "pglmm_ar1")) {
    if (length(z$group) > 1) {
      return(paste0("newdata has combinations of ", paste(z$group, collapse = " and "), " of the temporal term '", z$name,
                    "' with a level that is not in the fit, or a time that is not in the fit or in pglmm_ar1(times = ): ",
                    paste(utils::head(unique(values), 5), collapse = ", "), if (length(unique(values)) > 5) ", ...",
                    ". Give the times with pglmm_ar1(times = ) when fitting the model, or use allow.new.levels = TRUE to ",
                    "set these effects to zero."))
    }
    return(paste0("newdata has levels of the temporal term '", z$name, "' that are not in the fit or in the ",
                  "times of its pglmm_ar1(): ", paste(utils::head(unique(values), 5), collapse = ", "),
                  if (length(unique(values)) > 5) ", ...", ". Give their times with pglmm_ar1(times = ) when ",
                  "fitting the model, or use allow.new.levels = TRUE to set these effects to zero."))
  }
  paste0("newdata has ", if (length(z$group) > 1) paste0("combinations of ", paste(z$group, collapse = " and "))
         else "sites", " of the spatial term '", z$name, "' that are not in the fit or in its mesh: ",
         paste(utils::head(unique(values), 5), collapse = ", "), if (length(unique(values)) > 5) ", ...",
         ". Give the locations of new sites in newdata (columns ",
         if (is.null(vars)) "named as those of the coords of pglmm_mesh()" else paste(vars, collapse = ", "),
         "), or use allow.new.levels = TRUE to set these effects to zero.")
}
