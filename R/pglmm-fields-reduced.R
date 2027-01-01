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
    new.component <- pmin(component, as.vector(tapply(of.node[j], factor(i, levels = seq_along(component)), min)))
    if (identical(new.component, component)) break
    component <- new.component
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
      cov.mat <- as.matrix(W %*% S)
      R <- chol((cov.mat + t(cov.mat)) / 2)
      cache$state <- list(C = cov.mat, S = S, Q = chol2inv(R), logdet = -2 * sum(log(diag(R))))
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
# the parameters of a model with nested terms of a mesh or few sites
# (pglmm_field_reducible()); NULL when there are none, or when it would not be faster than the setup of the meshes (setup;
# NULL: not checked), from the numbers of operations of their factorizations
# (e.g. with more sites than nodes), or would need too much memory
# (full: a function that gives the setup of the meshes, without its
# factorization)
pglmm_field_reduce <- function(terms, full, make.setup, cache = new.env(parent = emptyenv())) {
  if (!pglmm_field_reducible(terms)) return(NULL)
  # (the nested terms of a phylogeny without the mesh, e.g. sp__@site, are
  # pruned as in models without fields)
  pruned <- pglmm_prune_terms(terms)
  terms.reduced <- lapply(if (is.null(pruned)) terms else pruned, function(z) {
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
  # (few sites: always faster)
  if (pglmm_field_few_sites(terms)) full <- NULL
  # pruned temporal terms have a subset of the values of the whole terms, with
  # the same kind of sparse matrix: always faster
  if (all(vapply(terms.reduced[changed], function(z) isTRUE(z$pruned), TRUE))) full <- NULL
  if (sum(vapply(terms.reduced, function(z) if (is.null(z$field)) 0 else length(z$field$i), 1)) > 2e7) return(NULL)
  operations <- function(s) if (is.null(s$L)) s$qa^3 / 3 else sum(as.numeric(s$L@colcount)^2)
  # the setup of the meshes is not built unless it is needed to decide: for the
  # Kronecker products of a mesh and a tree (or a covariance matrix), whose
  # factorizations take 0.6 to 1 times n1^3 n2 operations (n1 nodes of the
  # mesh, n2 of the tree), a part of it is used (see below); with independent levels, the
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
      # (0.3 of it with trees of at least 20 nodes without many polytomies, i.e.
      # with at most 60% of tips: 0.5 or more in 28 simulated cases, against
      # 0.04 to 0.3 with few nodes or large polytomies)
      n.neighbors <- tabulate(c(other$i, other$j)[rep(other$i != other$j, 2)] + 1L, other$n)
      resolved <- other$n >= 20 && mean(n.neighbors <= 1) <= 0.6
      (if (resolved) 0.3 else 0.1) * as.numeric(z$field$factors[[which(is.mesh)]]$n)^3 * other$n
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
#
# With new.species = TRUE, the species of a phylogeny (cov_ranef, or that of the
# fit) that are not in the fit are known too: their rows are the weights of the
# species of the fit in their best linear unbiased predictions
# (pglmm_blup_new()), which are the same at each node of the other variable. var:
# the variances (relative to that of the term) to be added to those of the
# combinations of the values of the term: for the new species, their variances
# given those of the fit times the variance of the other variable, and for
# unknown rows, the variances of the products.
pglmm_field_term_rows <- function(object, z, newdata, new.species = FALSE, cov_ranef = NULL) {
  n <- nrow(newdata)
  if (!isTRUE(z$nested)) {
    rows <- pglmm_field_newdata_A(object, z, newdata)
    return(c(rows, list(var = as.numeric(!rows$known))))
  }
  phy <- pglmm_term_info(object, z$name)$phy
  rows <- lapply(1:2, function(v) {
    g <- z$group[v]
    level.labels <- z$col.labels[[v]]
    if (is.null(level.labels)) return(pglmm_field_newdata_A(object, list(group = g, name = z$name), newdata))
    value <- as.character(newdata[[g]])
    col.index <- match(value, level.labels)
    known <- !is.na(col.index)
    A <- Matrix::sparseMatrix(i = which(known), j = col.index[known], x = 1, dims = c(n, length(level.labels)))
    cond.var <- numeric(n)
    if (new.species && phy[v] && any(!known & !is.na(value))) {
      new.species.info <- pglmm_field_new_species(object, z, g, level.labels, unique(value[!known & !is.na(value)]), cov_ranef)
      at <- match(value, new.species.info$species)
      if (any(!is.na(at))) {
        rows.new <- which(!is.na(at))
        A[rows.new, ] <- new.species.info$A[at[rows.new], , drop = FALSE]
        cond.var[rows.new] <- new.species.info$var[at[rows.new]]
        known[rows.new] <- TRUE
      }
    }
    list(A = A, known = known, cond.var = cond.var)
  })
  known <- rows[[1]]$known & rows[[2]]$known
  # (the variances of the other variable, a mesh or the times: only for the rows
  # that need them)
  row.var <- as.numeric(!known)
  for (v in 1:2) {
    if (is.null(rows[[v]]$cond.var)) next
    other <- rows[[3 - v]]
    use.rows <- which(other$known & (!known | rows[[v]]$cond.var > 0))
    if (!length(use.rows)) next
    row.var[use.rows] <- pglmm_field_location_var(object, z, z$group[3 - v], other$A[use.rows, , drop = FALSE])
    if (any(known[use.rows])) row.var[use.rows] <- row.var[use.rows] * ifelse(known[use.rows], rows[[v]]$cond.var[use.rows], 1)
  }
  # (an unknown site or time: the variance of the species, which is not one for all of them
  # with a phylogeny that is not ultrametric)
  for (v in which(phy & !vapply(z$col.labels[1:2], is.null, TRUE))) {
    g <- z$group[v]
    use.rows <- which(!rows[[3 - v]]$known & !is.na(newdata[[g]]))
    if (!length(use.rows)) next
    cov.mat <- pglmm_predict_cov_new(object, cov_ranef, g)
    sp <- as.character(newdata[[g]][use.rows])
    in.C <- sp %in% rownames(cov.mat)
    row.var[use.rows[in.C]] <- diag(cov.mat)[sp[in.C]] * pglmm_new_level_scale(object, z$name, cov.mat, g, TRUE)
  }
  list(A = as(row_kronecker(rows[[1]]$A, rows[[2]]$A), "CsparseMatrix"), known = known, var = row.var)
}

# The new species (names) of the phylogenetic variable g of the nested term z
# that are in its phylogeny: their names (species), the weights of the species of
# the fit (rows of A, over labels, the tips and nodes of the fit) and their
# variances given these (var, on the scale of the fit)
pglmm_field_new_species <- function(object, z, g, labels, species, cov_ranef = NULL) {
  cov.mat <- pglmm_predict_cov_new(object, cov_ranef, g)
  tips <- stats::setNames(data.frame(labels), g)
  set <- pglmm_blup_sets(tips, g, TRUE, stats::setNames(data.frame(species), g), cov.mat)
  if (!length(set)) return(list(species = character(0)))
  set <- set[[1]] # (one site)
  given <- pglmm_blup_given(set, cov.mat)
  A <- matrix(0, length(set$new.species), length(labels))
  A[, set$idx[[1]]] <- t(given$w)
  cond.cov <- given$cov * pglmm_new_level_scale(object, z$name, cov.mat, g, TRUE)
  list(species = set$new.species, A = A, var = diag(cond.cov), cov = cond.cov)
}

# k draws (columns) of the part of the values of the nested term z at the rows of
# newdata that is independent of the species of the fit, for the new species of
# its phylogeny (zero for the other rows; relative to the standard deviation of the term):
# for each new species, a field over the mesh or the times, with the
# covariances of the new species given those of the fit. Its variances are var of
# pglmm_field_term_rows()
pglmm_field_draw_new_species <- function(object, z, newdata, cov_ranef, k) {
  out <- matrix(0, nrow(newdata), k)
  v <- which(pglmm_term_info(object, z$name)$phy & !vapply(z$col.labels, is.null, TRUE))[1]
  level.labels <- z$col.labels[[v]]
  value <- as.character(newdata[[z$group[v]]])
  new.species.info <- pglmm_field_new_species(object, z, z$group[v], level.labels,
                                              unique(value[!is.na(value) & !value %in% level.labels]), cov_ranef)
  g <- z$group[3 - v]
  location <- pglmm_field_newdata_A(object, list(group = g, name = z$name), newdata)
  at <- match(value, new.species.info$species)
  use.rows <- which(!is.na(at) & location$known)
  if (!length(use.rows)) return(out)
  spec <- pglmm_field_spec(object, g)
  field <- if (inherits(spec, "pglmm_mesh")) {
    pglmm_field_spde(spec)
  } else {
    pglmm_field_ar1(pglmm_ar1_nodes(spec, unique(stats::na.omit(as.character(object$data[[g]]))), g), spec$rho)
  }
  par.values <- if (length(field$par)) field$unnatural(object$spatial[[field$what]][[z$name]])
  m <- length(new.species.info$species)
  # (nodes x (draws x species), then the covariances of the species)
  W <- field$sample(par.values, k * m)
  root <- pglmm_cov_root(new.species.info$cov)
  for (s in unique(at[use.rows])) {
    rows <- use.rows[at[use.rows] == s]
    nodes <- matrix(matrix(W, ncol = m) %*% root[s, ], ncol = k)
    out[rows, ] <- as.matrix(location$A[rows, , drop = FALSE] %*% nodes)
  }
  out
}

# The scale of a covariance matrix C of the species of the phylogenetic variable
# g, relative to that of the fit: the scale factor of a nested term is its mean
# variance over the observations, that of other terms over the levels (levels)
pglmm_new_level_scale <- function(object, term_name, cov.mat, g, nested, levels = NULL) {
  scale.factor <- object$scale_factors[term_name]
  # (the observations of the fit, without the rows with missing values)
  keep <- if (nested) pglmm_kept_rows(object)
  sp <- as.character(if (!nested) levels else if (is.null(keep)) object$data[[g]] else object$data[[g]][keep])
  sp <- sp[sp %in% rownames(cov.mat)]
  if (is.null(scale.factor) || is.na(scale.factor) || !length(sp)) return(1)
  unname(scale.factor / mean(diag(cov.mat)[sp]))
}

# The variances of the values A v of the mesh g of the term z of a fit at its
# range (about one, the less so the shorter the range is for the mesh); one for
# the times of an AR1 process
pglmm_field_location_var <- function(object, z, g, A) {
  mesh <- object$cov_ranef[[g]]
  if (!inherits(mesh, "pglmm_mesh")) return(rep(1, nrow(A)))
  field <- pglmm_field_spde(mesh)
  if (length(field$par)) field$par[] <- field$unnatural(object$spatial$range[[z$name]])
  A.t <- Matrix::t(A)
  as.vector(Matrix::colSums(A.t * Matrix::solve(pglmm_field_Q(field), A.t)))
}

# Whether newdata has species that are not in the fit in a nested term with a
# mesh or an AR1 process (pglmm_field_term_rows(new.species = TRUE))
pglmm_field_has_new_species <- function(object, newdata) {
  any(vapply(object$sparse$terms, function(z) {
    if (is.null(z$A.levels) || !isTRUE(z$nested)) return(FALSE)
    any(vapply(1:2, function(v) {
      value <- as.character(newdata[[z$group[v]]])
      z$phy[v] && !is.null(z$col.labels[[v]]) && any(!is.na(value) & !value %in% z$col.labels[[v]])
    }, TRUE))
  }, TRUE))
}

# A warning for new sites of newdata (rows whose effects of the spatial term z
# are set to zero with allow.new.levels = TRUE) without their coordinates: e.g. a
# map of predictions without its spatial effects
pglmm_field_warn_no_location <- function(object, z, newdata) {
  for (g in z$group) {
    mesh <- object$cov_ranef[[g]]
    if (!inherits(mesh, "pglmm_mesh")) next
    new.sites <- !as.character(newdata[[g]]) %in% rownames(mesh$A)
    vars <- mesh$coord.vars
    has.location <- if (!is.null(vars) && all(vars %in% names(newdata))) stats::complete.cases(newdata[vars]) else FALSE
    no.location <- new.sites & !has.location
    if (any(no.location)) {
      phyr_warn("The effects of the spatial term '", z$name, "' are set to zero for ", sum(no.location),
                " row(s) of newdata at new sites without coordinates",
                if (!is.null(vars)) paste0(" (", paste(vars, collapse = ", "), ")"), ".")
    }
  }
  invisible(NULL)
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
