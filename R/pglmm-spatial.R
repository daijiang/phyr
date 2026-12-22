# Spatial random terms from a mesh (SPDE) ----
#
# A spatial term such as (1 | site__), with cov_ranef = list(site = mesh) and
# mesh = pglmm_mesh(...), is a Gaussian field with a Matern covariance
# (smoothness nu = 1) over the sites, approximated by the SPDE approach of
# Lindgren, Rue and Lindstrom (2011): the field is written on the nodes of a
# triangular mesh, u ~ N(0, s2 Q(kappa)^-1), and the value at a site is a
# linear combination of the values of the corners of its triangle (the rows of
# the projector matrix A of the sites). With the finite element matrices C
# (lumped, diagonal), G1 and G2 of the mesh (fmesher::fm_fem()),
#   Q(kappa) = (kappa^4 C + 2 kappa^2 G1 + G2) / (4 pi kappa^2),
# whose marginal variance is one (away from the boundary of the mesh), so that
# s2 is the variance of the field, and range = sqrt(8) / kappa (the distance
# at which the correlation is about 0.13).
#
# In the sparse code, the term is a term like 1|sp__ (see
# pglmm_sparse_terms()) with Z = A[site of each observation, ] and the
# precision matrix Q(kappa); the pattern of Q does not depend on kappa, so the
# symbolic factorization of M of pglmm_sparse_setup() is done once, and only
# the values of Q (and log|Q|) change with the range.
#
# Precision models with parameters ("fields") ----
#
# A field is the precision matrix of a random term that depends on parameters
# (the log range of a spatial field; later e.g. the correlation of an AR1
# model of time). It is a list with:
#   n: the number of rows of Q;
#   i, j: the entries of the upper triangle of the pattern of Q (0-based),
#     which is the same for all parameters;
#   par: the starting values of the parameters (named), with lower and upper
#     bounds, and fixed = TRUE when they are not estimated;
# and the functions
#   values(par): the values of Q on the pattern;
#   dvalues(par): their derivatives (a matrix with one column per parameter);
#   factor(par): what logdet() and dlogdet() need (e.g. the sparse Cholesky
#     factorization of Q, whose symbolic part is done once);
#   logdet(state), dlogdet(par, state): log|Q| and its derivatives, from
#     state = factor(par);
#   sample(par, nsim): nsim draws (columns) from N(0, Q^-1);
# and for the parameters (one element for each, see pglmm_field_pars()): the
# parameter reported (what: "range", "rho"), natural(par) and unnatural()
# between it and par, and k, with s = exp(k par) > 0 the scale of its profiles
# in confint() (as a standard deviation).
# The values of Q for par are put in place in the values of M of the setup of
# the sparse code (pglmm_field_update()). Fields of single variables:
# pglmm_field_spde() (a mesh) and pglmm_field_fixed() (a precision matrix
# without parameters, e.g. that of a phylogeny); nested terms such as
# 1|sp__@site__ have the Kronecker product of the fields of their two
# variables (pglmm_field_kron()), with the parameters of both: a space-time
# term 1|site__@year__, with a mesh and an AR1 field of time, has two.

# The precision matrix (symmetric, sparse) of field for the parameters par
pglmm_field_Q <- function(field, par = field$par) {
  pglmm_field_matrix(field, field$values(par))
}

# The symmetric sparse matrix with the values x on the pattern of field: from
# field$pattern (pglmm_field_pattern()) if any, as building it from its
# triplets takes longer than the products with it
pglmm_field_matrix <- function(field, x) {
  if (is.null(field$pattern)) {
    return(Matrix::sparseMatrix(i = field$i, j = field$j, x = x, dims = c(field$n, field$n), symmetric = TRUE,
                                index1 = FALSE))
  }
  out <- field$pattern$matrix
  out@x <- x[field$pattern$order]
  out
}

# dQ V for the derivative dQ of the precision matrix of field in its parameter
# l (at its parameters; dvalues: field$dvalues(field$par)) and a matrix V. For
# the Kronecker products of nested terms, (Q2 x Q1) vec(W) = vec(Q1 W Q2),
# with dQ for the factor that has the parameter: without the matrix of the
# product, which can have millions of entries.
pglmm_field_dQ_mult <- function(field, V, l = 1L, dvalues = NULL) {
  V <- as.matrix(V)
  if (!identical(field$type, "kron")) {
    if (is.null(dvalues)) dvalues <- field$dvalues(field$par)
    return(as.matrix(pglmm_field_matrix(field, dvalues[, l]) %*% V))
  }
  Q <- lapply(1:2, function(side) {
    z <- field$factors[[side]]
    par <- field$par[field$par.of[[side]]]
    l.side <- match(l, field$par.of[[side]]) # (the parameter l is that of one of the factors)
    pglmm_field_matrix(z, if (is.na(l.side)) z$values(par) else z$dvalues(par)[, l.side])
  })
  n1 <- field$factors[[1]]$n
  matrix(vapply(seq_len(ncol(V)), function(col) {
    as.vector(as.matrix(Q[[1]] %*% matrix(V[, col], n1)) %*% Q[[2]])
  }, numeric(field$n)), ncol = ncol(V))
}

# field with its pattern as a symmetric sparse matrix, and the order of its
# entries (i, j) in it
pglmm_field_pattern <- function(field) {
  field$pattern <- NULL
  positions <- pglmm_field_matrix(field, as.numeric(seq_along(field$i)))
  field$pattern <- list(matrix = positions, order = as.integer(positions@x))
  field
}

# The upper triangle (0-based i <= j) of a symmetric sparse matrix Q
pglmm_field_upper <- function(Q) {
  Q <- as(as(Matrix::forceSymmetric(as(Q, "CsparseMatrix"), "U"), "generalMatrix"), "TsparseMatrix")
  keep <- Q@i <= Q@j
  list(i = Q@i[keep], j = Q@j[keep], x = Q@x[keep])
}

# Draws (columns) from N(0, Q^-1) with a sparse Cholesky factorization of Q:
# Q = P' L L' P (Matrix convention), v = P' L'^-1 z
pglmm_sample_precision <- function(chol.Q, n, nsim) {
  z <- matrix(stats::rnorm(n * nsim), ncol = nsim)
  as.matrix(Matrix::solve(chol.Q, Matrix::solve(chol.Q, z, system = "Lt"), system = "Pt"))
}

# The Cholesky factorization of a field (Q for its parameters par), with the
# symbolic factorization done once, and the positions in it of the entries of
# its pattern (for its selected inverse, in dlogdet())
pglmm_field_cholesky <- function(field) {
  field <- pglmm_field_pattern(field)
  chol.Q <- Matrix::Cholesky(pglmm_field_Q(field), perm = TRUE, LDL = FALSE, super = TRUE)
  inv.pos <- pglmm_sparse_inv_pos(chol.Q, field$i, field$j)
  mult <- ifelse(field$i == field$j, 1, 2)
  field$factor <- function(par) Matrix::update(chol.Q, pglmm_field_Q(field, par))
  field$logdet <- function(state) as.numeric(Matrix::determinant(state, sqrt = FALSE)$modulus)
  # d log|Q| = tr(Q^-1 dQ), from the selected inverse of Q on its pattern
  field$dlogdet <- function(par, state) {
    if (!length(par)) return(numeric(0))
    Qinv <- if (!is.null(inv.pos) && methods::is(state, "dCHMsuper")) {
      sparse_inv_super_pos(state@super, state@pi, state@px, state@s, state@x, inv.pos)
    } else {
      pglmm_sparse_inv_at(state, field$i, field$j)
    }
    as.vector(crossprod(mult * Qinv, field$dvalues(par)))
  }
  field$sample <- function(par, nsim) pglmm_sample_precision(field$factor(par), field$n, nsim)
  field
}

# The SPDE field of a mesh of pglmm_mesh() (the starting value or fixed value
# of the range: mesh$range, or a fifth of the diameter of the sites): with the
# finite element matrices C, G1 and G2 of the mesh,
#   Q = (kappa^2 C + 2 G1 + G2 / kappa^2) / (4 pi), kappa^2 = 8 / range^2,
# a combination of three fixed components on one pattern; par = log(range),
# with d kappa^2 / d par = -2 kappa^2
pglmm_field_spde <- function(mesh) {
  fem <- mesh$fem
  pattern <- pglmm_field_upper(abs(fem$c0) + abs(fem$g1) + abs(fem$g2))
  i <- pattern$i
  j <- pattern$j
  at <- function(A) as(as(A, "generalMatrix"), "CsparseMatrix")[cbind(i + 1L, j + 1L)]
  comps <- cbind(at(fem$c0), at(fem$g1), at(fem$g2))
  kappa2 <- function(par) 8 / exp(2 * par[["log.range"]])
  range.init <- if (is.null(mesh$range)) mesh$diameter / 5 else mesh$range
  field <- list(
    type = "spde", n = nrow(fem$c0), i = i, j = j,
    values = function(par) as.vector(comps %*% (c(kappa2(par), 2, 1 / kappa2(par)) / (4 * pi))),
    dvalues = function(par) comps %*% matrix(c(-2 * kappa2(par), 0, 2 / kappa2(par)) / (4 * pi), ncol = 1),
    par = c(log.range = log(range.init)),
    lower = c(log.range = log(mesh$range.bounds[1])), upper = c(log.range = log(mesh$range.bounds[2])),
    fixed = !is.null(mesh$range),
    # the parameter reported (the range), and its profile scale s = exp(k par)
    what = "range", natural = function(par) exp(par[[1]]), unnatural = function(x) c(log.range = log(x)), k = 1,
    mesh = mesh # (for bayes = TRUE: the model of INLA, see pglmm_bayes_spde())
  )
  pglmm_field_cholesky(field)
}

# A field without parameters: the (fixed) precision matrix Q, e.g. that of a
# phylogeny or the identity, with its log determinant logdetQ, as a factor of
# the Kronecker products of nested terms
pglmm_field_fixed <- function(Q, logdetQ) {
  upper <- pglmm_field_upper(Q)
  n <- nrow(Q)
  values <- upper$x
  field <- list(
    type = "fixed", n = n, i = upper$i, j = upper$j, values = function(par) values,
    dvalues = function(par) matrix(0, length(values), 0), par = numeric(0), lower = numeric(0),
    upper = numeric(0), fixed = TRUE
  )
  chol.Q <- NULL # (for sample(), computed once if needed)
  field$factor <- function(par) NULL
  field$logdet <- function(state) logdetQ
  field$dlogdet <- function(par, state) numeric(0)
  field$sample <- function(par, nsim) {
    if (is.null(chol.Q)) chol.Q <<- Matrix::Cholesky(pglmm_field_Q(field), perm = TRUE, LDL = FALSE, super = FALSE)
    pglmm_sample_precision(chol.Q, n, nsim)
  }
  pglmm_field_pattern(field)
}

# The Kronecker product kronecker(Q2, Q1) of the fields f2 and f1 of the two
# variables of a nested term (the order of the columns of nested terms, see
# pglmm_sparse_term_nested()), with the parameters of both. Its upper triangle
# is (entries of the upper triangle of Q2 off the diagonal) x (all entries of
# Q1), and (the diagonal of Q2) x (the upper triangle of Q1); each of its
# values is the product of a value of Q2 and one of Q1, so only the positions
# of these two values (e2, e1) are kept: the values of the product are
# computed from those of the factors for each value of the parameters.
#   log|kronecker(Q2, Q1)| = n1 log|Q2| + n2 log|Q1|.
# Draws: v = vec(R1 E R2'), with R R' = Q^-1 of each factor and E standard
# normal (n1 x n2).
# (entries = FALSE: without the entries of the product, which can be millions,
# until pglmm_terms_complete())
pglmm_field_kron <- function(f2, f1, entries = TRUE) {
  if (length(intersect(names(f1$par), names(f2$par)))) {
    phyr_abort("Nested terms of two spatial variables (pglmm_mesh() for both) or of two temporal ones (pglmm_ar1() ",
               "for both) are not available; those of a spatial and a temporal variable are, e.g. (1 | site__@year__).")
  }
  n1 <- f1$n
  n2 <- f2$n
  i <- j <- e1 <- e2 <- NULL
  if (entries) {
    # all entries of Q1 (both triangles), as positions in its upper triangle
    off1 <- f1$i != f1$j
    full1 <- list(i = c(f1$i, f1$j[off1]), j = c(f1$j, f1$i[off1]), e = c(seq_along(f1$i), which(off1)))
    diag2 <- which(f2$i == f2$j)
    off2 <- which(f2$i != f2$j)
    diag1.upper <- seq_along(f1$i) # (the upper triangle of Q1)
    e2 <- c(rep(off2, each = length(full1$e)), rep(diag2, each = length(diag1.upper)))
    e1 <- c(rep(full1$e, times = length(off2)), rep(diag1.upper, times = length(diag2)))
    i1 <- c(rep(full1$i, times = length(off2)), rep(f1$i, times = length(diag2)))
    j1 <- c(rep(full1$j, times = length(off2)), rep(f1$j, times = length(diag2)))
    i <- f2$i[e2] * n1 + i1
    j <- f2$j[e2] * n1 + j1
    rm(i1, j1)
    e1 <- as.integer(e1)
    e2 <- as.integer(e2)
  }
  # the parameters of the first factor, then those of the second one (par.of:
  # their positions)
  par.of <- list(seq_along(f1$par), length(f1$par) + seq_along(f2$par))
  par1 <- function(par) par[par.of[[1]]]
  par2 <- function(par) par[par.of[[2]]]
  both <- function(what) c(pglmm_field_pars(f1)[[what]], pglmm_field_pars(f2)[[what]])
  field <- list(
    type = "kron", n = n1 * n2, i = if (entries) as.integer(i), j = if (entries) as.integer(j), factors = list(f1, f2),
    par.of = par.of,
    values = function(par) kron_values_cpp(f2$values(par2(par)), f1$values(par1(par)), e2, e1),
    dvalues = function(par) {
      d1 <- f1$dvalues(par1(par))
      d2 <- f2$dvalues(par2(par))
      out <- c(lapply(seq_len(ncol(d1)), function(l) kron_values_cpp(f2$values(par2(par)), d1[, l], e2, e1)),
               lapply(seq_len(ncol(d2)), function(l) kron_values_cpp(d2[, l], f1$values(par1(par)), e2, e1)))
      matrix(unlist(out), nrow = length(e1), ncol = length(out))
    },
    par = c(f1$par, f2$par), lower = c(f1$lower, f2$lower), upper = c(f1$upper, f2$upper),
    # (what is reported of each parameter, see pglmm_field_pars())
    what = both("what"), k = both("k"), share = both("share"), unit = both("unit"),
    lower.is.null = both("lower.is.null"), fixed.par = both("fixed"), fixed = f1$fixed && f2$fixed,
    natural = function(par) c(if (length(f1$par)) f1$natural(par1(par)), if (length(f2$par)) f2$natural(par2(par))),
    unnatural = function(x) c(if (length(f1$par)) f1$unnatural(par1(x)), if (length(f2$par)) f2$unnatural(par2(x))),
    factor = function(par) list(f1$factor(par1(par)), f2$factor(par2(par))),
    logdet = function(state) n1 * f2$logdet(state[[2]]) + n2 * f1$logdet(state[[1]]),
    dlogdet = function(par, state) c(n2 * f1$dlogdet(par1(par), state[[1]]), n1 * f2$dlogdet(par2(par), state[[2]]))
  )
  field$sample <- function(par, nsim) {
    # V = R1 E R2' (n1 x n2): R2 E' from n1 draws of the second factor, then R1 W
    chol.Q1 <- Matrix::Cholesky(pglmm_field_Q(f1, par1(par)), perm = TRUE, LDL = FALSE, super = FALSE)
    vapply(seq_len(nsim), function(s) {
      W <- t(f2$sample(par2(par), n1))
      as.vector(as.matrix(Matrix::solve(chol.Q1, Matrix::solve(chol.Q1, W, system = "Lt"), system = "Pt")))
    }, numeric(n1 * n2))
  }
  if (entries) pglmm_field_pattern(field) else field
}

# The description of each parameter of a field (or of one kept by a fit,
# pglmm_field_keep()), one element for each: name, what is reported (what),
# its scale k in the profiles, the key of the terms that share it (share; NA:
# not shared), the unit of the times (AR1), lower.is.null (see
# pglmm_field_par()) and whether it is fixed
pglmm_field_pars <- function(field) {
  n.par <- length(field$par)
  of <- function(x, default) if (is.null(x)) rep(default, n.par) else rep_len(x, n.par)
  list(name = names(field$par), what = of(field$what, "range"), k = of(field$k, 1), share = of(field$share, NA_character_),
       unit = of(field$unit, 1), lower.is.null = of(field$lower.is.null, FALSE),
       fixed = of(if (is.null(field$fixed.par)) isTRUE(field$fixed) else field$fixed.par, FALSE))
}

# Entries of M^-1 on the pattern of A (as pglmm_sparse_inv_ia()) and on the
# patterns of the Q of the fields, from one selected inverse when the
# positions in the factorization L are known (supernodal factorizations).
# Returns list(ia = those of A, fields = a list with those of each field).
pglmm_field_Minv <- function(L, setup, fields) {
  n.ia <- length(setup$ia)
  if (!is.null(setup$inv.pos) && methods::is(L, "dCHMsuper") &&
      all(vapply(fields, function(f) !is.null(f$inv.pos), TRUE))) {
    pos <- c(setup$inv.pos, unlist(lapply(fields, function(f) f$inv.pos)))
    values <- sparse_inv_super_pos(L@super, L@pi, L@px, L@s, L@x, pos)
    sizes <- vapply(fields, function(f) length(f$pos), 1L)
    ends <- n.ia + cumsum(sizes)
    return(list(ia = values[seq_len(n.ia)],
                fields = lapply(seq_along(fields), function(f) values[(ends[f] - sizes[f] + 1L):ends[f]])))
  }
  list(ia = pglmm_sparse_inv_ia(L, setup),
       fields = lapply(fields, function(f) pglmm_sparse_inv_at(L, setup$mi[f$pos], setup$mj[f$pos])))
}

# The fields of the terms of setup (pglmm_sparse_setup()): for each term k
# with a field, the positions of the entries of its precision matrix in the
# values of M (setup$qx), and log|Q| at the starting parameters. Returns a
# list (one element per term with a field, empty if none).
pglmm_field_terms <- function(setup, terms) {
  fields <- list()
  for (k in seq_along(terms)) {
    field <- terms[[k]]$field
    if (is.null(field)) next
    fields[[length(fields) + 1]] <- pglmm_field_entry(setup, k, names(terms)[k], field, terms[[k]]$logdetQ)
  }
  fields
}

# One element of pglmm_field_terms()
pglmm_field_entry <- function(setup, k, name, field, logdetQ) {
  q.aux <- setup$qa
  offset <- setup$cols[[k]][1] - 1L
  key.M <- setup$mi + as.numeric(setup$mj) * q.aux
  pos <- match((field$i + offset) + as.numeric(field$j + offset) * q.aux, key.M)
  if (anyNA(pos)) phyr_abort("internal error: the pattern of the spatial term ", name, " is not in that of M")
  list(k = k, name = name, field = field, pos = pos, logdetQ = logdetQ,
       # (positions in setup$L of the entries of M^-1 needed)
       inv.pos = if (!is.null(setup$L)) pglmm_sparse_inv_pos(setup$L, setup$mi[pos], setup$mj[pos]),
       # (2 for the entries off the diagonal, in sums over all entries)
       mult = ifelse(field$i == field$j, 1, 2))
}

# Shared parameters: those with the same key share (e.g. the range of the
# spatial terms of a mesh of pglmm_mesh(share_range = TRUE): the name of its
# grouping variable) are one parameter. For each field of fields
# (pglmm_field_terms()), the positions of its parameters among the estimated
# ones, in their order of appearance (NA: a fixed parameter)
pglmm_field_index <- function(fields) {
  key <- lapply(seq_along(fields), function(i) {
    pars <- pglmm_field_pars(fields[[i]]$field)
    ifelse(pars$fixed, NA, paste(ifelse(is.na(pars$share), paste("field", i), paste("share", pars$share)), pars$name))
  })
  estimated <- unique(unlist(key))
  estimated <- estimated[!is.na(estimated)]
  lapply(key, function(x) match(x, estimated))
}

# The number of estimated parameters of pglmm_field_index()
pglmm_field_n_par <- function(index) max(0L, unlist(index), na.rm = TRUE)

# The fields (positions) that have the estimated parameter p of
# pglmm_field_index(), and the name of its group: that of the term when one
# field has it, otherwise the key of the group (e.g. "site")
pglmm_field_members <- function(fields, index, p) {
  members <- which(vapply(index, function(x) p %in% x, TRUE))
  first <- members[1]
  at <- match(p, index[[first]])
  list(fields = members, at = at,
       name = if (length(members) > 1) pglmm_field_pars(fields[[first]]$field)$share[at] else fields[[first]]$name)
}

# The parameters of all the fields (fields: pglmm_field_terms()) that are
# estimated (once for those that several terms share, pglmm_field_index()),
# with their bounds, named term:parameter (or group:parameter for those that
# terms share)
pglmm_field_par <- function(fields) {
  index <- pglmm_field_index(fields)
  members <- lapply(seq_len(pglmm_field_n_par(index)), function(p) pglmm_field_members(fields, index, p))
  pick <- function(what) unlist(lapply(members, function(m) {
    field <- fields[[m$fields[1]]]$field
    stats::setNames(field[[what]][m$at], paste0(m$name, ":", names(field$par)[m$at]))
  }))
  # (lower.is.null: the lower bound is no autocorrelation, as rho_h = 1e-4
  # of an AR1 term that cannot be negative)
  null.lower <- unlist(lapply(members, function(m) pglmm_field_pars(fields[[m$fields[1]]]$field)$lower.is.null[m$at]))
  list(par = pick("par"), lower = pick("lower"), upper = pick("upper"), null.lower = null.lower)
}

# For each parameter of pglmm_field_par(), its position after n.before other
# parameters (par), and the positions of the variances of the terms that have
# it (vars: those of the terms, after var.before other parameters), with its
# bounds, for pglmm_optim_corners()
pglmm_field_vars <- function(fields, n.before, var.before = 0L) {
  index <- pglmm_field_index(fields)
  field.par <- pglmm_field_par(fields)
  lapply(seq_len(pglmm_field_n_par(index)), function(p) {
    list(par = n.before + p, bounds = c(field.par$lower[[p]], field.par$upper[[p]]),
         vars = var.before + vapply(fields[pglmm_field_members(fields, index, p)$fields], function(f) f$k, 1L))
  })
}

# For the changes of Q with the parameters of the fields (in the order of
# pglmm_field_par()), at the random effects v (all terms): the columns dQ v and
# Q^-1 dQ v, summed over the fields that share a parameter; NULL when they are
# not available (pglmm_field_direction())
pglmm_field_directions <- function(fields, setup, v) {
  index <- pglmm_field_index(fields)
  dQv <- Qi.dQv <- matrix(0, setup$q, pglmm_field_n_par(index))
  for (i in seq_along(fields)) {
    f <- fields[[i]]
    cols.k <- setup$cols[[f$k]]
    for (l in which(!is.na(index[[i]]))) {
      direction <- pglmm_field_direction(f, v[cols.k], l)
      if (is.null(direction)) return(NULL)
      dQv[cols.k, index[[i]][l]] <- direction$dQv
      Qi.dQv[cols.k, index[[i]][l]] <- direction$Qi.dQv
    }
  }
  list(dQv = dQv, Qi.dQv = Qi.dQv)
}

# The approximate information matrix H with its last n.field parameters, those
# of the fields, given an information of at least 0.1 (on the log scale of a
# range, or the atanh scale of a correlation): a field whose variances are at
# zero has none, and its parameter should then stay where it is
pglmm_field_info_floor <- function(H, n.field) {
  at.field <- nrow(H) - n.field + seq_len(n.field)
  H[cbind(at.field, at.field)] <- pmax(H[cbind(at.field, at.field)], 0.1)
  H
}

# The gradient over the parameters of pglmm_field_par() from those of each
# field with estimated parameters (grads: a list, one element per such field,
# in the order of fields, over all its parameters): the sums over the fields
# that share a parameter
pglmm_field_sum_groups <- function(fields, grads) {
  index <- pglmm_field_index(fields)
  out <- numeric(pglmm_field_n_par(index))
  free <- Filter(function(x) any(!is.na(x)), index)
  for (i in seq_along(free)) {
    on <- !is.na(free[[i]])
    out[free[[i]][on]] <- out[free[[i]][on]] + grads[[i]][on]
  }
  out
}

# setup with the values of Q (and log|Q|) of the fields for the parameters par
# (the estimated ones, in the order of pglmm_field_par(); NULL: those of the
# fields), and the fields with their parameters and the factorizations of their Q
pglmm_field_update <- function(setup, fields, par = NULL) {
  index <- pglmm_field_index(fields)
  for (f in seq_along(fields)) {
    field <- fields[[f]]$field
    free <- !is.na(index[[f]])
    if (!is.null(par)) field$par[free] <- par[index[[f]][free]]
    setup$qx[fields[[f]]$pos] <- field$values(field$par)
    state <- field$factor(field$par)
    logdetQ <- field$logdet(state)
    setup$logdetQ <- setup$logdetQ - fields[[f]]$logdetQ + logdetQ
    fields[[f]]$logdetQ <- logdetQ
    fields[[f]]$state <- state
    fields[[f]]$field <- field
  }
  list(setup = setup, fields = fields)
}

# Gradient of pglmm_sparse_LL() over the estimated parameters of the fields
# (in the order of pglmm_field_par()), from evaluation = pglmm_sparse_eval()
# with setup and fields of pglmm_field_update(). Only Q depends on them, so
# with dQ = d Q / d par (on the block of the term),
#   d log|V| = tr(M^-1 dQ) - d log|Q|,
# from the selected inverse of M (on the pattern of Q) and the field's own
# dlogdet(), and with U = M^-1 R (pglmm_sparse_eval()), dG = U' dQ U for
# G = [X Y]' V^-1 [X Y]; then as in pglmm_sparse_LL_grad().
pglmm_field_LL_grad <- function(setup, fields, evaluation, REML,
                                Minv.fields = pglmm_field_Minv(evaluation$L, setup, fields)$fields, s2 = NULL) {
  n <- setup$n
  p <- setup$p
  cols.X <- seq_len(p)
  col.Y <- p + 1L
  B <- evaluation$Bs
  XiVX.inv <- if (REML) solve(evaluation$XiVX)
  # (with s2: at the residual variance s2 instead of its estimate, as
  # pglmm_sparse_LL_grad())
  inv.s2 <- if (is.null(s2)) (if (REML) n - p else n) / evaluation$rss else 1 / s2
  # (the gradient of each estimated field, summed over the fields that share
  # their parameters)
  pglmm_field_sum_groups(fields, lapply(which(vapply(fields, function(f) !f$field$fixed, TRUE)), function(i.field) {
    f <- fields[[i.field]]
    field <- f$field
    dQ.values <- field$dvalues(field$par) # one column per parameter
    dlogdetQ <- field$dlogdet(field$par, f$state)
    tr.Minv.dQ <- as.vector(crossprod(f$mult * Minv.fields[[i.field]], dQ.values))
    U.k <- evaluation$U[setup$cols[[f$k]], , drop = FALSE]
    vapply(seq_len(ncol(dQ.values)), function(l) {
      dG <- crossprod(U.k, pglmm_field_dQ_mult(field, U.k, l, dQ.values))
      dG.X <- dG[cols.X, cols.X, drop = FALSE]
      d.rss <- dG[col.Y, col.Y] - 2 * sum(dG[col.Y, cols.X] * B) + sum(B * (dG.X %*% B))
      0.5 * (inv.s2 * d.rss + tr.Minv.dQ[l] - dlogdetQ[l] + if (REML) sum(XiVX.inv * dG.X) else 0)
    }, 1)
  }))
}

# Maximization of the profiled (restricted) likelihood of a gaussian model
# with fields over the variances (relative to the residual one, multiplied by
# their scale factors, as in pglmm_sparse_gaussian_optim()) and the parameters
# of the fields (e.g. the log range), jointly with nlminb() and the analytic
# gradient, with the restarts of pglmm_optim_corners(). With the
# derivative-free optimizers, the parameters of the fields are optimized in an
# outer loop (optimize() for one parameter, nlminb() otherwise), with the
# variances optimized for each value. Returns the result of
# pglmm_sparse_gaussian_optim() at the best parameters, with the setup and
# the fields for them.
pglmm_field_gaussian_optim <- function(setup, fields, scale.factors, pairs, REML, s2.init = NULL,
                                       reltol = 1e-10, maxit = 500, verbose = FALSE, optimizer = "nlminb",
                                       warn = TRUE) {
  field.par <- pglmm_field_par(fields)
  # setup and fields at the starting parameters (log|Q| of the setup is
  # updated from that of the fields, so they are kept together)
  updated <- pglmm_field_update(setup, fields)
  setup <- updated$setup
  fields <- updated$fields
  if (!length(field.par$par)) {
    result <- pglmm_sparse_gaussian_optim(setup, scale.factors, pairs, REML, s2.init, reltol, maxit, verbose, optimizer)
    return(c(result, list(setup = setup, fields = fields, field.par = numeric(0))))
  }
  result <- if (optimizer %in% c("nlminb", "lbfgs")) {
    pglmm_field_optim_joint(setup, fields, field.par, scale.factors, pairs, REML, s2.init, reltol, maxit, verbose)
  } else {
    pglmm_field_optim_profile(setup, fields, field.par, scale.factors, pairs, REML, s2.init, reltol, maxit,
                              verbose, optimizer)
  }
  names(result$field.par) <- names(field.par$par)
  if (warn) pglmm_field_warn_bound(result$field.par, field.par)
  result
}

# A warning for estimated parameters of fields (par) at their bounds (those of
# field.par, pglmm_field_par()): the range (or rho) is not well estimated by
# the data
pglmm_field_warn_bound <- function(par, field.par) {
  at.lower <- abs(par - field.par$lower) < 1e-3 & !(field.par$null.lower %in% TRUE)
  at.upper <- abs(par - field.par$upper) < 1e-3
  at.bound <- at.lower | at.upper
  if (!any(at.bound)) return(invisible())
  # (the names of the parameters reported: "range of site", "rho of 1|year__")
  name <- names(par)
  is.rho <- grepl(":atanh.rho$", name)
  label <- ifelse(is.rho, paste("rho of", sub(":atanh.rho$", "", name)), paste("range of", sub(":log.range$", "", name)))
  which.bound <- ifelse(at.lower, "lower", "upper")
  bad <- at.bound
  phyr_warn("The estimated ", paste0(label[bad], " is at its ", which.bound[bad], " bound", collapse = "; "),
            ": the data do not estimate it well. ",
            if (any(at.lower[bad] & !is.rho[bad])) {
              "A range at its lower bound is shorter than the mesh can represent: use a finer mesh (smaller max.edge), or an independent term. "
            },
            if (any(at.upper[bad] & !is.rho[bad])) {
              "A range at its upper bound makes the field nearly a plane over the sites (a fixed effect of the coordinates may do as well). "
            },
            "Fix it with ", if (any(!is.rho[bad])) "pglmm_mesh(range = )", if (any(!is.rho[bad]) && any(is.rho[bad])) " or ",
            if (any(is.rho[bad])) "pglmm_ar1(rho = )", ", or compare a few values by their log-likelihood.")
}

# The joint optimization of pglmm_field_gaussian_optim()
pglmm_field_optim_joint <- function(setup, fields, field.par, scale.factors, pairs, REML, s2.init, reltol, maxit,
                                    verbose) {
  n.terms <- length(scale.factors)
  var.idx <- seq_len(n.terms)
  var.init <- if (is.null(s2.init)) rep(1, n.terms) else pglmm_s2_init(s2.init, n.terms, resid = TRUE) * scale.factors
  cache <- new.env(parent = emptyenv())
  fn <- function(x) {
    theta <- sqrt(pmax(x[var.idx], 0) / scale.factors)
    cache$ev <- NULL # (frees the previous factorization before the next one)
    updated <- tryCatch(pglmm_field_update(setup, fields, x[-var.idx]), error = function(e) NULL)
    evaluation <- if (!is.null(updated)) tryCatch(pglmm_sparse_eval(theta, updated$setup), error = function(e) NULL)
    cache$x <- x
    cache$theta <- theta
    cache$updated <- updated
    cache$ev <- evaluation
    LL <- pglmm_sparse_LL_value(evaluation, if (is.null(updated)) setup else updated$setup, REML)
    if (verbose) show(c(LL = LL, theta = theta, exp(x[-var.idx])))
    LL
  }
  gradient <- function(x) {
    if (!identical(cache$x, x)) fn(x)
    if (is.null(cache$ev)) return(rep(NA_real_, length(x)))
    # (one selected inverse of M for the variances and the fields)
    Minv <- pglmm_field_Minv(cache$ev$L, cache$updated$setup, cache$updated$fields)
    grad.var <- pglmm_sparse_LL_grad(cache$theta, cache$updated$setup, cache$ev, REML, Minv.ia = Minv$ia) /
      (2 * cache$theta * scale.factors)
    grad <- c(grad.var, pglmm_field_LL_grad(cache$updated$setup, cache$updated$fields, cache$ev, REML,
                                            Minv.fields = Minv$fields))
    grad[!is.finite(grad)] <- NA
    grad
  }
  information <- function(x) {
    if (!identical(cache$x, x)) fn(x)
    if (is.null(cache$ev)) return(NULL)
    H <- pglmm_sparse_LL_info(cache$theta, cache$updated$setup, cache$ev, REML, cache$updated$fields)
    if (is.null(H)) return(NULL)
    pglmm_field_info_floor(H * tcrossprod(c(1 / (2 * cache$theta * scale.factors), rep(1, length(x) - n.terms))),
                           length(x) - n.terms)
  }
  ctrl <- list(rel.tol = reltol, eval.max = maxit, iter.max = maxit)
  lower <- c(rep(pglmm_var_lb, n.terms), field.par$lower)
  upper <- c(rep(Inf, n.terms), field.par$upper)
  run <- function(x, iter.max = maxit) {
    pglmm_laplace_optim(fn, pmin(pmax(x, lower), upper), lower, modifyList(ctrl, list(iter.max = iter.max)),
                        grad = gradient, upper = upper, info = information)
  }
  # (each evaluation factors M for the fields too: the variances at zero are
  # checked with screened starting values, see pglmm_optim_corners())
  corner.fit <- pglmm_optim_corners(run, c(var.init, field.par$par), pairs, var.idx = var.idx,
                                    zero.screen = function(x) fn(pmin(pmax(x, lower), upper)),
                                    field.vars = pglmm_field_vars(fields, n.terms))
  par <- corner.fit$par[-var.idx]
  updated <- pglmm_field_update(setup, fields, par)
  theta <- sqrt(pglmm_var_snap(corner.fit$par[var.idx]) / scale.factors)
  convcode <- corner.fit$convergence
  list(theta = theta, LL = pglmm_sparse_LL(theta, updated$setup, REML), convcode = convcode,
       conv.msg = if (convcode != 0) paste0("nlminb: ", corner.fit$message),
       n.eval = corner.fit$evaluations[["function"]], setup = updated$setup, fields = updated$fields,
       field.par = par)
}

# The covariance matrix of the fixed effects of a gaussian model with fields
# that comes from the uncertainty of the parameters psi (the standard deviations
# theta, relative to the residual one, and those of the fields, par), to be
# added to that given psi: J V J', with V the inverse of the Hessian of minus
# the (restricted) log-likelihood profiled over the residual variance, and
# J = d b / d psi, as the Laplace code (pglmm_laplace_reml_cov()), sdmTMB and
# glmmTMB: the standard errors given psi were up to 1.4% smaller than those of
# sdmTMB. Both are from central differences of the analytic gradient and of b.
# The parameters at zero or at their bounds are left out. NULL if the Hessian
# is not positive definite.
pglmm_field_bcov <- function(setup, fields, theta, par, scale.factors, REML) {
  n.terms <- length(theta)
  field.par <- pglmm_field_par(fields)
  unit <- 1 / sqrt(scale.factors)
  on <- theta * sqrt(scale.factors) > 1e-4
  used <- vapply(pglmm_field_vars(fields, 0L), function(f) any(on[f$vars]), TRUE)
  keep <- c(which(on), if (length(par)) {
    n.terms + which(par > field.par$lower + 1e-3 & par < field.par$upper - 1e-3 & used)
  })
  p <- setup$p
  if (!length(keep)) return(matrix(0, p, p))
  psi <- unname(c(theta, par))
  at <- function(x) {
    th <- x[seq_len(n.terms)]
    updated <- if (length(par)) pglmm_field_update(setup, fields, x[-seq_len(n.terms)]) else list(setup = setup, fields = fields)
    evaluation <- pglmm_sparse_eval(th, updated$setup)
    Minv <- pglmm_field_Minv(evaluation$L, updated$setup, updated$fields)
    g <- c(pglmm_sparse_LL_grad(th, updated$setup, evaluation, REML, Minv.ia = Minv$ia),
           if (length(par)) pglmm_field_LL_grad(updated$setup, updated$fields, evaluation, REML, Minv.fields = Minv$fields))
    list(g = g[keep], b = as.vector(evaluation$B))
  }
  h <- 1e-4 * pmax(abs(psi), c(unit, rep(1, length(par))))[keep]
  hess <- matrix(0, length(keep), length(keep))
  J <- matrix(0, p, length(keep))
  for (i in seq_along(keep)) {
    step <- replace(numeric(length(psi)), keep[i], h[i])
    side <- tryCatch(list(at(psi + step), at(psi - step)), error = function(e) NULL)
    if (is.null(side)) return(NULL)
    hess[, i] <- (side[[1]]$g - side[[2]]$g) / (2 * h[i])
    J[, i] <- (side[[1]]$b - side[[2]]$b) / (2 * h[i])
  }
  # (scaled, for its inversion)
  d <- 1 / sqrt(abs(diag(hess)))
  V <- tryCatch(solve((hess + t(hess)) / 2 * tcrossprod(d)) * tcrossprod(d), error = function(e) NULL)
  if (is.null(V) || any(!is.finite(V)) || any(diag(V) <= 0)) return(NULL)
  J %*% V %*% t(J)
}

# The profile optimization of pglmm_field_gaussian_optim() (derivative-free
# optimizers)
pglmm_field_optim_profile <- function(setup, fields, field.par, scale.factors, pairs, REML, s2.init, reltol, maxit,
                                      verbose, optimizer) {
  cache <- new.env(parent = emptyenv())
  cache$s2 <- s2.init
  cache$best <- Inf
  cache$n.eval <- 0
  profile <- function(par) {
    updated <- pglmm_field_update(setup, fields, par)
    result <- pglmm_sparse_gaussian_optim(updated$setup, scale.factors, pairs, REML, cache$s2, reltol, maxit,
                                          FALSE, optimizer)
    cache$n.eval <- cache$n.eval + result$n.eval
    if (is.finite(result$LL) && result$LL < 1e10) cache$s2 <- result$theta^2 # warm start
    if (result$LL < cache$best) {
      cache$best <- result$LL
      cache$result <- c(result, updated, list(field.par = par))
    }
    if (verbose) show(c(LL = result$LL, exp(par), theta = result$theta))
    result$LL
  }
  if (length(field.par$par) == 1) {
    stats::optimize(profile, c(field.par$lower, field.par$upper), tol = 1e-4)
  } else {
    stats::nlminb(field.par$par, profile, lower = field.par$lower, upper = field.par$upper,
                  control = list(rel.tol = 1e-8))
  }
  result <- cache$result
  result$n.eval <- cache$n.eval # (evaluations of the likelihood in all the inner optimizations)
  result
}

# The estimated (or fixed) parameters of the fields of a fit (spatial and
# temporal terms), by term: the ranges (range) and the AR1 correlations (rho),
# NULL if none, with the estimated parameters on the scale of the
# optimization (par: e.g. "1|site__:log.range")
pglmm_field_summary <- function(fields, par) {
  pars <- lapply(fields, function(f) pglmm_field_pars(f$field))
  of <- function(what, value) {
    has <- which(vapply(pars, function(z) what %in% z$what, TRUE))
    if (!length(has)) return(NULL)
    stats::setNames(unlist(lapply(has, function(i) unname(value(i))[match(what, pars[[i]]$what)])),
                    vapply(fields[has], function(f) f$name, ""))
  }
  natural <- function(i) fields[[i]]$field$natural(fields[[i]]$field$par)
  estimated <- function(i) !pars[[i]]$fixed
  # (the terms that share a parameter, by group, e.g. those of a mesh with
  # share_range = TRUE)
  index <- pglmm_field_index(fields)
  shared <- list()
  for (p in seq_len(pglmm_field_n_par(index))) {
    members <- pglmm_field_members(fields, index, p)
    if (length(members$fields) > 1) shared[[members$name]] <- vapply(fields[members$fields], function(f) f$name, "")
  }
  list(range = of("range", natural), rho = of("rho", natural), par = par,
       estimated = list(range = of("range", estimated), rho = of("rho", estimated)),
       shared = if (length(shared)) shared)
}

# Meshes for spatial terms ----

#' Mesh for a spatial random term of pglmm()
#'
#' Builds a triangular mesh over the locations of the sites, for a spatial
#' random term of [pglmm()] such as `(1 | site__)`, given as
#' `cov_ranef = list(site = pglmm_mesh(...))`. The term is then a Gaussian field
#' with a Matern covariance (smoothness 1) over space, whose variance and range
#' are estimated by `pglmm()` (with the sparse precision matrix of the SPDE
#' approach of Lindgren et al. 2011). Each site has one location. Gaussian
#' models (`sparse = TRUE`) and the other families fitted by the Laplace
#' approximation (`method = "Laplace"`, the default; e.g. poisson, binomial,
#' negative binomial) can use it, and the Bayesian fits of INLA (`bayes =
#' TRUE`, see below); not yet `method = "PQL"`, sampling variances
#' (`samp_var`), or repulsion in nested terms with the mesh. For the Laplace approximation, the standard errors of the fixed
#' effects include the uncertainty of the range (as that of the variances);
#' for gaussian models, they are those for the estimated variances and range
#' (as usual for linear mixed models).
#'
#' In the fitted model, `summary()` gives the range (the distance at which the
#' correlation of the field is about 0.13), `ranef()` the values of the field
#' at the sites (with `condVar = TRUE`, their conditional standard deviations),
#' and `confint()` a profile interval of the range (row `"1|site__:range"`)
#' with those of the variances. `predict()` and `simulate()` with `newdata`
#' give the field at new sites from their locations: the columns of the
#' formula of `coords` (or named as the columns of `coords`) in `newdata`, or
#' sites given to `pglmm_mesh()` without data. The non-spatial term of the
#' sites, `(1 | site)`, has no value at new sites: use `allow.new.levels = TRUE`
#' (its effect is then zero). Refits (e.g. [pglmm_boot_LRT()]) estimate the
#' range again.
#'
#' The mesh can also be one of the variables of a nested term: `(1 | sp@site__)`
#' gives each species its own spatial field (independent, with the same
#' variance and range), and `(1 | sp__@site__)` fields that are correlated
#' among species by their phylogeny (the covariance matrix is the Kronecker
#' product of those of the phylogeny and of the field; a tree for `site__` in
#' `cov_ranef` gives the same term with a phylogeny of the sites). With the
#' times of [pglmm_ar1()], `(1 | site__@year__)` is a field that changes over
#' time (a space-time term). By default
#' (`share_range = TRUE`, as in sdmTMB), all the spatial terms of the grouping
#' variable of the mesh in `cov_ranef` (e.g. `1|site__`, `1|sp@site__` and
#' `1|sp__@site__` with `cov_ranef = list(site = mesh)`) have the same range,
#' with their own variances: each species' field is then the sum of
#' independent parts with one spatial scale, and the likelihood ratio test of
#' a variance (e.g. that of `1|sp__@site__`, phylogenetic signal in the spatial
#' distributions of the species) adds no other parameter. In simulations (20
#' species, 50 sites) it rejected 6.5 to 7% of null data sets at the 5% level,
#' as the test of `1|sp__@site` without space; with a range of its own, which
#' exists only under the alternative, 12%. [pglmm_boot_LRT()] gives an exact
#' level. With `share_range = FALSE`, each spatial term has its own range. Slopes such as `(x | site__)` give a
#' spatially varying effect of `x`. The time to fit a nested term grows with
#' the number of species (or of nodes of the phylogeny) times the number of
#' nodes of the mesh: a coarser mesh (larger `max.edge`) makes it much faster.
#'
#' With `bayes = TRUE`, the spatial term is the SPDE model of INLA
#' (`INLA::inla.spde2.pcmatern()`, the same field), with penalized complexity
#' priors: for its standard deviation, that of the other random terms (see
#' `prior` in [pglmm()]), and for its range, `prior.range` (Fuglstad et al.
#' 2019). `summary()` and `confint()` then give the posterior mean (or
#' `marginal.summ`) of the range and its credible interval, and `ranef()`,
#' `predict()` (with new sites from their locations) and `simulate()` work as
#' for the other terms. Nested terms of a mesh and an independent variable
#' (`(1 | sp@site__)`, replicates of the field) are available, not yet those
#' of a mesh and a phylogeny (`(1 | sp__@site__)`). INLA cannot share one
#' range between terms: with `bayes = TRUE`, each spatial term has its own
#' range (with a message when `share_range = TRUE`). Spatial terms and
#' `sparse_method = "flow"` can be used together.
#'
#' @param coords The locations of the sites: a matrix or data frame with two
#'   numeric columns (e.g. x and y) and the names of the sites as row names; or
#'   a one-sided formula such as `~ x + y`, with `data` and `group`.
#' @param data,group With a formula as `coords`: the data (e.g. those of
#'   `pglmm()`) and the name of its column of the sites. Each site must have a
#'   single location.
#' @param mesh A mesh made with `fmesher::fm_mesh_2d()` (or `INLA::inla.mesh.2d()`)
#'   to use instead of the default one.
#' @param max.edge,cutoff,offset Arguments of `fmesher::fm_mesh_2d()` for the default
#'   mesh: the largest length of the edges of the triangles (inside the domain
#'   of the sites, and in its extension), the smallest distance between nodes,
#'   and the width of the extension. By default, `max.edge` is a fifteenth of the
#'   diameter of the sites (and in the extension, three times that or half the
#'   diameter, whichever is larger), `cutoff` a fifth of `max.edge`, and
#'   `offset` a tenth of the diameter and the whole diameter (the fine inner and
#'   the coarse outer extension, against the inflated variance of the field near
#'   the boundary of the mesh, which grows with the range). The mesh should have
#'   edges shorter than about a fifth of the range, and the extension should be
#'   at least as wide as the range. The time of the fits grows quickly with the number of nodes,
#'   above all with nested terms (e.g. `(1 | sp__@site__)`, one field per node of
#'   the phylogeny): a coarser mesh is much faster, as long as its edges stay
#'   short relative to the estimated range. The default mesh does not depend on the
#'   origin and the units of the coordinates, but fits with different meshes are
#'   different approximations of the same model, whose log-likelihoods can differ by a
#'   few tenths: give the same `pglmm_mesh()` object to models to compare.
#' @param range A fixed range of the field (the distance at which the
#'   correlation is about 0.13), not estimated; `NULL` (default): estimated.
#' @param prior.range For `bayes = TRUE`: the penalized complexity prior of the
#'   range, `c(r0, p)` with P(range < r0) = p (Fuglstad et al. 2019), which
#'   shrinks the field towards a large range (a smooth field); `NULL`
#'   (default): `r0` a twentieth of the diameter of the sites and `p = 0.05`,
#'   a weak prior.
#' @param share_range If `TRUE` (default), the spatial terms of the grouping
#'   variable of the mesh (e.g. `1|site__` and `1|sp@site__`) have one range,
#'   estimated with their variances; if `FALSE`, each term has its own range.
#'   (Terms of two grouping variables have their own ranges, even with the
#'   same mesh.)
#' @return An object of class `pglmm_mesh`.
#' @examples
#' \donttest{
#' if (requireNamespace("fmesher", quietly = TRUE)) {
#'   set.seed(1)
#'   xy <- data.frame(site = paste0("s", 1:60), X = runif(60, 0, 10), Y = runif(60, 0, 10))
#'   d <- merge(expand.grid(sp = paste0("sp", 1:5), site = xy$site), xy)
#'   d$x <- rnorm(nrow(d))
#'   d$y <- 0.5 * d$x + sin(d$X / 2) + rnorm(5)[as.integer(factor(d$sp))] + rnorm(nrow(d))
#'   mesh <- pglmm_mesh(~ X + Y, data = d, group = "site")
#'   fit <- pglmm(y ~ x + (1 | sp) + (1 | site__), data = d, cov_ranef = list(site = mesh))
#'   print(summary(fit))
#'   print(head(ranef(fit)[["1|site__"]]))
#'   # a new site, from its location
#'   predict(fit, newdata = data.frame(sp = "sp1", site = "new", X = 5, Y = 5, x = 0),
#'           allow.new.levels = TRUE)
#' }
#' }
#' @references Lindgren F, Rue H, Lindstrom J (2011). An explicit link between
#'   Gaussian fields and Gaussian Markov random fields: the stochastic partial
#'   differential equation approach. Journal of the Royal Statistical Society B
#'   73: 423-498.
#'
#'   Fuglstad GA, Simpson D, Lindgren F, Rue H (2019). Constructing priors that
#'   penalize the complexity of Gaussian random fields. Journal of the American
#'   Statistical Association 114: 445-452.
#' @export
pglmm_mesh <- function(coords, data = NULL, group = NULL, mesh = NULL, max.edge = NULL, cutoff = NULL,
                       offset = NULL, range = NULL, prior.range = NULL, share_range = TRUE) {
  pglmm_need_pkgs("fmesher", "pglmm_mesh")
  if (!isTRUE(share_range) && !isFALSE(share_range)) phyr_abort("share_range should be TRUE or FALSE.")
  coord.vars <- if (inherits(coords, "formula")) all.vars(coords) else colnames(coords)
  coords <- pglmm_mesh_coords(coords, data, group)
  diameter <- sqrt(sum(apply(coords, 2, function(x) diff(range(x)))^2))
  if (!is.finite(diameter) || diameter <= 0) phyr_abort("The sites should have at least two different locations.")
  if (is.null(mesh)) {
    if (is.null(max.edge)) max.edge <- diameter / 15
    # (coarse triangles in the outer extension: few nodes for a wide one)
    if (length(max.edge) == 1) max.edge <- c(max.edge, max(3 * max.edge, diameter / 2))
    if (is.null(cutoff)) cutoff <- max.edge[1] / 5
    # the extension: fine triangles over a tenth of the diameter, then coarse
    # ones (edges of half the diameter) to a whole diameter. Near the boundary
    # of the mesh the variance of the field is inflated, the more so the
    # longer its range: at the sites, with a range of one diameter, by about
    # 1% with this extension, against 50% with c(diameter / 10, diameter / 4)
    # and edges of three times max.edge outside; for 8% more nodes (a nested
    # term (1 | sp__@site__) of 30 species at 100 sites: 22% more time, 15%
    # per evaluation and 9% more evaluations)
    if (is.null(offset)) offset <- c(diameter / 10, diameter)
    mesh <- pglmm_mesh_2d(coords, diameter, max.edge, cutoff, offset)
  }
  if (!is.null(range) && (!is.numeric(range) || length(range) != 1 || !is.finite(range) || range <= 0)) {
    phyr_abort("range should be a positive number (or NULL, to estimate it).")
  }
  if (is.null(prior.range)) prior.range <- c(diameter / 20, 0.05)
  if (!is.numeric(prior.range) || length(prior.range) != 2 || !all(is.finite(prior.range)) ||
      prior.range[1] <= 0 || prior.range[2] <= 0 || prior.range[2] >= 1) {
    phyr_abort("prior.range should be c(r0, p): a positive range r0 and a probability p (0 < p < 1) ",
               "with P(range < r0) = p.")
  }
  fem <- fmesher::fm_fem(mesh, order = 2)
  fem <- lapply(fem[c("c0", "g1", "g2")], function(x) as(as(x, "generalMatrix"), "CsparseMatrix"))
  A <- pglmm_mesh_A(mesh, coords)
  if (any(Matrix::rowSums(A) < 1 - 1e-8)) phyr_abort("Some sites are outside the mesh.")
  rownames(A) <- rownames(coords)
  # bounds of the range: twice the median length of the edges between the
  # nodes of the sites (shorter ranges than that are not represented by the
  # mesh: the variance of the field at the sites becomes uneven, and the term
  # an uneven independent one), and three times the diameter of the sites
  # (the field is then nearly a plane over the sites)
  tv <- mesh$graph$tv
  loc <- mesh$loc[, 1:2, drop = FALSE]
  edges <- rbind(tv[, 1:2], tv[, 2:3], tv[, c(3, 1)])
  # (fmesher stores rounding-sized weights, about 1e-16, next to the weight
  # 1 of a site at a node: they are not nodes of the site. They stay in A:
  # dropping them makes the factor of M sparser, but its supernodes narrower
  # and the selected inverse slower, 0.89 s instead of 0.50 s for 30 species
  # at 100 sites with (1 | sp__@site__))
  site.nodes <- which(Matrix::colSums(A > 1e-10) > 0)
  inner <- edges[, 1] %in% site.nodes & edges[, 2] %in% site.nodes
  if (sum(inner) >= 3) edges <- edges[inner, , drop = FALSE]
  edge.len <- sqrt(rowSums((loc[edges[, 1], , drop = FALSE] - loc[edges[, 2], , drop = FALSE])^2))
  structure(list(mesh = mesh, coords = coords, coord.vars = coord.vars, fem = fem, A = A, range = range,
                 diameter = diameter, prior.range = prior.range, share_range = share_range,
                 range.bounds = c(2 * stats::median(edge.len), 3 * diameter), n.nodes = nrow(fem$c0)),
            class = c("pglmm_mesh", "pglmm_field_spec"))
}

# The mesh of fmesher::fm_mesh_2d() for the coordinates of the sites. The
# triangulation depends on the origin and the units of the coordinates (its
# nodes, and the log-likelihood by up to 0.8 units with a short range), so it is
# made for the coordinates from their minimum in units of the diameter of the
# sites, rounded against the rounding errors of the shift, and its nodes are
# then put back in the units of the coordinates.
pglmm_mesh_2d <- function(coords, diameter, max.edge, cutoff, offset) {
  origin <- apply(coords, 2, min)
  std <- round(sweep(coords, 2, origin) / diameter, 9)
  # (fmesher: negative offsets are relative to the diameter)
  offset <- ifelse(offset > 0, offset / diameter, offset)
  mesh <- fmesher::fm_mesh_2d(loc = std, max.edge = round(max.edge / diameter, 9),
                              cutoff = round(cutoff / diameter, 9), offset = round(offset, 9))
  to.units <- function(loc) {
    if (is.null(loc)) return(NULL)
    for (j in 1:2) loc[, j] <- loc[, j] * diameter + origin[[j]]
    loc
  }
  # (the nodes at sites: exactly at their coordinates, not rounded ones)
  node <- mesh$idx$loc
  at.node <- which(!is.na(node) & !duplicated(node))
  at.node <- at.node[rowSums(abs(mesh$loc[node[at.node], 1:2, drop = FALSE] - std[at.node, , drop = FALSE])) < 1e-10]
  mesh$loc <- to.units(mesh$loc)
  mesh$loc[node[at.node], 1:2] <- coords[at.node, ]
  for (k in names(mesh$segm)) if (!is.null(mesh$segm[[k]]$loc)) mesh$segm[[k]]$loc <- to.units(mesh$segm[[k]]$loc)
  mesh
}

# The matrix A of the values of the basis functions of a mesh at locations
# (rows; a matrix of coordinates). fmesher finds the triangle of a location
# with absolute tolerances (with coordinates over 0.01 units, it found none),
# so the mesh and the locations are given in units of the width of the mesh.
pglmm_mesh_A <- function(mesh, loc) {
  loc <- as.matrix(loc)
  if (identical(mesh$manifold, "R2")) {
    origin <- apply(mesh$loc[, 1:2, drop = FALSE], 2, min)
    width <- max(sweep(mesh$loc[, 1:2, drop = FALSE], 2, origin))
    to.std <- function(xy) {
      for (j in 1:2) xy[, j] <- (xy[, j] - origin[[j]]) / width
      xy
    }
    mesh$loc <- to.std(mesh$loc)
    loc <- to.std(loc)
  }
  as(as(fmesher::fm_basis(mesh, loc = loc), "generalMatrix"), "CsparseMatrix")
}

# The locations of the sites for pglmm_mesh(): a matrix with two columns and
# the sites as row names
pglmm_mesh_coords <- function(coords, data, group) {
  if (inherits(coords, "formula")) {
    if (is.null(data) || is.null(group)) phyr_abort("With a formula as coords, give data and group.")
    vars <- all.vars(coords)
    if (length(vars) != 2) phyr_abort("coords should name two columns, e.g. ~ x + y.")
    if (!all(c(vars, group) %in% names(data))) {
      phyr_abort("data has no column ", paste(setdiff(c(vars, group), names(data)), collapse = ", "), ".")
    }
    site <- as.character(data[[group]])
    xy <- as.matrix(data[vars])
    first <- !duplicated(site)
    coords <- xy[first, , drop = FALSE]
    rownames(coords) <- site[first]
    moved <- rowSums(abs(xy - coords[site, , drop = FALSE])) > 0
    if (any(moved, na.rm = TRUE)) {
      phyr_abort("Some sites have more than one location (e.g. ", site[which(moved)[1]], "): each site ",
                 "should have a single location.")
    }
  }
  coords <- as.matrix(coords)
  if (ncol(coords) != 2 || !is.numeric(coords)) phyr_abort("coords should have two numeric columns.")
  if (is.null(rownames(coords)) || anyDuplicated(rownames(coords))) {
    phyr_abort("coords should have the (unique) names of the sites as row names.")
  }
  if (anyNA(coords)) phyr_abort("coords has missing values.")
  coords
}

#' @export
print.pglmm_mesh <- function(x, ...) {
  cat("Mesh of ", nrow(x$coords), " sites with ", x$n.nodes, " nodes; range ",
      if (is.null(x$range)) "estimated" else paste("fixed at", format(x$range)),
      if (is.null(x$range)) (if (isFALSE(x$share_range)) " (one per term)" else " (shared by its terms)"), "\n", sep = "")
  invisible(x)
}

#' @export
plot.pglmm_mesh <- function(x, ...) {
  plot(x$mesh, ...)
  graphics::points(x$coords, col = "red", pch = 19, cex = 0.5)
  invisible(x)
}

# The precision of a mesh of cov_ranef for the levels (sites) of a grouping
# variable, in the format of pglmm_sparse_tree() (tree.info), with the field
# and the rows of the projector matrix A for the levels
pglmm_mesh_tree_info <- function(mesh, group.name, levels) {
  miss <- setdiff(levels, rownames(mesh$A))
  if (length(miss)) pglmm_stop_missing_levels(group.name, levels, rownames(mesh$A), what = "mesh")
  field <- pglmm_field_spde(mesh)
  # (share_range: the spatial terms of the mesh share one range, see
  # pglmm_field_index())
  if (isTRUE(mesh$share_range)) field$share <- group.name
  list(Q = pglmm_field_Q(field), logdetQ = field$logdet(field$factor(field$par)), field = field, A = mesh$A, tip.label = rownames(mesh$A),
       node.label = paste0("node", seq_len(field$n)), tip.var = rep(1, nrow(mesh$A)), mean.diag = 1,
       tree = mesh, is.field = TRUE, reduced = new.env(parent = emptyenv()))
}

# Error for a spatial or temporal term (grouping variable g) in a model that
# is not fitted yet (what: e.g. "nested terms")
pglmm_field_stop_term <- function(g, what) {
  phyr_abort("The spatial or temporal term of ", g, " (pglmm_mesh() or pglmm_ar1() in cov_ranef) cannot be ",
             "used in ", what, " yet.")
}

# Error for a mesh in cov_ranef with a model that is not fitted with it yet:
# only the sparse code (gaussian models, and bayes = TRUE) and the other
# families with the Laplace approximation (no known sampling variances, no
# random.effects lists)
pglmm_field_check_model <- function(cov_ranef, family, bayes, sparse, has.sv, prep_re, laplace = FALSE) {
  if (!any(vapply(cov_ranef, inherits, TRUE, "pglmm_field_spec"))) return(invisible(TRUE))
  what <- "Spatial and temporal terms (pglmm_mesh() or pglmm_ar1() in cov_ranef)"
  if ((family == "gaussian" || bayes) && !isTRUE(sparse)) phyr_abort(what, " need sparse = TRUE.")
  if (has.sv || !prep_re) {
    phyr_abort(what, " are not available with sampling variances (samp_var) or random.effects lists yet.")
  }
  if (family != "gaussian" && !bayes && !laplace) {
    phyr_abort(what, " need method = \"Laplace\" for families other than gaussian.")
  }
  invisible(TRUE)
}

# Laplace fits ----

# lap of pglmm_laplace_prep() and the fields (pglmm_field_terms()) for the
# parameters par of the fields (the estimated ones, in the order of
# pglmm_field_par(); NULL: those of the fields): the values of Q and log|Q|
# of the setup (lap$pre), and the products with Q (lap$Qmult)
pglmm_laplace_fields <- function(lap, fields, par = NULL) {
  updated <- pglmm_field_update(lap$pre, fields, par)
  lap$pre <- updated$setup
  lap$Qmult <- pglmm_laplace_qmult(updated$setup)
  lap$field.par <- unname(pglmm_field_par(updated$fields)$par) # (for pglmm_laplace_start())
  list(lap = lap, fields = updated$fields)
}

# Values of spatial fields at sites ----

# The estimates (and with condVar, the conditional standard deviations) of a
# spatial term z of a fit (sp: object$sparse, setup: its setup, offset: the
# position of the first column of the term in u, evaluation:
# pglmm_sparse_eval() at the fit when condVar) at the sites of the data: the
# values of the sites are A u_nodes (A: the rows of the projector matrix of the
# sites, z$A.levels), with variances theta^2 s2 A M^-1 A' (diagonal, from the
# selected inverse: the nodes of each row of A are those of a triangle of
# the mesh, and thus on the pattern of M).
pglmm_field_cond_modes <- function(z, sp, setup, offset, evaluation, condVar, object) {
  A <- z$A.levels
  n.nodes <- ncol(A)
  if (isTRUE(z$nested)) {
    d <- z$labels # (the combinations of levels in the data)
  } else {
    d <- data.frame(rownames(A), stringsAsFactors = FALSE)
    names(d) <- z$group
  }
  d$estimate <- as.vector(A %*% sp$u[offset + seq_len(n.nodes)])
  if (condVar) {
    s2 <- if (object$family != "gaussian") 1 else pglmm_gaussian_scale(object)
    k <- setup$term.of.col[offset + 1L]
    quad <- pglmm_sparse_quad_rows(pglmm_field_rows_t(A, offset, setup$q), evaluation$L)
    d$se <- sp$theta[[k]] * sqrt(s2 * pmax(quad, 0))
  }
  d
}

# The transpose (q rows, a CsparseMatrix) of the rows A over the nodes of a
# term whose first column in u is offset + 1
pglmm_field_rows_t <- function(A, offset, q) {
  At <- as(as(Matrix::t(A), "generalMatrix"), "CsparseMatrix")
  Matrix::sparseMatrix(i = At@i + offset + 1L, p = At@p, x = At@x, dims = c(q, ncol(At)))
}

# The rows of the projector matrix of the mesh of a spatial term (term: the
# term in object$sparse$terms) for the sites of newdata: those of the sites of
# the mesh (its coords, e.g. sites given to pglmm_mesh() without data), and for
# the other sites, from their locations in newdata (the columns of the
# formula of pglmm_mesh(), or the columns named as those of its coords). A
# matrix with one row per row of newdata, with zero rows (and known = FALSE)
# for sites without location or with a missing site.
pglmm_field_newdata_A <- function(object, term, newdata) {
  if (inherits(pglmm_field_spec(object, term$group), "pglmm_ar1")) return(pglmm_ar1_newdata_A(object, term, newdata))
  mesh <- pglmm_field_spec(object, term$group)
  site <- as.character(newdata[[term$group]])
  n.sites <- nrow(mesh$A)
  # the row of each row of newdata in rbind(mesh$A, A.new, a zero row)
  rows <- match(site, rownames(mesh$A))
  rows[is.na(site)] <- NA
  A.new <- NULL
  new.site <- is.na(rows) & !is.na(site)
  vars <- mesh$coord.vars
  # (sites of the fit at other locations in newdata: an error, not the
  # location of the fit)
  if (!is.null(vars) && all(vars %in% names(newdata)) && any(!is.na(rows))) {
    at <- which(!is.na(rows))
    loc <- as.matrix(newdata[at, vars, drop = FALSE])
    moved <- stats::complete.cases(loc) &
      rowSums(abs(loc - mesh$coords[rows[at], , drop = FALSE])) > 1e-8 * mesh$diameter
    if (any(moved, na.rm = TRUE)) {
      phyr_abort("Sites of the fit have other locations in newdata (", paste(unique(site[at][which(moved)])[1:min(3, sum(moved))], collapse = ", "),
                 "): give new sites new names.")
    }
  }
  if (any(new.site) && !is.null(vars) && all(vars %in% names(newdata))) {
    loc <- as.matrix(newdata[new.site, vars, drop = FALSE])
    ok <- stats::complete.cases(loc)
    if (any(ok)) {
      A.new <- pglmm_mesh_A(mesh$mesh, loc[ok, , drop = FALSE])
      if (any(Matrix::rowSums(A.new) < 1 - 1e-8)) {
        phyr_abort("Some locations of newdata are outside the mesh of ", term$group, ".")
      }
      rows[which(new.site)[ok]] <- n.sites + seq_len(sum(ok))
    }
  }
  known <- !is.na(rows)
  n.all <- n.sites + (if (is.null(A.new)) 0L else nrow(A.new))
  rows[!known] <- n.all + 1L
  A.all <- rbind(mesh$A, A.new, Matrix::sparseMatrix(i = integer(0), j = integer(0), x = numeric(0),
                                                     dims = c(1L, ncol(mesh$A))))
  A <- A.all[rows, , drop = FALSE]
  rownames(A) <- NULL
  list(A = A, known = known)
}

# The mesh (pglmm_mesh()) or the AR1 times (pglmm_ar1()) of the grouping
# variable g of a fit
pglmm_field_spec <- function(object, g) {
  spec <- if (is.list(object$cov_ranef)) object$cov_ranef[[g]]
  if (!inherits(spec, "pglmm_field_spec")) phyr_abort("internal error: no mesh or AR1 times for ", g)
  spec
}

# The spatial term term_name of a fit (NULL if it is not spatial): that of
# object$sparse$terms, or for bayes = TRUE, of object$bayes_sparse$fields
# (see pglmm_bayes_field_term())
pglmm_field_term <- function(object, term_name) {
  if (!is.null(object$bayes_sparse)) return(object$bayes_sparse$fields[[term_name]])
  z <- object$sparse$terms[[term_name]]
  if (!is.null(z$A.levels)) z
}

# The estimates of the columns (e.g. the nodes of the mesh) of the spatial
# term term_name of a fit (bayes = TRUE: the posterior means, in the order of
# the latent field of INLA)
pglmm_field_term_values <- function(object, term_name) {
  if (!is.null(object$bayes_sparse)) {
    k <- match(term_name, names(object$bayes_sparse$report))
    return(object$inla.model$summary.random[[k]][["mean"]])
  }
  sp <- object$sparse
  k <- match(term_name, names(sp$terms))
  offset <- match(k, sp$pre$term.of.col) - 1L
  sp$u[offset + seq_len(ncol(sp$terms[[k]]$A.levels))]
}

# Refits and profiles ----

# What fitted models keep of their fields (pglmm_field_terms()): the term,
# the positions of its entries in the values of M, log|Q|, and the parameters
# at the estimates with their lower bounds; the field itself is built again
# from the random terms (pglmm_field_restore())
# (reduced: the fields of a setup with reduced terms, without these positions,
# which are those of another matrix)
pglmm_field_keep <- function(fields, reduced = FALSE) {
  lapply(fields, function(f) {
    if (reduced) f[c("pos", "logdetQ", "mult")] <- NULL
    list(k = f$k, name = f$name, pos = f$pos, logdetQ = f$logdetQ, mult = f$mult, par = f$field$par,
         lower = f$field$lower, upper = f$field$upper, what = f$field$what, scale.k = f$field$k,
         unit = f$field$unit, lower.is.null = f$field$lower.is.null,
         share = f$field$share, fixed = f$field$fixed, fixed.par = f$field$fixed.par)
  })
}

# The random terms of a fit built again (pglmm_sparse_terms(), from its
# formula, data and cov_ranef), for their fields
# (lazy: see pglmm_terms_complete())
pglmm_field_fit_terms <- function(object, lazy = FALSE) {
  rt <- Filter(function(t) isTRUE(t$nested), object$re_terms)
  repul <- unlist(lapply(rt, function(t) t$repulsion[t$phy]))
  pglmm_sparse_terms(object$formula_original, object$data, object$cov_ranef,
                     standardize_cov = object$standardize_cov,
                     repulsion = if (length(repul)) repul else FALSE, lazy = lazy)$terms
}

# The covariance matrices of the observations of the spatial and temporal
# terms of a fit (bayes = FALSE or TRUE), Z Q^-1 Z' at the estimated (or fixed)
# ranges and correlations, relative to the variances of the terms; named by term
pglmm_field_obs_cov <- function(object) {
  terms <- Filter(function(z) !is.null(z$field), pglmm_field_fit_terms(object))
  names(terms) <- vapply(terms, function(z) z$name, "")
  lapply(terms, function(z) {
    par <- z$field$par
    what <- pglmm_field_pars(z$field)$what
    if ("range" %in% what) par[what == "range"] <- log(object$spatial$range[[z$name]])
    if ("rho" %in% what) par[what == "rho"] <- atanh(object$spatial$rho[[z$name]])
    Q <- if (identical(z$field$type, "kron")) {
      pglmm_kron_Q(lapply(1:2, function(side) pglmm_field_Q(z$field$factors[[side]], par[z$field$par.of[[side]]])))
    } else {
      pglmm_field_Q(z$field, par)
    }
    Matrix::forceSymmetric(z$Z %*% Matrix::solve(Q, Matrix::t(z$Z)))
  })
}

# The fields of a fit (object$sparse$fields, pglmm_field_keep()) for its setup
# (at the estimates; with its factorization L, see pglmm_sparse_with_L(), the
# positions in L of the entries of M^-1 of the gradients), as
# pglmm_field_terms() gives them; with start = "default", the parameters start
# from their starting values of the fit, with "fit" from the estimates
pglmm_field_restore <- function(object, setup, start = c("default", "fit")) {
  start <- match.arg(start)
  terms <- pglmm_field_fit_terms(object)
  lapply(object$sparse$fields, function(f) {
    field <- terms[[f$name]]$field
    if (is.null(f$pos)) { # (fits estimated with reduced terms, pglmm_setup_parts())
      par <- replace(field$par, seq_along(field$par), f$par)
      f <- pglmm_field_entry(setup, f$k, f$name, field, field$logdet(field$factor(par)))[c("k", "name", "pos", "logdetQ", "mult", "field")]
      f$par <- par
    }
    if (start == "fit" || field$fixed) field$par[] <- f$par
    c(f[c("k", "name", "pos", "logdetQ", "mult")],
      list(field = field, inv.pos = if (!is.null(setup$L)) {
        pglmm_sparse_inv_pos(setup$L, setup$mi[f$pos], setup$mj[f$pos])
      }))
  })
}

# the setup of the meshes with its factorization, for a model that
# pglmm_field_reduce() did not reduce (full, cache: as given to it)
pglmm_field_not_reduced <- function(full, cache) {
  pglmm_dense_choose(if (is.null(cache$setup)) pglmm_sparse_with_L(full()) else cache$setup)
}

# whether a model has nested terms with a mesh (pglmm_field_reduce())
pglmm_field_reducible <- function(terms) {
  any(vapply(terms, function(z) isTRUE(z$nested) && !is.null(z$reduce), TRUE))
}

# The random effects of setup, with all the nodes of the meshes, from those u
# of the reduced setup setup.reduced of pglmm_field_reduce() (with its fields
# at the estimates): the data depend on the nodes only by their values at the
# sites, given which the nodes have their conditional means (no factorization
# of setup)
# (terms: the terms of setup.reduced, for those of pglmm_prune_terms())
pglmm_field_expand <- function(u, setup.reduced, setup, fields, terms) {
  out <- numeric(setup$q)
  terms.of <- vapply(fields, function(f) f$k, 1)
  for (k in seq_along(setup$cols)) {
    u.k <- u[setup.reduced$cols[[k]]]
    if (!is.null(terms[[k]]$expand)) u.k <- terms[[k]]$expand(u.k)
    f <- match(k, terms.of)
    if (!is.na(f)) {
      field <- fields[[f]]$field
      if (identical(field$type, "reduced")) {
        u.k <- as.vector(field$expand(field$par, matrix(u.k)))
      } else if (identical(field$type, "pruned")) {
        U <- field$expand(field$par, u.k)
        u.k <- as.vector(if (field$mesh.first) U else t(U))
      } else if (identical(field$type, "kron")) {
        # (the first factor varies the fastest)
        U <- matrix(u.k, field$factors[[1]]$n)
        for (side in 1:2) {
          z <- field$factors[[side]]
          if (identical(z$type, "reduced")) {
            par <- field$par[field$par.of[[side]]]
            U <- if (side == 1) z$expand(par, U) else t(z$expand(par, t(U)))
          }
        }
        u.k <- as.vector(U)
      }
    }
    out[setup$cols[[k]]] <- u.k
  }
  out
}

# For the profiles and refits of a fit whose parameters were estimated with
# its fields reduced to the sites (object$sparse$reduced), the same reduced
# setup and fields (pglmm_field_reduce()), with the parameters of
# pglmm_field_restore(); NULL for other fits
pglmm_field_restore_reduced <- function(object, start = c("default", "fit")) {
  start <- match.arg(start)
  if (!isTRUE(object$sparse$reduced)) return(NULL)
  terms <- pglmm_field_fit_terms(object, lazy = TRUE)[vapply(object$sparse$terms, function(z) z$name, "")]
  if (any(vapply(terms, function(z) is.null(z) || nrow(z$Z) != nrow(object$X), TRUE))) return(NULL)
  laplace <- pglmm_is_laplace(object)
  Y <- if (!laplace) as.numeric(object$Y) - pglmm_offset(object)
  make.setup <- function(z) {
    pglmm_sparse_setup(object$X, Y, z, weights = laplace, prior.weights = if (!laplace) object$prior.weights)
  }
  reduced <- if (pglmm_field_reducible(terms)) {
    pglmm_field_reduce(terms, NULL, make.setup)
  } else {
    terms <- pglmm_prune_terms(terms)
    if (!is.null(terms)) {
      terms <- pglmm_terms_complete(terms)
      list(setup = make.setup(terms), terms = terms)
    }
  }
  if (is.null(reduced)) return(NULL)
  fields <- pglmm_field_terms(reduced$setup, reduced$terms)
  for (i in seq_along(fields)) {
    f <- object$sparse$fields[[i]]
    stopifnot(identical(f$name, fields[[i]]$name))
    if (start == "fit" || fields[[i]]$field$fixed) fields[[i]]$field$par[] <- f$par
  }
  c(pglmm_field_update(reduced$setup, fields), list(terms = reduced$terms))
}

# Names of the estimated parameters of the spatial and temporal terms of a
# fit, as in confint() ("1|site__:range", "1|year__:rho")
pglmm_field_range_names <- function(object) {
  # (bayes = TRUE: those that are hyperparameters of INLA)
  if (pglmm_is_bayes(object)) return(rownames(object$spatial$ci))
  pglmm_field_profile_info(object)$names
}

# The estimated parameters of the fields of a fit for their profiles: their
# names in confint(), their scales s = exp(k par) at the estimates (s.hat)
# and at their bounds (s.lower, s.upper), k, what (the parameter reported)
# and unit (the unit of the time of AR1 terms, pglmm_field_ar1())
pglmm_field_profile_info <- function(object) {
  # (each estimated parameter once, pglmm_field_par(), named by the term or
  # by the group of the terms that share it: e.g. "site:range")
  kept <- lapply(object$sparse$fields, function(f) {
    list(name = f$name, field = c(f[setdiff(names(f), c("name", "k"))], list(k = f$scale.k)))
  })
  index <- pglmm_field_index(kept)
  rows <- lapply(seq_len(pglmm_field_n_par(index)), function(p) {
    members <- pglmm_field_members(kept, index, p)
    field <- kept[[members$fields[1]]]$field
    pars <- pglmm_field_pars(field)
    at <- members$at
    list(name = paste0(members$name, ":", pars$what[at]), par = object$spatial$par[[paste0(members$name, ":", pars$name[at])]],
         lower = field$lower[[at]], upper = if (is.null(field$upper)) Inf else field$upper[[at]],
         k = pars$k[at], what = pars$what[at], unit = pars$unit[at])
  })
  pick <- function(what, type) vapply(rows, function(z) z[[what]], type)
  k <- pick("k", 1)
  list(names = pick("name", ""), s.hat = exp(k * pick("par", 1)), s.lower = exp(k * pick("lower", 1)),
       s.upper = exp(k * pick("upper", 1)), k = k, what = pick("what", ""), unit = pick("unit", 1))
}

# The parameter reported (range, rho) for the profile scale s = exp(k par) of
# pglmm_field_profile_info()
pglmm_field_natural_of_s <- function(what, s, unit = 1) {
  ifelse(what == "rho", pglmm_ar1_rho((s - 1) / (s + 1), unit), s)
}

# nsim draws (columns) of the spatial term term_name (of variance s2) at the
# rows of newdata: the values of the columns of the term (e.g. the nodes of
# the mesh) are drawn from N(0, Q^-1) at the estimates (the field's sample()),
# and those of the rows of newdata are their combinations
# (pglmm_field_term_rows())
pglmm_field_sim_newdata <- function(object, term_name, newdata, nsim, s2) {
  term <- object$sparse$terms[[term_name]]
  rows <- pglmm_field_term_rows(object, term, newdata)
  miss <- !rows$known & stats::complete.cases(newdata[term$group])
  if (any(miss)) {
    msg <- pglmm_field_rows_msg(object, term, newdata, miss)
    msg <- sub(", or use allow.new.levels = TRUE to set these effects to zero", "", msg, fixed = TRUE)
    phyr_abort(sub("or use allow.new.levels = TRUE to set these effects to zero",
                   "or give pglmm_mesh() the locations of all sites", msg, fixed = TRUE))
  }
  f <- Filter(function(f) f$name == term_name, object$sparse$fields)[[1]]
  field <- pglmm_field_fit_terms(object)[[term_name]]$field
  out <- sqrt(s2) * as.matrix(rows$A %*% field$sample(f$par, nsim))
  lhs <- object$re_terms[[term_name]]$lhs
  if (!is.null(lhs) && lhs != "1") out <- out * as.numeric(newdata[[lhs]])
  out
}

# Nested terms with a mesh ----

# A nested term (e.g. 1|sp@site__, 1|sp__@site__) with a mesh for one of its
# variables (term1, term2: pglmm_sparse_nested_var()): the field is the
# Kronecker product of those of the two variables (pglmm_field_kron(); a
# phylogeny or the identity matrix is a field without parameters), and each
# observation is the row-wise Kronecker product of its rows of the two
# variables (one column of a level or tip; the rows of A of its site). The
# estimates are reported for the combinations of levels in the data
# (A.levels: their rows, see pglmm_field_cond_modes()).
pglmm_field_term_nested <- function(ctx, rt, term1, term2) {
  n <- ctx$n
  data <- ctx$data
  group.name <- rt$group
  field.of <- function(v) if (!is.null(v$field)) v$field else pglmm_field_fixed(v$A, v$logdetF)
  f1 <- field.of(term1)
  f2 <- field.of(term2)
  lazy <- isTRUE(ctx$lazy) && (!is.null(term1$reduce) || !is.null(term2$reduce))
  field <- pglmm_field_kron(f2, f1, entries = !lazy)
  rows.of <- function(v, n.cols) {
    if (!is.null(v$rows)) return(v$rows)
    Matrix::sparseMatrix(i = seq_len(n), j = v$col, x = 1, dims = c(n, n.cols))
  }
  Z <- as(row_kronecker(rows.of(term1, f1$n), rows.of(term2, f2$n)), "CsparseMatrix")
  key <- paste(as.character(data[[group.name[1]]]), as.character(data[[group.name[2]]]), sep = "\r")
  first <- !duplicated(key)
  labels <- data.frame(as.character(data[[group.name[1]]])[first], as.character(data[[group.name[2]]])[first],
                       stringsAsFactors = FALSE)
  names(labels) <- group.name
  list(
    name = rt$name, group = group.name, lhs = rt$lhs, phy = rt$phy, nested = TRUE, repulsion = rt$repulsion,
    Z = Z, Q = if (!lazy) pglmm_field_Q(field), logdetQ = field$logdet(field$factor(field$par)), aux = list(),
    field = field, labels = labels, A.levels = Z[first, , drop = FALSE],
    col.labels = list(term1$col.labels, term2$col.labels), mean.diag = mean(term1$var * term2$var),
    # (Z and the field with the values of the mesh at the sites only, for
    # pglmm_field_reduce())
    reduce = function() {
      # (space-time terms: the values of the mesh at the sites, for all the
      # times; the precision matrix of a subset of the combinations is not
      # sparse)
      is.ar1 <- vapply(list(term1, term2), function(v) identical(v$field$type, "ar1"), TRUE)
      space.time <- !is.null(term1$field) && !is.null(term2$field)
      parts <- lapply(1:2, function(v) {
        term <- list(term1, term2)[[v]]
        if (!is.null(term$reduce) && !(space.time && is.ar1[v])) term$reduce() else term
      })
      if (any(vapply(parts, is.null, TRUE))) return(NULL)
      # (the values of an AR1 process are not reduced, only pruned: list() when
      # there is little to gain)
      prune.only <- isTRUE(parts[[1]]$prune.only) || isTRUE(parts[[2]]$prune.only)
      f1 <- field.of(parts[[1]])
      f2 <- field.of(parts[[2]])
      # (as many entries as pglmm_field_reduce() refuses)
      if (space.time && 1.5 * as.numeric(f1$n) * f2$n * (if (is.ar1[1]) f2$n else f1$n) > 2e7) return(NULL)
      Z <- as(row_kronecker(rows.of(parts[[1]], f1$n), rows.of(parts[[2]], f2$n)), "CsparseMatrix")
      # data without all the combinations: without the values that they do not
      # need (pglmm_field_pruned())
      is.reduced <- c(identical(f1$type, "reduced"), identical(f2$type, "reduced"))
      if (sum(is.reduced) == 1 && ncol(Z) >= 1000) {
        tree <- parts[[which(!is.reduced)]]$tree
        used <- matrix(Matrix::colSums(Z != 0) > 0, f1$n, f2$n)
        order.columns <- matrix(seq_len(ncol(Z)), f1$n, f2$n)
        if (is.reduced[2]) {
          used <- t(used)
          order.columns <- t(order.columns)
        }
        pruned <- if (!is.null(tree)) pglmm_field_pruned(tree, if (is.reduced[1]) f1 else f2, used)
        if (!is.null(pruned)) {
          pruned$mesh.first <- is.reduced[1]
          Z <- Z[, order.columns[pruned$columns], drop = FALSE]
          return(list(Z = Z, field = pruned, A.levels = Z[first, , drop = FALSE], pruned = prune.only))
        }
      }
      if (prune.only) return(list())
      list(Z = Z, field = pglmm_field_kron(f2, f1), A.levels = Z[first, , drop = FALSE])
    }
  )
}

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

# Bayesian fits (INLA) ----
#
# With bayes = TRUE, a spatial term is a model 'spde2.pcmatern' of INLA over
# the nodes of the mesh (the same field as pglmm_field_spde(): Matern of
# smoothness 1, with variance s2 = Stdev^2 and range sqrt(8) / kappa, from the
# same finite element matrices), and a temporal term the model 'ar1' of INLA
# over the integer steps from the first to the last time (the same process
# as pglmm_field_ar1(), whose nodes are the times of the data: with gaps, the
# steps without data are latent values of INLA). Both are linked to the
# observations by the matrix A of control.predictor (A = [I, D_1, D_2, ...],
# as for sparse_method = "flow"; D: the design matrix Z of the term times
# to.latent, the matrix from the columns of the term to the latent values of
# INLA). Nested terms of a mesh and an independent variable (1|sp@site__) are
# replicates of the field, one per level; INLA orders their latent values with
# the nodes varying fastest within each replicate (to.latent: a permutation).
# Nested terms with a phylogeny and a mesh (1|sp__@site__) are not models of
# INLA. Nested terms of an AR1 process are replicates of 'ar1' for an
# independent variable (1|sp@year__), and for a phylogeny (1|sp__@year__), the
# model 'generic0' of the phylogeny grouped by the steps of time, with the
# model 'ar1' for the groups (the Kronecker product of the two precision
# matrices; the latent values of the phylogeny vary the fastest). Space-time
# terms (1|site__@year__) are the spatial field grouped by the steps of time
# in the same way. Priors: for the standard deviation (the precision of 'ar1'), that of
# the other random terms (penalized complexity); for the range, prior.range
# of pglmm_mesh(); for rho, INLA's default. Fixed ranges and rho are fixed
# hyperparameters. Unlike 'generic0' terms, the marginal likelihood of INLA
# includes the log determinant of their precision matrices (logdetC = 0).

# The element of pglmm_bayes_sparse_terms() of a spatial or temporal term z
# of pglmm_sparse_terms()
pglmm_bayes_field_term <- function(z) {
  field <- z$field
  labels <- if (isTRUE(z$nested)) z$labels else stats::setNames(data.frame(z$labels, stringsAsFactors = FALSE), z$group)
  is.ar1 <- if (field$type == "kron") vapply(field$factors, function(f) identical(f$type, "ar1"), TRUE) else field$type == "ar1"
  # (space-time terms: below, as spatial fields grouped by the steps of time)
  space.time <- field$type == "kron" && any(is.ar1) && !is.null(field$factors[[which(!is.ar1)]]$mesh)
  steps.of <- function(time) {
    if (!time$whole) {
      phyr_abort("The temporal term ", z$name, " has times whose steps are not whole numbers: not available with ",
                 "bayes = TRUE yet (INLA's AR1 is over equally spaced times); use bayes = FALSE, or times in ",
                 "whole units.")
    }
    round(time$nodes - time$nodes[1]) + 1
  }
  if (any(is.ar1) && !space.time) {
    # (nested terms: ar1 is one of the two variables, other the other one)
    nested <- field$type == "kron"
    other <- if (nested) field$factors[[which(!is.ar1)]]
    if (nested) field <- field$factors[[which(is.ar1)]]
    step <- steps.of(field)
    n.steps <- max(step)
    rho <- if (field$fixed) field$natural(field$par)
    out <- list(type = "ar1", what = "rho", fixed.value = list(rho = rho))
    if (!nested) {
      to.latent <- Matrix::sparseMatrix(i = seq_along(step), j = step, x = 1, dims = c(length(step), n.steps))
      out <- c(out, list(idx = seq_len(n.steps), n.cols = n.steps))
    } else {
      n.other <- other$n
      # the time and the level (or node) of each column of the term, whose
      # first variable varies the fastest
      col <- expand.grid(first = seq_len(z$field$factors[[1]]$n), second = seq_len(z$field$factors[[2]]$n))
      time <- step[col[[which(is.ar1)]]]
      level <- col[[which(!is.ar1)]]
      phy <- z$phy[!is.ar1]
      latent <- if (phy) (time - 1) * n.other + level else (level - 1) * n.steps + time
      to.latent <- Matrix::sparseMatrix(i = seq_along(latent), j = latent, x = 1, dims = c(length(latent), n.steps * n.other))
      out <- c(out, if (phy) {
        list(idx = rep(seq_len(n.other), n.steps), groups = rep(seq_len(n.steps), each = n.other),
             C = pglmm_field_Q(other), values = seq_len(n.other), logdetC = n.steps * other$logdet(NULL))
      } else {
        list(idx = rep(seq_len(n.steps), n.other), reps = rep(seq_len(n.other), each = n.steps))
      }, list(n.cols = n.steps * n.other))
    }
  } else if (space.time) {
    time <- field$factors[[which(is.ar1)]]
    spde <- field$factors[[which(!is.ar1)]]
    step <- steps.of(time)
    n.steps <- max(step)
    n.nodes <- spde$n
    col <- expand.grid(first = seq_len(field$factors[[1]]$n), second = seq_len(field$factors[[2]]$n))
    # (the nodes of the mesh vary the fastest)
    latent <- (step[col[[which(is.ar1)]]] - 1) * n.nodes + col[[which(!is.ar1)]]
    to.latent <- Matrix::sparseMatrix(i = seq_along(latent), j = latent, x = 1, dims = c(length(latent), n.steps * n.nodes))
    out <- list(type = "spde", idx = rep(seq_len(n.nodes), n.steps), groups = rep(seq_len(n.steps), each = n.nodes),
                n.cols = n.nodes * n.steps, mesh = spde$mesh, what = c("range", "rho"),
                fixed.value = list(range = spde$mesh$range, rho = if (time$fixed) time$natural(time$par)))
  } else {
    n.rep <- 1L
    if (field$type == "kron") {
      is.spde <- vapply(field$factors, function(f) identical(f$type, "spde"), TRUE)
      if (any(z$phy[!is.spde])) {
        phyr_abort("The nested term ", z$name, " of a phylogeny and a mesh is not available with bayes = TRUE ",
                   "yet; use bayes = FALSE, or a nested term with an independent variable (e.g. 1|sp@site__).")
      }
      spde <- field$factors[[which(is.spde)]]
      n.rep <- field$factors[[which(!is.spde)]]$n
    } else {
      spde <- field
    }
    n.nodes <- spde$n
    perm <- if (field$type == "kron" && !is.spde[1]) {
      # (columns of kronecker(Q_site, I): node * n.rep + level)
      rep(seq_len(n.nodes) - 1L, n.rep) * n.rep + rep(seq_len(n.rep), each = n.nodes)
    } else {
      seq_len(n.nodes * n.rep)
    }
    # (latent value l of INLA is column perm[l] of the term)
    to.latent <- Matrix::sparseMatrix(i = perm, j = seq_along(perm), x = 1)
    out <- list(type = "spde", idx = rep(seq_len(n.nodes), n.rep), reps = if (n.rep > 1) rep(seq_len(n.rep), each = n.nodes),
                n.cols = n.nodes * n.rep, mesh = spde$mesh, what = "range", fixed.value = list(range = spde$mesh$range))
  }
  # the levels from the latent values (Dlev): when each level is one latent
  # value (AR1 terms, and sites at nodes of the mesh, as with the default
  # mesh), ranef() and predict() take them from the summaries of INLA (rows)
  # instead of from posterior samples
  Dlev <- as(as(z$A.levels %*% to.latent, "generalMatrix"), "CsparseMatrix")
  # (weights below 1e-10: the rounding-sized weights of fmesher next to the
  # weight 1 of a site at a node, see pglmm_mesh())
  T.lev <- as(Dlev, "TsparseMatrix")
  real <- abs(T.lev@x) > 1e-10
  T.i <- T.lev@i[real]
  T.j <- T.lev@j[real]
  single <- all(abs(T.lev@x[real] - 1) < 1e-8) && !anyDuplicated(T.i) && length(T.i) == nrow(Dlev)
  report <- if (single) {
    list(rows = (T.j + 1L)[order(T.i)], labels = labels)
  } else {
    list(rows = seq_len(nrow(labels)), labels = labels, Dlev = Dlev)
  }
  c(out[names(out) != "logdetC"], list(name = z$name, nested = z$nested, group = z$group,
              D = as(z$Z %*% to.latent, "CsparseMatrix"), to.latent = to.latent,
              logdetC = if (is.null(out$logdetC)) 0 else out$logdetC, phy = FALSE, labels = labels, mean.diag = z$mean.diag, cov.rms = pglmm_rms(z$Z),
              col.labels = z$col.labels, report = report,
              # (the latent values in the support of the levels, for the
              # variational Bayes correction of INLA)
              vb.rows = sort(unique(T.j + 1L))))
}

# The model of INLA of a spatial term (term: pglmm_bayes_field_term()), with
# the penalized complexity prior sigma = c(U, alpha) of its standard deviation
# (P(sd > U) = alpha), and starting values of the standard deviation and
# range (NULL: those of INLA)
pglmm_bayes_spde <- function(term, sigma, sd.init = NULL, range.init = NULL) {
  mesh <- term$mesh
  prior.range <- if (is.null(mesh$range)) mesh$prior.range else c(mesh$range, NA)
  spde <- INLA::inla.spde2.pcmatern(mesh$mesh, prior.range = prior.range, prior.sigma = sigma)
  hyper <- spde$f$hyper.default
  if (!is.null(range.init) && is.finite(range.init) && is.null(mesh$range) && !is.null(hyper$theta1)) {
    spde$f$hyper.default$theta1$initial <- log(range.init)
  }
  # (theta1 is the log range, fixed or not, and theta2 the log standard
  # deviation)
  if (!is.null(sd.init) && is.finite(sd.init) && sd.init > 0 && !is.null(hyper$theta2)) {
    spde$f$hyper.default$theta2$initial <- log(sd.init)
  }
  spde
}

# The hyperparameters of INLA's 'ar1' of a temporal term (term:
# pglmm_bayes_field_term()): the prior of its precision (pc.prec, that of the
# other terms, prec.prior) with its starting value (log.prec.init, NULL: that
# of INLA), and rho fixed or starting from rho.init (NULL: INLA's start)
pglmm_bayes_ar1_hyper <- function(term, prec.prior, log.prec.init = NULL, rho.init = NULL) {
  prec <- if (is.null(prec.prior)) list() else prec.prior$prec
  if (!is.null(log.prec.init) && is.finite(log.prec.init)) prec$initial <- log.prec.init
  # (INLA's internal scale of rho: log((1 + rho) / (1 - rho)))
  rho <- if (!is.null(term$fixed.value$rho)) {
    list(initial = 2 * atanh(term$fixed.value$rho), fixed = TRUE)
  } else if (!is.null(rho.init) && is.finite(rho.init) && abs(rho.init) < 1) {
    list(initial = 2 * atanh(rho.init))
  } else {
    list()
  }
  # (the prior of rho of 'ar1', also for the groups of 'generic0')
  if (!is.null(term$groups)) rho <- c(rho, list(prior = "normal", param = c(0, 0.15)))
  Filter(length, list(prec = prec, rho = rho))
}

# The posterior summaries (marginal.summ) of the parameters of the spatial and
# temporal terms (ranges, rho), with their credible intervals (ci, rows
# "term:range", "term:rho"), from the hyperparameters of INLA ("Range for
# ...", "Rho for ...", "GroupRho for ..."; rows: their positions in
# summary.hyperpar, terms and what: the name of the term and the parameter,
# "range" or "rho", of each one); fixed ones (not
# hyperparameters) are those given to pglmm_mesh() or pglmm_ar1()
pglmm_bayes_field_par <- function(out, rows, terms, what, marginal.summ, sparse_terms) {
  field.terms <- Filter(function(z) z$type %in% c("spde", "ar1"), sparse_terms)
  res <- list()
  for (w in c("range", "rho")) {
    f.w <- Filter(function(z) w %in% z$what, field.terms)
    if (!length(f.w)) next
    values <- stats::setNames(rep(NA_real_, length(f.w)), names(f.w))
    for (nm in names(f.w)) if (!is.null(f.w[[nm]]$fixed.value[[w]])) values[[nm]] <- f.w[[nm]]$fixed.value[[w]]
    k <- which(what == w)
    values[terms[k]] <- vapply(rows[k], function(i) pglmm_bayes_hyper_summary(out, i, identity, marginal.summ), 1)
    res[[w]] <- values
  }
  ci <- NULL
  if (length(rows)) {
    ci <- out$summary.hyperpar[rows, c("0.025quant", "0.975quant"), drop = FALSE]
    rownames(ci) <- paste0(terms, ":", what)
  }
  # (the estimates on the scale of the optimization of bayes = FALSE)
  par <- vapply(seq_along(terms), function(k) {
    if (what[k] == "range") log(res$range[[terms[k]]]) else atanh(res$rho[[terms[k]]])
  }, 1)
  list(range = res$range, rho = res$rho, ci = ci,
       par = stats::setNames(par, paste0(terms, ifelse(what == "range", ":log.range", ":atanh.rho"))))
}
