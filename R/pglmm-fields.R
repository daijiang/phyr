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
# term 1|site__@year__, with a mesh and an AR1 field of time, has two. The
# correlation of the intercepts and slopes of (1 + x | sp) is the parameter of a
# field over the columns of both terms (see pglmm_field_cor()), which has its
# own name (name) and the number of its terms (n.terms).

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
  force(logdetQ) # (used by logdet() later, e.g. after a loop over terms)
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
  list(k = k, name = if (is.null(field$name)) name else field$name, field = field, pos = pos, logdetQ = logdetQ,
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
# bounds, for pglmm_optim_corners() (all: whether it needs all of them, see
# pglmm_field_defined())
pglmm_field_vars <- function(fields, n.before, var.before = 0L) {
  index <- pglmm_field_index(fields)
  field.par <- pglmm_field_par(fields)
  lapply(seq_len(pglmm_field_n_par(index)), function(p) {
    list(par = n.before + p, bounds = c(field.par$lower[[p]], field.par$upper[[p]]),
         vars = var.before + unlist(lapply(fields[pglmm_field_members(fields, index, p)$fields], pglmm_field_ks)),
         all = grepl(":atanh.cor$", names(field.par$par)[p]))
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
    cols.k <- pglmm_field_cols(f, setup)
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
    U.k <- evaluation$U[pglmm_field_cols(f, setup), , drop = FALSE]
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
  # (a correlation of 1 or -1: a singular fit, as with lme4, for which
  # another model may do; its message, pglmm_boundary_message())
  at.bound <- at.bound & !grepl(":atanh.cor$", names(par))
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
  run <- function(x, iter.max = maxit, stop.near = NULL) {
    pglmm_laplace_optim(fn, pmin(pmax(x, lower), upper), lower, modifyList(ctrl, list(iter.max = iter.max)),
                        grad = gradient, upper = upper, info = information, stop.near = stop.near)
  }
  # (each evaluation factors M for the fields too: the variances at zero are
  # checked with screened starting values, see pglmm_optim_corners())
  corner.fit <- pglmm_optim_corners(run, c(var.init, field.par$par), pairs, var.idx = var.idx,
                                    zero.screen = function(x) fn(pmin(pmax(x, lower), upper)),
                                    field.vars = pglmm_field_vars(fields, n.terms))
  corner.fit <- pglmm_optim_small_residual(run, corner.fit, var.idx)
  cor.vars <- unlist(lapply(Filter(function(v) v$all, pglmm_field_vars(fields, 0L)), `[[`, "vars"))
  if (length(cor.vars)) corner.fit <- pglmm_finish_zeros(corner.fit, fn, gradient, lower, upper, ctrl, cor.vars)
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
  used <- vapply(pglmm_field_vars(fields, 0L), pglmm_field_defined, TRUE, on = on)
  keep <- c(which(on), if (length(par)) {
    n.terms + which(par > field.par$lower + 1e-3 & par < field.par$upper - 1e-3 & used)
  })
  p <- setup$p
  if (!length(keep)) return(list(cov = matrix(0, p, p), scaled = matrix(0, p, p)))
  psi <- unname(c(theta, par))
  at <- function(x) {
    th <- x[seq_len(n.terms)]
    updated <- if (length(par)) pglmm_field_update(setup, fields, x[-seq_len(n.terms)]) else list(setup = setup, fields = fields)
    evaluation <- pglmm_sparse_eval(th, updated$setup)
    Minv <- pglmm_field_Minv(evaluation$L, updated$setup, updated$fields)
    g <- c(pglmm_sparse_LL_grad(th, updated$setup, evaluation, REML, Minv.ia = Minv$ia),
           if (length(par)) pglmm_field_LL_grad(updated$setup, updated$fields, evaluation, REML, Minv.fields = Minv$fields))
    list(g = g[keep], b = as.vector(evaluation$B), bs = as.vector(evaluation$Bs))
  }
  h <- 1e-4 * pmax(abs(psi), c(unit, rep(1, length(par))))[keep]
  hess <- matrix(0, length(keep), length(keep))
  J <- Js <- matrix(0, p, length(keep))
  for (i in seq_along(keep)) {
    step <- replace(numeric(length(psi)), keep[i], h[i])
    side <- tryCatch(list(at(psi + step), at(psi - step)), error = function(e) NULL)
    if (is.null(side)) return(NULL)
    hess[, i] <- (side[[1]]$g - side[[2]]$g) / (2 * h[i])
    J[, i] <- (side[[1]]$b - side[[2]]$b) / (2 * h[i])
    Js[, i] <- (side[[1]]$bs - side[[2]]$bs) / (2 * h[i])
  }
  # (scaled, for its inversion)
  d <- 1 / sqrt(abs(diag(hess)))
  V <- tryCatch(solve((hess + t(hess)) / 2 * tcrossprod(d)) * tcrossprod(d), error = function(e) NULL)
  if (is.null(V) || any(!is.finite(V)) || any(diag(V) <= 0)) return(NULL)
  # (for the coefficients of X, and of the centred and scaled X)
  list(cov = J %*% V %*% t(J), scaled = Js %*% V %*% t(Js))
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
  list(range = of("range", natural), rho = of("rho", natural), cor = of("cor", natural), par = par,
       estimated = list(range = of("range", estimated), rho = of("rho", estimated), cor = of("cor", estimated)),
       shared = if (length(shared)) shared)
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
      phyr_abort("Sites of the fit have other locations in newdata (", paste(utils::head(unique(site[at][which(moved)]), 3), collapse = ", "),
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
  # (not the correlated intercepts and slopes: each term has its own matrix)
  terms <- Filter(function(z) !is.null(z$field) && is.null(z$field$n.terms), pglmm_field_fit_terms(object))
  names(terms) <- vapply(terms, function(z) z$name, "")
  lapply(terms, function(z) {
    par <- z$field$par
    what <- pglmm_field_pars(z$field)$what
    if (length(what)) {
      par[] <- z$field$unnatural(vapply(what, function(w) object$spatial[[w]][[z$name]], 1, USE.NAMES = FALSE))
    }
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
    field <- terms[[f$k]]$field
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

# Whether the fields of a model are reduced to the sites (pglmm_field_reduce()):
# if it has nested terms with a mesh, or, when it has no nested terms with
# fields, if the mesh has at least fifteen times more nodes than there are sites
# (1.3 to 2.4 times faster with 20 to 30 sites and the default mesh of 540 to
# 590 nodes; with 60 sites or more, the matrix of the sites, which is not
# sparse, takes as long)
pglmm_field_reducible <- function(terms) {
  if (any(vapply(terms, function(z) isTRUE(z$nested) && !is.null(z$reduce), TRUE))) return(TRUE)
  pglmm_field_few_sites(terms)
}

pglmm_field_few_sites <- function(terms) {
  if (any(vapply(terms, function(z) isTRUE(z$nested) && !is.null(z$field), TRUE))) return(FALSE)
  any(vapply(terms, function(z) !is.null(z$reduce) && 15 * z$n.levels <= ncol(z$Z), TRUE))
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

# The parameter reported (range, rho, cor) for the profile scale s = exp(k par) of
# pglmm_field_profile_info()
pglmm_field_natural_of_s <- function(what, s, unit = 1) {
  ifelse(what == "rho", pglmm_ar1_rho((s - 1) / (s + 1), unit), ifelse(what == "cor", (s - 1) / (s + 1), s))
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
