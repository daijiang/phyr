# Sparse precision path for gaussian pglmm ----
#
# The default code of pglmm() works with the phylogenetic covariance matrix of
# the species, which is dense, so the time to fit a model grows with the cube
# of the number of species. Under Brownian motion, the precision (inverse
# covariance) matrix is sparse when the internal nodes of the phylogeny are
# included, because each node depends on its parent only. The code below uses
# that precision matrix, with a sparse Cholesky decomposition (as lme4 does).
#
# Model, in units of the residual variance s2:
#   y = X b + Z u + e,  e ~ N(0, I),  u ~ N(0, Theta Q^-1 Theta)
# with u the values of all levels (for phylogenetic terms: all nodes but the
# root), Q the block diagonal precision matrix (identity for non-phylogenetic
# terms), and Theta the diagonal matrix with theta_k for the columns of term k.
# With M = Q + Theta Z'Z Theta,
#   V^-1 = I - Z Theta M^-1 Theta Z'
#   log|V| = log|M| - log|Q|
# No term is divided by theta, so that theta = 0 is not a problem. The pattern
# of non-zero values of M does not depend on theta: the symbolic Cholesky
# decomposition is done once, and the size of the data (number of rows) does
# not affect the time of each evaluation of the likelihood.
#
# Nested terms (e.g. 1|sp__@site) have the covariance matrix
# kronecker(V_site, V_sp), with V the identity matrix for a variable without
# phylogeny, for the pairs (site, sp) of the observations. The precision
# matrix of a Kronecker product is the Kronecker product of the precision
# matrices, so u has the values of all pairs of nodes (or levels) of the two
# variables, with Q = kronecker(Q_site, Q_sp) and
# log|Q| = n_sp log|Q_site| + n_site log|Q_sp| (n_sp, n_site: sizes of Q_sp
# and Q_site). The pairs that are not in the data have no observation.
#
# With repulsion, the covariance matrix of a phylogeny in a nested term is
# V^-1, so its precision matrix is V (tips only), which is dense. But
# V = Lambda + P R^-1 P' (see phylo_repulsion()), with Lambda diagonal and P,
# R sparse. The precision matrix of the term is then a sparse part plus
# C B^-1 C' parts, written with auxiliary variables (the internal nodes) in
# K = [M0, C; C', -B], a symmetric quasi-definite matrix whose Schur
# complement M0 + C B^-1 C' is M, factorized by a sparse LDL' decomposition
# (see pglmm_sparse_setup()). INLA (bayes = TRUE) needs a positive definite
# precision matrix instead: there, the phylogeny of a term with repulsion is a
# field over the branches with a stiff penalty (phylo_repulsion_kirchhoff()).

# Everything that does not depend on theta, for the profiled likelihood.
# Terms with repulsion have auxiliary variables (see pglmm_sparse_terms()):
# the matrix factorized is then K = [M0, C; C', -B], with M = M0 + C B^-1 C'
# the Schur complement of -B. K is symmetric indefinite but quasi-definite
# (M0 and B are positive definite for all theta), so its LDL' factorization
# exists for any ordering; the top block of K^-1 is M^-1, and
# log|M| = log|det K| - log|B|.
#
# With weights = TRUE (binomial and poisson models), the values of
# A = Z' diag(w) Z on the pattern of M are wmap %*% w: each row of Z has at
# most one non-zero value for each term, so the map is built from the pairs of
# terms, without forming Z' diag(w) Z for each value of the weights w.
# Linear map A of the columns of X used for the computations, Xs = X A: the
# columns other than the intercept are centred (when X has an intercept, or
# when some of its columns of 0 and 1 add up to one, as those of the factor g in
# ~ 0 + g + x) and scaled to a standard deviation of one (those not centred: to
# a root mean square of one). The normal equations square the condition number of X, so
# that covariates with a large mean (e.g. years, or coordinates in metres) give
# inaccurate or singular X' V^-1 X otherwise. The coefficients of X are A b,
# with b those of Xs, and log|X' V^-1 X| = log|Xs' V^-1 Xs| - 2 log|det A|.
# Returns A, logdetA (log|det A|) and ones (the coefficients that make a
# constant of one, X %*% ones = 1; NULL if none).
pglmm_x_cond <- function(X) {
  p <- ncol(X)
  A <- diag(p)
  if (p == 0 || nrow(X) < 2) return(list(A = A, logdetA = 0, ones = NULL))
  ones <- pglmm_x_ones(X)
  intercept.col <- if (sum(ones != 0) == 1) which(ones != 0)
  logdetA <- 0
  for (j in setdiff(seq_len(p), intercept.col)) {
    x <- X[, j]
    # (the columns that add up to one are not centred)
    center <- if (is.null(ones) || ones[j] != 0) 0 else mean(x)
    sd.x <- sqrt(mean((x - center)^2))
    if (!is.finite(sd.x) || sd.x <= 0) next
    A[j, j] <- 1 / sd.x
    if (center != 0) A[, j] <- A[, j] - ones * center / sd.x
    logdetA <- logdetA - log(sd.x)
  }
  list(A = A, logdetA = logdetA, ones = ones)
}

# The coefficients with which the columns of X make a constant of one (NULL if
# none): the intercept, or columns of 0 and 1
pglmm_x_ones <- function(X) {
  ones <- numeric(ncol(X))
  constant <- which(apply(X, 2, function(x) all(x == 1)))
  if (length(constant)) return(replace(ones, constant[1], 1))
  binary <- which(apply(X, 2, function(x) all(x == 0 | x == 1)))
  if (!length(binary)) return(NULL)
  B <- X[, binary, drop = FALSE]
  coefs <- qr.coef(qr(B), rep(1, nrow(X)))
  coefs[is.na(coefs) | abs(coefs) < 1e-10] <- 0
  if (max(abs(B %*% coefs - 1)) > 1e-10) return(NULL)
  replace(ones, binary, coefs)
}

# Coefficients of X from those (bs) of the centred and scaled Xs and response
# of pglmm_sparse_setup() (identity for setup without them, e.g. of models
# fitted with earlier versions)
pglmm_sparse_B <- function(setup, bs) {
  if (is.null(setup$xA)) return(bs)
  B <- as.vector(setup$xA %*% bs)
  if (!is.null(setup$x.ones)) {
    B <- B + setup$x.ones * setup$yc
  } else if (length(setup$xint) && !is.na(setup$xint)) { # (fits of earlier versions)
    B[setup$xint] <- B[setup$xint] + setup$yc
  }
  B
}

# The element B.cov.scaled of fitted models: the covariance matrix cov of the
# coefficients of X A, and for zero-inflated models, their covariances with the
# coefficients of zero inflation (zi)
pglmm_scaled_bcov <- function(A, cov, zi = NULL) {
  c(list(A = unname(as.matrix(A)), cov = unname(as.matrix(cov))), if (!is.null(zi)) list(zi = unname(as.matrix(zi))))
}

# Cross products of [Xs y] (centred and scaled as in pglmm_sparse_setup())
# for the response y, from the fitted model's X, for refits
pglmm_sparse_set_y <- function(setup, X, y) {
  w.prior <- if (is.null(setup$prior.w)) 1 else setup$prior.w
  if (!is.null(setup$xA)) {
    X <- X %*% setup$xA
    y <- y - setup$yc
  }
  col.Y <- ncol(X) + 1L
  setup$ZtXY[, col.Y] <- as.vector(Matrix::crossprod(setup$Z, w.prior * y))
  XYt.y <- as.vector(crossprod(cbind(X, y), w.prior * y))
  setup$XYtXY[, col.Y] <- XYt.y
  setup$XYtXY[col.Y, ] <- XYt.y
  setup
}

# (factor = FALSE: without the factorization, whose elimination ordering is most
# of the time for large meshes, see pglmm_field_reduce())
pglmm_sparse_setup <- function(X, Y, terms, weights = FALSE, prior.weights = NULL, factor = TRUE) {
  n <- nrow(X)
  p <- ncol(X)
  Z <- do.call(cbind, lapply(terms, function(z) z$Z))
  n.latent <- ncol(Z)
  n.cols <- vapply(terms, function(z) ncol(z$Z), 1L)
  term.of.col <- rep(seq_along(terms), n.cols)
  Q <- Matrix::bdiag(lapply(terms, function(z) z$Q))
  # prior weights w of gaussian models: V = s2 (W^-1 + Z Theta Q^-1 Theta Z'),
  # so that the cross products of Z, X and Y are weighted (Z' W Z, ...), as
  # for the rows of Z, X and Y multiplied by sqrt(w), and log|V| has the extra
  # -sum(log(w)) (wconst, see pglmm_sparse_LL_value())
  prior.w <- if (is.null(prior.weights)) 1 else prior.weights
  A <- if (is.null(prior.weights)) Matrix::crossprod(Z) else Matrix::crossprod(Z, prior.w * Z)
  if (weights) {
    # the products of the values of Z of each pair of its nonzeros in the same
    # row (an observation), on the upper triangle of Z'Z: one value per row
    # for most terms, several for spatial terms (the nodes of the triangle of
    # the mesh of a site)
    pair.entries <- pglmm_sparse_row_pairs(Z)
  }
  logdetB <- 0
  term.of.col.all <- term.of.col # term of all columns, including auxiliary ones
  aux.vars <- unlist(lapply(seq_along(terms), function(k) {
    lapply(terms[[k]]$aux, function(a) c(a, k = k))
  }), recursive = FALSE)
  if (length(aux.vars)) {
    col.offset <- cumsum(c(0L, n.cols))
    aux.cols <- do.call(cbind, lapply(aux.vars, function(a) {
      Ct <- as(as(as(a$C, "generalMatrix"), "CsparseMatrix"), "TsparseMatrix")
      Matrix::sparseMatrix(i = col.offset[a$k] + Ct@i + 1L, j = Ct@j + 1L, x = Ct@x,
                           dims = c(n.latent, ncol(Ct)))
    }))
    B <- Matrix::bdiag(lapply(aux.vars, function(a) a$B))
    Q <- rbind(cbind(as(Q, "generalMatrix"), aux.cols), cbind(Matrix::t(aux.cols), -as(B, "generalMatrix")))
    A <- Matrix::bdiag(A, Matrix::Matrix(0, ncol(aux.cols), ncol(aux.cols), sparse = TRUE))
    term.of.col.all <- c(term.of.col, rep(vapply(aux.vars, function(a) a$k, 1L), vapply(aux.vars, function(a) ncol(a$C), 1L)))
    logdetB <- sum(vapply(aux.vars, function(a) a$logdetB, 1))
  }
  q.aux <- nrow(Q)

  # common pattern (upper triangle) of Q and A, with their values aligned
  upper <- function(M) {
    M <- as(as(as(M, "generalMatrix"), "CsparseMatrix"), "TsparseMatrix")
    k <- M@i <= M@j
    list(i = M@i[k], j = M@j[k], x = M@x[k])
  }
  Q.upper <- upper(Q)
  A.upper <- upper(A)
  key <- function(triplets) triplets$i + as.numeric(triplets$j) * q.aux # as numeric: no integer overflow
  keys <- sort(unique(c(key(Q.upper), key(A.upper), if (weights) key(pair.entries)))) # ordered by column, then row
  Q.values <- A.values <- numeric(length(keys))
  Q.values[match(key(Q.upper), keys)] <- Q.upper$x
  A.values[match(key(A.upper), keys)] <- A.upper$x
  wmap <- NULL
  if (weights) {
    # repeated (key, row) are summed
    wmap <- Matrix::sparseMatrix(i = match(key(pair.entries), keys), j = pair.entries$row, x = pair.entries$x,
                                 dims = c(length(keys), n))
  }
  rows.M <- as.integer(keys %% q.aux)
  cols.M <- as.integer(keys %/% q.aux)
  M <- Matrix::sparseMatrix(i = rows.M, j = cols.M, x = Q.values + A.values, dims = c(q.aux, q.aux),
                            symmetric = TRUE, index1 = FALSE)
  stopifnot(length(M@x) == length(keys), identical(M@i, rows.M))
  # for the gradients: the entries of the pattern with values of A (A.entries), A
  # as a symmetric matrix (its values are replaced by those of Z' W Z for
  # weights), the multiplicity of the entries of the upper triangle in a sum
  # over all entries (amult), and the columns of each term
  A.entries <- sort(unique(match(c(key(A.upper), if (weights) key(pair.entries)), keys)))
  Asym <- Matrix::sparseMatrix(i = rows.M[A.entries], j = cols.M[A.entries], x = A.values[A.entries], dims = c(n.latent, n.latent),
                               symmetric = TRUE, index1 = FALSE)
  stopifnot(identical(Asym@i, rows.M[A.entries]))
  # gaussian models: X centred and scaled (pglmm_x_cond()), and Y centred
  # when X has an intercept (which changes only the intercept)
  x.scaling <- NULL
  Y.center <- 0
  if (!is.null(Y)) {
    x.scaling <- pglmm_x_cond(X)
    X <- X %*% x.scaling$A
    if (!is.null(x.scaling$ones)) {
      Y.center <- mean(Y)
      Y <- Y - Y.center
    }
  }
  XY <- cbind(X, Y)
  use.ldl <- q.aux > n.latent
  # supernodal LL' factorizations (several times faster than simplicial
  # ones for large models), simplicial LDL' ones for auxiliary variables
  # (K is indefinite)
  L <- if (factor) pglmm_cholesky_M(M, use.ldl)
  setup <- list(
    n = n, p = p, q = n.latent, qa = q.aux, Z = Z, term.of.col = term.of.col,
    M = M, qx = Q.values, ax = A.values, wmap = wmap, ti = as.integer(term.of.col.all[rows.M + 1L]), tj = as.integer(term.of.col.all[cols.M + 1L]),
    ldl = use.ldl,
    mi = rows.M, mj = cols.M, ia = A.entries, Asym = Asym, amult = ifelse(rows.M[A.entries] == cols.M[A.entries], 1, 2),
    # the terms of the entries of the pattern of A, and their values times
    # their multiplicity, for the gradients (pglmm_sparse_ia_terms())
    ti.ia = as.integer(term.of.col.all[rows.M[A.entries] + 1L]), tj.ia = as.integer(term.of.col.all[cols.M[A.entries] + 1L]),
    wa.ia = ifelse(rows.M[A.entries] == cols.M[A.entries], 1, 2) * A.values[A.entries],
    wmap.ia = if (weights) wmap[A.entries, , drop = FALSE],
    cols = split(seq_len(n.latent), factor(term.of.col, levels = seq_along(terms))),
    L = L, inv.pos = if (factor) pglmm_sparse_inv_pos(L, rows.M[A.entries], cols.M[A.entries]),
    logdetQ = sum(vapply(terms, function(z) z$logdetQ, 1)) + logdetB,
    ZtXY = as.matrix(Matrix::crossprod(Z, prior.w * XY)), XYtXY = crossprod(XY, prior.w * XY),
    prior.w = prior.weights, wconst = if (is.null(prior.weights)) 0 else 0.5 * sum(log(prior.weights)),
    xA = x.scaling$A, x.ones = x.scaling$ones, logdetA = if (is.null(x.scaling)) 0 else x.scaling$logdetA, yc = Y.center
  )
  # dense factorizations when they are faster (pglmm_dense_choose())
  if (factor) pglmm_dense_choose(setup) else setup
}

# Entries of M^-1 (or of K^-1 with auxiliary variables) at the positions
# (i, j) (0-based) of M, from the factorization L of M (supernodal or
# simplicial): the selected inverse on the pattern of the factor (see
# src/sparse_inverse.cpp), which includes the pattern of M. It costs about as
# much as the factorization.
pglmm_sparse_inv_at <- function(L, i, j) {
  if (inherits(L, "pglmm_dense_factor")) return(pglmm_dense_inv_at(L, i, j))
  inv.perm <- integer(length(L@perm))
  inv.perm[L@perm + 1L] <- seq_along(L@perm) - 1L # position of each row of M in the factor
  if (methods::is(L, "dCHMsuper")) {
    sparse_inv_subset_super(L@super, L@pi, L@px, L@s, L@x, inv.perm[i + 1L], inv.perm[j + 1L])
  } else {
    sparse_inv_subset(L@p, L@i, L@x, L@nz, L@type[2] == 1L, inv.perm[i + 1L], inv.perm[j + 1L])
  }
}

# Positions in the slot x of a supernodal factorization L of the entries
# (i, j) of M (0-based), for sparse_inv_super_pos(); they depend only on the
# symbolic factorization (the same for all values of M). NULL for simplicial
# factorizations.
pglmm_sparse_inv_pos <- function(L, i, j) {
  if (!methods::is(L, "dCHMsuper")) return(NULL)
  inv.perm <- integer(length(L@perm))
  inv.perm[L@perm + 1L] <- seq_along(L@perm) - 1L
  sparse_inv_pos_super(L@super, L@pi, L@px, L@s, inv.perm[i + 1L], inv.perm[j + 1L])
}

# The terms (ti, tj) of the entries of the pattern of A = Z'Z (positions
# setup$ia of the pattern of M), and their values times their multiplicity
# (wa), as computed by pglmm_sparse_setup() (or here, for models fitted by
# earlier versions)
pglmm_sparse_ia_terms <- function(setup) {
  if (!is.null(setup$ti.ia)) return(list(ti = setup$ti.ia, tj = setup$tj.ia, wa = setup$wa.ia))
  A.entries <- setup$ia
  list(ti = as.integer(setup$ti[A.entries]), tj = as.integer(setup$tj[A.entries]), wa = setup$amult * setup$ax[A.entries])
}

# A v and A' v for a sparse matrix A: with C++ loops for dgCMatrix objects
# (the matrices Z and wmap of pglmm_sparse_setup()), which avoid the dispatch
# and conversions of the Matrix package in the inner loops; with the Matrix
# package otherwise
pglmm_spmv <- function(A, v) {
  if (inherits(A, "dgCMatrix")) {
    csc_mv_cpp(A@p, A@i, A@x, A@Dim[1], as.numeric(v))
  } else {
    as.vector(A %*% v)
  }
}

pglmm_sptmv <- function(A, v) {
  if (inherits(A, "dgCMatrix")) {
    csc_tmv_cpp(A@p, A@i, A@x, A@Dim[1], as.numeric(v))
  } else {
    as.vector(Matrix::crossprod(A, v))
  }
}

# A' B for a sparse matrix A and a dense matrix B (a base matrix), as above
pglmm_sptmm <- function(A, B) {
  if (inherits(A, "dgCMatrix")) {
    csc_tmm_cpp(A@p, A@i, A@x, A@Dim[1], B)
  } else {
    as.matrix(Matrix::crossprod(A, B))
  }
}

# Values of M = Q + Theta A Theta on its pattern, for the standard deviations
# theta of the terms, with the values A.values of A (Z'Z, or Z' W Z)
pglmm_sparse_mvals <- function(setup, theta, A.values = setup$ax) {
  sparse_mvals_cpp(setup$qx, as.numeric(A.values), as.integer(setup$ti), as.integer(setup$tj), as.numeric(theta))
}

# Entries of M^-1 on the pattern of A = Z'Z (positions setup$ia of the pattern
# of M), from a factorization L of M obtained from setup$L
# (pglmm_sparse_factor()), with the positions of setup$inv.pos when available
pglmm_sparse_inv_ia <- function(L, setup) {
  if (!is.null(setup$inv.pos) && !is.null(setup$L) && methods::is(L, "dCHMsuper")) {
    sparse_inv_super_pos(L@super, L@pi, L@px, L@s, L@x, setup$inv.pos)
  } else {
    pglmm_sparse_inv_at(L, setup$mi[setup$ia], setup$mj[setup$ia])
  }
}

# The number of operations of a factorization L (the sum of the squared numbers
# of entries of its columns; an approximation for the supernodal ones)
pglmm_factor_ops <- function(L) {
  if (methods::is(L, "dCHMsuper")) sum(diff(L@super) * as.numeric(diff(L@pi))^2) else sum(as.numeric(L@nz)^2)
}

# Factorization of M with its symbolic part. CHOLMOD orders the columns to have
# few entries in the factor (approximate minimum degree), and breaks the many
# ties of these matrices (one copy of the phylogeny per site) by the order in
# which the columns are given. With the columns of M in the reverse order (the
# internal nodes before the tips), the factor of models with nested terms
# usually needs 1.4 to 4 times fewer operations, and up to 20 times fewer
# (2000 species at 20 sites), but not always. So large matrices are ordered
# both ways, and the ordering with fewer operations is kept: it costs about one
# more evaluation of the likelihood. The permutation of the reversed matrix is
# written as one of M, so that update(L, M) and the other uses of L need
# nothing else.
pglmm_cholesky_M <- function(M, ldl = FALSE, min.ops = 1e7) {
  M@factors <- list() # not a factorization cached in M for other values of M@x
  L <- Matrix::Cholesky(M, perm = TRUE, LDL = ldl, super = !ldl)
  ops <- pglmm_factor_ops(L)
  if (ops < min.ops) return(L)
  reversed <- rev(seq_len(ncol(M)))
  L.reversed <- Matrix::Cholesky(Matrix::forceSymmetric(M[reversed, reversed]), perm = TRUE, LDL = ldl, super = !ldl)
  if (pglmm_factor_ops(L.reversed) >= ops) return(L)
  L.reversed@perm <- reversed[L.reversed@perm + 1L] - 1L
  L.reversed
}

# Factorization of M (with the values of setup$M replaced), from the symbolic
# factorization setup$L, which fitted models do not keep (pglmm_sparse_keep())
pglmm_sparse_factor <- function(setup, M) {
  if (isTRUE(setup$dense)) return(pglmm_dense_factor(setup, M))
  if (is.null(setup$L)) {
    pglmm_cholesky_M(M, isTRUE(setup$ldl))
  } else {
    Matrix::update(setup$L, M)
  }
}

# setup (pglmm_sparse_setup()) of the terms terms (with the fields fields) as
# kept in fitted models: only the parts it can be built from again
# (pglmm_setup_parts(), pglmm_fit_setup()), without the factorization, the
# matrix M and the maps of its entries, most of the size of the fits. (Those
# with reduced terms already have only the parts.)
pglmm_sparse_keep <- function(setup, terms, X, fields = list(), weights = FALSE, prior.weights = NULL) {
  if (!is.null(setup$parts)) return(setup)
  out <- pglmm_setup_parts(X, terms, fields, weights = weights, prior.weights = prior.weights)
  out$dense <- isTRUE(setup$dense) # (the choice of pglmm_dense_choose())
  out
}

# setup with the symbolic factorization L (computed again when it was dropped
# by pglmm_sparse_keep()), and the positions in L of the entries of M^-1
# needed by the gradients (pglmm_sparse_inv_ia())
pglmm_sparse_with_L <- function(setup) {
  if (is.null(setup$L) && !isTRUE(setup$dense)) {
    setup$L <- pglmm_sparse_factor(setup, setup$M)
    setup$inv.pos <- pglmm_sparse_inv_pos(setup$L, setup$mi[setup$ia], setup$mj[setup$ia])
  }
  setup
}

# M^-1 R, with the factorization L of M (or of K, with auxiliary variables)
pglmm_sparse_solve <- function(L, setup, R) {
  R <- as.matrix(R)
  if (inherits(L, "pglmm_dense_factor")) return(pglmm_dense_solve(L, R))
  if (setup$qa > setup$q) R <- rbind(R, matrix(0, setup$qa - setup$q, ncol(R)))
  out <- Matrix::solve(L, R, system = "A")
  out <- if (inherits(out, "dgeMatrix")) array(out@x, out@Dim) else as.matrix(out)
  if (setup$qa > setup$q) out[seq_len(setup$q), , drop = FALSE] else out
}

# r' M^-1 r of each column r of R: with M = P' L L' P, the sum of squares of L^-1 P r, i.e. one
# triangular solve instead of two (not for L D L' factors, nor with auxiliary columns)
pglmm_sparse_quad <- function(L, setup, R) {
  if (!inherits(L, "CHMfactor") || setup$qa > setup$q || L@type[2] != 1L) {
    return(colSums(R * pglmm_sparse_solve(L, setup, R)))
  }
  half <- Matrix::solve(L, Matrix::solve(L, R, system = "P"), system = "L")
  Matrix::colSums(half^2)
}

# Pieces of the likelihood for a value of theta (standard deviations of the
# random terms, relative to the residual standard deviation)
pglmm_sparse_eval <- function(theta, setup) {
  if (!is.null(setup$balanced)) return(pglmm_balanced_eval(theta, setup))
  M <- setup$M
  M@x <- pglmm_sparse_mvals(setup, theta)
  L <- pglmm_sparse_factor(setup, M)
  R <- theta[setup$term.of.col] * setup$ZtXY
  Minv.R <- pglmm_sparse_solve(L, setup, R)
  # G = [X Y]' V^-1 [X Y]
  G <- setup$XYtXY - crossprod(R, Minv.R)
  # log|det K| from D of the LDL' factorization (negative for auxiliary variables)
  logdetM <- if (isTRUE(setup$ldl)) {
    sum(log(abs(Matrix::diag(L))))
  } else {
    pglmm_factor_logdet(L)
  }
  c(list(L = L), pglmm_sparse_gls(G, setup), list(
    logdetV = logdetM - setup$logdetQ,
    U = Minv.R # M^-1 R, for the gradient
  ))
}

# The fixed effects and the residual sum of squares from G = [X Y]' V^-1 [X Y]
pglmm_sparse_gls <- function(G, setup) {
  p <- setup$p
  cols.X <- seq_len(p)
  XiVX <- G[cols.X, cols.X, drop = FALSE]
  XiVY <- G[cols.X, p + 1L]
  B.scaled <- solve(XiVX, XiVY)
  # (XiVX and B.scaled: for the centred and scaled Xs and Y of pglmm_sparse_setup();
  # B and logdetXiVX: for X and Y)
  list(
    B = pglmm_sparse_B(setup, B.scaled), Bs = B.scaled, XiVX = XiVX,
    logdetXiVX = as.numeric(determinant(XiVX)$modulus) -
      2 * (if (is.null(setup$logdetA)) 0 else setup$logdetA),
    rss = G[p + 1L, p + 1L] - sum(XiVY * B.scaled) # H' V^-1 H
  )
}

# The same function to minimize as pglmm_gaussian_LL_calc(), from the pieces
# evaluation of pglmm_sparse_eval() (NULL if the evaluation failed)
pglmm_sparse_LL_value <- function(evaluation, setup, REML) {
  if (is.null(evaluation) || !is.finite(evaluation$rss) || evaluation$rss <= 0) return(1e10)
  n <- setup$n
  p <- setup$p
  # prior weights: log|V| = log|V*| - sum(log(w)) (see pglmm_sparse_setup())
  wconst <- if (is.null(setup$wconst)) 0 else setup$wconst
  if (REML) {
    0.5 * ((n - p) * log(evaluation$rss / (n - p)) + evaluation$logdetV + (n - p) +
      evaluation$logdetXiVX) - wconst
  } else {
    0.5 * (n * log(evaluation$rss / n) + evaluation$logdetV + n) - wconst
  }
}

pglmm_sparse_LL <- function(theta, setup, REML, verbose = FALSE) {
  evaluation <- tryCatch(pglmm_sparse_eval(theta, setup), error = function(e) NULL)
  LL <- pglmm_sparse_LL_value(evaluation, setup, REML)
  if (verbose) show(c(LL, theta))
  LL
}

# sums of x by group g (integers 1 to k)
pglmm_sum_by <- function(x, g, k) {
  group_sum_cpp(as.numeric(x), as.integer(g), as.integer(k))
}

# Gradient of pglmm_sparse_LL() over theta (the standard deviations of the
# terms relative to the residual one), from evaluation = pglmm_sparse_eval(theta).
# With M = Q + Theta A Theta (A = Z'Z), d M / d theta_k = D_k A Theta +
# Theta A D_k (D_k: the indicator of the columns of term k), so that
#   d log|V| / d theta_k = tr(M^-1 dM_k),
# from the entries of M^-1 on the pattern of A (pglmm_sparse_inv_at()), and
# with G = [X Y]' V^-1 [X Y] = [X Y]'[X Y] - R' M^-1 R, R = Theta Z'[X Y],
# U = M^-1 R,
#   dG_k = - dR_k' U - U' dR_k + U' dM_k U,  dR_k = D_k Z'[X Y],
# from which the derivatives of the residual sum of squares and of
# log|X' V^-1 X| (REML). With s2, the gradient of minus the log-likelihood
# (up to a constant) at the residual variance s2 instead of its estimate
# (with the residual variance profiled out), for confint().
pglmm_sparse_LL_grad <- function(theta, setup, evaluation, REML, s2 = NULL, Minv.ia = NULL) {
  if (!is.null(setup$balanced)) return(pglmm_balanced_grad(theta, setup, evaluation, REML, s2))
  n <- setup$n
  p <- setup$p
  n.terms <- length(theta)
  cols.X <- seq_len(p)
  col.Y <- p + 1L
  entry.terms <- pglmm_sparse_ia_terms(setup)
  # (Minv.ia: the entries of M^-1 on the pattern of A, when already computed)
  if (is.null(Minv.ia)) Minv.ia <- pglmm_sparse_inv_ia(evaluation$L, setup)
  dlogdetM <- sparse_trace_terms_cpp(Minv.ia, entry.terms$wa, entry.terms$ti, entry.terms$tj,
                                     as.numeric(theta))
  U <- evaluation$U
  A.theta.U <- as.matrix(setup$Asym %*% (theta[setup$term.of.col] * U))
  B <- evaluation$Bs # (Xs and Y of pglmm_sparse_setup(), as setup$ZtXY)
  XiVX.inv <- if (REML) solve(evaluation$XiVX)
  vapply(seq_len(n.terms), function(k) {
    cols.k <- setup$cols[[k]]
    S <- crossprod(U[cols.k, , drop = FALSE], A.theta.U[cols.k, , drop = FALSE])
    E <- crossprod(setup$ZtXY[cols.k, , drop = FALSE], U[cols.k, , drop = FALSE])
    dG <- S + t(S) - E - t(E)
    dG.X <- dG[cols.X, cols.X, drop = FALSE]
    d.rss <- dG[col.Y, col.Y] - 2 * sum(dG[col.Y, cols.X] * B) + sum(B * (dG.X %*% B))
    inv.s2 <- if (is.null(s2)) (if (REML) n - p else n) / evaluation$rss else 1 / s2
    if (REML) {
      0.5 * (inv.s2 * d.rss + dlogdetM[k] + sum(XiVX.inv * dG.X))
    } else {
      0.5 * (inv.s2 * d.rss + dlogdetM[k])
    }
  }, 1)
}

# Approximate Hessian of pglmm_sparse_LL() over theta and the parameters of the
# fields (in the order of pglmm_field_par()), from evaluation =
# pglmm_sparse_eval(): the average information (Gilmour, Thompson and Cullis
# 1995; see also pglmm_laplace_curvature()) of the likelihood with the residual
# variance profiled out, s2 = rss / m (m = n, or n - p with REML):
#   I_kl = (q_k' P q_l / s2 - (q_k' P y) (q_l' P y) / (m s2^2)) / 2,
# with q_k = dV_k P y = Z c_k: c_k = 2 D_k v for theta_k and - Theta Q^-1 dQ v
# for the parameters of fields, v = M^-1 Theta Z' (y - X b). The products
# with q_k only need those of setup (A = Z'Z and Z'[X Y]) and one solve with M.
# NULL when it is not available for a field.
pglmm_sparse_LL_info <- function(theta, setup, evaluation, REML, fields = list()) {
  if (!is.null(setup$balanced)) return(pglmm_balanced_info(theta, setup, evaluation, REML))
  n.terms <- length(theta)
  p <- setup$p
  cols.X <- seq_len(p)
  B <- evaluation$Bs
  theta.col <- theta[setup$term.of.col]
  v <- evaluation$U[, p + 1L] - as.vector(evaluation$U[, cols.X, drop = FALSE] %*% B)
  c.terms <- vapply(seq_len(n.terms), function(k) {
    out <- numeric(setup$q)
    out[setup$cols[[k]]] <- 2 * v[setup$cols[[k]]]
    out
  }, numeric(setup$q))
  c.fields <- pglmm_field_directions(fields, setup, v)
  if (is.null(c.fields)) return(NULL)
  rhs.cols <- cbind(matrix(c.terms, ncol = n.terms), -theta.col * c.fields$Qi.dQv)
  AC <- as.matrix(setup$Asym %*% rhs.cols)
  R <- theta.col * AC
  XtC <- crossprod(setup$ZtXY, rhs.cols) # [X Y]' q
  # [X Y]' V^-1 q and q' V^-1 q
  XVq <- XtC - crossprod(evaluation$U, R)
  qVq <- crossprod(rhs.cols, AC) - crossprod(R, pglmm_sparse_solve(evaluation$L, setup, R))
  XVq.X <- XVq[cols.X, , drop = FALSE]
  qPq <- qVq - crossprod(XVq.X, solve(evaluation$XiVX, XVq.X))
  qPy <- XVq[p + 1L, ] - as.vector(crossprod(XVq.X, B))
  m <- if (REML) setup$n - p else setup$n
  s2 <- evaluation$rss / m
  0.5 * (qPq / s2 - tcrossprod(qPy) / (m * s2^2))
}

# Lower bound of the scaled variances optimized with analytic gradients:
# d/dv = d/dtheta / (2 theta) cannot be computed at theta = 0, but it is
# accurate for tiny theta (the limit at zero, to 1e-7 relative or better in
# our checks). Variances at this bound are reported as zero
# (pglmm_var_snap()).
pglmm_var_lb <- 1e-12

pglmm_var_snap <- function(v) {
  v[v <= pglmm_var_lb * (1 + 1e-8)] <- 0
  v
}

# Minimize the function fn of the scaled variances x with nlminb() and the
# analytic gradient gradient(x) (pglmm_laplace_optim(); it gives NA for the
# coordinates whose derivative is computed by finite differences). fn and gradient
# share the evaluation at x through an environment, so that the gradient does
# not refactorize. info: the approximate Hessian, if any.
pglmm_grad_optim <- function(fn, gradient, x0, lower, control, info = NULL) {
  pglmm_laplace_optim(fn, x0, lower, control, grad = gradient, info = info)
}

# random.effects of a model fitted with sparse = TRUE: the same structure as
# the random.effects of the default code (in the order of the parameters),
# without the (dense) covariance matrices; nested terms are given as
# list(1, sp, covar, site)
pglmm_sparse_random_effects <- function(terms, data) {
  lapply(terms, function(z) {
    f <- lapply(z$group, function(g) factor(data[[g]], levels = unique(as.character(data[[g]]))))
    group.names <- ifelse(z$phy, paste0(z$group, "__"), z$group)
    if (z$nested && length(z$group) == 1) { # phylo_only (pglmm_compare())
      out <- list(1, f[[1]], covar = NULL)
      names(out)[2] <- group.names
    } else if (z$nested) {
      out <- list(1, f[[1]], covar = NULL, f[[2]])
      names(out)[c(2, 4)] <- group.names
    } else {
      out <- list(if (z$lhs == "1") 1 else data[[z$lhs]], f[[1]], covar = NULL)
      names(out)[2] <- group.names
    }
    out
  })
}

# Fit a gaussian pglmm with the sparse precision matrix of the phylogeny
pglmm_engine_sparse_gaussian <- function(model) {
  dat <- model$data
  reltol <- pglmm_default_reltol("sparse", model)
  optimizer <- pglmm_sparse_optimizer(model)
  model.data <- pglmm_gaussian_data(model$formula, dat, model$re.parsed, model$phylo_only)
  formula.nobars <- model.data$formula.nobars
  dat <- model.data$data
  X <- model.data$X
  Y0 <- model.data$Y0
  offset.values <- model.data$offset
  Y <- model.data$Y
  n <- nrow(X)
  p <- ncol(X)
  prior.weights <- pglmm_prior_weights(dat) # weights of pglmm() (NULL if none)

  model.terms <- pglmm_sparse_model_terms(model$formula, dat, model$cov_ranef, model$standardize_cov,
                                          model$repulsion, model$phylo_only,
                                 model$re.terms, model.data$re, lazy = TRUE)
  term.list <- pglmm_cor_terms(model.terms$terms, model$cor.basis)
  n.terms <- length(term.list)
  nested <- model.terms$nested
  # (terms estimated with less random effects, see pglmm_reduce())
  make.setup <- function(z, factor = TRUE) pglmm_sparse_setup(X, Y, z, prior.weights = prior.weights, factor = factor)
  model.setup <- pglmm_reduce(term.list, make.setup)
  reduced <- model.setup$reduced
  setup <- model.setup$setup # (NULL if reduced)
  term.list <- model.setup$terms

  scale.factors <- pglmm_sparse_sf(term.list)
  # spatial terms (fields, see pglmm_field_terms()): their parameters (e.g.
  # the range) are optimized with the variances, and setup has the values of
  # their precision matrices at the estimates
  setup.u <- if (is.null(reduced)) setup else reduced$setup
  fields <- pglmm_field_terms(setup.u, if (is.null(reduced)) term.list else reduced$terms)
  if (length(fields) || !is.null(reduced)) {
    optim.result <- pglmm_field_gaussian_optim(setup.u, fields, scale.factors, pglmm_sparse_pairs(term.list), model$REML,
                                               model$s2.init, reltol, model$maxit, model$verbose, optimizer)
    # setup.u: the setup of the estimation; setup: that of the fit, for
    # reduced terms only its parts (pglmm_setup_parts())
    setup.par <- setup.u <- optim.result$setup
    fields <- optim.result$fields
    setup <- if (is.null(reduced)) setup.u else pglmm_setup_parts(X, term.list, fields, prior.weights = prior.weights)
  } else {
    optimize.theta <- function(setup) {
      pglmm_sparse_gaussian_optim(setup, scale.factors, pglmm_sparse_pairs(term.list), model$REML, model$s2.init,
                                  reltol, model$maxit, model$verbose, optimizer)
    }
    # (complete data with a nested term: without factorizations)
    balanced <- pglmm_balanced(setup, pglmm_balanced_structure(setup, term.list, dat), X, Y)
    optim.result <- optimize.theta(balanced)
    setup.par <- balanced
    if (!is.null(balanced$balanced)) {
      LL <- pglmm_sparse_LL(optim.result$theta, setup, model$REML)
      if (abs(LL - optim.result$LL) > 1e-7 * (1 + abs(LL))) {
        optim.result <- optimize.theta(setup)
        setup.par <- setup
      } else {
        optim.result$LL <- LL
      }
    }
  }
  theta <- optim.result$theta
  LL <- optim.result$LL
  # (1e10: the value of pglmm_sparse_LL_value() where the likelihood cannot
  # be evaluated, e.g. with a residual sum of squares of zero)
  if (!is.finite(LL) || LL >= 1e10) {
    phyr_abort("The likelihood of the gaussian model could not be evaluated at any value of the ",
               "variances (e.g. residuals of zero): check the response and the fixed effects.")
  }
  convcode <- optim.result$convcode
  conv.msg <- optim.result$conv.msg
  n.eval <- optim.result$n.eval
  evaluation <- pglmm_sparse_eval(theta, setup.u)

  s2resid <- evaluation$rss / (if (model$REML) n - p else n)
  B <- matrix(evaluation$B, ncol = 1, dimnames = list(colnames(X), NULL))
  # (with the uncertainty of the variances, ranges and correlations, see pglmm_par_cov())
  cov.given <- s2resid * solve(evaluation$XiVX)
  A <- if (is.null(setup.u$xA)) diag(p) else setup.u$xA
  par.cov <- pglmm_sparse_par_cov(setup.par, fields, theta, optim.result$field.par, scale.factors, model$REML)
  if (is.null(par.cov)) pglmm_warn_given()
  B.cov.scaled <- pglmm_scaled_bcov(A, if (is.null(par.cov)) cov.given else pglmm_add_par_cov(cov.given, par.cov))
  B.cov <- unname(A %*% B.cov.scaled$cov %*% t(A))
  B.cov.given <- unname(as.matrix(A %*% cov.given %*% t(A)))
  B.se <- matrix(sqrt(diag(B.cov)), ncol = 1)
  H <- Y - as.vector(X %*% B)
  # conditional modes of all levels and nodes: u = Theta M^-1 Theta Z'H
  th.col <- theta[setup.u$term.of.col]
  u <- th.col * as.vector(pglmm_sparse_solve(evaluation$L, setup.u,
    th.col * as.vector(Matrix::crossprod(setup.u$Z, (if (is.null(prior.weights)) 1 else prior.weights) * H))))
  if (!is.null(reduced)) u <- pglmm_field_expand(u, setup.u, setup, fields, reduced$terms)
  names(u) <- names(term.list)[setup$term.of.col]

  if (model$REML) {
    log.lik <- -0.5 * (n - p) * log(2 * pi) - LL
  } else {
    log.lik <- -0.5 * n * log(2 * pi) - LL
  }
  s2 <- s2resid * theta^2
  names(theta) <- names(s2) <- names(term.list)
  names(s2resid) <- "residual"
  ss <- c(theta, sqrt(s2resid))
  B.zscore <- B / B.se
  k <- p + n.terms + 1 + length(optim.result$field.par)
  if (!is.null(conv.msg)) {
    phyr_warn("The optimizer did not converge (", conv.msg,
              "). Estimates may be unreliable. Consider increasing maxit.")
  }

  # same structure as the random.effects of the default code (in the order of
  # the formula), without the (dense) covariance matrices; nested terms are
  # given as list(1, sp, covar, site)
  # (random.effects lists are stored as given, by pglmm_fit())
  random.effects <- pglmm_sparse_re_store(term.list, dat, model.terms, model$re.terms)

  results <- list(
    formula = formula.nobars, data = dat, family = "gaussian",
    random.effects = random.effects,
    B = B, B.se = B.se, B.cov = B.cov, B.cov.scaled = B.cov.scaled, B.cov.given = B.cov.given, B.zscore = B.zscore,
    B.pvalue = 2 * pnorm(abs(B.zscore), lower.tail = FALSE),
    ss = ss, s2n = if (any(nested)) s2[nested] else numeric(0),
    s2r = if (any(!nested)) s2[!nested] else numeric(0), s2resid = s2resid,
    scale_factors = pglmm_sparse_scale_factors(term.list, model.terms),
    logLik = log.lik, df = k, AIC = -2 * log.lik + 2 * k,
    BIC = -2 * log.lik + k * log(n),
    REML = model$REML, bayes = FALSE, s2.init = model$s2.init, B.init = NULL, Y = Y0, X = X, offset = offset.values,
    prior.weights = prior.weights,
    H = matrix(H, ncol = 1), mu = NULL, nested = list(), Zt = NULL, St = NULL,
    convcode = convcode, niter = n.eval,
    sparse = list(
      pre = pglmm_sparse_keep(setup, term.list, X, fields, prior.weights = prior.weights), u = u, theta = theta, formula.order = model.terms$formula.order,
      # for refits to new responses (pglmm_refitter())
      sf = scale.factors, pairs = pglmm_sparse_pairs(term.list),
      control = list(reltol = reltol, maxit = model$maxit, optimizer = optimizer),
      terms = pglmm_sparse_keep_terms(term.list),
      fields = if (length(fields)) pglmm_field_keep(fields, !is.null(reduced)),
      reduced = !is.null(reduced) # (pglmm_field_restore_reduced())
    ),
    # spatial terms: their ranges (estimated or fixed), and the parameters
    # estimated (e.g. the log range)
    spatial = if (length(fields)) pglmm_field_summary(fields, optim.result$field.par),
    # (and in sparse, what refits and profiles need of them: pglmm_field_restore())
    par.cov = pglmm_keep_par_cov(par.cov, cov.given, A),
    cov_ranef_updated = model.terms$cov_ranef_updated
  )
  results <- new_communityPGLMM(results, "sparse_gaussian")
  results
}

# s2.init of the sparse and Laplace code, with one value per random term (n.re):
# a single value is recycled, other lengths are an error
pglmm_s2_init <- function(s2.init, n.re, has.resid = FALSE) {
  # gaussian models (has.resid = TRUE), parameterized with the ratios of the
  # variances to the residual variance: n.re + 1 values are those of ss^2 of a
  # fit (the ratios, then the residual variance, which is not used)
  if (has.resid && length(s2.init) == n.re + 1 && n.re > 0) return(s2.init[seq_len(n.re)])
  if (length(s2.init) != 1 && length(s2.init) != n.re) {
    phyr_abort("s2.init should have one value, or one value per random term (", n.re, ")",
               if (has.resid) paste0(" (or ", n.re + 1, " values, as ss^2 of a fit, whose last one is not used)"),
               "; it has ", length(s2.init), ".")
  }
  rep_len(s2.init, n.re)
}

# Scale factors of the terms, by which their variances are multiplied for the
# optimization: the mean diagonal of their standardized covariance matrices,
# times the mean square of the covariate of random slopes, i.e. the variances
# of the values of the terms (with a covariate in small units, e.g. a sd of
# 1e-6, the variance of its slope is very large, and the optimizer stayed at
# zero, with a log-likelihood 38 to 250 units below the maximum)
pglmm_sparse_sf <- function(terms) {
  scale.factors <- vapply(terms, function(z) z$mean.diag * pglmm_rms(z$Z)^2, 1)
  scale.factors[!is.finite(scale.factors) | scale.factors <= 0] <- 1
  scale.factors
}

# Maximization of the profiled (restricted) likelihood of a gaussian model
# over the standard deviations theta of its terms (relative to the residual
# one), from setup (pglmm_sparse_setup(), with its symbolic factorization L),
# the scale factors scale.factors of the terms (pglmm_sparse_sf()) and their pairs
# (pglmm_sparse_pairs()). s2.init: the starting values of theta^2 (NULL: the
# default). Returns theta, the minimized function LL, the convergence code and
# message (NULL if it converged) and the number of evaluations. Used by
# pglmm_engine_sparse_gaussian() and pglmm_refitter().
pglmm_sparse_gaussian_optim <- function(setup, scale.factors, pairs, REML, s2.init = NULL, reltol = 1e-10,
                                        maxit = 500, verbose = FALSE, optimizer = "nlminb") {
  n.terms <- length(scale.factors)
  if (optimizer %in% c("nlminb", "lbfgs")) {
    # Default: nlminb() with the analytic gradient (pglmm_sparse_LL_grad()),
    # on the scale of the variances (relative to the residual variance)
    # multiplied by the scale factors of their terms (as method = "Laplace"),
    # with a lower bound of zero: the likelihood is a smooth function of the
    # variances, with a derivative at zero that tells whether a variance should
    # be larger. The derivative of a variance at (nearly) zero is computed by
    # finite differences (d/dv = d/dtheta / (2 theta) is not defined there).
    var.init <- if (is.null(s2.init)) rep(1, n.terms) else pglmm_s2_init(s2.init, n.terms, has.resid = TRUE) * scale.factors
    cache <- new.env(parent = emptyenv())
    fn <- function(v) {
      theta <- sqrt(pmax(v, 0) / scale.factors)
      cache$ev <- NULL # (frees the previous factorization before the next one)
      evaluation <- tryCatch(pglmm_sparse_eval(theta, setup), error = function(e) NULL)
      cache$v <- v
      cache$theta <- theta
      cache$ev <- evaluation
      LL <- pglmm_sparse_LL_value(evaluation, setup, REML)
      if (verbose) show(c(LL, theta))
      LL
    }
    gradient <- function(v) {
      if (!identical(cache$v, v)) fn(v)
      if (is.null(cache$ev)) return(rep(NA_real_, n.terms))
      grad <- pglmm_sparse_LL_grad(cache$theta, setup, cache$ev, REML) / (2 * cache$theta * scale.factors)
      grad[!is.finite(grad)] <- NA
      grad
    }
    information <- function(v) {
      if (!identical(cache$v, v)) fn(v)
      if (is.null(cache$ev)) return(NULL)
      pglmm_sparse_LL_info(cache$theta, setup, cache$ev, REML) * tcrossprod(1 / (2 * cache$theta * scale.factors))
    }
    ctrl <- list(rel.tol = reltol, eval.max = maxit, iter.max = maxit)
    lower <- rep(pglmm_var_lb, n.terms)
    run <- function(x, iter.max = maxit) {
      pglmm_grad_optim(fn, gradient, pmax(x, lower), lower, modifyList(ctrl, list(iter.max = iter.max)),
                       info = information)
    }
    corner.fit <- pglmm_optim_small_residual(run, pglmm_optim_corners(run, var.init, pairs))
    n.eval <- corner.fit$evaluations[["function"]]
    theta <- sqrt(pglmm_var_snap(corner.fit$par) / scale.factors)
    LL <- pglmm_sparse_LL(theta, setup, REML)
    convcode <- corner.fit$convergence
    conv.msg <- if (convcode != 0) paste0("nlminb: ", corner.fit$message)
  } else {
    theta0 <- if (is.null(s2.init)) rep(1, n.terms) else sqrt(pglmm_s2_init(s2.init, n.terms, has.resid = TRUE))
    # Derivative-free optimizers from nloptr: Subplex, Nelder-Mead and BOBYQA.
    # The likelihood depends on theta^2 only, so there are no bounds and
    # abs(theta) is used (with a lower bound of zero, Nelder-Mead often stops at
    # theta = 0); BOBYQA keeps the bound of zero, as in lme4. Derivative-free
    # optimizers can stop too early on a flat likelihood surface, so the
    # optimizer is restarted from the solution until there is no improvement.
    # In a comparison with 72 simulated data sets (nested and non-nested
    # terms, small to large), Subplex with a tolerance of 1e-8 and restarts
    # reached the best likelihood found by any method (to 1e-4) in all of them;
    # Nelder-Mead and BOBYQA did not in about half of them (shortfalls up to
    # 0.2 log-likelihood units).
    nlopt_algor <- switch(optimizer,
      "bobyqa" = "NLOPT_LN_BOBYQA", "nelder-mead-nlopt" = , "Nelder-Mead" = "NLOPT_LN_NELDERMEAD",
      "NLOPT_LN_SBPLX"
    )
    lower.bound <- if (nlopt_algor == "NLOPT_LN_BOBYQA") rep(0, n.terms)
    opts <- list(algorithm = nlopt_algor, ftol_rel = reltol, ftol_abs = reltol,
                 xtol_rel = 1e-6, maxeval = maxit)
    n.eval <- 0
    corner.fit <- NULL
    for (i.start in 1:10) {
      nlopt.fit <- nloptr::nloptr(
        x0 = if (is.null(corner.fit)) theta0 else corner.fit$solution, eval_f = pglmm_sparse_LL, lb = lower.bound,
        opts = opts, setup = setup, REML = REML, verbose = verbose
      )
      n.eval <- n.eval + nlopt.fit$iterations
      done <- !is.null(corner.fit) && corner.fit$objective - nlopt.fit$objective < 1e-7 * (abs(corner.fit$objective) + 1)
      if (is.null(corner.fit) || nlopt.fit$objective < corner.fit$objective) corner.fit <- nlopt.fit
      if (done) break
    }
    theta <- abs(corner.fit$solution)
    LL <- corner.fit$objective
    convcode <- corner.fit$status
    conv.msg <- if (convcode >= 5 || convcode < 0) paste0(optimizer, ", nloptr status = ", convcode)
    # (convcode 0 for success with all optimizers: nloptr's 1-4)
    if (convcode >= 1 && convcode <= 4) convcode <- 0
  }
  list(theta = theta, LL = LL, convcode = convcode, conv.msg = conv.msg, n.eval = n.eval)
}

# The value of sparse = NULL (the default of pglmm()): TRUE when the sparse
# code supports the model, i.e. with random terms in the formula or
# random.effects (pglmm_fit() uses the dense code if a covariance matrix of the
# observations in random.effects is singular), also with bayes = TRUE and
# repulsion = TRUE (see phylo_repulsion_kirchhoff()); FALSE otherwise, and for
# nested terms of slopes (x|sp__@site) with bayes = TRUE, which only the dense
# code fits
pglmm_sparse_default <- function(formula, random.effects, bayes = FALSE) {
  if (!is.null(random.effects)) return(TRUE)
  bars <- reformulas::findbars(formula)
  # nested terms of slopes (x|sp__@site) need the dense code
  nested.slope <- vapply(bars, function(b) {
    lhs <- gsub(" ", "", deparse1(b[[2]]))
    group <- deparse1(b[[3]])
    # (sp__:site is the same as sp__@site)
    nested <- grepl("@", group, fixed = TRUE) || grepl("__", group, fixed = TRUE) && grepl(":", group, fixed = TRUE)
    nested && !lhs %in% c("1", "0+1", "1+0")
  }, TRUE)
  length(bars) > 0 && !(bayes && any(nested.slope))
}

# Stop for the methods that are not available yet for the sparse path
pglmm_sparse_stop <- function(object, what) {
  if (!is.null(object$sparse)) {
    phyr_abort(what, " is not available yet for models fitted with sparse = TRUE or method = \"Laplace\".")
  }
  invisible(NULL)
}

# The inverse V^-1 of the marginal covariance matrix of a model fitted with
# sparse = TRUE or method = "Laplace", from the Woodbury identity: with
# V = D + Z Theta Q^-1 Theta Z' (gaussian models: V = s2resid (I + Z Theta
# Q^-1 Theta Z'), Theta relative to the residual standard deviation; binomial
# and poisson models: D = diag(1 / wt), wt = w / (1 + s2_obs w), with the
# working weights w of PQL or the observed information at the mode for the
# Laplace approximation, and the variance s2_obs of 1|obs, if any),
#   V^-1 = c (Dw - Dw Z Theta M^-1 Theta Z' Dw),
# with the matrix M = Q + Theta Z' Dw Z Theta of the fit (c = 1 / s2resid and
# Dw = I for gaussian models; c = 1 and Dw = diag(wt) otherwise). Returns the
# pieces of pglmm_sparse_iV_mult() and pglmm_sparse_iV_diag().
# (setup: that of all the nodes of the terms, or of the reduced terms, which
# have the same V, see pglmm_likelihood_setup())
# (with correlated slopes of covariates far from zero: for the covariates minus their means,
# which have the same V)
pglmm_sparse_iV_pieces <- function(object, setup = NULL) {
  if (is.null(setup)) {
    object <- pglmm_cor_centered(object)
    setup <- pglmm_likelihood_setup(object)
  }
  sp <- object$sparse
  if (!is.null(object$samp_var)) {
    # known sampling variances: D = diag(v + s2_e), Theta absolute
    evaluation <- pglmm_sv_weval(object)
    list(pre = setup, L = evaluation$L, thc = evaluation$th[setup$term.of.col], dw = evaluation$wt, c = 1)
  } else if (object$family == "gaussian") {
    evaluation <- pglmm_sparse_eval(sp$theta, setup)
    w.prior <- if (is.null(setup$prior.w)) rep(1, nrow(object$X)) else setup$prior.w
    list(pre = setup, L = evaluation$L, thc = sp$theta[setup$term.of.col], dw = w.prior,
         c = 1 / as.numeric(object$s2resid))
  } else {
    evaluation <- pglmm_fit_weval(object, setup)
    list(pre = setup, L = evaluation$L, thc = evaluation$th[setup$term.of.col], dw = evaluation$wt, c = 1)
  }
}

# The pieces of pglmm_sparse_weval() at the estimates of a binomial, poisson, ... fit, with
# its weights w. With 1|obs integrated out in the family (zero-inflated models), w is already that of the
# integrated density, with nothing left to do for 1|obs
pglmm_fit_weval <- function(object, setup) {
  sp <- object$sparse
  integrated <- pglmm_obs_is_integrated(object)
  sd.terms <- if (integrated) object$ss[-length(object$ss)] else object$ss
  pglmm_sparse_weval(sd.terms, setup, sp$w, object$X, sp$has.obs && !integrated, full = TRUE)
}

# Whether the 1|obs of a fit is integrated out in its family
pglmm_obs_is_integrated <- function(object) {
  isTRUE(object$sparse$has.obs) && object$family %in% pglmm_obs_integrated_families
}

# V^-1 R (pieces parsed.cov of pglmm_sparse_iV_pieces())
pglmm_sparse_iV_mult <- function(parsed.cov, R) {
  DR <- parsed.cov$dw * as.matrix(R)
  S <- pglmm_sparse_solve(parsed.cov$L, parsed.cov$pre, parsed.cov$thc * as.matrix(Matrix::crossprod(parsed.cov$pre$Z, DR)))
  parsed.cov$c * (DR - parsed.cov$dw * as.matrix(parsed.cov$pre$Z %*% (parsed.cov$thc * S)))
}

# diag(V^-1) = c (dw - dw^2 diag(Z Theta M^-1 Theta Z'))
pglmm_sparse_iV_diag <- function(parsed.cov) {
  parsed.cov$c * (parsed.cov$dw - parsed.cov$dw^2 * pglmm_sparse_diag_ZMiZ(parsed.cov$pre, parsed.cov$L, parsed.cov$thc))
}

# diag(Z Theta M^-1 Theta Z'): for each row of Z, the sum over the pairs of
# its nonzero columns (j, k) of Z_ij thc_j (M^-1)_jk thc_k Z_ik, with the
# entries of M^-1 from the selected inverse (the pairs are on the pattern of
# Z'Z, and thus of the factor of M)
pglmm_sparse_diag_ZMiZ <- function(setup, L, thc) {
  Zt.csc <- as(Matrix::t(setup$Z), "CsparseMatrix") # column i: row i of Z
  Zt.csc@x <- Zt.csc@x * thc[Zt.csc@i + 1L]
  pglmm_sparse_quad_rows(Zt.csc, L)
}

# diag(E M^-1 E') for the rows of a sparse matrix E, given as its transpose Et
# (a CsparseMatrix with q rows, column i: row i of E), whose pairs of nonzero
# columns in each row are on the pattern of M: from the entries of M^-1 of the
# selected inverse (factorization L of M)
pglmm_sparse_quad_rows <- function(Et, L) {
  n <- ncol(Et)
  n.per.row <- diff(Et@p)
  row.index <- rep.int(seq_len(n), n.per.row)
  col.index <- Et@i # 0-based
  x <- Et@x
  if (!length(x)) return(numeric(n))
  nn <- length(x)
  a <- b <- vector("list", max(n.per.row))
  for (k in seq_len(max(n.per.row)) - 1L) { # pairs of the nonzeros k apart in the same row
    t1 <- seq_len(nn - k)
    t1 <- t1[row.index[t1] == row.index[t1 + k]]
    a[[k + 1L]] <- t1
    b[[k + 1L]] <- t1 + k
  }
  mult <- rep(c(1, rep(2, length(a) - 1L)), lengths(a))
  a <- unlist(a)
  b <- unlist(b)
  z <- pglmm_sparse_inv_at(L, col.index[a], col.index[b])
  pglmm_sum_by(mult * x[a] * x[b] * z, row.index[a], n)
}

# Conditional modes of the random effects of a model fitted with sparse = TRUE,
# in the same format (and order of terms) as pglmm_cond_modes(). With
# nodes = TRUE, the estimates of the internal nodes of the phylogeny are
# included for non-nested phylogenetic terms. For nested terms, the estimates
# are those of the combinations of levels in the data.
# var(u | y) = s2resid * Theta M^-1 Theta (gaussian models; for binomial and
# poisson models, Theta M^-1 Theta, with M for the final working weights).
# The observation-level term 1|obs of binomial and poisson models has the
# estimates s2_obs V^-1 H, with var = s2_obs - s2_obs^2 diag(V^-1).
pglmm_cond_modes_sparse <- function(object, condVar = FALSE, nodes = FALSE) {
  sp <- object$sparse
  if (condVar && !is.null(object$sparse$cor.first)) {
    # correlated slopes of a covariate far from zero: the standard errors from the fit for the
    # covariate minus its mean (below, also those of the intercepts at zero)
    out <- pglmm_cond_modes_sparse(object, nodes = nodes)
    with.se <- pglmm_cond_modes_sparse(pglmm_cor_centered(object), condVar = TRUE, nodes = nodes)
    for (k in names(out)) out[[k]]$se <- with.se[[k]]$se
    return(out)
  }
  reduced <- if (condVar && !is.null(sp$pre$parts)) pglmm_field_restore_reduced(object, start = "fit")
  if (!is.null(reduced)) {
    # the standard errors with the reduced terms of the fit, which have all the
    # levels and combinations reported (the setup of the whole terms can be
    # much larger)
    out <- pglmm_cond_modes_sparse(object, nodes = nodes)
    object$sparse$pre <- reduced$setup
    object$sparse$terms <- pglmm_sparse_keep_terms(reduced$terms)
    object$sparse$u <- numeric(reduced$setup$q)
    with.se <- pglmm_cond_modes_sparse(object, condVar = TRUE, nodes = nodes)
    for (k in setdiff(names(out), "1|obs")) out[[k]]$se <- with.se[[k]]$se
    if ("1|obs" %in% names(out)) out[["1|obs"]] <- with.se[["1|obs"]]
    return(out)
  }
  setup <- if (condVar) pglmm_fit_setup(object) else sp$pre
  glmm <- object$family != "gaussian"
  has.sv <- !is.null(object$samp_var)
  evaluation <- NULL
  if (condVar) {
    evaluation <- if (has.sv) {
      pglmm_sv_weval(object)
    } else if (glmm) {
      pglmm_fit_weval(object, setup)
    } else {
      pglmm_sparse_eval(sp$theta, setup)
    }
  }
  # columns of each term in u, and the ones to report
  col.offset <- match(seq_along(sp$terms), setup$term.of.col) - 1L
  pick <- lapply(seq_along(sp$terms), function(k) {
    z <- sp$terms[[k]]
    n.cols.k <- sum(setup$term.of.col == k)
    if (isTRUE(z$nested)) {
      z$pick
    } else if (!is.null(z$A.levels)) {
      integer(0) # (spatial fields: their sites, from the nodes, see pglmm_field_cond_modes())
    } else if (z$phy) {
      c(z$level.order, if (nodes) setdiff(seq_len(n.cols.k), z$level.order))
    } else {
      seq_len(n.cols.k)
    }
  })
  se <- NULL
  q.aux <- if (is.null(setup$qa)) setup$q else setup$qa
  # x' M^-1 x for the columns x of E (q.aux rows): with M = P'LDL'P (D = I for an
  # LL' factorization; M is the top block of K with auxiliary variables),
  # x' M^-1 x = v' D^-1 v with v = L^-1 P x
  quad_Mi <- function(E) {
    if (inherits(evaluation$L, "pglmm_dense_factor")) return(pglmm_dense_quad(evaluation$L, E))
    W <- Matrix::solve(evaluation$L, Matrix::solve(evaluation$L, E, system = "P"), system = "L")
    Matrix::colSums(W * Matrix::solve(evaluation$L, W, system = "D"))
  }
  # selected inverse of M; the solves of quad_Mi() for models fitted with
  # earlier versions (without the pattern of A)
  selinv <- condVar && !is.null(setup$ia)
  if (condVar) {
    # diagonal of M^-1 for these columns (in chunks of columns to limit memory
    # without the selected inverse)
    need <- sort(unique(unlist(Map(`+`, col.offset, pick))))
    diag.Minv <- numeric(setup$q)
    if (selinv) {
      diag.Minv[need] <- pglmm_sparse_inv_at(evaluation$L, need - 1L, need - 1L)
    } else {
      for (idx in split(need, ceiling(seq_along(need) / 500))) {
        diag.Minv[idx] <- quad_Mi(Matrix::sparseMatrix(i = idx, j = seq_along(idx), x = 1,
                                                 dims = c(q.aux, length(idx))))
      }
    }
    s2 <- if (glmm) 1 else pglmm_gaussian_scale(object)
    se <- sp$theta[setup$term.of.col] * sqrt(s2 * pmax(diag.Minv, 0))
    for (nm in names(sp$cor.origin)) {
      # the intercepts at zero, b0 - m b1, with b0 those at the mean m of the covariate
      k <- match(pglmm_cor_pairs(object)[[nm]], vapply(sp$terms, function(z) z$name, ""))
      m <- sp$cor.origin[[nm]]
      cols <- col.offset[k[1]] + pick[[k[1]]]
      slopes <- col.offset[k[2]] + pick[[k[1]]]
      covariance <- s2 * prod(sp$theta[k]) * pglmm_sparse_inv_at(evaluation$L, cols - 1L, slopes - 1L)
      se[cols] <- sqrt(pmax(se[cols]^2 - 2 * m * covariance + m^2 * se[slopes]^2, 0))
    }
  }
  out <- lapply(seq_along(sp$terms), function(k) {
    z <- sp$terms[[k]]
    if (!is.null(z$A.levels)) return(pglmm_field_cond_modes(z, sp, setup, col.offset[k], evaluation, condVar, object))
    if (isTRUE(z$nested)) {
      d <- z$labels
    } else {
      d <- data.frame(z$labels[pick[[k]]], stringsAsFactors = FALSE)
      names(d) <- z$group
    }
    cols <- col.offset[k] + pick[[k]]
    d$estimate <- sp$u[cols]
    if (condVar) d$se <- se[cols]
    d
  })
  names(out) <- names(sp$terms)
  # in the order of the terms in the formula
  if (!is.null(sp$formula.order)) out <- out[sp$formula.order]
  if (isTRUE(sp$has.obs)) {
    obs <- rownames(object$X)
    if (is.null(obs)) obs <- seq_len(nrow(object$X))
    d <- data.frame(obs = obs, stringsAsFactors = FALSE)
    d$estimate <- sp$u.obs
    if (condVar) {
      # diag(V^-1) = wt - wt^2 diag(Z Theta M^-1 Theta Z'): for each row, the
      # sum over the pairs of its columns, from the entries of M^-1 on the
      # pattern of Z'Z (wmap gives the products of the values of Z of these
      # pairs), or solves in chunks of rows
      s2.obs <- object$ss[[length(object$ss)]]^2
      if (selinv) {
        A.entries <- setup$ia
        th <- sp$theta
        z <- pglmm_sparse_inv_ia(evaluation$L, setup)
        dZ <- as.vector(Matrix::crossprod(setup$wmap.ia, setup$amult * z * th[setup$ti[A.entries]] * th[setup$tj[A.entries]]))
      } else {
        Et <- Matrix::t(setup$Z) * sp$theta[setup$term.of.col]
        if (q.aux > setup$q) Et <- rbind(Et, Matrix::Matrix(0, q.aux - setup$q, ncol(Et), sparse = TRUE))
        n <- ncol(Et)
        dZ <- numeric(n)
        for (idx in split(seq_len(n), ceiling(seq_len(n) / 500))) {
          dZ[idx] <- quad_Mi(Et[, idx, drop = FALSE])
        }
      }
      # (integrated out in the family, with prior weights: the weight of one copy of the row)
      w.obs <- evaluation$wt
      if (pglmm_obs_is_integrated(object) && !is.null(pglmm_laplace_wt(object))) w.obs <- w.obs / pglmm_laplace_wt(object)
      dV <- w.obs - w.obs^2 * dZ
      d$se <- sqrt(pmax(s2.obs - s2.obs^2 * dV, 0))
    }
    out[["1|obs"]] <- d
  }
  out
}


# ---- steps shared by the engines of the sparse code ----
# (pglmm_engine_sparse_gaussian(), pglmm_engine_sparse_sv(),
# pglmm_engine_sparse_pql() and pglmm_engine_laplace())

# The data of the gaussian models: the rows with values of all the variables
# (response, fixed effects, random terms), the model matrix X, the response
# Y0, the offset (NULL if none), and the response the model is fitted to,
# Y = Y0 - offset; parsed.re: the parsed random terms
pglmm_gaussian_data <- function(formula, data, re.parsed, phylo_only) {
  formula.nobars <- pglmm_nobars(formula)
  parsed.re <- if (is.null(re.parsed)) pglmm_parse_re(formula, data, phylo_only = phylo_only) else re.parsed
  data <- data[pglmm_complete_rows(formula, data, parsed.re$vars), , drop = FALSE]
  mframe <- model.frame(formula.nobars, data = data, na.action = NULL)
  X <- model.matrix(attr(mframe, "terms"), data = mframe)
  Y0 <- as.numeric(model.response(mframe))
  offset.values <- model.offset(mframe)
  if (!is.null(offset.values)) offset.values <- as.numeric(offset.values)
  list(formula.nobars = formula.nobars, data = data, re = parsed.re, X = X, Y0 = Y0, offset = offset.values,
       Y = if (is.null(offset.values)) Y0 else Y0 - offset.values)
}

# The random terms: those of pglmm_sparse_terms() for the terms of the
# formula, or those of random.effects lists (re.terms, from
# pglmm_sparse_terms_re()); with nested, whether each term is nested
pglmm_sparse_model_terms <- function(formula, data, cov_ranef, standardize_cov, repulsion,
                                     phylo_only, re.terms, re.parsed, lazy = FALSE) {
  model.terms <- if (is.null(re.terms)) {
    pglmm_sparse_terms(formula, data, cov_ranef, standardize_cov, repulsion, phylo_only,
                       re.parsed = re.parsed, lazy = lazy)
  } else {
    re.terms
  }
  model.terms$nested <- vapply(model.terms$terms, function(z) z$nested, TRUE)
  model.terms
}

# random.effects of the results: the same structure as those of the default
# code, in the order of the formula (pglmm_sparse_random_effects()), with 1|obs;
# NULL for random.effects lists, which pglmm_fit() stores as given
pglmm_sparse_re_store <- function(terms, data, model.terms, re.terms, has.obs = FALSE) {
  random.effects <- if (is.null(re.terms)) pglmm_sparse_random_effects(terms, data)[model.terms$formula.order]
  if (has.obs) random.effects[["1|obs"]] <- list(Matrix::Diagonal(nrow(data)))
  random.effects
}

# The scale factors of the variances (the mean diagonal of the covariance
# matrices), in the order of the formula, with 1 for 1|obs
pglmm_sparse_scale_factors <- function(terms, model.terms, has.obs = FALSE) {
  c(vapply(terms, function(z) z$mean.diag, 1)[model.terms$formula.order], if (has.obs) c("1|obs" = 1))
}

# What the methods need of each term (its name, grouping variables,
# phylogeny, levels, ...), without its matrices
pglmm_sparse_keep_terms <- function(terms) {
  lapply(terms, function(z) {
    z[intersect(c("name", "group", "phy", "nested", "labels", "n.levels", "level.order", "pick", "A.levels",
                  "col.labels"), names(z))]
  })
}

# The pairs (i <= j, 0-based columns) of the nonzeros of each row of Z, with
# their row and the product of their values: the entries of the upper
# triangle of Z' W Z = sum over the rows of w times these products (each
# unordered pair once)
pglmm_sparse_row_pairs <- function(Z) {
  Zt <- Matrix::t(as(as(Z, "generalMatrix"), "CsparseMatrix")) # (columns: the rows of Z)
  n.per.row <- diff(Zt@p)
  row.index <- rep.int(seq_along(n.per.row), n.per.row)
  col.index <- Zt@i
  x <- Zt@x
  nn <- length(x)
  index.pairs <- lapply(seq_len(max(c(0L, n.per.row))) - 1L, function(k) { # nonzeros k apart in the same row
    first <- seq_len(nn - k)
    first <- first[row.index[first] == row.index[first + k]]
    list(a = first, b = first + k)
  })
  a <- unlist(lapply(index.pairs, `[[`, "a"))
  b <- unlist(lapply(index.pairs, `[[`, "b"))
  list(i = pmin(col.index[a], col.index[b]), j = pmax(col.index[a], col.index[b]), row = row.index[a], x = x[a] * x[b])
}
