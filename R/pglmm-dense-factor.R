# Dense factorizations ----
#
# When the Cholesky factor of M is nearly dense (e.g. with species crossed
# with sites: every species at every site couples all their columns), dense
# factorizations (LAPACK, with the BLAS of R) are much faster than CHOLMOD's
# supernodal ones, and the full inverse than the selected one (crossed model
# of 200 species and 1000 sites, 1598 columns: 0.012 vs 0.17 s for the
# factorization, 0.035 vs 0.35 s with the inverse). pglmm_sparse_setup() then
# sets dense = TRUE and keeps the positions of the values of M in a dense
# matrix (dense.idx) instead of the symbolic factorization; the factorization
# (pglmm_sparse_factor()) is an object of class "pglmm_dense_factor", which
# pglmm_sparse_solve(), pglmm_sparse_inv_at() and pglmm_factor_logdet() take.
# Not for models with auxiliary variables (LDL' factorizations of indefinite
# matrices).

# The elapsed time of f(), without the garbage collection that system.time()
# runs first (it took most of the time of the fits of small models: 0.05 s,
# more with many packages loaded); the shortest of two for short times, in
# which a garbage collection can happen
pglmm_time_of <- function(f) {
  elapsed <- system.time(f(), gcFirst = FALSE)[["elapsed"]]
  if (elapsed >= 0.005 && elapsed < 0.1) elapsed <- min(elapsed, system.time(f(), gcFirst = FALSE)[["elapsed"]])
  elapsed
}

# setup of pglmm_sparse_setup() with dense factorizations (dense = TRUE, the
# positions dense.idx of the values of M in a dense matrix, no symbolic
# factorization) when they are faster. The time of CHOLMOD's factorization and
# selected inverse depends on the structure of the factor as well as on its
# number of operations (in our benchmarks of species crossed with sites, at
# the same number of operations relative to a dense factorization, the times
# differed 100-fold with the sizes of the supernodes), so both are timed once
# (the factorization and the entries of M^-1 of one evaluation), for the
# candidates: matrices of at most getOption("phyr.dense.max", 4000) columns
# (three dense matrices of 128 MB) whose factor needs at least 4.5% of the
# operations of a dense one (dense ones were never faster below 5.4% in
# those benchmarks, and timing them costs about two evaluations), and whose sparse evaluation takes at least 5 ms.
# Dense ones are used when they take less than 80% of the time (in those
# benchmarks: crossed models with every species at every site, e.g. 3.5 times
# faster with 100 species and 500 sites, 6.8 times with 200 and 1000; never
# with 10% or 30% of the species at each site). options(phyr.dense = TRUE)
# uses them for every candidate of at most phyr.dense.max columns,
# phyr.dense = FALSE never. Not for models with auxiliary variables (LDL'
# factorizations of indefinite matrices).
pglmm_dense_choose <- function(setup) {
  setup$dense <- FALSE
  choice <- getOption("phyr.dense", NA)
  L <- setup$L
  n.all <- setup$qa
  if (isFALSE(choice) || isTRUE(setup$ldl) || n.all < 2 || n.all > getOption("phyr.dense.max", 4000) ||
      !methods::is(L, "dCHMsuper")) {
    return(setup)
  }
  use.dense <- isTRUE(choice)
  if (!use.dense) {
    n.cols <- diff(L@super)
    n.rows <- diff(L@pi)
    ops <- sum(vapply(seq_along(n.cols), function(k) sum((n.rows[k] - seq_len(n.cols[k]) + 1)^2), 1))
    if (ops < 0.045 * n.all^3 / 3) return(setup)
    M <- setup$M
    time.sparse <- pglmm_time_of(function() pglmm_sparse_inv_ia(Matrix::update(L, M), setup))
    if (time.sparse < 0.005) return(setup)
    dense.idx <- pglmm_dense_index(M)
    time.dense <- pglmm_time_of(function() pglmm_dense_inverse(pglmm_dense_factor(list(dense.idx = dense.idx), M)))
    use.dense <- time.dense < 0.8 * time.sparse
  }
  if (use.dense) {
    setup$dense <- TRUE
    setup$dense.idx <- pglmm_dense_index(setup$M)
    setup$L <- NULL
    setup$inv.pos <- NULL
  }
  setup
}

# Positions of the values of M (upper triangle) in a dense q x q matrix
pglmm_dense_index <- function(M) {
  n.cols <- nrow(M)
  j <- rep.int(seq_len(n.cols), diff(M@p))
  i <- M@i + 1L
  # (the upper triangle, which chol() reads)
  as.numeric(pmin(i, j)) + (as.numeric(pmax(i, j)) - 1) * n.cols
}

# The dense factorization M = R'R (an error when M is not positive definite),
# with an environment for its inverse (computed once, pglmm_dense_inverse())
pglmm_dense_factor <- function(setup, M) {
  n.cols <- nrow(M)
  D.mat <- matrix(0, n.cols, n.cols)
  D.mat[setup$dense.idx] <- M@x
  structure(list(R = chol(D.mat), cache = new.env(parent = emptyenv())), class = "pglmm_dense_factor")
}

pglmm_dense_inverse <- function(L) {
  if (is.null(L$cache$inv)) L$cache$inv <- chol2inv(L$R)
  L$cache$inv
}

# Entries (i, j) (0-based) of M^-1
pglmm_dense_inv_at <- function(L, i, j) {
  pglmm_dense_inverse(L)[as.numeric(i) + 1 + as.numeric(j) * nrow(L$R)]
}

# M^-1 B
pglmm_dense_solve <- function(L, B) {
  backsolve(L$R, backsolve(L$R, as.matrix(B), transpose = TRUE))
}

# x' M^-1 x for the columns x of E
pglmm_dense_quad <- function(L, E) {
  colSums(backsolve(L$R, as.matrix(E), transpose = TRUE)^2)
}

# log|M| from a factorization of M: CHOLMOD (LL') or dense
pglmm_factor_logdet <- function(L) {
  if (inherits(L, "pglmm_dense_factor")) return(2 * sum(log(diag(L$R))))
  as.numeric(Matrix::determinant(L, sqrt = FALSE)$modulus)
}
