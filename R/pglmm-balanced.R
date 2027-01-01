# Gaussian models of complete data with a nested term, e.g.
# y ~ x + (1 | sp__) + (1 | site) + (1 | sp__@site) ---------------------------
#
# With the same number r of observations for all combinations of the levels of
# two variables a (e.g. species, with the covariance matrix C) and b (e.g.
# sites, independent), and random intercepts of a, b and a@b only, the
# covariance matrix of the cell means (times sqrt(r)), relative to the
# residual variance, is
#   V = I + r (J x v_a C) + r (I x v_b 1 1') + r (I x v_ab C)   (b x a),
# with J the matrix of ones of b, and C = I for terms without a covariance
# matrix. For the mean over b (times sqrt(m), m levels of b) and for the m - 1
# contrasts between the levels of b, which are independent, V is then
#   I + r (m v_a + v_ab) C + r v_b 1 1'   and   I + r v_ab C + r v_b 1 1'
# With the eigenvectors U of C both are a diagonal matrix D plus a matrix of
# rank one (k c c', c = U'1), so that the likelihood, its gradient and the
# average information need no factorization. The deviations of the
# observations from their cell means have the identity matrix.
#
# pglmm_balanced() adds these pieces to a setup of pglmm_sparse_setup() (as
# setup$balanced); pglmm_sparse_eval(), pglmm_sparse_LL_grad() and
# pglmm_sparse_LL_info() then use them. Only the variances are estimated so:
# the fitted model is that of the setup without them.

# The structure of a model: the cell of each observation, the numbers of
# levels, and for each term the diagonals (in the eigenvectors of C) of its
# matrix for the mean (g1) and the contrasts (gd), or its rank one (site).
# NULL when the model or the data are not of this kind. terms: name, group,
# phy and nested of each term
pglmm_balanced_structure <- function(setup, terms, data) {
  if (setup$qa > setup$q || !is.null(setup$prior.w) || !is.null(setup$wmap)) return(NULL)
  nested <- vapply(terms, function(z) isTRUE(z$nested), TRUE)
  if (!any(nested) || any(!startsWith(vapply(terms, function(z) z$name, ""), "1|"))) return(NULL)
  if (any(vapply(terms, function(z) !is.null(z$field), TRUE))) return(NULL)
  groups <- unique(unlist(lapply(terms, function(z) z$group)))
  if (length(groups) != 2 || !all(groups %in% names(data))) return(NULL)
  phy.groups <- unique(unlist(lapply(terms, function(z) z$group[z$phy])))
  if (length(phy.groups) > 1) return(NULL)
  a <- if (length(phy.groups)) phy.groups else groups[1]
  b <- setdiff(groups, a)
  level.a <- as.integer(factor(data[[a]]))
  level.b <- as.integer(factor(data[[b]]))
  if (length(level.a) != setup$n || anyNA(level.a) || anyNA(level.b)) return(NULL)
  n.a <- max(level.a)
  n.b <- max(level.b)
  # (the eigenvectors of more species would take longer than they save)
  if (n.a < 2 || n.b < 3 || n.a > 1500) return(NULL)
  cell <- (level.b - 1L) * n.a + level.a
  counts <- tabulate(cell, n.a * n.b)
  r <- counts[1]
  if (r == 0 || any(counts != r)) return(NULL)

  # the covariance matrix of the levels of a in term k: C = Z Q^-1 Z' for the
  # observations of one level of b
  first <- match(seq_len(n.a), cell) # (the first level of b)
  term.cov <- function(k) {
    cols <- setup$cols[[k]]
    Z.first <- setup$Z[first, cols, drop = FALSE]
    keep <- seq_along(cols)
    if (nested[k]) {
      # Q = I x Q_a or Q_a x I: the columns of this level of b
      n.q <- length(cols) / n.b
      if (n.q != round(n.q)) return(NULL)
      used <- which(Matrix::colSums(Z.first != 0) > 0) - 1
      keep <- if (terms[[k]]$group[1] == a) which((keep - 1) %/% n.q == used[1] %/% n.q) else which((keep - 1) %% n.b == used[1] %% n.b)
      if (!all((used + 1) %in% keep)) return(NULL)
    }
    in.k <- which(setup$ti == k & setup$tj == k)
    col.offset <- cols[1] - 1L
    Q <- Matrix::sparseMatrix(i = setup$mi[in.k] + 1L - col.offset, j = setup$mj[in.k] + 1L - col.offset, x = setup$qx[in.k],
                              dims = rep(length(cols), 2), symmetric = TRUE)[keep, keep]
    Z.first <- Z.first[, keep, drop = FALSE]
    cov.mat <- as.matrix(Z.first %*% Matrix::solve(Matrix::forceSymmetric(Q), Matrix::t(Z.first)))
    (cov.mat + t(cov.mat)) / 2
  }
  cov.mat <- NULL
  for (k in which(vapply(terms, function(z) any(z$phy), TRUE))) {
    C.k <- term.cov(k)
    if (is.null(C.k) || any(!is.finite(C.k))) return(NULL)
    if (is.null(cov.mat)) cov.mat <- C.k else if (max(abs(cov.mat - C.k)) > 1e-10 * max(abs(cov.mat))) return(NULL)
  }
  eig <- if (is.null(cov.mat)) list(values = rep(1, n.a), vectors = diag(n.a)) else eigen(cov.mat, symmetric = TRUE)
  pieces <- lapply(terms, function(z) {
    values <- if (any(z$phy)) pmax(eig$values, 0) else rep(1, n.a)
    if (isTRUE(z$nested)) {
      list(g1 = r * values, gd = r * values, rank1 = 0)
    } else if (z$group == a) {
      list(g1 = r * n.b * values, gd = rep(0, n.a), rank1 = 0)
    } else {
      list(g1 = rep(0, n.a), gd = rep(0, n.a), rank1 = r)
    }
  })
  list(cell = cell, n.a = n.a, n.b = n.b, r = r, vectors = eig$vectors, c = colSums(eig$vectors),
       g1 = matrix(vapply(pieces, function(z) z$g1, numeric(n.a)), n.a),
       gd = matrix(vapply(pieces, function(z) z$gd, numeric(n.a)), n.a),
       rank1 = vapply(pieces, function(z) z$rank1, 1))
}

# setup with the data (X, and the response Y without the offset) of the
# structure of pglmm_balanced_structure() (setup if NULL): [X Y] centred and
# scaled as in pglmm_sparse_setup(), for the mean over b (Z1), the deviations
# from it (Zd: n.b columns for each column of [X Y]; the sums over them are
# those over the n.b - 1 contrasts), and the cross products of the deviations
# within cells (within)
pglmm_balanced <- function(setup, structure, X, Y) {
  setup$balanced <- NULL
  if (is.null(structure)) return(setup)
  XY <- cbind(if (is.null(setup$xA)) X else X %*% setup$xA, Y - setup$yc)
  n.a <- structure$n.a
  n.b <- structure$n.b
  sums <- matrix(0, n.a * n.b, ncol(XY))
  by.cell <- rowsum(XY, structure$cell)
  sums[as.integer(rownames(by.cell)), ] <- by.cell / sqrt(structure$r)
  within.cells <- if (structure$r > 1) crossprod(XY - sums[structure$cell, , drop = FALSE] / sqrt(structure$r)) else 0
  W <- array(crossprod(structure$vectors, matrix(sums, n.a)), c(n.a, n.b, ncol(XY)))
  means <- matrix(apply(W, 3, rowMeans), n.a)
  Zd <- matrix(W, n.a) - means[, rep(seq_len(ncol(XY)), each = n.b), drop = FALSE]
  setup$balanced <- c(structure, list(Z1 = means * sqrt(n.b), Zd = Zd, within = within.cells))
  setup
}

# The structure of pglmm_balanced_structure() for the profiles and refits of a
# gaussian fit, from its setup (with the factorization); NULL also if the
# likelihood at the estimates is not that of the setup
pglmm_balanced_of_fit <- function(object, setup) {
  balanced.structure <- pglmm_balanced_structure(setup, object$sparse$terms, object$data)
  if (is.null(balanced.structure)) return(NULL)
  balanced <- pglmm_balanced(setup, balanced.structure, object$X, as.numeric(object$Y) - pglmm_offset(object))
  theta <- unname(object$sparse$theta)
  REML <- isTRUE(object$REML)
  LL <- pglmm_sparse_LL(theta, setup, REML)
  if (abs(pglmm_sparse_LL(theta, balanced, REML) - LL) > 1e-7 * (1 + abs(LL))) return(NULL)
  balanced.structure
}

# V^-1 for the mean (g = balanced$g1) or the contrasts (g = balanced$gd), for
# the variances v relative to the residual one: the functions and values of
# D + k c c' used below
pglmm_balanced_V <- function(balanced, g, v) {
  D.factor <- 1 + as.vector(g %*% v)
  k <- sum(balanced$rank1 * v)
  c.D <- balanced$c / D.factor
  s <- sum(balanced$c * c.D)
  h <- k / (1 + k * s)
  list(
    solve = function(R) {
      R.D <- R / D.factor
      if (h == 0) R.D else R.D - tcrossprod(c.D, h * crossprod(R.D, balanced$c))
    },
    diag.inv = 1 / D.factor - h * c.D^2, cVc = s / (1 + k * s), logdet = sum(log(D.factor)) + log1p(k * s)
  )
}

# the cross products of the columns of [X Y] (or of the terms) of matrices of
# the contrasts, which have n.b columns for each
pglmm_balanced_cross <- function(A, B, n.b) {
  crossprod(matrix(A, nrow(A) * n.b), matrix(B, nrow(B) * n.b))
}

# as pglmm_sparse_eval() (without the factorization)
pglmm_balanced_eval <- function(theta, setup) {
  balanced <- setup$balanced
  v <- theta^2
  V1 <- pglmm_balanced_V(balanced, balanced$g1, v)
  Vd <- pglmm_balanced_V(balanced, balanced$gd, v)
  P1 <- V1$solve(balanced$Z1)
  Pd <- Vd$solve(balanced$Zd)
  G <- balanced$within + crossprod(balanced$Z1, P1) + pglmm_balanced_cross(balanced$Zd, Pd, balanced$n.b)
  c(pglmm_sparse_gls(G, setup), list(logdetV = V1$logdet + (balanced$n.b - 1) * Vd$logdet, V1 = V1, Vd = Vd, P1 = P1, Pd = Pd))
}

# as pglmm_sparse_LL_grad()
pglmm_balanced_grad <- function(theta, setup, evaluation, REML, s2 = NULL) {
  balanced <- setup$balanced
  p <- setup$p
  n.b <- balanced$n.b
  contrast <- c(-evaluation$Bs, 1) # (e = Y - X B)
  XiVX.inv <- if (REML) solve(evaluation$XiVX)
  inv.s2 <- if (is.null(s2)) (if (REML) setup$n - p else setup$n) / evaluation$rss else 1 / s2
  c.P1 <- crossprod(balanced$c, evaluation$P1)
  c.Pd <- crossprod(balanced$c, evaluation$Pd)
  vapply(seq_along(theta), function(k) {
    if (balanced$rank1[k] > 0) {
      dG <- -balanced$rank1[k] * (crossprod(c.P1) + pglmm_balanced_cross(c.Pd, c.Pd, n.b))
      trace.value <- balanced$rank1[k] * (evaluation$V1$cVc + (n.b - 1) * evaluation$Vd$cVc)
    } else {
      dG <- -crossprod(evaluation$P1, balanced$g1[, k] * evaluation$P1) -
        pglmm_balanced_cross(evaluation$Pd, balanced$gd[, k] * evaluation$Pd, n.b)
      trace.value <- sum(balanced$g1[, k] * evaluation$V1$diag.inv) + (n.b - 1) * sum(balanced$gd[, k] * evaluation$Vd$diag.inv)
    }
    d.rss <- sum(contrast * (dG %*% contrast))
    REML.part <- if (REML) sum(XiVX.inv * dG[seq_len(p), seq_len(p)]) else 0
    theta[k] * (inv.s2 * d.rss + trace.value + REML.part)
  }, 1)
}

# as pglmm_sparse_LL_info()
pglmm_balanced_info <- function(theta, setup, evaluation, REML) {
  balanced <- setup$balanced
  p <- setup$p
  n.b <- balanced$n.b
  cols.X <- seq_len(p)
  contrast <- c(-evaluation$Bs, 1)
  e1 <- as.vector(evaluation$P1 %*% contrast) # V^-1 e
  ed <- matrix(matrix(evaluation$Pd, nrow(evaluation$Pd) * n.b) %*% contrast, ncol = n.b)
  # dV_k V^-1 e
  q1 <- vapply(seq_along(theta), function(k) {
    if (balanced$rank1[k] > 0) balanced$rank1[k] * sum(balanced$c * e1) * balanced$c else balanced$g1[, k] * e1
  }, e1)
  qd <- do.call(cbind, lapply(seq_along(theta), function(k) {
    if (balanced$rank1[k] > 0) balanced$rank1[k] * tcrossprod(balanced$c, crossprod(ed, balanced$c)) else balanced$gd[, k] * ed
  }))
  XVq <- crossprod(evaluation$P1, q1) + pglmm_balanced_cross(evaluation$Pd, qd, n.b)
  qVq <- crossprod(q1, evaluation$V1$solve(q1)) + pglmm_balanced_cross(qd, evaluation$Vd$solve(qd), n.b)
  XVq.X <- XVq[cols.X, , drop = FALSE]
  qPq <- qVq - crossprod(XVq.X, solve(evaluation$XiVX, XVq.X))
  qPy <- as.vector(crossprod(XVq, contrast))
  m <- if (REML) setup$n - p else setup$n
  s2 <- evaluation$rss / m
  2 * tcrossprod(theta) * (qPq / s2 - tcrossprod(qPy) / (m * s2^2))
}
