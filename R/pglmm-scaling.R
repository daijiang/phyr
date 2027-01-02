# Centred and scaled covariates, for all the engines ----
#
# The models are fitted with Xs = X A instead of X: by maximum likelihood (sparse, dense,
# Laplace, PQL and sampling variances), and by INLA, whose results need more to be
# converted back (see pglmm-bayes-scaling.R). With b the coefficients of X and g those of Xs:
#   X b = Xs g, so that b = A g (a slope: b = g / sd(x); the intercept also has
#     -sum(b mean(x)));
#   cov(b) = A cov(g) A' (pglmm_x_unscale_cov());
#   log|X' V^-1 X| = log|Xs' V^-1 Xs| - 2 log|det A|, in the REML likelihood.
# When a constant c was subtracted from the response as well, b = A g + c ones, with
# X ones = 1.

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
# joint = TRUE: when these columns are still nearly dependent (e.g. x:f and f, for x
# far from zero: centred apart, they remain almost parallel, and the standard error of the interaction
# was 0 with a mean of x of 1e6 times its standard deviation), they are also made orthogonal.
pglmm_x_cond <- function(X, joint = TRUE) {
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
  if (joint && p > 1) {
    M <- pglmm_x_orthogonal(X %*% A, only.if.needed = TRUE)
    if (!is.null(M)) {
      A <- A %*% M
      logdetA <- logdetA + sum(log(diag(M)))
    }
  }
  list(A = A, logdetA = logdetA, ones = ones)
}

# The upper triangular matrix M (with a positive diagonal) for which the columns of Xs M are orthogonal, with a root mean
# square of one: each column minus its regression on those before it. NULL if the columns are
# linearly dependent, or with only.if.needed, if they are far from it (a
# condition number less than about 1000)
pglmm_x_orthogonal <- function(Xs, only.if.needed = FALSE) {
  n <- nrow(Xs)
  p <- ncol(Xs)
  if (n < p || !all(is.finite(Xs))) return(NULL)
  if (only.if.needed && rcond(crossprod(Xs) / n) > 1e-6) return(NULL)
  R <- qr.R(qr(Xs, tol = 0)) # (tol = 0: the columns are not reordered)
  size <- sqrt(colSums(Xs^2))
  if (any(abs(diag(R)) <= 1e-11 * size)) return(NULL)
  M <- backsolve(R, diag(sign(diag(R)) * sqrt(n), p))
  # (exact zeros for columns that were orthogonal)
  M[abs(M) < 1e-13 * rep(apply(abs(M), 2, max), each = p)] <- 0
  M
}

# Whether the columns of target are linear combinations of those of X (a value for each column), whatever the
# origin of the variables: with a constant in X, compared with the variation of target around its mean
pglmm_x_in_span <- function(target, X) {
  scaling <- pglmm_x_cond(X)
  raw.size <- sqrt(colSums(target^2))
  if (!is.null(scaling$ones)) target <- sweep(target, 2, colMeans(target))
  left <- if (ncol(X)) as.matrix(qr.resid(qr(X %*% scaling$A), target)) else target
  sqrt(colSums(left^2)) <= 1e-6 * sqrt(colSums(target^2)) + 1e-12 * raw.size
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

# The covariance matrix of the coefficients of X, from that (cov) of those of X A
pglmm_x_unscale_cov <- function(A, cov) A %*% cov %*% t(A)

# The element B.cov.scaled of fitted models: the covariance matrix cov of the
# coefficients of X A, and for zero-inflated models, their covariances with the
# coefficients of zero inflation (zi)
pglmm_scaled_bcov <- function(A, cov, zi = NULL) {
  c(list(A = unname(as.matrix(A)), cov = unname(as.matrix(cov))), if (!is.null(zi)) list(zi = unname(as.matrix(zi))))
}
