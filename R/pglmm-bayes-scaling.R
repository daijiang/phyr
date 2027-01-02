# The data given to INLA (bayes = TRUE): centred and scaled ----
#
# INLA gets the columns of X centred and scaled (pglmm_x_cond() of
# pglmm-scaling.R, as in the maximum likelihood code), and the response of gaussian models minus its mean. Its
# results depended on them otherwise:
# - gaussian models with a response far from zero (the mean 1000 times the
#   residual standard deviation) had wrong variances, and with 10000 times,
#   standard errors of the slopes 2 to 125 times too small;
# - the other families, with a covariate far from zero (a mean 30000 times its
#   standard deviation), had slopes near zero, and the variational Bayes correction of the
#   means depends on the units of the covariates (by up to 0.4 standard errors).
# With b the coefficients of X and g those given to INLA, b = A g + shift. The results
# are converted back by pglmm_bayes_unscale_x().

# The map A of pglmm_x_cond() for INLA, always the same function of the space of the columns (whatever the
# origin of the covariates), as the default priors are on its coefficients: each column
# is centred, and orthogonal to those before it, with a standard deviation of one. The coefficients of an
# interaction x:f and of f had independent priors before, which depend on the zero of x: with
# years 2019 to 2022, the prior of x:f was narrow, and the one of f (the difference between the groups in year 0) did not
# allow for its values, so that the interaction was shrunk (0.08 instead of 0.25).
# For speed, the zeros are kept (e.g. 19 instead of 30 s for a nested model with x * f, f with 4 levels): dummies with mostly
# zeros are only scaled (they have no origin to choose), and the other columns with mostly zeros, e.g. x:f_j, are
# orthogonal only to the columns before them that are zero where they are, e.g. f_j
pglmm_bayes_x_basis <- function(X) {
  out <- pglmm_x_cond(X, joint = FALSE)
  p <- ncol(X)
  n <- nrow(X)
  is.one <- if (is.null(out$ones)) rep(FALSE, p) else out$ones != 0
  few <- colMeans(X != 0) < 0.5
  dummy <- apply(X, 2, function(x) all(x == 0 | x == 1)) & (is.one | few)
  for (j in which(dummy & !is.one)) out$A[-j, j] <- 0
  sparse <- rep(FALSE, p)
  for (j in which(few & !dummy)) {
    zero <- X[, j] == 0
    inside <- which((dummy | sparse) & seq_len(p) < j)
    inside <- inside[colSums(X[zero, inside, drop = FALSE] != 0) == 0]
    if (!length(inside)) next
    # (twice, for the rounding errors of columns far from zero)
    a <- replace(numeric(p), j, 1)
    for (k in 1:2) {
      a[] <- a - out$A[, inside, drop = FALSE] %*% qr.coef(qr(X %*% out$A[, inside, drop = FALSE]), X %*% a)
    }
    size <- sqrt(mean((X %*% a)^2))
    if (!is.finite(size) || size <= 1e-11 * sqrt(mean(X[, j]^2))) next
    out$A[, j] <- a / size
    sparse[j] <- TRUE
  }
  others <- which(!dummy & !sparse)
  if (length(others) && p > 1) {
    at <- c(which(dummy), others)
    M <- pglmm_x_orthogonal((X %*% out$A)[, at, drop = FALSE])
    if (!is.null(M)) {
      M.all <- diag(p)
      M.all[at, others] <- M[, match(others, at)]
      out$A <- out$A %*% M.all
    }
  }
  out
}

# The scaling: A, ones (see pglmm_x_cond()), and center, the constant subtracted from the
# response (minus the offset), in its units. The priors of the coefficients of the constant
# (the intercept) are for the centred covariates and response: the same for
# the flat prior of an intercept, but not for a prior given in bayes_options, with
# which nothing is centred. NULL: the data are given as they are (options that
# refer to the variables of INLA).
pglmm_bayes_x_scaling <- function(X, Y, family, offset.values, bayes_options) {
  given <- intersect(c("lincomb", "control.lincomb", "control.mode", "selection"), names(bayes_options))
  center <- 0
  out <- NULL
  if (ncol(X) && nrow(X) > 1 && !anyNA(X) && !length(given)) {
    default <- pglmm_bayes_fixed_prec(X, Y, family, offset.values)
    prior <- pglmm_bayes_control_fixed(bayes_options$control.fixed, X, default)
    prec <- as.numeric(unlist(prior$prec))
    means <- rep_len(as.numeric(unlist(prior$mean)), ncol(X))
    # (priors given by the user are for the coefficients of X: their columns are centred
    # and scaled only)
    is.default <- all(means == 0) && (all(prec == default) || all(prec == 0))
    scaling <- if (is.default) pglmm_bayes_x_basis(X) else pglmm_x_cond(X, joint = FALSE)
    is.one <- if (is.null(scaling$ones)) rep(FALSE, ncol(X)) else scaling$ones != 0
    # (columns with mostly zeros, e.g. those of a factor with many levels, are only scaled: they are not
    # far from zero, and INLA is faster with them, e.g. 3.7 instead of 6.6 s for a factor with 30 levels)
    if (!is.default) {
      for (j in which(!is.one & colMeans(X == 0) > 0.5 & abs(colMeans(X)) < apply(X, 2, stats::sd))) {
        scaling$A[-j, j] <- 0
      }
    }
    if (any(prec[is.one] > 0 & (prec[is.one] != default[is.one] | means[is.one] != 0))) {
      given <- "a prior of the intercept"
      scaling$A <- diag(diag(scaling$A), ncol(X))
    } else if (family == "gaussian" && any(is.one)) {
      center <- mean(Y - offset.values, na.rm = TRUE)
      if (!is.finite(center)) center <- 0
    }
    out <- list(A = scaling$A, ones = if (any(is.one)) scaling$ones, center = center, default = is.default)
  }
  if (length(given)) pglmm_bayes_far_warn(X, Y, family, offset.values, given)
  out
}

# A warning for covariates or a response far from zero that are not centred
pglmm_bayes_far_warn <- function(X, Y, family, offset.values, given) {
  ratio <- apply(X, 2, function(x) abs(mean(x)) / stats::sd(x))
  far <- colnames(X)[is.finite(ratio) & ratio > 1000]
  if (family == "gaussian" && !anyNA(X)) {
    y <- as.numeric(Y - offset.values)
    ok <- !is.na(y)
    s <- stats::sd(qr.resid(qr(X[ok, , drop = FALSE]), y[ok]))
    if (is.finite(s) && abs(mean(y[ok])) > 100 * s) far <- c("the response", far)
  }
  if (length(far)) {
    phyr_warn(check = "fixed effects", "bayes = TRUE: ", paste(far, collapse = ", "), " far from zero, compared with the variation around the mean. ",
              "INLA can give wrong estimates then, and pglmm() does not center the data because bayes_options has ",
              paste(given, collapse = " and "), ". Center these variables, e.g. x - mean(x).")
  }
  invisible(far)
}

# The names of the linear combinations of pglmm_bayes_x_args()
pglmm_bayes_lc_names <- function(p) paste0("phyr_lc", seq_len(p))

# The arguments of INLA (argus, from pglmm_bayes_inla_args() for the data as they are) with
# the columns of X %*% A, the priors of their coefficients, and the coefficients of X that
# are combinations of several of them (the intercept) as linear combinations
pglmm_bayes_x_args <- function(argus, X, scaling) {
  A <- scaling$A
  p <- ncol(X)
  scale.by <- diag(A) # (b[j] = scale.by[j] g[j] + ..., for its prior)
  Xs <- X %*% A
  x.names <- paste0("inla_X", seq_len(p))
  for (j in seq_len(p)) argus$data[[x.names[j]]][seq_len(nrow(X))] <- Xs[, j]
  prior <- argus$control.fixed
  given.prec <- as.numeric(unlist(prior$prec))
  prec <- given.prec * scale.by^2
  if (scaling$default && any(prec > 0)) {
    # (the default priors are for the columns of X A: 1 / (100 s)^2, see pglmm_bayes_fixed_prec())
    k <- which(prec > 0)[1]
    prec[prec > 0] <- given.prec[k] / stats::var(X[, k])
  }
  prior$prec <- stats::setNames(as.list(prec), x.names)
  if (length(prior$mean) == p && is.list(prior$mean)) {
    prior$mean <- stats::setNames(as.list(as.numeric(unlist(prior$mean)) / scale.by), x.names)
  }
  argus$control.fixed <- prior
  combined <- which(rowSums(A != 0) > 1)
  if (length(combined)) {
    argus$lincomb <- unlist(lapply(combined, function(j) {
      used <- which(A[j, ] != 0)
      lc <- do.call(INLA::inla.make.lincomb, stats::setNames(as.list(A[j, used]), x.names[used]))
      stats::setNames(lc, pglmm_bayes_lc_names(p)[j])
    }), recursive = FALSE)
  }
  argus
}

# The results of INLA (out, in the units of the response, see pglmm_bayes_unscale())
# for the coefficients of X: summaries, marginals and covariances of the fixed effects, the
# linear predictor (plus the center of the response), the configurations of
# inla.posterior.sample() and the marginal likelihood. prec: the precisions of the
# priors of the fixed effects.
# Returns out, with the element x.scaling: what draws of the fixed effects need (see
# pglmm_bayes_fixed_from_scaled())
pglmm_bayes_unscale_x <- function(out, X, scaling, prec) {
  A <- scaling$A
  n <- nrow(X)
  p <- ncol(X)
  center <- scaling$center
  shift <- if (is.null(scaling$ones)) rep(0, p) else center * scaling$ones
  s <- out$summary.fixed
  marg <- out$marginals.fixed
  R <- out$misc$lincomb.derived.correlation.matrix
  R <- if (!is.null(R) && nrow(R) >= p) {
    # (the linear combinations are among its rows)
    at <- match(rownames(s), rownames(R))
    if (anyNA(at)) at <- nrow(R) - p + seq_len(p)
    R <- as.matrix(R)[at, at, drop = FALSE]
    # (that of INLA is for one value of the variances, but its standard deviations are for all of
    # them: inconsistent for combinations of correlated coefficients)
    joint <- pglmm_bayes_config_cor(out$misc$configs, p)
    if (is.null(joint)) R else structure(joint, dimnames = dimnames(R))
  }
  V <- if (!is.null(R)) pglmm_x_unscale_cov(A, R * tcrossprod(s$sd))

  # the coefficients: means (and medians and modes: nearly so, but predictions far
  # from zero need coefficients that go together) as A g + shift, standard deviations
  # from their covariance matrix, and the other quantiles and the marginals, those of
  # the linear combinations, with these means and standard deviations
  fixed <- s
  for (k in setdiff(names(s), c("sd", "kld"))) fixed[[k]] <- as.vector(A %*% s[[k]]) + shift
  new.marg <- marg
  for (j in seq_len(p)) {
    if (sum(A[j, ] != 0) == 1) {
      a <- A[j, j]
      fixed$sd[j] <- a * s$sd[j]
      if (is.matrix(marg[[j]])) {
        new.marg[[j]][, 1] <- a * marg[[j]][, 1] + shift[j]
        new.marg[[j]][, 2] <- marg[[j]][, 2] / a
      }
      next
    }
    nm <- pglmm_bayes_lc_names(p)[j]
    lc <- out$summary.lincomb.derived[nm, ]
    fixed$sd[j] <- if (is.null(V)) lc$sd else sqrt(V[j, j])
    ratio <- fixed$sd[j] / lc$sd
    to_new <- function(x) (x - lc$mean) * ratio + fixed$mean[j]
    for (k in setdiff(grep("quant$", names(s), value = TRUE), "0.5quant")) fixed[[k]][j] <- to_new(lc[[k]])
    m <- out$marginals.lincomb.derived[[nm]]
    if (is.matrix(m)) {
      m[, 1] <- to_new(m[, 1])
      m[, 2] <- m[, 2] / ratio
      new.marg[[j]] <- m
    }
  }
  out$summary.fixed <- fixed
  if (length(marg)) out$marginals.fixed <- new.marg
  out$summary.lincomb.derived <- data.frame()
  out["marginals.lincomb.derived"] <- list(NULL)
  out["size.lincomb.derived"] <- list(NULL)
  if (!is.null(V)) {
    out$misc$lincomb.derived.correlation.matrix <- structure(stats::cov2cor(V), dimnames = dimnames(R))
    if (!is.null(out$misc$lincomb.derived.covariance.matrix)) {
      out$misc$lincomb.derived.covariance.matrix <- structure(V, dimnames = dimnames(R))
    }
  }

  if (center != 0) out <- pglmm_bayes_shift_predictor(out, n, center)
  if (!is.null(out$misc$configs)) out$misc$configs <- pglmm_bayes_unscale_configs(out$misc$configs, X, A, shift, center)
  contents <- out$misc$configs$contents
  if (!is.null(contents) && length(out$mode$x) == sum(contents$length)) {
    rows <- contents$start[match(paste0("inla_X", seq_len(p)), contents$tag)]
    out$mode$x[rows] <- as.vector(A %*% out$mode$x[rows]) + shift
    first <- contents$start[contents$tag %in% c("APredictor", "Predictor")]
    rows <- rep(first - 1, each = n) + seq_len(n)
    out$mode$x[rows] <- out$mode$x[rows] + center
  }
  # (flat priors: a density of one per unit of b, not of g. A is triangular, in the order of pglmm_bayes_x_basis())
  flat <- prec == 0
  out$mlik <- out$mlik + sum(log(diag(A)[flat]))

  out$x.scaling <- list(A = A, shift = shift, marginals = marg, cor = R)
  out
}

# The posterior correlation matrix of the p fixed effects, from the configurations of INLA (each one: a value of the
# hyperparameters, with its weight, and the means and covariances of the latent values given it). NULL
# without them
pglmm_bayes_config_cor <- function(configs, p) {
  at <- pglmm_bayes_fixed_rows(configs, p)
  if (p < 2 || anyNA(at) || is.null(configs$config[[1]]$Qinv)) return(NULL)
  weights <- vapply(configs$config, function(cf) cf$log.posterior, 0)
  weights <- exp(weights - max(weights))
  weights <- weights / sum(weights)
  means <- matrix(vapply(configs$config, function(cf) as.numeric(cf$improved.mean[at]), numeric(p)), p)
  # (Qinv has only the entries on the pattern of Q: not those of e.g. two dummies of a factor, which are never both 1)
  complete <- all(as.matrix(Matrix::forceSymmetric(configs$config[[1]]$Q, "U")[at, at]) != 0)
  L <- NULL
  V <- matrix(0, p, p)
  for (i in which(weights > 1e-6)) {
    cf <- configs$config[[i]]
    given <- if (complete) {
      Matrix::forceSymmetric(cf$Qinv, "U")[at, at]
    } else {
      Q <- Matrix::forceSymmetric(cf$Q, "U")
      L <- if (is.null(L)) Matrix::Cholesky(Q, LDL = FALSE, perm = TRUE) else Matrix::update(L, Q)
      columns <- Matrix::sparseMatrix(i = at, j = seq_len(p), x = 1, dims = c(nrow(Q), p))
      Matrix::solve(L, columns, system = "A")[at, ]
    }
    V <- V + weights[i] * as.matrix(given)
  }
  means <- means - as.vector(means %*% weights)
  V <- V + means %*% (weights * t(means))
  if (!all(is.finite(V)) || any(diag(V) <= 0)) return(NULL)
  stats::cov2cor(V)
}

# The rows of the fixed effects among the latent values of the configurations of INLA. With the classic mode, these
# include the linear predictor
pglmm_bayes_fixed_rows <- function(configs, p) {
  contents <- configs$contents
  if (is.null(contents)) return(NA)
  classic <- length(configs$config[[1]]$mean) == sum(contents$length)
  sizes <- if (classic) contents$length else ifelse(contents$tag %in% c("APredictor", "Predictor"), 0, contents$length)
  start <- cumsum(c(0, sizes))[seq_along(sizes)] + 1
  start[match(paste0("inla_X", seq_len(p)), contents$tag)]
}

# The summaries and marginals of the linear predictor and the fitted values of a gaussian model
# plus a constant: the rows of the n observations (with a matrix A of
# control.predictor, those of APredictor, then those of Predictor, whose other rows
# are latent values without the intercept)
pglmm_bayes_shift_predictor <- function(out, n, center) {
  shift_rows <- function(n.rows) {
    n.a <- n * (n.rows > n)
    c(seq_len(n), if (n.a) n + seq_len(n))
  }
  for (k in c("summary.linear.predictor", "summary.fitted.values")) {
    d <- out[[k]]
    if (!is.data.frame(d) || !nrow(d)) next
    rows <- shift_rows(nrow(d))
    for (v in setdiff(names(d), c("sd", "kld", "ID"))) d[[v]][rows] <- d[[v]][rows] + center
    out[[k]] <- d
  }
  for (k in c("marginals.linear.predictor", "marginals.fitted.values")) {
    for (i in if (length(out[[k]])) shift_rows(length(out[[k]]))) {
      if (is.matrix(out[[k]][[i]])) out[[k]][[i]][, 1] <- out[[k]][[i]][, 1] + center
    }
  }
  out
}

# The configurations of INLA (see pglmm_bayes_posterior_draws()) for the coefficients b = A g +
# shift: with x = (..., g) the latent values and T the identity with the block A, the
# latent values T x + shift, their precision matrix T^-T Q T^-1, and the matrix of the linear
# predictor A.pred T^-1, whose columns are those of X
pglmm_bayes_unscale_configs <- function(configs, X, A, shift, center) {
  contents <- configs$contents
  p <- ncol(X)
  n <- nrow(X)
  is.pred <- contents$tag %in% c("APredictor", "Predictor")
  q <- length(configs$config[[1]]$mean)
  # (the classic mode has the linear predictor among the latent values)
  classic <- q == sum(contents$length)
  sizes <- if (classic) contents$length else ifelse(is.pred, 0, contents$length)
  start <- cumsum(c(0, sizes))[seq_along(sizes)] + 1
  at <- pglmm_bayes_fixed_rows(configs, p)
  pred.rows <- if (classic) rep(start[is.pred] - 1, each = n) + seq_len(n)
  block <- function(B) {
    others <- setdiff(seq_len(q), at)
    Matrix::sparseMatrix(i = c(others, rep(at, p)), j = c(others, rep(at, each = p)),
                         x = c(rep(1, length(others)), as.vector(B)), dims = c(q, q)) |> Matrix::drop0()
  }
  T.inv <- block(solve.default(A, tol = 0))
  T.mat <- block(A)
  upper <- function(M) methods::as(Matrix::triu(Matrix::drop0(M)), "generalMatrix")
  symmetric <- function(M) Matrix::forceSymmetric(M, "U")
  # (what pglmm_bayes_scaled_configs() needs)
  if (!classic) configs$x.scaling <- list(A = A, shift = shift, center = center, at = at, n = n)
  configs$config <- lapply(configs$config, function(cf) {
    if (!classic && !is.null(cf$Q)) {
      cf$x.scaled <- list(mean = cf$improved.mean[at], Q = symmetric(cf$Q)[at, , drop = FALSE])
    }
    for (k in c("mean", "improved.mean")) {
      cf[[k]][at] <- as.vector(A %*% cf[[k]][at]) + shift
      if (classic) cf[[k]][pred.rows] <- cf[[k]][pred.rows] + center
    }
    for (k in c("Q", "Qprior")) {
      if (!is.null(cf[[k]])) cf[[k]] <- upper(Matrix::crossprod(T.inv, symmetric(cf[[k]])) %*% T.inv)
    }
    if (!is.null(cf$Qinv)) cf$Qinv <- upper(T.mat %*% symmetric(cf$Qinv) %*% Matrix::t(T.mat))
    for (k in c("APredictor", "Predictor")) {
      rows <- seq_len(min(n, NROW(cf[[k]])))
      if (length(cf[[k]])) cf[[k]][rows, 1] <- cf[[k]][rows, 1] + center
    }
    cf
  })
  if (!classic && !is.null(configs$A) && ncol(configs$A) == q) {
    pred <- methods::as(configs$A, "CsparseMatrix")
    columns <- methods::as(Matrix::Matrix(rbind(X, matrix(0, nrow(pred) - n, p)), sparse = TRUE, dimnames = NULL), "CsparseMatrix")
    order.cols <- replace(seq_len(q), at, q + seq_len(p))
    configs$A <- methods::as(cbind(pred, columns)[, order.cols, drop = FALSE], "TsparseMatrix")
  }
  configs
}

# The configurations for the coefficients given to INLA again, from those of pglmm_bayes_unscale_configs(): for
# calculations, as the precision matrix for the coefficients of X is nearly singular with covariates far
# from zero. The center of the response is in the offsets
pglmm_bayes_scaled_configs <- function(configs) {
  s <- configs$x.scaling
  if (is.null(s)) return(configs)
  at <- s$at
  configs$config <- lapply(configs$config, function(cf) {
    Q <- methods::as(Matrix::forceSymmetric(cf$Q, "U"), "generalMatrix")
    others <- setdiff(seq_len(nrow(Q)), at)
    rows <- cf$x.scaled$Q
    order.all <- order(c(others, at))
    Q <- rbind(cbind(Q[others, others, drop = FALSE], Matrix::t(rows[, others, drop = FALSE])),
               cbind(rows[, others, drop = FALSE], rows[, at, drop = FALSE]))
    cf$Q <- Matrix::forceSymmetric(Q[order.all, order.all, drop = FALSE], "U")
    cf$improved.mean[at] <- cf$x.scaled$mean
    cf
  })
  pred <- methods::as(configs$A, "CsparseMatrix")
  columns <- methods::as(Matrix::Matrix(as.matrix(pred[, at, drop = FALSE]) %*% s$A, sparse = TRUE, dimnames = NULL), "CsparseMatrix")
  order.cols <- replace(seq_len(ncol(pred)), at, ncol(pred) + seq_along(at))
  configs$A <- cbind(pred, columns)[, order.cols, drop = FALSE]
  # (the offsets: those of APredictor, then those of Predictor)
  rows <- c(seq_len(s$n), nrow(configs$pA) + seq_len(s$n))
  configs$offsets[rows] <- configs$offsets[rows] + s$center
  configs
}

# Draws (columns) of the fixed effects from those of the coefficients given to INLA
pglmm_bayes_fixed_from_scaled <- function(g, x.scaling) {
  x.scaling$A %*% g + x.scaling$shift
}
