# The dense code (sparse = FALSE): the covariance matrices of the random terms
# as dense matrices of the observations, for gaussian models and binomial and
# poisson models fitted by PQL; kept as a reference for the sparse code ----

# Scale factor of each random term: the mean diagonal of its covariance matrix
# (of the observations for nested terms), 1 for terms without covariance
# matrix. With standardize_cov = "diag", it is also 1 for terms with
# phylogenies (ultrametric) and with covariance matrices; with "det", it grows
# with the number of levels. s2r[i] * scale_factors[i] is the variance of an
# average level, comparable across terms.
compute_scale_factors <- function(random.effects) {
  vapply(random.effects, function(re_i) {
    len <- length(re_i)
    covar <- NULL
    if (len >= 3 && !is.null(re_i[["covar"]])) {
      covar <- re_i[["covar"]]
    } else if (len == 1) {
      inner <- re_i[[1]]
      if (is.list(inner) && !is.null(inner[["covar"]])) {
        covar <- inner[["covar"]]
      } else if (is.list(inner) && length(inner) == 1) {
        covar <- inner[[1]]
      } else if (is.matrix(inner) || inherits(inner, "Matrix")) {
        covar <- inner
      }
    }
    if (is.null(covar)) {
      return(1)
    }
    covar.diag <- if (inherits(covar, "Matrix")) Matrix::diag(covar) else diag(covar)
    mean(covar.diag)
  }, numeric(1))
}

# The mean variance of the observations of each random term with a variance of 1 (as pglmm_sparse_sf()), the
# non-nested terms (the rows of St) before the nested ones, as the parameters of the optimizers
pglmm_dense_sf <- function(Zt, St, nested) {
  non.nested <- if (length(St)) as.vector(St^2 %*% Matrix::rowMeans(Zt^2))
  scale.factors <- c(non.nested, vapply(nested, function(V) mean(Matrix::diag(V)), 1))
  scale.factors[!is.finite(scale.factors) | scale.factors <= 0] <- 1
  scale.factors
}

pglmm_engine_dense_gaussian <- function(formula, data = list(), family = "gaussian",
                                    sp = NULL, site = NULL, random.effects = list(),
                                    REML = TRUE, s2.init = NULL, B.init = NULL,
                                    reltol = 10^-8, maxit = 500, verbose = FALSE,
                                    cpp = TRUE, optimizer = "bobyqa") {
  design <- get_design_matrix(formula, data, random.effects, na.action = NULL)
  X.orig <- design$X
  # with an offset, the model is fitted to Y - offset (Y0: the response)
  Y0 <- design$Y
  Y <- if (is.null(design$offset)) Y0 else Y0 - design$offset
  St <- design$St
  Zt <- design$Zt
  nested <- design$nested
  p <- ncol(X.orig)
  n <- nrow(X.orig)
  n.re <- length(random.effects)
  # the fixed effects are estimated for X centred and scaled (pglmm_x_cond()),
  # and transformed back: coefficients A b, covariance A C A', and the REML
  # log-likelihood corrected by log|det A|
  x.scaling <- pglmm_x_cond(X.orig)
  X <- X.orig %*% x.scaling$A
  dimnames(X) <- dimnames(X.orig)

  # Compute initial estimates assuming no phylogeny if not provided.
  if (!is.null(B.init) && length(B.init) != p) {
    phyr_warn("B.init not correct length, so computed B.init using lm()")
    B.init <- NULL
  }
  if (is.null(B.init)) {
    lm0 <- lm(formula = formula, data = data)
    B.init <- t(matrix(lm0$coefficients, ncol = p))
  }
  # the variances relative to the residual one (s are relative standard
  # deviations): by default, the residual variance of lm() split equally
  # among the random terms. The optimizers work on the standard deviations of the values of the
  # terms (St.opt and nested.opt: terms with a mean variance of 1): with those of the slopes of covariates in
  # large units, they stopped far from the maximum
  scale.factors <- pglmm_dense_sf(Zt, St, nested)
  if (is.null(s2.init)) s2.init <- 1 / n.re / scale.factors
  B <- B.init
  # (one value, one per random term, or these and a last one that is not
  # used, as sd.terms^2 of a fit, as the sparse code: other lengths were recycled or
  # cut without a warning)
  s.init <- sqrt(pglmm_s2_init(s2.init, n.re, has.resid = TRUE) * scale.factors)
  n.non <- if (length(St)) nrow(St) else 0
  is.non <- seq_len(n.re) <= n.non
  St.opt <- if (n.non) Matrix::Diagonal(x = 1 / sqrt(scale.factors[is.non])) %*% St else St
  if (n.non) St.opt <- as(as(St.opt, "generalMatrix"), "CsparseMatrix")
  nested.opt <- Map(function(V, scale.factor) V / scale.factor, nested, scale.factors[!is.non])

  if (cpp) {
    if (is.null(St)) St <- St.opt <- as(matrix(0, 0, 0), "sparseMatrix")
    if (is.null(Zt)) Zt <- as(matrix(0, 0, 0), "sparseMatrix")
    out_res <- pglmm_gaussian_internal_cpp(
      par = s.init, X, Y, Zt, St.opt, nested.opt, REML,
      verbose, optimizer, maxit,
      reltol, n.re, n, p, pi
    )
    log.lik <- out_res$logLik
    out <- out_res$out
    out$s2r <- as.vector(out$s2r)
    convcode <- out_res$convcode
    niter <- out_res$niter[, 1]
  } else { # R version
    opt <- pglmm_dense_optim(pglmm_gaussian_LL_calc, s.init, optimizer, reltol, maxit,
                             X = X, Y = Y, Zt = Zt, St = St.opt, nested = nested.opt, REML = REML,
                             verbose = verbose, optim_ll = TRUE)

    convcode <- opt$convergence
    niter <- opt$counts
    par_opt <- abs(Re(opt$par))
    LL <- opt$value
    out <- pglmm_gaussian_LL_calc(par_opt, X, Y, Zt, St.opt, nested.opt, REML, verbose, optim_ll = FALSE)
    out$B.cov <- as.matrix(out$B.cov)

    if (REML == TRUE) {
      log.lik <- as.numeric(-0.5 * (n - p) * log(2 * pi) - LL)
    } else {
      log.lik <- as.numeric(-0.5 * n * log(2 * pi) - LL)
    }
  }

  # (back to the variances of the terms)
  for (k in c("r", "n")) {
    scale.k <- scale.factors[if (k == "r") is.non else !is.non]
    if (!length(scale.k)) next
    out[[paste0("s2", k)]] <- out[[paste0("s2", k)]] / scale.k
    out[[paste0("s", k)]] <- out[[paste0("s", k)]] / sqrt(scale.k)
  }

  # the uncertainty of the variances (see pglmm_dense_par_cov(); the residual variance is one
  # of them)
  cov.given <- as.matrix(out$B.cov)
  B.cov.given <- as.matrix(pglmm_x_unscale_cov(x.scaling$A, cov.given))
  psi <- as.numeric(c(out$s2r, out$s2n, out$s2resid))
  G <- pglmm_dense_G(Zt, St, nested, out$s2r * (out$s2r > 1e-6 * out$s2resid), out$s2n * (out$s2n > 1e-6 * out$s2resid),
                     residual = TRUE)
  factors.V <- pglmm_iV_factors(rep(as.numeric(out$s2resid), n), out$s2r, out$s2n, if (length(out$s2r)) Zt,
                                if (length(out$s2r)) St, nested)
  par.cov <- pglmm_dense_par_cov(factors.V, X, Y - as.vector(X %*% out$B), G, REML)
  if (is.null(par.cov)) pglmm_warn_given() else out$B.cov <- pglmm_add_par_cov(cov.given, par.cov)
  par.cov <- pglmm_dense_keep_par_cov(par.cov, psi, 1e-6 * as.numeric(out$s2resid), cov.given, x.scaling$A)
  # the fixed effects of X
  out$B <- x.scaling$A %*% out$B
  row.names(out$B) <- colnames(X.orig)
  B.cov.scaled <- pglmm_scaled_bcov(x.scaling$A, out$B.cov)
  out$B.cov <- as.matrix(pglmm_x_unscale_cov(x.scaling$A, out$B.cov))
  dimnames(out$B.cov) <- list(colnames(X.orig), colnames(X.orig))
  out$B.se <- as.matrix(sqrt(unname(diag(out$B.cov))))
  if (REML) log.lik <- log.lik + x.scaling$logdetA
  X <- X.orig

  # add names to variance estimates to make sure they are in order
  if (!is.null(names(random.effects))) {
    re.len <- sapply(random.effects, length)
    if (length(out$sr)) names(out$sr) <- names(out$s2r) <- names(random.effects)[re.len == 3]
    if (length(out$sn)) names(out$sn) <- names(out$s2n) <- names(random.effects)[re.len %in% c(1, 2, 4)]
    names(out$s2resid) <- "residual"
  }
  # variances that the optimizer (on the scale of the standard deviations,
  # without a bound) left at a tiny value relative to the residual variance:
  # zero, as reported by the sparse code
  for (k in c("r", "n")) {
    small <- out[[paste0("s2", k)]] <= 1e-12 * out$s2resid
    out[[paste0("s2", k)]][small] <- 0
    out[[paste0("s", k)]][small] <- 0
  }

  sd.terms <- c(out$sr, out$sn, out$s2resid^0.5)
  B.zscore <- out$B / out$B.se
  B.pvalue <- 2 * pnorm(abs(B.zscore), lower.tail = FALSE)
  k <- p + n.re + 1
  aic <- -2 * log.lik + 2 * k
  bic <- -2 * log.lik + k * log(n)

  convcode <- pglmm_dense_convcode(convcode, optimizer)

  scale_factors <- compute_scale_factors(random.effects)

  results <- list(
    formula = formula, data = data, family = family, random.effects = random.effects,
    B = out$B, B.se = out$B.se, B.cov = out$B.cov, B.cov.scaled = B.cov.scaled, B.cov.given = B.cov.given, par.cov = par.cov, B.zscore = B.zscore,
    B.pvalue = B.pvalue, ss = sd.terms, s2n = out$s2n, s2r = out$s2r,
    s2resid = out$s2resid, scale_factors = scale_factors,
    logLik = log.lik, df = k, AIC = aic, BIC = bic,
    REML = REML, bayes = FALSE, s2.init = s2.init, B.init = B.init, Y = Y0, X = X, H = out$H,
    offset = design$offset,
    mu = NULL, nested = nested, Zt = Zt, St = St,
    convcode = convcode, niter = niter
  )
  results <- new_communityPGLMM(results, "dense_gaussian")
  results
}

pglmm_engine_dense_pql <- function(formula, data = list(), family = "binomial",
                                sp = NULL, site = NULL, random.effects = list(),
                                REML = TRUE, s2.init = 0.05, B.init = NULL,
                                reltol = 10^-5, maxit = 40, tol.pql = 10^-6,
                                maxit.pql = 200, verbose = FALSE, cpp = TRUE,
                                optimizer = "bobyqa") {
  design <- get_design_matrix(formula, data, random.effects, na.action = NULL)
  X.orig <- design$X
  Y <- design$Y
  size <- design$size
  St <- design$St
  Zt <- design$Zt
  nested <- design$nested
  p <- ncol(X.orig)
  n <- nrow(X.orig)
  n.re <- length(random.effects)
  # the fixed effects are estimated for X centred and scaled (pglmm_x_cond()),
  # and transformed back (as pglmm_engine_dense_gaussian())
  x.scaling <- pglmm_x_cond(X.orig)
  X <- X.orig %*% x.scaling$A
  dimnames(X) <- dimnames(X.orig)

  # Compute initial estimates assuming no phylogeny if not provided
  if (!is.null(B.init) & length(B.init) != p) {
    phyr_warn("B.init not correct length, so computed B.init using glm()")
  }
  if ((is.null(B.init) | (!is.null(B.init) & length(B.init) != p))) {
    B.init <- t(matrix(glm(formula = formula, data = data, family = family, na.action = na.omit)$coefficients, ncol = p))
  } else {
    B.init <- matrix(B.init, ncol = 1)
  }
  B.init.orig <- B.init
  B.init <- solve(x.scaling$A, B.init)
  sd.terms <- sqrt(pglmm_s2_init(s2.init, n.re))
  iterations.pql <- NA

  # Nelder-Mead with one random term: the R code, which uses L-BFGS-B there
  # (optim()'s Nelder-Mead is unreliable in one dimension; the C++ code stopped)
  if (cpp && optimizer == "Nelder-Mead" && n.re == 1) cpp <- FALSE
  if (cpp) {
    # models with non-nested terms, and nested terms that are all diagonal (or
    # absent): everything is calculated with the unique columns of Zt
    use_q <- !is.null(Zt) && nrow(Zt) > 0 &&
      optimizer %in% c("nelder-mead-nlopt", "bobyqa", "subplex") &&
      all(vapply(nested, Matrix::isDiagonal, TRUE))
    if (is.null(St)) St <- as(matrix(0, 0, 0), "sparseMatrix")
    if (is.null(Zt)) Zt <- as(matrix(0, 0, 0), "sparseMatrix")
    if (use_q) {
      internal_res <- pglmm_internal_q_cpp(
        X = X, Y = Y, Zt = Zt, St = St,
        nested = nested, REML = REML, maxit = maxit,
        reltol = reltol, tol_pql = tol.pql,
        maxit_pql = maxit.pql, optimizer = optimizer,
        B_init = B.init, ss = sd.terms,
        family = family, totalSize = size
      )
    } else {
      internal_res <- pglmm_internal_cpp(
        X = X, Y = Y, Zt = Zt, St = St,
        nested = nested, REML = REML, verbose = verbose,
        n = n, p = p, q = n.re, maxit = maxit,
        reltol = reltol, tol_pql = tol.pql,
        maxit_pql = maxit.pql, optimizer = optimizer,
        B_init = B.init, ss = sd.terms,
        family = family, totalSize = size
      )
    }
    B <- internal_res$B
    row.names(B) <- colnames(X)
    sd.terms <- internal_res$ss[, 1]
    mu <- internal_res$mu
    row.names(mu) <- 1:nrow(mu)
    H <- internal_res$H
    convcode <- internal_res$convcode
    niter <- internal_res$niter[, 1]
    LL <- internal_res$LL
    iterations.pql <- internal_res$iterations.pql
  } else {
    B <- B.init
    b <- matrix(0, nrow = n)
    B.and.b <- rbind(B, b)
    if (family == "binomial") mu <- plogis(X %*% B)
    if (family == "poisson") mu <- exp(X %*% B)
    XX <- cbind(X, diag(1, nrow = n, ncol = n))

    est.ss <- sd.terms
    est.B <- B
    oldest.ss <- 10^6
    oldest.B <- matrix(10^6, nrow = length(est.B))

    iteration <- 0
    # exitflag <- 0; rcondflag <- 0
    while (((t(est.ss - oldest.ss) %*% (est.ss - oldest.ss) > tol.pql^2) |
      (t(est.B - oldest.B) %*% (est.B - oldest.B) > tol.pql^2)) &
      (iteration <= maxit.pql)) {
      iteration <- iteration + 1
      oldest.ss <- est.ss
      oldest.B <- est.B

      est.B.m <- B
      oldest.B.m <- matrix(10^6, nrow = length(est.B))
      iteration.m <- 0

      # mean component
      while ((t(est.B.m - oldest.B.m) %*% (est.B.m - oldest.B.m) > tol.pql^2) &
        (iteration.m <= maxit.pql)) {
        iteration.m <- iteration.m + 1
        oldest.B.m <- est.B.m

        iV <- pglmm.iV.logdetV(par = sd.terms, Zt = Zt, St = St, mu = mu, nested = nested, logdet = FALSE, family = family, size = size)$iV
        if (family == "binomial") Z <- X %*% B + b + (Y / size - mu) / (mu * (1 - mu))
        if (family == "poisson") Z <- X %*% B + b + (Y - mu) / mu

        denom <- t(X) %*% iV %*% X
        num <- t(X) %*% iV %*% Z
        B <- solve(denom, matrix(num))
        B <- as.matrix(B)

        # b = (V - iW) * iV * r = r - iW_vec * (iV * r)  [identity: V*iV = I]
        # eliminates the separate pglmm.V() call and the double Ut/U rebuild
        if (family == "binomial") iW_vec <- as.vector(1 / (size * mu * (1 - mu)))
        if (family == "poisson") iW_vec <- as.vector(1 / mu)
        r <- Z - X %*% B
        iV_r <- as.matrix(iV %*% r)
        b <- r - iW_vec * iV_r
        B.and.b <- rbind(B, matrix(b))
        if (family == "binomial") mu <- plogis(XX %*% B.and.b)
        if (family == "poisson") mu <- exp(XX %*% B.and.b)

        est.B.m <- B
        if (verbose == TRUE) show(c(iteration, B))
        # cat("mean part:", iteration.m, t(B), "\n")
        # cat("         denom", as.matrix(denom), "\n")
        # cat("         num", as.matrix(num), "\n")
        if (any(is.nan(B))) {
          phyr_abort("Estimation of B failed. Check for lack of variation in Y. You could try with a smaller s2.init, but this might not help.")
        }
      }
      # variance component
      if (family == "binomial") Z <- X %*% B + b + (Y / size - mu) / (mu * (1 - mu))
      if (family == "poisson") Z <- X %*% B + b + (Y - mu) / mu
      H <- matrix(Z - X %*% B)

      opt <- pglmm_dense_optim(pglmm.LL, sd.terms, optimizer, reltol, maxit,
                               H = H, X = X, Zt = Zt, St = St, mu = mu, nested = nested,
                               family = family, size = size, REML = REML, verbose = verbose)
      sd.terms <- abs(opt$par)
      LL <- opt$value
      convcode <- opt$convergence
      niter <- opt$counts
      if (verbose) cat("var part:", iteration, LL, sd.terms, "\n")
      est.ss <- sd.terms
      est.B <- B
    }
    row.names(B) <- colnames(X)
    iterations.pql <- iteration
  }
  if (!is.na(iterations.pql) && iterations.pql > maxit.pql) {
    phyr_warn(check = "convergence", "The PQL iterations did not converge (maxit.pql = ", maxit.pql, ").")
  }

  # Extract parameters
  # variances that the optimizer (on the scale of the standard deviations,
  # without a bound) left at a tiny value: zero, as reported by the sparse code
  sd.terms[sd.terms^2 <= 1e-12] <- 0
  q.nonNested <- design$q.nonNested
  if (q.nonNested > 0) {
    sr <- sd.terms[1:q.nonNested]
  } else {
    sr <- NULL
  }
  q.Nested <- design$q.Nested
  if (q.Nested > 0) {
    sn <- sd.terms[(q.nonNested + 1):(q.nonNested + q.Nested)]
  } else {
    sn <- NULL
  }

  # add names to variance estimates to make sure they are in order
  if (!is.null(names(random.effects))) {
    re.len <- sapply(random.effects, length)
    if (length(sr)) names(sr) <- names(random.effects)[re.len == 3]
    if (length(sn)) names(sn) <- names(random.effects)[re.len %in% c(1, 2, 4)]
    names(sd.terms) <- c(names(sr), names(sn))
  }

  s2r <- sr^2
  s2n <- sn^2

  # (lchoose() and lfactorial(): factorial() overflows above 170; X and B
  # centred and scaled here, see the end for those of the data)
  eta_hat <- as.vector(X %*% B)
  if (family == "binomial") {
    logLik.glm <- sum(Y * plogis(eta_hat, log.p = TRUE) + (size - Y) * plogis(-eta_hat, log.p = TRUE) +
                        lchoose(size, Y))
  } else {
    logLik.glm <- sum(-exp(eta_hat) + Y * eta_hat - lfactorial(Y))
  }

  if (!is.null(St) && all(dim(St) == 0)) St <- NULL
  # LL at sd.terms=0: V = iW (diagonal), iV = W, log|V| = -sum(log(W))
  # Avoids a full pglmm.iV.logdetV call with all-zero params
  W_null <- if (family == "binomial") as.vector(size * mu * (1 - mu)) else as.vector(mu)
  logdetV_null <- -sum(log(W_null))
  HiVH_null <- sum(as.vector(H)^2 * W_null)
  if (REML) {
    LL_null <- 0.5 * (logdetV_null + HiVH_null +
      as.numeric(determinant(crossprod(X * sqrt(W_null)))$modulus))
  } else {
    LL_null <- 0.5 * (logdetV_null + HiVH_null)
  }
  log.lik <- logLik.glm + as.numeric(-LL + LL_null)
  # the fixed effects and the variances (binomial and poisson models have no
  # residual variance)
  k <- p + n.re
  aic <- -2 * log.lik + 2 * k
  bic <- -2 * log.lik + k * log(n)

  # X' iV X without forming the n by n matrix iV
  d.V <- if (family == "binomial") 1 / as.vector(size * mu * (1 - mu)) else 1 / as.vector(mu)
  fac.V <- pglmm_iV_factors(
    d.V, s2r, s2n, if (q.nonNested > 0) Zt else NULL, if (q.nonNested > 0) St else NULL, nested
  )
  B.cov <- B.cov.given <- solve(crossprod(X, pglmm_iV_mult_factors(fac.V, X)))
  # (the uncertainty of the variances, given the weights and the working response)
  par.cov <- pglmm_dense_par_cov(fac.V, X, as.vector(H),
                                 pglmm_dense_G(Zt, St, nested, s2r * (s2r > 1e-6), s2n * (s2n > 1e-6)), REML)
  if (is.null(par.cov)) pglmm_warn_given() else B.cov <- pglmm_add_par_cov(B.cov, par.cov)
  par.cov <- pglmm_dense_keep_par_cov(par.cov, as.numeric(c(s2r, s2n)), 1e-6, B.cov.given, x.scaling$A)
  # the fixed effects of the data (X.orig)
  B <- x.scaling$A %*% B
  row.names(B) <- colnames(X.orig)
  B.cov.scaled <- pglmm_scaled_bcov(x.scaling$A, B.cov)
  B.cov <- as.matrix(pglmm_x_unscale_cov(x.scaling$A, B.cov))
  B.cov.given <- as.matrix(pglmm_x_unscale_cov(x.scaling$A, B.cov.given))
  dimnames(B.cov) <- list(colnames(X.orig), colnames(X.orig))
  B.init <- B.init.orig
  X <- X.orig
  B.se <- as.matrix(unname(diag(B.cov)))^0.5
  B.zscore <- B / B.se
  B.pvalue <- 2 * pnorm(abs(B / B.se), lower.tail = FALSE)

  convcode <- pglmm_dense_convcode(convcode, optimizer)

  scale_factors <- compute_scale_factors(random.effects)

  results <- list(
    formula = formula, data = data, family = family, random.effects = random.effects,
    B = B, B.se = B.se, B.cov = B.cov, B.cov.scaled = B.cov.scaled, B.cov.given = B.cov.given, par.cov = par.cov, B.zscore = B.zscore, B.pvalue = B.pvalue,
    ss = sd.terms, s2n = s2n, s2r = s2r, s2resid = NULL, scale_factors = scale_factors,
    logLik = log.lik, df = k, AIC = aic,
    BIC = bic, REML = REML, bayes = FALSE, s2.init = s2.init, B.init = B.init, Y = Y, size = size, X = X,
    H = as.matrix(H), mu = mu, nested = nested, Zt = Zt, St = St,
    convcode = convcode, niter = niter, iterations.pql = iterations.pql
  )
  results <- new_communityPGLMM(results, "dense_pql")
  return(results)
}


#' Prepare data for \code{pglmm}
#'
#' This function is mainly used within \code{pglmm} but can also be used independently to
#' prepare a list of random effects, which then can be updated by users for more complex models.
#'
#' @inheritParams pglmm
#' @inheritParams pglmm_control
#' @param prep.re.effects Whether to prepare random effects for users.
#' @return A list with updated formula, random.effects, and updated cov_ranef.
#' @examples
#' dat <- data.frame(
#'   site = rep(rownames(comm_a), times = ncol(comm_a)),
#'   sp = rep(colnames(comm_a), each = nrow(comm_a)),
#'   freq = unlist(comm_a, use.names = FALSE)
#' )
#' phy <- ape::keep.tip(phylotree, unique(dat$sp))
#' re <- prep_dat_pglmm(freq ~ 1 + (1 | sp__) + (1 | site), dat, cov_ranef = list(sp = phy))
#' names(re$random.effects)
#' # the list can be extended, then given to pglmm(random.effects = )
#' fit <- pglmm(freq ~ 1, data = dat, random.effects = re$random.effects)
#' fit
#' @export
prep_dat_pglmm <- function(formula, data, cov_ranef = NULL, repulsion = FALSE,
                           prep.re.effects = TRUE, family = "gaussian",
                           add.obs.re = TRUE, bayes = FALSE, bayes_nested_matrix_as_list = FALSE,
                           standardize_cov = c("diag", "det", "none")) {
  standardize_cov <- pglmm_standardize_arg(standardize_cov)
  data <- as.data.frame(data) # in case of tibbles
  re <- pglmm_parse_re(formula, data)
  formula.nobars <- pglmm_nobars(re$formula) # fixed terms
  term.list <- re$terms

  # grouping variables as factors, with the levels in the order of appearance
  for (ig in unique(unlist(lapply(term.list, `[[`, "group")))) {
    data[, ig] <- factor(data[, ig], levels = unique(as.character(data[, ig])))
  }
  if (!prep.re.effects) {
    return(list(formula = formula.nobars, random.effects = NULL, cov_ranef_updated = NULL))
  }
  if (!length(term.list)) phyr_abort("No random terms specified, use lm or glm instead.")

  # covariance matrices of the variables with __
  phy.vars <- pglmm_re_phy_vars(term.list)
  if (length(phy.vars)) {
    if (is.null(cov_ranef)) pglmm_stop_no_cov(phy.vars[1], NULL)
    names(cov_ranef) <- gsub("__$", "", names(cov_ranef)) # remove potential trailing __
    if (!all(phy.vars %in% names(cov_ranef))) {
      pglmm_stop_no_cov(setdiff(phy.vars, names(cov_ranef))[1], cov_ranef)
    }
    # (only the elements of the phylogenetic terms: the others, e.g. of
    # variables without such terms, gave errors)
    cov_list <- parse_conv_ranef(cov_ranef[phy.vars], data, standardize = standardize_cov)
    cov_ranef_list <- cov_list$cleaned_list
    cov_ranef_updated <- cov_list$updated_orgi_list
  } else {
    cov_ranef_list <- NULL # no cov matrix needed, e.g. (1|sp@site)
    cov_ranef_updated <- NULL
  }

  term.list <- pglmm_re_repulsion(term.list, repulsion)
  has.obs <- pglmm_re_obs(term.list, data, formula.nobars, family, add.obs.re)
  random.effects <- lapply(term.list, pglmm_dense_re_term, data = data, covs = cov_ranef_list,
                           bayes = bayes, as_list = bayes_nested_matrix_as_list,
                           standardize = standardize_cov)
  names(random.effects) <- vapply(term.list, `[[`, "", "name")

  # observation-level variances for poisson and binomial (size > 1) data
  if (has.obs) {
    random.effects[["1|obs"]] <- list(Matrix::Diagonal(nrow(data)))
  }

  return(list(
    formula = formula.nobars,
    random.effects = random.effects,
    cov_ranef_updated = cov_ranef_updated
  ))
}

# The random effects of a fitted model in the format of the dense code
# (random.effects of prep_dat_pglmm(), with the covariance matrices), for
# models fitted with sparse = TRUE or method = "Laplace", which do not keep
# them: rebuilt from the formula, data, cov_ranef, repulsion (from re_terms)
# and family of the model.
pglmm_dense_random_effects <- function(object) {
  if (is.null(object$formula_original)) {
    phyr_abort("The covariance matrices of the random terms of this model are not available.")
  }
  repul <- unlist(lapply(object$re_terms, function(re.term) if (isTRUE(re.term$nested)) re.term$repulsion[re.term$phy]))
  if (is.null(repul)) repul <- FALSE
  cov.ranef <- object$cov_ranef
  if (!is.list(cov.ranef)) cov.ranef <- NULL # NA without covariance matrices
  # (fits of phyr < 1.9.7 have TRUE or FALSE, or nothing: TRUE)
  standardize <- if (is.null(object$standardize_cov)) "det" else object$standardize_cov
  field.vars <- names(cov.ranef)[vapply(cov.ranef, inherits, TRUE, what = "pglmm_field_spec")]
  # (spatial and temporal variables: identity matrices, replaced below)
  for (g in field.vars) {
    lev <- unique(as.character(object$data[[g]]))
    cov.ranef[[g]] <- diag(length(lev))
    dimnames(cov.ranef[[g]]) <- list(lev, lev)
  }
  out <- suppressMessages(prep_dat_pglmm(
    object$formula_original, object$data, cov.ranef, repulsion = repul, family = object$family,
    add.obs.re = "1|obs" %in% names(object$random.effects), standardize_cov = standardize
  ))
  if (length(field.vars)) {
    field.cov <- pglmm_field_obs_cov(object)
    out$random.effects[names(field.cov)] <- lapply(field.cov, list)
    out$cov_ranef_updated <- out$cov_ranef_updated[setdiff(names(out$cov_ranef_updated), field.vars)]
  }
  out
}

# One term of pglmm_parse_re() (with the repulsion of pglmm_re_repulsion())
# for the dense code, in the format of random.effects of pglmm():
# - non-nested terms: list(covariate, grouping factor, covar = covariance
#   matrix of its levels), the factor named after the variable (with __ for
#   phylogenetic terms);
# - nested intercepts: list(covariance matrix of the observations), from the
#   Kronecker product of the matrices of the two variables (identity matrix
#   without phylogeny), or, with bayes_nested_matrix_as_list (as_list = TRUE)
#   or a matrix that cannot be inverted with bayes = TRUE, list(1, factor,
#   covar, factor of the other variable);
# - nested slopes (bayes = TRUE only): list(covariate, factor, covar, factor of the
#   other variable), with one slope per combination of levels (not per
#   observation), or with two phylogenies, list(covariate, covariance matrix of the
#   observations).
# data has the grouping variables as factors; covs are the covariance matrices
# of parse_conv_ranef(), with rows in the order of the levels. With repulsion,
# the inverse of a covariance matrix is standardized again (standardize, as
# standardize_cov): with "diag", it has a mean diagonal of one, as the
# matrices used without repulsion; with "det", it already has a determinant of
# one (as the matrix it is the inverse of).
pglmm_dense_re_term <- function(re.term, data, covs, bayes = FALSE, as_list = FALSE,
                                standardize = "diag") {
  covariate <- if (re.term$lhs == "1") 1 else data[, re.term$lhs]
  groups <- re.term$group
  if (!re.term$nested) {
    covar.diag <- data[, groups]
    if (re.term$phy) {
      if (groups %nin% names(covs)) pglmm_stop_no_cov(groups, covs)
      out <- list(covariate, covar.diag, covar = covs[[groups]])
      names(out)[2] <- paste0(groups, "__")
    } else {
      out <- list(covariate, covar.diag, covar = diag(nlevels(covar.diag)))
      names(out)[2] <- groups
    }
    return(out)
  }
  if (re.term$lhs != "1" && !bayes) {
    phyr_abort("Nested random terms of slopes (e.g. x|sp__@site) are only available with bayes = TRUE ",
               "(and sparse = FALSE, the default for these terms).")
  }
  phy <- re.term$phy
  if (any(groups[phy] %nin% names(covs))) pglmm_stop_no_cov(groups[phy][groups[phy] %nin% names(covs)][1], covs)
  # matrix of each variable: its (inverted with repulsion) covariance matrix,
  # or the identity matrix; rows in the order of the levels
  var_matrix <- function(i) {
    if (!phy[i]) {
      levels.i <- levels(data[, groups[i]])
      return(matrix(diag(length(levels.i)), length(levels.i), dimnames = list(levels.i, levels.i)))
    }
    if (!re.term$repulsion[i]) return(covs[[groups[i]]])
    S <- solve(covs[[groups[i]]])
    if (standardize == "diag") S <- pglmm_standardize_matrix(S, "diag")
    S
  }
  var1 <- var_matrix(1)
  var2 <- var_matrix(2)
  # the intercepts of each level of the second variable, with the covariances of the
  # levels of the first one
  as_replicates <- function() {
    # (the factors named by their grouping variables: for 1|sp@site__, the
    # first is site, and the labels of ranef() and the levels of predict() of
    # bayes = TRUE were swapped when taken from the term)
    if (phy[2]) { # 1|sp@site__
      return(stats::setNames(list(covariate, data[, groups[2]], var2, data[, groups[1]]), c("", groups[2], "covar", groups[1])))
    }
    stats::setNames(list(covariate, data[, groups[1]], var1, data[, groups[2]]), c("", groups[1], "covar", groups[2])) # 1|sp@site, 1|sp__@site
  }
  if (re.term$lhs != "1" && !all(phy)) return(as_replicates())
  xout <- as(as(kronecker(var2, var1), "generalMatrix"), "CsparseMatrix")
  rownames(xout) <- colnames(xout) <- paste(
    rep(rownames(var2), each = nrow(var1)), rep(rownames(var1), nrow(var2)), sep = "___"
  )
  # the combinations in the data, e.g. not all species observed at every site
  site_sp_c <- paste(as.character(data[, groups[2]]), as.character(data[, groups[1]]), sep = "___")
  xout <- xout[site_sp_c, site_sp_c]
  # (repeated observations of a combination: see pglmm_bayes_merged())
  if (re.term$lhs != "1") return(list(covariate, xout))

  # invertible nested matrix for the bayesian version would cause an error
  if (as_list || (bayes && inherits(try(solve(xout), silent = TRUE), "try-error"))) {
    phyr_inform("nested matrix as a list")
    if (!all(phy)) return(as_replicates())
    # 1|sp__@site__: as a matrix
  }
  list(xout)
}

#' Design matrices of a model
#'
#' The response, the design matrix of the fixed effects and those of the random terms, for
#' the dense code of [pglmm()] (gaussian, binomial and poisson models).
#'
#' @rdname get_design_matrix_pglmm
#' @param na.action What to do with missing values, as in [stats::model.frame()].
#' @inheritParams pglmm
#' @inheritParams pglmm_control
#' @return A list of design matrices.
#' @examples
#' dat <- data.frame(
#'   site = rep(rownames(comm_a), times = ncol(comm_a)),
#'   sp = rep(colnames(comm_a), each = nrow(comm_a)),
#'   freq = unlist(comm_a, use.names = FALSE)
#' )
#' phy <- ape::keep.tip(phylotree, unique(dat$sp))
#' re <- prep_dat_pglmm(freq ~ 1 + (1 | sp__) + (1 | site), dat, cov_ranef = list(sp = phy))
#' dm <- get_design_matrix(freq ~ 1, dat, re$random.effects)
#' str(dm, max.level = 1)
#' @export
get_design_matrix <- function(formula, data, random.effects, na.action = NULL) {
  mframe <- model.frame(formula = formula, data = data, na.action = na.action)
  X <- model.matrix(attr(mframe, "terms"), data = mframe)
  Y <- model.response(mframe)
  # a factor response (binomial models): the first level is a failure, the
  # others successes, as glm() and the sparse code; logical: TRUE a success
  Y <- pglmm_response_numeric(Y, "binomial")
  # offset() terms of the formula (NULL if none; used by gaussian models)
  offset.values <- model.offset(mframe)
  if (!is.null(offset.values)) offset.values <- as.numeric(offset.values)
  if (is.matrix(Y) && ncol(Y) == 2) { # success, fails for binomial data
    size <- rowSums(Y)
    Y <- Y[, 1]
  } else { # other kind of binomial
    size <- rep(1, length(Y))
  }

  # if any X are NA, set corresponding Y to NA and reset X to zero (NA?)
  if (any(is.na(X))) {
    for (j in 1:dim(X)[2]) {
      na.j <- is.na(X[, j])
      Y[na.j] <- NA
      size[na.j] <- NA
      X[na.j, ] <- NA
    }
  }

  re <- random.effects
  n.re <- length(re)

  re.lengths <- sapply(re, length)
  q.nonNested <- sum(re.lengths == 3)
  q.Nested <- sum(re.lengths %in% c(1, 2, 4)) # make sure to put even just a matrix as a list of 1
  Ztt <- vector("list", length = q.nonNested)
  nested <- vector("list", length = q.Nested)
  St.lengths <- vector("numeric", length = n.re)
  ii <- 0
  jj <- 0
  for (i in 1:n.re) {
    re.i <- re[[i]]
    # non-nested terms
    if (length(re.i) == 3) {
      # sparse indicator matrix (observations by levels), times the covariate
      # for slopes; then Zt.i = chol(covar) %*% t(Z.i), kept sparse
      f.i <- re.i[[2]]
      ok.i <- !is.na(f.i)
      Z.i <- Matrix::sparseMatrix(
        i = which(ok.i), j = as.integer(f.i)[ok.i],
        x = rep_len(as.numeric(re.i[[1]]), nrow(data))[ok.i],
        dims = c(nrow(data), nlevels(f.i))
      )
      covar.i <- as.matrix(re.i[[3]])
      if (all(covar.i[row(covar.i) != col(covar.i)] == 0)) {
        R.i <- Matrix::Diagonal(x = sqrt(diag(covar.i)))
      } else {
        R.i <- as(as(chol(covar.i), "generalMatrix"), "CsparseMatrix")
      }
      Zt.i <- as(as(R.i %*% Matrix::t(Z.i), "generalMatrix"), "CsparseMatrix")
      ii <- ii + 1
      Ztt[[ii]] <- Zt.i
      St.lengths[ii] <- nlevels(re.i[[2]])
    }

    # nested terms
    if (length(re.i) %in% c(1, 2, 4)) {
      jj <- jj + 1
      if (length(re.i) <= 2) { # a matrix as is, or slopes, list(covariate, matrix)
        cov.i <- re.i[[length(re.i)]]
        if (!inherits(cov.i, c("matrix", "Matrix"))) {
          phyr_abort("random term with length ", length(re.i), " does not end with a cov matrix")
        }
        if (length(re.i) == 2) {
          x.i <- rep_len(as.numeric(re.i[[1]]), nrow(data))
          cov.i <- as(as(as(cov.i * tcrossprod(x.i), "CsparseMatrix"), "generalMatrix"), "CsparseMatrix")
        }
        # if(nrow(cov.i) != nrow(X)) stop("random term with length 1 has different number of rows") # Nas problems
        if (!inherits(cov.i, "Matrix")) cov.i <- as(cov.i, "dgCMatrix") # to make cpp work, as cpp use sp_mat type
        nested[[jj]] <- cov.i
      }

      if (length(re.i) == 4) { # this is okay for sp__@site, but not work if we also specify site__
        # if site__ within nested terms, we just use a cov.i whithin prep_dat_pglmm()
        # another way to do this, which does not require reorder
        Z.1 <- matrix(0, nrow = nrow(data), ncol = nlevels(re.i[[2]]))
        Z.2 <- matrix(0, nrow = nrow(data), ncol = nlevels(re.i[[4]]))
        counter <- 0
        for (i.levels in levels(re.i[[2]])) {
          counter <- counter + 1
          Z.1[, counter] <- re.i[[1]] * as.numeric(i.levels == re.i[[2]])
        }
        counter <- 0
        for (i.levels in levels(re.i[[4]])) {
          counter <- counter + 1
          Z.2[, counter] <- as.numeric(i.levels == re.i[[4]])
        }
        Z.1 <- chol(re.i[[3]]) %*% t(Z.1)
        # Z.1 <- tcrossprod(chol(re.i[[3]]), Z.1)
        # Z.2 <- t(Z.2)
        # use Z.2 to mask non-nested Z.1
        # nested[[jj]] <- (t(Z.1) %*% Z.1) * (t(Z.2) %*% Z.2)
        nested[[jj]] <- as(as(crossprod(Z.1) * tcrossprod(Z.2), "generalMatrix"), "CsparseMatrix")
      }
    }
  }

  stopifnot(q.nonNested == ii)
  stopifnot(q.Nested == jj)

  if (q.nonNested > 0) {
    lens <- St.lengths[seq_len(q.nonNested)]
    St <- as(Matrix::sparseMatrix(
      i = rep(seq_len(q.nonNested), lens), j = seq_len(sum(lens)), x = 1,
      dims = c(q.nonNested, sum(lens))
    ), "generalMatrix")
    Zt <- as(as(do.call(rbind, Ztt), "generalMatrix"), "CsparseMatrix")
  } else {
    St <- NULL # for cpp
    Zt <- NULL
  }

  # code to allow NAs in the data for either Y or X
  if (any(is.na(Y))) {
    pickY <- !is.na(Y)
    Y <- Y[pickY]
    size <- size[pickY]
    if (!is.null(offset.values)) offset.values <- offset.values[pickY]
    X <- X[pickY, , drop = FALSE]
    if (q.nonNested > 0) {
      Zt <- Zt[, pickY]
    }
    if (q.Nested > 0) {
      for (i in 1:q.Nested) nested[[i]] <- nested[[i]][pickY, pickY]
    }
  }

  return(list(
    St = St, Zt = Zt, X = X, Y = Y, nested = nested,
    q.nonNested = q.nonNested, q.Nested = q.Nested, size = size, offset = offset.values
  ))
}

# Log likelihood function for gaussian model
pglmm_gaussian_LL_calc <- function(par, X, Y, Zt, St, nested = NULL,
                                   REML, verbose, optim_ll = TRUE) {
  n <- dim(X)[1]
  p <- dim(X)[2]

  par.split <- pglmm_dense_par(par, Zt, St, nested)
  sr <- par.split$sr
  sn <- par.split$sn
  U <- par.split$U
  Ut <- par.split$Ut
  q.nonNested <- par.split$q.nonNested
  q.Nested <- par.split$q.Nested

  if (q.Nested == 0) {
    iA <- Matrix::Diagonal(n)
    Ishort <- Matrix::Diagonal(nrow(Ut))
    Ut.iA.U <- Ut %*% U
    # Ut.iA.U <- tcrossprod(Ut)
    # Woodbury identity
    iV <- iA - U %*% solve(Ishort + Ut.iA.U) %*% Ut
    # iV <- iA - crossprod(Ut, solve(Ishort + Ut.iA.U)) %*% Ut
  } else {
    A <- Matrix::Diagonal(n)
    for (j in 1:q.Nested) {
      A <- A + sn[j]^2 * nested[[j]]
    }
    # Use sparse Matrix operations: Matrix::solve exploits block-diagonal structure in A
    # (e.g., kron(I_n_site, Vphy)) via CHOLMOD — O(n_site × n_sp³) vs O(n³) dense.
    iA <- Matrix::solve(A)
    logdetA <- as.numeric(Matrix::determinant(A, logarithm = TRUE)$modulus)
    if (q.nonNested > 0) {
      Ishort <- Matrix::Diagonal(nrow(Ut))
      Ut.iA.U <- Ut %*% iA %*% U
      iV <- iA - iA %*% U %*% solve(Ishort + Ut.iA.U) %*% Ut %*% iA
    } else {
      iV <- iA
    }
  }

  # denom <- t(X) %*% iV %*% X
  denom <- crossprod(X, iV) %*% X
  # num <- t(X) %*% iV %*% Y
  num <- crossprod(X, iV) %*% Y
  B <- solve(denom, num)
  B <- as.matrix(B)
  H <- Y - X %*% B

  if (q.Nested == 0) {
    # Sylvester identity
    logdetV <- determinant(Ishort + Ut.iA.U)$modulus[1]
    if (is.infinite(logdetV)) {
      logdetV <- 2 * sum(log(diag(chol(Ishort + Ut.iA.U))))
    }
  } else {
    # OPT-B: matrix-det lemma — log|V| = log|A| + log|I + Ut A⁻¹ U| (O(Q³) vs O(n³) LU)
    if (q.nonNested > 0) {
      Ishort_Ut_iA_U <- as.matrix(Ishort + Ut.iA.U)
      logdet_mid <- tryCatch(
        determinant(Ishort_Ut_iA_U, logarithm = TRUE)$modulus[1],
        error = function(e) Inf
      )
      if (is.infinite(logdet_mid)) {
        logdet_mid <- 2 * sum(log(diag(chol(Ishort_Ut_iA_U))))
      }
      logdetV <- logdetA + logdet_mid
    } else {
      logdetV <- logdetA
    }
    if (is.infinite(logdetV)) {
      return(10^10)
    }
  }

  if (REML == TRUE) {
    # concentrated REML likelihood function
    # s2.conc <- t(H) %*% iV %*% H/(n - p)
    s2resid <- as.numeric(crossprod(H, iV) %*% H / (n - p))
    # s2resid <- as.numeric(crossprod(H, iV) %*% H/n)
  } else {
    # concentrated ML likelihood function
    # s2.conc <- t(H) %*% iV %*% H/n
    s2resid <- as.numeric(crossprod(H, iV) %*% H / n)
  }

  # LL for optim
  if (optim_ll) {
    if (REML) {
      LL <- 0.5 * ((n - p) * log(s2resid) + logdetV + (n - p) +
        determinant(denom)$modulus[1])
    } else {
      LL <- 0.5 * (n * log(s2resid) + logdetV + n)
    }
    if (verbose == TRUE) show(c(as.numeric(LL), par))
    return(as.numeric(LL))
  }

  # calc after optim
  iV <- iV / s2resid
  s2r <- s2resid * sr^2
  s2n <- s2resid * sn^2
  # OPT-F: denom = X'iV_unscaled*X already computed; denom/s2resid = X'(iV/s2resid)*X
  # Use as.matrix() to avoid Matrix::solve() dispatch, which calls .solve.checkCond()
  # for matrix inversion and can throw on Ubuntu/OpenBLAS with near-singular denom.
  denom_mat <- as.matrix(denom) / s2resid
  B.cov <- tryCatch(
    solve(denom_mat),
    error = function(e) {
      warning("Near-singular information matrix; standard errors are unreliable.",
              call. = FALSE, immediate. = TRUE)
      matrix(NA_real_, nrow(denom_mat), ncol(denom_mat))
    }
  )
  B.se <- as.matrix(diag(B.cov))^0.5

  results <- list(
    B = B, B.se = B.se, B.cov = B.cov, sr = sr, sn = sn, s2n = s2n,
    s2r = s2r, s2resid = s2resid, H = H, iV = iV
  )
  return(results)
}

# Log likelihood function for binomial and poisson models
pglmm.LL <- function(par, H, X, Zt, St, mu, nested, REML = TRUE,
                     verbose = FALSE, family = family, size) {
  par <- abs(par)
  iVdet <- pglmm.iV.logdetV(
    par = par, Zt = Zt, St = St, mu = mu, nested = nested,
    logdet = TRUE, family = family, size = size
  )

  iV <- iVdet$iV
  logdetV <- iVdet$logdetV
  if (REML == TRUE) {
    # REML likelihood function
    LL <- 0.5 * (logdetV + t(H) %*% iV %*% H + determinant(t(X) %*% iV %*% X)$modulus[1])
  } else {
    # ML likelihood function
    LL <- 0.5 * (logdetV + t(H) %*% iV %*% H)
  }
  if (verbose == TRUE) show(c(as.numeric(LL), par))

  return(as.numeric(LL))
}

# utilis function for binomial and poisson models
pglmm.iV.logdetV <- function(par, Zt, St, mu, nested, logdet = TRUE, family, size) {
  par.split <- pglmm_dense_par(par, Zt, St, nested)
  sr <- par.split$sr
  sn <- par.split$sn
  U <- par.split$U
  Ut <- par.split$Ut
  q.nonNested <- par.split$q.nonNested
  q.Nested <- par.split$q.Nested

  if (q.Nested == 0) {
    if (family == "binomial") iA <- Matrix::Diagonal(x = as.vector(size * mu * (1 - mu)))
    if (family == "poisson") iA <- Matrix::Diagonal(x = as.vector(mu))
    Ishort <- Matrix::Diagonal(nrow(Ut))
    Ut.iA.U <- Ut %*% iA %*% U
    # Woodbury identity
    iV <- iA - iA %*% U %*% solve(Ishort + Ut.iA.U) %*% Ut %*% iA
    if (logdet) {
      # logdetV
      logdetV <- determinant(Ishort + Ut.iA.U)$modulus[1] - determinant(iA)$modulus[1]
      if (is.infinite(logdetV)) {
        logdetV <- 2 * sum(log(diag(chol(Ishort + Ut.iA.U)))) - determinant(iA)$modulus[1]
      }
    }
  } else {
    if (family == "binomial") A <- Matrix::Diagonal(x = as.vector(1 / (size * mu * (1 - mu))))
    if (family == "poisson") A <- Matrix::Diagonal(x = as.vector(1 / mu))
    for (j in 1:q.Nested) {
      A <- A + sn[j]^2 * nested[[j]]
    }
    iA <- solve(A)

    if (q.nonNested > 0) {
      Ishort <- Matrix::Diagonal(nrow(Ut))
      Ut.iA.U <- Ut %*% iA %*% U
      iV <- iA - iA %*% U %*% solve(Ishort + Ut.iA.U) %*% Ut %*% iA
    } else {
      iV <- iA
    }
    if (logdet) {
      # Matrix-det lemma: log|V| = log|A| + log|I + Ut*iA*U|
      # determinant(A) exploits sparse structure of A — O(nnz), not O(n^3).
      # determinant(Ishort + Ut.iA.U) is Q x Q — cheap.
      # Replaces determinant(iV) which requires O(n^3) dense LU on the full iV.
      logdetA <- as.numeric(determinant(A)$modulus)
      if (q.nonNested > 0) {
        logdetV <- logdetA + as.numeric(determinant(Ishort + Ut.iA.U)$modulus)
      } else {
        logdetV <- logdetA # V = A when q.nonNested = 0
      }
    }
  }
  if (logdet) {
    return(list(iV = iV, logdetV = logdetV))
  } else {
    return(list(iV = iV))
  }
}

# utilis function for binomial and poisson models
pglmm.V <- function(par, Zt, St, mu, nested, family, size) {
  par.split <- pglmm_dense_par(par, Zt, St, nested)
  sr <- par.split$sr
  sn <- par.split$sn
  U <- par.split$U
  Ut <- par.split$Ut
  q.nonNested <- par.split$q.nonNested
  q.Nested <- par.split$q.Nested

  if (missing(mu)) {
    iW <- diag(0, if (is.null(Zt)) nrow(nested[[1]]) else ncol(Zt))
  } else {
    if (family == "binomial") iW <- diag(as.vector(1 / (size * mu * (1 - mu))))
    if (family == "poisson") iW <- diag(as.vector(1 / mu))
  }

  if (q.Nested == 0) {
    A <- iW
  } else {
    A <- iW
    for (j in 1:q.Nested) {
      A <- A + sn[j]^2 * nested[[j]]
    }
  }
  if (q.nonNested > 0) {
    V <- A + U %*% Ut
  } else {
    V <- A
  }
  return(V)
}

# Random terms for phylo_only = TRUE (pglmm_compare()): keep the terms of
# pglmm_parse_re(phylo_only = TRUE) (terms, without the non-phylogenetic
# partner (1 | sp) of each non-nested phylogenetic term (1 | sp__)), and give
# the phylogenetic term as a term with one value per observation (a matrix, as
# nested terms), with the covariance matrix of the species of the
# observations. With one row per species, this is the covariance matrix of the
# phylogeny in the order of the rows.
pglmm_phylo_only_re <- function(random.effects, terms) {
  random.effects <- random.effects[names(random.effects) %in%
                                     c(vapply(terms, `[[`, "", "name"), "1|obs")]
  for (re.term in terms) {
    if (!isTRUE(re.term$phylo_only)) next
    re.i <- random.effects[[re.term$name]]
    if (re.term$lhs != "1") {
      phyr_abort("Only intercepts of phylogenetic terms, e.g. (1 | sp__), are allowed here.")
    }
    group.factor <- re.i[[2]]
    V <- as.matrix(re.i[[3]])[as.integer(group.factor), as.integer(group.factor), drop = FALSE]
    dimnames(V) <- list(as.character(group.factor), as.character(group.factor))
    random.effects[[re.term$name]] <- list(V)
  }
  random.effects
}


#' Covariance matrix of the observations given by random terms
#'
#' \code{pglmm_matrix_structure} produces the entire
#' covariance matrix structure (V) when you specify random effects.
#' @param ss Standard deviation of the random terms: one value for all of them, or one per term in the
#'   order of the terms of [prep_dat_pglmm()].
#' @rdname pglmm-matrix-structure
#' @inheritParams pglmm
#' @inheritParams pglmm_control
#' @examples
#' dat <- data.frame(
#'   site = rep(rownames(comm_a)[1:5], times = 6),
#'   sp = rep(colnames(comm_a)[1:6], each = 5),
#'   freq = 1
#' )
#' phy <- ape::keep.tip(phylotree, unique(dat$sp))
#' V <- pglmm_matrix_structure(freq ~ 1 + (1 | sp__) + (1 | site), data = dat,
#'   cov_ranef = list(sp = phy))
#' dim(V)
#' @export
#' @return The covariance matrix of the observations, with one row and one column per row of the data.
#'
pglmm_matrix_structure <- function(formula, data = list(), family = "binomial",
                                   cov_ranef, repulsion = FALSE, ss = 1, cpp = TRUE) {
  dat_prepared <- prep_dat_pglmm(formula, data, cov_ranef, repulsion, family = family)
  formula <- dat_prepared$formula
  random.effects <- dat_prepared$random.effects

  design <- get_design_matrix(formula, data, random.effects, na.action = NULL)
  X <- design$X
  Y <- design$Y
  St <- design$St
  Zt <- design$Zt
  nested <- design$nested
  size <- design$size

  if (cpp) {
    # (only nested terms)
    if (is.null(St)) St <- as(matrix(0, 0, 0), "sparseMatrix")
    if (is.null(Zt)) Zt <- as(matrix(0, 0, 0), "sparseMatrix")
    V <- pglmm_V(
      par = array(ss, c(1, length(random.effects))),
      Zt = Zt, mu = matrix(0, nrow(X), 1), St = St,
      nested = nested, missing_mu = TRUE,
      family = family, totalSize = size
    )
  } else {
    V <- pglmm.V(
      par = array(ss, c(1, length(random.effects))),
      Zt = Zt, St = St, nested = nested, family = family, size = size
    )
  }

  return(V)
}


# ---- steps shared by the dense code ----

# The optimizer of the variances (fn of the standard deviations par; the other
# arguments of fn in ...): optim() for "Nelder-Mead" (L-BFGS-B with one random
# term, q = 1: optim()'s Nelder-Mead is unreliable in one dimension), the
# derivative-free algorithms of nloptr for the others ("lbfgs" needs the C++
# code: subplex here). Returns the results as those of optim().
pglmm_dense_optim <- function(fn, par, optimizer, reltol, maxit, ...) {
  if (optimizer == "Nelder-Mead") {
    if (length(par) > 1) {
      return(optim(fn = fn, par = par, ..., method = "Nelder-Mead",
                   control = list(maxit = maxit, reltol = reltol)))
    }
    return(optim(fn = fn, par = par, ..., method = "L-BFGS-B", control = list(maxit = maxit)))
  }
  nlopt_algor <- switch(optimizer, bobyqa = "NLOPT_LN_BOBYQA", "nelder-mead-nlopt" = "NLOPT_LN_NELDERMEAD",
                        subplex = "NLOPT_LN_SBPLX", lbfgs = "NLOPT_LN_SBPLX")
  opts <- list("algorithm" = nlopt_algor, "ftol_rel" = reltol, "ftol_abs" = reltol,
               "xtol_rel" = 0.0001, "maxeval" = maxit)
  nlopt.fit <- nloptr::nloptr(x0 = par, eval_f = fn, opts = opts, ...)
  list(par = nlopt.fit$solution, value = nlopt.fit$objective, counts = nlopt.fit$iterations,
       convergence = nlopt.fit$status, message = nlopt.fit$message)
}

# The convergence code of the optimizer (optim(): 0 for success; nloptr: 1-4),
# with a warning if it did not converge: 0 for success with all optimizers
pglmm_dense_convcode <- function(convcode, optimizer) {
  if (optimizer == "Nelder-Mead") {
    if (convcode != 0) {
      phyr_warn(check = "convergence", "Optimizer (Nelder-Mead) did not converge (convcode = ", convcode,
                "). Estimates may be unreliable. Consider increasing maxit.")
    }
    return(convcode)
  }
  if (convcode >= 5 || convcode < 0) {
    phyr_warn(check = "convergence", "Optimizer (", optimizer, ") did not converge (nloptr status = ", convcode,
              "). Estimates may be unreliable. Consider increasing maxit.")
  }
  if (convcode >= 1 && convcode <= 4) 0 else convcode
}

# The standard deviations of the non-nested (sr) and nested (sn) random terms
# in par, and for the non-nested terms, U = Z diag(sr per column) (Ut its
# transpose; NULL without non-nested terms)
pglmm_dense_par <- function(par, Zt, St, nested) {
  U <- Ut <- sr <- NULL
  q.nonNested <- 0
  if (!is.null(St)) {
    q.nonNested <- dim(St)[1]
    sr <- Re(par[1:q.nonNested])
    sr.col <- as.vector(matrix(sr, nrow = 1) %*% St)
    sr.col <- Matrix::Diagonal(x = sr.col)
    Ut <- sr.col %*% Zt
    U <- t(Ut)
  }
  q.Nested <- length(nested)
  sn <- if (q.Nested > 0) Re(par[(q.nonNested + 1):(q.nonNested + q.Nested)])
  list(sr = sr, sn = sn, U = U, Ut = Ut, q.nonNested = q.nonNested, q.Nested = q.Nested)
}
