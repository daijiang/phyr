# Draws from the joint posterior of models fitted with bayes = TRUE ----
#
# The posterior of INLA is a mixture over the values of the hyperparameters it
# visited (the configurations): given each of them, the latent values (random and
# fixed effects) are Gaussian with a sparse precision matrix. INLA::inla.posterior.sample()
# starts the inla binary once per configuration (25 for 4 hyperparameters: 12 s
# also for small data). Here, each configuration takes one sparse Cholesky factor
# (CHOLMOD). The distribution is the same: the same weights of the configurations,
# means (improved.mean) and precision matrices.
#
# Cases that need more than this are left to INLA: skewness corrections of
# the marginals, constraints, and the "classic" mode, whose latent values
# include the linear predictor.

# k draws. select: the names (tags) of the latent values wanted: "Predictor" or
# "APredictor" (the linear predictor, with the offset), names of f() terms and
# fixed effects. A list: latent (a matrix, one column per draw, with the row names
# "<tag>:<index>" of INLA) and hyper (the hyperparameters, on the scale of the
# summaries of INLA, one row each)
pglmm_bayes_posterior_draws <- function(fit, k, select) {
  out <- if (pglmm_bayes_can_draw(fit$misc$configs)) {
    tryCatch(pglmm_bayes_draws_cholesky(fit, k, select), phyr_no_draws = function(e) NULL)
  }
  if (is.null(out)) out <- pglmm_bayes_draws_inla(fit, k, select)
  out
}

# A statistic of k draws of the first n.rows values of the linear predictor ("APredictor") that is calculated from blocks of
# at most max.size values, for the memory: value <- add(value, latent) for each block (the draws in
# columns), from value = start. Each configuration is factored once (and not for each block, as with several calls of
# pglmm_bayes_posterior_draws(), most of the time of the DIC of ordinal models with 15000 observations)
pglmm_bayes_predictor_fold <- function(fit, k, n.rows, start, add, max.size) {
  if (pglmm_bayes_can_draw(fit$misc$configs)) {
    value <- start
    done <- tryCatch({
      pglmm_bayes_draws_cholesky(fit, k, "APredictor", n.rows = n.rows, max.size = max.size,
                                 use = function(latent) value <<- add(value, latent))
      TRUE
    }, phyr_no_draws = function(e) FALSE)
    if (done) return(value)
  }
  value <- start
  n.batch <- min(max(ceiling(k * nrow(fit$summary.linear.predictor) / max.size), 1), k)
  for (size in tabulate(rep_len(seq_len(n.batch), k), n.batch)) {
    value <- add(value, pglmm_bayes_draws_inla(fit, size, "APredictor")$latent[seq_len(n.rows), , drop = FALSE])
  }
  value
}

pglmm_bayes_can_draw <- function(configs) {
  isTRUE(configs$.preopt) && !isTRUE(configs$lite) && is.null(configs$constr) &&
    all(vapply(configs$config, function(cf) {
      !is.null(cf$Q) && all(is.finite(cf$improved.mean)) && !any(cf$skewness != 0, na.rm = TRUE)
    }, TRUE))
}

pglmm_bayes_draws_inla <- function(fit, k, select) {
  s <- INLA::inla.posterior.sample(k, fit, selection = stats::setNames(as.list(rep(0, length(select))), select),
                                   num.threads = "1:1", seed = pglmm_inla_seed())
  # (one column per sample, also for k = 1 or one hyperparameter)
  bind <- function(x, names) matrix(unlist(x, use.names = FALSE), ncol = k, dimnames = list(names, NULL))
  list(latent = bind(lapply(s, function(x) x$latent), rownames(s[[1]]$latent)),
       hyper = bind(lapply(s, function(x) x$hyperpar), names(s[[1]]$hyperpar)))
}

# (n.rows, use and max.size: see pglmm_bayes_predictor_fold())
pglmm_bayes_draws_cholesky <- function(fit, k, select, n.rows = NULL, use = NULL, max.size = Inf) {
  # (for the coefficients given to INLA)
  configs <- pglmm_bayes_scaled_configs(fit$misc$configs)
  x.scaling <- configs$x.scaling
  scaled <- NULL
  # the latent values wanted: rows of the latent values x of the configurations,
  # or linear combinations of them (the linear predictor, A x + offset)
  contents <- configs$contents
  is.predictor <- contents$tag %in% c("APredictor", "Predictor")
  tags <- rep(contents$tag[!is.predictor], contents$length[!is.predictor])
  index <- unlist(lapply(contents$length[!is.predictor], seq_len))
  predictor <- intersect(select, c("APredictor", "Predictor"))
  A <- offset.values <- NULL
  if (length(predictor)) {
    if (length(select) > 1) stop("the linear predictor is drawn alone")
    A <- configs$A
    offset.values <- configs$offsets
    if (predictor == "APredictor") {
      A <- configs$pA %*% A
      offset.values <- offset.values[seq_len(nrow(A))]
    } else {
      offset.values <- offset.values[nrow(configs$pA) + seq_len(nrow(A))]
    }
    if (!is.null(n.rows)) {
      A <- A[seq_len(n.rows), , drop = FALSE]
      offset.values <- offset.values[seq_len(n.rows)]
    }
    latent.names <- paste0(predictor, ":", seq_len(nrow(A)))
  } else {
    rows <- which(tags %in% select)
    latent.names <- paste0(tags, ":", index)[rows]
  }

  log.weight <- vapply(configs$config, function(cf) cf$log.posterior, 0)
  drawn <- sort(sample.int(length(log.weight), k, replace = TRUE, prob = exp(log.weight - max(log.weight))))
  if (is.null(use)) latent <- matrix(0, length(latent.names), k, dimnames = list(latent.names, NULL))
  hyper <- matrix(0, nrow(fit$summary.hyperpar), k, dimnames = list(rownames(fit$summary.hyperpar), NULL))
  # (left to INLA, see pglmm_bayes_posterior_draws())
  not.definite <- function(e) {
    stop(structure(class = c("phyr_no_draws", "error", "condition"), list(message = conditionMessage(e), call = NULL)))
  }
  for (i in unique(drawn)) {
    cf <- configs$config[[i]]
    cols <- which(drawn == i)
    # (Q: INLA stores its upper triangle)
    Q <- Matrix::forceSymmetric(cf$Q, "U")
    if (!is.null(use)) {
      sampler <- tryCatch(pglmm_precision_sampler(Q), error = not.definite, warning = not.definite)
      size <- max(floor(max.size / max(nrow(Q), nrow(A))), 1)
      for (block in split(cols, ceiling(seq_along(cols) / size))) {
        x <- cf$improved.mean + tryCatch(sampler(length(block)), error = not.definite, warning = not.definite)
        use(as.matrix(A %*% x) + offset.values)
      }
      next
    }
    x <- cf$improved.mean + tryCatch(pglmm_draw_precision(Q, length(cols)), error = not.definite, warning = not.definite)
    latent[, cols] <- if (is.null(A)) x[rows, , drop = FALSE] else as.matrix(A %*% x) + offset.values
    hyper[, cols] <- vapply(seq_along(cf$theta), function(j) as.numeric(fit$misc$from.theta[[j]](cf$theta[[j]])), 0)
  }
  if (!is.null(use)) return(invisible(NULL))
  if (is.null(A) && !is.null(x.scaling) && any(rows %in% x.scaling$at)) {
    # the coefficients of X; scaled: those given to INLA
    if (!all(x.scaling$at %in% rows)) stop("the fixed effects are drawn together")
    at <- match(x.scaling$at, rows)
    scaled <- latent[at, , drop = FALSE]
    latent[at, ] <- pglmm_bayes_fixed_from_scaled(scaled, x.scaling)
  }
  list(latent = latent, hyper = hyper, scaled = scaled)
}

# The leave-one-out predictions of a gaussian model fitted with bayes = TRUE: the posterior
# mean of the linear predictor of each observation given the others. Given the
# hyperparameters (a configuration of INLA), the linear predictor of observation i has mean
# m and variance v, and without y[i], with s2 its residual variance,
#   mean y - (y - m) / (1 - v / s2),  variance v / (1 - v / s2).
# The weight of each configuration without y[i] is its posterior weight divided by the
# density of y[i] given the others. (The same as refitting without each observation.)
pglmm_bayes_leave_one_out <- function(x) {
  fit <- x$inla.model
  configs <- pglmm_bayes_scaled_configs(fit$misc$configs)
  if (!isTRUE(configs$.preopt) || !is.null(configs$constr) || is.null(configs$config[[1]]$Q)) {
    phyr_abort("The leave-one-out predictions (gaussian.pred = \"tip_rm\") of models fitted with bayes = TRUE ",
               "need the posterior samples: refit the model with posterior.sample = TRUE.")
  }
  n <- nrow(x$X)
  y <- as.vector(x$Y)
  rows <- seq_len(n)
  if (pglmm_bayes_has_A(x)) {
    A <- (configs$pA %*% configs$A)[rows, , drop = FALSE]
    offset.values <- configs$offsets[rows]
  } else {
    A <- configs$A[rows, , drop = FALSE]
    offset.values <- configs$offsets[nrow(configs$pA) + rows]
  }
  At <- Matrix::t(A)
  prior.wt <- if (is.null(x$prior.weights)) rep(1, n) else x$prior.weights
  chunks <- split(rows, ceiling(rows / 1000)) # (to limit memory)
  means <- log.weights <- matrix(NA_real_, n, length(configs$config))
  for (i in seq_along(configs$config)) {
    cf <- configs$config[[i]]
    s2 <- 1 / as.numeric(fit$misc$from.theta[[1]](cf$theta[[1]])) / prior.wt
    L <- Matrix::Cholesky(Matrix::forceSymmetric(cf$Q, "U"), LDL = FALSE, perm = TRUE)
    m <- as.vector(A %*% cf$improved.mean) + offset.values
    v <- unlist(lapply(chunks, function(j) {
      Matrix::colSums(At[, j, drop = FALSE] * Matrix::solve(L, At[, j, drop = FALSE], system = "A"))
    }), use.names = FALSE)
    ratio <- pmax(1 - v / s2, 1e-10)
    means[, i] <- y - (y - m) / ratio
    log.weights[, i] <- cf$log.posterior -
      stats::dnorm(y, means[, i], sqrt(v / ratio + s2), log = TRUE)
  }
  w <- exp(log.weights - apply(log.weights, 1, max))
  rowSums(means * w) / rowSums(w)
}

#' Posterior draws of the parameters of a Bayesian model
#'
#' Draws from the posterior of the fixed effects, the variances of the random terms and the
#' other parameters of a model fitted by [pglmm()] or [pglmm_compare()] with `bayes = TRUE`, e.g. to
#' compute the posterior of a function of several parameters.
#'
#' The values of a row are drawn together, so that correlations between the parameters are
#' kept (those between the variances and other hyperparameters approximately: INLA explores them on
#' a grid). The distribution of each parameter is its posterior in the fitted model,
#' the one of [confint()] and [summary()]. INLA is not run again.
#'
#' For draws of the fitted values or predictions, use [simulate()][simulate.communityPGLMM] with
#' `full = TRUE`, or the intervals of [predict()][predict.communityPGLMM]; for the credible intervals
#' of the parameters with other levels, `confint(fit, level = 0.8)`.
#'
#' @param object A model fitted with `bayes = TRUE` (and `posterior.sample = TRUE`, the default).
#' @param ndraws Number of draws.
#' @return A data frame with one row per draw and one column per parameter, with the names of
#'   [confint()]: the fixed effects, the variances of the random terms (and `residual`), and
#'   if the model has them, ranges, `rho` and correlations of random terms, the dispersion parameter
#'   (`theta`, `shape` or `phi`), the `power` of Tweedie models, the cutpoints `cutzero` and `cutone` of ordered
#'   beta models and those of ordinal models (e.g. `low|medium`, without the first one, 0), and the
#'   probability of zero inflation `zi` (or the
#'   coefficients of `ziformula`, `zi~...`). Use [set.seed()] for reproducible draws.
#' @seealso [plot_bayes()], [confint.communityPGLMM()]
#' @examples
#' \donttest{
#' if (requireNamespace("INLA", quietly = TRUE)) {
#'   dat <- data.frame(
#'     site = rep(rownames(comm_a), times = ncol(comm_a)),
#'     sp = rep(colnames(comm_a), each = nrow(comm_a)),
#'     freq = unlist(comm_a, use.names = FALSE)
#'   )
#'   dat$shade <- envi$shade[match(dat$site, envi$site)]
#'   phy <- ape::keep.tip(phylotree, unique(dat$sp))
#'   fit <- pglmm(freq ~ shade + (1 | sp__) + (1 | site), data = dat,
#'     cov_ranef = list(sp = phy), bayes = TRUE)
#'   draws <- pglmm_posterior_draws(fit, ndraws = 2000)
#'   head(draws)
#'   # an 80% credible interval
#'   quantile(draws$shade, c(0.1, 0.9))
#'   # the proportion of the variance among species that is phylogenetic
#'   quantile(draws[["1|sp__"]] / (draws[["1|sp"]] + draws[["1|sp__"]]), c(0.025, 0.5, 0.975))
#' }
#' }
#' @export
pglmm_posterior_draws <- function(object, ndraws = 1000) {
  if (!inherits(object, "communityPGLMM") || !pglmm_is_bayes(object)) {
    phyr_abort("pglmm_posterior_draws() is for models fitted by pglmm() or pglmm_compare() with bayes = TRUE.")
  }
  if (!is.numeric(ndraws) || length(ndraws) != 1 || !is.finite(ndraws) || ndraws < 1) {
    phyr_abort("ndraws should be a number of draws, 1 or more.")
  }
  ndraws <- as.integer(ndraws)
  fit <- object$inla.model
  if (is.null(fit$misc$configs)) {
    phyr_abort("The model has no posterior samples: refit it with posterior.sample = TRUE.")
  }
  if (is.null(object$hyper.terms) || is.null(fit$internal.marginals.hyperpar)) {
    phyr_abort("The model was fitted by an earlier version of phyr: refit it.")
  }
  # (at least 1000 draws, for the ranks below; ndraws of them are returned)
  k <- max(ndraws, 1000L)
  fixed.names <- if (!is.null(fit$names.fixed)) fit$names.fixed else rownames(fit$summary.fixed)
  is.ordinal <- isTRUE(object$cut.setup$ordinal) && length(object$cut.setup$start) > 1
  joint <- pglmm_bayes_posterior_draws(fit, k, c(fixed.names, if (is.ordinal) "inla_cut"))
  # each parameter: the quantiles of its marginal posterior at the ranks of its joint
  # draws (a copula), as the joint draws are Gaussian mixtures over a few values of the
  # hyperparameters
  to.marginal <- function(x, marginal) {
    u <- (rank(x, ties.method = "random") - stats::runif(k)) / k
    INLA::inla.qmarginal(u, marginal)
  }
  latent <- joint$latent[match(paste0(fixed.names, ":1"), rownames(joint$latent)), , drop = FALSE]
  x.scaling <- fit$x.scaling
  fixed <- if (length(x.scaling$marginals)) {
    # (the coefficients given to INLA, see pglmm_bayes_unscale_x(): the intercept and a slope
    # of a covariate far from zero are almost perfectly correlated)
    g <- if (is.null(joint$scaled)) solve.default(x.scaling$A, latent - x.scaling$shift, tol = 0) else joint$scaled
    g <- do.call(rbind, lapply(seq_along(fixed.names), function(j) to.marginal(g[j, ], x.scaling$marginals[[j]])))
    b <- pglmm_bayes_fixed_from_scaled(g, x.scaling)
    lapply(seq_along(fixed.names), function(j) b[j, ])
  } else {
    lapply(seq_along(fixed.names), function(j) to.marginal(latent[j, ], fit$marginals.fixed[[j]]))
  }
  names(fixed) <- colnames(object$X)
  # (the hyperparameters on the internal scale of INLA)
  hyper <- lapply(seq_len(nrow(joint$hyper)), function(j) {
    to.marginal(joint$hyper[j, ], fit$internal.marginals.hyperpar[[j]])
  })
  is.zi.coef <- rep(FALSE, length(hyper))
  if (!is.null(object$zi.scaling)) is.zi.coef[pglmm_bayes_zi_rows(rownames(fit$summary.hyperpar))] <- TRUE
  natural <- lapply(seq_along(hyper), function(j) {
    pglmm_bayes_natural(hyper[[j]], names(fit$internal.marginals.hyperpar)[j], object$hyper.terms[j], fit, j)
  })
  names(natural) <- object$hyper.terms
  # (ordered beta models: the cutpoints)
  is.cut <- names(natural) %in% c("cut.loc", "cut.width")
  if (any(is.cut)) {
    cuts <- pglmm_bayes_cutpoints(object$cut.setup, do.call(rbind, natural[is.cut]))
    natural[is.cut] <- lapply(which(object$cut.setup$cuts), function(j) cuts[j, ])
    names(natural)[is.cut] <- rownames(cuts)[object$cut.setup$cuts]
  }
  parts <- c(fixed, natural[!is.zi.coef])
  if (is.ordinal) {
    cuts <- pglmm_bayes_ordinal_cuts(object$cut.setup, joint$latent)[-1, , drop = FALSE]
    # (not with the quantiles of their marginals, which could change their order)
    parts[names(object$cutpoints)[-1]] <- lapply(seq_len(nrow(cuts)), function(j) cuts[j, ])
  }
  if (!is.null(fit$tweedie)) parts[c("phi", "power")] <- pglmm_bayes_tweedie_draws(fit, k)
  if (!is.null(fit$hurdle)) {
    if (is.null(object$zi.coef)) {
      parts$zi <- pglmm_bayes_zi_quantile(fit, stats::runif(k))
    } else {
      coefs <- pglmm_bayes_zi_draws(fit, object$zi.scaling, k)
      parts[paste0("zi~", names(object$zi.coef))] <- lapply(seq_len(nrow(coefs)), function(j) coefs[j, ])
    }
  }
  if (any(is.zi.coef)) {
    coefs <- object$zi.scaling %*% do.call(rbind, hyper[is.zi.coef])
    zi.names <- paste0("zi~", names(object$zi.coef))
    parts[zi.names] <- lapply(seq_len(nrow(coefs)), function(j) coefs[j, ])
  }
  # the order of confint(), then the dispersion parameter and zi
  first <- c(names(fixed), rownames(VarCorr(object)), pglmm_field_range_names(object))
  parts <- parts[c(intersect(first, names(parts)), setdiff(names(parts), first))]
  draws <- as.data.frame(parts, optional = TRUE)
  names(draws) <- names(parts)
  draws <- draws[sample.int(k, ndraws), , drop = FALSE]
  rownames(draws) <- NULL
  draws
}

# Values of a hyperparameter on the internal scale of INLA as the parameter of phyr.
# internal: its name in internal.marginals.hyperpar; term: that of object$hyper.terms;
# j: its position
pglmm_bayes_natural <- function(value, internal, term, fit, j) {
  if (term %in% c("theta", "shape", "phi", "zi", "cut.loc", "cut.width")) {
    value <- vapply(value, function(v) as.numeric(fit$misc$from.theta[[j]](v)), 0)
    # (beta-binomial models: phi from the overdispersion of INLA)
    if (term == "phi" && grepl("overdispersion", internal, fixed = TRUE)) value <- (1 - value) / value
    return(value)
  }
  if (startsWith(internal, "log(Stdev)")) return(exp(2 * value))
  if (startsWith(internal, "log(Range)")) return(exp(value))
  # (AR1: log((1 + rho) / (1 - rho)))
  if (startsWith(internal, "Cor_intern") || startsWith(internal, "Rho_intern") ||
      startsWith(internal, "Group rho_intern")) {
    return(tanh(value / 2))
  }
  exp(-value) # log precisions
}
