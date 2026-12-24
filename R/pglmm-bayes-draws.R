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

pglmm_bayes_draws_cholesky <- function(fit, k, select) {
  configs <- fit$misc$configs
  # the latent values wanted: rows of the latent values x of the configurations,
  # or linear combinations of them (the linear predictor, A x + offset)
  contents <- configs$contents
  is.predictor <- contents$tag %in% c("APredictor", "Predictor")
  tags <- rep(contents$tag[!is.predictor], contents$length[!is.predictor])
  index <- unlist(lapply(contents$length[!is.predictor], seq_len))
  predictor <- intersect(select, c("APredictor", "Predictor"))
  A <- offset <- NULL
  if (length(predictor)) {
    if (length(select) > 1) stop("the linear predictor is drawn alone")
    A <- configs$A
    offset <- configs$offsets
    if (predictor == "APredictor") {
      A <- configs$pA %*% A
      offset <- offset[seq_len(nrow(A))]
    } else {
      offset <- offset[nrow(configs$pA) + seq_len(nrow(A))]
    }
    latent.names <- paste0(predictor, ":", seq_len(nrow(A)))
  } else {
    rows <- which(tags %in% select)
    latent.names <- paste0(tags, ":", index)[rows]
  }

  log.weight <- vapply(configs$config, function(cf) cf$log.posterior, 0)
  drawn <- sort(sample.int(length(log.weight), k, replace = TRUE, prob = exp(log.weight - max(log.weight))))
  latent <- matrix(0, length(latent.names), k, dimnames = list(latent.names, NULL))
  hyper <- matrix(0, nrow(fit$summary.hyperpar), k, dimnames = list(rownames(fit$summary.hyperpar), NULL))
  # (left to INLA, see pglmm_bayes_posterior_draws())
  not.definite <- function(e) {
    stop(structure(class = c("phyr_no_draws", "error", "condition"), list(message = conditionMessage(e), call = NULL)))
  }
  for (i in unique(drawn)) {
    cf <- configs$config[[i]]
    cols <- which(drawn == i)
    # (Q: INLA stores its upper triangle)
    x <- cf$improved.mean + tryCatch(
      pglmm_draw_precision(Matrix::forceSymmetric(cf$Q, "U"), length(cols)),
      error = not.definite, warning = not.definite
    )
    latent[, cols] <- if (is.null(A)) x[rows, , drop = FALSE] else as.matrix(A %*% x) + offset
    hyper[, cols] <- vapply(seq_along(cf$theta), function(j) as.numeric(fit$misc$from.theta[[j]](cf$theta[[j]])), 0)
  }
  list(latent = latent, hyper = hyper)
}
