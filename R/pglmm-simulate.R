# Simulations of fitted models ----

#' Simulate from a communityPGLMM object
#'
#' @inheritParams lme4::simulate.merMod
#' @param re.form (formula, `NULL`, or `NA`) specify which random effects to condition on when predicting.
#' If `NULL`, include all random effects and the conditional modes of those random effects will be included in the deterministic part of the simulation (i.e Xb + Zu);
#' if `NA` or `~0`, condition on none of the random effects: new values of the random effects are drawn for each group with the estimated variances of random terms;
#' a formula with random terms (as for [predict.communityPGLMM()]; `bayes = FALSE`) conditions on these terms and
#' draws new values of the others (with the observation-level term `1|obs` drawn for each observation).
#' With `re.form = NA`, simulations are not available yet for models with repulsion fitted with
#' `sparse = TRUE` or `method = "Laplace"`.
#' @param object A fitted model object with class 'communityPGLMM'.
#' @param ntry Number of times to retry simulation in the case of `NA` values. Only applies
#' to models fit with `bayes = TRUE`. If there are still `NA`s after `ntry` times, the
#' simulated values will be returned (with `NA`s) with a warning. If you keep getting `NA`s try
#' rerunning with `full = TRUE`, which simulates in a slower but more stable way.
#' @param full If `TRUE`, and the model was fit using `bayes = TRUE`, then the simulation will be done
#' with an approximation of the full joint posterior (rather than the marginal posterior,
#' which is the default). This method is much slower but is often more stable, and is
#' technically more accurate. The joint posterior is that of the fixed and random effects: the residual variance,
#' the dispersion and zero inflation parameters, and the variances of new values of the random effects (`re.form = NA`)
#' are fixed at their posterior estimates, for `full = TRUE` and `FALSE`. With the default (`full = FALSE`) and `re.form = NULL`, the mean
#' of each observation is drawn from its own posterior marginal, so that the posterior
#' correlations between observations (e.g. of a species) are not kept; with `re.form = NA`,
#' the fixed effects are drawn from their marginals with their posterior correlations.
#' @param newdata An optional data frame: responses are
#'   simulated for its rows, as new observations, from the predictions of [predict()] with
#'   `newdata` (with `re.form = NULL`, conditional on the estimates of the random effects;
#'   with `re.form = NA`, with new values of the random effects of the levels of `newdata`,
#'   drawn with their covariances; with a formula, conditional on its terms and with new
#'   values for the others). The observation-level term `1|obs` is drawn anew for each
#'   row. For binomial models, the numbers of trials are taken
#'   from the response of `newdata` (`cbind(successes, failures)`), or from the variable of
#'   the weights of proportions; they are needed if the data of the fit had more than one trial
#'   (otherwise, one trial is the default). For gaussian models with
#'   prior weights, those of the rows of `newdata` are taken from its variable of the weights (one,
#'   with a warning, if `newdata` does not have it);
#'   with known sampling variances (`samp_var`), those of the variable of `samp_var` in
#'   `newdata` are added. For models fitted with `bayes = TRUE`, the fixed effects and the random effects of the
#'   levels of the fit are drawn from their joint posterior (`re.form = NULL`, which needs `posterior.sample = TRUE`, or `NA`),
#'   and new levels (`allow.new.levels = TRUE`) get new values instead of zero.
#' @param allow.new.levels,cov_ranef As for [predict.communityPGLMM()] (with `newdata`);
#'   with `re.form = NA`, the species of phylogenetic terms must be in the phylogeny of
#'   the fit or in `cov_ranef`.
#' @return A data frame of simulated responses, as `simulate()` of [lm()] and `lme4`:
#'   one row per observation (in the order of the data used in the fit, named as its
#'   rows, or of `newdata`) and one column per simulation (`sim_1`, `sim_2`, ...), with
#'   the state of the random number generator (or `seed`) in the attribute `"seed"`.
#'   With `seed`, the state of the random number generator is restored afterwards.
#'   (Earlier versions returned a matrix: use `as.matrix()` for one.)
#'   Binomial responses given as proportions with the numbers of trials as `weights` are
#'   simulated as proportions. Prior weights are used for gaussian models (the residual
#'   variance of an observation is `s2resid / w`) and as the numbers of trials of the binomial
#'   families; the prior weights that multiply the log-likelihood of the other families
#'   (poisson, negative binomial, Gamma, beta, zero-inflated poisson and negative binomial)
#'   are ignored, with a warning.
#'
#' @section Residual diagnostics with DHARMa:
#' The DHARMa package calculates scaled (quantile) residuals from simulations
#' of a fitted model, to check the distribution, dispersion and other
#' assumptions of the model. `DHARMa::simulateResiduals()` works with models
#' fitted by [pglmm()] with `bayes = FALSE` or `TRUE` (all families), through
#' `simulate()`, `model.frame()`, `family()` and `predict()`; the simulations
#' are conditional on the estimated random effects (`re.form = NULL`), or with
#' `simulateREs = "unconditional"` (DHARMa >= 0.5.0) or `re.form = NA`, with new values of them. `refit = TRUE` refits the
#' model to each simulated data set (not for models fitted with `random.effects`). DHARMa
#' warns that the class of the model is not among those it supports (a fixed
#' list in DHARMa); the residuals are nevertheless correct (we checked the
#' observed responses, the simulations, and the tests of uniformity and
#' dispersion with simulated data of each family, including the detection of
#' overdispersion of counts fitted by a poisson model). With `na.action =
#' na.exclude`, the residuals are those of the rows used in the fit.
#'
#' @examples
#' # community data: abundance of each species at each site
#' dat <- data.frame(
#'   site = rep(rownames(comm_a), times = ncol(comm_a)),
#'   sp = rep(colnames(comm_a), each = nrow(comm_a)),
#'   freq = unlist(comm_a, use.names = FALSE)
#' )
#' dat$shade <- envi$shade[match(dat$site, envi$site)]
#' phy <- ape::keep.tip(phylotree, unique(dat$sp))
#' fit <- pglmm(freq ~ shade + (1 | sp__) + (1 | site),
#'   data = dat, cov_ranef = list(sp = phy)
#' )
#'
#' # conditional on the estimates of random effects: one column per simulation
#' sim <- simulate(fit, nsim = 3, seed = 1)
#' dim(sim)
#' head(sim)
#'
#' # with new values of random effects, drawn with their estimated variances
#' sim <- simulate(fit, nsim = 3, seed = 1, re.form = NA)
#' head(sim)
#'
#' # residual diagnostics with DHARMa (which warns that the class of the model
#' # is not among those it lists)
#' \donttest{
#' if (requireNamespace("DHARMa", quietly = TRUE)) {
#'   res <- suppressWarnings(DHARMa::simulateResiduals(fit, n = 250))
#'   plot(res)
#'   DHARMa::testDispersion(res)
#' }
#' }
#'
#' @export
#'
simulate.communityPGLMM <- function(object, nsim = 1, seed = NULL,
                                    re.form = NULL, ntry = 5, full = FALSE, newdata = NULL,
                                    allow.new.levels = FALSE, cov_ranef = NULL, ...) {
  if (!is_whole_number(nsim) || nsim < 1) {
    phyr_abort("nsim, the number of simulated data sets, should be a positive integer.")
  }
  # the random number generator as in simulate() of lm() and lme4: with seed,
  # its state is restored afterwards, and the seed is kept in the attribute
  # "seed" of the result
  if (!exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) stats::runif(1)
  if (is.null(seed)) {
    rng <- get(".Random.seed", envir = .GlobalEnv)
  } else {
    old <- get(".Random.seed", envir = .GlobalEnv)
    on.exit(assign(".Random.seed", old, envir = .GlobalEnv))
    set.seed(seed)
    rng <- structure(seed, kind = as.list(RNGkind()))
  }
  sim <- pglmm_simulate(object, nsim = nsim, re.form = re.form, ntry = ntry, full = full,
                        newdata = newdata, allow.new.levels = allow.new.levels,
                        cov_ranef = cov_ranef, ...)
  pglmm_sim_frame(sim, rng, if (!is.null(newdata)) rownames(as.data.frame(newdata)))
}

# The simulations (a matrix, one column per simulation) as simulate() of lm()
# and lme4 gives them: a data frame with the columns sim_1, sim_2, ..., the
# rows named as those of the data (or of newdata), and the attribute "seed"
pglmm_sim_frame <- function(sim, rng, rnames = NULL) {
  sim <- as.matrix(sim)
  if (is.null(rownames(sim)) && length(rnames) == nrow(sim)) rownames(sim) <- rnames
  out <- as.data.frame(sim)
  names(out) <- paste0("sim_", seq_len(ncol(sim)))
  attr(out, "seed") <- rng
  out
}

# The simulations of simulate.communityPGLMM(), a matrix
pglmm_simulate <- function(object, nsim = 1, re.form = NULL, ntry = 5, full = FALSE,
                           newdata = NULL, allow.new.levels = FALSE, cov_ranef = NULL, ...) {
  if (!is.null(newdata)) {
    return(pglmm_simulate_newdata(object, newdata, nsim, re.form, allow.new.levels, cov_ranef))
  }
  if (pglmm_na_pad(object)) {
    return(pglmm_napad(object, pglmm_simulate(
      pglmm_na_strip(object), nsim = nsim, re.form = re.form, ntry = ntry, full = full,
      allow.new.levels = allow.new.levels, cov_ranef = cov_ranef, ...
    )))
  }

  # sim <- INLA::inla.posterior.sample(nsim, object$inla.model)

  if (!pglmm_is_bayes(object)) {
    n.obs <- nrow(object$X)

    if (is.null(re.form)) {
      # condition on all random effects: Xb + Zu, with u their estimates
      sim <- pglmm_predicted_values(object, re.form = NULL, type = "link")$Y_hat
      sim <- sim %*% matrix(1, 1, nsim)
    } else if (identical(re.form, NA) ||
      (inherits(re.form, "formula") && identical(deparse(re.form), "~0"))) {
      # condition on none of the random effects: Xb + Zu (+ offset), with new
      # values of u drawn with the estimated variances of random terms
      sim <- (as.vector(object$X %*% object$B) + pglmm_offset(object)) %*% matrix(1, 1, nsim)
      sim <- sim + pglmm_sim_ranef(object, nsim)
    } else {
      # some of the random terms: condition on them, and draw the others anew
      if (full) phyr_abort("full = TRUE is available with re.form = NULL or NA.")
      # (the rows of the fit, with their prior weights and numbers of trials)
      keep <- pglmm_kept_rows(object)
      data.used <- if (is.null(keep)) object$data else object$data[keep, , drop = FALSE]
      sim <- pglmm_simulate_newdata(object, data.used, nsim, re.form, allow.new.levels = FALSE,
                                    cov_ranef = NULL, in.sample = TRUE)
      # (rows named as those of the data, as fitted())
      rownames(sim) <- rownames(data.used)
      return(sim)
    }
    if (object$family == "gaussian") {
      # with prior weights w, the residual variance is s2resid / w (v + s2_e
      # with known sampling variances v)
      sim <- sim + sqrt(pglmm_gaussian_obs_var(object)) * matrix(rnorm(nsim * n.obs), nrow = n.obs)
    } else {
      if (!is.null(pglmm_laplace_wt(object))) phyr_warn("ignoring prior weights")
      # responses drawn from the family (see pglmm_family_spec()), with the
      # means given by the inverse link of the linear predictor
      spec <- pglmm_family_spec(object$family)
      mu_sim <- spec$linkinv(sim)
      value <- pglmm_disp_value(object, spec)
      size <- if (pglmm_trials_family(object$family)) pglmm_binomial_size(object) else 1
      sim <- apply(mu_sim, MARGIN = 2, FUN = function(x) spec$simulate(x, value, size))
      # binomial proportions with the numbers of trials as weights: proportions,
      # as the response (as lme4)
      if (pglmm_trials_family(object$family) && !is.null(object$prior.weights)) {
        sim <- sim / size
      }
    }
  } else { # beyes version

    sim <- bayes_simulate(object, nsim = nsim, re.form = re.form, ntry = ntry, full = full)
  }

  # (rows named as those of the data, as fitted())
  sim <- as.matrix(sim)
  keep <- pglmm_kept_rows(object)
  rnames <- rownames(object$data)
  if (!is.null(keep) && !is.null(rnames) && length(keep) == nrow(sim)) rownames(sim) <- rnames[keep]
  sim
}

# simulate() with newdata: the linear predictor of predict()
# (conditional on the random terms of re.form), new values of the other random
# terms for the levels of newdata, of 1|obs for each row, and responses from
# the family
# With in.sample = TRUE (simulate(re.form = <formula>) of the data of the
# fit), the prior weights and the numbers of trials are those of the fit, as
# with re.form = NULL or NA (the residual variance of gaussian models is
# s2resid / w; binomial proportions with weights are simulated as proportions;
# other weights are ignored with a warning).
pglmm_simulate_newdata <- function(object, newdata, nsim, re.form, allow.new.levels, cov_ranef,
                                   in.sample = FALSE) {
  newdata <- pglmm_add_group_cols_newdata(object, as.data.frame(newdata))
  n <- nrow(newdata)
  re.terms <- pglmm_re_form_terms(object, re.form)
  all.terms <- names(object$ss)[names(object$ss) != "residual"]
  # (the observation-level term added by pglmm(), not a term of a variable
  # called obs)
  obs.term <- if (pglmm_has_obs_term(object)) "1|obs"
  # the terms conditioned on (predict()), and those drawn anew
  cond <- if (is.null(re.terms)) setdiff(all.terms, obs.term) else re.terms
  if (pglmm_is_bayes(object)) {
    if (!is.null(re.terms) && length(re.terms)) {
      phyr_abort("For models fitted with bayes = TRUE, re.form must be NULL or NA.")
    }
    # (draws of the linear predictor from the posterior, instead of its estimate)
    sim <- pglmm_bayes_predict_samples(object, newdata, pglmm_predict_X(object, newdata), in.sample = FALSE,
                                       no.re = !length(cond), type = "link", allow.new.levels = allow.new.levels,
                                       cov_ranef = cov_ranef, nsamp = as.integer(nsim))
    dimnames(sim) <- NULL
  } else {
    eta <- predict(object, newdata = newdata, re.form = if (length(cond)) re.form else NA,
                   type = "link", allow.new.levels = allow.new.levels, cov_ranef = cov_ranef)[, 1]
    sim <- eta %*% matrix(1, 1, nsim)
  }
  draw <- setdiff(all.terms, c(cond, obs.term))
  if (length(fields <- intersect(draw, names(object$bayes_sparse$fields)))) {
    phyr_abort("simulate() with newdata and new values of spatial or temporal terms (", paste(fields, collapse = ", "),
               ") is available for models fitted with bayes = FALSE; use re.form = NULL.")
  }
  for (pair in pglmm_cor_pairs(object)) {
    if (sum(pair %in% draw) == 1) {
      phyr_abort("simulate() with re.form: the terms ", pair[1], " and ", pair[2], " are correlated; give both in ",
                 "re.form, (1 + ", sub("|", " | ", pair[2], fixed = TRUE), "), or none.")
    }
  }
  if (length(draw)) sim <- sim + pglmm_sim_ranef_newdata(object, newdata, nsim, draw, cov_ranef)
  s2 <- c(object$s2r, object$s2n)
  if (!is.null(obs.term) && object$family != "gaussian") {
    sim <- sim + matrix(rnorm(n * nsim, 0, sqrt(as.numeric(s2[["1|obs"]]))), n)
  }
  prior.w <- if (in.sample && !is.null(object$prior.weights)) object$prior.weights else 1
  if (object$family == "gaussian" && !in.sample && !is.null(object$prior.weights)) {
    # (the weights of the rows of newdata, as for the other families)
    prior.w <- pglmm_newdata_arg(object, "weights", newdata)
    if (is.null(prior.w)) {
      phyr_warn("simulate() with newdata: newdata does not have the prior weights of its rows; ",
                "weights of one are used.")
      prior.w <- 1
    }
  }
  if (object$family == "gaussian") {
    # (known sampling variances: those of the fit in sample; for new
    # observations, those of the variable of samp_var in newdata, with the
    # residual variance; without it, the residual variance only, with a
    # warning: models without a residual (add.obs.re = FALSE) had no noise)
    s2.resid <- if (is.null(object$s2resid)) 0 else as.numeric(object$s2resid)
    obs.var <- if (in.sample && !is.null(object$samp_var)) {
      pglmm_gaussian_obs_var(object)
    } else if (!is.null(object$samp_var)) {
      v <- pglmm_newdata_arg(object, "samp_var", newdata)
      if (is.null(v)) {
        phyr_warn("simulate() with newdata: newdata does not have the sampling variances (samp_var) ",
                  "of its rows; the simulations have the residual variance only.")
        s2.resid
      } else {
        v + s2.resid
      }
    } else {
      s2.resid / prior.w
    }
    return(sim + matrix(rnorm(n * nsim, 0, 1), n) * sqrt(obs.var))
  }
  spec <- pglmm_family_spec(object$family)
  if (is.null(spec)) phyr_abort("simulate() with newdata is not available for family ", object$family, ".")
  trials <- pglmm_trials_family(object$family)
  size <- 1
  if (in.sample) {
    if (!trials && !is.null(pglmm_laplace_wt(object))) phyr_warn("ignoring prior weights")
    if (trials) {
      size <- pglmm_binomial_size(object)
      mu <- spec$linkinv(sim)
      out <- matrix(apply(mu, 2, function(m) spec$simulate(m, pglmm_disp_value(object, spec), size)), nrow = n)
      # (proportions with the numbers of trials as weights: proportions)
      return(if (!is.null(object$prior.weights)) out / size else out)
    }
  } else if (trials) {
    # the numbers of trials of newdata: from the variable of the weights of
    # proportions (simulated as proportions, as the response; this was an
    # error), or from the response cbind(successes, failures), also when the data of the
    # fit had one trial each
    w <- if (!is.null(object$prior.weights)) pglmm_newdata_arg(object, "weights", newdata)
    if (!is.null(w)) {
      bad <- which(abs(w - round(w)) > 1e-8)
      if (length(bad)) {
        phyr_abort("weights of newdata, the numbers of trials, should be integers (rows ",
                   paste(utils::head(bad, 5), collapse = ", "), if (length(bad) > 5) ", ...", ").")
      }
      w <- round(w)
      mu <- spec$linkinv(sim)
      value <- pglmm_disp_value(object, spec, newdata)
      return(matrix(apply(mu, 2, function(m) spec$simulate(m, value, w)), nrow = n) / w)
    }
    mframe <- tryCatch(model.frame(object$formula, data = newdata, na.action = NULL),
                   error = function(e) NULL)
    y <- if (!is.null(mframe)) model.response(mframe)
    if (is.matrix(y) && ncol(y) == 2) {
      size <- rowSums(y)
      if (all(pglmm_binomial_size(object) == 1)) size[is.na(size)] <- 1
    } else if (any(pglmm_binomial_size(object) != 1)) {
      phyr_abort("simulate() with newdata needs the numbers of trials of this binomial model: give the ",
                 "response, cbind(successes, failures), or the variable of the weights, in newdata.")
    }
    # (otherwise binary data: one trial)
  }
  mu <- spec$linkinv(sim)
  # (with a ziformula, zi of the rows of newdata)
  value <- pglmm_disp_value(object, spec, if (!in.sample) newdata)
  out <- apply(mu, 2, function(m) spec$simulate(m, value, size))
  matrix(out, nrow = n)
}

# The values of an argument of the call of the fit evaluated as a column (or
# expression of columns) of newdata, e.g. the weights or samp_var: a numeric
# vector with one value per row (an error if some are not valid), or NULL without these
# columns (only the columns of newdata are
# used, not variables of the same names elsewhere)
pglmm_newdata_arg <- function(object, name, newdata) {
  e <- object$call[[name]]
  if (is.null(e)) return(NULL)
  v <- tryCatch(eval(e, as.data.frame(newdata), baseenv()), error = function(err) NULL)
  if (is.character(v) && length(v) == 1 && v %in% names(newdata)) v <- newdata[[v]]
  if (is.null(v) || length(v) != nrow(newdata)) return(NULL)
  # (values that are given but cannot be used are an error)
  if (!is.numeric(v)) phyr_abort(name, " of newdata should be numeric.")
  bad <- which(!is.finite(v) | v <= 0)
  if (length(bad)) {
    phyr_abort(name, " of newdata should be positive and finite (rows ", paste(utils::head(bad, 5), collapse = ", "), if (length(bad) > 5) ", ...", ").")
  }
  as.numeric(v)
}

# Draw new values of the random effects of all random terms with their estimated
# variances, and sum them for each observation. Returns a matrix with one row
# per observation and nsim columns.
pglmm_sim_ranef <- function(object, nsim) {
  if (!is.null(object$sparse)) return(pglmm_sim_ranef_sparse(object, nsim))
  n <- nrow(object$X)
  out <- matrix(0, n, nsim)
  s2r <- as.numeric(object$s2r)
  s2n <- as.numeric(object$s2n)
  if (!is.null(object$Zt) && length(s2r)) {
    # rows of Zt are chol(C_k) %*% t(Z_k) for the non-nested term k, thus
    # t(Zt_k) %*% z has covariance matrix Z_k %*% C_k %*% t(Z_k)
    sd.rows <- sqrt(as.vector(crossprod(object$St, s2r)))
    z <- sd.rows * matrix(rnorm(nrow(object$Zt) * nsim), ncol = nsim)
    out <- out + as.matrix(crossprod(object$Zt, z))
  }
  for (j in seq_along(object$nested)) {
    out <- out + sqrt(s2n[j]) * rmvnorm_cov(as.matrix(object$nested[[j]]), nsim)
  }
  out
}

# The same for models fitted with sparse = TRUE or method = "Laplace": the
# values v of all levels (and nodes) are drawn from N(0, Q^-1) with the
# Cholesky factorization of the precision matrix Q = P' L L' P (Matrix
# convention), v = P' L'^-1 z; the random effects are u = Theta v.
pglmm_sim_ranef_sparse <- function(object, nsim) {
  # (the same distribution, more accurate with covariates far from zero)
  object <- pglmm_cor_centered(object)
  sparse.info <- object$sparse
  setup <- sparse.info$pre
  if (setup$qa > setup$q) {
    phyr_abort("simulate() with re.form = NA is not available yet for models with repulsion ",
               "fitted with sparse = TRUE or method = \"Laplace\".")
  }
  if (!is.null(setup$parts) && isTRUE(sparse.info$reduced)) {
    # (fits with reduced terms, see pglmm_setup_parts())
    v <- do.call(rbind, lapply(setup$parts, function(z) {
      if (is.null(z$kron.factors)) pglmm_draw_precision(z$Q, nsim) else pglmm_draw_kron(z$kron.factors, nsim)
    }))
  } else {
    setup <- pglmm_fit_setup(object)
    Q <- setup$M
    Q@x <- setup$qx
    v <- pglmm_draw_precision(Q, nsim)
  }
  # standard deviations of the terms: relative to the residual one for
  # gaussian models
  theta.k <- sparse.info$theta * (if (object$family == "gaussian") sqrt(pglmm_gaussian_scale(object)) else 1)
  out <- as.matrix(setup$Z %*% (theta.k[setup$term.of.col] * v))
  if (isTRUE(sparse.info$has.obs)) {
    out <- out + matrix(rnorm(length(out), 0, object$ss[[length(object$ss)]]), ncol = nsim)
  }
  out
}

# New values of the random effects of the terms (names) for the rows of
# newdata: for each term, the levels of newdata are drawn from N(0, s2 K), with
# K the product over the grouping variables of the covariance matrix of the
# phylogeny (scaled as in the fit, whose mean variance of the levels, or of the
# observations for nested terms, is the scale factor of the term) or of the
# identity, times the covariate of slopes.
# Returns a matrix with one row per row of newdata and nsim columns.
pglmm_sim_ranef_newdata <- function(object, newdata, nsim, terms, cov_ranef = NULL) {
  # (correlated terms are drawn together: see pglmm_sim_ranef_sparse())
  object <- pglmm_cor_centered(object)
  n <- nrow(newdata)
  out <- matrix(0, n, nsim)
  s2 <- c(object$s2r, object$s2n)
  r <- ranef(object)
  # (the draws of the levels, of variance one, for the slopes correlated with an
  # intercept)
  u.of <- list()
  prepared <- pglmm_prepare_newdata(object, newdata, cov_ranef)
  for (re.term in terms[order(!terms %in% vapply(pglmm_cor_pairs(object), `[`, "", 1))]) {
    rows <- prepared$term(re.term)
    info <- rows$info
    if (is.null(info) || is.null(info$group)) {
      phyr_abort("simulate() with newdata is not available for the random term '", re.term, "' (random ",
                 "terms specified with random.effects).")
    }
    groups <- rows$group
    if (length(rows$missing)) phyr_abort("newdata does not have the variables of the random term '", re.term, "'.")
    ok <- !rows$na
    if (!is.null(object$sparse$terms[[re.term]]$A.levels)) {
      # a spatial term: new values of the field at the sites of newdata
      out <- out + pglmm_field_sim_newdata(object, re.term, newdata, nsim, as.numeric(s2[[re.term]]), cov_ranef)
      next
    }
    L <- unique(newdata[ok, groups, drop = FALSE])
    fit.lev <- r[[re.term]]
    if (length(groups) > 1 && is.null(object$call$random.effects) && all(groups %in% names(object$data))) {
      # nested terms: the scale factor is the mean over the observations of the
      # fit, not over the combinations of levels
      keep <- pglmm_kept_rows(object)
      if (!is.null(keep)) fit.lev <- as.data.frame(object$data)[keep, groups, drop = FALSE]
    }
    # (independent levels: without their covariance matrix, the identity)
    independent <- !any(info$phy)
    # nested terms with one phylogeny, (1 | sp__@site): the covariance matrix has a block
    # for each value of the other groups, and is not needed
    blocks <- length(groups) > 1 && sum(info$phy) == 1 && !any(info$repulsion %in% TRUE)
    K <- if (!independent && !blocks) matrix(1, nrow(L), nrow(L))
    dfit <- rep(1, nrow(fit.lev))
    for (j in seq_along(groups)) {
      g <- groups[j]
      levels.g <- as.character(L[[g]])
      if (isTRUE(info$phy[j]) && isTRUE(info$repulsion[j])) {
        # repulsion: the covariance matrix of the species is the inverse of
        # that of the phylogeny over the species of the fit (as in the fit);
        # species that were not in the fit have no covariance in the model
        fit.levels.g <- unique(as.character(fit.lev[[g]]))
        if (!all(levels.g %in% fit.levels.g)) {
          phyr_abort("simulate() with newdata is not available for species that were not in the data ",
                     "of the fit in the random term '", re.term, "' with repulsion.")
        }
        cov.mat <- pglmm_predict_cov(if (is.list(object$cov_ranef)) object$cov_ranef, g)
        if (is.null(cov.mat) || !all(fit.levels.g %in% rownames(cov.mat))) cov.mat <- pglmm_predict_cov(cov_ranef, g)
        if (is.null(cov.mat) || !all(fit.levels.g %in% rownames(cov.mat))) {
          phyr_abort("simulate() with newdata and new values of the random term '", re.term, "' needs the ",
                     "phylogeny of the species of the fit: give it in cov_ranef.")
        }
        cov.mat <- solve(cov.mat[fit.levels.g, fit.levels.g, drop = FALSE])
        K <- K * cov.mat[levels.g, levels.g, drop = FALSE]
        fit.levels <- as.character(fit.lev[[g]])
        dfit <- dfit * diag(cov.mat)[fit.levels]
      } else if (isTRUE(info$phy[j])) {
        cov.mat <- pglmm_predict_cov(cov_ranef, g)
        if (is.null(cov.mat) || !all(levels.g %in% rownames(cov.mat))) {
          cov.g <- pglmm_predict_cov(if (is.list(object$cov_ranef)) object$cov_ranef, g)
          if (!is.null(cov.g) && all(levels.g %in% rownames(cov.g))) cov.mat <- cov.g
        }
        if (is.null(cov.mat) || !all(levels.g %in% rownames(cov.mat))) {
          phyr_abort("simulate() with newdata and new values of the random term '", re.term, "' needs the ",
                     "phylogeny of the species of newdata: give it in cov_ranef.")
        }
        if (blocks) {
          C.phy <- cov.mat
          levels.phy <- levels.g
        } else {
          K <- K * cov.mat[levels.g, levels.g, drop = FALSE]
        }
        fit.levels <- as.character(fit.lev[[g]])
        dfit <- dfit * ifelse(fit.levels %in% rownames(cov.mat), diag(cov.mat)[fit.levels], NA)
      } else if (!independent && !blocks) {
        K <- K * outer(levels.g, levels.g, "==")
      }
    }
    scale.factor <- object$scale_factors[re.term]
    cov.scale <- if (is.null(scale.factor) || is.na(scale.factor) || !any(is.finite(dfit))) 1 else scale.factor / mean(dfit, na.rm = TRUE)
    u <- if (independent) {
      sqrt(cov.scale) * matrix(rnorm(nrow(L) * nsim), nrow = nrow(L))
    } else if (blocks) {
      rmvnorm_blocks(cov.scale * C.phy, levels.phy, pglmm_level_key(L, groups[!info$phy]), nsim)
    } else {
      rmvnorm_cov(cov.scale * K, nsim)
    }
    cor.with <- pglmm_cor_partner(object, re.term)
    if (!is.null(cor.with)) u <- cor.with$cor * u.of[[cor.with$partner]] + sqrt(1 - cor.with$cor^2) * u
    u.of[[re.term]] <- u
    u <- sqrt(as.numeric(s2[[re.term]])) * u
    v <- matrix(0, n, nsim)
    v[ok, ] <- u[match(rows$key[ok], pglmm_level_key(L, groups)), , drop = FALSE]
    out <- out + (if (is.null(rows$slope)) v else v * rows$x)
  }
  out
}

# nsim draws (as columns) from N(0, Q^-1), Q sparse
pglmm_draw_precision <- function(Q, nsim) pglmm_precision_sampler(Q)(nsim)

# The function of nsim that makes these draws, with one factorization of Q for all its calls
pglmm_precision_sampler <- function(Q) {
  if (methods::is(Q, "diagonalMatrix")) {
    return(function(nsim) matrix(rnorm(nrow(Q) * nsim), ncol = nsim) / sqrt(Matrix::diag(Q)))
  }
  Q@factors <- list() # not the factorization of M cached by pglmm_sparse_setup()
  L <- Matrix::Cholesky(Q, perm = TRUE, LDL = FALSE, super = FALSE)
  function(nsim) {
    z <- matrix(rnorm(nrow(Q) * nsim), ncol = nsim)
    as.matrix(Matrix::solve(L, Matrix::solve(L, z, system = "Lt"), system = "Pt"))
  }
}

# the same for Q = Q2 x Q1 (factors: Q1, Q2): with draws R1 of N(0, Q1^-1) in
# the columns of an n1 x n2 matrix, those of its rows for Q2 are R1 S2', with
# S2 S2' = Q2^-1
pglmm_draw_kron <- function(factors, nsim) {
  n1 <- nrow(factors[[1]])
  n2 <- nrow(factors[[2]])
  draws <- pglmm_draw_precision(factors[[1]], n2 * nsim)
  if (methods::is(factors[[2]], "diagonalMatrix")) {
    return(matrix(draws * rep(rep(1 / sqrt(Matrix::diag(factors[[2]])), each = n1), nsim), ncol = nsim))
  }
  Q2 <- factors[[2]]
  Q2@factors <- list()
  L <- Matrix::Cholesky(Q2, perm = TRUE, LDL = FALSE, super = FALSE)
  vapply(seq_len(nsim), function(s) {
    W <- t(draws[, (s - 1) * n2 + seq_len(n2), drop = FALSE])
    as.vector(t(as.matrix(Matrix::solve(L, Matrix::solve(L, W, system = "Lt"), system = "Pt"))))
  }, numeric(n1 * n2))
}

# nsim draws (as columns) from a multivariate normal distribution with mean zero
# and covariance matrix S, which can be singular.
rmvnorm_cov <- function(S, nsim) {
  n <- nrow(S)
  z <- matrix(rnorm(n * nsim), nrow = n)
  R <- tryCatch(chol(S), error = function(e) NULL)
  if (!is.null(R)) {
    return(crossprod(R, z))
  }
  e <- eigen(S, symmetric = TRUE)
  e$vectors %*% (sqrt(pmax(e$values, 0)) * z)
}

# The same draws as rmvnorm_cov(C[level, level] * outer(block, block, "=="), nsim), without
# this matrix: the Cholesky factor of a block, once for the blocks with the same levels
rmvnorm_blocks <- function(cov.mat, level, block, nsim) {
  n <- length(level)
  z <- matrix(rnorm(n * nsim), nrow = n)
  rows <- split(seq_len(n), factor(block, levels = unique(block)))
  set.key <- vapply(rows, function(i) paste(level[i], collapse = "\r"), "")
  out <- matrix(0, n, nsim)
  for (same in split(rows, match(set.key, unique(set.key)))) {
    levels.block <- level[same[[1]]]
    R <- tryCatch(chol(cov.mat[levels.block, levels.block, drop = FALSE]), error = function(e) NULL)
    if (is.null(R)) {
      # (a singular matrix, e.g. two species at distance zero: that of all the blocks)
      e <- eigen(cov.mat[level, level, drop = FALSE] * outer(block, block, "=="), symmetric = TRUE)
      return(e$vectors %*% (sqrt(pmax(e$values, 0)) * z))
    }
    i <- unlist(same, use.names = FALSE)
    out[i, ] <- crossprod(R, matrix(z[i, ], nrow = length(levels.block)))
  }
  out
}
