# Ordered beta models (family = "ordbeta") fitted with bayes = TRUE ----
#
# The likelihood "obeta" of INLA is that of pglmm_family_ordbeta(), with the cutpoints
#   cutzero = loc - width, cutone = loc + width
# (its hyperparameters "loc" and log(width), after the log of the precision phi; checked
# against the exact log density). The priors of INLA, loc ~ N(0, sd = 0.32) and width ~
# exponential with mean 1, are informative: here, loc ~ N(0, sd = 5) and width ~
# exponential with mean 10 (logit scale).
#
# Without any 0 in the data, loc is fixed at -10, so that cutzero = -20 - cutone, i.e.
# P(y = 0) is about 0 (exactly 0 with bayes = FALSE), and width = cutone + 10 has a gamma prior
# with mean 10 and sd 5, i.e. mean 0 and sd 5 for cutone; without any 1, loc is fixed at 10.
# (With -20 and 20, the likelihood overflowed at some of the values INLA tries.) Without
# both, the likelihood is "beta".

# What the engine needs: which cutpoints are estimated (cuts), the fixed value of loc (NULL:
# estimated), and the hyperparameters, with starting values from the proportions of 0 and 1,
# or init: phi and the cutpoints of the fit by maximum likelihood
pglmm_bayes_cut_setup <- function(Y, init = NULL, far = 10) {
  Y <- Y[!is.na(Y)]
  spec <- pglmm_family_ordbeta()
  spec$check(Y, 1)
  cuts <- spec$for_response(Y)$cuts
  pglmm_ordbeta_inform(cuts)
  eta <- stats::qlogis(mean(Y))
  cut.values <- c(eta + stats::qlogis(mean(Y == 0)), eta - stats::qlogis(mean(Y == 1)))
  if (!is.null(init)) cut.values <- init[2:3]
  loc <- if (all(cuts)) NULL else if (cuts[2]) -far else far
  hyper <- if (all(cuts)) {
    list(loc = list(prior = "normal", param = c(0, 1 / 25), initial = mean(cut.values)),
         width = list(prior = "loggamma", param = c(1, 0.1), initial = log(diff(cut.values) / 2)))
  } else if (any(cuts)) {
    list(loc = list(initial = loc, fixed = TRUE),
         width = list(prior = "loggamma", param = c(far^2, far) / 25, initial = log(max(abs(cut.values[cuts] - loc), 0.1))))
  }
  if (any(cuts) && !is.null(init)) hyper$phi <- list(initial = log(init[1]))
  list(cuts = cuts, loc = loc, hyper = hyper)
}

# The message for a response without any 0 or without any 1
pglmm_ordbeta_inform <- function(cuts) {
  if (all(cuts)) return(invisible(NULL))
  phyr_inform("The response has no value of ", if (any(cuts)) which(!cuts) - 1 else "0 or 1",
              ": the model gives ", if (any(cuts)) "it" else "them", " a probability of zero (",
              paste0(c("cutzero = -Inf", "cutone = Inf")[!cuts], collapse = ", "), ")",
              if (!any(cuts)) ", and is that of family = \"beta\"", ".")
}

# The arguments of INLA (argus, from pglmm_bayes_inla_args()) with this likelihood
pglmm_bayes_cut_args <- function(argus, setup) {
  argus$family <- if (any(setup$cuts)) "obeta" else "beta"
  hyper <- setup$hyper
  given <- argus$control.family$hyper
  hyper[names(given)] <- given
  if (length(hyper)) argus$control.family$hyper <- hyper
  argus
}

# The positions of loc and width among the names of the hyperparameters of INLA (also of
# its internal scale)
pglmm_bayes_cut_rows <- function(x) grep("offset (location|width)-parameter for the obeta", x)

# The cutpoints (a 2 x k matrix, -Inf and Inf for those not estimated) from k values of loc
# and width (the rows of x: width only when loc is fixed)
pglmm_bayes_cutpoints <- function(setup, x) {
  if (isTRUE(setup$ordinal)) phyr_abort("internal error: the cutpoints of ordinal models are latent values")
  k <- ncol(x)
  width <- x[nrow(x), ]
  loc <- if (is.null(setup$loc)) x[1, ] else setup$loc
  rbind(cutzero = if (setup$cuts[1]) loc - width else rep(-Inf, k),
        cutone = if (setup$cuts[2]) loc + width else rep(Inf, k))
}

# k draws of the cutpoints from the joint posterior of the hyperparameters
pglmm_bayes_cut_draws <- function(fit, setup, k) {
  if (isTRUE(setup$ordinal)) {
    if (length(setup$start) == 1) return(matrix(0, 1, k))
    # (correlated with the intercept)
    phyr_abort("The predictions of ordinal models fitted with bayes = TRUE on the scale of the response need the posterior samples: ",
               "refit the model with posterior.sample = TRUE.")
  }
  if (!any(setup$cuts)) return(pglmm_bayes_cutpoints(setup, matrix(0, 1, k)))
  s <- INLA::inla.hyperpar.sample(k, fit, intern = TRUE, improve.marginals = !is.null(fit$internal.marginals.hyperpar))
  if (!is.matrix(s)) s <- matrix(s, nrow = k, dimnames = list(NULL, names(s)))
  x <- t(s[, pglmm_bayes_cut_rows(colnames(s)), drop = FALSE])
  x[nrow(x), ] <- exp(x[nrow(x), ])
  pglmm_bayes_cutpoints(setup, x)
}

# What the fit has for the cutpoints: posterior summaries, with 95% credible intervals for
# those estimated (the same draws each time)
pglmm_bayes_cut_results <- function(fit, setup, marginal.summ) {
  draws <- pglmm_fixed_seed(pglmm_bayes_cut_draws(fit, setup, 20000))
  out <- list()
  for (j in 1:2) {
    nm <- rownames(draws)[j]
    if (!setup$cuts[j]) {
      out[[nm]] <- unname(draws[j, 1])
      next
    }
    out[[nm]] <- switch(marginal.summ, mean = mean(draws[j, ]), mode = pglmm_sample_mode(draws[j, ]),
                        stats::median(draws[j, ]))
    ci <- stats::quantile(draws[j, ], c(0.025, 0.975), names = FALSE)
    out[[paste0(nm, ".ci")]] <- data.frame("0.025quant" = ci[1], "0.975quant" = ci[2], row.names = nm, check.names = FALSE)
  }
  out$cut.setup <- setup[c("cuts", "loc")]
  out
}
