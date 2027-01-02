# Tweedie models (family = "tweedie") fitted with bayes = TRUE ----
#
# The Tweedie density is a series whose terms depend on the dispersion phi and the power. That of INLA is not smooth enough
# in both for the numerical derivatives of its search of the mode and of the curvature there: with thousands of observations,
# the search could stop far from the mode (a phylogenetic variance of 0.17 instead of 0.54), and the posterior
# standard deviations of the variances were too small by factors of 2 to 5. With phi and the power fixed, the series is a constant, and
# the fits of INLA are accurate. So these two parameters are fixed in INLA at their posterior mode, and their
# posterior is that of a normal approximation, on the scales log(phi) and logit(power - 1): the estimates and the covariance matrix of the
# Laplace approximation of bayes = FALSE, with its own series, and the normal priors
# log(phi) ~ N(0, sd = 10), as phi has the units of the response, and logit(power - 1) ~ N(0, sd = 1.5), about
# uniform between 1 and 2 (those of INLA, with standard deviations of 0.1, would determine both). The
# uncertainty of these two parameters is not in that of the others, which depend on them little.

# The values and priors of log(phi) and logit(power - 1) in given, the control.family$hyper of bayes_options, with those of the
# power (p or theta1) and of the dispersion (dispersion or theta2): which of the two are free (estimated), the value
# of the fixed ones, and the normal priors. NULL if there are none (the default priors)
pglmm_tweedie_given <- function(given) {
  if (!length(given)) return(NULL)
  out <- list(free = c(TRUE, TRUE), value = c(0, 0), prior.mean = c(0, 0), prior.sd = c(10, 1.5))
  for (k in names(given)) {
    j <- switch(k, p = , theta1 = 2, dispersion = , theta2 = 1, phyr_abort("Unknown hyperparameter of Tweedie models: ", k, "."))
    z <- given[[k]]
    if (isTRUE(z$fixed)) {
      if (!is.numeric(z$initial) || length(z$initial) != 1 || !is.finite(z$initial)) {
        phyr_abort("A fixed hyperparameter needs its value (initial): one number, on the scale of INLA, log(phi) or logit(power - 1).")
      }
      out$free[j] <- FALSE
      out$value[j] <- z$initial
    } else if (!is.null(z$prior) || !is.null(z$param)) {
      if (!isTRUE(z$prior %in% c("normal", "gaussian")) || length(z$param) != 2) {
        phyr_abort("The priors of the dispersion and the power of Tweedie models can only be normal, on the scales of INLA, log(phi) ",
                   "and logit(power - 1): list(prior = \"normal\", param = c(mean, precision)).")
      }
      out$prior.mean[j] <- z$param[1]
      out$prior.sd[j] <- 1 / sqrt(z$param[2])
    }
  }
  out
}

# The Laplace code of a Tweedie model (lap, pglmm_laplace_prep()) for the values and priors given: the log-likelihood plus the
# log priors, as a function of the free parameters only. Its maximum is the posterior mode. (That of the
# likelihood without them, corrected with its curvature, can be far from it: the log-likelihood is not quadratic over such
# distances.) With both parameters fixed, the fit only gives the initial values of INLA, and is that without them.
pglmm_tweedie_given_lap <- function(lap, given) {
  free <- which(given$free)
  if (!length(free)) return(lap)
  full <- function(phi) {
    value <- given$value
    value[free] <- phi
    value
  }
  z_of <- function(phi) (phi - given$prior.mean[free]) / given$prior.sd[free]
  fam <- lap$fam
  dphi <- lap$dphi
  disp <- lap$spec$disp
  start <- lap$spec$start
  lap$fam <- function(eta, phi) {
    out <- fam(eta, full(phi))
    out$logp <- out$logp - sum(z_of(phi)^2) / 2
    out
  }
  lap$dphi <- function(eta, phi) {
    d <- dphi(eta, full(phi))
    list(lphi = d$lphi[free] - z_of(phi) / given$prior.sd[free], gphi = d$gphi[, free, drop = FALSE],
         wphi = d$wphi[, free, drop = FALSE])
  }
  lap$spec$disp$value <- function(phi) disp$value(full(phi))
  lap$spec$disp$phi <- function(v) disp$phi(v)[free]
  lap$spec$disp$lower <- lap$disp.lower <- disp$lower[free]
  lap$ndisp <- length(free)
  lap$spec$start <- function(...) {
    out <- start(...)
    out$phi <- out$phi[free]
    out
  }
  lap
}

# The estimates of log(phi) and logit(power - 1), and their covariance matrix, of a fit by maximum likelihood
# (ml, or the error of try() if it failed); given: pglmm_tweedie_given(), for a fit with these values and priors, which
# gives those of the free parameters
pglmm_tweedie_disp_cov <- function(ml, given = NULL) {
  if (inherits(ml, "try-error")) {
    phyr_abort("Tweedie models with bayes = TRUE need the fit by maximum likelihood, for the dispersion phi and the power, and it ",
               "failed: ", conditionMessage(attr(ml, "condition")))
  }
  free <- if (is.null(given)) 1:2 else which(given$free)
  if (2 %in% free && abs(stats::qlogis(ml$power - 1)) > stats::qlogis(0.99)) {
    phyr_abort("The power of the Tweedie distribution is at ", if (ml$power > 1.5) 2 else 1, ", the limit of its range, and the model cannot be ",
               "fitted with bayes = TRUE: ", if (ml$power > 1.5) 'use family = "Gamma" (or "hurdle.Gamma", with zeros).' else
                 'use family = "poisson" or "nbinomial" for counts.', " (Or give the value of the power in control.family of ",
               "bayes_options, with fixed = TRUE.)")
  }
  estimate <- unname(c(log(ml$phi), stats::qlogis(ml$power - 1)))[free]
  k <- length(free)
  V <- NULL
  # (its parameters: the standard deviations of the random terms, without those at zero, these, and
  # those of spatial and temporal terms)
  W <- ml$par.cov$W
  psi <- as.vector(ml$par.cov$psi)
  at <- Filter(function(i) all(abs(psi[i + seq_len(k) - 1] - estimate) < 1e-6), seq_len(max(0, length(psi) - k + 1)))
  if (length(at) == 1) {
    # (W has the parameters that are not at a boundary)
    at <- match(at + seq_len(k) - 1, ml$par.cov$keep)
    if (!is.null(W) && !anyNA(at)) V <- unname(W[at, at, drop = FALSE])
  }
  if (!pglmm_is_cov2(V)) {
    # (from the density at the fitted linear predictor)
    lap <- pglmm_family_tweedie()$laplace(as.vector(ml$Y), NULL, pglmm_laplace_wt(ml))
    if (!is.null(given)) lap <- pglmm_tweedie_given_lap(list(fam = lap$fam, dphi = lap$dphi, spec = pglmm_family_tweedie()), given)
    eta <- as.vector(ml$eta)
    h <- 1e-4
    H <- matrix(vapply(seq_len(k), function(j) {
      step <- h * (seq_len(k) == j)
      (lap$dphi(eta, estimate + step)$lphi - lap$dphi(eta, estimate - step)$lphi) / (2 * h)
    }, numeric(k)), k)
    V <- tryCatch(solve(-(H + t(H)) / 2), error = function(e) NULL)
  }
  if (!pglmm_is_cov2(V)) {
    phyr_abort("The dispersion phi and the power of the Tweedie distribution cannot be estimated from these data ",
               "(their standard errors are not available).")
  }
  list(estimate = estimate, cov = V)
}

pglmm_is_cov2 <- function(V) is.matrix(V) && all(is.finite(V)) && all(diag(V) > 0) && det(V) > 0

# Their normal posterior (mean and cov; free: which are estimated), from the fit ml of pglmm_bayes_ml_init(), and the
# arguments of INLA (hyper), with the values fixed. hyper.given: the control.family$hyper of bayes_options
pglmm_bayes_tweedie_setup <- function(ml, hyper.given) {
  given <- pglmm_tweedie_given(hyper.given)
  default <- is.null(given)
  if (default) given <- list(free = c(TRUE, TRUE), value = c(0, 0), prior.mean = c(0, 0), prior.sd = c(10, 1.5))
  free <- given$free
  value <- given$value
  cov <- matrix(0, 2, 2)
  # (the fit by maximum likelihood only matters for those estimated)
  if (any(free)) {
    ml <- pglmm_tweedie_disp_cov(ml, if (!default) given)
    if (default) {
      # (the product of two normal densities: the default priors are wide)
      Q <- solve(ml$cov)
      P0 <- diag(1 / given$prior.sd^2)
      cov <- solve(Q + P0)
      value <- as.vector(cov %*% (Q %*% ml$estimate + P0 %*% given$prior.mean))
    } else {
      # (the fit includes the priors and the fixed values)
      value[free] <- ml$estimate
      cov[free, free] <- ml$cov
    }
  }
  list(mean = value, cov = cov, free = free, prior.mean = given$prior.mean, prior.sd = given$prior.sd,
       hyper = list(theta1 = list(initial = value[2], fixed = TRUE), theta2 = list(initial = value[1], fixed = TRUE)))
}

# phi and the power from log(phi) and logit(power - 1)
pglmm_bayes_tweedie_natural <- function(x) c(phi = exp(x[[1]]), power = 1 + stats::plogis(x[[2]]))

# Posterior summaries and 95% credible intervals. fit: that of INLA, with the element tweedie
pglmm_bayes_tweedie_results <- function(fit, marginal.summ) {
  s <- fit$tweedie
  sd <- sqrt(diag(s$cov))
  quantile_at <- function(p) pglmm_bayes_tweedie_natural(s$mean + stats::qnorm(p) * sd)
  value <- switch(marginal.summ,
    mean = {
      p <- (seq_len(2000) - 0.5) / 2000
      c(phi = exp(s$mean[[1]] + sd[[1]]^2 / 2), power = 1 + mean(stats::plogis(s$mean[2] + stats::qnorm(p) * sd[2])))
    },
    mode = {
      # (the mode of the density of 1 + plogis(x): a small step from that of x)
      at <- s$mean[2] + seq(-4, 4, length.out = 4001) * sd[2]
      c(phi = exp(s$mean[[1]] - sd[[1]]^2),
        power = 1 + stats::plogis(at[which.max(stats::dnorm(at, s$mean[2], max(sd[2], 1e-12), log = TRUE) - stats::dlogis(at, log = TRUE))]))
    },
    quantile_at(0.5)
  )
  ci <- rbind(quantile_at(0.025), quantile_at(0.975))
  interval <- function(name) data.frame("0.025quant" = ci[1, name], "0.975quant" = ci[2, name], row.names = name, check.names = FALSE)
  list(phi = value[["phi"]], phi.ci = interval("phi"), power = value[["power"]], power.ci = interval("power"))
}

# k draws of phi and the power
pglmm_bayes_tweedie_draws <- function(fit, k) {
  s <- fit$tweedie
  z <- matrix(stats::rnorm(2 * k), 2)
  # (the square root of a covariance matrix that can have rows of zeros)
  e <- eigen(s$cov, symmetric = TRUE)
  x <- s$mean + e$vectors %*% (sqrt(pmax(e$values, 0)) * z)
  list(phi = exp(x[1, ]), power = 1 + stats::plogis(x[2, ]))
}

# The log marginal likelihood integrated over the two parameters (Laplace's method), to add to that of INLA at their
# values
pglmm_bayes_tweedie_mlik <- function(fit) {
  s <- fit$tweedie
  if (is.null(s) || !any(s$free)) return(0)
  k <- s$free
  sum(stats::dnorm(s$mean[k], s$prior.mean[k], s$prior.sd[k], log = TRUE)) + sum(k) * log(2 * pi) / 2 +
    as.numeric(determinant(s$cov[k, k, drop = FALSE])$modulus) / 2
}

# Their part of the DIC and the WAIC, to add to those of INLA, which are for fixed values. With a normal posterior with
# the covariance matrix V, independent of that of the linear predictor, and a quadratic log likelihood with the
# Hessian matrix H (the gradients g_i for observation i), the mean deviance increases by -tr(H V), and so does the effective
# number of parameters of the DIC; that of the WAIC by the sum of g_i' V g_i (the variances of the log densities),
# and the log pointwise predictive density by half of this sum plus half of tr(H V). Both are about two
# units for each parameter that the data determine, and zero for fixed ones.
pglmm_bayes_tweedie_ic <- function(fit, Y, prior.weights) {
  s <- fit$tweedie
  if (!any(s$free)) return(list(DIC = 0, WAIC = 0))
  lap <- pglmm_family_tweedie()$laplace(Y, NULL, prior.weights)
  eta <- fit$summary.linear.predictor[["mean"]][seq_along(Y)]
  h <- 1e-4
  H <- vapply(1:2, function(j) {
    step <- h * (1:2 == j)
    (lap$dphi(eta, s$mean + step)$lphi - lap$dphi(eta, s$mean - step)$lphi) / (2 * h)
  }, numeric(2))
  curvature <- -sum(H * s$cov)
  g <- lap$dphi.each(eta, s$mean)
  list(DIC = 2 * curvature, WAIC = curvature + sum((g %*% s$cov) * g))
}
