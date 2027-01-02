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

# The estimates of log(phi) and logit(power - 1), and their covariance matrix, of a fit by maximum likelihood
# (ml, or the error of try() if it failed)
pglmm_tweedie_disp_cov <- function(ml) {
  if (inherits(ml, "try-error")) {
    phyr_abort("Tweedie models with bayes = TRUE need the fit by maximum likelihood, for the dispersion phi and the power, and it ",
               "failed: ", conditionMessage(attr(ml, "condition")))
  }
  if (abs(stats::qlogis(ml$power - 1)) > stats::qlogis(0.99)) {
    phyr_abort("The power of the Tweedie distribution is at ", if (ml$power > 1.5) 2 else 1, ", the limit of its range, and the model cannot be ",
               "fitted with bayes = TRUE: ", if (ml$power > 1.5) 'use family = "Gamma" (or "hurdle.Gamma", with zeros).' else
                 'use family = "poisson" or "nbinomial" for counts.', " (Or give the values of both the dispersion and the power in control.family of ",
               "bayes_options, with fixed = TRUE.)")
  }
  estimate <- unname(c(log(ml$phi), stats::qlogis(ml$power - 1)))
  V <- NULL
  # (its parameters: the standard deviations of the random terms, without those at zero, these two, and
  # those of spatial and temporal terms)
  W <- ml$par.cov$W
  psi <- as.vector(ml$par.cov$psi)
  at <- which(abs(psi[-length(psi)] - estimate[1]) < 1e-6 & abs(psi[-1] - estimate[2]) < 1e-6)
  if (length(at) == 1) {
    # (W has the parameters that are not at a boundary)
    at <- match(at + 0:1, ml$par.cov$keep)
    if (!is.null(W) && !anyNA(at)) V <- unname(W[at, at])
  }
  if (!pglmm_is_cov2(V)) {
    # (from the density at the fitted linear predictor)
    lap <- pglmm_family_tweedie()$laplace(as.vector(ml$Y), NULL, pglmm_laplace_wt(ml))
    eta <- as.vector(ml$eta)
    h <- 1e-4
    H <- vapply(1:2, function(j) {
      step <- h * (1:2 == j)
      (lap$dphi(eta, estimate + step)$lphi - lap$dphi(eta, estimate - step)$lphi) / (2 * h)
    }, numeric(2))
    V <- tryCatch(solve(-(H + t(H)) / 2), error = function(e) NULL)
  }
  if (!pglmm_is_cov2(V)) {
    phyr_abort("The dispersion phi and the power of the Tweedie distribution cannot be estimated from these data ",
               "(their standard errors are not available).")
  }
  list(estimate = estimate, cov = V)
}

pglmm_is_cov2 <- function(V) is.matrix(V) && all(is.finite(V)) && all(diag(V) > 0) && det(V) > 0

# Their normal posterior (mean and cov; free: which are estimated), from the fit by maximum likelihood ml, and the arguments of INLA (hyper), with the values
# fixed. given: the control.family$hyper of bayes_options, with priors of the power (p or theta1) and of the
# dispersion (dispersion or theta2)
pglmm_bayes_tweedie_setup <- function(ml, given) {
  prior.mean <- c(0, 0)
  prior.sd <- c(10, 1.5)
  value <- c(0, 0)
  free <- c(TRUE, TRUE)
  for (k in names(given)) {
    j <- switch(k, p = , theta1 = 2, dispersion = , theta2 = 1, phyr_abort("Unknown hyperparameter of Tweedie models: ", k, "."))
    z <- given[[k]]
    if (isTRUE(z$fixed)) {
      if (!is.numeric(z$initial) || length(z$initial) != 1 || !is.finite(z$initial)) {
        phyr_abort("A fixed hyperparameter needs its value (initial): one number, on the scale of INLA, log(phi) or logit(power - 1).")
      }
      free[j] <- FALSE
      value[j] <- z$initial
    } else if (!is.null(z$prior) || !is.null(z$param)) {
      if (!isTRUE(z$prior %in% c("normal", "gaussian")) || length(z$param) != 2) {
        phyr_abort("The priors of the dispersion and the power of Tweedie models can only be normal, on the scales of INLA, log(phi) ",
                   "and logit(power - 1): list(prior = \"normal\", param = c(mean, precision)).")
      }
      prior.mean[j] <- z$param[1]
      prior.sd[j] <- 1 / sqrt(z$param[2])
    }
  }
  cov <- matrix(0, 2, 2)
  # (the fit by maximum likelihood only matters for those estimated)
  if (any(free)) {
    ml <- pglmm_tweedie_disp_cov(ml)
    # (the estimates given the fixed value, then the product of the two normal densities)
    Q <- solve(ml$cov)
    est <- ml$estimate[free]
    if (!all(free)) est <- est - solve(Q[free, free], Q[free, !free] * (value[!free] - ml$estimate[!free]))
    P0 <- diag(1 / prior.sd[free]^2, sum(free))
    cov[free, free] <- solve(Q[free, free] + P0)
    value[free] <- cov[free, free] %*% (Q[free, free] %*% est + P0 %*% prior.mean[free])
  }
  list(mean = value, cov = cov, free = free, prior.mean = prior.mean, prior.sd = prior.sd,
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
