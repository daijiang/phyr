# Laplace approximation: optimization of the parameters ----
#
# The optimizers with their restarts, and the bounds of the parameters. (Also used by the profiles
# of gaussian models.)

# Minimize f with nlminb(), with the gradient by finite differences (central,
# or one-sided of second order at the lower bounds). The parameters are the
# fixed effects (ML only) and the variances of the random terms: the
# log-likelihood is a smooth function of a variance at zero, with a
# derivative there that tells whether the variance should be larger. (With
# standard deviations, the log-likelihood is even in each of them, so that zero
# is always a stationary point, where a gradient-based optimizer can stop.)
# With grad (a function of x), the gradient is analytic, except for its NA
# values (computed by finite differences).
pglmm_laplace_optim <- function(f, x0, lower, control, grad = NULL, upper = Inf, info = NULL, hessian = NULL,
                                stop.near = NULL) {
  if (!is.null(stop.near)) {
    # (a check of pglmm_field_restarts(): ends at the first point for which
    # stop.near(x, f(x)) is TRUE, without its gradient)
    n.eval <- 0L
    f.checked <- function(x) {
      n.eval <<- n.eval + 1L
      value <- f(x)
      if (stop.near(x, value)) {
        signalCondition(structure(class = c("pglmm_near", "condition"),
                                  list(message = "near", call = NULL, par = x, objective = value)))
      }
      value
    }
    return(tryCatch(
      pglmm_laplace_optim(f.checked, x0, lower, control, grad, upper, info, hessian),
      pglmm_near = function(near) {
        list(par = near$par, objective = near$objective, convergence = 0L, iterations = 0L,
             evaluations = c("function" = n.eval, gradient = 0L), message = "near the solution", near = TRUE)
      }
    ))
  }
  last.x <- NULL
  last.f <- NULL
  best.x <- NULL
  best.f <- Inf
  obj.fun <- function(x) {
    if (!identical(x, last.x)) {
      last.x <<- x
      last.f <<- f(x)
      if (is.finite(last.f) && last.f < best.f) {
        best.x <<- x
        best.f <<- last.f
      }
    }
    last.f
  }
  # nlminb() can return the parameters of a rejected step with the objective of the
  # best point (seen with "singular convergence"): the best point instead. (Without
  # this, all the restarts from the solution started from the wrong point.)
  at_best <- function(fit) {
    if (!is.null(best.x) && !identical(as.numeric(fit$par), as.numeric(best.x)) &&
        !isTRUE(obj.fun(fit$par) <= best.f + 1e-9 * (abs(best.f) + 1))) {
      fit$par <- best.x
      fit$objective <- best.f
    }
    fit
  }
  gradient <- function(x) {
    grad.x <- if (is.null(grad)) rep(NA_real_, length(x)) else grad(x)
    fd.coords <- which(is.na(grad.x))
    if (!length(fd.coords)) return(grad.x)
    f0 <- obj.fun(x)
    step.size <- 1e-4 * pmax(abs(x), 0.1)
    grad.x[fd.coords] <- vapply(fd.coords, function(i) {
      x.plus <- x.minus <- x
      if (x[i] - step.size[i] < lower[i]) {
        x.plus[i] <- x[i] + step.size[i]
        x.minus[i] <- x[i] + 2 * step.size[i]
        (4 * f(x.plus) - 3 * f0 - f(x.minus)) / (2 * step.size[i])
      } else {
        x.plus[i] <- x[i] + step.size[i]
        x.minus[i] <- x[i] - step.size[i]
        (f(x.plus) - f(x.minus)) / (2 * step.size[i])
      }
    }, 1)
    grad.x
  }
  # (without info, or when it is not available at the start: the quasi-Newton
  # updates of nlminb())
  hess <- if (!is.null(hessian)) {
    list(gradient = gradient, hessian = hessian) # (that of the profiles, pglmm_profile_fun())
  } else if (!is.null(info) && !is.null(info(x0))) {
    pglmm_secant_hessian(info, gradient)
  }
  opt.fit <- stats::nlminb(x0, obj.fun, if (is.null(hess)) gradient else hess$gradient, hess$hessian, lower = lower,
                           upper = upper, control = control)
  opt.fit <- at_best(opt.fit)
  if (opt.fit$convergence != 0 && !grepl("limit", opt.fit$message)) {
    # singular or false convergence, which happens on flat or badly
    # conditioned likelihoods (e.g. with variances at zero), where the
    # function has rounding errors at the scale of the remaining
    # improvement: restart once, then accept the solution if no step along
    # the projected gradient (steps of 1e-7 to 0.1 for its largest element)
    # decreases the function by more than 1e-9 (relative)
    nlminb.fit <- at_best(stats::nlminb(opt.fit$par, obj.fun, gradient, lower = lower, upper = upper, control = control))
    nlminb.fit$evaluations <- opt.fit$evaluations + nlminb.fit$evaluations
    nlminb.fit$iterations <- opt.fit$iterations + nlminb.fit$iterations
    if (nlminb.fit$objective <= opt.fit$objective) {
      opt.fit <- nlminb.fit
    } else {
      opt.fit$evaluations <- nlminb.fit$evaluations
    }
    if (opt.fit$convergence != 0 && !grepl("limit", opt.fit$message)) {
      grad.x <- tryCatch(gradient(opt.fit$par), error = function(e) NA)
      at.lower <- opt.fit$par <= lower * (1 + 1e-8) + 1e-12 * (lower == 0)
      at.upper <- is.finite(upper) & opt.fit$par >= upper - 1e-8 * abs(upper) # (Inf - Inf: NaN)
      proj.grad <- ifelse(at.lower, pmin(grad.x, 0), ifelse(at.upper, pmax(grad.x, 0), grad.x))
      if (all(is.finite(proj.grad))) {
        f0 <- opt.fit$objective
        # (a gradient of zero up to rounding errors: at the optimum)
        better <- if (max(abs(proj.grad)) > 1e-9) {
          vapply(10^-(1:7) / max(abs(proj.grad)), function(re.term) {
            f(pmin(pmax(opt.fit$par - re.term * proj.grad, lower), upper)) < f0 - 1e-9 * (abs(f0) + 1)
          }, TRUE)
        } else {
          FALSE
        }
        if (!any(better)) {
          opt.fit$message <- paste0(opt.fit$message, "; accepted: no step along the gradient improves it")
          opt.fit$convergence <- 0L
        }
      }
    }
  }
  opt.fit
}

# The last step of an optimization (best, from pglmm_optim_corners()), for small
# variances of correlated intercepts and slopes: their covariance has the square
# root of the product of the two variances, whose derivatives go to infinity at
# zero (they depend on the ratio of the variances). On the way to zero the
# optimizer can then stop at variances of 1e-10 to 1e-3 with the other parameters
# not at their optimum (a gamma model with (1 + x | sp__): up to 0.004
# log-likelihood units too low, the intercept by 0.05 standard errors). If the
# likelihood is not lower with these variances at zero, the other parameters are
# optimized from there. Not within pglmm_optim_corners(), which skips some of its
# restarts for variances at zero: fits were then up to 2.3 units worse.
# vars: positions of the variances of correlated terms.
pglmm_finish_zeros <- function(best, f, grad, lower, upper, control, vars) {
  if (grepl("limit", best$message)) return(best)
  at.zero <- function(x) seq_along(x) %in% vars & x <= lower * (1 + 1e-8)
  tol <- 1e-9 * (abs(best$objective) + 1) # (rounding errors)
  # (the largest set of small variances that can be zero: one of 0.005 can be real)
  x <- NULL
  last <- integer(0)
  for (limit in c(1e-2, 1e-4, 1e-6)) {
    small <- vars[best$par[vars] < limit]
    if (identical(small, last)) next
    last <- small
    if (!length(small)) break
    # (all at zero already: only after a false convergence)
    if (all(at.zero(best$par)[small]) && best$message == "relative convergence (4)") break
    x.zero <- replace(best$par, small, lower[small])
    f.zero <- f(x.zero)
    best$evaluations[["function"]] <- best$evaluations[["function"]] + 1L
    if (is.finite(f.zero) && f.zero <= best$objective + tol) {
      x <- x.zero
      break
    }
  }
  if (is.null(x)) return(best)
  held <- at.zero(x)
  if (all(held)) return(best)
  full <- function(x.free) replace(x, !held, x.free)
  fit <- pglmm_laplace_optim(function(x.free) f(full(x.free)), x[!held], lower[!held], control,
                             grad = function(x.free) grad(full(x.free))[!held], upper = upper[!held])
  n.eval <- best$evaluations[["function"]] + fit$evaluations[["function"]]
  if (fit$objective <= best$objective + if (fit$convergence == 0) tol else 0) {
    best[c("objective", "convergence", "message")] <- fit[c("objective", "convergence", "message")]
    best$par <- full(fit$par)
  }
  best$evaluations[["function"]] <- n.eval
  best
}

# Upper bound of the variances (scaled, see scale.factors: those of the values
# of the terms): a standard deviation of 100 on the link scale. When all the
# presences (or counts) are in one level, the likelihood increases with the
# variance of the term towards a limit, and the restricted likelihood of the
# Laplace approximation without one: the variances went to 1e16, where
# evaluations failed. Odds ratios of exp(100) are beyond any data: such
# estimates get a warning (pglmm_laplace_warn_var()).
pglmm_laplace_var_upper <- 100^2
