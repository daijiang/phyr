#' Settings of the optimizer and of INLA for pglmm()
#'
#' The technical arguments of [pglmm()] and [pglmm_compare()], which most models do not need: the
#' optimizer, its tolerances and starting values, and what INLA computes. They are given as
#' `control = pglmm_control(...)`, as `lmerControl()` of lme4 and `glmmTMBControl()` of
#' glmmTMB. They can also be given directly to `pglmm()`, as in earlier versions
#' of phyr: `pglmm(..., s2.init = 0.1)` is the same as
#' `pglmm(..., control = pglmm_control(s2.init = 0.1))`.
#'
#' For [pglmm_compare()], `s2.init` is 1 by default (unless `samp_var` is given; `s2.init = NULL` uses
#' the defaults of `pglmm()`), and `sparse_method` and `bayes_nested_matrix_as_list` are not available.
#'
#' @section Which settings are used by each fit:
#' * **Maximum likelihood (`bayes = FALSE`)**: `optimizer`, `reltol`, `maxit`, `cpp`, `tol.pql` and
#'   `maxit.pql`.
#' * **Both**: `s2.init`, `B.init` and `sparse`.
#' * **INLA (`bayes = TRUE`)**: `ML.init`, `marginal.summ`, `calc.DIC`, `calc.WAIC`, `bayes_options`,
#'   `posterior.sample`, `return.fitted.marginals`, `sparse_method` and
#'   `bayes_nested_matrix_as_list`.
#'
#' With `ML.init = TRUE`, INLA starts from a maximum likelihood fit, which uses `B.init` and `maxit`
#' (and the other settings of maximum likelihood with `sparse = FALSE`). `pglmm()` shows a message when a
#' setting that is not the default has no effect because it is for the other kind of fit.
#'
#' @param optimizer Optimizer to use. Options: \code{"lbfgs"} (L-BFGS with analytic gradient;
#'   default for Gaussian, also available for binomial/Poisson), \code{"nelder-mead-nlopt"}
#'   (default for binomial/Poisson), \code{"bobyqa"}, \code{"Nelder-Mead"}, \code{"subplex"},
#'   or \code{"nlminb"} (the same as \code{"lbfgs"}).
#'   \code{"Nelder-Mead"} is from the stats package; all others are from the nloptr package.
#'   With \code{sparse = TRUE}, the default (and \code{"lbfgs"}) is \code{nlminb()} with the
#'   analytic gradient of the likelihood (see \code{sparse}); \code{"subplex"},
#'   \code{"nelder-mead-nlopt"}, \code{"Nelder-Mead"} (both the Nelder-Mead algorithm of nloptr)
#'   and \code{"bobyqa"} are derivative-free, and the optimizer is restarted from its solution
#'   until the likelihood does not improve (for gaussian models; for binomial and poisson
#'   models, each PQL iteration already starts the optimizer from the previous solution). Ignored
#'   if \code{bayes = TRUE} or \code{method = "Laplace"}.
#' @param reltol The relative tolerance for convergence of the optimizer. The default,
#'   \code{NULL}, is \code{1e-10} (\code{1e-8} with the derivative-free optimizers of
#'   \code{sparse = TRUE}), for each run of the optimizer, including each PQL iteration of binomial
#'   and poisson models. With \code{bayes = TRUE}, it is only used by
#'   the maximum likelihood fit of \code{ML.init} with \code{sparse = FALSE}.
#' @param maxit The maximum number of iterations of the optimizer (with
#'   \code{method = "Laplace"}, of iterations and of evaluations of \code{nlminb()}).
#' @param cpp Whether to use C++ function for optim. Default is TRUE. Only used by the dense
#'   code (\code{sparse = FALSE}, which is the default only for models that the sparse code does
#'   not support, see \code{sparse}); ignored if \code{bayes = TRUE}, \code{sparse = TRUE} or
#'   \code{method = "Laplace"} (and thus for the families other than gaussian, binomial and
#'   poisson):
#'   these models are fitted with R code, with the sparse Cholesky factorizations of the Matrix
#'   package (CHOLMOD).
#' @param tol.pql A control parameter dictating the tolerance for
#'   convergence in the PQL estimates of the mean components of the
#'   GLMM. Ignored if \code{family = "gaussian"}, \code{bayes = TRUE}, or
#'   \code{method = "Laplace"}.
#' @param maxit.pql A control parameter dictating the maximum number
#'   of iterations in the PQL estimates of the mean components of the
#'   GLMM. Ignored if \code{family = "gaussian"}, \code{bayes = TRUE}, or
#'   \code{method = "Laplace"}.
#' @param s2.init An array of initial estimates of s2 for each random
#'   effect that scales the variance. If \code{s2.init} is not provided, with
#'   \code{bayes = FALSE}, the variances multiplied by their \code{scale_factors} start at 0.25
#'   (\code{method = "Laplace"} and PQL with the sparse code) and, for gaussian models with the
#'   sparse code, the ratios of the variances (multiplied by their \code{scale_factors}) to the
#'   residual variance at 1 (with
#'   \code{sparse = FALSE}, at \code{1 / q} for \code{q} random terms). Several values are in the
#'   order of \code{ss} of the fitted model: the nested terms after the others. With \code{bayes = TRUE},
#'   they are the variance of the residuals of \code{\link{lm}} (gaussian) or \code{\link{glm}}
#'   (the other families) without random terms, divided by the number of random terms (see
#'   also \code{ML.init}). A better approach might be to run \code{\link[lme4:lmer]{lmer}}
#'   and use the output random effects for \code{s2.init}.
#'   For \code{family = "gaussian"} and \code{bayes = FALSE}, the model is parameterized with the
#'   variances of random terms relative to the residual variance (see \code{ss} in the Value
#'   section of [pglmm()]), and \code{s2.init} gives the starting values of these ratios, one value or one per
#'   random term; it can also have a last value, which is not used, so that \code{ss^2} of a fit
#'   (the ratios, then the residual variance) can be given. The values must be
#'   finite and non-negative; values below \code{1e-4} (e.g. 0) are raised to \code{1e-4}, since
#'   the optimizers cannot move a variance away from 0. With \code{bayes = TRUE}, \code{s2.init}
#'   has one value (used for all terms) or one per random term, in the order of the formula
#'   (including \code{1|obs} when it is added), and for gaussian models a last one for the
#'   residual variance.
#' @param B.init Initial estimates of \eqn{B}{B}, a matrix containing
#'   regression coefficients in the model for the fixed effects. This
#'   matrix must have \code{dim(B.init) = c(p + 1, 1)}, where \code{p} is the
#'   number of predictor (independent) variables (an error is given otherwise); the first element of
#'   \code{B} corresponds to the intercept, and the remaining elements
#'   correspond in order to the predictor (independent) variables in the
#'   formula. If \code{B.init} is not provided, these are estimated
#'   using \code{\link{lm}} or \code{\link{glm}} assuming no phylogenetic signal.
#'   A better approach might be to run \code{\link[lme4:lmer]{lmer}} and use the
#'   output fixed effects for \code{B.init}. It is not used with \code{bayes = TRUE} (a warning
#'   is given): INLA starts the fixed effects from its own initial values (\code{s2.init} and
#'   \code{ML.init} give the initial values of the variances), except that with
#'   \code{ML.init = TRUE}, it starts the fit by maximum likelihood of binomial, gaussian and
#'   poisson models.
#' @param sparse Whether to fit the model with the sparse precision matrices of the
#'   phylogenies (\code{TRUE}) or with the dense covariance matrices (\code{FALSE}). The
#'   default, \code{NULL}, is \code{TRUE} for all models with random terms (in the formula or in
#'   \code{random.effects}), except when a covariance matrix of the observations in
#'   \code{random.effects} is singular (see \code{random.effects}). Both give the same model; the
#'   time and memory of the sparse code grow about linearly with the number of species, so that
#'   models with thousands of species can be fitted. \code{sparse = FALSE} is kept as a
#'   reference. See [pglmm-engines] for how the models are fitted.
#' @param ML.init Only relevant if \code{bayes = TRUE}. Should maximum
#'   likelihood estimates be calculated and used as initial values for
#'   the Bayesian model fit? Sometimes this can be helpful, but it may not help (INLA can
#'   then find another mode of the posterior); thus, the default, \code{NULL}, is \code{FALSE}, except
#'   for zero-inflated models with \code{repulsion} and ordered beta models (see [pglmm-bayes]). The
#'   estimates are those of the fit with \code{bayes = FALSE} and the sparse code (with the
#'   Laplace approximation for the families other than gaussian), for all families; with
#'   \code{sparse = FALSE}, of the dense code for gaussian models, of PQL for binomial and
#'   poisson models, and of the sparse code for the other families (only with random terms in
#'   the formula). The fit uses the \code{REML} of the model.
#' @param marginal.summ Summary statistic to use for the estimate of coefficients when
#'   doing a Bayesian PGLMM (when \code{bayes = TRUE}). Options are: "mean",
#'   "median", or "mode", referring to different characterizations of the central
#'   tendency of the Bayesian posterior marginal distributions. Ignored if \code{bayes = FALSE}.
#'   With "median" or "mode", \code{predict()} of the data used for the fit (the summary of the
#'   linear predictor of each observation) differs from \code{predict(newdata = )} of the same
#'   data (the sum of the summaries of its parts: fixed and random effects), as the median and
#'   mode of a sum are not the sums of the medians and modes. With \code{sparse_method = "flow"},
#'   the medians and modes of the random effects (\code{ranef()}, and \code{predict()} with
#'   \code{newdata}) are those of samples of the posterior: use \code{set.seed()} to reproduce
#'   them.
#' @param calc.DIC Should the Deviance Information Criterion be calculated and returned
#'   when doing a Bayesian PGLMM? Ignored if \code{bayes = FALSE}.
#' @param calc.WAIC Should the WAIC be calculated and returned
#'   when doing a Bayesian PGLMM? Ignored if \code{bayes = FALSE}.
#' @param bayes_options Additional options to pass to INLA when \code{bayes = TRUE}. A named list where the
#'   names correspond to parameters in the \code{inla} function. One special option is \code{diagonal}: if an
#'   element in the list is named \code{diagonal}, INLA adds its value to the diagonal of every random-effects
#'   precision matrix, which can help with numerical stability when the model is ill-conditioned (try
#'   \code{list(diagonal = 1e-4)} if you see many warnings; it is not used for the terms with a phylogeny of
#'   \code{sparse_method = "flow"}). To use multiple CPU cores, pass
#'   \code{list(num.threads = 4)} (or however many cores are available); this is often the single most
#'   effective way to speed up INLA. Any \code{control.compute} entries supplied here override the defaults
#'   set by \code{posterior.sample} and \code{return.fitted.marginals}. The priors of the fixed effects
#'   (\code{control.fixed}) are normal: flat for the intercept, and for each other column \eqn{x_j} of
#'   the model matrix with a standard deviation of \eqn{100 s / sd(x_j)}, where \eqn{x_j} is the part of the
#'   column that the columns before it do not explain (for the columns of a factor and its interactions, the main effects they contain), so that the priors do not depend on the zero or the units of the covariates, also
#'   with interactions (e.g. \code{year * treatment}) and polynomials, and with \eqn{s} the standard deviation
#'   of the response for gaussian models (its root mean square without an intercept) and 1 (the scale of the link function) for the other
#'   families; this is flat compared with any plausible effect, whatever the units of the covariates,
#'   but proper, so that marginal likelihoods of models with different fixed effects can be compared
#'   (with the same priors of the random terms, see the value \code{logLik} of [pglmm()]).
#'   INLA gets the covariates centred, scaled and orthogonal and the response of gaussian models centred, and the results are converted
#'   back: INLA is not accurate for variables far from zero. They are not centred with a prior of the
#'   intercept (\code{prec.intercept}), which is for all the covariates at zero, and given as they are with
#'   \code{lincomb}, \code{control.lincomb}, \code{control.mode} or \code{selection}, with a warning if a
#'   variable is far from zero.
#'   \code{control.fixed = list(prec = , prec.intercept = )} sets other precisions, those of the coefficients
#'   themselves: with an interaction, those of the main effects are for the other covariate at zero, so that
#'   covariates far from zero (e.g. years) should be centred before, \code{year - mean(year)}
#'   (as in INLA: \code{prec} for all the fixed effects but the intercept, or a list with their names, e.g.
#'   \code{prec = list(x = 1, default = 0.01)}; \code{mean} and \code{mean.intercept} are their means). For
#'   zero-inflated models with \code{repulsion}, \code{control.inla = list(cmin = 0)} is set
#'   unless \code{control.inla$cmin} is given (see \code{ML.init}).
#' @param posterior.sample Logical (default \code{TRUE}). Only used when \code{bayes = TRUE}. When
#'   \code{TRUE}, INLA stores the full joint posterior configuration
#'   (\code{control.compute = list(config = TRUE)}), which \code{\link{simulate}} needs with
#'   \code{full = TRUE} (or without \code{return.fitted.marginals}), and \code{ranef()} with
#'   \code{sparse_method = "flow"} for the summaries other than the posterior mean.
#'   Set to \code{FALSE} to skip this storage and speed up fitting when posterior simulation is not needed.
#' @param return.fitted.marginals Logical (default \code{TRUE}). Only used when \code{bayes = TRUE}. When
#'   \code{TRUE}, INLA computes and returns the marginal posterior distributions of all fitted values
#'   (\code{control.compute = list(return.marginals.predictor = TRUE)}), which
#'   \code{\link{simulate}} with \code{full = FALSE} draws from (without them, it draws from the joint
#'   posterior, as with \code{full = TRUE}). Set to \code{FALSE} to skip this computation and speed
#'   up fitting when simulation is not needed. If both \code{posterior.sample} and
#'   \code{return.fitted.marginals} are \code{FALSE}, INLA runs at maximum speed but \code{simulate()} will
#'   not work on the fitted model.
#' @param sparse_method With \code{sparse = TRUE} and \code{bayes = TRUE}, how the
#'   phylogenetic terms are given to INLA: \code{"precision"} (default), as a latent field over
#'   all the nodes of the phylogeny, or \code{"flow"}, as independent rates of evolution on the
#'   branches (the same model, with the posterior of the rates). See [pglmm-bayes].
#' @param bayes_nested_matrix_as_list For \code{bayes = TRUE} and \code{sparse = FALSE}, prepare the
#'   nested terms as a list of length 4 as the old way? Ignored with the sparse code (the default);
#'   only used to reproduce results of the earlier dense code.
#' @return A list of the settings, of class `pglmm_control`.
#' @seealso [pglmm()]; [pglmm-engines] and [pglmm-bayes] for how the models are fitted.
#' @export
#' @example inst/examples/pglmm-fit.R
#' @examples
#' # another optimizer, and other starting values of the variances
#' fit2 <- update(fit, control = pglmm_control(optimizer = "bobyqa", s2.init = 0.1))
#' c(logLik(fit), logLik(fit2))
#'
#' # the same, with the arguments given directly
#' fit3 <- update(fit, optimizer = "bobyqa", s2.init = 0.1)
#' logLik(fit3)
pglmm_control <- function(optimizer = NULL, reltol = NULL, maxit = 500, cpp = TRUE, tol.pql = 10^-6,
                          maxit.pql = 200, s2.init = NULL, B.init = NULL, sparse = NULL,
                          ML.init = NULL, marginal.summ = "mean", calc.DIC = TRUE, calc.WAIC = TRUE,
                          bayes_options = NULL, posterior.sample = TRUE,
                          return.fitted.marginals = TRUE, sparse_method = c("precision", "flow"),
                          bayes_nested_matrix_as_list = FALSE) {
  # (the values are checked by pglmm_fit(), with the model)
  structure(
    list(optimizer = optimizer, reltol = reltol, maxit = maxit, cpp = cpp, tol.pql = tol.pql,
         maxit.pql = maxit.pql, s2.init = s2.init, B.init = B.init, sparse = sparse, ML.init = ML.init,
         marginal.summ = marginal.summ, calc.DIC = calc.DIC, calc.WAIC = calc.WAIC,
         bayes_options = bayes_options, posterior.sample = posterior.sample,
         return.fitted.marginals = return.fitted.marginals, sparse_method = sparse_method,
         bayes_nested_matrix_as_list = bayes_nested_matrix_as_list),
    given = names(match.call())[-1], class = "pglmm_control"
  )
}

#' @export
print.pglmm_control <- function(x, ...) {
  attr(x, "given") <- NULL
  utils::str(unclass(x), give.head = FALSE, no.list = TRUE)
  invisible(x)
}

# The control of a fit: the argument control of pglmm() or pglmm_compare(), with
# the arguments of pglmm_control() given in ... (dots, a list of values), which
# replace its values. arg.names: the names of the arguments of the function, for
# the hint about a misspelled one. not.used: arguments of pglmm_control() that the
# function does not have. The attribute "given" has the names of the settings
# given by the user (for the defaults that depend on it).
pglmm_control_merge <- function(control, dots = list(), arg.names = NULL, not.used = NULL) {
  settings <- names(formals(pglmm_control))
  if (is.list(control) && !inherits(control, "pglmm_control")) {
    if (length(control) && (is.null(names(control)) || !all(names(control) %in% settings))) {
      wrong <- setdiff(names(control), c(settings, ""))
      phyr_abort("control should be given by pglmm_control()",
                 if (length(wrong)) paste0("; it has no argument ", paste(wrong, collapse = ", ")), ".")
    }
    control <- do.call(pglmm_control, control, quote = TRUE)
  }
  if (!inherits(control, "pglmm_control")) {
    phyr_abort("control should be given by pglmm_control(), e.g. control = pglmm_control(s2.init = 0.1).")
  }
  if (length(dots)) {
    nm <- names(dots)
    if (is.null(nm) || any(nm == "")) {
      phyr_abort("Too many arguments without a name: give the arguments after the formula and the data by ",
                 "their names.")
    }
    wrong <- setdiff(nm, settings)
    if (length(wrong)) {
      choices <- setdiff(c(arg.names, settings), c("...", not.used))
      distance <- utils::adist(wrong[1], choices, ignore.case = TRUE)
      hint <- if (min(distance) <= max(1, nchar(wrong[1]) / 3)) choices[which.min(distance)]
      phyr_abort("unused argument", if (length(wrong) > 1) "s", ": ", paste(wrong, collapse = ", "), ".",
                 if (!is.null(hint)) paste0(" Did you mean ", hint, "?"))
    }
    if (anyDuplicated(nm)) {
      phyr_abort("The argument ", nm[anyDuplicated(nm)], " is given more than once.")
    }
    for (a in nm) control[a] <- list(dots[[a]])
    attr(control, "given") <- union(attr(control, "given"), nm)
  }
  wrong <- intersect(attr(control, "given"), not.used)
  if (length(wrong)) {
    phyr_abort("unused argument", if (length(wrong) > 1) "s", ": ", paste(wrong, collapse = ", "),
               " (only available for pglmm()).")
  }
  control
}

# Checks of the settings that are numbers, and of bayes_options: other values
# stopped with unclear errors in the optimizer, or were ignored
pglmm_check_settings <- function(reltol, maxit, tol.pql, maxit.pql, bayes_options) {
  positive <- function(x) is.numeric(x) && length(x) == 1 && is.finite(x) && x > 0
  tolerances <- list(reltol = reltol, tol.pql = tol.pql)
  for (a in names(tolerances)) {
    if (!positive(tolerances[[a]])) phyr_abort(a, " should be a positive number, e.g. 1e-8.")
  }
  iterations <- list(maxit = maxit, maxit.pql = maxit.pql)
  for (a in names(iterations)) {
    if (!positive(iterations[[a]]) || iterations[[a]] < 1) {
      phyr_abort(a, " should be a number of iterations, 1 or more.")
    }
  }
  if (!is.null(bayes_options) && !is.list(bayes_options)) {
    phyr_abort("bayes_options should be a list of arguments of INLA::inla().")
  }
}

# The settings used only by maximum likelihood, and only by INLA (the others are used by both)
pglmm_control_ml <- c("optimizer", "reltol", "maxit", "cpp", "tol.pql", "maxit.pql")
pglmm_control_inla <- c("ML.init", "marginal.summ", "calc.DIC", "calc.WAIC", "bayes_options", "posterior.sample",
                        "return.fitted.marginals", "sparse_method", "bayes_nested_matrix_as_list")

# Message for the settings given (names: those that are not the defaults) that the fit does
# not use. With ML.init = TRUE, the maximum likelihood fit that gives the starting values
# of INLA uses maxit (sparse code), or all the settings (dense code).
pglmm_control_unused <- function(given, bayes, ML.init, sparse) {
  unused <- if (!bayes) {
    intersect(given, pglmm_control_inla)
  } else if (!ML.init) {
    intersect(given, pglmm_control_ml)
  } else if (sparse) {
    intersect(given, setdiff(pglmm_control_ml, "maxit"))
  }
  if (length(unused)) {
    one <- length(unused) == 1
    phyr_inform("The setting", if (!one) "s", " ", paste(unused, collapse = ", "), if (one) " is" else " are",
                if (bayes) " for maximum likelihood fits (bayes = FALSE)" else " for INLA (bayes = TRUE)",
                ", and not used here; see ?pglmm_control", class = "phyr_message_unused_setting")
  }
  invisible(unused)
}

# The arguments of pglmm_fit() of a control: with whether reltol and ML.init,
# whose defaults depend on the model, are given, and the names of the settings
# that are not the defaults (control.given)
pglmm_control_args <- function(control) {
  attributes(control) <- list(names = names(control))
  defaults <- pglmm_control()
  control.given <- names(control)[!vapply(names(control), function(a) {
    isTRUE(all.equal(control[[a]], defaults[[a]], tolerance = 0))
  }, TRUE)]
  reltol.given <- !is.null(control$reltol)
  if (!reltol.given) control["reltol"] <- list(1e-10) # (not used: pglmm_default_reltol())
  ML.init.given <- !is.null(control$ML.init)
  if (!ML.init.given) control$ML.init <- FALSE
  c(control, list(reltol.given = reltol.given, ML.init.given = ML.init.given,
                  control.given = control.given))
}
