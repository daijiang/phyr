# pglmm_diagnose(): the checks of a fitted model in one table ----
#
# The warnings about the fit are given where the problem is found, with what was checked and the terms
# concerned (the arguments check and terms of phyr_warn()). pglmm_fit() keeps them in the fitted model
# (fit_warnings, an empty list if there were none, also under suppressWarnings()), so that pglmm_diagnose() reports the same
# ones. It adds checks that are cheap to do with the fitted model.

# What is checked, in the order of the table
pglmm_check_names <- c("likelihood", "convergence", "approximation", "fixed effects", "variances",
                       "range and correlation", "dispersion", "zero inflation")

# The value of expr (the fit of a model), and the warnings with a check (see phyr_warn()) that it
# gave: a list of list(check, terms, message). They are still shown.
pglmm_collect_checks <- function(expr) {
  checks <- list()
  value <- withCallingHandlers(expr, phyr_warning = function(w) {
    if (!is.null(w$check)) {
      checks[[length(checks) + 1]] <<- list(check = w$check, terms = as.character(w$terms), message = phyr_msg(conditionMessage(w)))
    }
  })
  list(value = value, checks = unique(checks))
}

#' Check a fitted PGLMM for problems
#'
#' Collects the checks of a fitted model in one table: the warnings that [pglmm()] gave about the fit (also
#' those missed or suppressed, e.g. in a loop over many models), and other things worth knowing before
#' interpreting the estimates, each with the terms concerned and what can be done.
#'
#' The checks (those that apply to the model):
#' - `"likelihood"`: whether the response has values that the distribution does not allow (numbers that are not whole as counts).
#' - `"convergence"`: whether the optimizer (or INLA) converged.
#' - `"approximation"`: whether the Laplace approximation can be trusted at the estimates.
#' - `"fixed effects"`: coefficients that the data do not determine, e.g. with complete separation, covariates
#'   that are nearly linear combinations of the others (a variance inflation factor over 100), and standard errors without
#'   the uncertainty of the variances.
#' - `"variances"`: variances or correlations at their limits (see [pglmm_is_singular()]), variances that are too large
#'   to be real, and grouping variables with few levels, whose variances maximum likelihood underestimates. With `bayes = TRUE`, variances whose posterior is about their prior.
#' - `"range and correlation"`: ranges or autocorrelations of spatial and temporal terms at their bounds.
#' - `"dispersion"`: dispersion parameters at a limit, and overdispersion that increases the variance of the
#'   observations by less than 1%, for which a simpler distribution may be enough.
#' - `"zero inflation"`: coefficients of `ziformula` that the data do not determine, and zero inflation estimated at zero.
#'
#' For hurdle models, the fixed effects and the random terms are checked with the positive values, which are the only ones that
#' they describe, and `ziformula` with all observations.
#'
#' The warnings are those given by [pglmm()] about the estimates of the model itself, not those of later functions
#' (such as [predict()][predict.communityPGLMM()] or tests), of the arguments, or of preliminary fits for initial values. Models
#' fitted by an earlier version of phyr do not have them: this is a `"note"`, and the checks that need them are left out.
#'
#' A `"warning"` means that estimates, standard errors or tests may be wrong, and a `"note"`, something to
#' know for a fit that is otherwise fine. A table without warnings does not show that the model is right for the data: compare
#' the data with simulations of the model ([simulate()][simulate.communityPGLMM()], or residuals of the package DHARMa), as in
#' `vignette("pglmm-choosing", package = "phyr")`.
#'
#' @param x A model fitted by [pglmm()] or [pglmm_compare()].
#' @return A data frame of class `pglmm_diagnose`, with a row for each result and the columns `check`, `status`
#'   (`"ok"`, `"note"` or `"warning"`), `terms` (the terms or parameters concerned, separated by commas) and
#'   `message`. Its `print()` method shows the warnings first, then the notes.
#' @seealso [pglmm_is_singular()], [residuals.communityPGLMM()], [simulate.communityPGLMM()]
#' @export
#' @examples
#' set.seed(1)
#' d <- data.frame(site = factor(rep(1:12, each = 10)), x = rnorm(120))
#' # the species is absent where x is negative
#' d$present <- as.integer(d$x > 0)
#' m <- suppressWarnings(pglmm(present ~ x + (1 | site), data = d, family = "binomial"))
#' pglmm_diagnose(m)
#' # the models with warnings among several ones
#' fits <- list(m = m, m0 = pglmm(present ~ 1 + (1 | site), data = d, family = "binomial"))
#' sapply(fits, function(fit) any(pglmm_diagnose(fit)$status == "warning"))
pglmm_diagnose <- function(x) {
  if (!inherits(x, "communityPGLMM")) phyr_abort("x should be a model fitted by pglmm() or pglmm_compare().")
  found <- c(lapply(x$fit_warnings, function(z) c(z, status = "warning")),
             if (pglmm_is_bayes(x)) pglmm_diagnose_inla(x) else pglmm_diagnose_ml(x),
             pglmm_diagnose_collinear(x))
  # (models fitted by an earlier version: nothing is "ok" without the warnings of the fit)
  recorded <- !is.null(x$fit_warnings)
  if (!recorded) found <- c(list(pglmm_diagnose_old(x)), found)
  applies <- recorded & pglmm_check_names %in% c(
    if (x$family == "poisson" && !pglmm_is_bayes(x)) "likelihood", "convergence", "fixed effects", if (!pglmm_is_bayes(x)) "variances",
    if (pglmm_is_laplace(x)) "approximation", if (length(c(x$spatial$range, x$spatial$rho))) "range and correlation",
    if (!pglmm_is_bayes(x) && length(pglmm_diagnose_disp(x))) "dispersion",
    if (pglmm_is_zi_family(x$family)) "zero inflation"
  )
  row <- function(check, status, terms = "", message = "") {
    data.frame(check = check, status = status, terms = terms, message = message)
  }
  in.check <- vapply(found, `[[`, "", "check")
  rows <- lapply(pglmm_check_names[applies | pglmm_check_names %in% in.check], function(check) {
    these <- found[in.check == check]
    if (!length(these)) return(row(check, "ok"))
    do.call(rbind, lapply(these, function(z) row(check, z$status, paste(z$terms, collapse = ", "), trimws(z$message))))
  })
  structure(do.call(rbind, rows), class = c("pglmm_diagnose", "data.frame"), formula = formula(x), family = x$family,
            bayes = pglmm_is_bayes(x))
}

pglmm_diagnose_note <- function(check, terms, ..., status = "note") {
  list(check = check, terms = terms, message = paste0(...), status = status)
}

# A model without the record of its warnings. The convergence codes of earlier versions: 0 for convergence, and for the
# optimizers of nloptr, also 1 to 4
pglmm_diagnose_old <- function(x) {
  code <- x$convcode
  failed <- length(code) == 1 && !is.na(code) && code != 0
  pglmm_diagnose_note(
    "convergence", character(0), if (failed) paste0("The convergence code of the optimizer is ", code, ", not 0: it may not have converged. "),
    "This model was fitted by an earlier version of phyr, without a record of its warnings, so they cannot be checked: fit it again (e.g. update(model)).",
    status = if (failed && (pglmm_is_laplace(x) || code %nin% 1:4)) "warning" else "note"
  )
}

# The dispersion parameters of the family (names), without the probability of zero inflation and the cutpoints
pglmm_diagnose_disp <- function(x) {
  setdiff(pglmm_family_spec(x$family)$disp$name, c("zi", "cutzero", "cutone", "cutpoints"))
}

# Notes about the variances, the dispersion and the zero inflation of models fitted with bayes = FALSE
pglmm_diagnose_ml <- function(x) {
  out <- list()
  note <- function(...) out[[length(out) + 1]] <<- pglmm_diagnose_note(...)
  # (without the terms whose variance is too large, warned about in the fit)
  at.limit <- pglmm_boundary_terms(x)
  is.cor <- grepl(":cor$", at.limit)
  if (any(!is.cor)) {
    note("variances", at.limit[!is.cor], "The variance is estimated at (close to) zero: the data show little or no variation of this kind, and the fit ",
         "without the term should be about the same (see ?pglmm_is_singular).")
  }
  if (any(is.cor)) {
    note("variances", at.limit[is.cor], "The correlation of the intercepts and slopes is estimated at 1 or -1: the data do not determine it ",
         "well. bayes = TRUE gives an interval, and (1 | g) + (0 + x | g) is the model without it (see ?pglmm_is_singular).")
  }
  few <- pglmm_few_levels(x)
  if (length(few)) {
    note("variances", names(few), "Few levels (", paste(names(few), few, sep = ": ", collapse = ", "), "): maximum likelihood ",
         "underestimates their variances. Use REML = TRUE if they are of interest.")
  }
  simpler <- c(nbinomial = "poisson", zeroinflated.nbinomial = "zeroinflated.poisson", betabinomial = "binomial")
  if (x$family %in% names(simpler)) {
    name <- pglmm_diagnose_disp(x)
    # (the variance of the observations relative to that of the simpler distribution: what is large for theta or phi
    # depends on the means, or on the numbers of trials)
    extra <- if (x$family == "betabinomial") {
      (pglmm_binomial_size(x) - 1) / (1 + x[[name]])
    } else {
      as.vector(stats::predict(x, type = "conditional")) / x[[name]]
    }
    extra <- suppressWarnings(max(extra, na.rm = TRUE))
    if (extra < 0.01) {
      note("dispersion", name, "Almost no overdispersion: with ", name, " = ", signif(x[[name]], 3), ", the variance of the observations is at most ",
           signif(100 * extra, 2), "% larger than with family = \"", simpler[[x$family]], "\", which may be enough: compare the two fits.")
    }
  }
  if (pglmm_is_zi_family(x$family) && x$family != "hurdle.Gamma" && isTRUE(max(x$zi) < 1e-4)) {
    note("zero inflation", "zi", "The zero inflation is estimated at (close to) zero (at most ", signif(max(x$zi), 2), "): the distribution without it may ",
         "explain the zeros; compare the two fits.")
  }
  out
}

# What INLA says about its computations
pglmm_diagnose_inla <- function(x) {
  fit <- x$inla.model
  messages <- as.character(unlist(fit$misc$warnings))
  failed <- isFALSE(fit$ok) || isTRUE(fit$mode$mode.status != 0)
  out <- list()
  if (failed) {
    out <- list(pglmm_diagnose_note(
      "convergence", character(0), "INLA reports a problem at the mode of the posterior of the variances: the estimates and ",
      "intervals may be wrong. Try ML.init = TRUE or s2.init, or fewer random terms, and compare with bayes = FALSE.", status = "warning"
    ))
  }
  if (length(messages)) {
    out <- c(out, list(pglmm_diagnose_note("convergence", character(0), "Messages of INLA: ", paste(trimws(messages), collapse = " "))))
  }
  out
}

# Columns of the model matrix, and of that of the ziformula, that are nearly linear combinations of the others: variance
# inflation factors over 100, for the covariates minus their means (pglmm_x_cond())
pglmm_diagnose_collinear <- function(x, max.vif = 100) {
  check <- function(X, name, what) {
    if (is.null(X) || ncol(X) < 2) return(NULL)
    Xs <- X %*% pglmm_x_cond(X, joint = FALSE)$A
    Xs <- sweep(Xs, 2, sqrt(colMeans(Xs^2)), "/")
    vif <- tryCatch(diag(solve.default(crossprod(Xs) / nrow(Xs), tol = 0)), error = function(e) NULL)
    if (is.null(vif) || anyNA(vif)) {
      return(list(pglmm_diagnose_note(name, character(0), "The variance inflation factors of ", what, " cannot be calculated: some of its ",
                                      "columns may be linear combinations of the others.")))
    }
    bad <- vif > max.vif | vif < 0
    if (!any(bad)) return(NULL)
    list(pglmm_diagnose_note(
      name, colnames(X)[bad], "These columns of ", what, " are nearly linear combinations of each other (collinear): their ",
      "separate effects have large standard errors, and depend on which ones are in the model. For interactions or powers of a covariate far from zero ",
      "(e.g. years), center it; otherwise, leave some out or combine them."
    ))
  }
  rows <- pglmm_positive_part(x)
  Z <- if (!is.null(x$zi.coef)) {
    keep <- pglmm_kept_rows(x)
    pglmm_zi_X(x, if (is.null(keep)) x$data else x$data[keep, , drop = FALSE])$X
  }
  c(check(x$X[rows, , drop = FALSE], "fixed effects", if (all(rows)) "the model matrix" else "the model matrix of the positive values"),
    check(Z, "zero inflation", "the model matrix of ziformula"))
}

#' @rdname pglmm_diagnose
#' @param ... Not used.
#' @export
print.pglmm_diagnose <- function(x, ...) {
  if (!all(c("check", "status", "terms", "message") %in% names(x))) return(NextMethod())
  if (!is.null(attr(x, "formula"))) {
    cat("Checks of the model ", deparse1(attr(x, "formula")), "\n(", attr(x, "family"), ", ",
        if (isTRUE(attr(x, "bayes"))) "bayes = TRUE" else "bayes = FALSE", ")\n", sep = "")
  }
  for (status in c("warning", "note")) {
    for (i in which(x$status == status)) {
      cat("\n", if (status == "warning") "WARNING" else "Note", ", ", x$check[i],
          if (nzchar(x$terms[i])) paste0(" (", x$terms[i], ")"), ":\n", sep = "")
      cat(strwrap(x$message[i], width = min(getOption("width"), 100) - 2, prefix = "  "), sep = "\n")
    }
  }
  ok <- x$check[x$status == "ok"]
  if (length(ok)) cat("\nNo problem found: ", paste(ok, collapse = ", "), "\n", sep = "")
  cat("\n(These checks are about the fit, not whether the model is right for the data: see ?pglmm_diagnose)\n")
  invisible(x)
}
