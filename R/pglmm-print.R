# summary() and print() of fitted models ----

#' Summary information of fitted model
#'
#' The variances of random terms that are printed are those of [VarCorr()]. For
#' a term with a covariance matrix (e.g. `1|sp__`) they are on the scale of the
#' standardized matrix: with the default `standardize_cov = "diag"` of
#' [pglmm()], the variance of an average level, comparable with the variances
#' of other terms; with `"det"` or `"none"`, multiply them by `scale_factors` of
#' the fitted model first (see the Details of [pglmm()]).
#'
#' @method summary communityPGLMM
#' @param object A fitted model with class communityPGLMM.
#' @param digits Minimal number of significant digits for printing, as in \code{\link{print.default}}.
#' @param ... Additional arguments, currently ignored.
#' @return An object of class `summary.communityPGLMM`, printed by its
#'   `print()` method: a list with the fitted model (`fit`), the table of the
#'   fixed effects (`coefficients`, as [fixef()]), the variances of the random
#'   terms (`varcor`, as [VarCorr()]), for models with known sampling variances
#'   (`samp_var`) the heterogeneity statistics of [pglmm_heterogeneity()]
#'   (`heterogeneity`: the I2 of each term and the test of residual
#'   heterogeneity, also printed), and `digits`.
#' @export
summary.communityPGLMM <- function(object, digits = max(3, getOption("digits") - 3), ...) {
  structure(list(fit = object, coefficients = fixef.communityPGLMM(object),
                 varcor = tryCatch(VarCorr(object), error = function(e) NULL),
                 heterogeneity = if (!is.null(object$samp_var)) {
                   tryCatch(pglmm_heterogeneity(object), error = function(e) NULL)
                 },
                 digits = digits),
            class = "summary.communityPGLMM")
}

#' @rdname summary.communityPGLMM
#' @param x Output of `summary()`.
#' @export
print.summary.communityPGLMM <- function(x, digits = x$digits, ...) {
  pglmm_print_summary(x$fit, digits)
  invisible(x)
}

# The number of observations, and of the levels of the grouping variables of
# the random terms (as lme4), for the printed summaries
pglmm_print_nobs <- function(x, label = "Number of observations", groups = TRUE) {
  g <- if (groups) unique(unlist(lapply(x$re_terms, `[[`, "group")))
  g <- g[g %in% names(x$data)]
  lv <- vapply(g, function(v) length(unique(x$data[[v]][!is.na(x$data[[v]])])), 1L)
  cat("\n", label, ": ", nobs(x),
      if (length(g)) paste0("; groups: ", paste(g, lv, sep = ", ", collapse = "; ")),
      "\n", sep = "")
}

# The printed summary of a fitted model (summary() and print())
pglmm_print_summary <- function(x, digits) {

  cat(if (isTRUE(x$bayes)) pglmm_bayes_title(x) else pglmm_fit_title(x))

  # the formula with the random terms, without its environment
  cat("\n\nFormula: ", deparse1(formula(x)), "\n\n", sep = "")

  if (isTRUE(x$bayes)) {
    logLik <- c(
      "marginal logLik" = unname(x$logLik),
      "DIC" = unname(x$DIC),
      "WAIC" = unname(x$WAIC)
    )
    print(logLik, digits = digits)
  } else {
    logLik <- x$logLik
    AIC <- x$AIC
    BIC <- x$BIC

    names(logLik) <- "logLik"
    names(AIC) <- "AIC"
    names(BIC) <- "BIC"
    print(c(logLik, AIC, BIC), digits = digits)
    if (identical(x$method, "PQL")) {
      cat("(PQL: the log-likelihood of the gaussian model of the working response, which cannot\n",
          "be used to compare models; fit them with method = \"Laplace\" for that)\n", sep = "")
    }
  }

  # (dispersion and zero inflation, with their credible intervals)
  pglmm_print_disp(x, digits)

  cat("\nRandom effects:\n")
  w <- data.frame(Variance = c(x$s2r, x$s2n, x$s2resid))
  w$Std.Dev <- sqrt(w$Variance)

  if (isTRUE(x$bayes)) {
    w$lower.CI <- c(x$s2r.ci[, 1], x$s2n.ci[, 1], x$s2resid.ci[, 1])
    w$upper.CI <- c(x$s2r.ci[, 2], x$s2n.ci[, 2], x$s2resid.ci[, 2])
  }

  random.effects <- x$random.effects
  if (!is.null(names(random.effects))) {
    re.names <- names(random.effects)
  } else {
    re.names <- NULL
    if (length(x$s2r) > 0) {
      for (i in 1:length(x$s2r)) re.names <- c(re.names, paste("non-nested ", i, sep = ""))
    }
    if (length(x$s2n) > 0) {
      for (i in 1:length(x$s2n)) re.names <- c(re.names, paste("nested ", i, sep = ""))
    }
  }

  if (x$family == "gaussian" && !is.null(x$s2resid)) re.names <- c(re.names, "residual")

  if (!is.null(names(random.effects))) {
    w <- w[re.names, ] # print in the same order of random terms
  } else {
    row.names(w) <- re.names
  }

  print(w, digits = digits)
  # (I2 of the terms and test of residual heterogeneity, with known sampling variances)
  if (!is.null(x$samp_var)) {
    h <- tryCatch(pglmm_heterogeneity(x), error = function(e) NULL)
    if (!is.null(h)) pglmm_print_heterogeneity(h, digits)
  }
  pglmm_print_nobs(x)

  cat("\nFixed effects:\n")
  coef <- fixef.communityPGLMM(x)
  if (isTRUE(x$bayes)) {
    printCoefmat(coef, digits = digits, cs.ind = 1:4, tst.ind = integer(0), P.values = FALSE, has.Pvalue = FALSE)
  } else {
    printCoefmat(coef, digits = digits, P.values = TRUE, has.Pvalue = TRUE)
  }
  cat("\n")
}

#' Print summary information of fitted model
#'
#' @method print communityPGLMM
#' @param x A fitted communityPGLMM model.
#' @param digits Minimal number of significant digits for printing, as in \code{\link{print.default}}.
#' @param ... Additional arguments, currently ignored.
#' @return `x`, invisibly.
#' @export
print.communityPGLMM <- function(x, digits = max(3, getOption("digits") - 3), ...) {
  pglmm_print_summary(x, digits)
  invisible(x)
}


# name of the distribution of a family for printing; family can be the name
# used by INLA for zero-inflated models (e.g. zeroinflatedpoisson1)
pglmm_family_label <- function(family) {
  spec <- pglmm_family_spec(family)
  if (!is.null(spec)) {
    return(if (is.null(attr(family, "link"))) spec$label else paste0(spec$label, " (", spec$link, " link)"))
  }
  if (grepl("nbinomial", family)) return("negative binomial")
  if (grepl("binomial", family)) return("binomial")
  if (grepl("poisson", family)) return("poisson")
  family
}

# title of the summary of a model fitted with bayes = TRUE
pglmm_bayes_title <- function(x) {
  if (x$family == "gaussian") return("Linear mixed model fit by Bayesian INLA")
  # (the labels of zero-inflated families say so)
  paste0("Generalized linear mixed model for ", pglmm_family_label(x$family), " data",
         " fit by Bayesian INLA")
}

# the dispersion parameter of the family (if any; e.g. theta of negative
# binomial models, the shape of Gamma models), for summary(); with
# bayes = TRUE, with its credible interval (element <name>.ci)
pglmm_print_disp <- function(x, digits) {
  spec <- pglmm_family_spec(x$family)
  if (is.null(spec) || is.null(spec$disp)) return(invisible(NULL))
  for (i in seq_along(spec$disp$name)) {
    nm <- spec$disp$name[i]
    value <- x[[nm]]
    if (is.null(value)) next
    if (nm == "zi" && !is.null(x$zi.coef)) {
      # a ziformula: its coefficients (logit scale), as glmmTMB
      cat("\nZero-inflation model (logit link): ", deparse1(x$ziformula), "\n", sep = "")
      z <- x$zi.coef / x$zi.se
      tab <- cbind(Estimate = x$zi.coef, Std.Error = x$zi.se, Zscore = z,
                   Pvalue = 2 * stats::pnorm(abs(z), lower.tail = FALSE))
      stats::printCoefmat(tab, digits = digits, P.values = TRUE, has.Pvalue = TRUE)
      next
    }
    cat("\n", spec$disp$label[i], ":\n", sep = "")
    ci <- x[[paste0(nm, ".ci")]]
    if (isTRUE(x$bayes) && !is.null(ci)) {
      print(data.frame(Estimate = value, lower.CI = ci[1, 1], upper.CI = ci[1, 2], row.names = nm),
            digits = digits)
    } else {
      print(setNames(value, nm), digits = digits)
    }
  }
  invisible(NULL)
}

# title of the summary of a model fitted with bayes = FALSE
pglmm_fit_title <- function(x) {
  lik <- if (isTRUE(x$REML)) "restricted maximum likelihood" else "maximum likelihood"
  if (x$family == "gaussian") return(paste("Linear mixed model fit by", lik))
  out <- paste("Generalized linear mixed model for", pglmm_family_label(x$family), "data fit by")
  if (identical(x$method, "Laplace")) {
    paste0(out, " Laplace approximation (", lik, ")")
  } else if (identical(x$method, "PQL")) {
    paste0(out, " penalized quasi-likelihood (PQL, ", lik, ")")
  } else {
    paste(out, lik)
  }
}
