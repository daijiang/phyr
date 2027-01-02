# Tests of random terms and of nested models: profile likelihood ratio test
# and parametric bootstrap ----

#' Testing statistical significance of random effect
#'
#' \code{pglmm_profile_LRT} tests statistical significance of one or more
#' random terms (e.g. the phylogenetic term) of a model fitted with
#' \code{bayes = FALSE}, with a likelihood ratio test of their variances.
#'
#' For models fitted with \code{sparse = TRUE} (gaussian) or
#' \code{method = "Laplace"}, it is a likelihood ratio test: the variances of
#' the terms \code{re.number} are set to zero and the other parameters are
#' estimated again (as for the profile likelihood intervals of
#' [confint.communityPGLMM()]). For the other models, the p-values are
#' conditional on the estimates of the other parameters (which are not
#' estimated again), in contrast to a standard likelihood ratio test: with other random terms
#' that could take up the variance tested, this test is
#' anticonservative, and a warning is given (compare the models fitted with and without the
#' term with [anova()], or use [pglmm_boot_LRT()]). As a variance of zero is at the boundary
#' of its range, the p-value is that of a mixture of chi-square distributions with 0 to
#' `length(re.number)` degrees of freedom, with binomial weights (for one term, half the
#' p-value of the chi-square test with one degree of freedom); a statistic of 0 gives a
#' p-value of 1. For several terms, these weights assume that the variances are
#' estimated about independently of each other: with terms that share information (e.g.
#' nested groups, or a phylogenetic term and its non-phylogenetic partner), the
#' weights differ (e.g. 0.40 instead of 0.25 for a statistic of 0 with two terms), and the
#' p-value is approximate; [pglmm_boot_LRT()] does not need them. The correlation of an intercept and a slope, `(1 + x | sp)`, is not defined when one
#' of the two variances is zero, and is tested with it: one more degree of freedom
#' (for one term, the mixture of 1 and 2 degrees of freedom of Stram and Lee 1994). The test of both the
#' intercept and the slope together is conservative (about 1% of rejections at the 5% level in simulations).
#'
#' For the families other than gaussian, fitted with `method = "Laplace"` (the
#' default), the
#' log-likelihoods are the Laplace approximations of the (restricted) marginal
#' log-likelihood (for `REML = FALSE`, with the fixed effects at their
#' estimates; for `REML = TRUE`, integrated out).
#'
#' @rdname pglmm-profile-LRT
#' @param x A fitted model with class communityPGLMM with `bayes = FALSE`.
#' @param re.number Which random term to test: positions in `x$ss` (the standard deviations
#'   of the random terms, in the order of the fit). Can be a vector with length >1.
#' @inheritParams pglmm
#' @inheritParams pglmm_control
#' @return A list with the likelihood ratio statistic `LR` (twice the difference of the
#'   log-likelihoods), its degrees of freedom `df`, the p-value `Pr`, and `method`:
#'   `"profile"` (the other parameters estimated again) or `"conditional"`.
#' @example inst/examples/pglmm-fit.R
#' @examples
#' # test of the phylogenetic term 1|sp__ (the second random term)
#' names(fit$ss)
#' pglmm_profile_LRT(fit, re.number = 2)
#' @export
#'
pglmm_profile_LRT <- function(x, re.number, cpp = TRUE) {
  if (pglmm_is_bayes(x)) phyr_abort("pglmm_profile_LRT only works with models fitted with `bayes = FALSE`")
  n.re <- sum(names(x$ss) != "residual")
  if (missing(re.number) || !is.numeric(re.number) || !length(re.number) || anyNA(re.number) ||
      any(!re.number %in% seq_len(n.re)) || anyDuplicated(re.number)) {
    phyr_abort("re.number must give the random term(s) to test, as different positions in x$ss (1 to ", n.re,
               ", without the residual): ", paste0(seq_len(n.re), " = ", names(x$ss)[seq_len(n.re)],
                                                    collapse = ", "), ".")
  }
  n <- dim(x$X)[1]
  p <- dim(x$X)[2]
  par.values <- x$ss
  par.values[re.number] <- 0
  n.df <- length(re.number)
  # the correlations with an intercept or slope whose variance is tested
  n.cor <- sum(vapply(pglmm_cor_pairs(x), function(pair) any(pair %in% names(x$ss)[re.number]), TRUE))

  # sparse gaussian and Laplace fits: the profile likelihood, with the other
  # parameters optimized with the variances re.number at zero (as
  # confint.communityPGLMM())
  prof <- if (!is.null(x$sparse) && !pglmm_is_pql(x)) pglmm_cor_profiled(x, names(x$ss)[re.number])
  if (!is.null(prof)) {
    k <- names(x$ss)[re.number]
    if (anyNA(k) || "residual" %in% k) {
      phyr_abort("re.number must give random terms (positions in x$ss, without the residual).")
    }
    lldiff <- prof$ll0 - prof$prof(k, prof$zero[k])
    # (the model without the terms cannot be better: not a p-value of 1)
    if (!prof$consistent || !is.finite(lldiff) || lldiff < -0.01) {
      phyr_warn("The likelihood ratio test is not available: ", if (prof$consistent && is.finite(lldiff)) {
        paste0("the log-likelihood of the model without the terms is larger than that of the fit by ", signif(-lldiff, 2),
               ", so that the fit is not at the optimum.")
      } else {
        "the likelihood could not be computed accurately again at the estimates."
      })
      lldiff <- NA_real_
    }
    return(pglmm_lrt_result(lldiff, n.df, "profile", n.cor))
  }
  # the other fits: the test is conditional on the estimates of the other
  # parameters, which are not estimated again; with other random terms that
  # could take up the variance of the terms tested, the statistic is too large
  # (the residual variance of gaussian models is profiled out)
  if (n.re > n.df) {
    phyr_warn("The likelihood ratio test of this fit is conditional on the estimates of the other ",
              "variances (they are not estimated again), and is anticonservative with several ",
              "random terms: compare the models fitted with and without the term(s) with anova(), ",
              "or use pglmm_boot_LRT(); with sparse = TRUE (gaussian models) or method = ",
              "\"Laplace\", the test re-estimates the other parameters.")
  }

  if (pglmm_is_laplace(x)) {
    # Laplace approximation of the log-likelihood with the variances of the
    # terms re.number set to zero, the other parameters unchanged (for REML,
    # the fixed effects are integrated out)
    return(pglmm_lrt_result(pglmm_laplace_logLik_at(x, x$ss) - pglmm_laplace_logLik_at(x, par.values),
                            n.df, "conditional"))
  }
  if (!is.null(x$sparse)) {
    setup <- pglmm_likelihood_setup(x)
    if (x$family == "gaussian") {
      n.terms <- length(x$sparse$theta)
      LR <- pglmm_sparse_LL(par.values[seq_len(n.terms)], setup, x$REML) -
        pglmm_sparse_LL(x$ss[seq_len(n.terms)], setup, x$REML)
    } else {
      XH <- cbind(x$X, as.vector(x$H))
      LR <- pglmm_sparse_glmm_LL(par.values, setup, x$sparse$w, XH, x$REML, x$sparse$has.obs) -
        pglmm_sparse_glmm_LL(x$ss, setup, x$sparse$w, XH, x$REML, x$sparse$has.obs)
    }
    return(pglmm_lrt_result(LR, n.df, "conditional"))
  }

  # models with nested terms only can have an St with no rows (as for cpp)
  St <- x$St
  Zt <- x$Zt
  if (!is.null(St) && nrow(St) == 0) St <- Zt <- NULL
  St.cpp <- if (is.null(St)) as(matrix(0, 0, 0), "sparseMatrix") else St
  Zt.cpp <- if (is.null(Zt)) as(matrix(0, 0, 0), "sparseMatrix") else Zt
  if (x$family == "gaussian") {
    Y <- x$Y - pglmm_offset(x) # (the model is fitted to y - offset)
    LL <- pglmm_gaussian_LL_calc(
      par = x$ss, X = x$X, Y = Y, Zt = Zt,
      St = St, nested = x$nested, REML = x$REML, verbose = FALSE, optim_ll = TRUE
    )
  } else {
    if (cpp) {
      LL <- pglmm_LL_cpp(
        par = x$ss, H = x$H, X = x$X, Zt = Zt.cpp,
        St = St.cpp, mu = x$mu, nested = x$nested, REML = x$REML, verbose = FALSE,
        family = x$family, totalSize = x$size
      )
    } else {
      LL <- pglmm.LL(
        par = x$ss, H = x$H, X = x$X, Zt = Zt,
        St = St, mu = x$mu, nested = x$nested, REML = x$REML, verbose = FALSE,
        family = x$family, size = x$size
      )
    }
  }

  if (x$REML) {
    log.lik <- -0.5 * (n - p) * log(2 * pi) - LL
  } else {
    log.lik <- -0.5 * n * log(2 * pi) - LL
  }

  if (x$family == "gaussian") {
    LL0 <- pglmm_gaussian_LL_calc(
      par = par.values, X = x$X, Y = Y, Zt = Zt,
      St = St, nested = x$nested, REML = x$REML, verbose = FALSE, optim_ll = TRUE
    )
  } else {
    if (cpp) {
      LL0 <- pglmm_LL_cpp(
        par = par.values, H = x$H, X = x$X, Zt = Zt.cpp, St = St.cpp,
        mu = x$mu, nested = x$nested, REML = x$REML, verbose = FALSE,
        family = x$family, totalSize = x$size
      )
    } else {
      LL0 <- pglmm.LL(
        par = par.values, H = x$H, X = x$X, Zt = Zt, St = St,
        mu = x$mu, nested = x$nested, REML = x$REML, verbose = FALSE,
        family = x$family, size = x$size
      )
    }
  }

  if (x$REML) {
    logLik0 <- -0.5 * (n - p) * log(2 * pi) - LL0
  } else {
    logLik0 <- -0.5 * n * log(2 * pi) - LL0
  }

  pglmm_lrt_result(log.lik - logLik0, n.df, "conditional")
}

# The result of pglmm_profile_LRT() for the difference of the log-likelihoods
# of the model and of the model with n.df variances at zero: the statistic LR =
# 2 * difference, and its p-value from the mixture of chi-square distributions
# with 0 to n.df degrees of freedom, with binomial(n.df, 1/2) weights (the
# variances are on the boundary of their range; for n.df = 1, half the p-value of
# the chi-square test with one degree of freedom). A statistic of (about) 0
# gives a p-value of 1.
# (with n.cor correlations that are not defined with these variances at zero,
# n.cor more degrees of freedom in each part of the mixture: for one random
# slope and its correlation, the mixture of 1 and 2 degrees of freedom of Stram
# and Lee 1994)
pglmm_lrt_result <- function(lldiff, n.df, method, n.cor = 0) {
  LR <- max(2 * lldiff, 0)
  Pr <- if (is.na(LR)) {
    NA_real_
  } else if (LR < 1e-8) {
    1
  } else {
    k <- (if (n.cor) 0 else 1):n.df
    sum(stats::dbinom(k, n.df, 0.5) * stats::pchisq(LR, df = k + n.cor, lower.tail = FALSE))
  }
  list(LR = LR, df = n.df + n.cor, Pr = Pr, method = method)
}

#' Parametric bootstrap likelihood ratio test of nested models
#'
#' Compares two nested models fitted by [pglmm()] (or [pglmm_compare()]) with a
#' parametric bootstrap of their likelihood ratio, as
#' `pbkrtest::PBmodcomp()` does for lme4 models: `nsim` responses are simulated
#' from the smaller model (with new values of its random effects, see
#' [simulate.communityPGLMM()] with `re.form = NA`), both models are refitted
#' to each of them, and the p-value is the proportion of the simulated
#' likelihood ratio statistics that are at least as large as the observed one,
#' \eqn{(1 + \#\{LR_{sim} \ge LR_{obs}\}) / (n_{sim} + 1)}{(1 + #(LR_sim >= LR_obs)) / (nsim + 1)}.
#'
#' The chi-square test of [anova()] relies on the asymptotic distribution of the
#' likelihood ratio, which can be far from it with few levels of the random
#' terms or, in phylogenetic models, few effectively independent species. In
#' simulations of binary data with phylogenetic signal (100 species, 15
#' sites), the Wald test of a fixed effect rejected a true null hypothesis in
#' 8.6% to 9.8% of data sets and the chi-square likelihood ratio test in 10.6%
#' to 11.2% (500 data sets), instead of 5%; the bootstrap test (199
#' simulations) rejected it in 4% of 100 data sets. It
#' also gives a valid test of a variance at the boundary (zero), where the
#' chi-square test is conservative.
#'
#' As with [anova()], models fitted with `REML = TRUE` that differ in their
#' fixed effects are refitted by maximum likelihood first. The models must
#' have been fitted with `bayes = FALSE` (and the families other than gaussian
#' with `method = "Laplace"`, the default) to the same data (the same
#' observations, response, numbers of trials, weights and sampling variances), and from a call
#' that can be evaluated again (their data in the environment of their
#' formula, as for [update()]). Simulations ignore the prior weights that
#' multiply the log-likelihood (of the poisson, negative binomial, Gamma, beta
#' and zero-inflated poisson and negative binomial families; the weights of the
#' binomial families are numbers of trials, which are kept), as
#' [simulate.communityPGLMM()]. The test is not available yet for models with
#' repulsion fitted with `sparse = TRUE` or `method = "Laplace"`, whose random
#' effects cannot be simulated anew.
#'
#' The models must be nested: the smaller one is the larger one with some
#' parameters fixed. This is checked for the fixed effects (and offsets) only; it is
#' up to you for the random terms.
#'
#' The refits whose optimizer did not converge are fitted again from other starting
#' values, with more iterations. Those that still did not converge count as failed, and
#' are left out of the p-value.
#'
#' @param full,reduced Two nested models (in either order), fitted by [pglmm()]
#'   or [pglmm_compare()] to the same data.
#' @param nsim Number of simulated data sets.
#' @param seed Optional seed of the random number generator, for reproducible
#'   p-values.
#' @param ncores Number of cores to refit the models with: forked processes on
#'   Linux, R sessions started for the call on macOS and Windows. With one
#'   core, a plan of the future package is used if one is set (e.g.
#'   `future::plan("multisession")`, with future.apply installed). The default
#'   is `getOption("phyr.ncores", 1)`. The p-values are the same.
#' @return An object of class `pglmm_boot_LRT`, a list with the observed
#'   likelihood ratio statistic (`stat`), its degrees of freedom (`df`), the
#'   p-values of the chi-square test (`p.chisq`) and of the bootstrap
#'   (`p.boot`), the simulated statistics (`stat.sim`), and the number of
#'   simulated data sets for which a model could not be fitted, or did not
#'   converge (`n.failed`, left out of the p-value, whose denominator is
#'   `nsim - n.failed + 1`), and of those that needed a second fit of a model
#'   (`n.retried`, which includes the failed ones).
#' @seealso [anova.communityPGLMM()], [pglmm_profile_LRT()]
#' @export
#' @examples
#' \donttest{
#' # a test of a fixed effect with binary data (few simulations, for speed)
#' set.seed(1)
#' phy <- ape::rcoal(30)
#' d <- expand.grid(sp = phy$tip.label, site = paste0("s", 1:6), stringsAsFactors = FALSE)
#' d$x <- rnorm(nrow(d))
#' d$pa <- rbinom(nrow(d), 1, 0.4)
#' m1 <- pglmm(pa ~ x + (1 | sp__) + (1 | site), data = d, family = "binomial",
#'             cov_ranef = list(sp = phy), REML = FALSE)
#' m0 <- pglmm(pa ~ 1 + (1 | sp__) + (1 | site), data = d, family = "binomial",
#'             cov_ranef = list(sp = phy), REML = FALSE)
#' pglmm_boot_LRT(m1, m0, nsim = 20, seed = 2)
#' }
pglmm_boot_LRT <- function(full, reduced, nsim = 500, seed = NULL, ncores = getOption("phyr.ncores", 1L)) {
  mods <- list(full, reduced)
  for (m in mods) {
    if (!inherits(m, "communityPGLMM")) phyr_abort("full and reduced must be models fitted by pglmm().")
    if (pglmm_is_bayes(m)) phyr_abort("pglmm_boot_LRT() needs models fitted with bayes = FALSE.")
  }
  # (before the refits by maximum likelihood, which can be long)
  pglmm_check_same_data(mods)
  # the observed statistic, as anova() (with the refits by maximum likelihood,
  # done once)
  mods <- pglmm_ml_models(mods)
  tab <- suppressMessages(anova(mods[[1]], mods[[2]]))
  if (is.na(tab$Df[2]) || tab$Df[2] <= 0) {
    phyr_abort("The models must be nested, with more parameters in one of them.")
  }
  npar <- vapply(mods, function(m) attr(pglmm_logLik(m), "df"), 1)
  small <- mods[[which.min(npar)]]
  big <- mods[[which.max(npar)]]
  pglmm_check_nested_fixed(small, big)
  stat <- max(tab$Chisq[2], 0)

  # the data of the refits, and the rows used for the fit, which receive the
  # simulated responses: the data of the fits (their rows, with the variables
  # of both models; see pglmm_refit()), or with random.effects lists, the
  # data of the call (all rows, also those dropped for missing values)
  call.small <- small$call
  if (is.null(call.small)) phyr_abort("The models have no call (fitted with an earlier version of phyr): refit them.")
  if (pglmm_refit_stored(small) && pglmm_refit_stored(big)) {
    data.big <- big$data
    i <- match(rownames(data.big), rownames(small$data))
    if (anyNA(i) || nrow(small$data) != nrow(data.big)) {
      phyr_abort("The rows used to fit the models cannot be found in their data.")
    }
    for (v in setdiff(names(small$data), names(data.big))) data.big[[v]] <- small$data[[v]][i]
  } else {
    env <- environment(formula(small))
    if (is.null(env)) env <- parent.frame()
    data.big <- as.data.frame(eval(call.small$data, env))
  }
  rows <- match(rownames(small$data), rownames(data.big))
  if (anyNA(rows) || nrow(small$X) != length(rows)) {
    phyr_abort("The rows used to fit the models cannot be found in their data.")
  }
  binom <- pglmm_trials_family(small$family)
  size <- if (binom) rep_len(pglmm_binomial_size(small), length(rows)) else NULL
  # (the two models can have the same data in different forms)
  has.proportions <- pglmm_has_proportions

  if (!is.null(seed)) set.seed(seed)
  # (the rows of the fit, also with na.action = na.exclude)
  Y <- as.matrix(suppressWarnings(simulate.communityPGLMM(pglmm_na_strip(small), nsim = nsim,
                                                          re.form = NA)))
  # numbers of successes (simulate() gives proportions for binomial data
  # with weights)
  if (has.proportions(small)) Y <- round(Y * size)
  # Refits that reuse the setup of the models (pglmm_refitter()), when both
  # support them and are fitted to the same rows; otherwise (or with the
  # option phyr.fast_refit = FALSE) the models are refitted from their calls
  fast <- FALSE
  map <- match(rownames(big$data), rownames(small$data))
  if (isTRUE(getOption("phyr.fast_refit", TRUE)) && !anyNA(map) &&
      length(map) == nrow(small$X) && length(map) == nrow(big$X) && nrow(Y) == length(map)) {
    rf.small <- pglmm_refitter(small, status = TRUE)
    rf.big <- if (!is.null(rf.small)) pglmm_refitter(big, status = TRUE)
    fast <- !is.null(rf.big)
  }
  # refit(retry): a function of the simulated data set k that refits a model;
  # with retry = TRUE, from the estimates of the fitted model, with more iterations
  if (fast) {
    refit_small <- function(retry) {
      refitter <- if (retry) pglmm_refitter(small, start = "fit", status = TRUE, more = TRUE) else rf.small
      function(k) refitter(Y[, k])
    }
    refit_big <- function(retry) {
      refitter <- if (retry) pglmm_refitter(big, start = "fit", status = TRUE, more = TRUE) else rf.big
      function(k) refitter(Y[map, k])
    }
  } else {
    refit_call <- function(model) function(retry) function(k) {
      data.sim <- data.big
      # (the weights of the other model are not those of this one)
      if (binom && !has.proportions(model)) data.sim$.pglmm_weights <- NULL
      y <- rep(NA_real_, nrow(data.sim))
      y[rows] <- if (has.proportions(model)) Y[, k] / size else Y[, k]
      data.sim$.pglmm_ysim <- y
      if (binom) {
        data.sim$.pglmm_size <- NA_real_
        data.sim$.pglmm_size[rows] <- size
      }
      call.args <- list(model, formula = pglmm_sim_formula(model, size), data = data.sim)
      if (retry) {
        call.args$maxit <- pglmm_more_iterations(pglmm_call_maxit(model))
        call.args["s2.init"] <- list(0.1)
      }
      fit <- do.call(pglmm_refit, call.args)
      pglmm_refit_status(as.numeric(fit$logLik), fit$convcode)
    }
    refit_small <- refit_call(small)
    refit_big <- refit_call(big)
  }
  one <- function(k) {
    tryCatch(suppressWarnings({
      fit.small <- pglmm_refit_checked(refit_small, k)
      # (a larger model with a lower likelihood is at a local optimum)
      fit.big <- pglmm_refit_checked(refit_big, k, at.least = fit.small$logLik - 0.01)
      c(max(2 * (fit.big$logLik - fit.small$logLik), 0), isTRUE(fit.small$retried) || isTRUE(fit.big$retried))
    }), error = function(e) conditionMessage(e))
  }
  # (the statistics and whether a model was fitted again, or the messages of
  # the errors of the refits; the
  # simulated responses are drawn above, so that the jobs draw no random
  # numbers)
  res <- phyr_lapply(seq_len(nsim), one, ncores = ncores)
  # (an object of class try-error for a failed job)
  failed <- !vapply(res, function(z) is.numeric(z) && length(z) == 2, TRUE)
  stat.sim <- rep(NA_real_, nsim)
  stat.sim[!failed] <- vapply(res[!failed], `[`, 0, 1)
  errs <- unique(vapply(res[failed], function(z) paste(as.character(z), collapse = " "), ""))
  first.err <- if (length(errs)) paste0(" The first error: ", trimws(errs[1]))
  # statistics of (about) 0, with differences of the log-likelihoods within
  # the tolerance of the optimizers, are 0: otherwise an observed statistic of
  # 1e-9 is compared with simulated ones of -1e-9 to 1e-9 (made 0)
  stat.sim[!is.na(stat.sim) & stat.sim < 1e-6] <- 0
  if (stat < 1e-6) stat <- 0
  ok <- !is.na(stat.sim)
  if (!any(ok)) phyr_abort("The models could not be fitted to any simulated data set.", first.err)
  if (mean(!ok) > 0.05) {
    phyr_warn("The models could not be fitted (or did not converge) for ", sum(!ok), " of the ", nsim, " simulated data ",
              "sets (e.g. binary responses that are all 0 or all 1); they are left out of the ",
              "p-value.", first.err)
  }
  out <- list(
    stat = stat, df = tab$Df[2], p.chisq = tab[["Pr(>Chisq)"]][2],
    p.boot = (1 + sum(stat.sim[ok] >= stat)) / (sum(ok) + 1),
    nsim = nsim, n.failed = sum(!ok),
    # (those that failed were fitted twice too)
    n.retried = sum(failed) + sum(vapply(res[!failed], `[`, 0, 2)), stat.sim = stat.sim,
    # (with the ziformula of the models that have one)
    formulas = vapply(list(reduced = small, full = big), function(m) {
      paste0(deparse1(formula(m)), if (!is.null(m$ziformula)) paste0(", zi ", deparse1(m$ziformula)))
    }, "")
  )
  class(out) <- "pglmm_boot_LRT"
  out
}

# The result of a refit: the log-likelihood, the convergence code (0:
# converged) and the message of the optimizer
pglmm_refit_status <- function(logLik, convcode, message = NULL) {
  # (a failed evaluation is not a maximum, whatever the code)
  if (!is.finite(logLik)) convcode <- 1
  list(logLik = logLik, convcode = if (is.null(convcode) || is.na(convcode)) 0 else convcode,
       message = message)
}

# One refit of pglmm_boot_LRT() to the simulated data set k. If it did not
# converge, or its log-likelihood is lower than at.least, the model is fitted again from
# other starting values, with more iterations (refit(TRUE)), and the best fit is
# kept. Two fits from different starting values that end at the same
# log-likelihood are at the maximum, also if the optimizer reports e.g. a false
# convergence; otherwise, an error if the best fit did not converge. (A
# variance estimated at zero is a valid fit.) An error as well if the best fit is still
# below at.least.
pglmm_refit_checked <- function(refit, k, at.least = -Inf) {
  first <- refit(FALSE)(k)
  ok <- first$convcode == 0
  if (ok && first$logLik >= at.least) return(first)
  second <- tryCatch(refit(TRUE)(k), error = function(e) pglmm_refit_status(-Inf, 1, conditionMessage(e)))
  usable <- is.finite(c(first$logLik, second$logLik))
  best <- if (usable[2] && (!usable[1] || second$logLik > first$logLik)) second else first
  best$retried <- TRUE
  same <- all(usable) && abs(first$logLik - second$logLik) < 1e-4
  if (best$convcode != 0 && !same) {
    phyr_abort("the optimizer did not converge",
               if (length(best$message)) paste0(" (", paste(best$message, collapse = " "), ")"), ".")
  }
  if (best$logLik < at.least) {
    phyr_abort("the larger model stopped at a local optimum, with a lower log-likelihood than the reduced one.")
  }
  best
}

# The settings of the refits that did not converge: more iterations
pglmm_more_iterations <- function(maxit) max(10 * maxit, 1000)

# maxit of the call of a model (given in ..., which has priority over that of
# control = pglmm_control())
pglmm_call_maxit <- function(object) {
  env <- environment(formula(object))
  if (is.null(env)) env <- parent.frame()
  maxit <- if (!is.null(object$call$maxit)) object$call$maxit else object$call$control
  maxit <- eval(maxit, env)
  if (is.list(maxit)) maxit <- maxit[["maxit"]] # (not maxit.pql)
  if (is.null(maxit)) pglmm_control()$maxit else maxit
}

# The fixed effects of the smaller of two nested models must be combinations
# of those of the larger one (with the difference of the offsets: a reduced model
# with offset(x) has a slope of x fixed to 1)
pglmm_check_nested_fixed <- function(small, big) {
  n <- nrow(big$X)
  target <- cbind(small$X, rep_len(pglmm_offset(small) - pglmm_offset(big), n))
  size <- sqrt(colSums(target^2))
  left <- sqrt(colSums(as.matrix(qr.resid(qr(big$X), target))^2))
  if (any(left > 1e-6 * size)) {
    phyr_abort("The models are not nested: the fixed effects (or the offset) of ", deparse1(formula(small)),
               " are not a special case of those of ", deparse1(formula(big)), ".")
  }
  pglmm_check_nested_zi(small, big)
}

# The same for the model of the zero inflation (constant without a ziformula)
pglmm_check_nested_zi <- function(small, big) {
  if (!pglmm_is_zi(small) || !pglmm_is_zi(big)) return(invisible(NULL))
  design <- function(m) {
    d <- as.data.frame(m$data)
    keep <- pglmm_kept_rows(m)
    if (!is.null(keep) && nrow(d) != nrow(m$X)) d <- d[keep, , drop = FALSE]
    zi <- pglmm_zi_X(m, d)
    list(X = zi$X, offset = rep_len(zi$offset, nrow(d)))
  }
  a <- design(small)
  b <- design(big)
  target <- cbind(a$X, a$offset - b$offset)
  size <- sqrt(colSums(target^2))
  left <- sqrt(colSums(as.matrix(qr.resid(qr(b$X), target))^2))
  if (any(left > 1e-6 * size)) {
    zi <- function(m) if (is.null(m$ziformula)) "~1" else deparse1(m$ziformula)
    phyr_abort("The models are not nested: the model of the zero inflation (ziformula) ", zi(small),
               " is not a special case of ", zi(big), ".")
  }
  invisible(NULL)
}

# Whether the response of a (binomial) model is a proportion, with the numbers of
# trials as weights
pglmm_has_proportions <- function(object) pglmm_trials_family(object$family) && !is.null(object$prior.weights)

# The formula of a model with its response replaced by a simulated one (.pglmm_ysim), in the form of
# the model: successes and failures for binomial data with trials (size, .pglmm_size), proportions with
# weights
pglmm_sim_formula <- function(object, size) {
  f <- formula(object)
  f[[2]] <- if (pglmm_trials_family(object$family) && !pglmm_has_proportions(object) && any(size != 1)) {
    quote(cbind(.pglmm_ysim, .pglmm_size - .pglmm_ysim))
  } else {
    quote(.pglmm_ysim)
  }
  f
}

#' @export
print.pglmm_boot_LRT <- function(x, digits = 4, ...) {
  cat("Parametric bootstrap likelihood ratio test\n")
  cat("  reduced:", x$formulas[["reduced"]], "\n")
  cat("  full:   ", x$formulas[["full"]], "\n\n")
  tab <- data.frame(stat = x$stat, df = x$df, p.value = c(x$p.chisq, x$p.boot),
                    row.names = c("Chi-square", "Bootstrap"))
  tab$df[2] <- NA
  print(format(tab, digits = digits), quote = FALSE)
  cat("\n", x$nsim - x$n.failed, " simulated data sets",
      if (x$n.failed) paste0(" (", x$n.failed, " failed fits left out)"), "\n", sep = "")
  retried <- if (is.null(x$n.retried)) 0 else x$n.retried - x$n.failed
  if (retried > 0) cat(" ", retried, "of them needed a second fit of a model\n")
  invisible(x)
}

#' Confidence intervals for the parameters of a fitted pglmm
#'
#' Confidence intervals for the fixed effects and the variances of the random
#' terms of a model fitted by [pglmm()] or [pglmm_compare()].
#'
#' For the fixed effects, the intervals are Wald intervals, from the estimates
#' and their standard errors (`B` and `B.se` of the fitted model).
#'
#' For the variances of the random terms (and the residual variance of gaussian
#' models), the intervals are profile likelihood intervals: the values of a
#' variance where the (restricted, for `REML = TRUE`) log-likelihood maximized
#' over the other parameters is `qchisq(level, 1) / 2` below its maximum, as
#' `confint(method = "profile")` of lme4 and glmmTMB. They are not symmetric,
#' and include zero when the data are consistent with no variance for a term
#' (Wald intervals of variances are not reliable there). They show how well the
#' data separate the variances of paired terms, such as a phylogenetic term
#' `(1 | sp__)` and its non-phylogenetic partner `(1 | sp)`: when the two are
#' hard to separate, both intervals are wide. Each limit needs several fits of
#' the model with the variance fixed, so for large models, use `parm` to choose
#' the variances of interest. They are available for models fitted with
#' `bayes = FALSE` and either `sparse = TRUE` (gaussian models; the default
#' when the model has phylogenies) or `method = "Laplace"` (the default for the
#' other families). Penalized quasi-likelihood (`method = "PQL"`)
#' has no likelihood to profile, and models fitted with `sparse = FALSE` keep
#' no sparse factorization; their variances get `NA`. The variances of terms
#' with a covariance matrix (e.g. a phylogeny) are on the scale of the
#' standardized matrix, as `s2r` and `s2n` of the fitted model (with
#' `standardize_cov = "det"` or `"none"`, multiply them by `scale_factors` to
#' compare them with other terms; see [VarCorr()]). The dispersion parameters
#' of the families (`theta`, `shape`, `phi` and `zi` of the fitted model) are
#' estimated again at each point of the profiles, but get no intervals here,
#' except the coefficients of zero inflation of zero-inflated models fitted
#' with `bayes = FALSE` (those of `ziformula`, or the intercept `logit(zi)` of a
#' constant zi): Wald intervals on the logit scale, in rows named
#' `"zi~(Intercept)"`, ... (as `glmmTMB`). With `bayes = TRUE`, the coefficients of a
#' `ziformula` with covariates have credible intervals.
#'
#' The correlations of random intercepts and slopes, `(1 + x | sp)`, have profile
#' likelihood intervals too, in rows named `"1+x|sp:cor"`. A limit is `NA` when it could not be found.
#'
#' For models fitted with `bayes = TRUE`, the intervals are equal-tailed
#' credible intervals: for `level = 0.95`, those reported by INLA (`B.ci`,
#' `s2r.ci`, `s2n.ci` and `s2resid.ci`); for other levels, the quantiles of
#' the posterior marginals of the fixed effects and of the precisions of INLA.
#' The lower limits of variances are always above zero, and too high for variances that
#' the data hardly identify: they do not show that a term is needed (see ?`pglmm-bayes`).
#'
#' @param object A model fitted by [pglmm()] or [pglmm_compare()].
#' @param parm The parameters: names (the names of the fixed effects, and of
#'   the random terms as in [VarCorr()], e.g. `"1|sp__"`, and `"residual"`)
#'   or positions in the rows of the result; `"fixed"` for all the fixed
#'   effects, `"random"` for all the variances, `"zi"` for the coefficients of
#'   zero inflation. Default: all.
#' @param level The confidence level.
#' @param ncores Number of cores to compute the limits of the profile intervals
#'   with: forked processes on Linux, R sessions started for the call on macOS
#'   and Windows. With one core, a plan of the future package is used if one is
#'   set (e.g. `future::plan("multisession")`, with future.apply installed). The
#'   default is `getOption("phyr.ncores", 1)`. The intervals are the same.
#' @param ... Ignored.
#' @return A matrix with one row for each parameter (fixed effects, then the
#'   variances of the random terms, then the coefficients of zero inflation)
#'   and two columns, the lower and upper limits.
#' @seealso [VarCorr()], [pglmm_profile_LRT()].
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
#' confint(fit)
#' @importFrom stats confint
#' @method confint communityPGLMM
#' @export
confint.communityPGLMM <- function(object, parm, level = 0.95, ncores = getOption("phyr.ncores", 1L), ...) {
  if (!is.null(list(...)$method)) {
    phyr_warn("method is not used: the intervals are Wald intervals for the fixed effects (and ",
              "the coefficients of zero inflation) and profile intervals for the variances (see ",
              "?confint.communityPGLMM).")
  }
  if (!is.numeric(level) || length(level) != 1 || level <= 0 || level >= 1) {
    phyr_abort("level must be a number between 0 and 1.")
  }
  fixed.names <- rownames(object$B)
  if (is.null(fixed.names)) fixed.names <- colnames(object$X)
  B <- setNames(as.vector(object$B), fixed.names)
  var.corr <- VarCorr(object)
  vnames <- rownames(var.corr)
  # the coefficients of zero inflation
  zi.coefs <- pglmm_zi_coefs(object)
  if (!is.null(zi.coefs)) names(zi.coefs$coef) <- paste0("zi~", names(zi.coefs$coef))
  znames <- names(zi.coefs$coef)
  # the ranges of spatial terms (profile intervals)
  rnames <- pglmm_field_range_names(object)
  all.parameters <- c(names(B), vnames, rnames, znames)
  # (rows: positions in all, since a fixed effect can have the name of a variance,
  # e.g. a covariate named residual: both are returned then)
  kind <- rep(c("fixed", "random", "zi"), c(length(B), length(vnames) + length(rnames), length(znames)))
  if (missing(parm)) {
    rows <- seq_along(all.parameters)
  } else if (is.numeric(parm)) {
    if (any(parm < 1 | parm > length(all.parameters))) phyr_abort("parm must be between 1 and ", length(all.parameters), ".")
    rows <- unique(as.integer(parm))
  } else {
    bad <- setdiff(parm, c(all.parameters, "fixed", "random", "zi"))
    if (length(bad)) {
      phyr_abort("Unknown parameters: ", paste(bad, collapse = ", "), ". Use one of: ",
                 paste(all.parameters, collapse = ", "), ".")
    }
    rows <- unique(unlist(lapply(parm, function(z) which(if (z %in% c("fixed", "random", "zi")) kind == z else all.parameters == z))))
  }
  parm <- all.parameters[rows]
  kind <- kind[rows]
  alpha <- (1 - level) / 2
  pct <- paste(format(100 * c(alpha, 1 - alpha), trim = TRUE, scientific = FALSE, digits = 3), "%")
  out <- matrix(NA_real_, length(parm), 2, dimnames = list(parm, pct))

  if (pglmm_is_bayes(object)) {
    ci <- if (abs(level - 0.95) > 1e-8) {
      pglmm_bayes_ci(object, names(B), c(vnames, rnames), alpha)
    } else {
      rbind(as.matrix(object$B.ci), as.matrix(var.corr[, c("lower.CI", "upper.CI")]),
            if (length(rnames)) as.matrix(object$spatial$ci[rnames, , drop = FALSE]))
    }
    if (length(znames)) {
      ci <- rbind(ci, if (abs(level - 0.95) > 1e-8) {
        pglmm_bayes_zi_ci(object$inla.model, object$zi.scaling, alpha)
      } else {
        as.matrix(object$zi.coef.ci)
      })
    }
    rownames(ci) <- all.parameters
    out[] <- ci[rows, , drop = FALSE]
    return(out)
  }

  parm.fixed <- parm[kind == "fixed"]
  if (length(parm.fixed)) {
    se <- setNames(as.vector(object$B.se), names(B))
    z <- qnorm(1 - alpha)
    out[kind == "fixed", ] <- cbind(B[parm.fixed] - z * se[parm.fixed], B[parm.fixed] + z * se[parm.fixed])
  }
  parm.zi <- parm[kind == "zi"]
  if (length(parm.zi)) {
    se <- setNames(sqrt(diag(zi.coefs$cov)), znames)
    z <- qnorm(1 - alpha)
    out[kind == "zi", ] <- cbind(zi.coefs$coef[parm.zi] - z * se[parm.zi], zi.coefs$coef[parm.zi] + z * se[parm.zi])
  }
  parm.var <- parm[kind == "random"]
  if (!length(parm.var)) return(out)
  # (one for all the parameters, except with correlated slopes of covariates far from zero, see
  # pglmm_cor_profiled())
  which.prof <- vapply(parm.var, function(k) pglmm_cor_profile_key(object, k), "")
  profs <- lapply(which(!duplicated(which.prof)), function(i) pglmm_cor_profiled(object, parm.var[i]))
  which.prof <- match(which.prof, unique(which.prof))
  if (is.null(profs[[1]])) {
    phyr_inform("Profile intervals of the variances are only available for models fitted with ",
                "bayes = FALSE and sparse = TRUE (gaussian) or method = \"Laplace\"; ",
                "they are NA here.")
    return(out)
  }
  cut.off <- qchisq(level, 1) / 2
  # the limits are independent: computed in parallel with ncores (or a plan of
  # the future package; see phyr_lapply()), each with the largest increase of
  # the log-likelihood found by its profile
  jobs <- expand.grid(dir = c(-1, 1), k = parm.var, stringsAsFactors = FALSE)
  bad <- !vapply(profs, function(prof) prof$consistent, TRUE)
  if (any(bad)) {
    phyr_warn("The profile intervals of ", paste(parm.var[bad[which.prof]], collapse = ", "), " are not available: the likelihood ",
              "could not be computed accurately again at the estimates.")
  }
  for (prof in profs[!bad]) prof$curvature()
  # (the parameters of the fields: their profiles stop at their bounds, on the
  # scale s of pglmm_field_profile_info())
  field.info <- if (length(rnames)) pglmm_field_profile_info(object)
  res <- phyr_lapply(seq_len(nrow(jobs)), function(i) {
    # (each limit from the state at the fit, not from the last point of the
    # previous one: the same limits however they are run)
    prof <- profs[[which.prof[match(jobs$k[i], parm.var)]]]
    if (!prof$consistent) return(c(NA_real_, 0))
    prof$reset()
    j <- match(jobs$k[i], field.info$names)
    bounds <- if (is.na(j)) c(0, Inf) else if (!is.null(prof$bounds)) prof$bounds else c(field.info$s.lower[j], field.info$s.upper[j])
    # (flip: the profile is that of the correlation of the slopes of -x)
    flip <- isTRUE(prof$flip)
    lim <- pglmm_profile_ci(prof, jobs$k[i], cut.off, if (flip) -jobs$dir[i] else jobs$dir[i], bounds)
    if (flip) lim <- 1 / lim
    if (jobs$k[i] %in% names(prof$unit)) lim <- lim * prof$unit[[jobs$k[i]]]
    c(lim, prof$env$better)
  }, ncores = ncores)
  res <- vapply(res, function(r) if (is.numeric(r) && length(r) == 2) r else c(NA_real_, 0), c(0, 0))
  # (the profiles of the parameters of the fields are on the scale of s^2,
  # as variances, with s = exp(k par): the range, or (1 + rho) / (1 - rho))
  lim <- res[1, ]
  is.field <- jobs$k %in% rnames
  if (any(is.field)) {
    what <- sub("^.*:", "", jobs$k[is.field])
    unit <- field.info$unit[match(jobs$k[is.field], field.info$names)]
    lim[is.field] <- pglmm_field_natural_of_s(what, sqrt(lim[is.field]), unit)
  }
  out[cbind(which(kind == "random")[match(jobs$k, parm.var)], ifelse(jobs$dir < 0, 1L, 2L))] <- lim
  better <- max(res[2, ])
  if (better > 1e-4) {
    phyr_warn("The profile found a log-likelihood larger than that of the fit by ",
              signif(better, 2), ": the fit may not be at the optimum.")
  }
  out
}

# The log-likelihood of a fit over all its parameters y, for the profiles of
# pglmm_profile_fun(), one function for each engine. They return the estimates
# par.hat, the scales of the parameters for the optimizer (par.scale), their
# bounds, the positions of the variances (then the squares of the ranges and
# correlations of spatial and temporal terms) in y (idx.var, named), the
# functions ll(y) and grad(y), and the environment last.eval with the last
# evaluation (state: that of the mode searches of the Laplace approximation).
# setup, fields: those of the fit, with the factorization; field.info:
# pglmm_field_profile_info(); v, scale.factors: the variances of the terms and
# their scale factors, by name.

# Laplace approximation (non-gaussian families)
pglmm_profile_ll_laplace <- function(object, setup, fields, field.info, v, scale.factors) {
  sparse.info <- object$sparse
  REML <- isTRUE(object$REML)
  prep <- pglmm_laplace_prep_fit(object, setup)
  lap <- prep$lap
  p <- lap$p
  tnames <- names(object$ss) # the terms in the order of the fit, then 1|obs
  n.terms <- length(tnames) - sparse.info$has.obs
  state <- pglmm_laplace_state(prep$B, lap)
  phi0 <- if (lap$has.disp) pglmm_phi_of(object, lap)
  # all parameters y: (b for ML), the variances in the order of tnames,
  # (phi), then the squares of the ranges of the spatial terms (as for
  # gaussian fits)
  range.names <- field.info$names
  range.hat <- field.info$s.hat
  par.hat <- c(if (!REML) prep$B, v[tnames], phi0, range.hat^2)
  idx.var.par <- (if (REML) 0 else p) + seq_along(tnames)
  idx.range <- length(par.hat) - length(range.names) + seq_along(range.names)
  par.scale <- c(if (!REML) prep$B.se, 1 / scale.factors[tnames], rep(1, lap$ndisp), range.hat^2)
  par.scale[!is.finite(par.scale) | par.scale <= 0] <- 1
  # (relative to the scales, as in the fit: the bounds depended on the units of the covariates)
  lower <- c(if (!REML) rep(-Inf, p), pglmm_var_lb * par.scale[idx.var.par],
             if (lap$has.disp) lap$disp.lower, field.info$s.lower^2)
  # (the parameters of the fields stay within the bounds of the fit)
  upper <- c(rep(Inf, length(lower) - length(range.names)), field.info$s.upper^2)
  last.eval <- new.env(parent = emptyenv())
  ll <- function(y) {
    last.eval$y <- y
    lap.y <- lap
    if (length(idx.range)) {
      last.eval$md <- NULL
      if (any(y[idx.range] <= 0)) return(-Inf)
      updated <- tryCatch(pglmm_laplace_fields(lap, fields, 0.5 * log(y[idx.range]) / field.info$k),
                          error = function(e) NULL)
      if (is.null(updated)) return(-Inf)
      lap.y <- updated$lap
      last.eval$fields <- updated$fields
      last.eval$lap <- lap.y
      y <- y[-idx.range]
    }
    par.values <- y
    par.values[idx.var.par] <- sqrt(pmax(y[idx.var.par], 0))
    pglmm_laplace_ll(par.values, lap.y, state, REML, fit.beta = REML, keep = last.eval) + (if (REML) prep$logdetA else 0)
  }
  grad <- function(y) {
    if (!identical(last.eval$y, y)) ll(y)
    out <- rep(NA_real_, length(y))
    if (is.null(last.eval$md)) return(out)
    lap.y <- if (length(idx.range)) last.eval$lap else lap
    grad.list <- tryCatch(pglmm_laplace_grad(last.eval$md, last.eval$ss, lap.y, REML, REML, phi = last.eval$phi,
                                             fields = if (length(idx.range)) last.eval$fields),
                   error = function(e) NULL)
    if (is.null(grad.list)) return(out)
    if (!REML) out[seq_len(p)] <- grad.list$beta
    term.idx <- seq_len(n.terms)
    out[idx.var.par[term.idx]] <- grad.list$theta / (2 * last.eval$ss[term.idx])
    if (sparse.info$has.obs) out[idx.var.par[n.terms + 1]] <- grad.list$s2
    if (lap$has.disp && !is.null(grad.list$phi)) {
      out[length(out) - length(idx.range) - lap$ndisp + seq_len(lap$ndisp)] <- grad.list$phi
    }
    # d / d s^2 = d / d par / (2 k s^2), s = exp(k par) (e.g. the range)
    if (length(idx.range)) out[idx.range] <- grad.list$field / (2 * field.info$k * y[idx.range])
    out[!is.finite(out)] <- NA
    out
  }
  idx.var <- setNames(c(idx.var.par, idx.range), c(tnames, range.names))
  list(par.hat = par.hat, par.scale = par.scale, lower = lower, upper = upper, idx.var = idx.var, ll = ll, grad = grad,
       last.eval = last.eval, state = state)
}

# Gaussian models
pglmm_profile_ll_gaussian <- function(object, setup, fields, field.info, v, scale.factors) {
  sparse.info <- object$sparse
  REML <- isTRUE(object$REML)
  n <- setup$n
  p <- setup$p
  tnames <- names(sparse.info$theta)
  n.terms <- length(tnames)
  s2.resid <- object$s2resid[[1]]
  # all parameters y: the variances of the terms (as s2r, s2n), then the
  # residual variance, then the squares of the ranges of the spatial terms
  # (whose profiles are then on the scale of the range, as those of the
  # variances on the scale of standard deviations)
  range.names <- field.info$names
  range.hat <- field.info$s.hat
  par.hat <- c(v[tnames], s2.resid, range.hat^2)
  # (relative to the residual variance, as in the fit: the likelihood ratios
  # and the intervals depended on the units of the response)
  par.scale <- c(s2.resid / scale.factors[tnames], s2.resid, range.hat^2)
  # (the residual variance: not below 1e-9 times the variance of the terms, where
  # the likelihood, which depends on their ratio, is lost in rounding errors)
  s2.lower <- max(1e-8 * s2.resid, min(s2.resid, 1e-9 * sum(v[tnames] * scale.factors[tnames])))
  lower <- c(pglmm_var_lb * par.scale[seq_len(n.terms)], s2.lower, field.info$s.lower^2)
  upper <- c(rep(Inf, n.terms + 1), field.info$s.upper^2)
  idx.range <- n.terms + 1 + seq_along(range.names)
  n.eff <- if (REML) n - p else n
  last.eval <- new.env(parent = emptyenv())
  ll <- function(y) {
    s2 <- y[n.terms + 1]
    last.eval$y <- y
    last.eval$ev <- NULL
    if (!(s2 > 0) || any(y[idx.range] <= 0)) return(-Inf)
    theta <- sqrt(pmax(y[seq_len(n.terms)], 0) / s2)
    setup.y <- setup
    if (length(idx.range)) {
      updated <- pglmm_field_update(setup, fields, 0.5 * log(y[idx.range]) / field.info$k)
      setup.y <- updated$setup
      last.eval$fields <- updated$fields
    }
    last.eval$setup <- setup.y
    # (CHOLMOD warns about matrices that are not positive definite, for
    # extreme values tried by the optimizer)
    evaluation <- tryCatch(suppressWarnings(pglmm_sparse_eval(theta, setup.y)), error = function(e) NULL)
    if (is.null(evaluation) || !is.finite(evaluation$rss)) return(-Inf)
    last.eval$ev <- evaluation
    last.eval$theta <- theta
    # (prior weights: log|V| = log|V*| - sum(log(w)), as in pglmm_sparse_LL_value())
    (if (is.null(setup$wconst)) 0 else setup$wconst) -
      0.5 * (n.eff * log(2 * pi * s2) + evaluation$logdetV + evaluation$rss / s2 +
               (if (REML) evaluation$logdetXiVX else 0))
  }
  # from the gradient over theta = sqrt(v / s2) (pglmm_sparse_LL_grad())
  grad <- function(y) {
    if (!identical(last.eval$y, y)) ll(y)
    out <- rep(NA_real_, length(y))
    if (is.null(last.eval$ev)) return(out)
    s2 <- y[n.terms + 1]
    theta.at <- last.eval$theta
    grad.theta <- tryCatch(-pglmm_sparse_LL_grad(theta.at, last.eval$setup, last.eval$ev, REML, s2 = s2),
                           error = function(e) NULL)
    if (is.null(grad.theta)) return(out)
    out[seq_len(n.terms)] <- grad.theta / (2 * theta.at * s2)
    out[n.terms + 1] <- -0.5 * (n.eff / s2 - last.eval$ev$rss / s2^2) - sum(grad.theta * theta.at) / (2 * s2)
    if (length(idx.range)) {
      # d / d s^2 = d / d par / (2 k s^2), s = exp(k par) (e.g. the range)
      grad.range <- tryCatch(-pglmm_field_LL_grad(last.eval$setup, last.eval$fields, last.eval$ev, REML, s2 = s2),
                             error = function(e) NULL)
      if (!is.null(grad.range)) out[idx.range] <- grad.range / (2 * field.info$k * y[idx.range])
    }
    out[!is.finite(out)] <- NA
    out
  }
  idx.var <- setNames(c(seq_len(n.terms), n.terms + 1, idx.range), c(tnames, "residual", range.names))
  list(par.hat = par.hat, par.scale = par.scale, lower = lower, upper = upper, idx.var = idx.var, ll = ll, grad = grad,
       last.eval = last.eval)
}

# Gaussian models with samp_var
pglmm_profile_ll_sampvar <- function(object, setup, v, scale.factors) {
  sparse.info <- object$sparse
  # known sampling variances (pglmm_engine_sparse_sv()): all
  # parameters y are the variances of the terms, then the residual variance
  # (if any), with the fixed effects profiled out (pglmm_sv_eval())
  REML <- isTRUE(object$REML)
  n <- setup$n
  p <- setup$p
  tnames <- names(sparse.info$theta)
  n.terms <- length(tnames)
  has.resid <- isTRUE(object$samp_var.resid)
  x.scaling <- pglmm_x_cond(object$X)
  Y <- as.numeric(object$Y) - pglmm_offset(object)
  yc <- if (!is.null(x.scaling$ones)) mean(Y) else 0
  XY <- cbind(object$X %*% x.scaling$A, Y - yc)
  w <- 1 / object$samp_var
  par.hat <- c(v[tnames], if (has.resid) object$s2resid[[1]])
  # (relative to the variance of the response, as in the fit)
  var.y <- stats::var(Y)
  if (!is.finite(var.y) || var.y <= 0) var.y <- 1
  par.scale <- c(var.y / scale.factors[tnames], if (has.resid) var.y)
  lower <- c(pglmm_var_lb * par.scale[seq_len(n.terms)], if (has.resid) 0)
  upper <- rep(Inf, length(lower))
  const <- -0.5 * (if (REML) n - p else n) * log(2 * pi) + (if (REML) x.scaling$logdetA else 0)
  last.eval <- new.env(parent = emptyenv())
  ll <- function(y) {
    last.eval$y <- y
    last.eval$ev <- NULL
    ss <- sqrt(pmax(y, 0))
    evaluation <- tryCatch(suppressWarnings(pglmm_sv_eval(ss, setup, w, XY, has.resid)),
                   error = function(e) NULL)
    LL <- pglmm_sparse_glmm_LL_value(evaluation, REML)
    if (is.null(evaluation) || LL >= 1e10) return(-Inf)
    last.eval$ev <- evaluation
    const - LL
  }
  grad <- function(y) {
    if (!identical(last.eval$y, y)) ll(y)
    out <- rep(NA_real_, length(y))
    evaluation <- last.eval$ev
    if (is.null(evaluation)) return(out)
    grad.val <- tryCatch(-pglmm_sparse_glmm_LL_grad(evaluation, setup, evaluation$XH, REML, has.resid),
                  error = function(e) NULL)
    if (is.null(grad.val)) return(out)
    term.idx <- seq_len(n.terms)
    out <- grad.val
    out[term.idx] <- grad.val[term.idx] / (2 * evaluation$th)
    out[!is.finite(out)] <- NA
    out
  }
  idx.var <- setNames(seq_along(par.hat), c(tnames, if (has.resid) "residual"))
  list(par.hat = par.hat, par.scale = par.scale, lower = lower, upper = upper, idx.var = idx.var, ll = ll, grad = grad,
       last.eval = last.eval)
}

# Profile likelihood of the variances of a model fitted with sparse = TRUE
# (gaussian) or method = "Laplace": a list with the estimates v of the
# variances (named as the rows of VarCorr()), the log-likelihood ll.hat at the
# estimates, and the function prof(k, value), the log-likelihood maximized over
# the other parameters with the variance(s) k at value (NULL if not available).
# The other parameters are optimized with pglmm_laplace_optim(), on the scales
# of the fits: variances multiplied by the scale factors of their terms, and
# for ML Laplace fits, the fixed effects divided by their standard errors.
# cor.at.zero: the correlation whose profile is that at x = 0 (pglmm_cor_profile_at_zero())
pglmm_profile_fun <- function(object, cor.at.zero = NULL) {
  sparse.info <- object$sparse
  if (is.null(sparse.info) || is.null(sparse.info$pre)) return(NULL)
  laplace <- pglmm_is_laplace(object)
  samp.var <- !laplace && !is.null(object$samp_var)
  if (!laplace && !samp.var && pglmm_engine(object) != "sparse_gaussian") return(NULL)
  # (nested terms with a mesh: with its values at the sites, as the fit)
  restored <- pglmm_fit_restore(object, start = "fit", fields = !samp.var)
  setup <- restored$setup
  fields <- restored$fields # (spatial and temporal terms)
  if (is.null(fields) && !restored$is.reduced && !laplace && !samp.var) {
    # (complete data with a nested term: without factorizations)
    setup <- pglmm_balanced(setup, pglmm_balanced_of_fit(object, setup), object$X, as.numeric(object$Y) - pglmm_offset(object))
  }
  var.corr <- VarCorr(object)
  vnames <- rownames(var.corr)
  scale.factors.all <- object$scale_factors
  scale.factors <- ifelse(vnames %in% names(scale.factors.all), scale.factors.all[vnames], 1)
  scale.factors[!is.finite(scale.factors) | scale.factors <= 0] <- 1
  names(scale.factors) <- vnames
  # (those of the fit, with the units of the covariates of random slopes, see pglmm_sparse_sf())
  term.names <- setdiff(names(object$ss), "residual")
  if (length(sparse.info$sf) == length(term.names)) scale.factors[term.names] <- sparse.info$sf
  v <- setNames(var.corr$Variance, vnames)

  # the log-likelihood over all the parameters
  field.info <- if (!samp.var) pglmm_field_profile_info(object)
  likelihood <- if (laplace) {
    pglmm_profile_ll_laplace(object, setup, fields, field.info, v, scale.factors)
  } else if (samp.var) {
    pglmm_profile_ll_sampvar(object, setup, v, scale.factors)
  } else {
    pglmm_profile_ll_gaussian(object, setup, fields, field.info, v, scale.factors)
  }
  if (!is.null(cor.at.zero)) {
    pair <- pglmm_cor_pairs(object)[[sub(":cor$", "", cor.at.zero$name)]]
    likelihood <- pglmm_cor_profile_at_zero(likelihood, pair, cor.at.zero$name, cor.at.zero$m)
  }
  par.hat <- likelihood$par.hat
  par.scale <- likelihood$par.scale
  lower <- likelihood$lower
  upper <- likelihood$upper
  idx.var <- likelihood$idx.var
  ll <- likelihood$ll
  grad <- likelihood$grad
  state <- likelihood$state
  # (the ranges and rho of spatial and temporal terms, profiled as the variances)
  range.names <- if (is.null(field.info)) character(0) else field.info$names
  if (length(range.names)) {
    v <- c(v, setNames(par.hat[idx.var[range.names]], range.names))
    scale.factors <- c(scale.factors, setNames(rep(1, length(range.names)), range.names))
  }

  ll.hat <- unname(ll(par.hat))
  # (whether it is the likelihood of the fit: not when rounding errors make it inaccurate)
  consistent <- is.finite(ll.hat) && abs(ll.hat - as.numeric(object$logLik)) < 0.01 + 1e-8 * abs(ll.hat)
  # the mode of the Laplace approximation at the fit (the starting point of the
  # Newton iterations, carried from one evaluation to the next), restored by
  # reset()
  state.hat <- if (!is.null(state)) as.list(state)
  env <- new.env(parent = emptyenv())
  env$better <- 0
  env$start <- list()
  # k can be several variances (all at value), e.g. for pglmm_profile_LRT()
  prof <- function(k, value) {
    j <- unname(idx.var[k])
    key <- paste(k, collapse = "\r")
    free <- setdiff(seq_along(par.hat), j)
    y <- par.hat
    y[j] <- value
    if (!length(free)) { # no other parameter (e.g. REML with one term)
      r <- unname(ll(y))
      if (is.finite(r)) env$better <- max(env$better, r - ll.hat)
      return(r)
    }
    # (no gradient over a variance of zero)
    fit.curve <- if (!any(k %in% var.names & value <= 0)) env$curve
    x0 <- env$start[[key]]
    if (is.null(x0)) x0 <- par.hat[free] / par.scale[free]
    x.lower <- lower[free] / par.scale[free]
    x.upper <- upper[free] / par.scale[free]
    if (!is.null(fit.curve)) {
      # the start: the last point, moved along the tangent of the profile
      start.values <- replace(fit.curve$x, j, value / par.scale[j])
      move <- tryCatch(-solve(fit.curve$H[free, free, drop = FALSE], fit.curve$H[free, j, drop = FALSE] %*% (start.values[j] - fit.curve$x[j])),
                       error = function(e) NULL)
      # (not when it is far from the last point, e.g. an indefinite H)
      if (!is.null(move) && all(is.finite(move)) && all(abs(move) <= 0.5 * pmax(abs(x0), 0.1))) x0 <- x0 + as.vector(move)
    }
    x0 <- pmin(pmax(x0, x.lower), x.upper)
    starts <- list(x0)
    if (!is.null(likelihood$starts)) {
      y[free] <- x0 * par.scale[free]
      starts <- lapply(likelihood$starts(y), function(y) pmin(pmax(y[free] / par.scale[free], x.lower), x.upper))
      if (!length(starts)) return(-Inf)
    }
    f <- function(x) {
      y[free] <- x * par.scale[free]
      r <- ll(y)
      if (is.finite(r)) -r else Inf
    }
    grad.all <- function(x) {
      y[free] <- x * par.scale[free]
      if (!identical(env$grad$y, y)) env$grad <- list(y = y, g = -grad(y) * par.scale)
      env$grad$g
    }
    # the Hessian of all the parameters: symmetric rank-one updates with each
    # change of the gradient, within and between the points of the profile
    optimize_from <- function(x0) {
      env$curve <- fit.curve
      hessian <- if (!is.null(fit.curve) && all(is.finite(grad.all(x0)[free]))) {
        function(x) {
          g <- grad.all(x)
          env$curve <- pglmm_curve_update(env$curve, replace(replace(par.hat / par.scale, free, x), j, value / par.scale[j]), g)
          env$curve$H[free, free, drop = FALSE]
        }
      }
      opt.fit <- pglmm_laplace_optim(f, x0, x.lower, list(rel.tol = 1e-8, eval.max = 500, iter.max = 500),
                                     grad = function(x) grad.all(x)[free], upper = x.upper, hessian = hessian)
      opt.fit$curve <- env$curve
      opt.fit
    }
    fits <- lapply(starts, optimize_from)
    # (a variance at zero that is not zero in the fit, e.g. with a correlation near -1: where a variance is
    # zero, its correlation has no effect on the likelihood, and the next points of the profile stayed
    # there. Also from the estimates)
    if (length(range.names) && length(fits) == 1) {
      free.var <- match(intersect(free, idx.var[var.names]), free)
      at.zero <- fits[[1]]$par[free.var] <= 10 * x.lower[free.var] & par.hat[free[free.var]] > 10 * lower[free[free.var]]
      if (any(at.zero)) {
        fits <- c(fits, list(optimize_from(pmin(pmax(par.hat[free] / par.scale[free], x.lower), x.upper))))
      }
    }
    opt.fit <- fits[[max(which.min(vapply(fits, function(z) z$objective, 0)), 1)]]
    if (!is.null(fit.curve)) env$curve <- opt.fit$curve
    env$start[[key]] <- opt.fit$par
    r <- -unname(opt.fit$objective)
    if (is.finite(r)) env$better <- max(env$better, r - ll.hat)
    # the derivative of the profile over the value: that of the log-likelihood
    # at the optimum of the other parameters
    env$slope <- if (!is.null(fit.curve) && length(j) == 1) -grad.all(opt.fit$par)[j] / par.scale[j]
    r
  }
  # the Hessian of minus the log-likelihood at the estimates (forward
  # differences of the gradient; parameters divided by par.scale), with which
  # prof() needs a few evaluations for each point only. For several points
  # (confint()): it takes about as many evaluations as there are parameters.
  # Without it (e.g. a gradient that is not available), the quasi-Newton
  # updates of nlminb()
  curvature <- function() {
    x <- pmax(par.hat, lower) / par.scale # (variances of zero have no gradient)
    grad.x <- function(x) {
      ll(x * par.scale)
      -grad(x * par.scale) * par.scale
    }
    g0 <- grad.x(x)
    H <- vapply(seq_along(x), function(i) {
      h <- 1e-3 * max(abs(x[i]), 0.1)
      if (x[i] + h > upper[i] / par.scale[i]) h <- -h
      (grad.x(replace(x, i, x[i] + h)) - g0) / h
    }, x)
    H <- matrix(H, length(x))
    if (all(is.finite(H)) && all(is.finite(g0))) env$curve.hat <- list(x = x, g = g0, H = (H + t(H)) / 2)
    invisible(NULL)
  }
  # the typical standard deviation of the terms, for the first steps of the
  # profiles of the variances estimated at zero; when all are at zero (it was
  # zero, and the intervals were [0, 0]), 1 on the scale of the link function
  # (Laplace fits) or the standard deviation of the response
  var.names <- setdiff(names(idx.var), range.names)
  scale.value <- sqrt(mean(v[var.names] * scale.factors[var.names]))
  if (!is.finite(scale.value) || scale.value <= 0) {
    scale.value <- if (pglmm_is_laplace(object)) 1 else stats::sd(as.vector(object$Y))
    if (!is.finite(scale.value) || scale.value <= 0) scale.value <- 1
  }
  # back to the state at the fit: the starting values of the optimizations of
  # prof() and of the modes of the Laplace approximation, so that the values of
  # prof() do not depend on the values computed before (e.g. the limits of the
  # intervals, computed in parallel or not)
  reset <- function() {
    env$start <- list()
    env$curve <- env$curve.hat
    env$grad <- env$slope <- NULL
    if (!is.null(state)) list2env(state.hat, envir = state)
    likelihood$last.eval$y <- NULL
    invisible(NULL)
  }
  # the standard error of sqrt(v[k]) from the Hessian (NA if not available)
  se.sd <- function(k) {
    j <- idx.var[[k]]
    if (is.null(env$curve.hat) || par.hat[j] <= 0) return(NA_real_)
    v.x <- tryCatch(solve(env$curve.hat$H)[j, j], error = function(e) NA_real_)
    if (is.finite(v.x) && v.x > 0) sqrt(v.x) * par.scale[[j]] / (2 * sqrt(par.hat[[j]])) else NA_real_
  }
  # (zero: the values for models without the terms: exactly zero for their variances. With the lower bound of the
  # optimizer, the tests and intervals of slopes were wrong with covariates in small units, e.g. seconds)
  zero <- stats::setNames(lower[idx.var], names(idx.var))
  zero[setdiff(var.names, "residual")] <- 0
  log.scale <- !is.null(cor.at.zero)
  # (bounds of the correlation at x = 0, on the scale of pglmm_profile_ci())
  bounds <- if (log.scale) c(0, log(upper[[idx.var[[cor.at.zero$name]]]]) / 2 + 2 * pglmm_cor_at_zero_max)
  list(v = v[names(idx.var)], zero = zero, ll0 = ll.hat, consistent = consistent,
       prof = prof, env = env, reset = reset, curvature = curvature, se.sd = se.sd, fields = length(range.names) > 0,
       sf = scale.factors[names(idx.var)], log.scale = log.scale, bounds = bounds,
       scale = scale.value)
}

# The Hessian of prof() (curve: the point x, its gradient g and the Hessian H)
# at a new point: a symmetric rank-one update, so that the change of the
# gradient is that of H
pglmm_curve_update <- function(curve, x, g) {
  if (any(!is.finite(g))) return(curve)
  s <- x - curve$x
  r <- g - curve$g - as.vector(curve$H %*% s)
  rs <- sum(r * s)
  H <- curve$H
  if (is.finite(rs) && abs(rs) > 1e-8 * sqrt(sum(r^2) * sum(s^2))) H <- H + tcrossprod(r) / rs
  list(x = x, g = g, H = H)
}

# A limit of the profile likelihood interval of the variance k (dir = -1: the
# lower one, 1: the upper one): the value where the profile log-likelihood is
# cut below the maximum. They are searched on the scale of
# standard deviations, as the roots of zeta = sqrt(drop) - sqrt(cut) (drop:
# the decrease of the profile log-likelihood), which is nearly linear in the
# standard deviation (as the profiles of lme4), with Newton steps: the slope of
# zeta is that of the log-likelihood at the optimum of the other parameters
# (prof$env$slope), or without it, that of the line between the last two
# points. The first step is that of the standard error of the standard
# deviation (or a tenth of the estimate; for an estimate of zero, a tenth of
# the typical standard deviation of the term). The steps stay between the last
# points with zeta < 0 and zeta > 0, and away from the estimate, are at most 10
# times the previous one. The lower limit is zero when the
# profile at zero is above the cut (checked first, unless the estimate is more
# than 6 standard errors from zero: the profile can have a minimum in between,
# e.g. of a term and an AR1 term of the same variable).
# With spatial or temporal terms (prof$fields), the other parameters can have
# several optima (e.g. of rho): a limit is checked with the optima
# reached from values beyond it and directly from the estimate, and the search
# goes on from there if one is higher. For the parameters of the fields (s of
# pglmm_field_profile_info()), a limit is the bound (bounds) when the profile
# there is above the cut (e.g. rho near one, which the data cannot exclude).
pglmm_profile_ci <- function(prof, k, cut.off, direction, bounds = c(0, Inf)) {
  # (correlations at x = 0, very close to 1 or -1: on the scale of their atanh, see
  # pglmm_cor_profile_at_zero())
  log.scale <- isTRUE(prof$log.scale)
  value_of <- if (log.scale) function(s) exp(2 * s - 4 * pglmm_cor_at_zero_max) else function(s) s^2
  s.hat <- if (log.scale) log(prof$v[[k]]) / 2 + 2 * pglmm_cor_at_zero_max else sqrt(max(prof$v[[k]], 0))
  if (direction < 0 && s.hat <= 0) return(0)
  zeta <- function(s) {
    val <- if (s <= 0) prof$zero[[k]] else value_of(s)
    prof$env$slope <- NULL
    ll.drop <- max(prof$ll0 - prof$prof(k, val), 0)
    slope <- prof$env$slope
    list(value = sqrt(ll.drop) - sqrt(cut.off),
         slope = if (!is.null(slope) && is.finite(slope) && ll.drop > 0 && s > 0) -slope * (if (log.scale) val else s) / sqrt(ll.drop) else NA_real_)
  }
  step0 <- if (s.hat > 0) s.hat / 10 else 0.1 * prof$scale / sqrt(prof$sf[[k]])
  tol <- 1e-4 * max(s.hat, step0)
  se <- prof$se.sd(k)
  if (log.scale) se <- se / sqrt(prof$v[[k]])
  step.size <- if (is.finite(se)) min(max(sqrt(2 * cut.off) * se, step0 / 10), max(s.hat, step0)) else step0
  bound <- if (direction > 0) bounds[2] else bounds[1]
  # inside: the last point with zeta < 0, and its zeta (zeta.in); outside: the
  # last one with zeta > 0 (NA: none yet)
  search.limit <- function(inside, zeta.in, outside = NA, zeta.out = NA) {
    s <- inside + direction * step.size
    if (!is.na(outside) && direction * (s - outside) >= 0) {
      s <- inside + (outside - inside) * min(max(-zeta.in / (zeta.out - zeta.in), 0.05), 0.95)
    }
    if (direction * (s - bound) > 0) s <- bound
    for (i in 1:60) {
      z <- zeta(s)
      # (the parameters of the fields, e.g. s = (1 + r) / (1 - r) of a correlation: the limit can be orders of
      # magnitude smaller than the estimate)
      if (bounds[1] > 0) tol <- 1e-4 * s
      if (!is.finite(z$value)) {
        # (too far from the estimate for the likelihood, e.g. a first step from a
        # standard error that is much too large: closer to it, from the fit)
        if (abs(s - inside) < tol) return(NA_real_)
        prof$reset()
        s <- inside + (s - inside) / 4
        next
      }
      if (z$value == 0) return(s)
      # (the profile at the bound is above the cut: the limit is the bound)
      if (z$value < 0 && s == bound) return(s)
      # the slope of zeta away from the estimate
      slope <- direction * z$slope
      if (!is.finite(slope) || slope <= 0) {
        other <- if (z$value > 0 || s != inside) c(inside, zeta.in)
        slope <- if (is.null(other)) NA_real_ else (z$value - other[2]) / abs(s - other[1])
      }
      last.step <- abs(s - inside)
      if (z$value < 0) {
        inside <- s
        zeta.in <- z$value
      } else {
        outside <- s
        zeta.out <- z$value
      }
      move <- if (is.finite(slope) && slope > 0) -z$value / slope else NA_real_
      # (the error after a Newton step of this size is much smaller than tol)
      if (is.finite(move) && abs(move) < max(tol, 1e-4 * s)) return(min(max(s + direction * move, bounds[1]), bounds[2]))
      if (is.na(outside)) {
        move <- if (is.finite(move)) min(move, 10 * last.step) else 2 * last.step
        s <- s + direction * move
        if (direction * (s - bound) > 0) s <- bound
      } else {
        width <- abs(outside - inside)
        if (width < tol) return((inside + outside) / 2)
        s.new <- if (is.finite(move)) s + direction * move else NA_real_
        at <- direction * (s.new - inside) / width # (0 at inside, 1 at outside)
        if (!is.finite(at) || at <= 0 || at >= 1) {
          # not between them: the line between the two points, or for many
          # steps, the middle
          at <- if (i > 12) 0.5 else min(max(-zeta.in / (zeta.out - zeta.in), 0.05), 0.95)
        }
        s <- inside + direction * at * width
      }
    }
    # (small steps, with another parameter that changes slowly along the profile,
    # e.g. a correlation close to 1: at the limit, to about 1%)
    if (is.finite(z$value) && abs(z$value) < 0.01) s else NA_real_
  }
  if (direction < 0 && bounds[1] == 0 && (!isTRUE(s.hat > 6 * se) || (isTRUE(prof$fields) && k != "residual"))) {
    at.zero <- zeta(0)$value
    if (!is.finite(at.zero)) return(NA_real_)
    if (at.zero <= 0) return(if (log.scale) value_of(0) else 0)
    prof$reset()
    limit <- search.limit(s.hat, -sqrt(cut.off), 0, at.zero)
  } else {
    limit <- search.limit(s.hat, -sqrt(cut.off))
  }
  if (isTRUE(prof$fields)) {
    from <- c("estimate", "beyond")
    lowest <- Inf # the lowest zeta at the limit
    n.same <- 0 # checks without a higher optimum since the last change of the limit
    for (i in 1:8) {
      if (!is.finite(limit) || limit <= bounds[1] || limit >= bounds[2] || n.same == 2) break
      if (from[(i - 1) %% 2 + 1] == "estimate") {
        prof$reset()
      } else {
        from.beyond <- if (log.scale) limit + direction * c(8, 6, 4.5, 3, 2, 1, 0.5) else limit * c(3, 2.5, 2, 1.5)^direction
        for (at in pmin(pmax(from.beyond, bounds[1]), bounds[2])) prof$prof(k, value_of(at))
      }
      z <- zeta(limit)$value
      lowest <- min(lowest, z, na.rm = TRUE)
      if (is.finite(z) && z < -1e-3) {
        limit <- search.limit(limit, z)
        lowest <- Inf
        n.same <- 0
      } else {
        n.same <- n.same + 1
      }
    }
    # (not a limit: the profile there is not at the cut)
    if (is.finite(limit) && limit > bounds[1] && limit < bounds[2] && is.finite(lowest) && lowest > 0.01) return(NA_real_)
  }
  value_of(limit)
}

# Equal-tailed credible intervals (probability a in each tail) of the fixed
# effects (bnames) and the variances (vnames, as in VarCorr()) of a model
# fitted with bayes = TRUE, from the posterior marginals of the fixed effects
# and of the log precisions, INLA's internal scale (the quantiles of a
# variance are exp(-those of its log precision); the marginals of the
# precisions are inaccurate in their tails near zero)
pglmm_bayes_ci <- function(object, bnames, vnames, alpha) {
  fit <- object$inla.model
  marg.hyper <- fit$internal.marginals.hyperpar
  if (is.null(object$hyper.terms) || is.null(marg.hyper) ||
      length(fit$marginals.fixed) != length(bnames)) {
    phyr_abort("This fit has 95% credible intervals only (fitted by phyr 1.9.7 or earlier); refit the ",
               "model for other levels.")
  }
  parm.fixed <- t(vapply(fit$marginals.fixed, function(mg) INLA::inla.qmarginal(c(alpha, 1 - alpha), mg), c(0, 0)))
  # (internal scales of INLA: log precisions, and for spatial and temporal
  # terms, the logs of the standard deviations and ranges, and of
  # (1 + rho) / (1 - rho))
  vr <- t(vapply(vnames, function(v) {
    k <- match(v, object$hyper.terms)
    if (is.na(k)) return(c(NA_real_, NA_real_))
    internal <- names(marg.hyper)[k]
    if (startsWith(internal, "log(Stdev)")) return(exp(2 * INLA::inla.qmarginal(c(alpha, 1 - alpha), marg.hyper[[k]])))
    if (startsWith(internal, "log(Range)")) return(exp(INLA::inla.qmarginal(c(alpha, 1 - alpha), marg.hyper[[k]])))
    # (AR1: log((1 + rho) / (1 - rho)))
    if (startsWith(internal, "Cor_intern") || startsWith(internal, "Rho_intern") || startsWith(internal, "Group rho_intern")) return(tanh(INLA::inla.qmarginal(c(alpha, 1 - alpha), marg.hyper[[k]]) / 2))
    exp(-INLA::inla.qmarginal(c(1 - alpha, alpha), marg.hyper[[k]]))
  }, c(0, 0)))
  rbind(parm.fixed, vr)
}

# Refits of a model to new responses ----
#
# As refit() of MixedModels.jl: when only the response changes (parametric
# bootstrap, simulations), what does not depend on it is kept: the random
# terms, their precision matrices, the setup of pglmm_sparse_setup() and its
# symbolic factorization (the pattern of M does not depend on the response or
# on the parameters). For gaussian models, only the columns of the response in
# the cross products (Z'Y and [X Y]'Y) change; for the Laplace approximation,
# the functions of the family. The optimization is that of the fit (same
# starting values of the variances, restarts of pglmm_optim_corners() and
# tolerances), so that the log-likelihood is that of a refit from the call
# (to about 1e-7), and the covariance matrix of the fixed effects (a
# numerical Hessian for ML fits by the Laplace approximation) is not computed.
# The fixed effects (Laplace) and the dispersion start from the estimates of
# the fitted model instead of those of glm().
#
# Warm starts of the variances (start = "fit") save another 10-30% of the
# time, but the likelihood can have several local optima (e.g. the variances
# of 1|sparse.info and 1|sp__, nearly confounded), and the fit then sometimes reaches
# another one than a refit from the call (1 of 100 simulated data sets of a
# gaussian model of 300 species), so they are not the default.

# A function of a new response y (for the rows of object$data, in their order;
# the numbers of successes for binomial models) that returns the maximized
# log-likelihood of the model refitted to y (an error if it cannot be fitted).
# NULL if the model is not supported, which is then refitted from its call:
# fits without the sparse code, with bayes = TRUE, by PQL, with a
# derivative-free optimizer, or by earlier versions of phyr. start: the
# starting values of the variances, those of the fit ("default") or its
# estimates ("fit", with variances at or near zero from the default). status:
# return a list instead, with the log-likelihood, the convergence code and the
# message of the optimizer (pglmm_refit_status()). more: with more iterations
# than the fit.
pglmm_refitter <- function(object, start = c("default", "fit"), status = FALSE, more = FALSE) {
  start <- match.arg(start)
  object <- pglmm_cor_centered(object)
  result <- function(logLik, convcode, message) {
    if (status) pglmm_refit_status(logLik, convcode, message) else logLik
  }
  sparse.info <- object$sparse
  if (pglmm_is_bayes(object) || is.null(sparse.info$pre) || is.null(sparse.info$sf) || is.null(sparse.info$control)) {
    return(NULL)
  }
  # the symbolic factorization (and the positions of the entries of M^-1 of
  # the gradients), once
  # (nested terms with a mesh: with its values at the sites, as the fit)
  restored <- pglmm_fit_restore(object, start)
  setup <- restored$setup
  # (spatial terms: their ranges are estimated again, from the starting values of the fit, or its
  # estimates with start = "fit")
  fields <- restored$fields
  REML <- isTRUE(object$REML)
  control.fit <- sparse.info$control
  if (more) control.fit$maxit <- pglmm_more_iterations(control.fit$maxit)
  X <- object$X
  n <- nrow(X)
  p <- ncol(X)
  if (!is.null(object$samp_var)) {
    # known sampling variances (pglmm_sv_optim())
    has.resid <- isTRUE(object$samp_var.resid)
    # (with start = "fit", variances at or near zero start from their mean)
    v <- c(unname(sparse.info$theta)^2, if (has.resid) as.numeric(object$s2resid))
    s2.init <- if (start == "fit") ifelse(v < 1e-4 * max(v), mean(v), v) else object$s2.init
    offset.values <- pglmm_offset(object)
    return(function(y) {
      y <- as.numeric(y)
      if (length(y) != n || anyNA(y)) phyr_abort("the response must have one value for each row of the fit")
      fit <- pglmm_sv_optim(setup, X, y - offset.values, object$samp_var, sparse.info$sf, sparse.info$pairs, REML, has.resid,
                            s2.init, control.fit$reltol, control.fit$maxit, cov = FALSE)
      result(fit$logLik, fit$convcode, fit$conv.msg)
    })
  }
  if (pglmm_engine(object) %in% c("sparse_gaussian", "sparse_sv")) {
    if (!control.fit$optimizer %in% c("nlminb", "lbfgs")) return(NULL)
    # (scaled) variances at or near zero start from the default (1) instead:
    # pglmm_optim_corners() checks for a better optimum inside only the
    # variances that do not start at zero
    var.fit <- unname(sparse.info$theta)^2 * sparse.info$sf
    s2.init <- ifelse(var.fit < 1e-4, 1, var.fit) / sparse.info$sf
    if (start == "default") s2.init <- object$s2.init # (NULL: the default of the fit)
    const <- -0.5 * (if (REML) n - p else n) * log(2 * pi)
    offset.values <- pglmm_offset(object) # (the model is fitted to y - offset)
    # (complete data with a nested term: without factorizations)
    if (!length(fields)) fields <- NULL
    balanced.structure <- if (is.null(fields) && !restored$is.reduced) pglmm_balanced_of_fit(object, setup)
    function(y) {
      y <- as.numeric(y)
      if (length(y) != n || anyNA(y)) phyr_abort("the response must have one value for each row of the fit")
      pr <- pglmm_balanced(pglmm_sparse_set_y(setup, X, y - offset.values), balanced.structure, X, y - offset.values)
      op <- if (is.null(fields)) {
        pglmm_sparse_gaussian_optim(pr, sparse.info$sf, sparse.info$pairs, REML, s2.init, control.fit$reltol, control.fit$maxit)
      } else {
        pglmm_field_gaussian_optim(pr, fields, sparse.info$sf, sparse.info$pairs, REML, s2.init, control.fit$reltol,
                                   control.fit$maxit, warn = FALSE)
      }
      # (1e10: the value of pglmm_sparse_LL_value() where the likelihood cannot
      # be evaluated)
      if (!is.finite(op$LL) || op$LL >= 1e10) phyr_abort("the likelihood could not be evaluated")
      result(const - op$LL, op$convcode, op$conv.msg)
    }
  } else if (pglmm_is_laplace(object)) {
    fam.name <- object$family
    size <- object$size
    has.obs <- isTRUE(sparse.info$has.obs)
    wt <- pglmm_laplace_wt(object)
    B.init <- matrix(as.numeric(object$B), ncol = 1)
    lap0 <- pglmm_laplace_prep(setup, X, object$Y, size, fam.name, has.obs, object$offset, wt = wt,
                              Zz = object$sparse$Zz)
    n.re <- lap0$nt + has.obs
    if (length(sparse.info$sf) != n.re || length(object$ss) != n.re) return(NULL)
    lower <- c(rep(pglmm_var_lb, n.re), if (lap0$has.disp) lap0$disp.lower)
    # variances at or near zero start from the default (0.25) instead (see above)
    var.fit <- unname(object$ss)^2 * sparse.info$sf
    var.init <- c(ifelse(var.fit < 1e-4 * 0.25, 0.25, var.fit), sparse.info$phi)
    if (start == "default") {
      # the starting values of the fit (s2.init: on the scale of the
      # standardized matrices)
      s0 <- if (length(object$s2.init) == n.re) object$s2.init * sparse.info$sf else rep(0.25, n.re)
      var.init <- c(s0, sparse.info$phi)
    }
    if (length(var.init) != length(lower)) return(NULL)
    var.init <- pmax(var.init, lower)
    if (is.null(fields)) fields <- list()
    function(y) {
      y <- as.numeric(y)
      if (length(y) != n || anyNA(y)) phyr_abort("the response must have one value for each row of the fit")
      lap <- pglmm_laplace_prep(setup, X, y, size, fam.name, has.obs, object$offset, wt = wt,
                               Zz = object$sparse$Zz, spec = lap0$spec)
      lap$spec$check(y, size)
      fit <- pglmm_laplace_fit(lap, sparse.info$sf, sparse.info$pairs, var.init, B.init, REML, control.fit$reltol, control.fit$maxit,
                               cov = FALSE, fields = fields)
      if (fit$convcode == 0 && !fit$md$conv) {
        result(fit$LL, 1, "the search for the mode of the random effects did not converge")
      } else {
        result(fit$LL, fit$convcode, fit$message.opt)
      }
    }
  } else {
    NULL
  }
}
