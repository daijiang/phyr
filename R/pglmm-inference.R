# Tests of random terms and of nested models: profile likelihood ratio test
# and parametric bootstrap ----

# End pglmm.V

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
#' p-value of 1.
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
#' @return A list with the likelihood ratio statistic `LR` (twice the difference of the
#'   log-likelihoods), its degrees of freedom `df`, the p-value `Pr`, and `method`:
#'   `"profile"` (the other parameters estimated again) or `"conditional"`.
#' @export
#'
pglmm_profile_LRT <- function(x, re.number, cpp = TRUE) {
  if (isTRUE(x$bayes)) stop("pglmm_profile_LRT only works with models fitted with `bayes = FALSE`")
  nre <- sum(names(x$ss) != "residual")
  if (missing(re.number) || !length(re.number) || anyNA(re.number) ||
      any(!re.number %in% seq_len(nre))) {
    stop("re.number must give the random term(s) to test, as positions in x$ss (1 to ", nre,
         ", without the residual): ", paste0(seq_len(nre), " = ", names(x$ss)[seq_len(nre)],
                                              collapse = ", "), ".", call. = FALSE)
  }
  n <- dim(x$X)[1]
  p <- dim(x$X)[2]
  par <- x$ss
  par[re.number] <- 0
  df <- length(re.number)

  # sparse gaussian and Laplace fits: the profile likelihood, with the other
  # parameters optimized with the variances re.number at zero (as
  # confint.communityPGLMM())
  prof <- if (!is.null(x$sparse) && !identical(x$method, "PQL")) pglmm_profile_fun(x)
  if (!is.null(prof)) {
    k <- names(x$ss)[re.number]
    if (anyNA(k) || "residual" %in% k) {
      stop("re.number must give random terms (positions in x$ss, without the residual).",
           call. = FALSE)
    }
    return(pglmm_lrt_result(prof$ll0 - prof$prof(k, pglmm_var_lb), df, "profile"))
  }
  # the other fits: the test is conditional on the estimates of the other
  # parameters, which are not estimated again; with other random terms that
  # could take up the variance of the terms tested, the statistic is too large
  # (the residual variance of gaussian models is profiled out)
  if (nre > df) {
    warning("The likelihood ratio test of this fit is conditional on the estimates of the other ",
            "variances (they are not estimated again), and is anticonservative with several ",
            "random terms: compare the models fitted with and without the term(s) with anova(), ",
            "or use pglmm_boot_LRT(); with sparse = TRUE (gaussian models) or method = ",
            "\"Laplace\", the test re-estimates the other parameters.", call. = FALSE)
  }

  if (identical(x$method, "Laplace")) {
    # Laplace approximation of the log-likelihood with the variances of the
    # terms re.number set to zero, the other parameters unchanged (for REML,
    # the fixed effects are integrated out)
    return(pglmm_lrt_result(pglmm_laplace_logLik_at(x, x$ss) - pglmm_laplace_logLik_at(x, par),
                            df, "conditional"))
  }
  if (!is.null(x$sparse)) {
    if (x$family == "gaussian") {
      nt <- length(x$sparse$theta)
      LR <- pglmm_sparse_LL(par[seq_len(nt)], x$sparse$pre, x$REML) -
        pglmm_sparse_LL(x$ss[seq_len(nt)], x$sparse$pre, x$REML)
    } else {
      XH <- cbind(x$X, as.vector(x$H))
      LR <- pglmm_sparse_glmm_LL(par, x$sparse$pre, x$sparse$w, XH, x$REML, x$sparse$has.obs) -
        pglmm_sparse_glmm_LL(x$ss, x$sparse$pre, x$sparse$w, XH, x$REML, x$sparse$has.obs)
    }
    return(pglmm_lrt_result(LR, df, "conditional"))
  }

  # models with nested terms only can have an St with no rows (as for cpp)
  St <- x$St
  Zt <- x$Zt
  if (!is.null(St) && nrow(St) == 0) St <- Zt <- NULL
  St.cpp <- if (is.null(St)) as(matrix(0, 0, 0), "sparseMatrix") else St
  Zt.cpp <- if (is.null(Zt)) as(matrix(0, 0, 0), "sparseMatrix") else Zt
  if (x$family == "gaussian") {
    LL <- pglmm_gaussian_LL_calc(
      par = x$ss, X = x$X, Y = x$Y, Zt = Zt,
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
    logLik <- -0.5 * (n - p) * log(2 * pi) - LL
  } else {
    logLik <- -0.5 * n * log(2 * pi) - LL
  }

  if (x$family == "gaussian") {
    LL0 <- pglmm_gaussian_LL_calc(
      par = par, X = x$X, Y = x$Y, Zt = Zt,
      St = St, nested = x$nested, REML = x$REML, verbose = FALSE, optim_ll = TRUE
    )
  } else {
    if (cpp) {
      LL0 <- pglmm_LL_cpp(
        par = par, H = x$H, X = x$X, Zt = Zt.cpp, St = St.cpp,
        mu = x$mu, nested = x$nested, REML = x$REML, verbose = FALSE,
        family = x$family, totalSize = x$size
      )
    } else {
      LL0 <- pglmm.LL(
        par = par, H = x$H, X = x$X, Zt = Zt, St = St,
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

  pglmm_lrt_result(logLik - logLik0, df, "conditional")
}

# The result of pglmm_profile_LRT() for the difference of the log-likelihoods
# of the model and of the model with df variances at zero: the statistic LR =
# 2 * difference, and its p-value from the mixture of chi-square distributions
# with 0 to df degrees of freedom, with binomial(df, 1/2) weights (the
# variances are on the boundary of their range; for df = 1, half the p-value of
# the chi-square test with one degree of freedom). A statistic of (about) 0
# gives a p-value of 1.
pglmm_lrt_result <- function(lldiff, df, method) {
  LR <- max(2 * lldiff, 0)
  Pr <- if (LR < 1e-8) {
    1
  } else {
    k <- seq_len(df)
    sum(stats::dbinom(k, df, 0.5) * stats::pchisq(LR, df = k, lower.tail = FALSE))
  }
  list(LR = LR, df = df, Pr = Pr, method = method)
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
#' with `method = "Laplace"`, the default) to the same data, and from a call
#' that can be evaluated again (their data in the environment of their
#' formula, as for [update()]). Simulations ignore the prior weights that
#' multiply the log-likelihood (of the poisson, negative binomial, Gamma, beta
#' and zero-inflated poisson and negative binomial families; the weights of the
#' binomial families are numbers of trials, which are kept), as
#' [simulate.communityPGLMM()]. The test is not available yet for models with
#' repulsion fitted with `sparse = TRUE` or `method = "Laplace"`, whose random
#' effects cannot be simulated anew.
#'
#' @param full,reduced Two nested models (in either order), fitted by [pglmm()]
#'   or [pglmm_compare()] to the same data.
#' @param nsim Number of simulated data sets.
#' @param seed Optional seed of the random number generator, for reproducible
#'   p-values.
#' @param ncores Number of cores to refit the models with
#'   ([parallel::mclapply()]; one on Windows).
#' @return An object of class `pglmm_boot_LRT`, a list with the observed
#'   likelihood ratio statistic (`stat`), its degrees of freedom (`df`), the
#'   p-values of the chi-square test (`p.chisq`) and of the bootstrap
#'   (`p.boot`), the simulated statistics (`stat.sim`), and the number of
#'   simulated data sets for which a model could not be fitted (`n.failed`,
#'   left out of the p-value).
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
#' pglmm_boot_LRT(m1, m0, nsim = 50, seed = 2)
#' }
pglmm_boot_LRT <- function(full, reduced, nsim = 500, seed = NULL, ncores = 1) {
  mods <- list(full, reduced)
  for (m in mods) {
    if (!inherits(m, "communityPGLMM")) stop("full and reduced must be models fitted by pglmm().", call. = FALSE)
    if (isTRUE(m$bayes)) stop("pglmm_boot_LRT() needs models fitted with bayes = FALSE.", call. = FALSE)
  }
  # (before the refits by maximum likelihood, which can be long)
  pglmm_check_same_data(mods)
  # the observed statistic, as anova() (with the refits by maximum likelihood,
  # done once)
  mods <- pglmm_ml_models(mods)
  tab <- suppressMessages(anova(mods[[1]], mods[[2]]))
  if (is.na(tab$Df[2]) || tab$Df[2] <= 0) {
    stop("The models must be nested, with more parameters in one of them.", call. = FALSE)
  }
  npar <- vapply(mods, function(m) attr(pglmm_logLik(m), "df"), 1)
  small <- mods[[which.min(npar)]]
  big <- mods[[which.max(npar)]]
  stat <- max(tab$Chisq[2], 0)

  # the data of the refits, and the rows used for the fit, which receive the
  # simulated responses: the data of the fits (their rows, with the variables
  # of both models; see pglmm_refit()), or with random.effects lists, the
  # data of the call (all rows, also those dropped for missing values)
  cl <- small$call
  if (is.null(cl)) stop("The models have no call (fitted with an earlier version of phyr): refit them.", call. = FALSE)
  if (pglmm_refit_stored(small) && pglmm_refit_stored(big)) {
    d0 <- big$data
    i <- match(rownames(d0), rownames(small$data))
    if (anyNA(i) || nrow(small$data) != nrow(d0)) {
      stop("The rows used to fit the models cannot be found in their data.", call. = FALSE)
    }
    for (v in setdiff(names(small$data), names(d0))) d0[[v]] <- small$data[[v]][i]
  } else {
    env <- environment(formula(small))
    if (is.null(env)) env <- parent.frame()
    d0 <- as.data.frame(eval(cl$data, env))
  }
  rows <- match(rownames(small$data), rownames(d0))
  if (anyNA(rows) || nrow(small$X) != length(rows)) {
    stop("The rows used to fit the models cannot be found in their data.", call. = FALSE)
  }
  binom <- pglmm_trials_family(small$family)
  size <- if (binom) rep_len(pglmm_binomial_size(small), length(rows)) else NULL
  has.w <- !is.null(small$prior.weights)
  # the response of the formula replaced by the simulated one: successes and
  # failures for binomial data with trials, proportions with weights
  lhs <- if (binom && !has.w && any(size != 1)) {
    quote(cbind(.pglmm_ysim, .pglmm_size - .pglmm_ysim))
  } else {
    quote(.pglmm_ysim)
  }
  sim_formula <- function(m) {
    f <- formula(m)
    f[[2]] <- lhs
    f
  }
  f.small <- sim_formula(small)
  f.big <- sim_formula(big)

  if (!is.null(seed)) set.seed(seed)
  # (the rows of the fit, also with na.action = na.exclude)
  Y <- as.matrix(suppressWarnings(simulate.communityPGLMM(pglmm_na_strip(small), nsim = nsim,
                                                          re.form = NA)))
  # numbers of successes (simulate() gives proportions for binomial data
  # with weights)
  if (binom && has.w) Y <- round(Y * size)
  # Refits that reuse the setup of the models (pglmm_refitter()), when both
  # support them and are fitted to the same rows; otherwise (or with the
  # option phyr.fast_refit = FALSE) the models are refitted from their calls
  rf.small <- rf.big <- NULL
  map <- match(rownames(big$data), rownames(small$data))
  if (isTRUE(getOption("phyr.fast_refit", TRUE)) && !anyNA(map) &&
      length(map) == nrow(small$X) && length(map) == nrow(big$X) && nrow(Y) == length(map)) {
    rf.small <- pglmm_refitter(small)
    rf.big <- if (!is.null(rf.small)) pglmm_refitter(big)
  }
  if (!is.null(rf.small) && !is.null(rf.big)) {
    one <- function(k) {
      tryCatch({
        l0 <- suppressWarnings(rf.small(Y[, k]))
        l1 <- suppressWarnings(rf.big(Y[map, k]))
        max(2 * (l1 - l0), 0)
      }, error = function(e) conditionMessage(e))
    }
  } else one <- function(k) {
    d <- d0
    y <- rep(NA_real_, nrow(d))
    y[rows] <- if (binom && has.w) Y[, k] / size else Y[, k]
    d$.pglmm_ysim <- y
    if (binom) {
      d$.pglmm_size <- NA_real_
      d$.pglmm_size[rows] <- size
    }
    tryCatch({
      l0 <- logLik(suppressWarnings(pglmm_refit(small, formula = f.small, data = d)))
      l1 <- logLik(suppressWarnings(pglmm_refit(big, formula = f.big, data = d)))
      max(2 * (as.numeric(l1) - as.numeric(l0)), 0)
    }, error = function(e) conditionMessage(e))
  }
  ncores <- if (.Platform$OS.type == "windows") 1L else max(1L, as.integer(ncores))
  # (the statistics, or the messages of the errors of the refits)
  res <- if (ncores > 1) {
    parallel::mclapply(seq_len(nsim), one, mc.cores = ncores, mc.set.seed = FALSE)
  } else {
    lapply(seq_len(nsim), one)
  }
  # (mclapply() gives an object of class try-error for a failed job)
  failed <- !vapply(res, function(z) is.numeric(z) && length(z) == 1, TRUE)
  stat.sim <- rep(NA_real_, nsim)
  stat.sim[!failed] <- unlist(res[!failed])
  errs <- unique(vapply(res[failed], function(z) paste(as.character(z), collapse = " "), ""))
  first.err <- if (length(errs)) paste0(" The first error: ", trimws(errs[1]))
  # statistics of (about) 0, with differences of the log-likelihoods within
  # the tolerance of the optimizers, are 0: otherwise an observed statistic of
  # 1e-9 is compared with simulated ones of -1e-9 to 1e-9 (made 0)
  stat.sim[!is.na(stat.sim) & stat.sim < 1e-6] <- 0
  if (stat < 1e-6) stat <- 0
  ok <- !is.na(stat.sim)
  if (!any(ok)) stop("The models could not be fitted to any simulated data set.", first.err, call. = FALSE)
  if (mean(!ok) > 0.05) {
    warning("The models could not be fitted to ", sum(!ok), " of the ", nsim, " simulated data ",
            "sets (e.g. binary responses that are all 0 or all 1); they are left out of the ",
            "p-value.", first.err, call. = FALSE)
  }
  out <- list(
    stat = stat, df = tab$Df[2], p.chisq = tab[["Pr(>Chisq)"]][2],
    p.boot = (1 + sum(stat.sim[ok] >= stat)) / (sum(ok) + 1),
    nsim = nsim, n.failed = sum(!ok), stat.sim = stat.sim,
    # (with the ziformula of the models that have one)
    formulas = vapply(list(reduced = small, full = big), function(m) {
      paste0(deparse1(formula(m)), if (!is.null(m$ziformula)) paste0(", zi ", deparse1(m$ziformula)))
    }, "")
  )
  class(out) <- "pglmm_boot_LRT"
  out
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
#' `"zi~(Intercept)"`, ... (as `glmmTMB`).
#'
#' For models fitted with `bayes = TRUE`, the intervals are equal-tailed
#' credible intervals: for `level = 0.95`, those reported by INLA (`B.ci`,
#' `s2r.ci`, `s2n.ci` and `s2resid.ci`); for other levels, the quantiles of
#' the posterior marginals of the fixed effects and of the precisions of INLA.
#'
#' @param object A model fitted by [pglmm()] or [pglmm_compare()].
#' @param parm The parameters: names (the names of the fixed effects, and of
#'   the random terms as in [VarCorr()], e.g. `"1|sp__"`, and `"residual"`)
#'   or positions in the rows of the result; `"fixed"` for all the fixed
#'   effects, `"random"` for all the variances, `"zi"` for the coefficients of
#'   zero inflation. Default: all.
#' @param level The confidence level.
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
confint.communityPGLMM <- function(object, parm, level = 0.95, ...) {
  if (!is.null(list(...)$method)) {
    warning("method is not used: the intervals are Wald intervals for the fixed effects (and ",
            "the coefficients of zero inflation) and profile intervals for the variances (see ",
            "?confint.communityPGLMM).", call. = FALSE)
  }
  if (!is.numeric(level) || length(level) != 1 || level <= 0 || level >= 1) {
    stop("level must be a number between 0 and 1.", call. = FALSE)
  }
  bn <- rownames(object$B)
  if (is.null(bn)) bn <- colnames(object$X)
  B <- setNames(as.vector(object$B), bn)
  vc <- VarCorr(object)
  vnames <- rownames(vc)
  # the coefficients of zero inflation (bayes = FALSE)
  zc <- pglmm_zi_coefs(object)
  if (!is.null(zc)) names(zc$coef) <- paste0("zi~", names(zc$coef))
  znames <- names(zc$coef)
  all <- c(names(B), vnames, znames)
  if (missing(parm)) {
    parm <- all
  } else if (is.numeric(parm)) {
    if (any(parm < 1 | parm > length(all))) stop("parm must be between 1 and ", length(all), ".", call. = FALSE)
    parm <- all[parm]
  } else {
    parm <- unique(unlist(lapply(parm, function(z) {
      switch(z, fixed = names(B), random = vnames, zi = znames, z)
    })))
    bad <- setdiff(parm, all)
    if (length(bad)) {
      stop("Unknown parameters: ", paste(bad, collapse = ", "), ". Use one of: ",
           paste(all, collapse = ", "), ".", call. = FALSE)
    }
  }
  a <- (1 - level) / 2
  pct <- paste(format(100 * c(a, 1 - a), trim = TRUE, scientific = FALSE, digits = 3), "%")
  out <- matrix(NA_real_, length(parm), 2, dimnames = list(parm, pct))

  if (isTRUE(object$bayes)) {
    ci <- if (abs(level - 0.95) > 1e-8) {
      pglmm_bayes_ci(object, names(B), vnames, a)
    } else {
      rbind(as.matrix(object$B.ci), as.matrix(vc[, c("lower.CI", "upper.CI")]))
    }
    rownames(ci) <- all
    out[] <- ci[parm, , drop = FALSE]
    return(out)
  }

  fx <- intersect(parm, names(B))
  if (length(fx)) {
    se <- setNames(as.vector(object$B.se), names(B))
    z <- qnorm(1 - a)
    out[fx, ] <- cbind(B[fx] - z * se[fx], B[fx] + z * se[fx])
  }
  zx <- intersect(parm, znames)
  if (length(zx)) {
    se <- setNames(sqrt(diag(zc$cov)), znames)
    z <- qnorm(1 - a)
    out[zx, ] <- cbind(zc$coef[zx] - z * se[zx], zc$coef[zx] + z * se[zx])
  }
  rv <- intersect(parm, vnames)
  if (!length(rv)) return(out)
  prof <- pglmm_profile_fun(object)
  if (is.null(prof)) {
    message("Profile intervals of the variances are only available for models fitted with ",
            "bayes = FALSE and sparse = TRUE (gaussian) or method = \"Laplace\"; ",
            "they are NA here.")
    return(out)
  }
  cut <- qchisq(level, 1) / 2
  for (k in rv) out[k, ] <- pglmm_profile_ci(prof, k, cut)
  if (prof$env$better > 1e-4) {
    warning("The profile found a log-likelihood larger than that of the fit by ",
            signif(prof$env$better, 2), ": the fit may not be at the optimum.", call. = FALSE)
  }
  out
}

# Profile likelihood of the variances of a model fitted with sparse = TRUE
# (gaussian) or method = "Laplace": a list with the estimates v of the
# variances (named as the rows of VarCorr()), the log-likelihood ll0 at the
# estimates, and the function prof(k, value), the log-likelihood maximized over
# the other parameters with the variance(s) k at value (NULL if not available).
# The other parameters are optimized with pglmm_laplace_optim(), on the scales
# of the fits: variances multiplied by the scale factors of their terms, and
# for ML Laplace fits, the fixed effects divided by their standard errors.
pglmm_profile_fun <- function(object) {
  sp <- object$sparse
  if (is.null(sp) || is.null(sp$pre)) return(NULL)
  pre <- sp$pre
  vc <- VarCorr(object)
  vnames <- rownames(vc)
  sfa <- object$scale_factors
  sf <- ifelse(vnames %in% names(sfa), sfa[vnames], 1)
  sf[!is.finite(sf) | sf <= 0] <- 1
  names(sf) <- vnames
  v <- setNames(vc$Variance, vnames)

  if (identical(object$method, "Laplace")) {
    REML <- isTRUE(object$REML)
    lp <- pglmm_laplace_prep(pre, object$X, object$Y, object$size, object$family, sp$has.obs,
                             object$offset, wt = pglmm_laplace_wt(object), Zz = object$sparse$Zz)
    p <- lp$p
    tnames <- names(object$ss) # the terms in the order of the fit, then 1|obs
    nt <- length(tnames) - sp$has.obs
    st <- new.env(parent = emptyenv())
    st$beta <- st$beta0 <- as.vector(object$B)
    st$v <- rep(0, pre$q)
    st$o <- rep(0, nrow(object$X))
    phi0 <- if (lp$has.disp) pglmm_phi_of(object, lp)
    # all parameters y: (b for ML), the variances in the order of tnames, (phi)
    y0 <- c(if (!REML) as.vector(object$B), v[tnames], phi0)
    iv <- (if (REML) 0 else p) + seq_along(tnames)
    sc <- c(if (!REML) as.vector(object$B.se), 1 / sf[tnames], rep(1, lp$ndisp))
    sc[!is.finite(sc) | sc <= 0] <- 1
    lower <- c(if (!REML) rep(-Inf, p), rep(pglmm_var_lb, length(tnames)),
               if (lp$has.disp) lp$disp.lower)
    at <- new.env(parent = emptyenv())
    ll <- function(y) {
      par <- y
      par[iv] <- sqrt(pmax(y[iv], 0))
      at$y <- y
      pglmm_laplace_ll(par, lp, st, REML, fit.beta = REML, keep = at)
    }
    grad <- function(y) {
      if (!identical(at$y, y)) ll(y)
      out <- rep(NA_real_, length(y))
      if (is.null(at$md)) return(out)
      gr <- tryCatch(pglmm_laplace_grad(at$md, at$ss, lp, REML, REML, phi = at$phi),
                     error = function(e) NULL)
      if (is.null(gr)) return(out)
      if (!REML) out[seq_len(p)] <- gr$beta
      it <- seq_len(nt)
      out[iv[it]] <- gr$theta / (2 * at$ss[it])
      if (sp$has.obs) out[iv[nt + 1]] <- gr$s2
      if (lp$has.disp && !is.null(gr$phi)) out[length(out) - lp$ndisp + seq_len(lp$ndisp)] <- gr$phi
      out[!is.finite(out)] <- NA
      out
    }
    ivar <- setNames(iv, tnames)
  } else if (!is.null(object$samp_var)) {
    # known sampling variances (communityPGLMM.gaussian.sparse.sv()): all
    # parameters y are the variances of the terms, then the residual variance
    # (if any), with the fixed effects profiled out (pglmm_sv_eval())
    REML <- isTRUE(object$REML)
    n <- pre$n
    p <- pre$p
    tnames <- names(sp$theta)
    nt <- length(tnames)
    has.resid <- isTRUE(object$samp_var.resid)
    cx <- pglmm_x_cond(object$X)
    Y <- as.numeric(object$Y) - pglmm_offset(object)
    yc <- if (!is.na(cx$int)) mean(Y) else 0
    XY <- cbind(object$X %*% cx$A, Y - yc)
    w <- 1 / object$samp_var
    y0 <- c(v[tnames], if (has.resid) object$s2resid[[1]])
    sc <- c(1 / sf[tnames], if (has.resid) mean(object$samp_var))
    lower <- c(rep(pglmm_var_lb, nt), if (has.resid) 0)
    const <- -0.5 * (if (REML) n - p else n) * log(2 * pi) + (if (REML) cx$logdetA else 0)
    at <- new.env(parent = emptyenv())
    ll <- function(y) {
      at$y <- y
      at$ev <- NULL
      ss <- sqrt(pmax(y, 0))
      ev <- tryCatch(suppressWarnings(pglmm_sv_eval(ss, pre, w, XY, has.resid)),
                     error = function(e) NULL)
      LL <- pglmm_sparse_glmm_LL_value(ev, REML)
      if (is.null(ev) || LL >= 1e10) return(-Inf)
      at$ev <- ev
      const - LL
    }
    grad <- function(y) {
      if (!identical(at$y, y)) ll(y)
      out <- rep(NA_real_, length(y))
      ev <- at$ev
      if (is.null(ev)) return(out)
      g <- tryCatch(-pglmm_sparse_glmm_LL_grad(ev, pre, ev$XH, REML, has.resid),
                    error = function(e) NULL)
      if (is.null(g)) return(out)
      it <- seq_len(nt)
      out <- g
      out[it] <- g[it] / (2 * ev$th)
      out[!is.finite(out)] <- NA
      out
    }
    ivar <- setNames(seq_along(y0), c(tnames, if (has.resid) "residual"))
  } else if (identical(object$family, "gaussian") && is.null(object$method)) {
    REML <- isTRUE(object$REML)
    n <- pre$n
    p <- pre$p
    tnames <- names(sp$theta)
    nt <- length(tnames)
    s2e <- object$s2resid[[1]]
    # all parameters y: the variances of the terms (as s2r, s2n), then the
    # residual variance
    y0 <- c(v[tnames], s2e)
    sc <- c(1 / sf[tnames], s2e)
    lower <- c(rep(pglmm_var_lb, nt), 1e-8)
    m <- if (REML) n - p else n
    at <- new.env(parent = emptyenv())
    ll <- function(y) {
      s2 <- y[nt + 1]
      at$y <- y
      at$ev <- NULL
      if (!(s2 > 0)) return(-Inf)
      theta <- sqrt(pmax(y[seq_len(nt)], 0) / s2)
      # (CHOLMOD warns about matrices that are not positive definite, for
      # extreme values tried by the optimizer)
      ev <- tryCatch(suppressWarnings(pglmm_sparse_eval(theta, pre)), error = function(e) NULL)
      if (is.null(ev) || !is.finite(ev$rss)) return(-Inf)
      at$ev <- ev
      at$theta <- theta
      -0.5 * (m * log(2 * pi * s2) + ev$logdetV + ev$rss / s2 +
                (if (REML) ev$logdetXiVX else 0))
    }
    # from the gradient over theta = sqrt(v / s2) (pglmm_sparse_LL_grad())
    grad <- function(y) {
      if (!identical(at$y, y)) ll(y)
      out <- rep(NA_real_, length(y))
      if (is.null(at$ev)) return(out)
      s2 <- y[nt + 1]
      th <- at$theta
      gth <- tryCatch(-pglmm_sparse_LL_grad(th, pre, at$ev, REML, s2 = s2), error = function(e) NULL)
      if (is.null(gth)) return(out)
      out[seq_len(nt)] <- gth / (2 * th * s2)
      out[nt + 1] <- -0.5 * (m / s2 - at$ev$rss / s2^2) - sum(gth * th) / (2 * s2)
      out[!is.finite(out)] <- NA
      out
    }
    ivar <- setNames(c(seq_len(nt), nt + 1), c(tnames, "residual"))
  } else {
    return(NULL)
  }
  # the factorization of the fit, for the updates of the factorizations
  # (pglmm_sparse_factor()); fitted models do not keep it
  M <- pre$M
  M@factors <- list()
  pre$L <- Matrix::Cholesky(M, perm = TRUE, LDL = isTRUE(pre$ldl), super = !isTRUE(pre$ldl))
  if (identical(object$method, "Laplace")) lp$pre <- pre

  ll0 <- unname(ll(y0))
  env <- new.env(parent = emptyenv())
  env$better <- 0
  env$start <- list()
  # k can be several variances (all at value), e.g. for pglmm_profile_LRT()
  prof <- function(k, value) {
    j <- unname(ivar[k])
    key <- paste(k, collapse = "\r")
    free <- setdiff(seq_along(y0), j)
    y <- y0
    y[j] <- value
    if (!length(free)) { # no other parameter (e.g. REML with one term)
      r <- unname(ll(y))
      if (is.finite(r)) env$better <- max(env$better, r - ll0)
      return(r)
    }
    x0 <- env$start[[key]]
    if (is.null(x0)) x0 <- y0[free] / sc[free]
    f <- function(x) {
      y[free] <- x * sc[free]
      r <- ll(y)
      if (is.finite(r)) -r else Inf
    }
    g <- if (!is.null(grad)) {
      function(x) {
        y[free] <- x * sc[free]
        -grad(y)[free] * sc[free]
      }
    }
    o <- pglmm_laplace_optim(f, pmax(x0, lower[free] / sc[free]), lower[free] / sc[free],
                             list(rel.tol = 1e-10, eval.max = 500, iter.max = 500), grad = g)
    env$start[[key]] <- o$par
    r <- -unname(o$objective)
    if (is.finite(r)) env$better <- max(env$better, r - ll0)
    r
  }
  # the typical standard deviation of the terms, for the first steps of the
  # profiles of the variances estimated at zero; when all are at zero (it was
  # zero, and the intervals were [0, 0]), 1 on the scale of the link function
  # (Laplace fits) or the standard deviation of the response
  scale <- sqrt(mean(v[names(ivar)] * sf[names(ivar)]))
  if (!is.finite(scale) || scale <= 0) {
    scale <- if (identical(object$method, "Laplace")) 1 else stats::sd(as.vector(object$Y))
    if (!is.finite(scale) || scale <= 0) scale <- 1
  }
  list(v = v[names(ivar)], ll0 = ll0, prof = prof, env = env, sf = sf[names(ivar)],
       scale = scale)
}

# Profile likelihood interval of the variance k: the values where the profile
# log-likelihood is cut below the maximum. They are searched on the scale of
# standard deviations, as the roots of zeta = sqrt(drop) - sqrt(cut) (drop:
# the decrease of the profile log-likelihood), which is nearly linear in the
# standard deviation (as the profiles of lme4): from the estimate, steps
# extrapolated from the slope of zeta (the first one a tenth of the estimate,
# or for an estimate of zero, a tenth of the typical standard deviation of the
# term) until zeta > 0, then uniroot(). The lower limit is zero when the
# profile at zero is above the cut.
pglmm_profile_ci <- function(prof, k, cut) {
  s.hat <- sqrt(max(prof$v[[k]], 0))
  zeta <- function(s) {
    val <- if (s <= 0) pglmm_var_lb else s^2
    sqrt(max(prof$ll0 - prof$prof(k, val), 0)) - sqrt(cut)
  }
  step0 <- if (s.hat > 0) s.hat / 10 else 0.1 * prof$scale / sqrt(prof$sf[[k]])
  tol <- 1e-4 * max(s.hat, step0)
  limit <- function(dir) {
    a <- s.hat
    za <- -sqrt(cut)
    step <- step0
    for (i in 1:60) {
      b <- max(a + dir * step, 0)
      zb <- zeta(b)
      if (!is.finite(zb)) return(NA_real_)
      if (zb > 0) {
        r <- tryCatch(stats::uniroot(zeta, sort(c(a, b)), f.lower = if (dir > 0) za else zb,
                                     f.upper = if (dir > 0) zb else za, tol = tol)$root,
                      error = function(e) NA_real_)
        return(r)
      }
      if (b == 0) return(0)
      # the next step: 1.2 times the distance to the root extrapolated from
      # the slope of zeta, between 1 and 10 times the previous step
      slope <- (zb - za) / abs(b - a)
      step <- if (slope > 0) min(max(1.2 * -zb / slope, step), 10 * step) else 2 * step
      a <- b
      za <- zb
    }
    NA_real_
  }
  lo <- if (s.hat > 0) limit(-1) else 0
  c(lo, limit(1))^2
}

# Equal-tailed credible intervals (probability a in each tail) of the fixed
# effects (bnames) and the variances (vnames, as in VarCorr()) of a model
# fitted with bayes = TRUE, from the posterior marginals of the fixed effects
# and of the log precisions, INLA's internal scale (the quantiles of a
# variance are exp(-those of its log precision); the marginals of the
# precisions are inaccurate in their tails near zero)
pglmm_bayes_ci <- function(object, bnames, vnames, a) {
  fit <- object$inla.model
  mh <- fit$internal.marginals.hyperpar
  if (is.null(object$hyper.terms) || is.null(mh) ||
      length(fit$marginals.fixed) != length(bnames)) {
    stop("This fit has 95% credible intervals only (fitted by phyr 1.9.7 or earlier); refit the ",
         "model for other levels.", call. = FALSE)
  }
  fx <- t(vapply(fit$marginals.fixed, function(mg) INLA::inla.qmarginal(c(a, 1 - a), mg), c(0, 0)))
  vr <- t(vapply(vnames, function(v) {
    k <- match(v, object$hyper.terms)
    if (is.na(k)) return(c(NA_real_, NA_real_))
    exp(-INLA::inla.qmarginal(c(1 - a, a), mh[[k]]))
  }, c(0, 0)))
  rbind(fx, vr)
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
# of 1|sp and 1|sp__, nearly confounded), and the fit then sometimes reaches
# another one than a refit from the call (1 of 100 simulated data sets of a
# gaussian model of 300 species), so they are not the default.

# A function of a new response y (for the rows of object$data, in their order;
# the numbers of successes for binomial models) that returns the maximized
# log-likelihood of the model refitted to y (an error if it cannot be fitted).
# NULL if the model is not supported, which is then refitted from its call:
# fits without the sparse code, with bayes = TRUE, by PQL, with a
# derivative-free optimizer, or by earlier versions of phyr. start: the
# starting values of the variances, those of the fit ("default") or its
# estimates ("fit", with variances at or near zero from the default).
pglmm_refitter <- function(object, start = c("default", "fit")) {
  start <- match.arg(start)
  sp <- object$sparse
  if (isTRUE(object$bayes) || is.null(sp$pre) || is.null(sp$sf) || is.null(sp$control)) {
    return(NULL)
  }
  # the symbolic factorization (and the positions of the entries of M^-1 of
  # the gradients), once
  pre <- pglmm_sparse_with_L(sp$pre)
  REML <- isTRUE(object$REML)
  ctl <- sp$control
  X <- object$X
  n <- nrow(X)
  p <- ncol(X)
  if (!is.null(object$samp_var)) {
    # known sampling variances (pglmm_sv_optim())
    has.resid <- isTRUE(object$samp_var.resid)
    # (with start = "fit", variances at or near zero start from their mean)
    v <- c(unname(sp$theta)^2, if (has.resid) as.numeric(object$s2resid))
    s2.init <- if (start == "fit") ifelse(v < 1e-4 * max(v), mean(v), v) else object$s2.init
    off <- pglmm_offset(object)
    return(function(y) {
      y <- as.numeric(y)
      if (length(y) != n || anyNA(y)) stop("the response must have one value for each row of the fit")
      pglmm_sv_optim(pre, X, y - off, object$samp_var, sp$sf, sp$pairs, REML, has.resid, s2.init,
                     ctl$reltol, ctl$maxit)$logLik
    })
  }
  if (identical(object$family, "gaussian") && is.null(object$method)) {
    if (!ctl$optimizer %in% c("nlminb", "lbfgs")) return(NULL)
    # (scaled) variances at or near zero start from the default (1) instead:
    # pglmm_optim_corners() checks for a better optimum inside only the
    # variances that do not start at zero
    v0 <- unname(sp$theta)^2 * sp$sf
    s2.init <- ifelse(v0 < 1e-4, 1, v0) / sp$sf
    if (start == "default") s2.init <- object$s2.init # (NULL: the default of the fit)
    const <- -0.5 * (if (REML) n - p else n) * log(2 * pi)
    off <- pglmm_offset(object) # (the model is fitted to y - offset)
    function(y) {
      y <- as.numeric(y)
      if (length(y) != n || anyNA(y)) stop("the response must have one value for each row of the fit")
      pr <- pglmm_sparse_set_y(pre, X, y - off)
      op <- pglmm_sparse_gaussian_optim(pr, sp$sf, sp$pairs, REML, s2.init, ctl$reltol, ctl$maxit)
      const - op$LL
    }
  } else if (identical(object$method, "Laplace")) {
    family <- object$family
    size <- object$size
    has.obs <- isTRUE(sp$has.obs)
    wt <- pglmm_laplace_wt(object)
    B.init <- matrix(as.numeric(object$B), ncol = 1)
    lp0 <- pglmm_laplace_prep(pre, X, object$Y, size, family, has.obs, object$offset, wt = wt,
                              Zz = object$sparse$Zz)
    q <- lp0$nt + has.obs
    if (length(sp$sf) != q || length(object$ss) != q) return(NULL)
    lower <- c(rep(pglmm_var_lb, q), if (lp0$has.disp) lp0$disp.lower)
    # variances at or near zero start from the default (0.25) instead (see above)
    v0 <- unname(object$ss)^2 * sp$sf
    s20 <- c(ifelse(v0 < 1e-4 * 0.25, 0.25, v0), sp$phi)
    if (start == "default") {
      # the starting values of the fit (s2.init: on the scale of the
      # standardized matrices)
      s0 <- if (length(object$s2.init) == q) object$s2.init * sp$sf else rep(0.25, q)
      s20 <- c(s0, sp$phi)
    }
    if (length(s20) != length(lower)) return(NULL)
    s20 <- pmax(s20, lower)
    function(y) {
      y <- as.numeric(y)
      if (length(y) != n || anyNA(y)) stop("the response must have one value for each row of the fit")
      lp <- pglmm_laplace_prep(pre, X, y, size, family, has.obs, object$offset, wt = wt,
                               Zz = object$sparse$Zz)
      lp$spec$check(y, size)
      fit <- pglmm_laplace_fit(lp, sp$sf, sp$pairs, s20, B.init, REML, ctl$reltol, ctl$maxit,
                               cov = FALSE)
      fit$LL
    }
  } else {
    NULL
  }
}
