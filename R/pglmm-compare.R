#' Phylogenetic Generalized Linear Mixed Model for Comparative Data
#' 
#' `pglmm_compare` fits regressions of phylogenetic comparative data (one observation
#' per species) for all the families of [pglmm()] (gaussian, binomial, poisson, negative
#' binomial, Gamma, beta, beta-binomial and zero-inflated), estimating regression
#' coefficients with approximate standard errors. It simultaneously estimates the strength of phylogenetic signal in the
#' residuals and gives an approximate likelihood ratio test for the
#' hypothesis that there is no signal (returned as `LRT`, see Details). Therefore, when
#' applied without predictor (independent) variables, it gives a test for phylogenetic signal. 
#' `pglmm_compare` is a wrapper for `pglmm` tailored for comparative data in
#' which each value of the response (dependent) variable corresponds to a single tip
#' on a phylogenetic tree. If there are multiple measures for each species, `pglmm`
#' will be helpful.
#' 
#' `pglmm_compare` in the package `phyr` is similar to `binaryPGLMM` in 
#' the package `ape`, although it has much broader functionality, including
#' accepting more than just binary data, implementing Bayesian analyses, etc.
#' 
#' For non-Gaussian data, the function estimates parameters for the model
#' 
#' \deqn{Pr(Y = 1) = \theta } \deqn{\theta = inverse.link(b0 + b1 * x1 + b2 * x2 + \dots
#' + \epsilon)} \deqn{\epsilon ~ Gaussian(0, s2 * V) }
#' 
#' where \eqn{V} is a covariance matrix derived from a phylogeny
#' (typically under the assumption of Brownian motion evolution). Although
#' mathematically there is no requirement for \eqn{V} to be ultrametric,
#' forcing \eqn{V} into ultrametric form can aid in the interpretation of the
#' model. This is especially true for binary data, because in regression for
#' binary dependent variables, only the off-diagonal elements (i.e., covariances)
#' of matrix \eqn{V} are biologically meaningful (see Ives & Garland 2014).
#' The function converts a phylo tree object into a covariance matrix,
#' and standardizes it as set by `standardize_cov` (see [pglmm()]): by default
#' (`"diag"`), to a mean diagonal of one (for an ultrametric tree, its
#' correlation matrix), so that `s2` is the phylogenetic variance of an average
#' species, on the same scale as `s2resid`; `"det"` (the default before phyr
#' 1.9.7) gives a determinant of one, as in `ape::binaryPGLMM()`. Although mathematically
#' not required, it is a very good idea to standardize the predictor
#' (independent) variables to have mean 0 and variance 1. This will make the
#' function more robust and improve the interpretation of the regression
#' coefficients. 
#' 
#' For Gaussian data, the function estimates parameters for the model
#' 
#' \deqn{Y = b0 + b1 * x1 + b2 * x2 + \dots + \epsilon)} 
#' \deqn{\epsilon ~ Gaussian(0, s2 * V + s2resid * I) }
#' 
#' where \eqn{s2resid * I} gives the non-phylogenetic residual variance. Note that this
#' is equivalent to a model with Pagel's lambda transformation.
#'
#' @details
#' `pglmm_compare(Y ~ X, data = data, phy = phy)` fits the same model as
#' `pglmm(Y ~ X + (1 | sp__), data = data, cov_ranef = list(sp = phy))` with a
#' column `sp` of species (the row names of `data`), but without the
#' non-phylogenetic random term `(1 | sp)` that `pglmm()` adds with
#' `(1 | sp__)`: with one row per species, that term would be confounded with
#' the residual variance (gaussian data) or with the observation-level random
#' term (binomial and poisson data). The phylogenetic random term is named
#' `1|sp__` in the output of methods such as [VarCorr()] and [ranef()]. (If
#' `data` already has a column `sp` that is not the species, the column
#' `species` or `.sp` is used instead; its name is in `sp_var`.)
#'
#' The returned object has class `c("pglmm_compare", "communityPGLMM")`, so
#' the methods for models fitted by [pglmm()] can be used: [fixef()],
#' [ranef()] (the estimates of the phylogenetic random effect of each species,
#' with `condVar = TRUE` for their standard deviations), [VarCorr()],
#' [fitted()], [residuals()], [predict()] (with `newdata`, the species are
#' the row names of `newdata`), [simulate()], [logLik()] and [AIC()]
#' (`bayes = FALSE`), [pglmm_profile_LRT()] and [pglmm_iV()].
#'
#' **Test of phylogenetic signal.** For models fitted with `bayes = FALSE`,
#' the element `LRT` is `pglmm_profile_LRT(fit, re.number = 1)`: a likelihood
#' ratio test of the hypothesis that the phylogenetic variance `s2` is zero. `LR` is
#' twice the difference between the log-likelihood of the fit and that of the model
#' with `s2 = 0`. For gaussian models fitted with `sparse = TRUE` and the other families
#' fitted with `method = "Laplace"` (the defaults), the other parameters are estimated again
#' with `s2 = 0` (`method = "profile"`); for gaussian models with `sparse = FALSE` and PQL
#' fits, the test is conditional on their estimates (`method = "conditional"`; the residual
#' variance of gaussian models is estimated again). As `s2 = 0` is on the boundary of the parameter space, the
#' p-value `Pr` is half of the p-value of a chi-square distribution with one
#' degree of freedom. For the families other than gaussian, the log-likelihood is
#' the Laplace approximation of the log-likelihood (with `method = "Laplace"`,
#' the default, and the only method for the families other than binomial and poisson) or the approximate log-likelihood of the penalized
#' quasi-likelihood fit (with `method = "PQL"`). It is printed by [summary()].
#'
#' **Binary and count data.** With `method = "Laplace"` (the default), binomial and
#' poisson models are fitted with the Laplace approximation of the likelihood
#' instead of penalized quasi-likelihood (PQL), which underestimates the
#' phylogenetic variance (and with it the phylogenetic signal) for binary data;
#' see the argument `method` of [pglmm()]. The estimates are then the same as
#' those of `glmmTMB()` with a phylogenetic covariance matrix (`propto()`).
#'
#' **Large phylogenies.** With `sparse = TRUE`, the model is fitted with the
#' sparse precision matrix of the phylogeny (including its internal nodes)
#' instead of the dense covariance matrix of the species; the likelihood is
#' the same, but time and memory grow about linearly with the number of
#' species, so data with tens of thousands of species can be fitted. See the
#' argument `sparse` of [pglmm_control()] for details. The covariance matrix
#' `vcv.phy` is then not formed (it is `NULL`); the same with `method = "Laplace"`.
#' 
#' @param formula A two-sided linear formula object describing the
#'   fixed-effects of the model; for example, Y ~ X. Binomial data can be either 
#'   presence/absence, or a two-column array of 'successes' and 'failures'. 
#'   The phylogenetic random term is added automatically; the formula must not
#'   have random terms. Offsets (e.g. \code{+ offset(log(area))}) are supported for
#'   gaussian models, with \code{method = "Laplace"} and with \code{bayes = TRUE} (not with
#'   \code{method = "PQL"}).
#' @param data A data frame containing the variables named in formula. It must have
#' the tip labels of the phylogeny as row names; if they are not in the same order,
#' the model is fitted with the rows in the order of the tip labels (the element `data` of
#' the fit), but [fitted()], [residuals()], [predict()] (without `newdata`), [simulate()] and
#' [model.frame()] give their values in the order of the rows of `data`, named by species.
#' Rows with missing values in the response, the predictors or the weights are
#' dropped, with their species from the phylogeny, and with a message.
#' @param family Either "gaussian" for a Linear Mixed Model, or "binomial", "poisson",
#'   "nbinomial" (negative binomial), "Gamma", "beta", "ordbeta", "betabinomial", "ordinal", "tweedie", "hurdle.Gamma", "zeroinflated.poisson",
#'   "zeroinflated.nbinomial" or "zeroinflated.binomial" for Generalized Linear Mixed Models,
#'   as a character string or a family object (e.g. \code{binomial(link = "probit")}, or
#'   \code{glmmTMB::nbinom2()} for "nbinomial", as for [pglmm()]); all are
#'   available with \code{bayes = FALSE} and \code{bayes = TRUE}. See the argument \code{family}
#'   of [pglmm()] for the links and the parameters of each family.
#'   Binomial data can be either presence/absence, a two-column array of 'successes' and
#'   'failures', or proportions with the numbers of trials as \code{weights}.
#'   The zero-inflated families add a zero inflation parameter, the probability that the
#'   response is an extra zero; the rest of the parameters of the model then reflect the
#'   "non-zero" part of the model.
#' @param phy A phylogenetic tree as an object of class "phylo".
#' @param add.obs.re Whether to add an observation-level random term `1|obs`
#'   for Poisson data and binomial data with more than one trial, zero-inflated or not (a
#'   non-phylogenetic variance, which accounts for overdispersion). The default
#'   is \code{TRUE}, as in \code{pglmm()}: without it, overdispersion is absorbed
#'   by the phylogenetic variance, which inflates the phylogenetic signal and its
#'   test. It is not used for gaussian data (the residual variance plays this
#'   role) or binary data. Earlier versions ignored this argument, so set
#'   \code{add.obs.re = FALSE} to get their estimates.
#' @param bayes Whether to fit a Bayesian version of the PGLMM using \code{r-inla} (see the
#'   argument \code{bayes} of [pglmm()] for when to use it).
#' @param method For binomial and poisson data, \code{"Laplace"} (default since
#'   phyr 1.5.0) or \code{"PQL"} (the default of earlier versions): see Details and
#'   [pglmm()]. The other families (negative binomial, Gamma, beta, beta-binomial and the
#'   zero-inflated ones) are always fitted with \code{"Laplace"}.
#' @inheritParams pglmm
#' @return An object of class \code{c("pglmm_compare", "communityPGLMM")}: all
#'   the elements returned by [pglmm()] (see its Value section), and:
#' \item{formula}{the formula for fixed effects, as given}
#' \item{phy}{the phylogeny, with the tips not in the data dropped, and with its branch lengths on the
#'   scale of the standardized covariance matrix (see `standardize_cov`), so that `s2n` times
#'   `ape::vcv(fit$phy)` is the estimated phylogenetic covariance matrix}
#' \item{vcv.phy}{a list with the (standardized) covariance matrix of the species
#'   in the order of the rows of the data, \code{covar}; \code{NULL} with \code{sparse = TRUE}}
#' \item{LRT}{for \code{bayes = FALSE}, the test of phylogenetic signal: a list with the
#'   likelihood ratio statistic \code{LR} (twice the difference of the log-likelihoods),
#'   \code{df}, the p-value \code{Pr} and \code{method} (see Details)}
#' \item{sp_var}{the name of the column of species added to the data}
#' The elements most often used are:
#' \item{B, B.se, B.cov, B.zscore, B.pvalue}{estimates of the regression
#'   coefficients, their approximate standard errors, covariance matrix, Z scores and p-values
#'   (if \code{bayes = TRUE}, \code{B.se} and \code{B.cov} are the posterior standard deviations
#'   and covariance matrix, and \code{B.zscore} and \code{B.pvalue} are \code{NULL}). The standard
#'   errors include the uncertainty of the estimated variances}
#' \item{B.cov.given}{the covariance matrix of the regression coefficients given the variances (gaussian
#'   models and \code{method = "PQL"}, with \code{bayes = FALSE}), as those of \code{nlme} and \code{phylolm}}
#' \item{B.ci}{credible intervals of the regression coefficients if \code{bayes = TRUE}}
#' \item{s2n}{the phylogenetic variance \code{s2} (and the variance of \code{1|obs} if
#'   \code{add.obs.re = TRUE})}
#' \item{s2resid}{for gaussian data, the residual variance}
#' \item{s2n.ci, s2resid.ci}{credible intervals of the variances if \code{bayes = TRUE}}
#' \item{logLik, AIC, BIC}{the (restricted, if \code{REML = TRUE}) log-likelihood and the
#'   information criteria; with \code{bayes = TRUE}, \code{logLik} is the marginal
#'   log-likelihood, and \code{DIC} and \code{WAIC} are returned}
#' \item{H, mu, Y, X}{residuals, predicted mean values (binomial and poisson data),
#'   response and design matrix, as in [pglmm()]}
#' \item{convcode, niter}{convergence code and number of iterations of the optimizer}
#' \item{inla.model}{the model fitted by \code{inla}, if \code{bayes = TRUE}}
#' 
#' @author Anthony R. Ives
#' 
#' @seealso \code{\link{pglmm}}; package \pkg{ape} and its function \code{binaryPGLMM};
#' package \pkg{phylolm} and its function \code{phyloglm}; package \pkg{MCMCglmm}
#' 
#' @references Ives, A. R. and Helmus, M. R. (2011) Generalized linear mixed
#' models for phylogenetic analyses of community structure. \emph{Ecological
#' Monographs}, \bold{81}, 511--525.
#' 
#' Ives, A. R. and Garland, T., Jr. (2014) Phylogenetic regression for binary
#' dependent variables. Pages 231--261 \emph{in} L. Z. Garamszegi, editor.
#' \emph{Modern Phylogenetic Comparative Methods and Their Application in
#' Evolutionary Biology}. Springer-Verlag, Berlin Heidelberg.
#' 
#' @keywords regression
#' @rdname pglmm_compare
#' @export
#' @examples
#' 
#' ## Illustration of `pglmm_compare` with simulated data
#' 
#' # Generate random phylogeny
#' 
#' library(ape)
#' 
#' n <- 100
#' phy <- compute.brlen(rtree(n=n), method = "Grafen", power = 1)
#' 
#' # Generate random data and standardize to have mean 0 and variance 1
#' X1 <- rTraitCont(phy, model = "BM", sigma = 1)
#' X1 <- (X1 - mean(X1))/var(X1)
#' 
#' # Simulate binary Y
#' sim.dat <- data.frame(Y = array(0, dim = n), X1 = X1, row.names = phy$tip.label)
#' sim.dat$Y <- ape::binaryPGLMM.sim(Y ~ X1, phy = phy, data=sim.dat, s2 = 1,
#'                              B = matrix(c(0, .25), nrow = 2, ncol = 1), 
#'                              nrep = 1)$Y
#' 
#' # Fit model
#' fit <- pglmm_compare(Y ~ X1, family = "binomial", phy = phy, data = sim.dat)
#' fit
#'
#' # test of phylogenetic signal (also printed above)
#' fit$LRT
#' # methods of pglmm() models
#' fixef(fit)
#' VarCorr(fit)
#' head(ranef(fit, condVar = TRUE)[["1|sp__"]])
#' predict(fit, newdata = sim.dat[1:3, ], type = "response")
#'
#' # the same model fitted by PQL with the dense covariance matrix (the defaults
#' # before phyr 1.5.0; PQL underestimates the phylogenetic variance of binary data)
#' fit_pql <- pglmm_compare(Y ~ X1, family = "binomial", phy = phy, data = sim.dat,
#'                          method = "PQL", sparse = FALSE)
#' cbind(Laplace = fit$B[, 1], PQL = fit_pql$B[, 1])
#'
#' # restricted maximum likelihood estimates, whose variances are less biased
#' fit_reml <- pglmm_compare(Y ~ X1, family = "binomial", phy = phy, data = sim.dat,
#'                           REML = TRUE)
#' fit_reml
#'
#' # Compare with `binaryPGLMM`, whose s2 is on the scale of a covariance matrix
#' # with a determinant of one (standardize_cov = "det")
#' ape::binaryPGLMM(Y ~ X1, phy = phy, data = sim.dat)
#' 
#' # Compare with `phyloglm`
#' if (requireNamespace("phylolm", quietly = TRUE)) {
#'   summary(phylolm::phyloglm(Y ~ X1, phy = phy, data = sim.dat))
#' }
#'
#' # Compare with `glm` that does not account for phylogeny
#' summary(glm(Y ~ X1, data = sim.dat, family = "binomial"))
#'
pglmm_compare <- function(formula, family = "gaussian", data = list(), phy, REML = FALSE,
                          add.obs.re = TRUE, verbose = FALSE, bayes = FALSE,
                          prior = "pc.prior.auto", prior_alpha = 0.1, prior_mu = 1,
                          standardize_cov = c("diag", "det", "none"),
                          method = c("Laplace", "PQL"), weights = NULL, na.action = NULL,
                          subset = NULL, contrasts = NULL, samp_var = NULL, offset = NULL,
                          control = pglmm_control(), ...) {
  dots <- list(...)
  control <- pglmm_control_merge(control, dots, names(formals()),
                                 not.used = c("sparse_method", "bayes_nested_matrix_as_list"))
  # method is matched by pglmm_fit() ("Laplace" for the families without PQL)
  if (!inherits(phy, "phylo")) phyr_abort("phy must be a phylogeny with class 'phylo'.")
  pglmm_check_dup_labels(phy, "sp", "phy")
  # a formula given as a string, in the environment of the call (before the
  # check of its random terms, which findbars() does not find in a string)
  if (is.character(formula) && length(formula) == 1) formula <- stats::as.formula(formula, env = parent.frame())
  pglmm_check_two_sided(formula)
  if (!is.null(reformulas::findbars(formula))) {
    phyr_abort("The formula of pglmm_compare() has fixed effects only: the phylogenetic random term ",
               "is added automatically. Use pglmm() for models with other random terms.")
  }
  family <- pglmm_family_name(family) # (stops when the data are given as family)
  na.action <- pglmm_na_action_arg(na.action)
  data <- as.data.frame(data) # in case of tibbles
  # (the species are the row names of data: without them, all the tips were
  # dropped from phy, with an error about cov_ranef)
  if (!nrow(data) || !ncol(data)) {
    phyr_abort("pglmm_compare() needs data, with one row per species, named as the tips of phy.")
  }
  wexpr <- substitute(weights)
  formula.env <- pglmm_formula_env(formula, parent.frame()) # (the environment of the formula)
  data <- pglmm_add_weights(data, wexpr, formula.env,
                            function() weights)
  # known sampling variances (pglmm()): the phylogenetic term and the residual
  # (unless add.obs.re = FALSE), with absolute variances, whose starting values
  # are by default those of pglmm() (not s2.init = 1)
  vexpr <- substitute(samp_var)
  data <- pglmm_add_samp_var(data, vexpr, formula.env,
                             function() samp_var)
  if (is.null(pglmm_samp_var(data)) && "s2.init" %nin% attr(control, "given")) control$s2.init <- 1
  oexpr <- substitute(offset)
  offset.info <- pglmm_add_offset(formula, data, oexpr, formula.env,
                         function() offset)
  formula.given <- if (isTRUE(offset.info$added)) formula
  formula <- offset.info$formula
  data <- offset.info$data
  # covariates of the environment of the formula, as columns of data before
  # its rows are resorted (they were used in their own order, that of the rows
  # of data as given, when the rows were resorted to match the phylogeny)
  data <- pglmm_add_env_vars(formula, data)
  sexpr <- substitute(subset)
  rn0 <- rownames(data)
  data <- pglmm_subset(data, sexpr, formula.env, function() subset,
                       formula)
  # (the species left out by subset are dropped from phy without the warning
  # below)
  gone <- intersect(setdiff(rn0, rownames(data)), phy$tip.label)
  if (length(gone)) phy <- ape::drop.tip(phy, gone)
  sp <- rownames(data)
  # the order of the rows of the data: residuals(), fitted(), predict() and
  # simulate() give their values in this order (the fit uses that of the tips)
  sp_order <- sp
  miss <- setdiff(sp, phy$tip.label)
  if (length(miss)) {
    phyr_abort(length(miss), " of the ", length(sp), " species (the row names of data) ",
               if (length(miss) > 1) "are" else "is", " not in phy: ", ps_some(miss), if (length(miss) <= 5) ".",
               ps_label_hint(miss, phy$tip.label),
               "\nDrop these rows from the data, or give a phylogeny that has them.")
  }
  if (length(setdiff(phy$tip.label, sp))) {
    phyr_warn("Drop species from phy that are not in the row names of data",
              class = "phyr_warning_species_dropped")
    phy <- ape::keep.tip(phy, sp)
  }
  # the rows in the order of the tips for the fit (sp_order keeps that of the
  # data for the results)
  if (any(sp != phy$tip.label)) {
    data <- data[match(phy$tip.label, sp), , drop = FALSE]
  }

  # rows with missing values in the response or the predictors are not used
  # (as in pglmm()): drop them here, with their tips
  ok <- pglmm_complete_rows(formula, data, character(0))
  pglmm_na_message(ok, formula, data,
                   extra = paste0(" (", if (sum(!ok) > 1) "their species were" else "its species was",
                                  " dropped from the phylogeny)"), na.action = na.action)
  if (!all(ok)) {
    data <- data[ok, , drop = FALSE]
    phy <- ape::keep.tip(phy, rownames(data))
  }

  # the species of each row, as the grouping variable of the phylogenetic term
  # (1 | sp__), fitted without the non-phylogenetic term (1 | sp) that pglmm()
  # adds (it would be confounded with the residual variance)
  sp_var <- pglmm_compare_sp_var(data)
  data[[sp_var]] <- rownames(data)
  fm <- formula
  fm[[3]] <- call("+", formula[[3]], call("(", call("|", 1, as.name(paste0(sp_var, "__")))))
  cov_ranef <- list(phy)
  names(cov_ranef) <- sp_var

  z <- do.call(pglmm_fit, c(list(
    formula = fm, data = data, family = family, cov_ranef = cov_ranef, REML = REML,
    add.obs.re = add.obs.re, verbose = verbose, bayes = bayes, prior = prior,
    prior_alpha = prior_alpha, prior_mu = prior_mu, standardize_cov = standardize_cov,
    phylo_only = TRUE, method = method, contrasts = contrasts
  ), pglmm_control_args(control)), quote = TRUE)

  # fields of earlier versions
  z$formula <- formula
  z$fixed.info <- tryCatch(pglmm_fixed_info(z), error = function(e) NULL)
  z$phy <- pglmm_compare_scale_phy(phy, z$scale_factors[[1]])
  z$sp_var <- sp_var
  z$sp_order <- sp_order[sp_order %in% rownames(data)]
  # (the species not used, in the order of the rows of the data given)
  z$na.action <- pglmm_na_store(na.action, NULL, rownames(data), rows = sp_order)
  # the covariance matrix of the species in the data (not formed with sparse = TRUE)
  re.first <- z$random.effects[[1]]
  z$vcv.phy <- if (length(re.first) == 1) list(covar = re.first[[1]]) # shares memory, no copy
  z$H <- as.matrix(z$H)
  if (!bayes) {
    # test of phylogenetic signal: the phylogenetic term is the first parameter
    z$LRT <- tryCatch(pglmm_profile_LRT(z, re.number = 1, cpp = control$cpp), error = function(e) {
      phyr_warn("The test of phylogenetic signal failed: ", conditionMessage(e))
      NULL
    })
  }
  z$formula.given <- formula.given
  z$call <- pglmm_store_call(match.call(), environment(),
                             c(list(weights = wexpr, subset = sexpr, samp_var = vexpr, offset = oexpr), dots))
  class(z) <- c("pglmm_compare", "communityPGLMM", "pglmm")
  pglmm_boundary_message(z)
  z
}

# The phylogeny with its branch lengths on the scale of the covariance matrix used
# in the fit, whose mean diagonal is scale.factor (the first term is the
# phylogenetic one): rr2::R2_resid() multiplies the branch lengths of fit$phy by
# the phylogenetic variance, and depended on their units
pglmm_compare_scale_phy <- function(phy, scale.factor) {
  depth <- mean(ape::node.depth.edgelength(phy)[seq_along(phy$tip.label)])
  ratio <- scale.factor / depth
  if (is.finite(ratio) && ratio > 0) phy$edge.length <- phy$edge.length * ratio
  phy
}

# name of the column of species added to the data by pglmm_compare(): "sp",
# unless the data already have a different column with this name
pglmm_compare_sp_var <- function(data) {
  for (v in c("sp", "species", ".sp")) {
    if (v %nin% names(data) || identical(as.character(data[[v]]), rownames(data))) return(v)
  }
  i <- 1
  while (paste0(".sp", i) %in% names(data)) i <- i + 1
  paste0(".sp", i)
}

#' @rdname pglmm_compare
#' @method predict pglmm_compare
#' @param object A fitted model with class pglmm_compare.
#' @param newdata An optional data frame of species to predict for, as for
#'   [predict.communityPGLMM()]. The species are the row names of `newdata` (or
#'   its column `sp`), which must be tip labels of `phy`; with `re.form = NA`,
#'   they are not needed.
#' @param ... Additional arguments passed to [predict.communityPGLMM()].
#' @export
predict.pglmm_compare <- function(object, newdata = NULL, ...) {
  if (!is.null(newdata)) {
    return(predict.communityPGLMM(object, newdata = pglmm_compare_newdata(object, newdata), ...))
  }
  p <- predict.communityPGLMM(object, newdata = NULL, ...)
  p <- if (is.list(p) && !is.data.frame(p)) lapply(p, pglmm_compare_reorder, object = object)
  else pglmm_compare_reorder(object, p)
  # (NA for the species with missing values, with na.action = na.exclude)
  pglmm_napad(object, p)
}

#' @rdname pglmm_compare
#' @method residuals pglmm_compare
#' @export
residuals.pglmm_compare <- function(object, ...) {
  pglmm_napad(object, pglmm_compare_reorder(object, NextMethod()))
}

#' @rdname pglmm_compare
#' @method fitted pglmm_compare
#' @export
fitted.pglmm_compare <- function(object, ...) {
  pglmm_napad(object, pglmm_compare_reorder(object, NextMethod()))
}

#' @rdname pglmm_compare
#' @method simulate pglmm_compare
#' @param nsim,seed As for [simulate.communityPGLMM()].
#' @export
simulate.pglmm_compare <- function(object, nsim = 1, seed = NULL, ...) {
  dot.args <- list(...)
  if (!is.null(dot.args$newdata)) {
    # the species of newdata are its row names, as for predict() (it failed
    # with "newdata does not have the variables of the random term"); the
    # rows of the simulations are named as those of newdata
    newdata.used <- pglmm_compare_newdata(object, dot.args$newdata)
    dot.args$newdata <- newdata.used
    sim <- do.call(simulate.communityPGLMM, c(list(object, nsim = nsim, seed = seed), dot.args))
    if (is.null(rownames(sim)) || nrow(sim) == nrow(newdata.used)) rownames(sim) <- rownames(newdata.used)
    return(sim)
  }
  sim <- NextMethod()
  out <- pglmm_napad(object, pglmm_compare_reorder(object, sim))
  attr(out, "seed") <- attr(sim, "seed")
  out
}

# The column of the species in the data of a pglmm_compare() fit: "sp", or another name when the
# data given have a column sp (pglmm_compare_sp_var())
pglmm_sp_var <- function(object) if (is.null(object$sp_var)) "sp" else object$sp_var

# newdata of pglmm_compare() fits: the species of the rows (the grouping
# variable of the phylogenetic term) from the row names, if not given
pglmm_compare_newdata <- function(object, newdata) {
  newdata <- as.data.frame(newdata)
  v <- pglmm_sp_var(object)
  if (v %nin% names(newdata)) newdata[[v]] <- rownames(newdata)
  newdata
}

#' @rdname pglmm_compare
#' @method model.frame pglmm_compare
#' @export
model.frame.pglmm_compare <- function(formula, ...) {
  mf <- NextMethod()
  tt <- attr(mf, "terms")
  mf <- pglmm_compare_reorder(formula, mf)
  attr(mf, "terms") <- tt
  mf
}

#' @rdname pglmm_compare
#' @method model.matrix pglmm_compare
#' @export
model.matrix.pglmm_compare <- function(object, ...) {
  X <- NextMethod()
  out <- pglmm_compare_reorder(object, X)
  # (the terms and the contrasts of its columns)
  for (a in c("assign", "contrasts")) attr(out, a) <- attr(X, a)
  out
}

#' @rdname pglmm_compare
#' @method weights pglmm_compare
#' @export
weights.pglmm_compare <- function(object, ...) {
  pglmm_napad(object, pglmm_compare_reorder(object, NextMethod()))
}

# Values of the species of a pglmm_compare() fit (in the order of the tips, as
# the fit), in the order of the rows of the data, named by species (vectors)
# or with the species as row names (matrices and data frames)
pglmm_compare_reorder <- function(object, x) {
  sp <- as.character(object$data[[pglmm_sp_var(object)]])
  n <- if (is.null(dim(x))) length(x) else nrow(x)
  if (is.null(sp) || length(sp) != n) return(x)
  idx <- if (is.null(object$sp_order)) seq_len(n) else match(object$sp_order, sp)
  if (anyNA(idx)) idx <- seq_len(n)
  if (is.null(dim(x))) {
    attrs <- attributes(x)
    x <- x[idx]
    names(x) <- sp[idx]
    attributes(x) <- c(attributes(x), attrs[setdiff(names(attrs), c("names", names(attributes(x))))])
  } else {
    x <- x[idx, , drop = FALSE]
    rownames(x) <- sp[idx]
  }
  x
}



#' Summary information of fitted pglmm_compare model
#' 
#' @examples
#' phy <- ape::rcoal(50, tip.label = paste0("t", 1:50))
#' d <- data.frame(x = rnorm(50), row.names = phy$tip.label)
#' d$y <- 0.5 * d$x + ape::rTraitCont(phy)
#' fit <- pglmm_compare(y ~ x, data = d, phy = phy)
#' summary(fit)
#' @method summary pglmm_compare
#' @param object A fitted model with class pglmm_compare.
#' @param digits Minimal number of significant digits for printing, as in \code{\link{print.default}}.
#' @param ... Additional arguments, currently ignored.
#' @return An object of class `summary.pglmm_compare`, printed by its `print()`
#'   method: a list with the fitted model (`fit`), the table of the fixed
#'   effects (`coefficients`) and `digits`.
#' @export
summary.pglmm_compare <- function(object, digits = max(3, getOption("digits") - 3), ...) {
  structure(list(fit = object, coefficients = fixef.communityPGLMM(object), digits = digits),
            class = "summary.pglmm_compare")
}

#' @rdname summary.pglmm_compare
#' @param x Output of `summary()`.
#' @export
print.summary.pglmm_compare <- function(x, digits = x$digits, ...) {
  pglmm_compare_print_summary(x$fit, digits)
  invisible(x)
}

# The printed summary of a model fitted by pglmm_compare()
pglmm_compare_print_summary <- function(x, digits) {
  
  cat(if (pglmm_is_bayes(x)) pglmm_bayes_title(x) else pglmm_fit_title(x))
  
  # the formula with the random terms, without its environment
  cat("\n\nFormula: ", deparse1(formula(x)), "\n\n", sep = "")
  
  if(pglmm_is_bayes(x)) {
    log.lik <- c("marginal logLik" = unname(x$logLik), "DIC" = unname(x$DIC),
                 "WAIC" = unname(x$WAIC))
    print(log.lik, digits = digits)
  } else {
    log.lik = x$logLik
    aic = x$AIC
    bic = x$BIC
    
    names(log.lik) = "logLik"
    names(aic) = "AIC"
    names(bic) = "BIC"
    print(c(log.lik, aic, bic), digits = digits)
  }
  
  # (dispersion and zero inflation, with their credible intervals)
  pglmm_print_disp(x, digits)

  cat("\nPhylogenetic random effects variance (s2):\n")
  w <- data.frame(Variance = c(x$s2n, x$s2resid))
  w$Std.Dev = sqrt(w$Variance)
  
  if(pglmm_is_bayes(x)) {
    w$lower.CI <- c(x$s2n.ci[ , 1], x$s2resid.ci[ , 1])
    w$upper.CI <- c(x$s2n.ci[ , 2], x$s2resid.ci[ , 2])
  }
  
  re.names <- "s2"
  # other terms, e.g. the observation-level term of poisson models (add.obs.re = TRUE)
  n.other <- length(x$s2n) - 1
  if (n.other > 0) {
    other <- names(x$s2n)[-1]
    if (length(other) != n.other || any(is.na(other) | other == "")) other <- paste("term", seq_len(n.other) + 1)
    re.names <- c(re.names, other)
  }
  if (x$family == "gaussian" && !is.null(x$s2resid)) re.names <- c(re.names, "residual")
  
  row.names(w) <- re.names
  print(w, digits = digits)
  pglmm_print_nobs(x, "Number of species", groups = FALSE)
  pglmm_print_ml_note(x)

  if (!is.null(x$LRT)) {
    cat("\nTest of phylogenetic signal (H0: s2 = 0, ",
        if (identical(x$LRT$method, "profile")) "likelihood ratio test" else
          "likelihood ratio test conditional on the other estimates", "):\n", sep = "")
    print(c(LR = x$LRT$LR, df = x$LRT$df, Pr = x$LRT$Pr), digits = digits)
  }
  
  cat("\nFixed effects:\n")
  fixed.table <- fixef.communityPGLMM(x)
  if(pglmm_is_bayes(x)) {
    printCoefmat(fixed.table, digits = digits, cs.ind = 1:4, tst.ind = integer(0), P.values = FALSE, has.Pvalue = FALSE)
  } else {
    printCoefmat(fixed.table, digits = digits, P.values = TRUE, has.Pvalue = TRUE)
  }
  cat("\n")
}

#' Print summary information of fitted model
#' 
#' @examples
#' phy <- ape::rcoal(50, tip.label = paste0("t", 1:50))
#' d <- data.frame(x = rnorm(50), row.names = phy$tip.label)
#' d$y <- 0.5 * d$x + ape::rTraitCont(phy)
#' fit <- pglmm_compare(y ~ x, data = d, phy = phy)
#' print(fit, digits = 3)
#' @method print pglmm_compare
#' @param x A fitted pglmm_compare.
#' @param digits Minimal number of significant digits for printing, as in \code{\link{print.default}}.
#' @param ... Additional arguments, currently ignored.
#' @return `x`, invisibly.
#' @export
print.pglmm_compare <- function(x, digits = max(3, getOption("digits") - 3), ...) {
  pglmm_compare_print_summary(x, digits)
  invisible(x)
}

