
# doc ----
#' Phylogenetic Generalized Linear Mixed Model for Community Data
#'
#' This function fits (phylogenetic) generalized linear mixed models for binary, count,
#' proportion and continuous data, estimating regression coefficients with
#' approximate standard errors. It is specifically designed for community data
#' in which species occur within multiple sites (locations). The random terms can follow
#' phylogenies, other covariance matrices, and autocorrelation in space ([pglmm_mesh()]) and
#' time ([pglmm_ar1()]).
#' A Bayesian version of PGLMM (\code{bayes = TRUE}) uses the package \code{INLA},
#' which is not on CRAN. If you wish to use this option,
#' you must first install \code{INLA} (see \url{https://www.r-inla.org/}) by running
#' \code{install.packages("INLA", repos = c(getOption("repos"), INLA = "https://inla.r-inla-download.org/R/stable"), dep = TRUE)}
#' in R.
#'
#'
#' For Gaussian data, \code{pglmm} analyzes the phylogenetic linear mixed model
#'
#' \deqn{Y = \beta_0 + \beta_1x + b_0 + b_1x + \epsilon}{Y = beta_0 + beta_1x + b_0 + b_1x + e}
#' \deqn{b_0 ~ Gaussian(0, \sigma_0^2I_{sp})}{b_0 ~ Gaussian(0, sigma_0^2I_(sp))}
#' \deqn{b_1 ~ Gaussian(0, \sigma_1^2V_{sp})}{b_1 ~ Gaussian(0, sigma_1^2V_(sp))}
#' \deqn{\epsilon ~ Gaussian(0,\sigma^2)}{e ~ Gaussian(0,sigma^2)}
#'
#' where \eqn{\beta_0}{beta_0} and \eqn{\beta_1}{beta_1} are fixed
#' effects, and \eqn{V_{sp}}{V_(sp)} is a variance-covariance matrix
#' derived from a phylogeny (typically under the assumption of
#' Brownian motion evolution). Here, the variation in the mean
#' (intercept) for each species is given by the random effect
#' \eqn{b_0}{b_0} that is assumed to be independent among
#' species. Variation in species' responses to predictor variable
#' \eqn{x}{x} is given by a random effect \eqn{b_1}{b_1} that is
#' assumed to depend on the phylogenetic relatedness among species
#' given by \eqn{V_{sp}}{V_(sp)}; if species are closely related,
#' their specific responses to \eqn{x}{x} will be similar. In the formula, a
#' phylogenetic term such as \code{(0 + X|sp__)} adds both the phylogenetic term and its
#' non-phylogenetic partner (here, a slope independent among species, \code{(0 + X|sp)}),
#' so this model, with that extra term, would be specified as
#'
#' \code{z <- pglmm(Y ~ X + (1|sp) + (0 + X|sp__), data = data, family = "gaussian", cov_ranef = list(sp = phy))}
#'
#' (the more usual model of community data has a phylogenetic intercept too,
#' \code{Y ~ X + (1|sp__) + (0 + X|sp__)}). The model above, exactly, can be given with
#' \code{random.effects}:
#'
#' \code{re.1 <- list(1, sp = dat$sp, covar = diag(nspp))}
#'
#' \code{re.2 <- list(dat$X, sp = dat$sp, covar = Vsp)}
#'
#' \code{z <- pglmm(Y ~ X, data = data, family = "gaussian", random.effects = list(re.1, re.2))}
#'
#' \strong{Standardization of the covariance matrices.} The covariance matrix \eqn{V}{V} of each
#' term with a phylogeny or a covariance matrix in \code{cov_ranef} (\eqn{n \times n}{n x n}, for
#' its \eqn{n}{n} levels) is standardized before fitting, as set by \code{standardize_cov}:
#' \describe{
#' \item{\code{"diag"} (the default)}{\eqn{V_{\rm std} = V / \overline{\rm diag}(V)}{V_std = V /
#'   mean(diag(V))}, so that the variance of an average level is one. For an ultrametric
#'   phylogeny, \eqn{V_{\rm std}}{V_std} is its correlation matrix,
#'   \code{ape::vcv(tree, corr = TRUE)}, the matrix usually given to \code{glmmTMB},
#'   \code{brms} or \code{MCMCglmm}.}
#' \item{\code{"det"}}{\eqn{V}{V} is divided by its largest element, then by
#'   \eqn{\det(V)^{1/n}}{det(V)^(1/n)}, so that \eqn{\det(V_{\rm std}) = 1}{det(V_std) = 1}
#'   (Ives and Helmus 2011, and the \code{pez} package; \code{standardize_cov = TRUE}). The first step removes the scale of the branch lengths;
#'   the second makes the scale depend on the number of levels: the mean diagonal of
#'   \eqn{V_{\rm std}}{V_std} grows roughly in proportion to it (for random trees, about 4
#'   with 20 species and in the hundreds with a few thousand species).}
#' \item{\code{"none"}}{\eqn{V}{V} as given (a phylogeny gives \code{ape::vcv(tree)}, on the
#'   scale of its branch lengths).}
#' }
#' With \code{repulsion = TRUE}, the covariance matrix of a phylogenetic variable of a nested
#' term is the inverse of \eqn{V_{\rm std}}{V_std}; with \code{"diag"}, this inverse is
#' standardized again to a mean diagonal of one (with \code{"det"}, it already has a determinant
#' of one).
#'
#' \strong{Extracting the variances of random terms.} Two things are easy to get wrong when the
#' estimated variances are reported, or compared with those of other software (e.g.
#' \code{glmmTMB}, \code{MCMCglmm}, \code{brms}) or with the values used to simulate data:
#' \enumerate{
#' \item \strong{Use \code{s2r}, \code{s2n} and \code{s2resid} (or \code{VarCorr()}), not \code{ss^2}.}
#'   For gaussian models fitted with \code{bayes = FALSE}, \code{ss} holds the standard deviations
#'   of the random terms \emph{relative to the residual standard deviation}
#'   (\code{s2r = s2resid * ss^2}), so \code{ss^2} is not a variance; it is too large by a factor
#'   of \code{1 / s2resid} (see \code{ss} in Value).
#' \item \strong{The variance of a term with a covariance matrix is on the scale of the
#'   standardized matrix.} The model is fitted as \eqn{\sigma^2 V_{\rm std}}{sigma^2 * V_std}, so
#'   \code{s2r} and \code{s2n} are relative to \eqn{V_{\rm std}}{V_std}. With the default
#'   \code{standardize_cov = "diag"}, this is the variance of an average level: the variances
#'   of \code{1|sp__} and \code{1|sp} are on the same scale, and comparable with those of
#'   software given a phylogenetic correlation matrix. With \code{"det"} or \code{"none"}, they
#'   are not: multiply the variance of each term by the mean diagonal of its standardized
#'   matrix, which the fitted model returns as \code{scale_factors} (1 for terms without a
#'   covariance matrix and for the residual, and for terms with one under \code{"diag"}):
#'   \code{fit$s2r * fit$scale_factors[names(fit$s2r)]} and
#'   \code{fit$s2n * fit$scale_factors[names(fit$s2n)]}. Do this before comparing the variances
#'   of different terms (e.g. to calculate the proportion of the variance among species that is
#'   phylogenetic) or comparing them with other software.
#' }
#' The estimates of fixed effects, the likelihood, and the group-level estimates of
#' \code{\link{ranef}()} do not depend on the standardization.
#'
#' The fixed part of the formula is that of [lm()] (factors, interactions and functions
#' of the predictors, coded by [model.matrix()]). Although mathematically this is not
#' required, centering and scaling continuous predictors (e.g. to mean 0 and variance 1)
#' often makes the fit more robust and the coefficients easier to interpret, and
#' covariates of random slopes should be centered (see \code{formula}).
#'
#' For binary generalized linear mixed models (\code{family =
#' 'binomial'}), the function estimates parameters for the model of
#' the form, for example,
#'
#' \deqn{y = \beta_0 + \beta_1x + b_0 + b_1x}{y = beta_0 + beta_1x + b_0 + b_1x}
#' \deqn{Y ~ Bernoulli(logit^{-1}(y))}{Y ~ Bernoulli(logit^(-1)(y))}
#' \deqn{b_0 ~ Gaussian(0, \sigma_0^2I_{sp})}{b_0 ~ Gaussian(0, sigma_0^2I_(sp))}
#' \deqn{b_1 ~ Gaussian(0, \sigma_1^2V_{sp})}{b_1 ~ Gaussian(0, sigma_1^2V_(sp))}
#'
#' where \eqn{\beta_0}{beta_0} and \eqn{\beta_1}{beta_1} are fixed
#' effects, and \eqn{V_{sp}}{V_(sp)} is a variance-covariance matrix
#' derived from a phylogeny (typically under the assumption of
#' Brownian motion evolution).
#'
#' \code{z <- pglmm(Y ~ X + (1|sp) + (0 + X|sp__), data = data, family = "binomial", cov_ranef = list(sp = phy))}
#'
#' The other families (argument \code{family}) have the same linear predictor, with
#' their own link function and distribution of the response.
#'
#' @param formula A two-sided linear formula object describing the
#'   mixed effects of the model.
#'
#'   To specify that a random term should have phylogenetic covariance matrix along
#'   with non-phylogenetic one, add \code{__} (two underscores) at the end of the group variable;
#'   e.g., \code{+ (1 | sp__)} will construct two random terms,
#'   one with phylogenetic covariance matrix and another with non-phylogenetic (identity) matrix.
#'   In contrast, \code{__} in the nested terms (below) will only create a phylogenetic covariance matrix.
#'   Nested random terms have the general form \code{(1|sp__@site__)} which represents
#'   phylogenetically related species nested within correlated sites.
#'   This form can be used for bipartite questions. For example, species could be
#'   phylogenetically related pollinators and sites could be phylogenetically related plants, leading to
#'   the random effect `(1|insects__@plants__)`. If more than one phylogeny is used, remember to add
#'   all to the argument `cov_ranef = list(insects = insect_phylo, plants = plant_phylo)`. Phylogenetic correlations can
#'   be dropped by removing the \code{__} underscores. Thus, the form \code{(1|sp@site__)} excludes the phylogenetic
#'   correlations among species, while the form \code{(1|sp__@site)} excludes the correlations among sites.
#'
#'   A random intercept and a random slope are correlated when they are written in one term,
#'   \code{(1 + x|g)}, as in \code{lme4}, and independent in two, \code{(1|g) + (0 + x|g)}.
#'   \code{(1 + x|g__)} estimates two correlations, of the
#'   phylogenetic and of the non-phylogenetic intercepts and slopes; see the section
#'   "Correlated intercepts and slopes". Terms with several covariates, \code{(x1 + x2|g)}, are
#'   not available; use \code{(0 + x1|g) + (0 + x2|g)}, or \code{(x1 + x2||g)}.
#'
#'   \strong{Warning: \code{(x|g)} is not the same as in \code{lme4} and \code{glmmTMB}.} In \code{pglmm()},
#'   \code{(x|g)} is the random slope alone, the same as \code{(0 + x|g)}; in these packages, it also has a random
#'   intercept and its correlation with the slope, as \code{(1 + x|g)}. Write \code{(0 + x|g)} or
#'   \code{(1 + x|g)}, which have the same meaning in all of them. The printed formulas and the names of
#'   the terms of a fit have the short form, e.g. \code{x|g} for \code{(0 + x|g)}.
#'
#'   With the independent random intercept and slope of \code{(1|g) + (0 + x|g)}, the model depends on where \code{x} is zero: the variance among the levels
#'   of \code{g} is that of the intercept plus \eqn{x^2} times that of the slope. With a 0/1
#'   covariate (e.g. a control and a treatment), the levels then vary more in the treatment
#'   than in the control by construction. Center continuous covariates of random slopes
#'   (e.g. \code{x - mean(x)}) and code two-level factors as -1/+1 (equal variance in both
#'   groups) unless zero is a meaningful reference. Covariates of random slopes must be
#'   numeric columns of \code{data}.
#'
#'   Non-linear effects of a covariate are fixed effects such as \code{poly(x, 2)} or
#'   \code{splines::ns(x, 3)} (a natural spline); the smooth terms \code{s(x)} of mgcv are not
#'   available.
#'
#'   Nested random slopes, e.g. \code{(0 + x|sp@site)} and \code{(0 + x|sp__@site)}, are only available with
#'   \code{bayes = TRUE}.
#'
#'   Grouping factors are columns of \code{data}. Their interactions as in \code{lme4},
#'   e.g. \code{(1|sp:site)}, are fitted as the nested terms \code{(1|sp@site)}, and
#'   \code{(1|site/sp)} as \code{(1|site) + (1|sp@site)}. With more than two grouping
#'   factors, e.g. \code{(1|a/b/c)} (\code{(1|a) + (1|b:a) + (1|c:b:a)}), the factors without
#'   a phylogeny of a term are combined into their interaction, a column of the data of the
#'   fit named as them with dots (\code{(1|c.b.a)}, whose levels are the combinations, e.g.
#'   \code{"1:2:1"}), as \code{lme4} fits these terms; \code{(1|sp__:b:a)} is the nested term
#'   \code{(1|sp__@b.a)}.
#'
#'   The formula can have offsets, e.g. \code{+ offset(log(effort))} for counts with
#'   different sampling efforts or areas: terms of the linear predictor with a known
#'   coefficient of one. They are supported for gaussian models, with \code{method = "Laplace"}
#'   (the other families) and with \code{bayes = TRUE}, and are included in the
#'   predicted values (\code{predict()}, \code{fitted()}, \code{simulate()}; with
#'   \code{newdata}, the offset is calculated from it).
#' @param data A \code{\link{data.frame}} containing the variables named in formula.
#'   Without \code{data}, the variables of the formula (with the grouping variables) and
#'   of \code{ziformula} are taken from the environment of the formula, as with
#'   \code{lm()} and \code{lme4}. Rows with missing values in the response, the fixed effects, the grouping variables
#'   or the covariates of random slopes (or the weights) are dropped before fitting, with a
#'   message giving their number; this is equivalent to
#'   removing those rows from \code{data} manually before calling \code{pglmm}. As a
#'   result, \code{pglmm(data_with_NAs)} and \code{pglmm(na.omit(data[, vars]))} (with
#'   \code{vars} the variables of the model) produce identical estimates. With
#'   \code{random.effects}, the rows with missing values in the response or the fixed
#'   effects are dropped, together with their values in \code{random.effects}.
#' @param family Either "gaussian" for a Linear Mixed Model, or
#'   "binomial", "poisson", "nbinomial", "Gamma", "betabinomial", "beta",
#'   "ordbeta", "ordinal", "tweedie", "hurdle.Gamma", "zeroinflated.poisson", "zeroinflated.nbinomial" or
#'   "zeroinflated.binomial" for Generalized Linear Mixed Models (see [pglmm-families]).
#'   "family" should be specified as a character string (i.e., quoted), or as a family
#'   object (e.g. \code{binomial(link = "cloglog")}). The family objects and names of
#'   glmmTMB for these families are also accepted (glmmTMB is not needed: they are matched
#'   by their names and links): \code{nbinom2()} or \code{"nbinom2"} for \code{"nbinomial"},
#'   \code{beta_family()} or \code{"beta_family"} for \code{"beta"}, \code{betabinomial()},
#'   \code{ordbeta()}, \code{tweedie()}, \code{"ziGamma"} for \code{"hurdle.Gamma"},
#'   and \code{Gamma(link = "log")} for \code{"Gamma"} (whose link is the log); links other
#'   than those of the families of \code{pglmm()}, the other negative binomials of glmmTMB
#'   (\code{nbinom1}) and \code{MASS::negative.binomial(theta)} (whose \code{theta} is
#'   fixed; that of \code{"nbinomial"} is estimated) are errors. For binomial and
#'   Poisson data, we use the canonical logit and log link functions, respectively, by
#'   default; binomial models can also have the probit or the complementary log-log link,
#'   with \code{family = binomial(link = "probit")} or \code{binomial(link = "cloglog")}
#'   (with \code{bayes = FALSE} and \code{method = "Laplace"}, or with \code{bayes = TRUE}). The cloglog link is the
#'   usual one for presence/absence data from plots of different sizes or sampling efforts:
#'   with \code{offset(log(area))} in the formula, the probability of presence is
#'   \eqn{1 - \exp(-\lambda \, area)}{1 - exp(-lambda area)}, as for a poisson number of
#'   individuals with the rate \eqn{\lambda}{lambda} per unit of area.
#'   Binomial data can be either presence/absence, or a two-column array of 'successes' and 'failures'.
#'   For poisson data, and binomial data with more than one trial (\code{cbind(successes,
#'   failures)}, or proportions with the numbers of trials as \code{weights}), we add an
#'   observation-level random term \code{1|obs} by default via \code{add.obs.re = TRUE} (not
#'   for binary data, where it cannot be estimated, nor for the other families, whose
#'   dispersion parameter accounts for overdispersion). The same holds for the zero-inflated poisson and
#'   binomial families: without \code{1|obs}, overdispersion of the counts that are not
#'   extra zeros is taken for zero inflation, and the standard errors are too small.
#'   See [pglmm-families] for the parameters, links and likelihoods of each family.
#' @param cov_ranef A named list of covariance matrices of random terms. The names should be the
#'   group variables that are used as random terms with specified covariance matrices
#'   (without the two underscores, e.g. \code{list(sp = tree1, site = tree2)}). The actual object
#'   can be either a phylogeny with class "phylo" or a prepared covariance matrix. If it is a phylogeny,
#'   `pglmm` will prune it and then convert it to a covariance matrix assuming Brownian motion evolution.
#'   (The pruned tree starts at the most recent common ancestor of the species in the data. A covariance
#'   matrix is used as given: that of a larger tree also has the branch from the root of that tree to
#'   this ancestor, which can change the log-likelihood slightly.)
#'   `pglmm` then standardizes all covariance matrices as set by `standardize_cov` (by default,
#'   to a mean diagonal of one), and the estimated variances of these terms are on the scale of
#'   the standardized matrices (see "Standardization of the covariance matrices" in the
#'   Details of [pglmm()]). Group variables
#'   will be converted to factors and all covariance matrices will be rearranged so that rows and
#'   columns are in the same order as the levels of their corresponding group variables.
#'   An element can also be a mesh of the locations of the sites ([pglmm_mesh()]), for a spatial
#'   term, or the times of the levels ([pglmm_ar1()]), for an AR1 temporal term, whose
#'   parameters (range, rho) are estimated with the variance of the term.
#' @param random.effects Optional pre-built list of random effects. If \code{NULL} (the default),
#'   the function \code{\link{prep_dat_pglmm}} will prepare the random effects for you from the information
#'   in \code{formula}, \code{data}, and \code{cov_ranef}. \code{random.effects} allows a list of
#'   pre-generated random terms, for covariance matrices that a formula cannot describe (for
#'   autocorrelation in space and time, terms of the formula with [pglmm_mesh()] and
#'   [pglmm_ar1()] in \code{cov_ranef} are easier, and estimate the range and \code{rho}).
#'   In preparing \code{random.effects}, make sure that the orders of rows and columns of
#'   covariance matrices in the list are the same as their corresponding group variables
#'   in the data. Also, this should be _a list of lists_, e.g.
#'   `random.effects = list(re1 = list(matrix_a), re2 = list(1, sp = sp, covar = Vsp))`.
#'   Each element is one random term: `list(x, g, covar)` (one value per level of the
#'   factor `g`, with covariance matrix `covar`, times the covariate `x`, 1 for
#'   intercepts), `list(x, g1, covar1, g2)` (one value per combination of `g1` and
#'   `g2`, with covariance matrix `kronecker(I, covar1)`), or `list(V)` (one value per
#'   row of the data, with covariance matrix `V`). They are fitted with the sparse code
#'   (see `sparse` in [pglmm_control()]), with the inverses of these matrices, which must be positive
#'   definite; in `list(V)`, rows of `V` that are identical (e.g. replicated
#'   observations of the same species at the same site) are merged into one level, and
#'   if `V` is still singular, the dense code is used (`sparse = NULL`, not with
#'   `method = "Laplace"`). Binomial and poisson models with `random.effects` are fitted
#'   with the Laplace approximation by default; no
#'   observation-level term is added, as `random.effects` gives all the random terms.
#' @param REML Whether to fit the model by restricted maximum likelihood (\code{TRUE}) or by maximum
#'  likelihood (\code{FALSE}, the default since phyr 1.9.9, as \code{glmmTMB()} and, for the families other than
#'  gaussian, \code{lme4::glmer()}; it was \code{TRUE} in earlier versions, as in \code{lme4::lmer()}).
#'  Log-likelihoods, \code{AIC} and \code{BIC} by maximum likelihood can be compared between models
#'  with different fixed effects. \code{REML = TRUE} gives less biased variances (those by maximum
#'  likelihood are too small, mostly with few levels of the grouping variables or
#'  many fixed effects), and is a better choice when the variances are the question. For the families other
#'  than gaussian, with \code{method = "Laplace"} (the default), it integrates the fixed effects
#'  out of the likelihood with the Laplace approximation too (as \code{glmmTMB(REML = TRUE)}).
#'  Ignored if \code{bayes = TRUE} (except by the fit of \code{ML.init}, see [pglmm_control()]).
#' @param repulsion When there are nested random terms specified, \code{repulsion = FALSE} tests
#'   for phylogenetic underdispersion while \code{repulsion = TRUE} tests for overdispersion.
#'   This argument is a logical vector of length either 1 or >1.
#'   If its length is 1, it applies to the phylogenies of species only (the variable before
#'   \code{@}, e.g. \code{sp} in \code{sp__@site} and \code{sp__@site__}): their covariance
#'   matrices are either inverted (overdispersion) or not, while the phylogenies of sites
#'   (after \code{@}) are never inverted (a message says when this leaves a term, such as
#'   \code{(1 | site@sp__)}, without repulsion). This follows Ives and Helmus (2011, Appendix A),
#'   where repulsion arises from competition among closely related species. If it has more
#'   than one element, then you can select
#'   which covariance matrix in the nested terms to be inverted. Make sure to get
#'   the length right: for all the terms with \code{@}, count the number of "__"
#'   to determine the length of repulsion. For example, \code{sp__@site} and \code{sp@site__}
#'   will each require one element of \code{repulsion}, while \code{sp__@site__} will take two
#'   elements (repulsion for sp and repulsion for site). Therefore, if your nested terms are
#'   \code{(1|sp__@site) + (1|sp@site__) + (1|sp__@site__)}, then you should set the
#'   repulsion to be something like \code{c(TRUE, FALSE, TRUE, TRUE)} (length of 4).
#' @param add.obs.re Whether to add an observation-level random term \code{1|obs} for poisson
#'   models and binomial models with more than one trial, zero-inflated or not (not for binary data, nor for the
#'   other families, whose dispersion parameter accounts for overdispersion). Normally it would
#'   be a good idea to add this to account for overdispersion, so \code{add.obs.re = TRUE} by
#'   default. It is not added when a nested term without
#'   phylogeny already has one level per observation, e.g. \code{(1 | sp@site)} with one
#'   observation for each species and site (it is then the observation-level term); a nested
#'   term with a phylogeny, e.g. \code{(1 | sp__@site)}, does not add \code{(1 | sp@site)}, so
#'   \code{1|obs} is added. (In zero-inflated models with \code{bayes = FALSE}, leave such a term out of the
#'   formula: \code{1|obs} is the same term, estimated more accurately, see
#'   \code{method}.) Such an observation-level nested term cannot be estimated with
#'   gaussian data (it is confounded with the residual variance) and binary data: with
#'   \code{bayes = FALSE}, it is dropped from the model, with a warning and a message; for the
#'   families with a dispersion parameter (e.g. negative binomial, Gamma, beta), it overlaps
#'   that parameter, with a warning.
#' @param verbose If \code{TRUE}, the function minimized (from the log-likelihood) and the
#'   running estimates of the parameters are printed at each evaluation during the
#'   optimization.
#' @param bayes Whether to fit the model with the package \code{INLA} (\code{TRUE}), or to
#'   estimate the parameters by (restricted) maximum likelihood (\code{FALSE}, the default).
#'   Both fit the same models, for all the families, and give similar estimates;
#'   \code{bayes = FALSE} is faster, and \code{bayes = TRUE} gives posterior distributions.
#'   See [pglmm-bayes] for when to use each, the priors and the other options.
#' @param prior The prior of the variances of the random terms (\code{bayes = TRUE}):
#'   \code{"pc.prior.auto"} (the default), a weakly informative penalized complexity prior on
#'   the standard deviation of each term, with parameters chosen from the data;
#'   \code{"pc.prior"}, the same prior with the parameters \code{prior_mu} and
#'   \code{prior_alpha}; \code{"inla.default"}, the default priors of INLA; or
#'   \code{"uninformative"}, a very flat one. See [pglmm-bayes] for their details.
#' @param prior_alpha Only used if \code{bayes = TRUE} and \code{prior = "pc.prior"}, in
#'   which case it sets the alpha parameter of \code{INLA}'s complexity penalizing prior for the
#'   random effects. The prior is an exponential distribution where prob(sd > mu) = alpha,
#'   where sd is the standard deviation of the random effect.
#' @param prior_mu Only used if \code{bayes = TRUE} and \code{prior = "pc.prior"}, in
#'   which case it sets the mu parameter of \code{INLA}'s complexity penalizing prior for the
#'   random effects. The prior is an exponential distribution where prob(sd > mu) = alpha,
#'   where sd is the standard deviation of the random effect.
#' @param weights Optional prior weights, as in [lm()] and [glm()]: a column of `data`
#'   (e.g. `weights = w`, or `"w"`) or a vector with one value per row of `data`, zero or
#'   positive. The rows with weights of 0 are not used in the fit (as [glm()]; they are
#'   left out as rows with missing values, see `na.action`, but are not an error with
#'   `na.fail`). For gaussian models, the residual variance of an observation is the residual
#'   variance divided by its weight (as [lme4::lmer()]); for binomial models, the
#'   response is a proportion and the weights are the numbers of trials, which must be integers (as
#'   [glm()]); for the other families, the weights multiply the log-likelihood of
#'   each observation (as [glm()] and `glmmTMB()`). Available with
#'   `bayes = FALSE`, for gaussian models fitted with the sparse code (the default) and
#'   for the other families with `method = "Laplace"` (the default), and with
#'   `bayes = TRUE`, where INLA scales the
#'   precision of gaussian observations by the weights (its `scale`), uses them as the
#'   numbers of trials of binomial, beta-binomial and zero-inflated binomial observations
#'   (`Ntrials`), and multiplies the log-likelihood of the observations of the other
#'   families by them (its `weights`, which INLA describes as experimental).
#' @param offset Optional offset of the linear predictor, as in [glm()] and [lme4::glmer()]:
#'   an expression of columns of `data` (e.g. `offset = log(area)`), the name of a column,
#'   or a vector with one value per row of `data`. It is the same as an `offset()` term of
#'   the formula, to which it is added (`y ~ x + offset(log(area))`, as `formula()` of the
#'   fit shows it), so that `predict(newdata = )` uses the offset of the rows of
#'   `newdata` (a vector of values is not known for `newdata`: an error). It is the offset
#'   of the conditional model; the `ziformula` can have its own `offset()` terms.
#' @param ziformula Optional one-sided formula of the probability of zero inflation `zi`, as
#'   in `glmmTMB()`: `zi = plogis(Z g)`, with `Z` the model matrix of `ziformula` (fixed
#'   effects only) and coefficients `g` estimated with the other parameters. Available for the
#'   families `"poisson"`, `"nbinomial"` and `"binomial"` (logit link), which then become `"zeroinflated.poisson"`,
#'   `"zeroinflated.nbinomial"` and `"zeroinflated.binomial"` (as `glmmTMB(family = poisson,
#'   ziformula = ~ x)`), for these zero-inflated families, and for `"Gamma"`, which becomes `"hurdle.Gamma"`
#'   (`zi` is then the probability of zero, also with `bayes = TRUE` and any number of coefficients). `NULL` (default): the family as
#'   given (a constant `zi` for the zero-inflated families); `~1`: a constant `zi` (the
#'   zero-inflated family, also with `bayes = TRUE`); `~0`: no zero inflation (the count
#'   family). Formulas with covariates (or an offset, e.g. `~ 1 + offset(o)`, a known part of
#'   the logit of `zi`, as in `glmmTMB`) are available with `bayes = TRUE` for the poisson and
#'   binomial families, not for `"nbinomial"`, and with 10 coefficients at most (see
#'   [pglmm-bayes] for their priors). The fitted model has the coefficients in `zi.coef` (logit scale; their covariance matrix in
#'   `zi.cov`, standard errors in `zi.se`, shown by `summary()`) and the probability of each
#'   observation in `zi`; `predict(newdata, type = "response")` (and `type = "zprob"`),
#'   `simulate(newdata)` and the ggeffects methods compute `zi` for the rows of `newdata`,
#'   which must have the variables of `ziformula`. `tidy()`, `confint()` and
#'   `emmeans(component = "zi")` (`bayes = FALSE`) give the coefficients of zero inflation (with
#'   `bayes = FALSE`, of a constant zi too). Rows with missing values in the variables of `ziformula` are not used.
#' @param na.action What to do with the rows of `data` with missing values (in the
#'   response, the fixed effects, the variables of the random terms or the weights), as in
#'   [lm()] and `lme4`: [na.omit] (or `NULL`, the default, which does not depend on
#'   `options("na.action")`) drops them, with a message giving their number; [na.exclude] drops them too, and `residuals()`, `fitted()`, `predict()` and
#'   `simulate()` of the data (without `newdata`) give `NA` for them, so that their values
#'   have one row per row of `data` (as with [naresid()]); [na.fail] gives an error if a
#'   row has missing values. The function or its name (`"na.exclude"`). The rows not used
#'   are in the element `na.action` of the fitted model (their indices in `data`, named by
#'   its row names, with class `"omit"` or `"exclude"`), as for [lm()]. The estimates are
#'   the same with `na.omit` and `na.exclude`. For [pglmm_compare()], the rows are
#'   species, in the order of the rows of `data`.
#' @param subset An optional vector giving the rows of `data` to use, as in [lm()]: an
#'   expression evaluated in `data` (e.g. `subset = site != "s1"`), a logical vector with
#'   one value per row of `data` (`NA` is `FALSE`), or the indices or row names of the rows.
#'   It is applied before everything else (after `weights` are evaluated for all the rows),
#'   so that the fit is that of `data[subset, ]`: the levels of the grouping variables and
#'   the covariance matrices are those of the rows used. With [pglmm_compare()], the species
#'   left out are dropped from the phylogeny.
#' @param contrasts An optional named list of the contrasts of the factors of the fixed
#'   effects (also those of `ziformula`, as in `glmmTMB()`), as in [lm()] and `lme4`
#'   (`contrasts.arg` of [model.matrix()]): for each
#'   factor, a contrast function (e.g. `contr.sum`), its name (`"contr.sum"`) or a matrix,
#'   e.g. `contrasts = list(f = "contr.sum")`. They are set on the factors of the data used
#'   for the fit (character and logical variables are made factors; after the unused levels
#'   are dropped), as with `contrasts(f) <- contr.sum(3)`, so that `predict(newdata = )`,
#'   `model.matrix()`, emmeans and the other methods use them too. Without them, the
#'   contrasts set on the factors, or else those of `options("contrasts")`, are used.
#' @param samp_var Optional known sampling variances of gaussian observations (e.g. of
#'   effect sizes in a phylogenetic meta-analysis, or the squared standard errors of
#'   species means): a column of `data` (e.g. `samp_var = vi`, or `"vi"`) or a vector
#'   with one positive value per row of `data`. The model is
#'   \eqn{y = X\beta + Zu + e + m}, with \eqn{m \sim N(0, diag(v))} for the known
#'   variances \eqn{v} and the residual \eqn{e \sim N(0, \sigma^2_e I)}, whose variance is
#'   estimated (it can be zero), as `metafor::rma.mv(yi, vi, random = list(..., ~ 1 | obs))`.
#'   With `add.obs.re = FALSE`, the model has no residual variance, as `rma.mv()` without
#'   `~ 1 | obs` (an observation-level term such as `(1 | obs)` in the formula is then kept,
#'   as the residual). The variances of the random terms are then absolute ones (and
#'   `s2.init` gives the starting values of the variances of the terms, then of the
#'   residual). Available for gaussian models fitted with the sparse code and
#'   `bayes = FALSE`, not with `weights`. For standard errors (e.g. of species
#'   means), give their squares (`samp_var = se^2`). The sampling errors of the rows are
#'   assumed independent; for correlated ones (a full sampling variance-covariance
#'   matrix `V`, e.g. effect sizes sharing a control group), use `metafor::rma.mv()`.
#'   `summary()` of these models shows the heterogeneity statistics of
#'   [pglmm_heterogeneity()] (I2 of each term and the test of residual heterogeneity).
#' @param standardize_cov How the covariance matrices of \code{cov_ranef} (and those of
#'   phylogenies, \code{ape::vcv(tree)}) are standardized before fitting (see
#'   "Standardization of the covariance matrices" in the Details of \code{\link{pglmm}()}):
#'   \code{"diag"} (the default) to a mean diagonal of one (for an ultrametric tree, its
#'   correlation matrix), so that the variances of the random terms are the variances of an
#'   average level, on the same scale as those of terms without covariance matrix (such as
#'   \code{1|sp}) and as those of other software; \code{"det"}, divided by the largest
#'   element and then to a determinant of one (as Ives and Helmus 2011 and the \code{pez}
#'   package); \code{"none"}, as given (a phylogeny on the scale of its branch lengths).
#'   \code{TRUE} and \code{FALSE} are \code{"det"} and \code{"none"}. The likelihood, the fixed effects, the random effects of \code{ranef()} and
#'   the predictions do not depend on this choice; only the scale of the variances of the terms
#'   with covariance matrices (and of their \code{s2.init} with \code{sparse = FALSE}) does.
#'   Not used when \code{random.effects} is given.
#' @param method For binomial (logit link) and poisson models with \code{bayes = FALSE}, the
#'   approximation of the likelihood: \code{"Laplace"} (default), the Laplace approximation, as
#'   \code{lme4::glmer()} and \code{glmmTMB}, or \code{"PQL"}, penalized quasi-likelihood, often
#'   faster but biased for binary data and small counts, and whose log-likelihood is not that of
#'   the model. The other families, and binomial models with the probit or cloglog link, are
#'   always fitted with \code{"Laplace"}. Ignored for gaussian models and with
#'   \code{bayes = TRUE}. See [pglmm-engines].
#' @param control The settings of the optimizer and of INLA, from [pglmm_control()], e.g.
#'   \code{control = pglmm_control(optimizer = "bobyqa")}. Most models do not need them.
#' @param ... The arguments of [pglmm_control()] can also be given directly, as in earlier versions
#'   (e.g. \code{pglmm(..., s2.init = 0.1)}); they then replace those of \code{control}. Other
#'   arguments are an error.
#' @return An object (list) of class \code{communityPGLMM} with the following elements:
#' \item{formula}{the formula for fixed effects}
#' \item{formula_original}{the formula for both fixed effects and random effects}
#' \item{call}{the call of \code{pglmm()}, used by \code{update()} (and \code{anova()}, to refit REML fits by maximum likelihood)}
#' \item{re_terms}{the random terms of the formula, as a named list (one element per term,
#'   e.g. \code{"1|sp"} and \code{"1|sp__"} for \code{(1 | sp__)}) with the covariate
#'   (\code{lhs}, \code{"1"} for intercepts), the grouping variables (\code{group}),
#'   whether each has a phylogeny or covariance matrix (\code{phy}), and whether the term is
#'   nested (\code{nested}) and, for nested terms, whether each covariance matrix is inverted
#'   (\code{repulsion}); \code{NULL} with \code{random.effects}}
#' \item{data}{the dataset}
#' \item{family}{the family, as a character string: \code{"gaussian"}, \code{"binomial"},
#'   \code{"poisson"}, \code{"nbinomial"}, \code{"Gamma"}, \code{"beta"}, \code{"ordbeta"}, \code{"betabinomial"},
#'   \code{"ordinal"}, \code{"tweedie"}, \code{"hurdle.Gamma"}, \code{"zeroinflated.poisson"}, \code{"zeroinflated.nbinomial"} or
#'   \code{"zeroinflated.binomial"}; for binomial models with the probit or cloglog link, with the
#'   link as its attribute \code{"link"}}
#' \item{theta}{for negative binomial models, the estimate of the dispersion parameter
#'   \eqn{\theta}{theta} (\code{Inf} if the data are not overdispersed: the poisson model); for
#'   \code{bayes = TRUE}, its posterior summary, with the credible interval in \code{theta.ci}.
#'   It is \code{sigma()} of \code{glmmTMB(family = nbinom2)} models and
#'   \code{getME(, "glmer.nb.theta")} of \code{lme4::glmer.nb()} models.}
#' \item{shape}{for Gamma and hurdle Gamma models, the estimate of the shape parameter \eqn{\nu}{shape} (the
#'   variance is \eqn{\mu^2 / \nu}{mu^2 / shape}); \code{1 / sigma()^2} of \code{glmmTMB()} models
#'   with \code{family = Gamma(link = "log")}. For \code{bayes = TRUE}, its posterior summary,
#'   with the credible interval in \code{shape.ci}.}
#' \item{phi}{for beta and beta-binomial models, the estimate of the precision parameter
#'   \eqn{\phi}{phi}; \code{sigma()} of \code{glmmTMB()} models. For \code{bayes = TRUE}, its
#'   posterior summary, with the credible interval in \code{phi.ci}. Also for ordered beta models, and the
#'   dispersion parameter of Tweedie models.}
#' \item{power}{for Tweedie models, the estimate of the power of the variance, between 1 and 2. For
#'   \code{bayes = TRUE}, its posterior summary, with the credible interval in \code{power.ci}.}
#' \item{cutpoints, categories, cut.cov, cut.Bcov}{for ordinal models, the cutpoints between the
#'   categories (logit scale; the first one is 0) and the categories in order; with \code{bayes = FALSE},
#'   the covariance matrix of the other cutpoints, and their covariances with the fixed effects; for
#'   \code{bayes = TRUE}, the cutpoints are posterior summaries, with credible intervals in \code{cutpoints.ci}}
#' \item{cutzero, cutone, cut.cov, cut.Bcov}{for ordered beta models, the cutpoints (logit scale), the
#'   covariance matrix of those estimated, and their covariances with the fixed effects; for
#'   \code{bayes = TRUE}, posterior summaries, with credible intervals in \code{cutzero.ci} and
#'   \code{cutone.ci}}
#' \item{zi}{for the zero-inflated families, the estimate of the probability of zero inflation, and for
#'   hurdle Gamma models, of the probability of zero
#'   (with \code{ziformula}, one for each observation).
#'   For \code{bayes = TRUE}, its posterior summary, with the credible interval in
#'   \code{zi.ci}.}
#' \item{zi.coef, zi.cov, zi.se, ziformula}{with a \code{ziformula} that has covariates: the
#'   coefficients of the probability of zero inflation (logit scale), their covariance matrix
#'   and standard errors (as \code{fixef(m)$zi} and \code{vcov(m)$zi} of \code{glmmTMB}), and
#'   the formula. For \code{bayes = TRUE}, their posterior summaries, with the credible intervals
#'   in \code{zi.coef.ci}.}
#' \item{zi.Bcov, zi.logit.var}{for zero-inflated models (\code{bayes = FALSE}): the covariance
#'   matrix of the fixed effects and the coefficients of zero inflation (those of the
#'   \code{ziformula}, or \code{logit(zi)} of a constant zi, whose variance is
#'   \code{zi.logit.var}), for the standard errors of the predictions of the mean
#'   (\code{predict(type = "response")}).}
#' \item{samp_var}{for models with known sampling variances, the sampling variances of the
#'   observations used (\code{samp_var.resid}: whether the model has a residual variance);
#'   see [pglmm_heterogeneity()]}
#' \item{random.effects}{the list of random effects}
#' \item{B}{estimates of the regression coefficients}
#' \item{B.se}{approximate standard errors of the fixed effects regression coefficients. They
#'   include the uncertainty of the estimated variances of the random terms, for all models and
#'   methods, as those of \code{glmmTMB} (see \code{B.cov.given});
#'   with \code{bayes = TRUE}, their posterior standard deviations.}
#' \item{B.ci}{approximate Bayesian credible interval of the fixed effects regression coefficients.
#'   This is set to NULL if \code{bayes = FALSE}}
#' \item{B.cov}{approximate covariance matrix for the fixed effects regression coefficients;
#'   with \code{bayes = TRUE}, their posterior covariance matrix (the posterior correlations
#'   of INLA, with the posterior standard deviations \code{B.se}).}
#' \item{B.cov.scaled}{with \code{bayes = FALSE}, the covariance matrix \code{cov} of the
#'   coefficients of \code{X \%*\% A}, the predictors centred and scaled as in the computations,
#'   used for the standard errors of predictions.}
#' \item{B.cov.given}{for gaussian models and \code{method = "PQL"} (\code{bayes = FALSE}), the
#'   covariance matrix of the fixed effects given the variances of the random terms, as if they
#'   were known: its standard errors, \code{sqrt(diag(B.cov.given))}, are those of
#'   \code{lme4::lmer}, \code{nlme}, \code{metafor} and \code{phylolm}, and of earlier versions
#'   of phyr.}
#' \item{par.cov}{with \code{bayes = FALSE}, the uncertainty of the variances and the other parameters
#'   (\code{W}, their covariance matrix), used for the standard errors of \code{predict()} and
#'   \code{ranef()}; \code{NULL} if it could not be computed.}
#' \item{B.zscore}{approximate Z scores for the fixed effects regression coefficients. This is set to NULL if \code{bayes = TRUE}}
#' \item{B.pvalue}{approximate tests for the fixed effects regression coefficients being different from zero. This is set to NULL if \code{bayes = TRUE}}
#' \item{ss}{the parameters that are optimized when fitting the model, one for each random term
#'   (non-nested terms first, then nested terms). Their meaning depends on the model:
#'   \itemize{
#'   \item For gaussian models with \code{bayes = FALSE}, they are the standard deviations of the
#'   random terms \emph{relative to the residual standard deviation}, i.e.
#'   \eqn{\sigma_i / \sigma_{resid}}{sigma_i / sigma_resid}; the residual standard deviation
#'   itself is listed last. The residual variance is profiled out of the likelihood, so only
#'   these ratios are optimized (this is the same parameterization as \code{theta} of
#'   \code{lme4} for a term such as \code{(1 | g)}). The variances are
#'   \code{s2r = s2resid * ss^2} and \code{s2n = s2resid * ss^2} for the corresponding elements.
#'   \item For gaussian models with known sampling variances (\code{samp_var}), they are the
#'   standard deviations of the random terms themselves, then that of the residual (named
#'   \code{residual}; none with \code{add.obs.re = FALSE}): the residual variance cannot be
#'   profiled out, and can be zero.
#'   \item For the other families with \code{bayes = FALSE}, and for all models with
#'   \code{bayes = TRUE}, they are the standard deviations \eqn{\sigma_i}{sigma_i} of the random
#'   terms themselves (\code{ss^2} equals \code{s2r} and \code{s2n}); for gaussian models with
#'   \code{bayes = TRUE} the residual standard deviation is listed last.
#'   }
#'   In all cases, the covariance contribution of the \emph{i}th term is
#'   \eqn{\sigma_i^2 V_{i,\rm std}}{sigma_i^2 * V_i_std}, where \eqn{V_{i,\rm std}}{V_i_std} is
#'   the standardized covariance matrix (see \code{standardize_cov} and Details), not the
#'   matrix given in \code{cov_ranef}. For variance inference use \code{s2r},
#'   \code{s2n}, or \code{s2resid} (or \code{VarCorr()}); do \emph{not} use \code{ss^2} as a
#'   variance estimate for gaussian models.}
#' \item{s2r}{variance parameters \eqn{\sigma_i^2}{sigma_i^2} for non-nested random effects,
#'   relative to the standardized covariance matrices (see \code{standardize_cov} and Details).
#'   These are the recommended output for variance inference. With the default
#'   \code{standardize_cov = "diag"}, they are the variances of an average level, comparable
#'   across terms; otherwise, multiply them by \code{scale_factors} for that:
#'   \code{s2r * scale_factors[names(s2r)]}.}
#' \item{s2n}{variance parameters for nested random effects; same scale as \code{s2r}
#'   (\code{s2n * scale_factors[names(s2n)]} for the variance of an average observation).}
#' \item{s2resid}{for linear mixed models, the residual variance (\code{NULL} for the other
#'   families, and for models with \code{samp_var} and \code{add.obs.re = FALSE}). The residual always uses an
#'   identity covariance matrix (\code{scale_factor = 1}), so \code{s2resid} is directly
#'   interpretable without any rescaling.}
#' \item{scale_factors}{named numeric vector with one entry per random effect term: the mean
#'   diagonal of the standardized covariance matrix of the term (over its levels; over the
#'   observations for nested terms), 1 for terms without a covariance matrix.
#'   \code{s2r[i] * scale_factors[i]} is the variance of the \emph{i}th random effect for an
#'   average level, comparable across all terms in the model and with other software (see
#'   Details). With the default \code{standardize_cov = "diag"}, they are 1 (for nested terms
#'   with phylogenies that are not ultrametric, or with repulsion, they can differ slightly from
#'   1 when the levels have different numbers of observations). With \code{"det"}, they are
#'   larger than 1 for phylogenies, and grow with the number of species; with \code{"none"},
#'   they are the mean diagonal of the matrices as given.}
#' \item{s2r.ci}{Bayesian credible interval for random effects variances for non-nested random effects.
#' This is set to NULL if \code{bayes = FALSE}}
#' \item{s2n.ci}{Bayesian credible interval for random effects variances for nested random effects.
#' This is set to NULL if \code{bayes = FALSE}}
#' \item{s2resid.ci}{Bayesian credible interval for linear mixed models, the residual variance.
#' This is set to NULL if \code{bayes = FALSE}}
#' \item{logLik}{the log-likelihood, restricted (\code{REML = TRUE}) or not (\code{REML = FALSE}).
#'   For gaussian models with \code{REML = TRUE}, it is the restricted log-likelihood of
#'   \code{lmer()}, \code{glmmTMB()} and \code{nlme::lme()} (the likelihood integrated over the
#'   fixed effects). For binomial and poisson models fitted with \code{method = "PQL"}, it is an approximation
#'   from the gaussian model of the working response; with \code{method = "Laplace"}, it is the
#'   Laplace approximation of the (restricted) marginal log-likelihood, the same as that of
#'   \code{glmer()} and \code{glmmTMB()}. If \code{bayes = TRUE}, this is the marginal
#'   log-likelihood of INLA (its estimate \code{"Gaussian"}, more accurate than \code{"integration"}, which is
#'   too low by about one unit per variance), with the terms that INLA leaves out. To compare models by it (Bayes
#'   factors), give them all the same priors, e.g. \code{prior = "pc.prior", prior_mu = 3, prior_alpha = 0.01}: for gaussian models,
#'   the default prior of the random terms depends on the fixed effects, through the residual
#'   standard deviation of \code{lm()}. For gaussian models, the value is that with a flat prior of
#'   the residual precision (with the density of INLA's log-gamma(1, 5e-5) prior for the response divided by the power
#'   of ten closest to its standard deviation), so that models of the same response can be compared: it can differ by a
#'   constant from that of \code{INLA::inla()}}
#' \item{AIC}{the AIC calculated with \code{logLik} (\code{bayes = FALSE})}
#' \item{BIC}{the BIC calculated with \code{logLik} (\code{bayes = FALSE})}
#' \item{df}{the number of parameters (fixed effects, variances and dispersion parameters) for
#'   \code{AIC} and \code{BIC} (\code{bayes = FALSE}, with the sparse code or
#'   \code{method = "Laplace"})}
#' \item{method}{for the families other than gaussian with \code{bayes = FALSE}, the
#'   approximation of the likelihood, \code{"PQL"} or \code{"Laplace"} (see the argument
#'   \code{method})}
#' \item{DIC}{for Bayesian PGLMM, this is the Deviance Information Criterion metric of model fit. This is set to NULL if
#'   \code{bayes = FALSE}. The DIC and WAIC of \code{"tweedie"} models are those of INLA for fixed values of the
#'   dispersion and the power, plus an approximation of the effect of their uncertainty, see [pglmm-families].}
#' \item{WAIC}{for Bayesian PGLMM, the Watanabe-Akaike information criterion (with
#'   \code{calc.WAIC = TRUE}). This is set to NULL if \code{bayes = FALSE}.}
#' \item{REML}{whether or not REML is used (\code{TRUE} or \code{FALSE}; \code{NULL} if
#'   \code{bayes = TRUE}).}
#' \item{bayes}{whether or not a Bayesian model was fit.}
#' \item{standardize_cov}{the standardization of the covariance matrices: \code{"diag"},
#'   \code{"det"} or \code{"none"} (\code{TRUE} and \code{FALSE} given as \code{"det"} and
#'   \code{"none"}).}
#' \item{marginal.summ}{The specified summary statistic used to summarize the Bayesian marginal distributions.
#' Only present if \code{bayes = TRUE}}
#' \item{s2.init}{the initial values of the variances that were used (given by \code{s2.init},
#'   or the defaults; with \code{bayes = TRUE}, those of INLA, e.g. from \code{ML.init})}
#' \item{B.init}{the initial values of the fixed effects that were used}
#' \item{Y}{the response (dependent) variable returned in matrix form}
#' \item{size}{the number of trials of each observation for the binomial families (binomial,
#'   beta-binomial and zero-inflated binomial; it is one for binary data). This is \code{NULL} or one
#'   for the other families, and for models with \code{bayes = TRUE} unless the numbers of trials
#'   are given (\code{cbind(successes, failures)} or \code{weights}).}
#' \item{prior.weights}{the prior weights (\code{weights}), or \code{NULL}}
#' \item{offset}{the offset of the linear predictor (from \code{offset()} terms of the formula),
#'   or \code{NULL}}
#' \item{X}{the predictor (independent) variables returned in matrix form (including 1s in the first column)}
#' \item{H}{the residuals. For linear mixed models, this does not account for random terms,
#'   i.e. it is similar to \code{Y - predict(merMod, re.form = NA)} for models fitted with lme4.
#'   To get residuals after accounting for both fixed and random terms, use \code{residuals()}.
#'   For the generalized linear mixed model, these are the same on the scale of the linear
#'   predictor (e.g. logit for binomial models): the working response at the estimates of the
#'   random effects minus the fixed part of the linear predictor. With \code{bayes = TRUE}, the response minus the fitted values (their
#'   posterior summaries, with the random effects), as proportions for binomial data.}
#' \item{mu}{predicted mean values for the generalized linear mixed model (i.e., similar to \code{fitted(merMod)}).
#'   Set to NULL for linear mixed models, for which we can use [fitted()].}
#' \item{nested, Zt, St}{for the dense code (\code{sparse = FALSE}, \code{bayes = FALSE}), the
#'   matrices of the nested terms, the design matrix of the random effects, and the diagonal
#'   matrix that maps the variances of the random effects onto it; empty or \code{NULL} with
#'   the sparse code and \code{method = "Laplace"}, and with \code{bayes = TRUE} (\code{nested}
#'   then says which random terms are nested)}
#' \item{convcode}{0 if the optimizer converged, otherwise its convergence code (\code{\link{optim}},
#'   \code{nlminb()} or the status of \code{nloptr}). This is set to NULL if \code{bayes = TRUE}}
#' \item{niter}{the number of iterations or evaluations of the likelihood of the optimizer. This is set to NULL if \code{bayes = TRUE}}
#' \item{sparse}{for the sparse code and \code{method = "Laplace"}, what the methods (e.g.
#'   \code{ranef()}, \code{confint()}, \code{predict()}) need of the fit: the factorization, the
#'   estimates of the random effects, and the terms}
#' \item{bayes_sparse}{for \code{bayes = TRUE} with the sparse code, the method of
#'   \code{sparse_method} and the posterior summaries of the latent field (\code{latent}: the
#'   internal nodes of the phylogenies, or the rates of the branches with \code{"flow"})}
#' \item{inla.model}{Model object fit by underlying \code{inla} function. Only returned
#' if \code{bayes = TRUE}}
#' @author Anthony R. Ives, Daijiang Li, Russell Dinnage
#' @references Li, D., R. Dinnage, L. A. Nell, M. R. Helmus and A. R. Ives. 2020.
#' phyr: An R package for phylogenetic species-distribution modelling in ecological
#' communities. Methods in Ecology and Evolution 11:1455-1463.
#' \doi{10.1111/2041-210X.13471}
#' @references Ives, A. R. and M. R. Helmus. 2011. Generalized linear
#' mixed models for phylogenetic analyses of community
#' structure. Ecological Monographs 81:511-525.
#' @references Ives A. R. 2018. Mixed and phylogenetic models: a conceptual introduction to correlated data.
#' https://leanpub.com/correlateddata.
#' @references Rafferty, N. E., and A. R. Ives. 2013. Phylogenetic
#' trait-based analyses of ecological networks. Ecology 94:2321-2333.
#' @references Simpson, Daniel, et al. 2017. Penalising model component complexity:
#' A principled, practical approach to constructing priors.
#' Statistical science 32(1): 1-28.
#' @references Li, D., Ives, A. R., & Waller, D. M. 2017.
#' Can functional traits account for phylogenetic signal in community composition?
#' New Phytologist, 214(2), 607-618.
#' @references Kubinec, R. 2023. Ordered beta regression: a parsimonious, well-fitting model for
#'   continuous data with lower and upper bounds. Political Analysis 31:519-536.
#' @references Dunn, P. K. and G. K. Smyth. 2005. Series evaluation of Tweedie exponential dispersion
#'   model densities. Statistics and Computing 15:267-280.
#' @references Li, D. and A. R. Ives. 2017. The statistical need to include
#' phylogeny in trait-based analyses of community composition.
#' Methods in Ecology and Evolution 8:1192-1199. \doi{10.1111/2041-210X.12767}
#' @rdname pglmm
#' @export
#' @section Speed:
#' Models with `bayes = FALSE` spend most of their time in linear algebra
#' (BLAS and LAPACK), so the BLAS library that R uses matters a lot for large
#' data sets. The reference BLAS that R uses by default on some systems is much
#' slower than optimized ones. On a Mac, R comes with a version that uses
#' Apple's Accelerate (see 'Which BLAS is used and how can it be changed?' in the
#' R for macOS FAQ, <https://cran.r-project.org/bin/macosx/RMacOSX-FAQ.html>, and the
#' section about BLAS in the manual 'R Installation and Administration'). `pglmm()` shows a message once per
#' session when a model with at least 1000 observations is fitted on a Mac
#' with the reference BLAS; use `options(phyr.blas.hint = FALSE)` to turn it
#' off. `extSoftVersion()["BLAS"]` shows the BLAS library that R uses.
#'
#' For large models with a phylogeny (at least 2000 observations or 300 tips)
#' fitted with `sparse = FALSE`, `pglmm()` shows a message once per session
#' suggesting `sparse = TRUE`; use `options(phyr.sparse.hint = FALSE)` to turn it
#' off.
#'
#' When a covariance matrix in `cov_ranef` (or in `random.effects`) is that of a
#' phylogeny, `pglmm()` recovers the phylogeny and uses its sparse precision
#' matrix, and shows a message once per session suggesting to give the phylogeny
#' instead; for other covariance matrices (with at least 100 levels in
#' `random.effects`), it shows a message once per session that their dense
#' inverse is slow. Use `options(phyr.matrix.hint = FALSE)` to turn them off.
#'
#' When the variance of a random term is estimated at (or very close to) zero,
#' `pglmm()` shows a message, as `lme4::lmer()` does: see [pglmm_is_singular()];
#' use `options(phyr.boundary.message = FALSE)` to turn it off.
#'
#' @section Phylogenetic and non-phylogenetic terms:
#' A phylogenetic term such as `(1 | sp__)` fits two terms, `1|sp__`, with the
#' phylogenetic covariance matrix, and `1|sp`, independent among species; a
#' random slope `(0 + x | sp__)` likewise fits `x|sp__` and `x|sp`. The variation
#' among species is thus split between a part that follows the phylogeny
#' (Brownian motion) and a part specific to each species (e.g. local adaptation,
#' plasticity or measurement differences), and the data decide which is more
#' important: either variance can be estimated as zero. Fitting the
#' phylogenetic term alone (as with a single `propto()` term in glmmTMB)
#' assumes that all the differences among species follow the phylogeny: the
#' species-specific variation is then forced into the phylogenetic variance (or
#' the residuals), which can distort it and the standard errors of the fixed
#' effects. The ratio of the phylogenetic variance to the sum of the two (with
#' `standardize_cov = "det"` or `"none"`, both multiplied by their
#' `scale_factors`) is a measure of phylogenetic signal, as Pagel's lambda (see
#' the examples of [VarCorr()]).
#'
#' The two terms are nearly confounded, and with few species or few rows per
#' species, the data may not separate them well, even when their sum is well
#' estimated. [confint()][confint.communityPGLMM()] gives profile likelihood intervals of the two
#' variances, which are then both wide, and [pglmm_profile_LRT()] tests whether
#' a term is needed (its p-value is halved, as a variance of zero is at the
#' boundary of its range). The likelihood can also have a local
#' optimum with both variances positive and a better one with one of them at
#' zero, which the default optimizer of `sparse = TRUE` and
#' `method = "Laplace"` checks (see [pglmm-engines]). The one case where the
#' non-phylogenetic term cannot be estimated is comparative data, with one row
#' per species (next section).
#'
#' @section Correlated intercepts and slopes:
#' With `(1 + x | sp)`, the intercept and the slope of `x` of each species have a correlation,
#' which is estimated (e.g. positive when abundant species respond more to `x`). With
#' `(1 + x | sp__)`, there are two: that of `1|sp__` and `x|sp__`, whose species values both
#' follow the phylogeny, and that of `1|sp` and `x|sp`. The correlations are in `spatial$cor` of
#' the fit, and in the results of [VarCorr()] and [confint()][confint.communityPGLMM()] (rows
#' `"1+x|sp:cor"` and `"1+x|sp__:cor"`). They are available for all the families, with
#' `bayes = FALSE` (`sparse = TRUE` or `method = "Laplace"`) and `bayes = TRUE` (with a uniform
#' prior between -1 and 1), for one numeric covariate per term. Nested, spatial and temporal terms, and
#' models with `samp_var`, have independent terms only.
#'
#' **Center `x`.** Independent terms assume that the correlation is zero where `x` is zero, so
#' their fit depends on where that is: with a covariate far from zero (e.g. a temperature or a
#' year), the variances and the standard error of the effect of `x` can be wrong. The maximum
#' likelihood fit of `(1 + x | sp)` does not depend on it (with `bayes = TRUE` it does, because the priors
#' are those of the intercepts at `x = 0`, and a mean of `x` more than 10 standard deviations from zero is an
#' error), but its intercept variance and its correlation do: they
#' are for species at `x = 0`. `pglmm()` does not center the covariates of random slopes
#' (their units do not matter). Center `x` at a meaningful value, such as its mean, for
#' independent and correlated terms, with `bayes = FALSE` and `bayes = TRUE`, and
#' report it with the correlation. `pglmm()` shows a message, once per session, for
#' a covariate whose mean is more than one standard deviation from zero
#' (except covariates with two values, such as 0/1); use `options(phyr.center.hint = FALSE)`
#' to turn it off.
#'
#' **When to use the correlation.** Including the random slope of the covariate of interest and
#' centering it matter more than the correlation. With a centered `x`, both models usually give
#' similar average effects of `x`, and `(1 | sp__) + (0 + x | sp__)` is faster and
#' a good default, in particular with few species. Use `(1 + x | sp__)` when the
#' correlation is the question, when there is no meaningful zero for `x`, to predict new species
#' far from the mean of `x` (independent terms have the same variation among species on both sides
#' of zero), or for the slopes of the species when it may be strong. It
#' needs many species, preferably at least 50: with 30, the phylogenetic
#' correlation was estimated at about -1 or 1 in 19 to 29% of simulated data sets. For such
#' an estimate, `bayes = TRUE` describes the uncertainty better (see [pglmm_is_singular()]).
#'
#' **Testing the correlation.** Compare the two models, with the same fixed effects and `REML`,
#' with [anova()] (one degree of freedom for each correlation; zero is not at the boundary of its
#' range), or with [pglmm_boot_LRT()] when there are few species, and
#' look at the interval of the correlation, `confint(fit, parm = "1+x|sp:cor")`. With
#' `(1 + x | sp__)`, [anova()] tests the two correlations together, and the intervals show which one
#' differs from zero. An interval that includes zero but is wide is not evidence of no correlation.
#' [pglmm_profile_LRT()] tests a variance together with its correlation, not the correlation alone. Do not
#' test the correlation of the values of [ranef()] instead: they are shrunken estimates, whose
#' errors are related. The correlation is not defined (`NA`) when one of the two variances is
#' zero.
#'
#' @section Spatial and temporal terms:
#' Random terms can also be autocorrelated in space or time, with the two underscores of
#' phylogenetic terms and an element of `cov_ranef` that describes the locations or the times:
#'
#' * `(1 | site__)` with `cov_ranef = list(site = pglmm_mesh(~ X + Y, data = d, group = "site"))`:
#'   a spatial field, whose variance and range are estimated ([pglmm_mesh()]);
#' * `(1 | year__)` with `cov_ranef = list(year = pglmm_ar1())`: an AR1 process over time, whose
#'   variance and correlation `rho` are estimated ([pglmm_ar1()], also for sites along a line);
#' * nested terms: a field or a process for each species (`(1 | sp@site__)`, `(1 | sp@year__)`),
#'   similar for closely related species with a phylogeny for `sp` (`(1 | sp__@site__)`,
#'   `(1 | sp__@year__)`), and a field that changes over time (`(1 | site__@year__)`).
#'
#' As phylogenetic terms, `(1 | site__)` and `(1 | year__)` also add the independent terms
#' `(1 | site)` and `(1 | year)`. The vignette "Phylogenetic, spatial and temporal models with
#' pglmm()" has examples.
#'
#' The likelihood of models with several of these terms can have more than one
#' optimum, e.g. with a positive or a negative `rho`. The fits are checked from
#' several values of each range and `rho`, but in small data sets with many terms
#' some can still stop at a local optimum (in 14 of 196 simulated data sets of 15 to
#' 30 species, 20 to 30 sites and 3 to 8 years, 0.2 log-likelihood units below the
#' best one on average, 0.6 at most). A model with a lower log-likelihood than the
#' same model without one of its random terms is a sign of it ([anova()] gives a warning):
#' fit it again with other starting values (e.g. `s2.init = 0.1`), and keep the
#' fit with the highest log-likelihood.
#'
#' @section Comparative data:
#' A phylogenetic term such as `(1 | sp__)` also adds the non-phylogenetic
#' term `(1 | sp)`. With comparative data (one row per species), that term is
#' confounded with the residual variance (or with the observation-level term
#' `1|obs`); use [pglmm_compare()], which fits the model with the
#' phylogenetic term only. `pglmm()` shows a message once per session when
#' each level of the grouping variable of a (non-nested) phylogenetic term has
#' only one row; use `options(phyr.compare.hint = FALSE)` to turn it off.
#'
#' @examples
#' ## Structure of examples:
#' # 1. Common models of species at sites: families, random slopes, tests,
#' #    predictions, zero inflation, bayes = TRUE
#' # 2. Models of published papers (not to be run as they are)
#' # 3. How the covariance matrices are made, with simulated data
#' # Spatial and temporal terms: see ?pglmm_mesh and ?pglmm_ar1
#'
#' #####################
#' ### Common models ###
#' #####################
#' # 50 species at 20 sites, with a covariate far from zero (temperature)
#' set.seed(4)
#' tree <- ape::rcoal(50, tip.label = paste0("sp", 1:50))
#' comm <- expand.grid(sp = tree$tip.label, site = paste0("s", 1:20),
#'                     stringsAsFactors = FALSE)
#' i <- match(comm$sp, tree$tip.label)
#' j <- match(comm$site, paste0("s", 1:20))
#' comm$temp <- rnorm(20, 15, 3)[j]
#' comm$temp_c <- comm$temp - mean(comm$temp) # centered, for the random slopes
#' # phylogenetic effects of the species, on the intercept and on the slope
#' L <- t(chol(ape::vcv(tree, corr = TRUE)))
#' u <- L %*% matrix(rnorm(100), 50)
#' intercept <- 0.8 * u[, 1] + rnorm(50, 0, 0.4)
#' slope <- 0.1 + 0.15 * (0.7 * u[, 1] + 0.7 * u[, 2]) + rnorm(50, 0, 0.08)
#' eta <- 0.5 + intercept[i] + slope[i] * comm$temp_c + rnorm(20, 0, 0.5)[j] +
#'   0.6 * (L %*% matrix(rnorm(1000), 50))[cbind(i, j)] # related species at a site
#' comm$count <- rpois(nrow(comm), exp(eta))
#' comm$biomass <- eta + rnorm(nrow(comm))
#'
#' # gaussian: phylogenetic (1|sp__) and non-phylogenetic (1|sp) variation of
#' # the species, both from (1 | sp__), and of the sites
#' m1 <- pglmm(biomass ~ temp_c + (1 | sp__) + (1 | site), data = comm,
#'             cov_ranef = list(sp = tree))
#' summary(m1)
#'
#' # species that respond differently to temperature: random slopes
#' # (0 + temp_c | sp__), the same as (temp_c | sp__) in pglmm(), but not in lme4
#' m2 <- pglmm(biomass ~ temp_c + (1 | sp__) + (0 + temp_c | sp__) + (1 | site),
#'             data = comm, cov_ranef = list(sp = tree))
#' anova(m1, m2)
#' # the predicted value of a species, with its 95% confidence interval
#' predict(m2, newdata = data.frame(sp = "sp1", site = "s1", temp_c = 2),
#'         interval = "confidence")
#'
#' \donttest{
#' # slopes correlated with the intercepts, and a test of the correlations
#' m3 <- pglmm(biomass ~ temp_c + (1 + temp_c | sp__) + (1 | site),
#'             data = comm, cov_ranef = list(sp = tree))
#' VarCorr(m3)
#' anova(m2, m3)
#'
#' # poisson (Laplace approximation, as glmer() and glmmTMB()), and closely related
#' # species that are similar at the same site (1 | sp__@site)
#' m4 <- pglmm(count ~ temp_c + (1 | sp__) + (1 | site) + (1 | sp__@site),
#'             data = comm, family = "poisson", cov_ranef = list(sp = tree))
#' m4
#' confint(m4, parm = "temp_c")
#'
#' # zero inflation that depends on a covariate
#' comm$wet <- rnorm(nrow(comm))
#' comm$count0 <- ifelse(runif(nrow(comm)) < plogis(-1 + comm$wet), 0, comm$count)
#' m5 <- pglmm(count0 ~ temp_c + (1 | sp__) + (1 | site), data = comm,
#'             family = "poisson", ziformula = ~ wet, cov_ranef = list(sp = tree))
#' summary(m5)
#'
#' # the Bayesian fit of the same models (bayes = TRUE): see ?`pglmm-bayes`
#'
#' #############################################
#' ### Brief summary of models and their use ###
#' #############################################
#' ## Model structures from Ives & Helmus (2011)
#' if (FALSE) {
#'   # dat = data set for regression (note: must have a column "sp" and a column "site")
#'   # phy = phylogeny of class "phylo"
#'   # repulsion = to test phylogenetic repulsion or not
#'
#'   # Model 1 (Eq. 1)
#'   z <- pglmm(freq ~ sp + (1 | site) + (1 | sp__@site),
#'     data = dat, family = "binomial",
#'     cov_ranef = list(sp = phy), verbose = TRUE,
#'     control = pglmm_control(s2.init = .1)
#'   )
#'
#'   # Model 2 (Eq. 2)
#'   z <- pglmm(freq ~ sp + X + (1 | site) + (0 + X | sp__),
#'     data = dat, family = "binomial",
#'     cov_ranef = list(sp = phy), verbose = TRUE,
#'     control = pglmm_control(s2.init = .1)
#'   )
#'
#'   # Model 3 (Eq. 3)
#'   z <- pglmm(freq ~ sp * X + (1 | site) + (1 | sp__@site),
#'     data = dat, family = "binomial",
#'     cov_ranef = list(sp = phy), verbose = TRUE,
#'     control = pglmm_control(s2.init = .1)
#'   )
#'
#'   ## Model structure from Rafferty & Ives (2013) (Eq. 3)
#'   # dat = data set
#'   # phyPol = phylogeny for pollinators (pol)
#'   # phyPlt = phylogeny for plants (plt)
#'
#'   z <- pglmm(
#'     freq ~ pol * X + (1 | pol__) + (1 | plt__) + (1 | pol__@plt) +
#'       (1 | pol@plt__) + (1 | pol__@plt__),
#'     data = dat, family = "binomial",
#'     cov_ranef = list(pol = phyPol, plt = phyPlt),
#'     verbose = TRUE,
#'     control = pglmm_control(s2.init = .1)
#'   )
#' }
#'
#' #####################################################
#' ### Detailed analysis showing covariance matrices ###
#' #####################################################
#'
#' # This is the example from section 4.3 in Ives, A. R. (2018) Mixed
#' # and phylogenetic models: a conceptual introduction to correlated data.
#'
#' library(ape)
#'
#' # Investigating covariance matrices for different types of model structure
#' nspp <- 6
#' nsite <- 4
#'
#' # Simulate a phylogeny that has a lot of phylogenetic signal (power = 1.3)
#' phy <- compute.brlen(rtree(n = nspp), method = "Grafen", power = 1.3)
#'
#' # Simulate species means
#' sd.sp <- 1
#' mean.sp <- rTraitCont(phy, model = "BM", sigma = sd.sp^2)
#'
#' # Replicate values of mean.sp over sites
#' Y.sp <- rep(mean.sp, times = nsite)
#'
#' # Simulate site means
#' sd.site <- 1
#' mean.site <- rnorm(nsite, sd = sd.site)
#'
#' # Replicate values of mean.site over sp
#' Y.site <- rep(mean.site, each = nspp)
#'
#' # Compute a covariance matrix for phylogenetic attraction
#' sd.attract <- 1
#' Vphy <- vcv(phy)
#'
#' # Standardize the phylogenetic covariance matrix to have determinant = 1.
#' # (For an explanation of this standardization, see subsection 4.3.1 in Ives (2018))
#' Vphy <- Vphy / (det(Vphy)^(1 / nspp))
#'
#' # Construct the overall covariance matrix for phylogenetic attraction.
#' # (For an explanation of Kronecker products, see subsection 4.3.1 in the book)
#' V <- kronecker(diag(nrow = nsite, ncol = nsite), Vphy)
#' # (a draw from the multivariate normal distribution with covariance matrix
#' # sd.attract^2 * V, from its Cholesky decomposition)
#' Y.attract <- array(t(chol(sd.attract^2 * V)) %*% rnorm(nrow(V)))
#'
#' # Simulate residual errors
#' sd.e <- 1
#' Y.e <- rnorm(nspp * nsite, sd = sd.e)
#'
#' # Construct the dataset
#' d <- data.frame(
#'   sp = rep(phy$tip.label, times = nsite),
#'   site = rep(1:nsite, each = nspp)
#' )
#'
#' # Simulate abundance data
#' d$Y <- Y.sp + Y.site + Y.attract + Y.e
#'
#' # Analyze the model
#' pglmm(Y ~ 1 + (1 | sp__) + (1 | site) + (1 | sp__@site), data = d, cov_ranef = list(sp = phy))
#'
#' # Display random effects: the function `pglmm_plot_ranef()` does what
#' # the name implies. You can set `show.image = TRUE` and `show.sim.image = TRUE`
#' # to see the matrices and simulations.
#' re <- pglmm_plot_ranef(Y ~ 1 + (1 | sp__) + (1 | site) + (1 | sp__@site),
#'   data = d,
#'   cov_ranef = list(sp = phy), show.image = FALSE,
#'   show.sim.image = FALSE
#' )
#'
#' #################################################
#' ### Example of a bipartite phylogenetic model ###
#' #################################################
#'
#' # Investigating covariance matrices for different types of model structure
#' nspp <- 20
#' nsite <- 15
#'
#' # Simulate a phylogeny that has a lot of phylogenetic signal (power = 1.3)
#' phy.sp <- compute.brlen(rtree(n = nspp), method = "Grafen", power = 1.3)
#' phy.site <- compute.brlen(rtree(n = nsite), method = "Grafen", power = 1.3)
#'
#' # Simulate species means
#' mean.sp <- rTraitCont(phy.sp, model = "BM", sigma = 1)
#'
#' # Replicate values of mean.sp over sites
#' Y.sp <- rep(mean.sp, times = nsite)
#'
#' # Simulate site means
#' mean.site <- rTraitCont(phy.site, model = "BM", sigma = 1)
#'
#' # Replicate values of mean.site over sp
#' Y.site <- rep(mean.site, each = nspp)
#'
#' # Generate covariance matrix for phylogenetic attraction among species
#' sd.sp.attract <- 1
#' Vphy.sp <- vcv(phy.sp)
#' Vphy.sp <- Vphy.sp / (det(Vphy.sp)^(1 / nspp))
#' V.sp <- kronecker(diag(nrow = nsite, ncol = nsite), Vphy.sp)
#' Y.sp.attract <- array(t(chol(sd.sp.attract^2 * V.sp)) %*% rnorm(nrow(V.sp)))
#'
#' # Generate covariance matrix for phylogenetic attraction among sites
#' sd.site.attract <- 1
#' Vphy.site <- vcv(phy.site)
#' Vphy.site <- Vphy.site/(det(Vphy.site)^(1/nsite))
#' V.site <- kronecker(Vphy.site, diag(nrow = nspp, ncol = nspp))
#' Y.site.attract <- array(t(chol(sd.site.attract^2 * V.site)) %*% rnorm(nrow(V.site)))
#'
#' # Generate covariance matrix for phylogenetic attraction of species:site interaction
#' sd.sp.site.attract <- 1
#' V.sp.site <- kronecker(Vphy.site, Vphy.sp)
#' Y.sp.site.attract <- array(t(chol(sd.sp.site.attract^2 * V.sp.site)) %*% rnorm(nrow(V.sp.site)))
#'
#' # Simulate residual error
#' sd.e <- 0.5
#' Y.e <- rnorm(nspp*nsite, sd = sd.e)
#'
#' # Construct the dataset
#' d <- data.frame(sp = rep(phy.sp$tip.label, times = nsite),
#'                 site = rep(phy.site$tip.label, each = nspp))
#'
#' # Simulate abundance data
#' d$Y <- Y.sp + Y.site + Y.sp.attract + Y.site.attract + Y.sp.site.attract + Y.e
#'
#' # Plot random effects covariance matrices and then add phylogenies
#' # By default, pglmm_plot_ranef() shows the covariance matrices; show.sim.image = TRUE
#' # shows simulated data. The images need the packages gridExtra and latticeExtra.
#' if (requireNamespace("gridExtra", quietly = TRUE) &&
#'     requireNamespace("latticeExtra", quietly = TRUE)) {
#'   re <- pglmm_plot_ranef(Y ~ 1 + (1|sp__) + (1|site__) + (1|sp__@site) +
#'                       (1|sp@site__) + (1|sp__@site__),
#'                       data=d, cov_ranef = list(sp = phy.sp, site = phy.site))
#' }
#'
#' # This flips the phylogeny to match to covariance matrices
#' rot.phy.site <- phy.site
#' for(i in (nsite+1):(nsite+Nnode(phy.site)))
#'    rot.phy.site <- rotate(rot.phy.site, node = i)
#'
#' plot(phy.sp, main = "Species", direction = "upward")
#' plot(rot.phy.site, main = "Site")
#'
#' # Analyze the simulated data, and test the term (1|sp__@site__), the
#' # phylogenetic attraction between species and sites (related species are
#' # more abundant at related sites), with a likelihood ratio test: fit the
#' # model without the term (mod.r) and with it (mod.f), from the default
#' # starting values.
#'
#' mod.r <- pglmm(Y ~ 1 + (1|sp__) + (1|site__) + (1|sp__@site) + (1|sp@site__),
#'                data = d, cov_ranef = list(sp = phy.sp, site = phy.site))
#' mod.f <- pglmm(Y ~ 1 + (1|sp__) + (1|site__) + (1|sp__@site) + (1|sp@site__) +
#'                (1|sp__@site__),
#'                data = d, cov_ranef = list(sp = phy.sp, site = phy.site))
#' mod.f
#'
#' # anova() compares the two fits. Its
#' # chi-square p-value with 1 df is conservative, since the variance tested is
#' # 0 under the null hypothesis, at the boundary of its range.
#' anova(mod.r, mod.f)
#'
#' # pglmm_profile_LRT() tests the term in the full model: it fits the model
#' # with the variance of the term at 0, starting from the other estimates of
#' # mod.f, and halves the p-value for the boundary. pglmm_boot_LRT(mod.f, mod.r)
#' # gives a parametric bootstrap p-value instead.
#' pglmm_profile_LRT(mod.f, re.number = which(names(mod.f$ss) == "1|sp__@site__"))
#'
#' # s2.init gives starting values of the variances, e.g. the estimates of a
#' # related fit. For gaussian models, they are the variances of the random
#' # terms relative to the residual variance, i.e. mod.f$ss^2 (its last element,
#' # the residual variance, is not used). Here, the fit by restricted
#' # maximum likelihood (less biased variances) starts from the estimates by maximum
#' # likelihood.
#' mod.f.reml <- pglmm(Y ~ 1 + (1|sp__) + (1|site__) + (1|sp__@site) + (1|sp@site__) +
#'                   (1|sp__@site__),
#'                   data = d, cov_ranef = list(sp = phy.sp, site = phy.site),
#'                   REML = TRUE, control = pglmm_control(s2.init = mod.f$ss^2))
#' VarCorr(mod.f.reml)
#' }

pglmm <- function(formula, data = NULL, family = "gaussian", cov_ranef = NULL,
                  random.effects = NULL, REML = FALSE, repulsion = FALSE,
                  add.obs.re = TRUE, verbose = FALSE, bayes = FALSE,
                  prior = "pc.prior.auto", prior_alpha = 0.1, prior_mu = 1,
                  standardize_cov = c("diag", "det", "none"), method = c("Laplace", "PQL"),
                  weights = NULL, ziformula = NULL, na.action = NULL, subset = NULL,
                  contrasts = NULL, samp_var = NULL, offset = NULL,
                  control = pglmm_control(), ...) {
  dots <- list(...)
  pglmm_defunct_tree(dots[["tree"]], dots[["tree_site"]])
  dots[c("tree", "tree_site")] <- NULL
  control <- pglmm_control_merge(control, dots, names(formals()))
  na.action <- pglmm_na_action_arg(na.action)
  # a formula (and a ziformula) given as a string (as lme4), in the
  # environment of the call
  if (is.character(formula) && length(formula) == 1) formula <- stats::as.formula(formula, env = parent.frame())
  if (is.character(ziformula) && length(ziformula) == 1) {
    ziformula <- stats::as.formula(ziformula, env = parent.frame())
  }
  pglmm_check_two_sided(formula)
  # without data, the variables of the formula (and of the ziformula) are
  # taken from its environment, as lm() and lme4 do (also with random.effects,
  # whose elements then have one value per element of the response)
  if (is.null(data)) {
    data <- pglmm_env_data(formula, ziformula, pglmm_formula_env(formula, parent.frame()))
    # (the variables not found, instead of an error about the number of rows
    # of random.effects)
    if (is.null(data) && !is.null(random.effects) && inherits(formula, "formula")) {
      pglmm_check_vars(formula, list())
    }
  }
  # (random.effects lists have values for the rows of the data given: these
  # rows, for those left after subset, see pglmm_re_list_prepare())
  if (!is.null(random.effects) && !is.null(data)) {
    data <- as.data.frame(data)
    data$.pglmm_row <- seq_len(nrow(data))
    data$.pglmm_nrow <- nrow(data)
  }
  formula.env <- pglmm_formula_env(formula, parent.frame()) # (the environment of the formula)
  wexpr <- substitute(weights)
  data <- pglmm_add_weights(data, wexpr, formula.env,
                            function() weights)
  vexpr <- substitute(samp_var)
  data <- pglmm_add_samp_var(data, vexpr, formula.env,
                             function() samp_var)
  oexpr <- substitute(offset)
  formula.given <- NULL
  if (!is.null(oexpr) && inherits(formula, "formula")) {
    offset.info <- pglmm_add_offset(formula, as.data.frame(data), oexpr, formula.env,
                           function() offset)
    formula.given <- if (isTRUE(offset.info$added)) formula
    formula <- offset.info$formula
    data <- offset.info$data
  }
  # (random terms with more than two grouping variables, e.g. (1 | a/b/c):
  # the columns of the interactions of their grouping variables, which
  # pglmm_parse_re() uses for these terms; the formula is kept as it is)
  group.col.info <- if (is.null(random.effects)) pglmm_add_group_cols(formula, data)
  if (!is.null(group.col.info$cols)) data <- group.col.info$data
  # (the rows of subset, after the weights of all the rows were evaluated;
  # the variables of the ziformula found outside the data are added first, so
  # that they are subset with it)
  sexpr <- substitute(subset)
  if (!is.null(sexpr) && inherits(ziformula, "formula") && !is.null(data)) {
    data <- pglmm_add_env_vars(ziformula, as.data.frame(data))
  }
  data <- pglmm_subset(data, sexpr, formula.env, function() subset,
                       formula)
  z <- do.call(pglmm_fit, c(list(
    formula = formula, data = data, family = family, cov_ranef = cov_ranef,
    random.effects = random.effects, REML = REML,
    repulsion = repulsion, add.obs.re = add.obs.re, verbose = verbose, bayes = bayes,
    prior = prior, prior_alpha = prior_alpha, prior_mu = prior_mu,
    standardize_cov = standardize_cov, method = method, ziformula = ziformula,
    na.action = na.action, contrasts = contrasts
  ), pglmm_control_args(control)), quote = TRUE)
  # (the rows of data not used, with na.action = na.omit or na.exclude)
  z$na.action <- pglmm_na_store(na.action, as.data.frame(data), rownames(z$data))
  z$group.cols <- group.col.info$cols
  # (for predict(); not needed by the fit)
  z$fixed.info <- tryCatch(pglmm_fixed_info(z), error = function(e) NULL)
  if (!is.null(group.col.info$cols) && !is.null(z$formula_original)) {
    z$formula_original <- pglmm_group_cols_formula(z$formula_original, group.col.info$cols)
  }
  z$formula.given <- formula.given
  z$call <- pglmm_store_call(match.call(), environment(),
                             c(list(weights = wexpr, subset = sexpr, samp_var = vexpr, offset = oexpr), dots))
  pglmm_boundary_message(z)
  z
}

# The call of pglmm() (or pglmm_compare()) to keep in the fitted model, for
# update(): arguments passed through the ... of another function (..1, ..2,
# which cannot be evaluated later) are replaced by their values (env: the
# frame of the function, where they are its arguments)
pglmm_store_call <- function(cl, env, exprs = list()) {
  for (a in setdiff(names(cl), "")) {
    if (is.symbol(cl[[a]]) && grepl("^\\.\\.[0-9]+$", as.character(cl[[a]]))) {
      # arguments evaluated in data (weights): their expressions; others: values
      # (exprs also has the values of the arguments of pglmm_control() given in
      # ...; list(): a value of NULL is kept as an argument)
      cl[a] <- list(if (a %in% names(exprs)) exprs[[a]] else get(a, envir = env))
    }
  }
  cl
}

# The function that fits pglmm() models. `phylo_only = TRUE` (used by
# pglmm_compare()) fits each non-nested phylogenetic term such as (1 | sp__)
# without its non-phylogenetic partner (1 | sp), which pglmm() adds
# automatically. The phylogenetic term is then fitted as a term with one value
# per observation (as a nested term), with the covariance matrix of the species
# of the observations: variance in s2n, as pglmm_compare() always did.
# `reltol.given`: whether reltol was given by the user (else
# pglmm_default_reltol()). `na.action`: "omit", "exclude" or
# "fail" (pglmm_na_action_arg()): "fail" stops if rows have missing values.
# `contrasts`: those of the factors of the fixed effects (pglmm_set_contrasts()).
# `control.given`: the settings given that are not the defaults (pglmm_control_unused()).
pglmm_fit <- function(...) {
  # (with the warnings about the fit, for pglmm_diagnose(): an empty list if there were none)
  collected <- pglmm_collect_checks(pglmm_fit_model(...))
  z <- collected$value
  z$fit_warnings <- collected$checks
  z
}

pglmm_fit_model <- function(formula, data = NULL, family = "gaussian", cov_ranef = NULL,
                      random.effects = NULL, REML = FALSE,
                      optimizer = NULL,
                      repulsion = FALSE, add.obs.re = TRUE, verbose = FALSE,
                      cpp = TRUE, bayes = FALSE,
                      s2.init = NULL, B.init = NULL, reltol = 10^-6,
                      maxit = 500, tol.pql = 10^-6, maxit.pql = 200,
                      marginal.summ = "mean", calc.DIC = TRUE, calc.WAIC = TRUE, prior = "pc.prior.auto",
                      prior_alpha = 0.1, prior_mu = 1, ML.init = FALSE,
                      bayes_options = NULL,
                      bayes_nested_matrix_as_list = FALSE,
                      posterior.sample = TRUE,
                      return.fitted.marginals = TRUE,
                      sparse = NULL, standardize_cov = c("diag", "det", "none"), phylo_only = FALSE,
                      method = c("Laplace", "PQL"), reltol.given = !missing(reltol),
                      sparse_method = c("precision", "flow"), ML.init.given = !missing(ML.init),
                      ziformula = NULL, na.action = "omit", contrasts = NULL,
                      control.given = character(0), tweedie.given = NULL) {
  pglmm_check_smooths(formula)
  pglmm_check_smooths(ziformula)
  # "diag", "det" or "none" (TRUE: "det", FALSE: "none")
  # (before the checks and messages that depend on the random terms)
  if (if (is.null(random.effects)) is.null(reformulas::findbars(formula)) else !length(random.effects)) {
    phyr_abort("The model has no random terms (such as (1 | sp__) in the formula): use lm() or glm() ",
               "for models with fixed effects only.")
  }
  # logical arguments: TRUE or FALSE (NA gave "missing value where TRUE/FALSE
  # needed" deep in the code)
  flags <- list(REML = REML, bayes = bayes, add.obs.re = add.obs.re, verbose = verbose, cpp = cpp,
                ML.init = ML.init, calc.DIC = calc.DIC, calc.WAIC = calc.WAIC,
                posterior.sample = posterior.sample)
  for (a in names(flags)) {
    if (!isTRUE(flags[[a]]) && !isFALSE(flags[[a]])) phyr_abort(a, " must be TRUE or FALSE.")
  }
  if (!is.logical(repulsion) || !length(repulsion) || anyNA(repulsion)) {
    phyr_abort("repulsion must be TRUE or FALSE (or one of these per nested phylogenetic term).")
  }
  # elements of a random.effects list without a name (when others have one):
  # named by their position, as INLA needs names for all the terms of bayes = TRUE
  if (!is.null(random.effects) && !is.null(names(random.effects))) {
    nm <- names(random.effects)
    empty <- is.na(nm) | nm == ""
    nm[empty] <- as.character(which(empty))
    names(random.effects) <- nm
  }
  standardize_cov <- pglmm_standardize_arg(standardize_cov)
  cov_ranef <- pglmm_check_cov_ranef(cov_ranef)
  fam.info <- pglmm_fit_family(family, ziformula, method, bayes)
  family <- fam.info$family
  ziformula <- fam.info$ziformula
  method <- fam.info$method
  sparse_method <- pglmm_check_choice(if (length(sparse_method) > 1) sparse_method[1] else sparse_method,
                                      c("precision", "flow"), "sparse_method")
  pglmm_check_settings(reltol, maxit, tol.pql, maxit.pql, bayes_options)
  if (sparse_method == "flow" && !bayes) {
    phyr_abort("sparse_method = \"flow\" is only available with bayes = TRUE for now.")
  }
  laplace <- method == "Laplace" && !bayes && family %in% pglmm_laplace_families
  # sparse = NULL (default): the sparse code whenever it supports the model;
  # TRUE or FALSE as given
  if (!is.null(sparse) && !isTRUE(sparse) && !isFALSE(sparse)) {
    phyr_abort("sparse must be TRUE, FALSE or NULL (the default: the sparse code whenever it supports ",
               "the model).")
  }
  sparse.given <- !is.null(sparse)
  if (is.null(sparse)) {
    sparse <- pglmm_sparse_default(formula, random.effects, bayes)
  }
  if (is.matrix(data) && !is.numeric(data) && !is.logical(data)) {
    phyr_abort("`data` should be a data frame; it is a matrix of ", typeof(data), " values (all the ",
               "columns of a matrix have the same type: numbers with text become text).")
  }
  no.data <- is.null(data)
  data <- as.data.frame(data) # in case of tibbles
  data <- pglmm_add_env_vars(formula, data)
  if (!nrow(data)) {
    phyr_abort(if (no.data) {
      paste("Give the data frame with the variables as `data`, and their names in the formula (y, not d$y).")
    } else {
      "`data` has no rows."
    })
  }
  zi.data <- pglmm_fit_zi_data(ziformula, data, random.effects, na.action)
  data <- zi.data$data
  zi.vars <- zi.data$zi.vars
  re.list.info <- pglmm_fit_re_list(formula, data, random.effects, cov_ranef, na.action, sparse, laplace,
                          sparse.given)
  data <- re.list.info$data
  random.effects <- re.list.info$random.effects
  re.terms <- re.list.info$re.terms
  sparse <- re.list.info$sparse
  # (before the checks that name the family, e.g. of the weights)
  pglmm_check_family(family, bayes)
  has.sv <- pglmm_check_engine_args(data, family, bayes, sparse, laplace, optimizer)
  valid_optimizers <- c("nelder-mead-nlopt", "bobyqa", "Nelder-Mead", "subplex", "lbfgs", "nlminb")
  optimizer.given <- !is.null(optimizer)
  if (is.null(optimizer)) {
    optimizer <- if (family == "gaussian") "lbfgs" else "nelder-mead-nlopt"
  } else {
    optimizer <- pglmm_check_choice(optimizer, valid_optimizers, "optimizer")
    # "nlminb" (the default of the sparse code) is "lbfgs", the optimizer with
    # the gradient, in the dense code
    if (optimizer == "nlminb" && !isTRUE(sparse)) optimizer <- "lbfgs"
  }

  if (bayes) {
    bayes.args <- pglmm_check_bayes_args(prior, marginal.summ)
    prior <- bayes.args$prior
    marginal.summ <- bayes.args$marginal.summ
  }

  prep_re <- is.null(random.effects)
  pglmm_field_check_model(cov_ranef, family, bayes, sparse, has.sv, prep_re, laplace)
  if (prep_re) {
    terms.info <- pglmm_fit_terms(formula, data, phylo_only, zi.vars, na.action, has.sv, add.obs.re,
                          family, bayes)
    formula <- terms.info$formula
    data <- terms.info$data
    re.parsed <- terms.info$re.parsed
    pglmm_field_check_used(cov_ranef, re.parsed$terms)
    cov_ranef <- pglmm_mesh_check_vars(cov_ranef, data)
    pglmm_cor_check_model(re.parsed$cor.pairs, family, bayes, sparse, has.sv, laplace)
    if (bayes) pglmm_cor_check_shift(re.parsed$cor.pairs, data)
  }
  # (INLA gives wrong estimates of 1|obs and of the zero inflation of
  # zero-inflated poisson models with weights that are not all one: zi of 0.03
  # instead of 0.27 in 8 of 12 simulated data sets, right without 1|obs)
  if (bayes && prep_re && family == "zeroinflated.poisson" && isTRUE(add.obs.re) && pglmm_unequal_weights(data)) {
    add.obs.re <- FALSE
    phyr_inform("The observation-level term 1|obs is not added to zero-inflated poisson models with weights and ",
                "bayes = TRUE, for which INLA is not reliable.", class = "phyr_message_obs_term")
  }
  # the terms of the model, stored in the fitted model (named by term), so
  # that methods (ranef(), predict()) do not need to parse the term names
  data <- pglmm_drop_unused_levels(formula, data)
  # (and of the factors of the ziformula, whose contrasts are also set)
  if (!is.null(ziformula)) data <- pglmm_drop_unused_levels(ziformula, data)
  data <- pglmm_set_contrasts(data, contrasts, formula, ziformula)
  xcols <- pglmm_check_rank(formula, data, family, bayes)
  s2.init <- pglmm_check_init(s2.init, B.init, xcols)
  if (!bayes) pglmm_check_extreme_levels(formula, data, family)
  # (with the repulsion of nested terms)
  re.store <- if (prep_re) {
    stats::setNames(pglmm_re_repulsion(re.parsed$terms, repulsion),
                    vapply(re.parsed$terms, `[[`, "", "name"))
  }
  if (prep_re) pglmm_repulsion_message(re.store, repulsion)
  if (bayes) {
    bayes.defaults <- pglmm_bayes_fit_defaults(family, re.store, prep_re, ML.init, ML.init.given, bayes_options,
                                               B.init, s2.init)
    ML.init <- bayes.defaults$ML.init
    bayes_options <- bayes.defaults$bayes_options
  }
  pglmm_control_unused(control.given, bayes, ML.init, isTRUE(sparse))
  fm_original <- formula
  # the parsed random terms, given to the fitting code so that it does not
  # parse them again
  re.pass <- if (prep_re) re.parsed
  pglmm_fit_hints(formula, data, cov_ranef, family, bayes, sparse, laplace, prep_re, re.pass,
                  phylo_only)

  # what the engines need: the model (formula, data, random terms) and the
  # settings of the fit
  model <- list(
    formula = formula, data = data, family = family, cov_ranef = cov_ranef,
    random.effects = random.effects, re.terms = re.terms, re.parsed = re.pass, prep_re = prep_re,
    phylo_only = phylo_only, ziformula = ziformula, standardize_cov = standardize_cov,
    repulsion = repulsion, add.obs.re = add.obs.re, fm_original = fm_original,
    REML = REML, s2.init = s2.init, B.init = B.init, reltol = reltol, reltol.given = reltol.given,
    maxit = maxit, tol.pql = tol.pql, maxit.pql = maxit.pql, verbose = verbose, cpp = cpp,
    optimizer = optimizer, optimizer.given = optimizer.given,
    marginal.summ = marginal.summ, calc.DIC = calc.DIC, calc.WAIC = calc.WAIC, prior = prior,
    prior_alpha = prior_alpha, prior_mu = prior_mu, ML.init = ML.init, ML.init.quiet = bayes && bayes.defaults$ML.init.quiet, bayes_options = bayes_options,
    bayes_nested_matrix_as_list = bayes_nested_matrix_as_list, posterior.sample = posterior.sample,
    return.fitted.marginals = return.fitted.marginals, sparse_method = sparse_method,
    tweedie.given = tweedie.given
  )
  fit <- if (laplace) {
    pglmm_fit_laplace(model)
  } else if (isTRUE(sparse) && bayes) {
    pglmm_fit_bayes_sparse(model)
  } else if (isTRUE(sparse)) {
    pglmm_fit_sparse(model, has.sv)
  } else {
    pglmm_fit_dense(model, bayes)
  }
  pglmm_store_info(fit$z, fm_original, re.store, standardize_cov, fit$cov_ranef, fit$random.effects)
}

# ---- the steps of pglmm_fit() ----

# The family, zero inflation and method of pglmm_fit(): the zero inflation
# (as glmmTMB: ~0 none, ~1 a constant probability (the zero-inflated
# families), a formula with covariates kept in ziformula), and the Laplace
# approximation for the links other than logit and the families without PQL
pglmm_fit_family <- function(family, ziformula, method = c("Laplace", "PQL"), bayes) {
  # (method in any case: "laplace", "pql")
  if (is.character(method) && length(method) == 1 && !is.na(method)) {
    i <- match(tolower(method), c("laplace", "pql"))
    if (!is.na(i)) method <- c("Laplace", "PQL")[i]
  }
  family <- pglmm_family_name(family) # "gamma" for "Gamma"; links of family objects
  # the zero inflation (as glmmTMB): ~0 none, ~1 a constant probability (the
  # zero-inflated families), a formula with covariates: kept in ziformula
  zi.arg <- pglmm_zi_arg(ziformula, family, bayes)
  family <- zi.arg$family
  ziformula <- zi.arg$formula
  if (!is.null(attr(family, "link"))) {
    # (with bayes = TRUE, the link of the binomial likelihood of INLA)
    if (!bayes && length(method) == 1 && identical(method, "PQL")) {
      phyr_abort("The ", attr(family, "link"), " link is only available with method = \"Laplace\".")
    }
    method <- "Laplace"
  }
  if (family %in% pglmm_laplace_only_families && !bayes) {
    # negative binomial and Gamma models are only fitted with the Laplace
    # approximation (PQL has no likelihood to estimate their dispersion with)
    if (length(method) == 1 && identical(match.arg(method, c("PQL", "Laplace")), "PQL")) {
      phyr_abort('family = "', family, '" is only available with method = "Laplace".')
    }
    method <- "Laplace"
  }
  method <- match.arg(method)
  list(family = family, ziformula = ziformula, method = method)
}

# The variables of the ziformula (from data, or from the environment of the
# ziformula); with random.effects lists, the rows with missing values in them
# are dropped first. Returns list(data, zi.vars).
pglmm_fit_zi_data <- function(ziformula, data, random.effects, na.action) {
  zi.vars <- character(0)
  if (!is.null(ziformula)) {
    data <- pglmm_add_env_vars(ziformula, data)
    zi.vars <- all.vars(ziformula)
    miss <- zi.vars[!zi.vars %in% names(data) &
                      !vapply(zi.vars, exists, TRUE, envir = environment(ziformula))]
    if (length(miss)) {
      phyr_abort("The variable", if (length(miss) > 1) "s", " ", paste(miss, collapse = ", "),
                 " of ziformula ", if (length(miss) > 1) "are" else "is", " not in data.")
    }
    if (!is.null(random.effects)) {
      # (random.effects lists: rows with missing values in the ziformula are
      # dropped first)
      ok <- stats::complete.cases(data[intersect(zi.vars, names(data))])
      pglmm_na_message(ok, ziformula, data, na.action = na.action)
      data <- data[ok, , drop = FALSE]
    }
  }
  list(data = data, zi.vars = zi.vars)
}

# random.effects given as lists: the rows used, and their random terms for the
# sparse code (see pglmm_re_list_prepare()); a covariance matrix of the
# observations that is not positive definite (after merging its identical
# rows) needs the dense code. Returns list(data, random.effects, re.terms,
# sparse).
pglmm_fit_re_list <- function(formula, data, random.effects, cov_ranef, na.action, sparse, laplace,
                              sparse.given) {
  # random.effects given as lists: the rows used, and their random terms for
  # the sparse code (see pglmm_re_list_prepare() in R/pglmm-prep.R); a covariance matrix of the
  # observations that is not positive definite (after merging its identical
  # rows) needs the dense code
  re.terms <- NULL
  if (!is.null(random.effects)) {
    if (length(cov_ranef)) {
      phyr_warn("cov_ranef is not used with random.effects (which give the covariance matrices of ",
                "their terms).")
    }
    re.prep <- pglmm_re_list_prepare(formula, data, random.effects, na.action = na.action)
    data <- re.prep$data
    random.effects <- re.prep$random.effects
    if (isTRUE(sparse) || laplace) {
      re.terms <- pglmm_sparse_terms_re(random.effects, rownames(data))
      if (!is.null(re.terms$singular)) {
        if (laplace || sparse.given) {
          phyr_abort("The covariance matrix of random.effects[[", re.terms$singular, "]] is not positive ",
                     "definite (also after merging its identical rows), which ",
                     if (laplace) "method = \"Laplace\"" else "sparse = TRUE", " does not support; ",
                     "use ", if (laplace) "method = \"PQL\" with ", "sparse = FALSE.")
        }
        sparse <- FALSE
        re.terms <- NULL
      }
    }
  }
  list(data = data, random.effects = random.effects, re.terms = re.terms, sparse = sparse)
}

# Checks of the prior weights and the known sampling variances (samp_var) for
# the code paths that support them. Returns whether the model has samp_var.
pglmm_check_engine_args <- function(data, family, bayes, sparse, laplace, optimizer) {
  if (!is.null(pglmm_prior_weights(data)) && !bayes) {
    # (with bayes = TRUE, see pglmm_engine_bayes())
    if (family == "gaussian" && !isTRUE(sparse)) {
      phyr_abort("weights of gaussian models need the sparse code (sparse = TRUE).")
    }
    if (family != "gaussian" && !laplace) {
      phyr_abort("weights of ", family, " models need method = \"Laplace\".")
    }
  }
  # known sampling variances (samp_var): gaussian models with the sparse code
  # (pglmm_engine_sparse_sv())
  has.sv <- !is.null(pglmm_samp_var(data))
  if (has.sv) {
    if (family != "gaussian") {
      phyr_abort("samp_var (known sampling variances) is only available for gaussian models.")
    }
    if (bayes) phyr_abort("samp_var is not available yet with bayes = TRUE.")
    if (!is.null(pglmm_prior_weights(data))) {
      phyr_abort("give either weights or samp_var (known sampling variances), not both.")
    }
    if (!isTRUE(sparse)) {
      phyr_abort("samp_var needs the sparse code (sparse = TRUE, the default with random terms).")
    }
    if (!is.null(optimizer) && !optimizer %in% c("nlminb", "lbfgs")) {
      phyr_warn("samp_var: models with known sampling variances are fitted with nlminb() and ",
                "analytic gradients; optimizer is not used.")
    }
  }
  has.sv
}

# The arguments of bayes = TRUE checked before the fits, which can be long,
# and INLA. Returns list(prior, marginal.summ).
pglmm_check_bayes_args <- function(prior, marginal.summ) {
  prior <- pglmm_check_choice(prior, c("pc.prior.auto", "pc.prior", "uninformative", "inla.default"), "prior")
  marginal.summ <- pglmm_check_choice(marginal.summ, c("mean", "median", "mode"), "marginal.summ")
  if (!requireNamespace("INLA", quietly = TRUE)) {
    phyr_abort("pglmm() with bayes = TRUE needs the package INLA. Install it with ",
               "install.packages(\"INLA\", repos = c(getOption(\"repos\"), ",
               "INLA = \"https://inla.r-inla-download.org/R/stable\"), dep = TRUE).")
  }
  list(prior = prior, marginal.summ = marginal.summ)
}

# The random terms of the formula, parsed and checked once for all the code
# paths, the rows with missing values dropped, and the observation-level terms
# that cannot be estimated dropped. Returns list(formula, data, re.parsed).
pglmm_fit_terms <- function(formula, data, phylo_only, zi.vars, na.action, has.sv, add.obs.re,
                            family, bayes) {
  # random terms of the formula, parsed and checked once for all the code
  # paths (pglmm_parse_re()): the formula is then in its standard form
  re.parsed <- pglmm_parse_re(formula, data, phylo_only = phylo_only)
  formula <- re.parsed$formula
  # Drop the rows with missing values in the response, the fixed effects or
  # the random terms (grouping variables and covariates of random slopes)
  # before building the random effects, so that factor levels (and thus
  # covariance matrices) are built only from the rows that are used:
  # fit(data_with_NAs) == fit(data_NAs_removed), with all code paths.
  pglmm_check_vars(formula, data)
  ok <- pglmm_complete_rows(formula, data, c(re.parsed$vars, zi.vars))
  pglmm_na_message(ok, formula, data, c(re.parsed$vars, zi.vars), na.action = na.action)
  data <- data[ok, , drop = FALSE]
  pglmm_check_levels(re.parsed$terms, data)
  # (with known sampling variances and no residual variance, add.obs.re =
  # FALSE, an observation-level term is the residual: it is kept)
  to.drop <- if (has.sv && !isTRUE(add.obs.re)) character(0) else
    pglmm_check_obs_terms(re.parsed$terms, data, formula, family, stop.all = !bayes)
  if (length(to.drop) && !bayes) {
    # observation-level terms whose variance cannot be estimated (gaussian and
    # binary data): dropped
    phyr_inform("The random term", if (length(to.drop) > 1) "s", " ", paste(to.drop, collapse = ", "),
                if (length(to.drop) > 1) " were" else " was", " dropped from the model (see the warning).",
                class = "phyr_message_obs_term")
    formula <- pglmm_drop_terms(formula, to.drop)
    re.parsed <- pglmm_parse_re(formula, data, phylo_only = phylo_only)
    formula <- re.parsed$formula
  }
  list(formula = formula, data = data, re.parsed = re.parsed)
}

# Defaults of bayes = TRUE that depend on the model (pglmm_fit()). Returns
# list(ML.init, bayes_options, ML.init.quiet).
pglmm_bayes_fit_defaults <- function(family, re.store, prep_re, ML.init, ML.init.given, bayes_options,
                                     B.init, s2.init = NULL) {
  # Zero-inflated models with repulsion (bayes = TRUE): from the default
  # starting values, INLA can end, after minutes, in a mode of the
  # hyperparameters far below the posterior mode (e.g. a nested variance of 20
  # instead of 0.2). For a zero, the log density of these families is not
  # concave in the linear predictor, and with the large variances of the
  # contrasts of sister species under repulsion (covariance V^-1), the Hessian
  # of INLA's latent field is then not positive definite: the numbers of
  # points of the integration over the hyperparameters, and the posterior
  # means, vary. Unless given, these models start from the fit by maximum
  # likelihood (ML.init = TRUE), and INLA uses a negative Hessian of the
  # likelihood of at least zero (control.inla(cmin = 0)), which gives stable
  # fits close to those of bayes = FALSE.
  if (prep_re && startsWith(family, "zeroinflated") &&
      any(unlist(lapply(re.store, function(re.term) re.term$repulsion)))) {
    if (!ML.init.given) ML.init <- TRUE
    if (is.null(bayes_options$control.inla$cmin)) bayes_options$control.inla$cmin <- 0
  }
  # Ordered beta models: from the default starting values, INLA needs two to three times as
  # many evaluations to find the mode of its 5 or more hyperparameters, and the fit by
  # maximum likelihood takes a small part of the time of INLA. (Without a message if that fit
  # is not reliable: INLA then starts from its default values.)
  ML.init.quiet <- family == "ordbeta" && prep_re && !ML.init.given && is.null(s2.init)
  if (ML.init.quiet) ML.init <- TRUE
  # Tweedie models: always, for the posterior of phi and the power (pglmm_bayes_tweedie_setup())
  if (family == "tweedie") ML.init <- ML.init.quiet <- TRUE
  # B.init only starts the fit by maximum likelihood of ML.init = TRUE (the
  # families of bayes = FALSE): INLA finds the fixed effects itself
  if (!is.null(B.init) && !(ML.init && family %in% c("gaussian", pglmm_laplace_families))) {
    phyr_warn("B.init is not used with bayes = TRUE: INLA finds the fixed effects from its own ",
              "initial values (B.init only starts the maximum likelihood fit of ML.init = TRUE).")
  }
  list(ML.init = ML.init, bayes_options = bayes_options, ML.init.quiet = ML.init.quiet)
}

# Hints (messages shown once per session) and the checks of pglmm_fit() that
# depend on the code path
pglmm_fit_hints <- function(formula, data, cov_ranef, family, bayes, sparse, laplace, prep_re, re.parsed,
                            phylo_only) {
  # (the checks first, so that no hint is shown before an error)
  # offsets are used by the Laplace code, INLA and the gaussian code; stop
  # instead of silently fitting PQL models without them
  if (!bayes && !laplace && family != "gaussian" &&
      !is.null(attr(terms(pglmm_nobars(formula)), "offset"))) {
    phyr_abort("offset() in the formula is only supported for gaussian models, with method = \"Laplace\" ",
               "(the default for the other families), or with bayes = TRUE: not with method = \"PQL\".")
  }
  if (phylo_only && !prep_re) {
    phyr_abort("phylo_only = TRUE needs random terms in the formula and cov_ranef.")
  }
  if (!bayes && !isTRUE(sparse) && !laplace) pglmm_blas_hint(nrow(data))
  if (!isTRUE(sparse) && !bayes && !laplace && prep_re && length(pglmm_re_phy_vars(re.parsed$terms))) {
    pglmm_sparse_hint(nrow(data), cov_ranef)
  }
  if (!phylo_only && prep_re) pglmm_compare_hint(re.parsed$specs, data)
  if (prep_re) {
    pglmm_center_hint(re.parsed$specs, data, cov_ranef,
                      bayes = bayes, method.cor = laplace || (family == "gaussian" && isTRUE(sparse)))
  }
  invisible(NULL)
}

# ---- the engines of pglmm_fit() ----
#
# Each takes the list m of pglmm_fit() (the model and the settings of the fit)
# and returns list(z = the fit, cov_ranef = the covariance matrices or
# phylogenies used, random.effects = the random.effects list given, if any),
# which pglmm_store_info() adds to the fit.

# The default relative tolerance of the optimizer of each engine (reltol when
# given): 1e-10 (nlminb() with analytic gradients, and the dense code, whose
# PQL estimates moved by about 1% from their starting values with 1e-6), 1e-8
# with the derivative-free optimizers of the sparse code
pglmm_default_reltol <- function(engine, model) {
  if (model$reltol.given) return(model$reltol)
  if (engine == "sparse" && !pglmm_sparse_optimizer(model) %in% c("nlminb", "lbfgs")) 1e-8 else 1e-10
}

# The optimizer of the sparse code: nlminb() with analytic gradients by default
# (also for "lbfgs"); the derivative-free optimizers of nloptr when given
pglmm_sparse_optimizer <- function(model) if (model$optimizer.given) model$optimizer else "nlminb"

# The Laplace approximation, which uses the precision matrices of the sparse
# code (also with sparse = FALSE): a phylogeny gives its sparse precision
# matrix, and a covariance matrix its (dense) inverse
pglmm_fit_laplace <- function(model) {
  z <- pglmm_cor_fit(pglmm_engine_laplace, model)
  list(z = z, cov_ranef = z$cov_ranef_updated, random.effects = if (!model$prep_re) model$random.effects)
}

# INLA with the sparse precision matrices of the random terms
pglmm_fit_bayes_sparse <- function(model) {
  # rows with missing values are dropped, and 1|obs is added, as for sparse =
  # TRUE with bayes = FALSE (not with random.effects lists, which give all the
  # random terms)
  glmm.data <- pglmm_glmm_data(model$formula, model$data, model$family, add.obs.re = model$add.obs.re, re.list = !model$prep_re,
                        re.parsed = model$re.parsed)
  dat <- glmm.data$data
  model.terms <- if (model$prep_re) {
    # repulsion: the positive definite precision matrices of
    # phylo_repulsion_kirchhoff() (kirchhoff = TRUE)
    pglmm_sparse_terms(model$formula, dat, model$cov_ranef, standardize_cov = model$standardize_cov,
                       repulsion = model$repulsion, phylo_only = model$phylo_only,
                       flow = model$sparse_method == "flow", re.parsed = model$re.parsed, kirchhoff = TRUE)
  } else {
    model$re.terms
  }
  sparse_terms <- pglmm_bayes_sparse_terms(model.terms, nrow(dat), model$sparse_method, has.obs = glmm.data$has.obs)
  s2.init <- model$s2.init
  B.init <- model$B.init
  field.init <- zi.init <- disp.init <- NULL
  if (model$ML.init) {
    # initial values from the fit by (restricted) maximum likelihood with the
    # sparse code (the Laplace approximation for binomial and poisson models),
    # in the order of sparse_terms (and the residual variance)
    init <- pglmm_bayes_ml_init(
      formula = model$formula, data = dat, family = model$family, cov_ranef = model$cov_ranef,
      random.effects = model$random.effects, REML = model$REML, add.obs.re = model$add.obs.re, maxit = model$maxit,
      standardize_cov = model$standardize_cov, phylo_only = model$phylo_only, terms = names(sparse_terms),
      repulsion = model$repulsion, B.init = B.init, ziformula = model$ziformula,
      quiet = model$ML.init.quiet, hyper = model$bayes_options$control.family$hyper
    )
    if (!is.null(init)) {
      s2.init <- init$s2
      B.init <- init$B
      field.init <- init$field
      zi.init <- init$zi.coef
      disp.init <- init$disp
    }
  }
  z <- pglmm_engine_bayes(
    formula = glmm.data$formula.nobars, data = dat, family = model$family,
    s2.init = s2.init, B.init = B.init, verbose = model$verbose,
    marginal.summ = model$marginal.summ, calc.DIC = model$calc.DIC, calc.WAIC = model$calc.WAIC,
    prior = model$prior, prior_alpha = model$prior_alpha, prior_mu = model$prior_mu,
    bayes_options = model$bayes_options, posterior.sample = model$posterior.sample,
    return.fitted.marginals = model$return.fitted.marginals, sparse_terms = sparse_terms,
    field.init = field.init, ziformula = model$ziformula, zi.init = zi.init, disp.init = disp.init
  )
  z$bayes_sparse$method <- model$sparse_method
  list(z = z, cov_ranef = model.terms$cov_ranef_updated, random.effects = if (!model$prep_re) model$random.effects)
}

# The sparse code by maximum likelihood: gaussian models (with known sampling
# variances: has.sv), and PQL for binomial and poisson models
pglmm_fit_sparse <- function(model, has.sv) {
  if (has.sv) {
    z <- pglmm_engine_sparse_sv(model)
  } else if (model$family == "gaussian") {
    z <- pglmm_cor_fit(pglmm_engine_sparse_gaussian, model)
  } else {
    z <- pglmm_engine_sparse_pql(model)
    z$method <- "PQL"
  }
  list(z = z, cov_ranef = z$cov_ranef_updated, random.effects = if (!model$prep_re) model$random.effects)
}

# The dense code: gaussian models and PQL (bayes = FALSE), or INLA with the
# covariance matrices of the random terms (bayes = TRUE)
pglmm_fit_dense <- function(model, bayes) {
  model.formula <- model$formula
  dat <- model$data
  random.effects <- model$random.effects
  if (model$prep_re) {
    dat_prepared <- prep_dat_pglmm(model.formula, dat, model$cov_ranef, model$repulsion, model$prep_re, model$family,
                                   model$add.obs.re, bayes, model$bayes_nested_matrix_as_list,
                                   standardize_cov = model$standardize_cov)
    model.formula <- dat_prepared$formula
    random.effects <- dat_prepared$random.effects
    if (model$phylo_only) random.effects <- pglmm_phylo_only_re(random.effects, model$re.parsed$terms)
    cov_ranef_updated <- dat_prepared$cov_ranef_updated
  } else {
    # (random.effects checked and reordered by pglmm_re_list_prepare())
    model.formula <- pglmm_nobars(model.formula)
    cov_ranef_updated <- NULL
  }
  if (bayes) {
    # (the warnings about the fit of the initial values are not those of the model)
    init <- withCallingHandlers(pglmm_bayes_dense_ml_init(model, model.formula, dat, random.effects), phyr_warning = function(w) {
      if (!is.null(w$check)) tryInvokeRestart("muffleWarning")
    })
    z <- pglmm_engine_bayes(
      formula = model.formula, data = dat, family = model$family, random.effects = random.effects,
      s2.init = init$s2.init, B.init = init$B.init, verbose = model$verbose,
      marginal.summ = model$marginal.summ, calc.DIC = model$calc.DIC, calc.WAIC = model$calc.WAIC,
      prior = model$prior, prior_alpha = model$prior_alpha, prior_mu = model$prior_mu,
      bayes_options = model$bayes_options, posterior.sample = model$posterior.sample,
      return.fitted.marginals = model$return.fitted.marginals, ziformula = model$ziformula,
      disp.init = init$disp.init
    )
  } else if (model$family == "gaussian") {
    z <- pglmm_engine_dense_gaussian(
      formula = model.formula, data = dat, random.effects = random.effects, REML = model$REML,
      s2.init = model$s2.init, B.init = model$B.init,
      reltol = pglmm_default_reltol("dense", model), maxit = model$maxit,
      verbose = model$verbose, cpp = model$cpp, optimizer = model$optimizer
    )
  } else { # binomial and poisson: PQL
    z <- pglmm_engine_dense_pql(
      formula = model.formula, data = dat, family = model$family, random.effects = random.effects,
      REML = model$REML, s2.init = if (is.null(model$s2.init)) 0.25 else model$s2.init, B.init = model$B.init,
      reltol = pglmm_default_reltol("dense", model), maxit = model$maxit, tol.pql = model$tol.pql,
      maxit.pql = model$maxit.pql, verbose = model$verbose, cpp = model$cpp, optimizer = model$optimizer
    )
    z$method <- "PQL"
  }
  list(z = z, cov_ranef = cov_ranef_updated, random.effects = NULL)
}

# The information that pglmm_fit() adds to the fits of all code paths: the
# formula as given, the random terms of the formula (re_terms), the covariance
# matrices or phylogenies used for them (cov_ranef; NA if none),
# standardize_cov, and random.effects lists as given (if any)
pglmm_store_info <- function(z, formula, re.store, standardize_cov, cov_ranef, random.effects = NULL) {
  z$standardize_cov <- standardize_cov
  z$formula_original <- formula
  z$re_terms <- re.store
  z$cov_ranef <- if (length(cov_ranef)) cov_ranef else NA
  z$cov_ranef_updated <- NULL
  if (!is.null(random.effects)) z$random.effects <- random.effects
  z
}

# Topics of the help of pglmm() ----

#' Families of pglmm()
#'
#' The families of [pglmm()] and [pglmm_compare()] (argument `family`): their
#' links, dispersion parameters, and the likelihoods of INLA used with
#' `bayes = TRUE`. The vignette "Usage of pglmm()" has a table of them.
#'
#' @details
#'   "nbinomial" is the negative binomial distribution for overdispersed counts, with the log
#'   link and the variance \eqn{\mu + \mu^2 / \theta}{mu + mu^2 / theta} given the random
#'   effects (as \code{lme4::glmer.nb()}, \code{glmmTMB(family = nbinom2)} and
#'   \code{MASS::glm.nb()}). Its dispersion parameter \eqn{\theta}{theta} is estimated with the
#'   other parameters (element \code{theta} of the fitted model); \eqn{\theta = \infty}{theta = Inf}
#'   is the poisson distribution. As \eqn{\theta}{theta} accounts for overdispersion, no
#'   observation-level random term is added. With \code{bayes = FALSE}, negative binomial models
#'   are always fitted with \code{method = "Laplace"}, with starting values from
#'   \code{MASS::glm.nb()}; with \code{bayes = TRUE}, with the nbinomial likelihood of INLA,
#'   whose size parameter is \eqn{\theta}{theta} (with INLA's prior, a penalized complexity
#'   prior, \code{pc.mgamma(7)}, that shrinks towards the poisson model).
#'
#'   "Gamma" (or "gamma") is the Gamma distribution for positive continuous responses (e.g.
#'   biomass, body size, durations), with the log link and the variance
#'   \eqn{\mu^2 / \nu}{mu^2 / shape} given the random effects (as \code{glm()},
#'   \code{lme4::glmer()} and \code{glmmTMB()} with \code{family = Gamma(link = "log")}). Its shape
#'   parameter \eqn{\nu}{shape} is estimated with the other parameters (element \code{shape} of the
#'   fitted model; \code{sigma()} of \code{glmmTMB} is \eqn{1/\sqrt{\nu}}{1 / sqrt(shape)}, the
#'   coefficient of variation). No observation-level random term is added. With
#'   \code{bayes = FALSE}, Gamma models are always fitted with \code{method = "Laplace"}, with
#'   starting values from \code{glm()} and \code{MASS::gamma.shape()}; with \code{bayes = TRUE},
#'   with the gamma likelihood of INLA, whose precision parameter is the shape (with INLA's prior,
#'   log-gamma(1, 0.01) on it).
#'
#'   "betabinomial" is the beta-binomial distribution for overdispersed binomial data
#'   (successes out of trials, given as \code{cbind(successes, failures)} or as proportions with
#'   the numbers of trials as \code{weights}), with the logit link: the probability of success
#'   of each observation varies as a beta distribution with mean \eqn{p}{p} and precision
#'   \eqn{\phi}{phi}, so that the variance of the number of successes out of \eqn{n}{n} trials is
#'   \eqn{n p (1 - p) (n + \phi) / (1 + \phi)}{n p (1 - p) (n + phi) / (1 + phi)} (as
#'   \code{glmmTMB(family = betabinomial())}, whose \code{sigma()} is \eqn{\phi}{phi}).
#'   \eqn{\phi}{phi} is estimated with the other parameters (element \code{phi} of the fitted
#'   model); \eqn{\phi = \infty}{phi = Inf} is the binomial distribution. As \eqn{\phi}{phi}
#'   accounts for overdispersion, no observation-level random term is added; it is an alternative
#'   to the binomial distribution with \code{1|obs}. Its overdispersion cannot be estimated with
#'   0/1 data (one trial per observation). With \code{bayes = FALSE}, only with \code{method =
#'   "Laplace"}; with \code{bayes = TRUE}, with the betabinomial likelihood of INLA, whose
#'   overdispersion is \eqn{\rho = 1 / (1 + \phi)}{rho = 1 / (1 + phi)} (with INLA's prior, normal
#'   with mean 0 and standard deviation 1.6 on the logit of \eqn{\rho}{rho}).
#'
#'   "beta" is the beta distribution for proportions strictly between 0 and 1 (e.g. percent
#'   cover, relative abundance), with the logit link, mean \eqn{\mu}{mu} and precision
#'   \eqn{\phi}{phi}: \eqn{y \sim Beta(\mu \phi, (1 - \mu) \phi)}{y ~ Beta(mu phi, (1 - mu) phi)}
#'   and \eqn{Var(y) = \mu (1 - \mu) / (1 + \phi)}{Var(y) = mu (1 - mu) / (1 + phi)} (as
#'   \code{glmmTMB(family = beta_family())}, whose \code{sigma()} is \eqn{\phi}{phi}).
#'   \eqn{\phi}{phi} is estimated with the other parameters (element \code{phi} of the fitted
#'   model). Responses of exactly 0 or 1 are not allowed: use "ordbeta", or
#'   "betabinomial" for numbers of successes out of trials. Prior weights multiply the log density. With
#'   \code{bayes = FALSE}, only with \code{method = "Laplace"}; with \code{bayes = TRUE}, with the
#'   beta likelihood of INLA, whose precision parameter is \eqn{\phi}{phi} (with INLA's prior,
#'   log-gamma(1, 0.1) on it).
#'
#'   "ordbeta" is ordered beta regression (Kubinec 2023), for proportions that can be exactly 0
#'   or 1 (e.g. percent cover with absences), as \code{glmmTMB(family = ordbeta())}. One linear predictor \eqn{\eta}{eta} (logit link) and two cutpoints
#'   \eqn{c_0 < c_1}{c0 < c1} give the probabilities of 0,
#'   \eqn{1 - logit^{-1}(\eta - c_0)}{1 - plogis(eta - c0)}, and of 1,
#'   \eqn{logit^{-1}(\eta - c_1)}{plogis(eta - c1)}; the other values have the "beta" distribution with
#'   mean \eqn{\mu = logit^{-1}(\eta)}{mu = plogis(eta)} and precision \eqn{\phi}{phi}. The elements
#'   \code{phi}, \code{cutzero} and \code{cutone} of the fitted model are their estimates.
#'   Without any 0 in the data, \code{cutzero} is \code{-Inf} (0 has a probability of zero), and
#'   without any 1, \code{cutone} is \code{Inf}; without both, it is the "beta" model.
#'   \code{fitted()} and \code{predict(type = "response")} give the mean of the response with its
#'   values of 0 and 1, and \code{predict(type = "conditional")} gives \eqn{\mu}{mu} (as
#'   \code{predict(type = "response")} of \code{glmmTMB}, version 1.1.15). The same effects apply to
#'   the presence and to the proportion where present: if they can differ, fit two models
#'   (e.g. "binomial" for the presence, and "beta" for the values above zero). With
#'   \code{bayes = FALSE}, only with \code{method = "Laplace"}; with \code{bayes = TRUE}, with the
#'   likelihood "obeta" of INLA, whose cutpoints are \eqn{m - w}{m - w} and \eqn{m + w}{m + w}, with the
#'   priors \eqn{m \sim N(0, 5^2)}{m ~ N(0, 5^2)} and \eqn{w}{w} exponential with mean 10 (INLA's
#'   defaults are much narrower), and INLA's prior of \eqn{\phi}{phi}, log-gamma(1, 0.1). If the response has only 0s or only 1s
#'   besides the values in between, the other cutpoint is infinite, and the one estimated has a prior
#'   with mean 0 and standard deviation 5.
#'
#'   "ordinal" is the cumulative logit (proportional odds) model for ordered categories, such as cover
#'   classes, condition scores or "rare" < "common" < "abundant", as \code{ordinal::clmm()}. The response is an ordered factor, or
#'   whole numbers; levels without observations are dropped. With the linear predictor \eqn{\eta}{eta} and
#'   the cutpoints \eqn{c_1 < c_2 < \ldots}{c1 < c2 < ...}, \eqn{P(y \le k) =
#'   logit^{-1}(c_k - \eta)}{P(y <= k) = plogis(c_k - eta)}: positive effects are towards the
#'   higher categories, and \eqn{\exp(\beta)}{exp(beta)} is the odds ratio of being above any
#'   cutpoint. The first cutpoint is 0 and the model has an intercept, which is
#'   \eqn{logit(P(y > 1))}{logit(P(y > 1))} with the covariates and random effects at 0 (as in MCMCglmm);
#'   the thresholds of \code{clmm()}, which has no intercept, are the cutpoints minus the intercept. The element
#'   \code{cutpoints} of the fitted model has the cutpoints. With two categories, it is the
#'   binomial model. \code{predict(type = "prob")} gives the probability of each category, and
#'   \code{fitted()} and \code{predict(type = "response")} the mean of the category numbers 1, 2, ...,
#'   which depends on equal distances between them. With \code{bayes = FALSE}, only with \code{method =
#'   "Laplace"}; with \code{bayes = TRUE}, INLA fits the same likelihood as a regression of binary data (its
#'   likelihood "pom" has no intercept and at most 10 categories), with normal priors of the
#'   cutpoints, with a standard deviation of 10 around their values without covariates.
#'
#'   "tweedie" is the Tweedie distribution (compound poisson-gamma) for responses that are positive and
#'   continuous, or exactly zero, such as the biomass of a plot: the sum of a poisson number of gamma
#'   variables. It has the log link, the mean \eqn{\mu}{mu} and the variance \eqn{\phi \mu^p}{phi mu^p} given the
#'   random effects (as \code{glmmTMB(family = tweedie())}). The dispersion \eqn{\phi}{phi} and the
#'   power \eqn{p}{p}, between 1 and 2, are estimated with the other parameters (elements \code{phi}
#'   and \code{power} of the fitted model). The probability of zero is
#'   \eqn{\exp(-\mu^{2 - p} / (\phi (2 - p)))}{exp(-mu^(2 - p) / (phi (2 - p)))}: zeros are more likely where the mean
#'   is small; if the zeros have other causes, use "hurdle.Gamma". With \code{bayes = FALSE}, only with \code{method = "Laplace"}; with
#'   \code{bayes = TRUE}, with the tweedie likelihood of INLA, with \eqn{\phi}{phi} and \eqn{p}{p} fixed at
#'   their posterior mode: with both free, numerical errors made the credible intervals of the variances of large data
#'   several times too narrow. Their posterior is a normal approximation on the scales
#'   \eqn{\log(\phi)}{log(phi)} and logit of \eqn{p - 1}{p - 1}, from the maximum likelihood fit and the
#'   normal priors with means of 0 and standard deviations of 10 and 1.5 (with other priors or fixed values in
#'   \code{control.family} of \code{bayes_options}, from the maximum of the likelihood times these priors); its uncertainty is not in the
#'   intervals of the other parameters, which depend little on it. The DIC and the WAIC include it, by a second-order
#'   approximation: about 2 units for each of the two parameters, and 0 if its prior determines it. A power within 0.01 of 1 or
#'   2, the limits of its range, gives a warning (an error with \code{bayes = TRUE}, unless \eqn{p}{p} is
#'   given as a fixed hyperparameter): at 2, e.g. for responses without zeros, the distribution is a "Gamma" one.
#'
#'   "hurdle.Gamma" is for the same responses, with separate models of the zeros and of the positive values: \eqn{y
#'   = 0}{y = 0} with the probability \code{zi}, and from the "Gamma" distribution with mean
#'   \eqn{\mu}{mu} (log link) and the parameter \code{shape} otherwise, as \code{glmmTMB(family = ziGamma(link =
#'   "log"), ziformula = ~1)}. \code{zi} is the same for all observations, or depends on the
#'   covariates of \code{ziformula} (fixed effects only). The fixed and random effects of \code{formula}
#'   are those of the positive values: for random effects of the zeros, fit two models, "binomial" for the presence and
#'   "Gamma" for the positive values. \code{fitted()} and \code{predict(type =
#'   "response")} give the mean of \eqn{y}{y}, \eqn{(1 - zi) \mu}{(1 - zi) mu}, and \code{predict(type =
#'   "conditional")} gives \eqn{\mu}{mu}. With \code{bayes = FALSE}, only with \code{method =
#'   "Laplace"}; with \code{bayes = TRUE}, INLA fits the two parts separately, as they have no
#'   common parameters, with the priors of "Gamma" and those of \code{zi} of the zero-inflated families
#'   (the element \code{inla.model} is the fit of the positive values, and its element \code{hurdle} has
#'   that of the zeros). If covariates of \code{ziformula} separate the zeros from the positive values perfectly, their
#'   coefficients are infinite with \code{bayes = FALSE}: there is a warning, and they have no standard errors.
#'
#'   "zeroinflated.poisson" and "zeroinflated.nbinomial" are the poisson and negative binomial
#'   distributions with zero inflation: \eqn{y = 0}{y = 0} with the probability \code{zi}, and from
#'   the count distribution with mean \eqn{\mu}{mu} (log link) otherwise, so that the mean of
#'   \eqn{y}{y} is \eqn{(1 - zi) \mu}{(1 - zi) mu}. With \code{bayes = FALSE}, \code{zi} is the same
#'   for all observations (as \code{glmmTMB(ziformula = ~1)}), or depends on covariates
#'   (\code{ziformula}), and is estimated with the other
#'   parameters (element \code{zi} of the fitted model, and \code{theta} for the negative
#'   binomial), with the Laplace approximation; \code{fitted()} and \code{predict(type =
#'   "response")} give the mean of \eqn{y}{y}, \eqn{(1 - zi) \mu}{(1 - zi) mu}. The
#'   observation-level term \code{1|obs} is added to zero-inflated poisson models, as to poisson models
#'   (\code{add.obs.re = FALSE} gives the model of \code{glmmTMB()}); it acts on the count
#'   part. With \code{bayes = TRUE}, it is not added to models with \code{weights} that are not all
#'   one, for which INLA is not reliable.
#'
#'   "zeroinflated.binomial" is the binomial distribution (logit link) with zero inflation:
#'   \eqn{y = 0}{y = 0} with the probability \code{zi}, and from the binomial distribution with
#'   the probability \eqn{p}{p} otherwise, so that \eqn{P(y = 0) = zi + (1 - zi) (1 - p)^n}{P(y
#'   = 0) = zi + (1 - zi) (1 - p)^n} for \eqn{n}{n} trials and the mean proportion of successes
#'   is \eqn{(1 - zi) p}{(1 - zi) p} (as \code{glmmTMB(family = binomial, ziformula = ~1)}). The
#'   response is given as for binomial models; with 0/1 data, the zero inflation is hardly
#'   distinguishable from a lower \eqn{p}{p}. As for the other zero-inflated families, with
#'   \code{bayes = FALSE}, \code{zi} is estimated with the other parameters with the Laplace
#'   approximation (element \code{zi} of the fitted model). The observation-level term
#'   \code{1|obs} is added when there is more than one trial, as to binomial models.
#'
#'   With \code{bayes = TRUE}, the zero-inflated families are the "zeroinflated...1" likelihoods
#'   of INLA, with the same parameters (with INLA's prior on \code{zi}, normal with mean -1 and
#'   standard deviation 2.2 on its logit); with covariates in \code{ziformula}, they are its
#'   "0poisson" and "0binomial" likelihoods. With \code{repulsion = TRUE}, these fits are slow (see
#'   \code{ML.init}).
#' @seealso [pglmm()], [pglmm-engines], [pglmm-bayes]
#' @name pglmm-families
NULL

#' How pglmm() fits models by maximum likelihood
#'
#' How [pglmm()] fits models with `bayes = FALSE`: the sparse code (argument
#' `sparse`), and the Laplace approximation and penalized quasi-likelihood
#' (argument `method`). The arguments named are those of [pglmm()] and [pglmm_control()].
#'
#' @section The sparse code (`sparse`):
#'   Whether to fit the model with the sparse precision matrix of the phylogeny
#'   (\code{TRUE}) or with the dense covariance matrices (\code{FALSE}). The default,
#'   \code{NULL}, is \code{TRUE} for all models with random terms (in the formula or in
#'   \code{random.effects}), except when a covariance matrix of the observations in
#'   \code{random.effects} is singular (see \code{random.effects}); \code{sparse = FALSE} is kept as a reference. Both give the same model; the estimates can differ
#'   slightly, as the optimizers differ (for binomial and poisson models fitted by PQL, the
#'   log-likelihood also depends on the path of the iterations). With \code{TRUE}, the model is
#'   fitted with the sparse
#'   precision matrix of the phylogeny (which includes its internal nodes) and a sparse Cholesky
#'   decomposition, instead of the dense phylogenetic covariance matrix. This gives the same
#'   likelihood, but the time and memory needed grow about linearly with the number of species,
#'   so that models with thousands of species can be fitted. Nested terms (e.g.
#'   \code{(1 | sp__@site)}, \code{(1 | sp@site__)}, \code{(1 | sp__@site__)}, \code{(1 | sp@site)})
#'   use the precision matrix of the Kronecker product of the two covariance matrices; their
#'   time grows about linearly with the number of species and somewhat faster than linearly
#'   with the number of sites. With \code{repulsion = TRUE}, the precision matrix of the
#'   phylogeny becomes its (dense) covariance matrix, which is written with the internal nodes as
#'   auxiliary variables, and a sparse \eqn{LDL'} decomposition of a larger (indefinite) matrix
#'   is used instead. INLA (\code{bayes = TRUE}) needs a positive definite precision matrix:
#'   there, the phylogeny is a field over its branches, with a precision proportional to the
#'   length of each branch, and a stiff penalty at each internal node that makes the value of
#'   its branch the sum of those of its children (as currents in an electrical network, the
#'   values of the tips being the sources). The precision matrix of the tips is then the
#'   covariance matrix of the phylogeny (to about \eqn{10^{-4}}, and their covariance matrix
#'   to about \eqn{10^{-6}}), and the matrix is sparse (the dense code, \code{sparse = FALSE},
#'   uses the dense inverse of the covariance matrix of all observations, whose time grows with
#'   their cube). Binomial and poisson models fitted with \code{method = "PQL"} use the same
#'   penalized quasi-likelihood (PQL) iterations as with \code{sparse = FALSE} (same updates and
#'   convergence rules, \code{tol.pql} and \code{maxit.pql}); at each iteration, the working
#'   weights change only the values of the sparse matrix, and the observation-level term
#'   \code{1|obs} is folded into the weights. A covariance matrix in \code{cov_ranef} (or in
#'   \code{random.effects}) that is the covariance matrix of a phylogeny (e.g. from
#'   \code{ape::vcv(tree)}, to numerical precision) is converted back to that phylogeny, whose
#'   precision matrix is sparse; other covariance matrices (e.g. one made from distances; for sites on
#'   a map, [pglmm_mesh()] has a sparse precision matrix) are used through
#'   their inverse, which is dense, so their time grows with the cube of the number of levels
#'   (e.g. about 35 s versus 1 s with the phylogeny for 1000 species and 10 sites). Give the
#'   phylogeny itself when there is one. With \code{bayes = TRUE}, the model is given to INLA
#'   with one of the sparse representations of \code{sparse_method}; \code{sparse = FALSE} gives the dense INLA model.
#'
#'   With \code{bayes = FALSE}, the variances (for gaussian models, relative to the residual variance; for binomial and
#'   poisson models fitted with \code{method = "PQL"}, at each PQL iteration) are estimated with \code{nlminb()} and the analytic
#'   gradient of the likelihood, with a relative tolerance \code{reltol = 1e-10} by default.
#'   The gradient needs the entries of the inverse of the sparse matrix on its pattern (its
#'   selected inverse, from the Cholesky factor, in C++), which cost about as much as a
#'   factorization. As for \code{method = "Laplace"}, the variances are optimized multiplied by
#'   their \code{scale_factors}, with a lower bound of zero (in practice \eqn{10^{-12}},
#'   reported as zero). As a phylogenetic term such as \code{1|sp__} and its non-phylogenetic
#'   partner \code{1|sp} are nearly confounded, the likelihood can have a local optimum where both
#'   variances are positive, and a better one where one of them is zero; the optimization is thus
#'   also started from the two "corners" where one of these variances has their sum and the other
#'   is zero, and the best solution is kept (each corner is first tried with a few iterations, and
#'   the optimization goes on only if it is then already better). Derivative-free
#'   optimizers can be used with \code{optimizer = "subplex"},
#'   \code{"nelder-mead-nlopt"} or \code{"bobyqa"} (with \code{reltol = 1e-8} by default);
#'   \code{"lbfgs"} also uses \code{nlminb()} and the gradient. \code{ranef(condVar = TRUE)}
#'   uses the selected inverse too.
#'
#'   The sparse precision matrix exists because the trait evolves along the branches as a
#'   Markov process (the value at a node depends only on its parent). This is not limited to
#'   Brownian motion: any model that is Brownian motion on a tree with transformed branch
#'   lengths can be used by passing the transformed phylogeny in \code{cov_ranef}, e.g. an
#'   Ornstein-Uhlenbeck (OU) model with a fixed \eqn{\alpha}
#'   (\code{phylolm::transf.branch.lengths(tree, model = "OUfixedRoot", parameters = list(alpha = a))$tree}
#'   or \code{geiger::rescale(tree, "OU", alpha = a)}), Pagel's \eqn{\lambda}, \eqn{\kappa}, or
#'   \eqn{\delta}, or early burst. As with \code{sparse = FALSE}, the parameters of these models
#'   (e.g. \eqn{\alpha}) are not estimated by \code{pglmm()}; they can be chosen by fitting the
#'   model over a grid of values and comparing the log-likelihoods, which is fast with
#'   \code{sparse = TRUE}. With \code{standardize_cov = "diag"} or \code{"det"}, the overall scale of the
#'   transformed tree (e.g. \eqn{\sigma^2} of the OU model) has no effect. The OU transformation
#'   is exact for ultrametric trees; for non-ultrametric trees, check that it matches the
#'   assumption about the root. Covariance matrices that cannot be written as a tree with
#'   non-negative branch lengths (e.g. an arbitrary similarity matrix) are used through their
#'   (dense) inverse; give the transformed phylogeny itself, not its covariance matrix, if it
#'   has been rounded.
#'
#' @section Laplace approximation and PQL (`method`):
#'   For binomial (logit link) and poisson models with \code{bayes = FALSE}, the
#'   approximation of the likelihood (the other families, and binomial models with the probit
#'   or cloglog link, are always fitted with \code{"Laplace"}):
#'   \code{"Laplace"} (default) for the Laplace approximation of the
#'   marginal likelihood, as in \code{lme4::glmer()} (with \code{nAGQ = 1}) and
#'   \code{glmmTMB}, or \code{"PQL"} for penalized quasi-likelihood. PQL is known to underestimate the variances of
#'   random terms, and to shrink the fixed effects towards zero, for binary data and counts
#'   with small means; the Laplace approximation is much less biased, and its
#'   log-likelihood approximates the marginal likelihood of the model, so that it can be
#'   used for likelihood ratio tests ([pglmm_profile_LRT()]) and AIC (the log-likelihood
#'   of PQL is that of a gaussian model of the working response). Ignored for gaussian
#'   models (their likelihood is exact) and with \code{bayes = TRUE}.
#'
#'   With \code{"Laplace"}, the model is always fitted with the precision matrices used by
#'   \code{sparse = TRUE}, whatever the value of \code{sparse}: a phylogeny gives the sparse
#'   precision matrix of all its nodes, and a covariance matrix in \code{cov_ranef} its (dense)
#'   inverse. The time to fit a model thus grows about linearly with the number of species,
#'   and nested terms, \code{repulsion} and \code{random.effects} are supported (except a
#'   singular covariance matrix of the observations, see \code{random.effects}). The mode of
#'   the random effects
#'   (including the observation-level term \code{1|obs}) is found by Newton iterations. (In the
#'   zero-inflated poisson and binomial families, \code{1|obs} is integrated out of the density of each
#'   observation by numerical quadrature instead: the effect of an observed zero can have two
#'   modes, an extra zero or a zero of the count distribution, where the Laplace
#'   approximation breaks down. \code{weights} then multiply the integrated log density, as if the
#'   rows were repeated, each copy with its own value of \code{1|obs}; in the other families, they
#'   multiply the log density given one value of \code{1|obs} for each row, as in
#'   \code{glmmTMB()}.) The
#'   variances of the random terms are estimated first with the fixed effects at the mode
#'   (as \code{glmer(nAGQ = 0)}); this is the final fit with \code{REML = TRUE}, where the
#'   fixed effects are integrated out (as \code{glmmTMB(REML = TRUE)}) and their covariance
#'   matrix includes the uncertainty of the variances. With \code{REML = FALSE}, the fixed effects and
#'   the variances are then estimated jointly (as \code{glmer(nAGQ = 1)} and
#'   \code{glmmTMB}), and the covariance matrix of the fixed effects is from the inverse of
#'   the (numerical) Hessian of the log-likelihood over the fixed effects and the standard
#'   deviations of the random terms, as in these packages. The optimizer is
#'   \code{nlminb()}, on the scale of the variances multiplied by their \code{scale_factors}
#'   (the variances of an average level, with a lower bound of zero; the default starting
#'   values are 0.25 on this scale), and of the dispersion parameter of the families that have
#'   one, on a scale where zero is the simpler model when there is one (\eqn{1/\theta}{1/theta}
#'   of negative binomial models, 1/shape of Gamma models, \eqn{1/\phi}{1/phi} of beta and
#'   beta-binomial models, and the odds \eqn{zi / (1 - zi)}{zi / (1 - zi)} of zero inflation),
#'   with analytic gradients, restarted from the
#'   corners of the
#'   variances of phylogenetic terms and their partners (see \code{sparse});
#'   \code{optimizer}, \code{tol.pql} and
#'   \code{maxit.pql} are not used. [ranef()] gives the conditional modes of the random
#'   effects, and \code{condVar = TRUE} their conditional standard deviations from the
#'   Hessian of the Laplace approximation (conditional on the estimates of the parameters).
#'   [pglmm_iV()] gives the inverse of the covariance matrix of the working response at
#'   the mode.
#'
#'   Choosing between them:
#'   \itemize{
#'     \item \code{"PQL"}: often faster (about 1--3 times
#'       with \code{sparse = TRUE}), supports every model of binomial (logit link) and poisson
#'       data (including singular matrices in \code{random.effects}, with \code{sparse = FALSE}),
#'       but no other family. But its
#'       estimates are biased for binary data: compared with \code{"Laplace"} (and
#'       \code{glmer()}/\code{glmmTMB}), the fixed effects were about 5--10% closer to zero
#'       and the variances of random terms about 10--30% smaller in our comparisons. For counts,
#'       the differences were small (variances a few percent smaller). Its log-likelihood is not that
#'       of the model, so AIC and likelihood ratio tests (including tests for phylogenetic
#'       signal with [pglmm_profile_LRT()]) are only rough approximations.
#'     \item \code{"Laplace"} (default): gives the same estimates and log-likelihood as
#'       \code{lme4::glmer()} and \code{glmmTMB} (to optimizer tolerance), much less biased
#'       estimates (about unbiased fixed effects with \code{REML = FALSE}, and the least biased
#'       phylogenetic variance with \code{REML = TRUE}), and a log-likelihood that can be used
#'       for AIC and likelihood ratio tests. Still much faster than \code{glmmTMB} for large
#'       phylogenies (e.g. 1 s versus about 60 s for 2000 species). Use it when the variances
#'       of random terms, tests of phylogenetic signal, or model comparisons matter, especially
#'       for binary data. It is an approximation too: for binary data with few observations
#'       per species, the variances (especially the phylogenetic one) remain underestimated
#'       with \code{REML = FALSE}, as with any maximum likelihood fit; \code{REML = TRUE}
#'       reduces this bias.
#'   }
#' @seealso [pglmm()], [pglmm-families], [pglmm-bayes]
#' @name pglmm-engines
NULL

#' Bayesian fits of pglmm() with INLA
#'
#' When to use `bayes = TRUE` in [pglmm()], the priors of the variances, the
#' starting values, and how phylogenies are given to INLA. The arguments named
#' are those of [pglmm()] and [pglmm_control()].
#'
#' @section Maximum likelihood or Bayesian fit (`bayes`):
#'   Whether to fit a Bayesian version of the PGLMM with the package \code{INLA}
#'   (\code{TRUE}), or to estimate the parameters by (restricted) maximum likelihood
#'   (\code{FALSE}, the default). Both fit the same models, for all the families, and give
#'   similar estimates: in simulations of \code{y ~ x + (1|sp__) + (1|site) + (1|sp__@site)}
#'   (200 species at 25 sites to 2000 species at 50 sites, all the families), the fixed effects
#'   agreed to about 0.02, the nested and dispersion parameters to a few percent, and the
#'   posterior means of the phylogenetic and site variances mostly within 13% (site
#'   variances were often larger, as their posteriors are skewed to the right). Choose
#'   by what you need from the fit, not by the size of the data:
#'   \itemize{
#'   \item \code{bayes = FALSE} is faster at all the sizes we tried: \code{bayes = TRUE} took
#'     2 to 6 times as long (INLA also has a fixed cost of 1 to 2 seconds per fit; up to 30
#'     times for gaussian models with complete data), e.g. 8 to 23 s versus 51 to 110 s for
#'     100,000 observations (2000 species, 50 sites; see the vignette "Performance benchmark"),
#'     and the ratio did not decrease with the size of the data. Its estimates
#'     and log-likelihood are those of \code{lme4} and \code{glmmTMB}, and it gives REML
#'     estimates, likelihood ratio tests (\code{anova()}, [pglmm_profile_LRT()],
#'     [pglmm_boot_LRT()]), profile likelihood intervals of the variances (\code{confint()}),
#'     AIC and BIC.
#'   \item \code{bayes = TRUE} gives posterior distributions: credible intervals of all the
#'     parameters, including the variances and dispersion parameters, with priors (see
#'     \code{prior}) that keep the uncertainty of variances that the data hardly identify
#'     (where maximum likelihood can give a point estimate of zero), the marginal likelihood,
#'     DIC and WAIC, and posterior simulations. Use it when you want these. A lower credible limit of a
#'     variance above zero does not show that the term is needed (see below).
#'   }
#'   Large data sets are not a reason to use \code{bayes = TRUE}: with the sparse code and the Laplace approximation for all the families, the time of
#'   \code{bayes = FALSE} also grows about linearly with the number of species. With
#'   \code{repulsion = TRUE}, \code{bayes = TRUE} took 2 to 5 times as long (e.g. 19 to 32 s
#'   instead of 5 to 6 s for zero-inflated models with 500 species at 30 sites).
#'
#' @section Priors (`prior`):
#'   The coefficients of a \code{ziformula} with covariates (logit scale) have normal priors: with
#'   mean -1 and standard deviation 2.2 for the intercept (at the means of the covariates), as
#'   for a constant \code{zi}, and with mean 0 and standard deviation 2.5, per standard deviation of
#'   the covariate, for the others.
#'
#'   The correlation of a random intercept and slope, \code{(1 + x|sp)}, has a uniform prior
#'   between -1 and 1 with all the options; the priors of the two variances are those of
#'   independent terms.
#'
#'   The prior of the variances of the random terms. Only used if
#'   \code{bayes = TRUE}. There are currently four options:
#'   "pc.prior.auto" (the default), a penalized complexity
#'   prior (\href{https://arxiv.org/abs/1403.4630v3}{Simpson et al. 2017}) on the standard
#'   deviation of each random term, with parameters chosen from the data: for gaussian models,
#'   \eqn{P(sd > 3 s) = 0.01}, with \eqn{s} the residual standard deviation of the linear model of
#'   the fixed effects (\code{lm()}); for the other families, \eqn{P(sd > 1) = 0.1} on the scale of
#'   the link function. The standard deviation is the square root of the variance of the term
#'   (\code{s2r} or \code{s2n}): with \code{standardize_cov = "diag"} (the default), that of a level
#'   of a term with a covariance matrix (whose mean diagonal is one); with \code{"det"} or
#'   \code{"none"}, that of a level is \code{sqrt(scale_factors)} times larger. For random slopes
#'   (e.g. \code{x|sp__}), whose standard deviation is per unit of the covariate, the bound
#'   (\eqn{3 s} or 1) is divided by the root mean square of the covariate, so that the prior does
#'   not depend on its units (as for intercepts, on the scale of the response). It is weakly
#'   informative: it shrinks the variances that the data do not support towards zero, but not onto
#'   it. It also shrinks large variances on the scale of the link function of the other families
#'   when the data say little about them: in simulations of binary data of 40 species at 10 sites
#'   with a phylogenetic variance of 3 (on the logit scale), its posterior means averaged 2.4,
#'   while the maximum likelihood estimates averaged 3.2; when such variances are expected, set
#'   the bound with \code{prior = "pc.prior"} and \code{prior_mu} (e.g. \code{prior_mu = 5}
#'   gave 3.7). "inla.default" uses the default priors of
#'   \code{INLA}, log-gamma(1, 5e-5) on the precisions, which
#'   puts most of its weight on variances near 1e-4: when the data do not tell a variance from
#'   zero (e.g. \code{1|sp} and \code{1|sp__} with few species, or nested terms with binary data),
#'   its posterior collapses onto it, and a warning says so. In simulations of
#'   \code{y ~ x + (1|sp__) + (1|site) + (1|sp__@site)}, "pc.prior.auto" avoided these
#'   collapses, and its 95% credible intervals of the variances covered the true values
#'   90-97% of the time (as the profile likelihood intervals of \code{bayes = FALSE}); with
#'   "inla.default", 30-90%. "pc.prior" sets the parameters of this prior with \code{prior_mu}
#'   and \code{prior_alpha}, \eqn{P(sd > mu) = alpha} (see \code{INLA::inla.doc("pc.prec")}), the
#'   same for all terms (for random slopes, the sd per unit of the covariate);
#'   "uninformative" sets a very flat one, \eqn{P(sd > 100) = 0.99} (generally not recommended,
#'   but it may give estimates closer to the maximum likelihood estimates). The residual variance
#'   of gaussian models keeps the default prior of INLA with all options.
#'
#' @section Credible intervals of small variances:
#'   The posterior of a variance has no mass at zero, so that its lower credible limit is always above
#'   zero, also for a term without any effect. For variances that the data hardly identify, the lower limits of INLA are also
#'   too high: compared with exact posteriors, the probability below the lower 95% limit was up to
#'   20% instead of 2.5% (the means, medians and upper limits were close). To test whether a random term
#'   is needed, fit the model with \code{bayes = FALSE} and use [pglmm_profile_LRT()] or [pglmm_boot_LRT()].
#'
#' @section Units of the response (gaussian models):
#'   INLA's default prior of the residual precision and its numerical methods suit
#'   responses with a residual standard deviation around 1. INLA is thus given the
#'   response divided by a power of ten close to its residual standard deviation (from
#'   [lm()] with the fixed effects), and all its results (also in `inla.model`, except its
#'   call, `inla.model$.args`) are converted back to the units of the response. Priors given
#'   with `prior_mu` are in the units of the response. With `control.family`, `control.mode`,
#'   linear combinations or priors of the fixed effects in `bayes_options`, whose values are
#'   in the units of the response, the response is given as it is, with a message if its
#'   residual standard deviation is far from 1.
#'
#' @section Starting values (`ML.init`):
#'   Zero-inflated models with
#'   \code{repulsion} use it unless \code{ML.init} is given, and INLA then uses a negative
#'   Hessian of the likelihood of at least zero (\code{control.inla = list(cmin = 0)}, unless
#'   given in \code{bayes_options}): from the default starting values, INLA could take minutes
#'   and end in a mode far from that of the posterior (e.g. a nested variance of 20 instead of
#'   0.2), and its posterior means varied, because the log density of a zero of these families
#'   is not concave and the contrasts of sister species have large variances under repulsion.
#'
#'   Ordered beta models (\code{"ordbeta"}) also use it, unless \code{ML.init} or \code{s2.init} is
#'   given: INLA then needs about half of the evaluations or fewer, with the same results.
#'
#'   Tweedie models (\code{"tweedie"}) always use it, as the posterior of the dispersion and the power comes from that fit
#'   (see [pglmm-families]).
#'
#' @section Phylogenetic terms in INLA (`sparse_method`):
#'   With \code{sparse = TRUE} and \code{bayes = TRUE}, how the
#'   phylogenetic terms are given to INLA. \code{"precision"} (default): as a latent field
#'   over all nodes of the phylogeny (tips and internal nodes, without the root), with the
#'   sparse precision matrix of \code{sparse = TRUE}; the posterior of the internal nodes
#'   (ancestral states) comes with the fit. \code{"flow"}: in the phylogenetic flow
#'   representation of the phyf and fibre packages, as independent rates of evolution
#'   \eqn{r_b} on the branches, \eqn{u_i = \sum_b \ell_b r_b} for the branches \eqn{b} from
#'   the root to tip \eqn{i}, with \eqn{r_b \sim N(0, \sigma^2 / \ell_b)} and \eqn{\ell_b}
#'   the (standardized) branch lengths. The trait then changes by \eqn{\ell_b r_b} along
#'   each branch, with variance \eqn{\sigma^2 \ell_b}, so that the covariance matrix of the
#'   tips is the same as with \code{"precision"} (Brownian motion), and the two give the
#'   same model; \code{"flow"} gives the posterior of the rates, on the scale of the trait
#'   per unit of branch length of the phylogenies in \code{cov_ranef}. For nested terms with
#'   phylogenies (e.g. \code{(1 | sp__@site)}, \code{(1 | sp__@site__)}), the rates are those
#'   of the pairs of branches (or of a branch and a level), from the row-wise Kronecker
#'   product of the two flow matrices, with \eqn{r \sim N(0, \sigma^2 / (\ell_1 \ell_2))},
#'   which gives the covariance matrix of the Kronecker product of the two covariance
#'   matrices. Terms without phylogeny are the same with both methods. The estimates of the
#'   rates (\code{"flow"}) or of the nodes of non-nested phylogenetic terms
#'   (\code{"precision"}) are in \code{bayes_sparse$latent} of the fitted model. Both methods
#'   report the marginal log-likelihood of the model (\code{logLik}; with \code{"flow"}, INLA's
#'   value with the matrix \code{A} can differ from that of \code{"precision"} by about one
#'   unit); \code{"flow"} is only available with \code{bayes = TRUE} for now. Covariance
#'   matrices and the terms of \code{random.effects} are given to INLA with their precision
#'   matrices with both methods. \code{ranef()} gives the posterior summaries of the levels
#'   in the data (for phylogenies, the tips; the internal nodes are in
#'   \code{bayes_sparse$latent}); with \code{"flow"}, the value of a level is a sum of
#'   rates, whose posterior mean is exact and whose other summaries come from 1000 samples
#'   of the joint posterior (which needs \code{posterior.sample = TRUE}). With
#'   \code{repulsion = TRUE}, the terms with repulsion are given to INLA with their (sparse)
#'   precision matrix with both methods (see \code{sparse}): their covariance matrix, the
#'   inverse of that of the phylogeny, has no sparse flow representation. With \code{"flow"},
#'   the rates are linked to the observations by the matrix
#'   \code{A} of \code{control.predictor} of INLA (as in fibre), so \code{inla.model} has more
#'   fitted values than observations (the first ones are those of the observations).
#'   \code{"flow"} is slower: the matrix factorized by INLA links each branch to all
#'   the branches above and below it (instead of each node to its parent only with
#'   \code{"precision"}), so its size grows with the number of branches from the root to
#'   the tips. In our tests, the two took about the same time up to 1000 species, and
#'   \code{"flow"} was about 1.5 to 3.5 times slower for 5000 to 20000 species or for
#'   community models (species by sites), and 60 times slower for a very unbalanced
#'   (ladder-like) phylogeny of 1000 species. Use it when the posterior of the rates is of
#'   interest.
#' @seealso [pglmm()], [pglmm-families], [pglmm-engines]
#' @examples
#' \donttest{
#' if (requireNamespace("INLA", quietly = TRUE)) {
#'   set.seed(1)
#'   tree <- ape::rcoal(20, tip.label = paste0("sp", 1:20))
#'   d <- expand.grid(sp = tree$tip.label, site = paste0("s", 1:8), stringsAsFactors = FALSE)
#'   d$x <- rnorm(nrow(d))
#'   d$count <- rpois(nrow(d), exp(0.5 + 0.4 * d$x + rnorm(8, 0, 0.4)[as.integer(factor(d$site))]))
#'   fit <- pglmm(count ~ x + (1 | sp__) + (1 | site), data = d, family = "poisson",
#'                cov_ranef = list(sp = tree), bayes = TRUE)
#'   print(summary(fit)) # posterior summaries, with credible intervals
#' }
#' }
#' @name pglmm-bayes
NULL
