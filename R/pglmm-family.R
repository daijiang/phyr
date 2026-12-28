# Families of non-gaussian models with bayes = FALSE ----
#
# As the family objects of stats and of glmmTMB (make_family(): name, link
# functions from make.link(), variance, deviance residuals, initialization),
# each family of the Laplace code (method = "Laplace") is described by a list
# ("family spec") from pglmm_family_spec(), which the fitting code and the
# methods (fitted(), residuals(), simulate(), family(), summary()) use instead
# of branching on the name of the family. glmmTMB computes the log density in
# C++ (one switch over the families) and gets its derivatives by automatic
# differentiation; here a family gives, for the linear predictor eta, the
# mean and the log density with its first three derivatives in eta (the
# score, the observed information and its derivative), which is all that the
# Laplace approximation and its analytic gradient need (see
# pglmm_laplace_prep()).
#
# To add a family: write its constructor (below) and add it to
# pglmm_family_spec() and pglmm_laplace_families (and to
# pglmm_laplace_only_families if PQL cannot fit it, e.g. because it has a
# dispersion parameter). The elements of a family spec are:
#   family, link: names of the family and of the link function
#   label: name of the distribution in the summary
#   linkfun, linkinv: link function and its inverse (from make.link())
#   laplace(Y, size, wt): list(fam, const, dphi), with fam(eta, phi) returning
#     list(m = mean of y (size times the probability for binomial models),
#     g = score d log p(y | eta) / d eta, w = observed information
#     -d2 log p / d eta2 (> 0), dw = dw / d eta (or a function giving it, when
#     it is costly: it is only needed for the gradient), logp = sum of the log
#     densities without the constant const); it is called at each step of the
#     search for the mode, so that logp should be cheap (precompute what does
#     not depend on eta and phi). For families with a dispersion parameter,
#     dphi(eta, phi) gives the derivatives in phi for the analytic gradient
#     (pglmm_laplace_grad()): list(lphi = sum of d log p / d phi, gphi =
#     dg / dphi, wphi = dw / dphi), or NULL (no dphi, or NULL from it: finite
#     differences). wt: prior weights (weights of pglmm(); NULL for none),
#     which multiply the log density of each observation (and so g, w, dw,
#     logp, const and the derivatives in phi), as in glm() and glmmTMB();
#     binomial models take them as numbers of trials instead (in size, see
#     pglmm_glmm_data()).
#   disp: NULL, or the dispersion parameter, estimated as phi (the last
#     parameter of pglmm_laplace_ll()):
#     list(name = element of the fitted model with its reported value (e.g.
#     "theta"), label = for the summary, value = function(phi) giving it,
#     phi = its inverse, lower = lower bound of phi)
#   check(Y, size): stops if the response is not valid for the family
#   for_response(Y): the family spec without the parameters that the response Y does not
#     determine (the cutpoints of "ordbeta"; NULL: always the same parameters)
#   start(formula, data, X, Y, size, offset): starting values list(B, phi)
#     (phi NULL without dispersion), from glm()
#   glm.family(value): stats family object (deviance residuals, family()),
#     with value the reported dispersion parameter (if any)
#   simulate(mu, value, size): random responses for the means mu (the
#     probabilities of binomial models)
# Zero-inflated families also have zi(value), the probabilities of zero
# inflation in the reported dispersion value (a vector: one per observation
# with ziformula), response(mu, value), the mean of y, and laplace(Y, size,
# wt, Zz), with Zz the model matrix of a ziformula (NULL: a constant zi).
# "ordbeta" has response(mu, value) too.

# family spec of a family name (NULL for gaussian and unknown families)
pglmm_family_spec <- function(family) {
  if (!is.character(family) || length(family) != 1) return(NULL)
  switch(family,
    binomial = pglmm_family_binomial(pglmm_family_link(family, "logit")),
    betabinomial = pglmm_family_betabinomial(),
    beta = pglmm_family_beta(),
    ordbeta = pglmm_family_ordbeta(),
    zeroinflated.poisson = pglmm_family_zi("poisson"),
    zeroinflated.nbinomial = pglmm_family_zi("nbinomial"),
    zeroinflated.binomial = pglmm_family_zib(),
    poisson = pglmm_family_poisson(),
    nbinomial = pglmm_family_nbinomial(),
    Gamma = pglmm_family_gamma(),
    # names of the zero-inflated families of INLA (bayes = TRUE): for the
    # methods of models fitted before the version after phyr 1.9.7, which
    # stored them
    zeroinflatedpoisson1 = pglmm_family_zi("poisson"),
    zeroinflatednbinomial1 = pglmm_family_zi("nbinomial"),
    zeroinflatedbinomial1 = pglmm_family_zib(),
    NULL
  )
}

# families fitted with method = "Laplace", and those fitted only with it
pglmm_laplace_families <- c("binomial", "poisson", "nbinomial", "Gamma", "betabinomial", "beta", "ordbeta",
                            "zeroinflated.poisson", "zeroinflated.nbinomial", "zeroinflated.binomial")
pglmm_laplace_only_families <- c("nbinomial", "Gamma", "betabinomial", "beta", "ordbeta", "zeroinflated.poisson",
                                 "zeroinflated.nbinomial", "zeroinflated.binomial")

# binomial families (responses of 0/1, cbind(successes, failures) or proportions)
pglmm_binomial_families <- c("binomial", "zeroinflated.binomial", "betabinomial")

# families whose data are numbers of successes out of trials (cbind(), or
# proportions with the numbers of trials as weights)
pglmm_trials_family <- function(family) {
  isTRUE(family %in% c("binomial", "betabinomial", "zeroinflated.binomial", "zeroinflatedbinomial1"))
}

# the name of a family given to pglmm(): "gamma" for "Gamma"; a family object
# (e.g. binomial(link = "cloglog")) gives its name, with its link as the
# attribute "link" when it is not the default one of the family (so that
# models with the default links are unchanged)
pglmm_family_name <- function(family) {
  if (is.function(family)) family <- family()
  if (inherits(family, "family")) {
    links <- list(binomial = c("logit", "probit", "cloglog"), poisson = "log",
                  gaussian = "identity", Gamma = "log", nbinomial = "log", beta = "logit",
                  betabinomial = "logit", ordbeta = "logit")
    nm <- pglmm_family_alias(family$family)
    if (nm %in% names(links) && !family$link %in% links[[nm]]) {
      phyr_abort("The link \"", family$link, "\" is not available for family = \"", nm, "\"; the links are ",
                 paste0("\"", links[[nm]], "\"", collapse = ", "), ".")
    }
    if (nm %in% names(links) && family$link != links[[nm]][1]) {
      return(structure(nm, link = family$link))
    }
    return(nm)
  }
  if (is.data.frame(family) || is.list(family) || !is.character(family) || length(family) != 1) {
    phyr_abort("family should be a character string (e.g. \"binomial\") or a family object (e.g. ",
               "binomial()). ", if (inherits(family, c("phylo", "matrix", "Matrix"))) {
                 "Was a phylogeny given as the third argument? Give it in cov_ranef, e.g. cov_ranef = list(sp = tree)."
               } else if (is.data.frame(family) || is.list(family)) {
                 "Was the data frame given as the second argument? Give it as data = d."
               })
  }
  if (identical(family, "gamma")) "Gamma" else pglmm_family_alias(family)
}

# The names of the families of other packages (glmmTMB, MASS) that are
# families of pglmm(): the negative binomial of glmmTMB (nbinom2(), "nbinom2")
# and its beta family (beta_family(), whose $family is "beta"; "beta_family");
# betabinomial() and ordbeta() of glmmTMB have the names of pglmm(). The other negative
# binomials of glmmTMB (nbinom1, nbinom12) are an error, and the
# negative binomial of MASS (negative.binomial(theta), with theta fixed, which
# pglmm() estimates) too. (The other families, e.g. "tweedie", are an error
# of pglmm_check_family().)
pglmm_family_alias <- function(nm) {
  if (!is.character(nm) || length(nm) != 1) return(nm)
  alias <- c(nbinom2 = "nbinomial", beta_family = "beta")
  if (nm %in% names(alias)) return(unname(alias[nm]))
  if (grepl("^Negative Binomial\\(", nm)) {
    phyr_abort("The family MASS::negative.binomial() has its dispersion parameter theta fixed (",
               sub("^Negative Binomial\\((.*)\\)$", "\\1", nm), "); pglmm() estimates it: use ",
               "family = \"nbinomial\" (the same distribution, as glmmTMB::nbinom2() and MASS::glm.nb()).")
  }
  if (nm %in% c("nbinom1", "nbinom12")) {
    phyr_abort("family = \"", nm, "\" (a negative binomial whose variance is not mu + mu^2 / theta) is not ",
               "available; the negative binomial of pglmm() is family = \"nbinomial\", that of ",
               "glmmTMB::nbinom2().")
  }
  nm
}

# the link of a family name of pglmm_family_name() (default: the default link)
pglmm_family_link <- function(family, default) {
  link.funs <- attr(family, "link")
  if (is.null(link.funs)) default else link.funs
}

# glm() (or MASS::glm.nb() with family = "nb") for starting values, with the
# prior weights of pglmm() if any (the column .pglmm_weights of data, see
# pglmm_add_weights()): model.frame() evaluates weights in data
pglmm_glm <- function(formula, data, family) {
  has.w <- ".pglmm_weights" %in% names(data)
  if (identical(family, "nb")) {
    if (has.w) return(MASS::glm.nb(formula, data = data, weights = .pglmm_weights, na.action = na.omit))
    return(MASS::glm.nb(formula, data = data, na.action = na.omit))
  }
  if (has.w) {
    suppressWarnings(glm(formula, data = data, family = family, weights = .pglmm_weights,
                         na.action = na.omit))
  } else {
    # (the warnings of dpois() for non-integer responses of poisson models,
    # one per observation, are given once by the check of the family)
    withCallingHandlers(glm(formula, data = data, family = family, na.action = na.omit),
                        warning = function(w) {
                          if (startsWith(conditionMessage(w), "non-integer")) invokeRestart("muffleWarning")
                        })
  }
}

# The binomial family, with the logit (default), probit or cloglog link. For a
# link p = F(eta) with density f = F', the log density
# y log p + (n - y) log(1 - p) has, with r = f / p, s = f / (1 - p),
# h1 = f' / f and h2 = f'' / f, the derivatives in eta
#   g = y r - (n - y) s,
#   w = -d2/deta2 = y r^2 + (n - y) s^2 - h1 g,
#   dw = -d3/deta3 = -(2 y r^3 - 2 (n - y) s^3 - 3 h1 (y r^2 + (n - y) s^2) + h2 g),
# computed in forms that do not overflow (for cloglog, s = exp(eta), and
# r = t / expm1(t) with t = exp(eta)). w > 0 for these links (F and 1 - F are
# log-concave), as the mode search needs.
pglmm_family_binomial <- function(link = "logit") {
  link.funs <- stats::make.link(link)
  # r, s, h1, h2, and log p and log(1 - p), for the link
  parts <- switch(link,
    probit = function(eta) {
      log.dens <- stats::dnorm(eta, log = TRUE)
      log.p <- stats::pnorm(eta, log.p = TRUE)
      log.q <- stats::pnorm(-eta, log.p = TRUE)
      list(r = exp(log.dens - log.p), s = exp(log.dens - log.q), h1 = -eta, h2 = eta^2 - 1, lp = log.p, lq = log.q)
    },
    cloglog = function(eta) {
      exp.eta <- exp(pmin(eta, 700))
      list(r = ifelse(exp.eta > 30, exp.eta * exp(-exp.eta), exp.eta / expm1(exp.eta)), s = exp.eta, h1 = 1 - exp.eta, h2 = (1 - exp.eta)^2 - exp.eta,
           lp = log(-expm1(-exp.eta)), lq = -exp.eta)
    }
  )
  list(
    family = "binomial", link = link, label = "binomial",
    linkfun = link.funs$linkfun, linkinv = link.funs$linkinv, disp = NULL,
    laplace = function(Y, size, wt = NULL) {
      if (!is.null(wt)) phyr_abort("internal error: the weights of binomial models are in size")
      n.fail <- size - Y
      list(
        fam = if (link == "logit") {
          function(eta, phi = 0) {
            prob <- stats::plogis(eta)
            l1pe <- pmax(eta, 0) + log1p(exp(-abs(eta))) # log(1 + exp(eta)), without overflow
            m <- size * prob
            w <- size * prob * (1 - prob)
            list(m = m, g = Y - m, w = w, dw = w * (1 - 2 * prob), logp = sum(Y * eta - size * l1pe))
          }
        } else {
          function(eta, phi = 0) {
            k <- parts(eta)
            g <- Y * k$r - n.fail * k$s
            q2 <- Y * k$r^2 + n.fail * k$s^2
            list(m = size * link.funs$linkinv(eta), g = g, w = q2 - k$h1 * g,
                 dw = -(2 * Y * k$r^3 - 2 * n.fail * k$s^3 - 3 * k$h1 * q2 + k$h2 * g),
                 logp = sum(ifelse(Y > 0, Y * k$lp, 0) + ifelse(n.fail > 0, n.fail * k$lq, 0)))
          }
        },
        const = sum(lchoose(size, Y))
      )
    },
    check = function(Y, size) {
      if (any(Y < 0 | Y > size)) {
        phyr_abort("The response of binomial models should be 0 or 1, cbind(successes, failures), or ",
                   "proportions with the numbers of trials as weights.")
      }
      if (any(abs(Y - round(Y)) > 1e-7)) {
        phyr_abort("The numbers of successes of binomial models should be integers: 0 or 1, ",
                   "cbind(successes, failures), or proportions times the numbers of trials given as ",
                   "weights.")
      }
      if (all(Y == 0) || all(Y == size)) {
        phyr_abort("The response is ", if (all(Y == 0)) "0 (no success)" else "1 (all successes)",
                   " for all observations, so the model cannot be fitted.")
      }
      invisible(NULL)
    },
    start = function(formula, data, X, Y, size, offset) {
      list(B = stats::coef(pglmm_glm(formula, data, stats::binomial(link = link))), phi = NULL)
    },
    glm.family = function(value = NULL) stats::binomial(link = link),
    simulate = function(mu, value, size) stats::rbinom(length(mu), size, mu)
  )
}

pglmm_family_poisson <- function() {
  link.funs <- stats::make.link("log")
  list(
    family = "poisson", link = "log", label = "poisson",
    linkfun = link.funs$linkfun, linkinv = link.funs$linkinv, disp = NULL,
    laplace = function(Y, size, wt = NULL) {
      if (is.null(wt)) wt <- 1
      list(
        fam = function(eta, phi = 0) {
          m <- exp(eta)
          w <- wt * m
          list(m = m, g = wt * (Y - m), w = w, dw = w, logp = sum(wt * (Y * eta - m)))
        },
        const = -sum(wt * lgamma(Y + 1))
      )
    },
    check = function(Y, size) {
      if (any(Y < 0)) phyr_abort('family = "poisson" needs counts (zero or larger) as response.')
      if (all(Y == 0)) phyr_abort("The response is 0 for all observations, so the model cannot be fitted.")
      invisible(NULL)
    },
    start = function(formula, data, X, Y, size, offset) {
      list(B = stats::coef(pglmm_glm(formula, data, stats::poisson)), phi = NULL)
    },
    glm.family = function(value = NULL) stats::poisson(),
    simulate = function(mu, value, size) stats::rpois(length(mu), mu)
  )
}

# negative binomial (NB2): Var(y) = m + phi m^2, phi = 1 / theta >= 0 (phi = 0:
# the poisson distribution); with the log link, the score is
# g = (y - m) / (1 + phi m) and w = m (1 + phi y) / (1 + phi m)^2 > 0. The log
# density, with lgamma(y + theta) - lgamma(theta) + y log(phi) =
# sum_{k < y} log(1 + k phi), is
#   log p = sum_{k < y} log(1 + k phi) - lgamma(y + 1) + y (eta - l) - l / phi,
# with l = log(1 + phi m): accurate for any phi, also near zero (the poisson
# distribution, where lgamma(y + theta) - lgamma(theta) would lose precision),
# and cheap: the sums over k < y depend only on phi (computed once for each
# phi, from cumulative sums up to max(y)). Its derivative in phi is
#   sum_{k < y} k / (1 + k phi) + (l - x / (1 + x)) / phi^2 - y m / (1 + x),
# x = phi m, with the series m^2 (1/2 - 2x/3 + 3x^2/4 - 4x^3/5) of the middle
# term for small x, and dg/dphi = -(y - m) m / (1 + x)^2,
# dw/dphi = m (y - 2m - x y) / (1 + x)^3.
pglmm_family_nbinomial <- function() {
  link.funs <- stats::make.link("log")
  list(
    family = "nbinomial", link = "log", label = "negative binomial",
    linkfun = link.funs$linkfun, linkinv = link.funs$linkinv,
    disp = list(name = "theta", label = "Dispersion parameter of the negative binomial distribution (theta)",
                value = function(phi) 1 / phi, phi = function(theta) 1 / theta, lower = 0),
    laplace = function(Y, size, wt = NULL) {
      ymax <- max(Y)
      # very large counts: dnbinom() (accurate, but slower), and the derivative in
      # phi from digamma()
      big.y <- ymax > 1e6
      k <- if (!big.y) seq_len(ymax) - 1 # 0, ..., max(y) - 1
      # number (sum of the weights) of each value 0, ..., max(y)
      ny <- if (!big.y) {
        if (is.null(wt)) tabulate(Y + 1, nbins = ymax + 1) else pglmm_sum_by(wt, Y + 1, ymax + 1)
      }
      if (is.null(wt)) wt <- 1
      Y <- as.numeric(Y)
      lgy1 <- sum(wt * lgamma(Y + 1))
      # sums over the observations of sum_{k < y} log(1 + k phi) and of its
      # derivative, for the last phi
      cache <- new.env(parent = emptyenv())
      ksums <- function(phi) {
        if (!identical(cache$phi, phi)) {
          cache$S <- sum(ny * c(0, cumsum(log1p(k * phi))))
          cache$T <- sum(ny * c(0, cumsum(k / (1 + k * phi))))
          cache$phi <- phi
        }
        cache
      }
      list(
        fam = function(eta, phi = 0) {
          out <- family_nbinomial_cpp(eta, phi, Y, wt, dphi = FALSE)
          if (big.y) {
            out$logp <- suppressWarnings(sum(wt * stats::dnbinom(Y, size = 1 / phi, mu = out$m, log = TRUE))) + lgy1
          } else if (phi > 0) {
            out$logp <- out$logp + ksums(phi)$S
          }
          out
        },
        const = -lgy1,
        dphi = function(eta, phi) {
          # sum_{k < y} k / (1 + k phi) = theta (y - theta (digamma(theta + y) -
          # digamma(theta))), theta = 1 / phi, for very large counts (the
          # derivative was missing, and the standard errors came from second
          # differences of log L, e.g. 13% too small)
          T <- if (!big.y) {
            ksums(phi)$T
          } else if (phi > 0) {
            theta.nb <- 1 / phi
            sum(wt * theta.nb * (Y - theta.nb * (digamma(theta.nb + Y) - digamma(theta.nb))))
          } else {
            sum(wt * Y * (Y - 1) / 2)
          }
          out <- family_nbinomial_cpp(eta, phi, Y, wt, dphi = TRUE)
          out$lphi <- out$lphi + T
          out
        }
      )
    },
    check = function(Y, size) {
      if (any(Y < 0 | Y != round(Y))) {
        phyr_abort('family = "nbinomial" needs counts (integers, zero or larger) as response.')
      }
      # (as poisson: the intercept would go to minus infinity)
      if (all(Y == 0)) phyr_abort("The response is 0 for all observations, so the model cannot be fitted.")
      invisible(NULL)
    },
    # starting values of b and of the dispersion phi = 1 / theta from
    # MASS::glm.nb() (the poisson model if it fails)
    start = function(formula, data, X, Y, size, offset) {
      glm.init <- tryCatch(suppressWarnings(pglmm_glm(formula, data, "nb")), error = function(e) NULL)
      phi <- if (!is.null(glm.init) && is.finite(glm.init$theta) && glm.init$theta > 0) 1 / glm.init$theta else 1
      B <- if (!is.null(glm.init)) stats::coef(glm.init) else stats::coef(pglmm_glm(formula, data, stats::poisson))
      list(B = B, phi = phi)
    },
    glm.family = function(value = NULL) pglmm_nb_family(value),
    simulate = function(mu, value, size) stats::rnbinom(length(mu), mu = mu, size = value)
  )
}

# The beta-binomial family (logit link), parameterized as glmmTMB
# (betabinomial(), Morris 1997): with p = plogis(eta) and the precision phi,
# y | P ~ binomial(n, P) with P ~ beta(p phi, (1 - p) phi), so that
# Var(y) = n p (1 - p) (n + phi) / (1 + phi); phi = Inf is the binomial
# distribution. Estimated as the dispersion q = 1 / phi (lower bound 0, the
# binomial model, as for the negative binomial). With a = p / q,
# b = (1 - p) / q and f = dp / deta = p (1 - p), the log density
#   lgamma(y + a) - lgamma(a) + lgamma(n - y + b) - lgamma(b) + lgamma(1 / q) - lgamma(n + 1 / q)
# (plus log choose(n, y)) has, with D1 = (psi(y + a) - psi(a)) - (psi(n - y + b) - psi(b)),
# S2 = (psi1(y + a) - psi1(a)) + (psi1(n - y + b) - psi1(b)) and
# S3 = (psi2(y + a) - psi2(a)) - (psi2(n - y + b) - psi2(b)) (psi: digamma,
# psi1: trigamma, psi2: its derivative), the derivatives in eta
#   g = f D1 / q, l'' = f' D1 / q + f^2 S2 / q^2, l''' = f'' D1 / q + 3 f f' S2 / q^2 + f^3 S3 / q^3.
# For q < 1e-8, the binomial log density (the differences of digamma
# functions lose their precision for very large a and b); dphi gives the
# derivatives in q (finite differences for q < 1e-6).
pglmm_family_betabinomial <- function() {
  link.funs <- stats::make.link("logit")
  binom.spec <- pglmm_family_binomial("logit")
  list(
    family = "betabinomial", link = "logit", label = "beta-binomial",
    linkfun = link.funs$linkfun, linkinv = link.funs$linkinv,
    disp = list(name = "phi", label = "Precision parameter of the beta-binomial distribution (phi)",
                value = function(q) 1 / q, phi = function(phi) 1 / phi, lower = 0),
    laplace = function(Y, size, wt = NULL) {
      if (!is.null(wt)) phyr_abort("internal error: the weights of beta-binomial models are in size")
      n.fail <- size - Y
      fbin <- binom.spec$laplace(Y, size)$fam
      # For integer counts y (up to 500 trials), the differences of the
      # (poly)gamma functions are use.sums: psi(y + a) - psi(a) = sum_{k < y} 1 / (a + k),
      # psi1(y + a) - psi1(a) = -sum 1 / (a + k)^2, psi2(y + a) - psi2(a) =
      # sum 2 / (a + k)^3, lgamma(y + a) - lgamma(a) = sum log(a + k): faster and
      # more accurate (no cancellation for large a). lgamma(P) - lgamma(n + P) =
      # -sum_k N_k log(P + k), with N_k the number of observations with n > k.
      use.sums <- max(size) <= 500
      if (use.sums) {
        n.size <- tabulate(size, nbins = max(size))
        n.size <- rev(cumsum(rev(n.size))) # number of observations with n > k, k = 0, ...
        ks <- seq_along(n.size) - 1
      }
      Y <- as.numeric(Y)
      n.fail <- as.numeric(n.fail)
      lgP <- function(P) {
        if (use.sums) -sum(n.size * log(P + ks)) else sum(lgamma(P) - lgamma(size + P))
      }
      dgP <- function(P) {
        if (use.sums) -sum(n.size / (P + ks)) else sum(digamma(P) - digamma(size + P))
      }
      list(
        fam = function(eta, phi = 0) {
          if (phi < 1e-8) return(fbin(eta))
          P <- 1 / phi
          out <- family_betabinomial_cpp(eta, P, Y, n.fail, use.sums, dphi = FALSE)
          out$logp <- out$logp + lgP(P)
          out
        },
        const = sum(lchoose(size, Y)),
        # derivatives in q = 1 / P (dP / dq = -P^2) of the sum of the log
        # densities, of g and of w; finite differences near the binomial model
        dphi = function(eta, phi) {
          if (phi < 1e-6) return(NULL)
          P <- 1 / phi
          d.P <- family_betabinomial_cpp(eta, P, Y, n.fail, use.sums, dphi = TRUE)
          list(lphi = -P^2 * (d.P$lphi + dgP(P)), gphi = -P^2 * d.P$gphi, wphi = -P^2 * d.P$wphi)
        }
      )
    },
    check = function(Y, size) {
      binom.spec$check(Y, size)
      if (all(size <= 1)) {
        phyr_abort("family = \"betabinomial\" needs numbers of trials larger than one (cbind(successes, ",
                   "failures), or proportions with the numbers of trials as weights): with 0/1 data, its ",
                   "overdispersion cannot be estimated (it is the binomial distribution).")
      }
      invisible(NULL)
    },
    start = function(formula, data, X, Y, size, offset) {
      list(B = stats::coef(pglmm_glm(formula, data, stats::binomial)), phi = 0.1)
    },
    glm.family = function(value = NULL) pglmm_betabinomial_family(value),
    simulate = function(mu, value, size) {
      stats::rbinom(length(mu), size, stats::rbeta(length(mu), mu * value, (1 - mu) * value))
    }
  )
}

# family object of the beta-binomial distribution with the precision phi (for
# family() and deviance residuals): binomial() with the deviance of the
# beta-binomial distribution, from its log density at the fitted probability
# and at the observed proportion (y: proportions, wt: numbers of trials)
pglmm_betabinomial_family <- function(phi = NULL) {
  fam <- stats::binomial()
  fam$family <- "betabinomial"
  if (is.null(phi) || !is.finite(phi)) return(fam)
  ll <- function(k, n, p) {
    a <- p * phi
    b <- (1 - p) * phi
    lbeta(k + a, n - k + b) - lbeta(a, b)
  }
  # (saturated: the maximum of the log density over the probability, which is
  # not at the observed proportion, unlike the binomial: the derivative in
  # logit(p), phi p (1 - p) (sum_j 1 / (a + j) - sum_j 1 / (b + j)), decreases
  # in p, and its root is found by bisection; 0 for 0 or all successes)
  fam$dev.resids <- function(y, mu, wt) {
    k <- y * wt
    h <- function(exp.eta) {
      a <- stats::plogis(exp.eta) * phi
      b <- stats::plogis(-exp.eta) * phi
      digamma(k + a) - digamma(a) - digamma(wt - k + b) + digamma(b)
    }
    ps <- stats::plogis(pglmm_root_logit(h, length(k)))
    sat.ll <- ifelse(k <= 0 | k >= wt, 0, ll(k, wt, ps))
    2 * (sat.ll - ll(k, wt, mu))
  }
  fam
}

# The root in t of decreasing functions h(t) (vectorized, one per element of
# the result), by bisection on t in (-50, 50), e.g. t = logit(p) of the
# saturated models of the beta and beta-binomial deviances
pglmm_root_logit <- function(h, n, iter = 80) {
  lo <- rep(-50, n)
  hi <- rep(50, n)
  for (i in seq_len(iter)) {
    mid <- (lo + hi) / 2
    up <- h(mid) > 0
    lo[up] <- mid[up]
    hi[!up] <- mid[!up]
  }
  (lo + hi) / 2
}

# The beta family (logit link) for proportions strictly between 0 and 1,
# parameterized as glmmTMB (beta_family()): y ~ beta(mu phi, (1 - mu) phi),
# with mean mu = plogis(eta) and precision phi, Var(y) = mu (1 - mu) / (1 + phi).
# Estimated as the dispersion q = 1 / phi. With P = phi, f = mu (1 - mu), the
# log density
#   lgamma(P) - lgamma(mu P) - lgamma((1 - mu) P) + (mu P - 1) log(y) + ((1 - mu) P - 1) log(1 - y)
# has, with T1 = log(y) - log(1 - y) - psi(mu P) + psi((1 - mu) P),
# U2 = psi1(mu P) + psi1((1 - mu) P) and U3 = psi2(mu P) - psi2((1 - mu) P),
# the derivatives in eta
#   g = P T1 f, l'' = P T1 f' - P^2 U2 f^2, l''' = P T1 f'' - 3 P^2 U2 f f' - P^3 U3 f^3,
# and dphi gives the derivatives in q (dP / dq = -P^2). Prior weights
# multiply the log density.
pglmm_family_beta <- function() {
  link.funs <- stats::make.link("logit")
  list(
    family = "beta", link = "logit", label = "beta",
    linkfun = link.funs$linkfun, linkinv = link.funs$linkinv,
    disp = list(name = "phi", label = "Precision parameter of the beta distribution (phi)",
                value = function(q) 1 / q, phi = function(phi) 1 / phi, lower = 1e-8),
    laplace = function(Y, size, wt = NULL) {
      ly <- log(Y)
      l1y <- log1p(-Y)
      if (is.null(wt)) wt <- 1
      # (at trial points where eta overflows, e.g. in the line search of the
      # mode, the values are NaN, which rejects the point)
      list(
        fam = function(eta, phi) family_beta_cpp(eta, 1 / phi, ly, l1y, wt, dphi = FALSE),
        const = 0,
        dphi = function(eta, phi) {
          P <- 1 / phi
          lapply(family_beta_cpp(eta, P, ly, l1y, wt, dphi = TRUE), function(d.P) -P^2 * d.P)
        }
      )
    },
    check = function(Y, size) {
      if (any(Y <= 0 | Y >= 1)) {
        phyr_abort('family = "beta" needs a response strictly between 0 and 1; for proportions that ',
                   "can be 0 or 1, use family = \"ordbeta\" (ordered beta regression), or \"betabinomial\" for ",
                   "numbers of successes out of trials.")
      }
      invisible(NULL)
    },
    # starting values: glm() with quasibinomial(), and the precision from the
    # mean and variance of the response
    start = function(formula, data, X, Y, size, offset) {
      B <- stats::coef(pglmm_glm(formula, data, stats::quasibinomial))
      m <- mean(Y)
      phi <- max(m * (1 - m) / stats::var(Y) - 1, 1)
      list(B = B, phi = 1 / phi)
    },
    glm.family = function(value = NULL) pglmm_beta_family(value),
    simulate = function(mu, value, size) stats::rbeta(length(mu), mu * value, (1 - mu) * value)
  )
}

# family object of the beta distribution with the precision phi (for
# family() and deviance residuals: twice the difference of the log density
# at its maximum over the mean, the saturated model, and at the fitted mean;
# the maximum is not at mu = y, where the log density can be lower than at
# the fitted mean, so that these residuals were 0 for many observations: it
# is where digamma(mu phi) - digamma((1 - mu) phi) = logit(y), whose left
# side increases with mu)
pglmm_beta_family <- function(phi = NULL) {
  fam <- stats::quasibinomial()
  fam$family <- "beta"
  if (is.null(phi) || !is.finite(phi)) return(fam)
  fam$variance <- function(mu) mu * (1 - mu) / (1 + phi)
  ll <- function(y, mu) stats::dbeta(y, mu * phi, (1 - mu) * phi, log = TRUE)
  fam$dev.resids <- function(y, mu, wt) {
    h <- function(exp.eta) stats::qlogis(y) - digamma(stats::plogis(exp.eta) * phi) + digamma(stats::plogis(-exp.eta) * phi)
    sat.ll <- ll(y, stats::plogis(pglmm_root_logit(h, length(y))))
    2 * wt * (sat.ll - ll(y, mu))
  }
  fam
}

# The ordered beta family (Kubinec 2023) for proportions that can be exactly 0 or 1, as
# glmmTMB (ordbeta()): with the linear predictor eta, mu = plogis(eta) and two cutpoints
# c0 < c1, A = plogis(eta - c0) = P(y > 0) and B = plogis(eta - c1) = P(y = 1), and
# y ~ beta(mu phi, (1 - mu) phi) with probability A - B. As
#   A - B = A (1 - B) (1 - exp(-(c1 - c0))),
# the log density is that of the beta family (for 0 < y < 1), plus
#   log(A) or log(1 - A) for y > 0 or y = 0, for all y < 1,
#   log(B) or log(1 - B) for y = 1 or y < 1, for all y > 0,
#   log(1 - exp(-(c1 - c0))) for 0 < y < 1,
# i.e. two logistic regressions, log-concave in eta. The mean of y is
# B + (A - B) mu. The parameters are 1 / phi (as the beta family), c0, and log(c1 - c0).
# Without any 0 in the data, the estimate of c0 is -Inf (P(y = 0) = 0), and without any
# 1, that of c1 is Inf: they are then not parameters (cuts = whether c0 and c1 are
# estimated, see for_response()); with one of them only, the parameter is its value.
pglmm_family_ordbeta <- function(cuts = c(TRUE, TRUE)) {
  beta.spec <- pglmm_family_beta()
  link.funs <- stats::make.link("logit")
  n.cuts <- sum(cuts)
  # c(c0, c1) from the parameters phi, and back
  cutpoints <- function(phi) {
    if (all(cuts)) return(c(phi[2], phi[2] + exp(phi[3])))
    c(if (cuts[1]) phi[2] else -Inf, if (cuts[2]) phi[2] else Inf)
  }
  list(
    family = "ordbeta", link = "logit", label = "ordered beta",
    linkfun = link.funs$linkfun, linkinv = link.funs$linkinv,
    disp = list(name = c("phi", "cutzero", "cutone"),
                label = c(beta.spec$disp$label, "Cutpoint between 0 and larger values (cutzero, logit scale)",
                          "Cutpoint between smaller values and 1 (cutone, logit scale)"),
                value = function(phi) c(1 / phi[1], cutpoints(phi)),
                phi = function(v) c(1 / v[1], if (all(cuts)) c(v[2], log(v[3] - v[2])) else v[-1][cuts]),
                lower = c(beta.spec$disp$lower, rep(-Inf, n.cuts))),
    cuts = cuts,
    # d(c0, c1) / d parameters, for the covariances of the cutpoints estimated
    cut.jacobian = function(phi) {
      if (all(cuts)) rbind(c(1, 0), c(1, exp(phi[3]))) else diag(1, n.cuts)
    },
    for_response = function(Y) pglmm_family_ordbeta(c(any(Y == 0), any(Y == 1))),
    response = function(mu, value) pglmm_ordbeta_mean(stats::qlogis(mu), value)$mean,
    laplace = function(Y, size, wt = NULL) {
      n <- length(Y)
      wt <- if (is.null(wt)) rep(1, n) else rep_len(wt, n)
      inside <- which(Y > 0 & Y < 1)
      beta.lap <- beta.spec$laplace(Y[inside], NULL, wt[inside])
      wt.inside <- sum(wt[inside])
      # the observations of the two logistic regressions: weights (0: not in it) and signs
      # (1: above the cutpoint)
      w0 <- if (cuts[1]) wt * (Y < 1) else 0
      w1 <- if (cuts[2]) wt * (Y > 0) else 0
      s0 <- ifelse(Y > 0, 1, -1)
      s1 <- ifelse(Y == 1, 1, -1)
      list(
        fam = function(eta, phi) {
          cut <- cutpoints(phi)
          mu <- stats::plogis(eta)
          f <- beta.lap$fam(eta[inside], phi[1])
          g <- w <- dw <- numeric(n)
          g[inside] <- f$g
          w[inside] <- f$w
          dw[inside] <- f$dw
          logp <- f$logp
          if (cuts[1]) {
            x <- eta - cut[1]
            A <- stats::plogis(x)
            v <- w0 * A * stats::plogis(-x)
            g <- g + w0 * s0 * stats::plogis(-s0 * x)
            w <- w + v
            dw <- dw + v * (1 - 2 * A)
            logp <- logp + sum(w0 * stats::plogis(s0 * x, log.p = TRUE))
          }
          if (cuts[2]) {
            x <- eta - cut[2]
            B <- stats::plogis(x)
            v <- w1 * B * stats::plogis(-x)
            g <- g + w1 * s1 * stats::plogis(-s1 * x)
            w <- w + v
            dw <- dw + v * (1 - 2 * B)
            logp <- logp + sum(w1 * stats::plogis(s1 * x, log.p = TRUE))
          }
          if (all(cuts)) logp <- logp + wt.inside * log(-expm1(-exp(phi[3])))
          list(m = mu, g = g, w = w, dw = dw, logp = logp)
        },
        const = 0,
        dphi = function(eta, phi) {
          cut <- cutpoints(phi)
          d <- beta.lap$dphi(eta[inside], phi[1])
          g.phi <- w.phi <- numeric(n)
          g.phi[inside] <- d$gphi
          w.phi[inside] <- d$wphi
          # the derivatives in one cutpoint: those in eta with the opposite sign
          d_cut <- function(w.obs, s, cut) {
            x <- eta - cut
            p <- stats::plogis(x)
            v <- w.obs * p * stats::plogis(-x)
            list(l = -sum(w.obs * s * stats::plogis(-s * x)), g = v, w = -v * (1 - 2 * p))
          }
          out <- list(lphi = d$lphi, gphi = g.phi, wphi = w.phi)
          if (!n.cuts) return(out)
          d0 <- if (cuts[1]) d_cut(w0, s0, cut[1])
          d1 <- if (cuts[2]) d_cut(w1, s1, cut[2])
          if (all(cuts)) {
            # (c1 = c0 + gap, gap = exp(phi[3]))
            gap <- exp(phi[3])
            d.c0 <- list(l = d0$l + d1$l, g = d0$g + d1$g, w = d0$w + d1$w)
            d.gap <- list(l = gap * d1$l + wt.inside * gap / expm1(gap), g = gap * d1$g, w = gap * d1$w)
            return(list(lphi = c(out$lphi, d.c0$l, d.gap$l), gphi = cbind(out$gphi, d.c0$g, d.gap$g, deparse.level = 0),
                        wphi = cbind(out$wphi, d.c0$w, d.gap$w, deparse.level = 0)))
          }
          one <- if (cuts[1]) d0 else d1
          list(lphi = c(out$lphi, one$l), gphi = cbind(out$gphi, one$g, deparse.level = 0),
               wphi = cbind(out$wphi, one$w, deparse.level = 0))
        }
      )
    },
    check = function(Y, size) {
      if (any(Y < 0 | Y > 1)) {
        phyr_abort('family = "ordbeta" needs a response between 0 and 1 (0 and 1 included); divide percentages ',
                   "by 100.")
      }
      if (!any(Y > 0 & Y < 1)) {
        phyr_abort('family = "ordbeta" needs some values between 0 and 1: the response has only ',
                   "0 and 1; use family = \"binomial\".")
      }
      invisible(NULL)
    },
    # starting values: glm() with quasibinomial(), the precision from the mean and variance of
    # the values inside (0, 1), and the cutpoints from the proportions of 0 and 1 at the mean
    # of the linear predictor
    start = function(formula, data, X, Y, size, offset) {
      B <- stats::coef(pglmm_glm(formula, data, stats::quasibinomial))
      y <- Y[Y > 0 & Y < 1]
      precision <- if (length(y) > 1 && stats::var(y) > 0) mean(y) * (1 - mean(y)) / stats::var(y) - 1 else 1
      eta <- stats::qlogis(mean(Y))
      c0 <- eta + stats::qlogis(mean(Y == 0))
      c1 <- eta - stats::qlogis(mean(Y == 1))
      list(B = B, phi = c(1 / max(precision, 1), if (all(cuts)) c(c0, log(c1 - c0)) else c(c0, c1)[cuts]))
    },
    glm.family = function(value = NULL) pglmm_ordbeta_family(value),
    simulate = function(mu, value, size) {
      eta <- stats::qlogis(mu)
      u <- stats::runif(length(mu))
      y <- stats::rbeta(length(mu), mu * value[1], (1 - mu) * value[1])
      y[u >= stats::plogis(eta - value[2])] <- 0 # (P(y > 0))
      y[u < stats::plogis(eta - value[3])] <- 1
      y
    }
  )
}

# The mean of y of the ordered beta family for the linear predictor eta and value = c(phi, c0,
# c1), 1 - mean (accurate when it is small), and the derivatives of the mean in eta, c0 and c1
pglmm_ordbeta_mean <- function(eta, value) {
  mu <- stats::plogis(eta)
  mu1 <- stats::plogis(-eta)
  # (an infinite cutpoint, also when eta is infinite: P(y > 0) = 1, P(y = 1) = 0)
  above <- function(cut, lower.tail) {
    if (is.infinite(cut)) return(as.numeric((cut < 0) == lower.tail) + 0 * mu)
    stats::plogis(eta - cut, lower.tail = lower.tail)
  }
  A <- above(value[2], TRUE)
  A1 <- above(value[2], FALSE)
  B <- above(value[3], TRUE)
  B1 <- above(value[3], FALSE)
  # A - B, as a product
  between <- A * B1 * -expm1(value[2] - value[3])
  list(mean = B + between * mu, complement = A1 + between * mu1,
       d.eta = B * B1 * mu1 + A * A1 * mu + between * mu * mu1, d.cut = cbind(-A * A1 * mu, -B * B1 * mu1))
}

# family object of the ordered beta distribution with value = c(phi, c0, c1) (for family()
# and residuals; mu is plogis(eta), as for the beta family): the variance of y, and the
# deviance residuals: twice the difference of the log density at its maximum over eta (0
# for y = 0 and y = 1) and at the fitted eta
pglmm_ordbeta_family <- function(value = NULL) {
  fam <- stats::quasibinomial()
  fam$family <- "ordbeta"
  if (is.null(value) || anyNA(value)) return(fam)
  phi <- value[1]
  fam$variance <- function(mu) {
    eta <- stats::qlogis(mu)
    B <- pglmm_ordbeta_mean(eta, value)
    p1 <- if (is.infinite(value[3])) 0 else stats::plogis(eta - value[3])
    # (E(y) = p1 + p.between mu, and E(y^2) = p1 + p.between (Var + mu^2) of the beta)
    p.between <- (if (is.infinite(value[2])) 1 else stats::plogis(eta - value[2])) - p1
    second <- p1 + p.between * (mu * (1 - mu) / (1 + phi) + mu^2)
    pmax(second - B$mean^2, 0)
  }
  spec <- pglmm_family_ordbeta(is.finite(value[2:3]))
  par <- spec$disp$phi(value)
  # the log density of each y, for its eta
  ll <- function(y, eta) {
    out <- numeric(length(y))
    p.above <- function(cut, sign) if (is.infinite(cut)) 0 else stats::plogis(sign * (eta - cut), log.p = TRUE)
    zero <- y == 0
    one <- y == 1
    inside <- !zero & !one
    mu <- stats::plogis(eta)
    out[zero] <- rep_len(p.above(value[2], -1), length(y))[zero]
    out[one] <- rep_len(p.above(value[3], 1), length(y))[one]
    out[inside] <- (p.above(value[2], 1) + p.above(value[3], -1) + log(-expm1(value[2] - value[3])) +
                      stats::dbeta(y, mu * phi, stats::plogis(-eta) * phi, log = TRUE))[inside]
    out
  }
  fam$dev.resids <- function(y, mu, wt) {
    eta <- stats::qlogis(mu)
    fitted.ll <- ll(y, eta)
    sat.ll <- numeric(length(y))
    inside <- which(y > 0 & y < 1)
    if (length(inside)) {
      score <- spec$laplace(y[inside], NULL)$fam
      best <- pglmm_root_logit(function(e) score(e, par)$g, length(inside))
      sat.ll[inside] <- pmax(ll(y[inside], best), fitted.ll[inside])
    }
    2 * wt * (sat.ll - fitted.ll)
  }
  fam
}

# Zero-inflated poisson and negative binomial families (log link), with a
# constant probability of zero inflation zi (as glmmTMB with ziformula = ~1):
# y = 0 with probability zi, and from the count distribution with mean
# mu = exp(eta) otherwise, so that the mean of y is (1 - zi) mu. The
# dispersion parameters are (1 / theta, for the negative binomial, and) the
# odds of zero inflation z = zi / (1 - zi), with lower bounds of zero (no
# zero inflation), as the negative binomial. For y > 0, the log density is
# log(1 - zi) + the count log density, with the derivatives of the count
# family. For y = 0, it is L0 = log(zi + (1 - zi) p0), with p0 = exp(l0) the
# probability of zero of the count distribution: with r = (1 - zi) p0 / exp(L0),
# a1 = dl0/deta, a2 = da1/deta and a3 = da2/deta (poisson: all -mu; negative
# binomial: -mu / d, -mu / d^2 and -mu (1 - x) / d^3, with x = mu / theta and
# d = 1 + x), the derivatives in eta are
#   g = r a1, l'' = r (1 - r) a1^2 + r a2,
#   l''' = r (1 - r) (1 - 2 r) a1^3 + 3 r (1 - r) a1 a2 + r a3.
# In zi, dL0/dzi = (1 - p0) / exp(L0) and dr/dzi = -p0 / exp(2 L0) (times
# dzi/dz = (1 - zi)^2 for z); in 1 / theta, dl0, da1 = mu^2 / d^2 and
# da2 = 2 mu^2 / d^3 give dr = r (1 - r) dl0. Prior weights multiply the log
# density.
pglmm_family_zi <- function(count = c("poisson", "nbinomial", "binomial")) {
  count <- match.arg(count)
  count.spec <- switch(count, poisson = pglmm_family_poisson(), nbinomial = pglmm_family_nbinomial(),
               binomial = pglmm_family_binomial("logit"))
  is.nb <- count == "nbinomial"
  is.binom <- count == "binomial"
  zi.label <- "Zero-inflation probability (zi)"
  link.funs <- stats::make.link("log")
  list(
    family = paste0("zeroinflated.", count), link = "log",
    label = if (is.nb) "zero-inflated negative binomial" else "zero-inflated poisson",
    linkfun = link.funs$linkfun, linkinv = link.funs$linkinv,
    disp = if (is.nb) {
      list(name = c("theta", "zi"), label = c(count.spec$disp$label, zi.label),
           value = function(phi) c(1 / phi[1], phi[2] / (1 + phi[2])),
           phi = function(v) c(1 / v[1], v[2] / (1 - v[2])), lower = c(0, 0))
    } else {
      list(name = "zi", label = zi.label, value = function(phi) phi / (1 + phi),
           phi = function(v) v / (1 - v), lower = 0)
    },
    # the probabilities of zero inflation in the reported value (after theta
    # for the negative binomial): one, or one per observation (ziformula)
    zi = function(value) if (is.nb) value[-1] else value,
    # the mean of y, from the mean mu of the count distribution
    response = function(mu, value) (1 - (if (is.nb) value[-1] else value)) * mu,
    laplace = function(Y, size, wt = NULL, Zz = NULL, obs = FALSE) {
      count.lap <- count.spec$laplace(Y, size, wt)
      if (obs) return(pglmm_zi_laplace_obs(Zz, count, count.lap$const, Y, size, wt))
      w.prior <- if (is.null(wt)) rep(1, length(Y)) else wt
      rows.zero <- which(Y == 0)
      w.pos.sum <- sum(w.prior[Y > 0])
      kind <- match(count, c("poisson", "nbinomial", "binomial")) - 1L
      size <- if (is.binom) as.numeric(size) else 1
      if (!is.null(Zz)) {
        return(pglmm_zi_laplace_x(Zz, kind, count.lap, w.prior, rows.zero, which(Y > 0), size))
      }
      # log(zi) and log(1 - zi), from the odds z
      lzi_of <- function(z) list(lzi = if (z > 0) log(z) - log1p(z) else -Inf, l1zi = -log1p(z))
      list(
        fam = function(eta, phi) {
          q <- if (is.nb) phi[1] else 0
          lz <- lzi_of(phi[length(phi)])
          f <- count.lap$fam(eta, q)
          out <- family_zeros_cpp(kind, eta, q, rows.zero, size, lz$lzi, lz$l1zi, w.prior, f$g, f$w, f$dw)
          list(m = exp(lz$l1zi) * f$m, g = out$g, w = out$w, dw = out$dw,
               logp = f$logp + out$dlogp + w.pos.sum * lz$l1zi)
        },
        const = count.lap$const,
        dphi = function(eta, phi) {
          q <- if (is.nb) phi[1] else 0
          lz <- lzi_of(phi[length(phi)])
          # in 1 / theta: the count family for y > 0, and the zeros
          dc <- if (is.nb) count.lap$dphi(eta, q) else list(gphi = 0, wphi = 0)
          if (is.null(dc)) return(NULL)
          # (dzi / dz = (1 - zi)^2)
          d <- family_zeros_dphi_cpp(kind, eta, q, rows.zero, size, lz$lzi, lz$l1zi, 2 * lz$l1zi, w.prior,
                                     dc$gphi, dc$wphi)
          l.z <- sum(d$lz) - w.pos.sum * exp(lz$l1zi)
          if (!is.nb) return(list(lphi = l.z, gphi = d$gz, wphi = d$wz))
          list(lphi = c(dc$lphi + d$lq, l.z), gphi = cbind(d$gq, d$gz), wphi = cbind(d$wq, d$wz))
        }
      )
    },
    check = function(Y, size) {
      if (any(Y < 0 | Y != round(Y))) {
        phyr_abort("family = \"zeroinflated.", count, "\" needs counts (integers, zero or larger) as ",
                   "response.")
      }
      if (all(Y == 0)) phyr_abort("The response is 0 for all observations, so the model cannot be fitted.")
      invisible(NULL)
    },
    # starting values of the count model (with the zeros), and a probability of
    # zero inflation of 0.1
    start = function(formula, data, X, Y, size, offset) {
      s <- count.spec$start(formula, data, X, Y, size, offset)
      list(B = s$B, phi = c(s$phi, 0.1 / 0.9))
    },
    glm.family = function(value = NULL) pglmm_zi_family(count, value),
    simulate = function(mu, value, size) {
      zi <- if (is.nb) value[-1] else value
      y <- if (is.nb) stats::rnbinom(length(mu), mu = mu, size = value[1]) else stats::rpois(length(mu), mu)
      y * (stats::runif(length(mu)) >= zi)
    }
  )
}

# Zero-inflated binomial (logit link), as zeroinflatedbinomial1 of INLA
# (bayes = TRUE) and glmmTMB(family = binomial, ziformula = ~1):
# P(y = 0) = zi + (1 - zi) (1 - p)^size; the Laplace approximation of
# pglmm_family_zi("binomial"). The response mean is (1 - zi) p (a proportion
# of the trials).
pglmm_family_zib <- function() {
  link.funs <- stats::make.link("logit")
  zi.binom.spec <- pglmm_family_zi("binomial")
  list(
    family = "zeroinflated.binomial", link = "logit", label = "zero-inflated binomial",
    linkfun = link.funs$linkfun, linkinv = link.funs$linkinv,
    disp = list(name = "zi", label = "Zero-inflation probability (zi)",
                value = function(phi) phi / (1 + phi), phi = function(v) v / (1 - v), lower = 0),
    zi = function(value) value,
    response = function(mu, value) (1 - value) * mu,
    laplace = zi.binom.spec$laplace,
    # starting values of the binomial model (with the zeros), and a
    # probability of zero inflation of 0.1
    start = zi.binom.spec$start,
    # (the response of binomial models)
    check = function(Y, size) pglmm_family_binomial("logit")$check(Y, size),
    glm.family = function(value = NULL) {
      fam <- stats::binomial()
      fam$family <- "zeroinflated.binomial"
      if (is.null(value)) return(fam)
      zi <- value
      # y: proportions, wt: numbers of trials
      fam$dev.resids <- function(y, mu, wt) {
        k <- round(y * wt)
        ll <- ifelse(k == 0, log(zi + (1 - zi) * (1 - mu)^wt),
                     log(1 - zi) + stats::dbinom(k, wt, mu, log = TRUE))
        sat.ll <- ifelse(k == 0, 0, log(1 - zi) + stats::dbinom(k, wt, k / wt, log = TRUE))
        2 * (sat.ll - ll)
      }
      fam
    },
    simulate = function(mu, value, size) {
      zi <- value
      stats::rbinom(length(mu), size, mu) * (stats::runif(length(mu)) >= zi)
    }
  )
}

# family object of a zero-inflated model (for family() and deviance
# residuals): that of the count distribution, with the deviance of the
# zero-inflated distribution, for the mean mu of the count distribution
# (saturated: mu = y for y > 0, and log density 0 for y = 0)
pglmm_zi_family <- function(count, value = NULL) {
  fam <- if (count == "poisson") stats::poisson() else pglmm_nb_family(if (!is.null(value)) value[1])
  fam$family <- paste0("zeroinflated.", count)
  if (is.null(value)) return(fam)
  zi <- if (count == "nbinomial") value[-1] else value
  lc <- function(y, mu) {
    if (count == "poisson") stats::dpois(y, mu, log = TRUE) else stats::dnbinom(y, mu = mu, size = value[1], log = TRUE)
  }
  ll <- function(y, mu) ifelse(y == 0, log(zi + (1 - zi) * exp(lc(0, mu))), log(1 - zi) + lc(y, mu))
  fam$dev.resids <- function(y, mu, wt) {
    sat.ll <- ifelse(y == 0, 0, log(1 - zi) + lc(y, pmax(y, 1e-10)))
    2 * wt * (sat.ll - ll(y, mu))
  }
  fam
}

# Gamma with the log link: shape nu, Var(y) = m^2 / nu, estimated as the
# dispersion phi = 1 / nu (as summary.glm(), and sigma()^2 of lme4::glmer();
# sigma() of glmmTMB is sqrt(phi)). With r = y / m = y exp(-eta),
#   log p(y | eta) = nu log(nu) - lgamma(nu) + (nu - 1) log(y) - nu (eta + r),
# g = nu (r - 1), w = nu r > 0 and dw = -w. With d nu / d phi = -nu^2,
# d log p / d phi = -nu^2 (log(nu) + 1 - digamma(nu) + log(y) - eta - r),
# dg/dphi = -nu^2 (r - 1) and dw/dphi = -nu^2 r. For large shapes (up to 1e8,
# phi at its lower bound), these are differences of large numbers: they are
# computed from d = log(y) - eta, as log p = -log(y) + (nu log(nu) - nu -
# lgamma(nu)) + nu (d - expm1(d)), with series for the terms in nu.
pglmm_gamma_const <- function(nu) { # nu log(nu) - nu - lgamma(nu)
  if (nu > 1e4) 0.5 * log(nu / (2 * pi)) - 1 / (12 * nu) + 1 / (360 * nu^3) else nu * log(nu) - nu - lgamma(nu)
}

pglmm_log_digamma <- function(nu) { # log(nu) - digamma(nu)
  if (nu > 1e4) 1 / (2 * nu) + 1 / (12 * nu^2) - 1 / (120 * nu^4) else log(nu) - digamma(nu)
}

pglmm_family_gamma <- function() {
  link.funs <- stats::make.link("log")
  list(
    family = "Gamma", link = "log", label = "Gamma",
    linkfun = link.funs$linkfun, linkinv = link.funs$linkinv,
    disp = list(name = "shape", label = "Shape parameter of the Gamma distribution (shape)",
                value = function(phi) 1 / phi, phi = function(shape) 1 / shape, lower = 1e-8),
    laplace = function(Y, size, wt = NULL) {
      if (is.null(wt)) wt <- rep(1, length(Y))
      n <- sum(wt) # (weighted) number of observations
      logY <- log(Y)
      list(
        fam = function(eta, phi) {
          nu <- 1 / phi
          d <- logY - eta
          r1 <- expm1(d) # r - 1
          w <- wt * nu * (r1 + 1)
          list(m = exp(eta), g = wt * nu * r1, w = w, dw = -w,
               logp = n * pglmm_gamma_const(nu) + nu * sum(wt * (d - r1)))
        },
        const = -sum(wt * logY),
        dphi = function(eta, phi) {
          nu <- 1 / phi
          d <- logY - eta
          r1 <- expm1(d)
          list(lphi = -nu^2 * (n * pglmm_log_digamma(nu) + sum(wt * (d - r1))),
               gphi = -nu^2 * wt * r1, wphi = -nu^2 * wt * (r1 + 1))
        }
      )
    },
    check = function(Y, size) {
      if (any(Y <= 0)) phyr_abort('family = "Gamma" needs a response larger than zero.')
      invisible(NULL)
    },
    # starting values from glm() with the maximum likelihood estimate of the
    # shape (MASS::gamma.shape()); the mean of y otherwise
    start = function(formula, data, X, Y, size, offset) {
      glm.init <- tryCatch(pglmm_glm(formula, data, stats::Gamma(link = "log")), error = function(e) NULL)
      if (!is.null(glm.init) && any(!is.finite(stats::coef(glm.init)))) glm.init <- NULL
      if (is.null(glm.init)) {
        B <- setNames(rep(0, ncol(X)), colnames(X))
        int <- colnames(X) == "(Intercept)"
        B[int] <- log(mean(Y)) - (if (is.null(offset)) 0 else mean(offset))
        return(list(B = B, phi = max(stats::var(Y) / mean(Y)^2, 0.01)))
      }
      shape <- tryCatch(suppressWarnings(MASS::gamma.shape(glm.init)$alpha), error = function(e) NA)
      if (!is.finite(shape) || shape <= 0) shape <- 1 / summary(glm.init)$dispersion
      list(B = stats::coef(glm.init), phi = 1 / shape)
    },
    glm.family = function(value = NULL) stats::Gamma(link = "log"),
    simulate = function(mu, value, size) stats::rgamma(length(mu), shape = value, rate = value / mu)
  )
}

# the reported value of the dispersion parameter of a fitted model (NULL if
# its family has none)
# the mean of the response from the mean mu of the distribution given eta
# (for zero-inflated families, (1 - zi) mu; mu for the other families)
pglmm_response_mean <- function(object, mu, spec = pglmm_family_spec(object$family),
                                newdata = NULL) {
  if (is.null(spec) || is.null(spec$response)) return(mu)
  if (!is.null(newdata) && !is.null(object$zi.coef)) {
    # (1 - zi, accurate when zi is close to one)
    Z <- pglmm_zi_newX(object, newdata)
    return(mu * stats::plogis(-(as.vector(Z$X %*% object$zi.coef) + Z$offset)))
  }
  spec$response(mu, pglmm_disp_value(object, spec, newdata))
}

# (with a ziformula, zi has one value per observation of the fit, or of
# newdata when it is given)
pglmm_disp_value <- function(object, spec = pglmm_family_spec(object$family), newdata = NULL) {
  if (is.null(spec) || is.null(spec$disp)) return(NULL)
  if (!is.null(newdata) && !is.null(object$zi.coef)) {
    v <- unlist(object[setdiff(spec$disp$name, "zi")])
    return(unname(c(v, pglmm_zi_predict(object, newdata))))
  }
  v <- unlist(object[spec$disp$name])
  if (length(v) < length(spec$disp$name)) return(NULL)
  unname(v)
}

# number of dispersion parameters of a fit: theta, shape, ... and zi, or the
# coefficients of its ziformula
pglmm_n_disp <- function(object, spec = pglmm_family_spec(object$family)) {
  if (is.null(spec) || is.null(spec$disp)) return(0L)
  # (the infinite cutpoints of ordered beta models are not parameters)
  if (identical(spec$family, "ordbeta")) return(sum(is.finite(pglmm_disp_value(object, spec))))
  length(spec$disp$name) - (!is.null(object$zi.coef)) + length(object$zi.coef)
}

# Laplace code of zero-inflated families with a ziformula (pglmm_family_zi()):
# zi = plogis(Zz gamma), with the coefficients gamma (after 1 / theta for the
# negative binomial) as dispersion parameters, without bounds. The
# derivatives in zi of each observation are those of a constant zi
# (pglmm_family_zi()), times dzi / d(Zz gamma) = zi (1 - zi) and the columns of
# Zz. kind: the count family (0 poisson, 1 negative binomial, 2 binomial);
# count.lap: its Laplace code; w.prior: prior weights (ones if none); rows.zero,
# rows.pos: the rows with y = 0 and y > 0; size: numbers of trials (binomial).
pglmm_zi_laplace_x <- function(Zz, kind, count.lap, w.prior, rows.zero, rows.pos, size) {
  is.nb <- kind == 1
  # (the offset of the ziformula, if any, in the attribute zi.offset of Zz)
  zi.offset <- attr(Zz, "zi.offset")
  if (is.null(zi.offset)) zi.offset <- 0
  Zz <- as.matrix(Zz)
  k <- ncol(Zz)
  idx.zi <- is.nb + seq_len(k)
  w.pos <- w.prior[rows.pos]
  # log(zi) and log(1 - zi) of each observation (kept for the last
  # coefficients, which do not change during the search for the mode)
  cache <- new.env(parent = emptyenv())
  lzi_of <- function(phi) {
    if (!identical(cache$coef, phi[idx.zi])) {
      cache$coef <- phi[idx.zi]
      eta.zi <- as.vector(Zz %*% cache$coef) + zi.offset
      cache$lz <- list(lzi = stats::plogis(eta.zi, log.p = TRUE), l1zi = stats::plogis(-eta.zi, log.p = TRUE))
    }
    cache$lz
  }
  list(
    fam = function(eta, phi) {
      q <- if (is.nb) phi[1] else 0
      lz <- lzi_of(phi)
      f <- count.lap$fam(eta, q)
      out <- family_zeros_cpp(kind, eta, q, rows.zero, size, lz$lzi, lz$l1zi, w.prior, f$g, f$w, f$dw)
      list(m = exp(lz$l1zi) * f$m, g = out$g, w = out$w, dw = out$dw,
           logp = f$logp + out$dlogp + sum(w.pos * lz$l1zi[rows.pos]))
    },
    const = count.lap$const,
    dphi = function(eta, phi) {
      q <- if (is.nb) phi[1] else 0
      lz <- lzi_of(phi)
      # in 1 / theta: the count family for y > 0, and the zeros
      dc <- if (is.nb) count.lap$dphi(eta, q) else list(gphi = 0, wphi = 0)
      if (is.null(dc)) return(NULL)
      d <- family_zeros_dphi_cpp(kind, eta, q, rows.zero, size, lz$lzi, lz$l1zi, lz$lzi + lz$l1zi, w.prior,
                                 dc$gphi, dc$wphi)
      l.zi <- d$lz
      l.zi[rows.pos] <- -w.pos * exp(lz$lzi[rows.pos])
      lg <- as.vector(crossprod(Zz, l.zi))
      gg <- d$gz * Zz
      wg <- d$wz * Zz
      if (!is.nb) return(list(lphi = lg, gphi = gg, wphi = wg))
      list(lphi = c(dc$lphi + d$lq, lg), gphi = cbind(d$gq, gg), wphi = cbind(d$wq, wg))
    }
  )
}

# The families whose observation-level term 1|obs is integrated out of the
# density of each observation (pglmm_zi_laplace_obs())
pglmm_obs_integrated_families <- c("zeroinflated.poisson", "zeroinflated.binomial")

# Laplace code of the zero-inflated poisson and binomial families with the
# observation-level term 1|obs (o ~ N(0, s2)). The density of a zero as a
# function of o can have two modes (an extra zero, o about 0; a zero of the
# count distribution, o very negative), where the Laplace approximation of the
# integral over o breaks down (the log-likelihood goes to infinity as
# 1 + s2 w goes to 0: 15% of the fits of simulated overdispersed binomial data
# failed, and glmmTMB gives NA). So o is integrated out by adaptive
# quadrature in the density of each observation (family_zi_obs_cpp()), and s2
# is a parameter of the family: the last element of phi in fam() and dphi(),
# after the odds of zero inflation, or the coefficients of the ziformula (Zz).
# The Laplace approximation is then only over the other random terms.
# From the score g and w (minus the second derivative) of the integrated log
# density, the posterior mean of o given eta is s2 g and its variance
# s2 (1 - s2 w) (see pglmm_laplace_obs_mode()).
# Prior weights multiply the integrated log density, as if the observation
# were repeated, each time with its own o.
pglmm_zi_laplace_obs <- function(Zz, count, const, Y, size, wt) {
  kind <- match(count, c("poisson", "nbinomial", "binomial")) - 1L
  Y <- as.numeric(Y)
  size <- if (count == "binomial") as.numeric(size) else 1
  if (is.null(wt)) wt <- 1
  constant <- is.null(Zz)
  zi.offset <- attr(Zz, "zi.offset")
  if (is.null(zi.offset)) zi.offset <- 0
  if (!constant) Zz <- as.matrix(Zz)
  # (the last values are kept: dphi() is often called where fam() was)
  cache <- new.env(parent = emptyenv())
  evaluate <- function(eta, phi) {
    if (!identical(cache$eta, eta) || !identical(cache$phi, phi)) {
      cache$values <- compute(eta, phi)
      cache$eta <- eta
      cache$phi <- phi
    }
    cache$values
  }
  compute <- function(eta, phi) {
    last <- length(phi)
    if (constant) { # (the odds z of zero inflation: dzi / dz = (1 - zi)^2)
      z <- phi[1]
      l1zi <- -log1p(z)
      lzi <- if (z > 0) log(z) + l1zi else -Inf
      ldz <- 2 * l1zi
    } else {
      eta.zi <- as.vector(Zz %*% phi[-last]) + zi.offset
      lzi <- stats::plogis(eta.zi, log.p = TRUE)
      l1zi <- stats::plogis(-eta.zi, log.p = TRUE)
      ldz <- lzi + l1zi
    }
    family_zi_obs_cpp(kind, eta, Y, size, lzi, l1zi, ldz, wt, phi[last])
  }
  list(
    fam = function(eta, phi) evaluate(eta, phi)[c("g", "w", "dw", "logp")],
    const = const,
    dphi = function(eta, phi) {
      d <- evaluate(eta, phi)
      if (constant) return(list(lphi = c(sum(d$lz), d$ls), gphi = cbind(d$gz, d$gs), wphi = cbind(d$wz, d$ws)))
      list(lphi = c(as.vector(crossprod(Zz, d$lz)), d$ls), gphi = cbind(d$gz * Zz, d$gs), wphi = cbind(d$wz * Zz, d$ws))
    }
  )
}

# The family and the ziformula of pglmm(ziformula = ), as in glmmTMB: NULL
# (the family as given), ~0 (no zero inflation: the count family of a
# zero-inflated family), ~1 (a constant probability of zero inflation: the
# zero-inflated family of poisson, nbinomial and binomial models), or a
# formula with covariates (zi = plogis(Zz gamma)), returned in `formula` (NULL
# otherwise)
pglmm_zi_arg <- function(ziformula, family, bayes = FALSE) {
  # (a ziformula given as a string is converted by pglmm(), in the environment
  # of its call)
  if (is.null(ziformula)) return(list(family = family, formula = NULL))
  if (!inherits(ziformula, "formula") || length(ziformula) != 2) {
    phyr_abort("ziformula should be a one-sided formula, such as ~ x (as in glmmTMB).")
  }
  if (length(reformulas::findbars(ziformula))) {
    phyr_abort("ziformula cannot have random terms (only fixed effects for now).")
  }
  zi.terms <- stats::terms(ziformula)
  has.offset <- !is.null(attr(zi.terms, "offset"))
  base <- sub("^zeroinflated\\.", "", family)
  link <- attr(family, "link")
  if (!base %in% c("poisson", "nbinomial", "binomial") || (!is.null(link) && link != "logit")) {
    phyr_abort("ziformula is available for the poisson, nbinomial and binomial (logit link) families, ",
               "and their zero-inflated versions (zeroinflated.poisson, ...).")
  }
  no.terms <- length(attr(zi.terms, "term.labels")) == 0
  if (no.terms && attr(zi.terms, "intercept") == 0) {
    if (has.offset) {
      phyr_abort("ziformula with an offset needs coefficients to estimate (e.g. ~ 1 + offset(o)).")
    }
    return(list(family = base, formula = NULL)) # ~0
  }
  zi.family <- paste0("zeroinflated.", base)
  # (~1 + offset(o): an intercept with the offset, as a formula with covariates)
  if (no.terms && !has.offset) return(list(family = zi.family, formula = NULL)) # ~1
  if (bayes && base == "nbinomial") {
    phyr_abort("With bayes = TRUE, ziformula with covariates (or an offset) is available for the poisson and ",
               "binomial families, not for \"", family, "\" (INLA has no such likelihood). Use bayes = FALSE, or ",
               "ziformula = ~1, or family = \"poisson\" with a random term with one level per row for the ",
               "overdispersion, e.g. (1 | row) with row = seq_len(nrow(data)).")
  }
  list(family = zi.family, formula = ziformula)
}
