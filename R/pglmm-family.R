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

# family spec of a family name (NULL for gaussian and unknown families)
pglmm_family_spec <- function(family) {
  if (!is.character(family) || length(family) != 1) return(NULL)
  switch(family,
    binomial = pglmm_family_binomial(pglmm_family_link(family, "logit")),
    betabinomial = pglmm_family_betabinomial(),
    beta = pglmm_family_beta(),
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
pglmm_laplace_families <- c("binomial", "poisson", "nbinomial", "Gamma", "betabinomial", "beta",
                            "zeroinflated.poisson", "zeroinflated.nbinomial", "zeroinflated.binomial")
pglmm_laplace_only_families <- c("nbinomial", "Gamma", "betabinomial", "beta", "zeroinflated.poisson",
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
                  betabinomial = "logit")
    nm <- pglmm_family_alias(family$family)
    if (nm %in% names(links) && !family$link %in% links[[nm]]) {
      stop("The link \"", family$link, "\" is not available for family = \"", nm, "\"; the links are ",
           paste0("\"", links[[nm]], "\"", collapse = ", "), ".", call. = FALSE)
    }
    if (nm %in% names(links) && family$link != links[[nm]][1]) {
      return(structure(nm, link = family$link))
    }
    return(nm)
  }
  if (is.data.frame(family) || is.list(family) || !is.character(family) || length(family) != 1) {
    stop("family should be a character string (e.g. \"binomial\") or a family object (e.g. ",
         "binomial()). ", if (inherits(family, c("phylo", "matrix", "Matrix"))) {
           "Was a phylogeny given as the third argument? Give it in cov_ranef, e.g. cov_ranef = list(sp = tree)."
         } else if (is.data.frame(family) || is.list(family)) {
           "Was the data frame given as the second argument? Give it as data = d."
         }, call. = FALSE)
  }
  if (identical(family, "gamma")) "Gamma" else pglmm_family_alias(family)
}

# The names of the families of other packages (glmmTMB, MASS) that are
# families of pglmm(): the negative binomial of glmmTMB (nbinom2(), "nbinom2")
# and its beta family (beta_family(), whose $family is "beta"; "beta_family");
# betabinomial() of glmmTMB has the name of pglmm(). The other negative
# binomials of glmmTMB (nbinom1, nbinom12) are an error, and the
# negative binomial of MASS (negative.binomial(theta), with theta fixed, which
# pglmm() estimates) too. (The other families, e.g. "tweedie", are an error
# of pglmm_check_family().)
pglmm_family_alias <- function(nm) {
  if (!is.character(nm) || length(nm) != 1) return(nm)
  alias <- c(nbinom2 = "nbinomial", beta_family = "beta")
  if (nm %in% names(alias)) return(unname(alias[nm]))
  if (grepl("^Negative Binomial\\(", nm)) {
    stop("The family MASS::negative.binomial() has its dispersion parameter theta fixed (",
         sub("^Negative Binomial\\((.*)\\)$", "\\1", nm), "); pglmm() estimates it: use ",
         "family = \"nbinomial\" (the same distribution, as glmmTMB::nbinom2() and MASS::glm.nb()).",
         call. = FALSE)
  }
  if (nm %in% c("nbinom1", "nbinom12")) {
    stop("family = \"", nm, "\" (a negative binomial whose variance is not mu + mu^2 / theta) is not ",
         "available; the negative binomial of pglmm() is family = \"nbinomial\", that of ",
         "glmmTMB::nbinom2().", call. = FALSE)
  }
  nm
}

# the link of a family name of pglmm_family_name() (default: the default link)
pglmm_family_link <- function(family, default) {
  lk <- attr(family, "link")
  if (is.null(lk)) default else lk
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
  lk <- stats::make.link(link)
  # r, s, h1, h2, and log p and log(1 - p), for the link
  parts <- switch(link,
    probit = function(eta) {
      ld <- stats::dnorm(eta, log = TRUE)
      lp <- stats::pnorm(eta, log.p = TRUE)
      lq <- stats::pnorm(-eta, log.p = TRUE)
      list(r = exp(ld - lp), s = exp(ld - lq), h1 = -eta, h2 = eta^2 - 1, lp = lp, lq = lq)
    },
    cloglog = function(eta) {
      t <- exp(pmin(eta, 700))
      list(r = ifelse(t > 30, t * exp(-t), t / expm1(t)), s = t, h1 = 1 - t, h2 = (1 - t)^2 - t,
           lp = log(-expm1(-t)), lq = -t)
    }
  )
  list(
    family = "binomial", link = link, label = "binomial",
    linkfun = lk$linkfun, linkinv = lk$linkinv, disp = NULL,
    laplace = function(Y, size, wt = NULL) {
      if (!is.null(wt)) stop("internal error: the weights of binomial models are in size")
      nY <- size - Y
      list(
        fam = if (link == "logit") {
          function(eta, phi = 0) {
            pr <- stats::plogis(eta)
            l1pe <- pmax(eta, 0) + log1p(exp(-abs(eta))) # log(1 + exp(eta)), without overflow
            m <- size * pr
            w <- size * pr * (1 - pr)
            list(m = m, g = Y - m, w = w, dw = w * (1 - 2 * pr), logp = sum(Y * eta - size * l1pe))
          }
        } else {
          function(eta, phi = 0) {
            k <- parts(eta)
            g <- Y * k$r - nY * k$s
            q2 <- Y * k$r^2 + nY * k$s^2
            list(m = size * lk$linkinv(eta), g = g, w = q2 - k$h1 * g,
                 dw = -(2 * Y * k$r^3 - 2 * nY * k$s^3 - 3 * k$h1 * q2 + k$h2 * g),
                 logp = sum(ifelse(Y > 0, Y * k$lp, 0) + ifelse(nY > 0, nY * k$lq, 0)))
          }
        },
        const = sum(lchoose(size, Y))
      )
    },
    check = function(Y, size) {
      if (any(Y < 0 | Y > size)) {
        stop("The response of binomial models should be 0 or 1, cbind(successes, failures), or ",
             "proportions with the numbers of trials as weights.", call. = FALSE)
      }
      if (any(abs(Y - round(Y)) > 1e-7)) {
        stop("The numbers of successes of binomial models should be integers: 0 or 1, ",
             "cbind(successes, failures), or proportions times the numbers of trials given as ",
             "weights.", call. = FALSE)
      }
      if (all(Y == 0) || all(Y == size)) {
        stop("The response is ", if (all(Y == 0)) "0 (no success)" else "1 (all successes)",
             " for all observations, so the model cannot be fitted.", call. = FALSE)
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
  lk <- stats::make.link("log")
  list(
    family = "poisson", link = "log", label = "poisson",
    linkfun = lk$linkfun, linkinv = lk$linkinv, disp = NULL,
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
      if (any(Y < 0)) stop('family = "poisson" needs counts (zero or larger) as response.', call. = FALSE)
      if (all(Y == 0)) stop("The response is 0 for all observations, so the model cannot be fitted.",
                            call. = FALSE)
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
  lk <- stats::make.link("log")
  list(
    family = "nbinomial", link = "log", label = "negative binomial",
    linkfun = lk$linkfun, linkinv = lk$linkinv,
    disp = list(name = "theta", label = "Dispersion parameter of the negative binomial distribution (theta)",
                value = function(phi) 1 / phi, phi = function(theta) 1 / theta, lower = 0),
    laplace = function(Y, size, wt = NULL) {
      ymax <- max(Y)
      # very large counts: dnbinom() (accurate, but slower), and the derivative in
      # phi from digamma()
      big <- ymax > 1e6
      k <- if (!big) seq_len(ymax) - 1 # 0, ..., max(y) - 1
      # number (sum of the weights) of each value 0, ..., max(y)
      ny <- if (!big) {
        if (is.null(wt)) tabulate(Y + 1, nbins = ymax + 1) else pglmm_sum_by(wt, Y + 1, ymax + 1)
      }
      if (is.null(wt)) wt <- 1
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
          m <- exp(eta)
          x <- phi * m
          den <- 1 + x
          logp <- if (big) {
            suppressWarnings(sum(wt * stats::dnbinom(Y, size = 1 / phi, mu = m, log = TRUE))) + lgy1
          } else if (phi > 0) {
            l <- log1p(x)
            ksums(phi)$S + sum(wt * (Y * (eta - l) - l / phi))
          } else {
            sum(wt * (Y * eta - m))
          }
          w <- wt * m * (1 + phi * Y) / den^2
          list(m = m, g = wt * (Y - m) / den, w = w, dw = w * (1 - x) / den, logp = logp)
        },
        const = -lgy1,
        dphi = function(eta, phi) {
          m <- exp(eta)
          x <- phi * m
          den <- 1 + x
          # (log(1 + x) - x / (1 + x)) / phi^2, with its series for small x
          f <- m^2 * (0.5 - 2 * x / 3 + 0.75 * x^2 - 0.8 * x^3)
          j <- x >= 1e-3
          f[j] <- (log1p(x[j]) - x[j] / den[j]) / phi^2
          # sum_{k < y} k / (1 + k phi) = theta (y - theta (digamma(theta + y) -
          # digamma(theta))), theta = 1 / phi, for very large counts (the
          # derivative was missing, and the standard errors came from second
          # differences of log L, e.g. 13% too small)
          T <- if (!big) {
            ksums(phi)$T
          } else if (phi > 0) {
            th <- 1 / phi
            sum(wt * th * (Y - th * (digamma(th + Y) - digamma(th))))
          } else {
            sum(wt * Y * (Y - 1) / 2)
          }
          list(lphi = T + sum(wt * (f - Y * m / den)), gphi = -wt * (Y - m) * m / den^2,
               wphi = wt * m * (Y - 2 * m - x * Y) / den^3)
        }
      )
    },
    check = function(Y, size) {
      if (any(Y < 0 | Y != round(Y))) {
        stop('family = "nbinomial" needs counts (integers, zero or larger) as response.', call. = FALSE)
      }
      # (as poisson: the intercept would go to minus infinity)
      if (all(Y == 0)) stop("The response is 0 for all observations, so the model cannot be fitted.",
                            call. = FALSE)
      invisible(NULL)
    },
    # starting values of b and of the dispersion phi = 1 / theta from
    # MASS::glm.nb() (the poisson model if it fails)
    start = function(formula, data, X, Y, size, offset) {
      g0 <- tryCatch(suppressWarnings(pglmm_glm(formula, data, "nb")), error = function(e) NULL)
      phi <- if (!is.null(g0) && is.finite(g0$theta) && g0$theta > 0) 1 / g0$theta else 1
      B <- if (!is.null(g0)) stats::coef(g0) else stats::coef(pglmm_glm(formula, data, stats::poisson))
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
  lk <- stats::make.link("logit")
  bin <- pglmm_family_binomial("logit")
  list(
    family = "betabinomial", link = "logit", label = "beta-binomial",
    linkfun = lk$linkfun, linkinv = lk$linkinv,
    disp = list(name = "phi", label = "Precision parameter of the beta-binomial distribution (phi)",
                value = function(q) 1 / q, phi = function(phi) 1 / phi, lower = 0),
    laplace = function(Y, size, wt = NULL) {
      if (!is.null(wt)) stop("internal error: the weights of beta-binomial models are in size")
      nY <- size - Y
      fbin <- bin$laplace(Y, size)$fam
      # For integer counts y (up to 500 trials), the differences of the
      # (poly)gamma functions are sums: psi(y + a) - psi(a) = sum_{k < y} 1 / (a + k),
      # psi1(y + a) - psi1(a) = -sum 1 / (a + k)^2, psi2(y + a) - psi2(a) =
      # sum 2 / (a + k)^3, lgamma(y + a) - lgamma(a) = sum log(a + k): faster and
      # more accurate (no cancellation for large a); the observations with y > k
      # are the same for all evaluations. lgamma(P) - lgamma(n + P) =
      # -sum_k N_k log(P + k), with N_k the number of observations with n > k.
      sums <- max(size) <= 500
      if (sums) {
        idx <- function(y) lapply(seq_len(max(y)) - 1L, function(k) which(y > k))
        iY <- idx(Y)
        inY <- idx(nY)
        Nk <- tabulate(size, nbins = max(size))
        Nk <- rev(cumsum(rev(Nk))) # number of observations with n > k, k = 0, ...
        ks <- seq_along(Nk) - 1
      }
      # the differences of the functions of y + a and a: list(l = lgamma,
      # d1 = digamma, d2 = trigamma, d3 = psigamma(, 2))
      pdiff <- function(a, y, iy, deriv = 3) {
        if (!sums) {
          return(list(l = lgamma(y + a) - lgamma(a), d1 = digamma(y + a) - digamma(a),
                      d2 = if (deriv >= 2) trigamma(y + a) - trigamma(a),
                      d3 = if (deriv >= 3) psigamma(y + a, 2) - psigamma(a, 2)))
        }
        n <- length(a)
        l <- d1 <- d2 <- d3 <- numeric(n)
        for (k in seq_along(iy)) {
          j <- iy[[k]]
          x <- a[j] + (k - 1)
          t <- 1 / x
          l[j] <- l[j] + log(x)
          d1[j] <- d1[j] + t
          if (deriv >= 2) d2[j] <- d2[j] - t^2
          if (deriv >= 3) d3[j] <- d3[j] + 2 * t^3
        }
        list(l = l, d1 = d1, d2 = d2, d3 = d3)
      }
      lgP <- function(P) {
        if (sums) -sum(Nk * log(P + ks)) else sum(lgamma(P) - lgamma(size + P))
      }
      dgP <- function(P) {
        if (sums) -sum(Nk / (P + ks)) else sum(digamma(P) - digamma(size + P))
      }
      list(
        fam = function(eta, phi = 0) {
          if (phi < 1e-8) return(fbin(eta))
          P <- 1 / phi
          p <- stats::plogis(eta)
          f <- p * (1 - p)
          f1 <- f * (1 - 2 * p)
          f2 <- f * ((1 - 2 * p)^2 - 2 * f)
          A <- pdiff(p * P, Y, if (sums) iY)
          B <- pdiff((1 - p) * P, nY, if (sums) inY)
          D1 <- A$d1 - B$d1
          S2 <- A$d2 + B$d2
          S3 <- A$d3 - B$d3
          l2 <- P * f1 * D1 + P^2 * f^2 * S2
          l3 <- P * f2 * D1 + 3 * P^2 * f * f1 * S2 + P^3 * f^3 * S3
          logp <- sum(A$l + B$l) + lgP(P)
          list(m = size * p, g = P * f * D1, w = -l2, dw = -l3, logp = logp)
        },
        const = sum(lchoose(size, Y)),
        # derivatives in q = 1 / P (dP / dq = -P^2) of the sum of the log
        # densities, of g and of w; finite differences near the binomial model
        dphi = function(eta, phi) {
          if (phi < 1e-6) return(NULL)
          P <- 1 / phi
          p <- stats::plogis(eta)
          f <- p * (1 - p)
          f1 <- f * (1 - 2 * p)
          A <- pdiff(p * P, Y, if (sums) iY)
          B <- pdiff((1 - p) * P, nY, if (sums) inY)
          D1 <- A$d1 - B$d1
          S2 <- A$d2 + B$d2
          dD1 <- p * A$d2 - (1 - p) * B$d2 # d D1 / dP
          dS2 <- p * A$d3 + (1 - p) * B$d3 # d S2 / dP
          dl <- sum(p * A$d1 + (1 - p) * B$d1) + dgP(P)
          dg <- f * D1 + P * f * dD1
          dw <- -(f1 * D1 + P * f1 * dD1 + 2 * P * f^2 * S2 + P^2 * f^2 * dS2)
          list(lphi = -P^2 * dl, gphi = -P^2 * dg, wphi = -P^2 * dw)
        }
      )
    },
    check = function(Y, size) {
      bin$check(Y, size)
      if (all(size <= 1)) {
        stop("family = \"betabinomial\" needs numbers of trials larger than one (cbind(successes, ",
             "failures), or proportions with the numbers of trials as weights): with 0/1 data, its ",
             "overdispersion cannot be estimated (it is the binomial distribution).", call. = FALSE)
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
    h <- function(t) {
      a <- stats::plogis(t) * phi
      b <- stats::plogis(-t) * phi
      digamma(k + a) - digamma(a) - digamma(wt - k + b) + digamma(b)
    }
    ps <- stats::plogis(pglmm_root_logit(h, length(k)))
    sat <- ifelse(k <= 0 | k >= wt, 0, ll(k, wt, ps))
    2 * (sat - ll(k, wt, mu))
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
  lk <- stats::make.link("logit")
  list(
    family = "beta", link = "logit", label = "beta",
    linkfun = lk$linkfun, linkinv = lk$linkinv,
    disp = list(name = "phi", label = "Precision parameter of the beta distribution (phi)",
                value = function(q) 1 / q, phi = function(phi) 1 / phi, lower = 1e-8),
    laplace = function(Y, size, wt = NULL) {
      ly <- log(Y)
      l1y <- log1p(-Y)
      if (is.null(wt)) wt <- 1
      parts <- function(eta, phi) {
        P <- 1 / phi
        mu <- stats::plogis(eta)
        # (1 - mu as plogis(-eta): 1 - plogis(eta) is 0 for eta > 37, and
        # digamma(0) is NaN)
        mu1 <- stats::plogis(-eta)
        f <- mu * mu1
        a <- mu * P
        b <- mu1 * P
        # (at trial points where eta overflows, e.g. in the line search of the
        # mode, a or b is 0: NaN, which rejects the point, without a warning)
        list(P = P, mu = mu, f = f, f1 = f * (1 - 2 * mu), f2 = f * ((1 - 2 * mu)^2 - 2 * f), a = a, b = b,
             T1 = suppressWarnings(ly - l1y - digamma(a) + digamma(b)),
             U2 = suppressWarnings(trigamma(a) + trigamma(b)))
      }
      list(
        fam = function(eta, phi) {
          k <- parts(eta, phi)
          P <- k$P
          l2 <- P * k$T1 * k$f1 - P^2 * k$U2 * k$f^2
          logp <- sum(wt * (lgamma(P) - lgamma(k$a) - lgamma(k$b) + (k$a - 1) * ly + (k$b - 1) * l1y))
          # dw only for the gradient (psigamma() is slow): as a function
          dw <- function() {
            U3 <- psigamma(k$a, 2) - psigamma(k$b, 2)
            -wt * (P * k$T1 * k$f2 - 3 * P^2 * k$U2 * k$f * k$f1 - P^3 * U3 * k$f^3)
          }
          list(m = k$mu, g = wt * P * k$T1 * k$f, w = -wt * l2, dw = dw, logp = logp)
        },
        const = 0,
        dphi = function(eta, phi) {
          k <- parts(eta, phi)
          P <- k$P
          V2 <- -k$mu * trigamma(k$a) + (1 - k$mu) * trigamma(k$b) # d T1 / dP
          V3 <- k$mu * psigamma(k$a, 2) + (1 - k$mu) * psigamma(k$b, 2) # d U2 / dP
          dl <- digamma(P) - k$mu * digamma(k$a) - (1 - k$mu) * digamma(k$b) + k$mu * ly + (1 - k$mu) * l1y
          dg <- k$f * (k$T1 + P * V2)
          dw <- 2 * P * k$U2 * k$f^2 + P^2 * k$f^2 * V3 - k$f1 * (k$T1 + P * V2)
          list(lphi = -P^2 * sum(wt * dl), gphi = -P^2 * wt * dg, wphi = -P^2 * wt * dw)
        }
      )
    },
    check = function(Y, size) {
      if (any(Y <= 0 | Y >= 1)) {
        stop('family = "beta" needs a response strictly between 0 and 1; for proportions that ',
             "can be 0 or 1, transform them, e.g. (y * (n - 1) + 0.5) / n with n the number of ",
             "observations (Smithson and Verkuilen 2006), or use \"betabinomial\" for counts.",
             call. = FALSE)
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
    h <- function(t) stats::qlogis(y) - digamma(stats::plogis(t) * phi) + digamma(stats::plogis(-t) * phi)
    sat <- ll(y, stats::plogis(pglmm_root_logit(h, length(y))))
    2 * wt * (sat - ll(y, mu))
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
  cs <- switch(count, poisson = pglmm_family_poisson(), nbinomial = pglmm_family_nbinomial(),
               binomial = pglmm_family_binomial("logit"))
  nb <- count == "nbinomial"
  bin <- count == "binomial"
  zi.label <- "Zero-inflation probability (zi)"
  lk <- stats::make.link("log")
  zi_of <- function(phi) {
    z <- phi[length(phi)]
    z / (1 + z)
  }
  list(
    family = paste0("zeroinflated.", count), link = "log",
    label = if (nb) "zero-inflated negative binomial" else "zero-inflated poisson",
    linkfun = lk$linkfun, linkinv = lk$linkinv,
    disp = if (nb) {
      list(name = c("theta", "zi"), label = c(cs$disp$label, zi.label),
           value = function(phi) c(1 / phi[1], phi[2] / (1 + phi[2])),
           phi = function(v) c(1 / v[1], v[2] / (1 - v[2])), lower = c(0, 0))
    } else {
      list(name = "zi", label = zi.label, value = function(phi) phi / (1 + phi),
           phi = function(v) v / (1 - v), lower = 0)
    },
    # the probabilities of zero inflation in the reported value (after theta
    # for the negative binomial): one, or one per observation (ziformula)
    zi = function(value) if (nb) value[-1] else value,
    # the mean of y, from the mean mu of the count distribution
    response = function(mu, value) (1 - (if (nb) value[-1] else value)) * mu,
    laplace = function(Y, size, wt = NULL, Zz = NULL) {
      cl <- cs$laplace(Y, size, wt)
      w0 <- if (is.null(wt)) rep(1, length(Y)) else wt
      i0 <- which(Y == 0)
      n0 <- if (bin) rep_len(size, length(Y))[i0]
      ipos <- which(Y > 0)
      wpos <- sum(w0[ipos])
      # l0, a1, a2, a3 (and their derivatives in 1 / theta) of the zeros
      zero <- function(eta, q) {
        if (bin) {
          # binomial (logit link): p0 = (1 - p)^n, l0 = -n log(1 + exp(eta)),
          # a1 = -n p, a2 = -n p (1 - p), a3 = -n p (1 - p) (1 - 2 p)
          e0 <- eta[i0]
          pr <- stats::plogis(e0)
          v <- pr * stats::plogis(-e0)
          return(list(m = pr, l0 = -n0 * (pmax(e0, 0) + log1p(exp(-abs(e0)))), a1 = -n0 * pr,
                      a2 = -n0 * v, a3 = -n0 * v * (1 - 2 * pr)))
        }
        m <- exp(eta[i0])
        if (!nb || q == 0) {
          out <- list(m = m, l0 = -m, a1 = -m, a2 = -m, a3 = -m)
        } else {
          x <- q * m
          d <- 1 + x
          out <- list(m = m, l0 = -log1p(x) / q, a1 = -m / d, a2 = -m / d^2, a3 = -m * (1 - x) / d^3)
        }
        if (nb) {
          x <- q * m
          d <- 1 + x
          # d l0 / dq = (log(1 + x) - x / (1 + x)) / q^2, with its series for small x
          dl0 <- m^2 * (0.5 - 2 * x / 3 + 0.75 * x^2 - 0.8 * x^3)
          j <- x >= 1e-3
          dl0[j] <- (log1p(x[j]) - x[j] / d[j]) / q^2
          out$dl0 <- dl0
          out$da1 <- m^2 / d^2
          out$da2 <- 2 * m^2 / d^3
        }
        out
      }
      # log(zi + (1 - zi) p0) and r, for the zeros
      mix <- function(z, l0) {
        lzi <- if (z > 0) log(z) - log1p(z) else -Inf
        l1zi <- -log1p(z)
        a <- pmax(lzi, l1zi + l0)
        L0 <- a + log(exp(lzi - a) + exp(l1zi + l0 - a))
        list(L0 = L0, r = exp(l1zi + l0 - L0), l1zi = l1zi)
      }
      if (!is.null(Zz)) return(pglmm_zi_laplace_x(Zz, nb, bin, cl, zero, w0, i0, ipos))
      list(
        fam = function(eta, phi) {
          q <- if (nb) phi[1] else 0
          z <- phi[length(phi)]
          f <- cl$fam(eta, q)
          zr <- zero(eta, q)
          mx <- mix(z, zr$l0)
          r <- mx$r
          wz <- w0[i0]
          g <- f$g
          w <- f$w
          dw <- f$dw
          g[i0] <- wz * r * zr$a1
          w[i0] <- -wz * (r * (1 - r) * zr$a1^2 + r * zr$a2)
          dw[i0] <- -wz * (r * (1 - r) * (1 - 2 * r) * zr$a1^3 + 3 * r * (1 - r) * zr$a1 * zr$a2 +
                             r * zr$a3)
          # the count log density of the zeros is l0: replaced by L0
          logp <- f$logp - sum(wz * zr$l0) + sum(wz * mx$L0) + wpos * mx$l1zi
          list(m = (1 - z / (1 + z)) * (if (bin) f$m else exp(eta)), g = g, w = w, dw = dw, logp = logp)
        },
        const = cl$const,
        dphi = function(eta, phi) {
          q <- if (nb) phi[1] else 0
          z <- phi[length(phi)]
          zi <- z / (1 + z)
          n <- length(eta)
          zr <- zero(eta, q)
          mx <- mix(z, zr$l0)
          r <- mx$r
          wz <- w0[i0]
          a1 <- zr$a1
          a2 <- zr$a2
          p0 <- exp(zr$l0)
          D <- exp(mx$L0)
          # in zi, then times dzi/dz = (1 - zi)^2
          dz <- (1 - zi)^2
          drz <- -p0 / D^2
          lz <- (-wpos / (1 - zi) + sum(wz * (1 - p0) / D)) * dz
          gz <- wz * a1 * drz * dz
          wzv <- -wz * drz * ((1 - 2 * r) * a1^2 + a2) * dz
          gcol <- function(v0, vpos = 0) {
            out <- numeric(n)
            out[ipos] <- vpos
            out[i0] <- v0
            out
          }
          if (!nb) {
            return(list(lphi = lz, gphi = gcol(gz), wphi = gcol(wzv)))
          }
          # in 1 / theta: the count family for y > 0, and the zeros
          dc <- cl$dphi(eta, q)
          if (is.null(dc)) return(NULL)
          drq <- r * (1 - r) * zr$dl0
          lq <- dc$lphi - sum(wz * zr$dl0) + sum(wz * r * zr$dl0)
          gq <- wz * (drq * a1 + r * zr$da1)
          wq <- -wz * ((1 - 2 * r) * drq * a1^2 + 2 * r * (1 - r) * a1 * zr$da1 + drq * a2 + r * zr$da2)
          list(lphi = c(lq, lz), gphi = cbind(gcol(gq, dc$gphi[ipos]), gcol(gz)),
               wphi = cbind(gcol(wq, dc$wphi[ipos]), gcol(wzv)))
        }
      )
    },
    check = function(Y, size) {
      if (any(Y < 0 | Y != round(Y))) {
        stop("family = \"zeroinflated.", count, "\" needs counts (integers, zero or larger) as ",
             "response.", call. = FALSE)
      }
      if (all(Y == 0)) stop("The response is 0 for all observations, so the model cannot be fitted.",
                            call. = FALSE)
      invisible(NULL)
    },
    # starting values of the count model (with the zeros), and a probability of
    # zero inflation of 0.1
    start = function(formula, data, X, Y, size, offset) {
      s <- cs$start(formula, data, X, Y, size, offset)
      list(B = s$B, phi = c(s$phi, 0.1 / 0.9))
    },
    glm.family = function(value = NULL) pglmm_zi_family(count, value),
    simulate = function(mu, value, size) {
      zi <- if (nb) value[-1] else value
      y <- if (nb) stats::rnbinom(length(mu), mu = mu, size = value[1]) else stats::rpois(length(mu), mu)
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
  lk <- stats::make.link("logit")
  zl <- pglmm_family_zi("binomial")
  list(
    family = "zeroinflated.binomial", link = "logit", label = "zero-inflated binomial",
    linkfun = lk$linkfun, linkinv = lk$linkinv,
    disp = list(name = "zi", label = "Zero-inflation probability (zi)",
                value = function(phi) phi / (1 + phi), phi = function(v) v / (1 - v), lower = 0),
    zi = function(value) value,
    response = function(mu, value) (1 - value) * mu,
    laplace = zl$laplace,
    # starting values of the binomial model (with the zeros), and a
    # probability of zero inflation of 0.1
    start = zl$start,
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
        sat <- ifelse(k == 0, 0, log(1 - zi) + stats::dbinom(k, wt, k / wt, log = TRUE))
        2 * (sat - ll)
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
    sat <- ifelse(y == 0, 0, log(1 - zi) + lc(y, pmax(y, 1e-10)))
    2 * wt * (sat - ll(y, mu))
  }
  fam
}

# Gamma with the log link: shape nu, Var(y) = m^2 / nu, estimated as the
# dispersion phi = 1 / nu (as summary.glm(), and sigma()^2 of lme4::glmer();
# sigma() of glmmTMB is sqrt(phi)). With r = y / m = y exp(-eta),
#   log p(y | eta) = nu log(nu) - lgamma(nu) + (nu - 1) log(y) - nu (eta + r),
# g = nu (r - 1), w = nu r > 0 and dw = -w; the sum of log(y) is computed
# once. With d nu / d phi = -nu^2, d log p / d phi =
# -nu^2 (log(nu) + 1 - digamma(nu) + log(y) - eta - r), dg/dphi = -nu^2 (r - 1)
# and dw/dphi = -nu^2 r.
pglmm_family_gamma <- function() {
  lk <- stats::make.link("log")
  list(
    family = "Gamma", link = "log", label = "Gamma",
    linkfun = lk$linkfun, linkinv = lk$linkinv,
    disp = list(name = "shape", label = "Shape parameter of the Gamma distribution (shape)",
                value = function(phi) 1 / phi, phi = function(shape) 1 / shape, lower = 1e-8),
    laplace = function(Y, size, wt = NULL) {
      if (is.null(wt)) wt <- rep(1, length(Y))
      n <- sum(wt) # (weighted) number of observations
      slogy <- sum(wt * log(Y))
      list(
        fam = function(eta, phi) {
          nu <- 1 / phi
          r <- Y * exp(-eta)
          w <- wt * nu * r
          list(m = exp(eta), g = wt * nu * (r - 1), w = w, dw = -w,
               logp = n * (nu * log(nu) - lgamma(nu)) + (nu - 1) * slogy - nu * sum(wt * (eta + r)))
        },
        const = 0,
        dphi = function(eta, phi) {
          nu <- 1 / phi
          r <- Y * exp(-eta)
          list(lphi = -nu^2 * (n * (log(nu) + 1 - digamma(nu)) + slogy - sum(wt * (eta + r))),
               gphi = -nu^2 * wt * (r - 1), wphi = -nu^2 * wt * r)
        }
      )
    },
    check = function(Y, size) {
      if (any(Y <= 0)) stop('family = "Gamma" needs a response larger than zero.', call. = FALSE)
      invisible(NULL)
    },
    # starting values from glm() with the maximum likelihood estimate of the
    # shape (MASS::gamma.shape()); the mean of y otherwise
    start = function(formula, data, X, Y, size, offset) {
      g0 <- tryCatch(pglmm_glm(formula, data, stats::Gamma(link = "log")), error = function(e) NULL)
      if (!is.null(g0) && any(!is.finite(stats::coef(g0)))) g0 <- NULL
      if (is.null(g0)) {
        B <- setNames(rep(0, ncol(X)), colnames(X))
        int <- colnames(X) == "(Intercept)"
        B[int] <- log(mean(Y)) - (if (is.null(offset)) 0 else mean(offset))
        return(list(B = B, phi = max(stats::var(Y) / mean(Y)^2, 0.01)))
      }
      shape <- tryCatch(suppressWarnings(MASS::gamma.shape(g0)$alpha), error = function(e) NA)
      if (!is.finite(shape) || shape <= 0) shape <- 1 / summary(g0)$dispersion
      list(B = stats::coef(g0), phi = 1 / shape)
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
  length(spec$disp$name) - (!is.null(object$zi.coef)) + length(object$zi.coef)
}

# Laplace code of zero-inflated families with a ziformula (pglmm_family_zi()):
# zi = plogis(Zz gamma), with the coefficients gamma (after 1 / theta for the
# negative binomial) as dispersion parameters, without bounds. The
# derivatives in zi of each observation are those of a constant zi
# (pglmm_family_zi()), times dzi / d(Zz gamma) = zi (1 - zi) and the columns of
# Zz. cl: the Laplace code of the count family; zero(eta, q): l0 and its
# derivatives for the zeros (rows i0); w0: prior weights (ones if none).
pglmm_zi_laplace_x <- function(Zz, nb, bin, cl, zero, w0, i0, ipos) {
  # (the offset of the ziformula, if any, in the attribute zi.offset of Zz)
  zoff <- attr(Zz, "zi.offset")
  if (is.null(zoff)) zoff <- 0
  Zz <- as.matrix(Zz)
  k <- ncol(Zz)
  ig <- nb + seq_len(k)
  wpos <- w0[ipos]
  wz <- w0[i0]
  # log(zi) and log(1 - zi) of each observation
  lzi_of <- function(phi) {
    ez <- as.vector(Zz %*% phi[ig]) + zoff
    list(lzi = stats::plogis(ez, log.p = TRUE), l1zi = stats::plogis(-ez, log.p = TRUE))
  }
  # log(zi + (1 - zi) p0) and r = (1 - zi) p0 / (zi + (1 - zi) p0), for the zeros
  mix <- function(lz, l0) {
    lzi <- lz$lzi[i0]
    l1zi <- lz$l1zi[i0]
    a <- pmax(lzi, l1zi + l0)
    L0 <- a + log(exp(lzi - a) + exp(l1zi + l0 - a))
    list(L0 = L0, r = exp(l1zi + l0 - L0))
  }
  list(
    fam = function(eta, phi) {
      q <- if (nb) phi[1] else 0
      lz <- lzi_of(phi)
      f <- cl$fam(eta, q)
      zr <- zero(eta, q)
      mx <- mix(lz, zr$l0)
      r <- mx$r
      g <- f$g
      w <- f$w
      dw <- f$dw
      g[i0] <- wz * r * zr$a1
      w[i0] <- -wz * (r * (1 - r) * zr$a1^2 + r * zr$a2)
      dw[i0] <- -wz * (r * (1 - r) * (1 - 2 * r) * zr$a1^3 + 3 * r * (1 - r) * zr$a1 * zr$a2 +
                         r * zr$a3)
      logp <- f$logp - sum(wz * zr$l0) + sum(wz * mx$L0) + sum(wpos * lz$l1zi[ipos])
      list(m = exp(lz$l1zi) * (if (bin) f$m else exp(eta)), g = g, w = w, dw = dw, logp = logp)
    },
    const = cl$const,
    dphi = function(eta, phi) {
      q <- if (nb) phi[1] else 0
      n <- length(eta)
      lz <- lzi_of(phi)
      zr <- zero(eta, q)
      mx <- mix(lz, zr$l0)
      r <- mx$r
      a1 <- zr$a1
      a2 <- zr$a2
      # log(zi (1 - zi)) of the zeros, and the derivatives of log p, g and w in
      # Zz gamma (in logs: zi or p0 can be tiny)
      ld0 <- lz$lzi[i0] + lz$l1zi[i0]
      lv <- numeric(n)
      lv[ipos] <- -wpos * exp(lz$lzi[ipos])
      lv[i0] <- wz * exp(log(-expm1(zr$l0)) - mx$L0 + ld0)
      drz <- -exp(zr$l0 + ld0 - 2 * mx$L0) # dr / d(Zz gamma)
      gv <- numeric(n)
      gv[i0] <- wz * a1 * drz
      wv <- numeric(n)
      wv[i0] <- -wz * drz * ((1 - 2 * r) * a1^2 + a2)
      lg <- as.vector(crossprod(Zz, lv))
      gg <- gv * Zz
      wg <- wv * Zz
      if (!nb) return(list(lphi = lg, gphi = gg, wphi = wg))
      # in 1 / theta: the count family for y > 0, and the zeros
      dc <- cl$dphi(eta, q)
      if (is.null(dc)) return(NULL)
      drq <- r * (1 - r) * zr$dl0
      lq <- dc$lphi - sum(wz * zr$dl0) + sum(wz * r * zr$dl0)
      gq <- numeric(n)
      gq[ipos] <- dc$gphi[ipos]
      gq[i0] <- wz * (drq * a1 + r * zr$da1)
      wq <- numeric(n)
      wq[ipos] <- dc$wphi[ipos]
      wq[i0] <- -wz * ((1 - 2 * r) * drq * a1^2 + 2 * r * (1 - r) * a1 * zr$da1 + drq * a2 +
                         r * zr$da2)
      list(lphi = c(lq, lg), gphi = cbind(gq, gg), wphi = cbind(wq, wg))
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
    stop("ziformula should be a one-sided formula, such as ~ x (as in glmmTMB).", call. = FALSE)
  }
  if (length(reformulas::findbars(ziformula))) {
    stop("ziformula cannot have random terms (only fixed effects for now).", call. = FALSE)
  }
  tt <- stats::terms(ziformula)
  has.offset <- !is.null(attr(tt, "offset"))
  base <- sub("^zeroinflated\\.", "", family)
  link <- attr(family, "link")
  if (!base %in% c("poisson", "nbinomial", "binomial") || (!is.null(link) && link != "logit")) {
    stop("ziformula is available for the poisson, nbinomial and binomial (logit link) families, ",
         "and their zero-inflated versions (zeroinflated.poisson, ...).", call. = FALSE)
  }
  none <- length(attr(tt, "term.labels")) == 0
  if (none && attr(tt, "intercept") == 0) {
    if (has.offset) {
      stop("ziformula with an offset needs coefficients to estimate (e.g. ~ 1 + offset(o)).",
           call. = FALSE)
    }
    return(list(family = base, formula = NULL)) # ~0
  }
  zi.family <- paste0("zeroinflated.", base)
  # (~1 + offset(o): an intercept with the offset, as a formula with covariates)
  if (none && !has.offset) return(list(family = zi.family, formula = NULL)) # ~1
  if (bayes) {
    stop("ziformula with covariates (or an offset) is only available with bayes = FALSE (the zero-inflated ",
         "likelihoods of INLA have one probability of zero inflation); with bayes = TRUE, use ",
         "ziformula = ~1.", call. = FALSE)
  }
  list(family = zi.family, formula = ziformula)
}
