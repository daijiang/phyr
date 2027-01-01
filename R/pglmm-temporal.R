# Temporal random terms (AR1) ----
#
# A temporal term such as (1 | year__), with cov_ranef = list(year =
# pglmm_ar1()), is a first-order autoregressive process over the times of
# the levels: u(t) has variance s2 and correlation rho^|t - t'| between times
# t and t' (in the units of the times: a continuous-time AR1, i.e. an
# Ornstein-Uhlenbeck process, so that gaps and unequal steps are allowed;
# for times one unit apart, the AR1 model of glmmTMB's ar1() and INLA's
# "ar1"). Over the sorted distinct times t_1 < ... < t_n (the nodes), with
# phi_i = rho^(t_(i+1) - t_i), the process is Markov:
#   u_1 ~ N(0, 1),  u_(i+1) = phi_i u_i + e_i,  e_i ~ N(0, d_(i+1)),
#   d_1 = 1,  d_(i+1) = 1 - phi_i^2,
# so that its precision matrix (unit variance) is tridiagonal,
#   Q_ii = 1 / d_i + phi_i^2 / d_(i+1)  (the last: 1 / d_n),
#   Q_(i,i+1) = -phi_i / d_(i+1),
# with log|Q| = -sum(log(d_i)), and draws from the recursion. It is a field
# of pglmm-fields.R (values, dvalues, factor, logdet, dlogdet, sample) with
# one parameter, par = atanh(rho_h), the correlation over the smallest step
# h between the times (the unit of the parameter: rho_h = rho^h, so that its
# start and bounds do not depend on the units of the times, e.g. days for
# yearly surveys), and s = exp(2 par) = (1 + rho_h) / (1 - rho_h), positive,
# is profiled by confint() as the range. rho can be negative only when all
# the steps are whole numbers and the smallest is 1 (rho^step is then
# defined), otherwise rho > 0. Levels at the same time share a node.

#' Autocorrelation in time (AR1) for a random term of pglmm()
#'
#' Gives the times of the levels of a temporal random term of [pglmm()] such
#' as `(1 | year__)`, given as `cov_ranef = list(year = pglmm_ar1())`. The term
#' is then a first-order autoregressive process (AR1) over time, whose
#' variance and correlation `rho` between consecutive times are estimated.
#' As for phylogenetic and spatial terms (see [pglmm_mesh()]), `(1 | year__)`
#' fits two terms: `1|year__`, the AR1 process, and `1|year`, independent
#' among levels.
#'
#' The correlation between the values at times `t` and `t'` is
#' `rho^|t - t'|`, in the units of the times (for consecutive years, `rho`
#' is the correlation from one year to the next, the AR1 of `glmmTMB::ar1()`
#' and of INLA). Gaps and unequal steps are allowed (a continuous-time AR1,
#' or Ornstein-Uhlenbeck process); `rho` can be negative only when the
#' smallest step is one unit and the others are whole numbers. Times can be
#' in any unit (e.g. dates in days for yearly surveys): `rho` is then per
#' unit (per day; `rho^365.25` per year), and the fit does not depend on the
#' units. The precision matrix of the process is
#' tridiagonal, so that long series are fast.
#'
#' The "times" can also be positions along a line, for a spatial term of
#' sites on a transect, a coast, a river without branches, or a gradient of
#' elevation or depth: `cov_ranef = list(site = pglmm_ar1(~ km, data = d,
#' group = "site"))` with `(1 | site__)`. The correlation `rho^distance` is the
#' exponential one, `exp(-distance / scale)` with `scale = -1 / log(rho)`. For
#' sites on a map (two coordinates), use [pglmm_mesh()].
#'
#' It works for gaussian models, the other families with the Laplace
#' approximation, and `bayes = TRUE` (INLA's `"ar1"` model, for times that
#' are whole numbers; the prior of `rho` is INLA's default). Not yet with
#' `method = "PQL"` or with sampling variances (`samp_var`). In the fitted
#' model, `summary()` gives `rho`, `ranef()` the values of the process at
#' the times of the levels, `confint()` a profile interval of `rho` (row
#' `"1|year__:rho"`), and `predict()` and `simulate()` with `newdata` the
#' values at the times of the fit and at the other times given to
#' `pglmm_ar1(times = )`.
#'
#' Nested terms give each level of another variable its own process over
#' time, all with the same variance and `rho`: `(1 | sp@year__)`, independent
#' among species (`ar1(year + 0 | sp)` in glmmTMB); `(1 | sp__@year__)`, with
#' the phylogeny of the species, so that closely related species change in
#' similar ways over time (the covariance of species i at time t and species j
#' at time t' is `V[i, j] rho^|t - t'|`); and `(1 | site@year__)`, for sites.
#' They are in addition to the terms of the variables themselves, e.g.
#' `(1 | sp__) + (1 | year__) + (1 | sp__@year__)`. Combinations without data
#' are no problem, and `predict()` gives the values of the levels of the fit
#' at any time of `pglmm_ar1(times = )`.
#'
#' With a mesh for the sites, `(1 | site__@year__)` is a space-time term: a
#' spatial field that changes over time (the covariance of sites s and s' at
#' times t and t' is that of their distance, see [pglmm_mesh()], times
#' `rho^|t - t'|`), with its variance, range and `rho` estimated. It is the
#' model of the AR1 spatiotemporal fields of sdmTMB (`spatiotemporal =
#' "ar1"`), and the likelihood and the estimates are the same with the same
#' mesh. The sites can be the same every year, some of them missing in some
#' years, or new ones each year. Add `(1 | site__)` for the spatial pattern
#' that all the years have in common, and `(1 | year__)` for the changes that
#' all the sites have in common; the data need repeated years over many sites
#' to separate them. `predict()` gives maps for any site and any time of
#' `pglmm_ar1(times = )`.
#'
#' By default (`share_rho = TRUE`), all the temporal terms of the variable
#' have one `rho`, as the spatial terms of a mesh have one range: a `rho` for
#' each term is often poorly determined, and tests of a term with its own
#' `rho` find effects that are not there more often (the `rho` of a term
#' without variance is not defined; in simulations of 15 species over 12
#' years without a nested effect, 15% instead of 10% of the tests of
#' `1|sp@year__` had P < 0.05, and 9% instead of 6% of those of
#' `1|sp__@year__`; with 20 sites over 10 years, 13% instead of 7% of those of
#' `1|site__@year__`, for the range and `rho`). For small data sets, prefer [pglmm_boot_LRT()] to
#' [pglmm_profile_LRT()], look at the profile interval of `rho`
#' (`confint()`), and fix `rho` when the data say little about it. INLA cannot
#' share `rho` between terms: with `bayes = TRUE`, each term has its own.
#'
#' @param times The time (or the position along a line) of each level of the grouping variable: `NULL`
#'   (default) when the levels are numbers (e.g. years), which are then the
#'   times; a named numeric vector (names: the levels); or a one-sided formula
#'   such as `~ week`, with `data` and `group` (a factor with numbers as levels gives
#'   these numbers). Times without data (e.g.
#'   future years to predict) can be included.
#' @param data,group With a formula as `times`: the data (e.g. those of
#'   `pglmm()`) and the name of its column of the levels. Each level must
#'   have a single time.
#' @param rho A fixed correlation, not estimated; `NULL` (default):
#'   estimated.
#' @param share_rho If `TRUE` (default), the temporal terms of the grouping
#'   variable (e.g. `1|year__` and `1|sp__@year__`) have the same `rho`;
#'   `FALSE`: one for each term.
#' @return An object of class `pglmm_ar1`.
#' @examples
#' \donttest{
#' set.seed(1)
#' d <- expand.grid(sp = paste0("sp", 1:10), year = 2001:2030)
#' u <- as.vector(arima.sim(list(ar = 0.7), n = 30, sd = sqrt(1 - 0.7^2)))
#' d$x <- rnorm(nrow(d))
#' d$y <- 0.5 * d$x + u[d$year - 2000] + rnorm(10)[as.integer(d$sp)] + rnorm(nrow(d))
#' fit <- pglmm(y ~ x + (1 | sp) + (1 | year__), data = d, cov_ranef = list(year = pglmm_ar1()))
#' summary(fit)
#' confint(fit, parm = "1|year__:rho")
#' # the changes over time of each species, similar in related species
#' tree <- ape::rcoal(10, tip.label = paste0("sp", 1:10))
#' fit2 <- pglmm(y ~ x + (1 | sp__) + (1 | year__) + (1 | sp__@year__), data = d,
#'               cov_ranef = list(sp = tree, year = pglmm_ar1()))
#' summary(fit2)
#' }
#' @seealso The vignette "Phylogenetic, spatial and temporal models with pglmm()"
#' @export
pglmm_ar1 <- function(times = NULL, data = NULL, group = NULL, rho = NULL, share_rho = TRUE) {
  if (!isTRUE(share_rho) && !isFALSE(share_rho)) phyr_abort("share_rho should be TRUE or FALSE.")
  if (inherits(times, "formula")) {
    if (is.null(data) || is.null(group)) phyr_abort("With a formula, give data and group (the variable of the levels).")
    vars <- all.vars(times)
    if (length(vars) != 1) phyr_abort("The formula of times should have one variable (e.g. ~ week).")
    if (!all(c(vars, group) %in% names(data))) phyr_abort("data does not have the columns ", vars, " and ", group, ".")
    lev <- as.character(data[[group]])
    time.values <- data[[vars]]
    # (the values of a factor, not its codes, which are 1, 2, 3 for the years 2001, 2003, 2010)
    if (is.factor(time.values) || is.character(time.values)) {
      level.labels <- as.character(time.values)
      time.values <- suppressWarnings(as.numeric(level.labels))
      if (any(is.na(time.values) & !is.na(level.labels))) phyr_abort("The times (", vars, ") should be numbers, or a factor with numbers as levels.")
    }
    time.values <- as.numeric(time.values)
    keep <- !is.na(lev) & !is.na(time.values)
    per.level <- tapply(time.values[keep], lev[keep], function(z) length(unique(z)))
    if (any(per.level > 1)) {
      phyr_abort("Each level of ", group, " should have one time; these have several: ",
                 paste(utils::head(names(per.level)[per.level > 1], 5), collapse = ", "), ".")
    }
    times <- time.values[keep][!duplicated(lev[keep])]
    names(times) <- lev[keep][!duplicated(lev[keep])]
  } else if (!is.null(times)) {
    if (!is.numeric(times) || anyNA(times) || !all(is.finite(times))) {
      phyr_abort("times should be numbers (the time of each level), without missing values.")
    }
    if (is.null(names(times))) names(times) <- as.character(times)
    if (anyDuplicated(names(times))) phyr_abort("times has duplicated names (levels).")
  }
  if (!is.null(rho) && (!is.numeric(rho) || length(rho) != 1 || !is.finite(rho) || abs(rho) >= 1)) {
    phyr_abort("rho should be a number between -1 and 1 (or NULL, to estimate it).")
  }
  structure(list(times = times, rho = rho, share_rho = share_rho), class = c("pglmm_ar1", "pglmm_field_spec"))
}

#' @export
print.pglmm_ar1 <- function(x, ...) {
  cat("AR1 process over time", if (!is.null(x$times)) paste0(" (", length(x$times), " levels)"),
      "; rho ", if (is.null(x$rho)) paste0("estimated", if (isFALSE(x$share_rho)) " (one per term)") else paste("fixed at", format(x$rho)), "\n", sep = "")
  invisible(x)
}

# The times of the levels of an AR1 term (spec: pglmm_ar1()): a named vector
# (names: levels), from spec$times or from the levels themselves (numbers)
pglmm_ar1_times <- function(spec, levels, group.name) {
  if (is.null(spec$times)) {
    time.values <- suppressWarnings(as.numeric(as.character(levels)))
    if (anyNA(time.values)) {
      phyr_abort("The levels of ", group.name, " are not numbers (e.g. ", levels[is.na(time.values)][1],
                 "): give their times with pglmm_ar1(times = ).")
    }
    return(stats::setNames(time.values, levels))
  }
  miss <- setdiff(levels, names(spec$times))
  if (length(miss)) pglmm_stop_missing_levels(group.name, levels, names(spec$times), what = "times of pglmm_ar1()")
  spec$times
}

# The nodes of an AR1 term: the sorted distinct times of the levels of the
# data and of spec$times
pglmm_ar1_nodes <- function(spec, levels, group.name) {
  sort(unique(c(pglmm_ar1_times(spec, levels, group.name), spec$times)))
}

# The AR1 field over the nodes (sorted distinct times; rho: fixed, or the
# starting value 0.5)
pglmm_field_ar1 <- function(nodes, rho = NULL) {
  n <- length(nodes)
  steps <- diff(nodes)
  # (whole: steps in whole units of the times, for INLA's AR1)
  whole <- all(abs(steps - round(steps)) < 1e-8)
  # the unit of the parameter, the smallest step h: phi_i = rho_h^(step_i / h)
  unit <- if (length(steps)) min(steps) else 1
  steps <- steps / unit
  # (negative rho_h only over whole multiples of a step of 1)
  negative <- whole && abs(unit - 1) < 1e-8 && all(abs(steps - round(steps)) < 1e-8)
  if (negative) steps <- round(steps)
  if (!is.null(rho) && rho < 0 && !negative) {
    phyr_abort("A negative rho needs times whose smallest step is one unit and whose other steps are whole ",
               "numbers of units (rho^step is then defined); here the smallest step is ", format(unit), ".")
  }
  # The start: a correlation of 0.5 over the typical (median) step, and the
  # upper bound: exp(-1 / 1000) = 0.999 over the average step, or exp(-1 / 10)
  # over the whole span if that is larger. Both are not over the smallest step,
  # which can be much shorter than the others (dates, positions on a transect):
  # rho would stop far below its estimate. (At most 1e8 smallest steps, for the
  # accuracy of Q.)
  start.values <- upper <- atanh(0.5)
  if (length(steps)) {
    typical <- stats::median(steps)
    # (times in clusters: most of the steps are within them)
    if (mean(steps) > 3 * typical) typical <- mean(steps)
    start.values <- pglmm_ar1_atanh(log(0.5) / typical)
    upper <- pglmm_ar1_atanh(min(max(log(0.999) / mean(steps), -0.1 / sum(steps)), -1e-8))
    start.values <- min(start.values, upper - 1)
  }
  # (0-based entries of the upper triangle: the diagonal, then the first
  # superdiagonal)
  i <- c(seq_len(n) - 1L, seq_len(n - 1) - 1L)
  j <- c(seq_len(n) - 1L, seq_len(n - 1))
  # phi_i = rho^step_i and d (with d_1 = 1), and their derivatives over par
  parts <- function(par) {
    s <- pglmm_ar1_steps(par, steps, negative)
    list(phi = s$phi, dphi = s$dphi, d = c(1, s$d), dd = c(0, s$dd))
  }
  values <- function(par) {
    s <- parts(par)
    diag.Q <- 1 / s$d + c(s$phi^2 / s$d[-1], 0)
    c(diag.Q, -s$phi / s$d[-1])
  }
  field <- list(
    type = "ar1", n = n, i = as.integer(i), j = as.integer(j), nodes = nodes, whole = whole, unit = unit,
    negative = negative,
    values = values,
    dvalues = function(par) {
      s <- parts(par)
      d2 <- s$d[-1]
      dd2 <- s$dd[-1]
      d.diag <- -s$dd / s$d^2 + c((2 * s$phi * s$dphi * d2 - s$phi^2 * dd2) / d2^2, 0)
      d.off <- -(s$dphi * d2 - s$phi * dd2) / d2^2
      matrix(c(d.diag, d.off), ncol = 1)
    },
    par = c(atanh.rho = if (is.null(rho)) start.values else atanh(sign(rho) * abs(rho)^unit)),
    # (rho_h > 0 when it cannot be negative; just above zero, where the
    # derivative of rho_h^step for step < 1 is finite: rho_h there is no
    # autocorrelation, not a poorly estimated rho, see
    # pglmm_field_warn_bound())
    lower = c(atanh.rho = if (negative) atanh(-0.999) else atanh(1e-4)), upper = c(atanh.rho = upper),
    lower.is.null = !negative,
    fixed = !is.null(rho),
    # the parameter reported (rho, per unit of the times), and its profile
    # scale s = exp(k par)
    what = "rho", natural = function(par) pglmm_ar1_rho(tanh(par[[1]]), unit),
    unnatural = function(x) c(atanh.rho = if (x > 0) pglmm_ar1_atanh(unit * log(x)) else atanh(x)), k = 2
  )
  # (closed forms: no factorization)
  field$factor <- function(par) parts(par)
  field$logdet <- function(state) -sum(log(state$d))
  field$dlogdet <- function(par, state) -sum(state$dd / state$d)
  field$sample <- function(par, nsim) {
    s <- parts(par)
    out <- matrix(0, n, nsim)
    out[1, ] <- stats::rnorm(nsim)
    for (k in seq_len(n - 1)) out[k + 1, ] <- s$phi[k] * out[k, ] + sqrt(s$d[k + 1]) * stats::rnorm(nsim)
    out
  }
  pglmm_field_pattern(field)
}

# For par = atanh(rho_h) and steps in units of h: phi = rho_h^steps and
# d = 1 - phi^2, with their derivatives over par (dphi, dd). From log|rho_h|,
# which is accurate for rho_h very close to one (1 - tanh(par)^2 is not): log
# tanh(p) = log1p(-2 / (exp(2 p) + 1)), whose derivative is 2 / sinh(2 p).
# negative: rho_h can be negative (whole steps)
pglmm_ar1_steps <- function(par, steps, negative) {
  p <- par[[1]]
  if (abs(p) < 1e-10) p <- 1e-10 # (rho_h = 0)
  log.rho <- log1p(-2 / (exp(2 * abs(p)) + 1))
  phi <- exp(steps * log.rho)
  if (p < 0) phi <- if (negative) phi * (-1)^steps else -phi
  dphi <- phi * steps * 2 / sinh(2 * p)
  list(phi = phi, dphi = dphi, d = -expm1(2 * steps * log.rho), dd = -2 * phi * dphi)
}

# atanh(rho) from log(rho), accurate for rho very close to one
pglmm_ar1_atanh <- function(log.rho) 0.5 * (log1p(exp(log.rho)) - log(-expm1(log.rho)))

# An AR1 field (pglmm_field_ar1()) as the reduced field of a mesh
# (pglmm_field_reduced()), for the nested terms of data without all the
# combinations (pglmm_field_pruned()): its values are those of its nodes, with
# the covariance matrix C
pglmm_ar1_reduced <- function(field) {
  C.of <- function(par) {
    gaps <- abs(outer(field$nodes, field$nodes, "-")) / field$unit
    if (field$negative) gaps <- round(gaps)
    phi.steps <- pglmm_ar1_steps(par, gaps, field$negative)$phi
    dim(phi.steps) <- dim(gaps)
    phi.steps
  }
  out <- field[c("par", "lower", "upper", "fixed", "what", "natural", "unnatural", "k", "share", "unit", "lower.is.null",
                 "nodes", "negative", "n")]
  c(out[!vapply(out, is.null, TRUE)], list(
    type = "reduced", C.of = C.of, blocks = pglmm_ar1_blocks,
    new.cov = function(par, A.new) {
      cov.new <- as.matrix(Matrix::tcrossprod(C.of(par), A.new))
      list(cov = cov.new, var = as.vector(Matrix::colSums(Matrix::t(A.new) * cov.new)))
    },
    expand = function(par, U) U
  ))
}

# pglmm_dense_blocks() for an AR1 process: the values at the times of each set
# are an AR1 process with its own steps; the vectors have the elements of all
# the sets, one after the other (phi = 0 and d = 1 for the first of each)
pglmm_ar1_blocks <- function(reduced, sets) {
  sizes <- lengths(sets)
  end.at <- cumsum(sizes)
  start.at <- end.at - sizes
  n <- sum(sizes)
  set <- rep(seq_along(sets), sizes)
  first <- !duplicated(set)
  node.times <- reduced$nodes[unlist(sets)]
  steps <- c(0, diff(node.times)) / reduced$unit
  steps[first] <- 1
  if (reduced$negative) steps <- round(steps)
  # x: one value per element, after that of the previous one of the same set
  following <- function(x) c(x[-1], 0)
  pieces <- function(par) {
    s <- pglmm_ar1_steps(par, steps, reduced$negative)
    s$phi[first] <- s$dphi[first] <- s$dd[first] <- 0
    s$d[first] <- 1
    s
  }
  list(
    n = 2 * n,
    # (values: the diagonals, then the elements between each one and the
    # previous one)
    entries = function(s) {
      size <- sizes[s]
      if (!size) return(list(a = integer(0), b = integer(0), from = integer(0)))
      i <- seq_len(size)
      later <- i[-1]
      list(a = c(i, later - 1L, later), b = c(i, later, later - 1L), from = start.at[s] + c(i, n + later, n + later))
    },
    state = function(par) {
      z <- pieces(par)
      logdet <- numeric(length(sets))
      logdet[unique(set)] <- rowsum(log(z$d), set)[, 1]
      list(C = reduced$C.of(par), pieces = z, logdet = logdet)
    },
    values = function(state) {
      z <- state$pieces
      c(1 / z$d + following(z$phi^2 / z$d), -z$phi / z$d)
    },
    dvalues = function(par, state) {
      z <- state$pieces
      c(-z$dd / z$d^2 + following((2 * z$phi * z$dphi * z$d - z$phi^2 * z$dd) / z$d^2),
        -(z$dphi * z$d - z$phi * z$dd) / z$d^2)
    },
    dlogdet = function(par, state) {
      out <- numeric(length(sets))
      out[unique(set)] <- rowsum(state$pieces$dd / state$pieces$d, set)[, 1]
      out
    },
    P = function(state, s) {
      z <- state$pieces
      e <- start.at[s] + seq_len(sizes[s])
      P <- diag((1 / z$d + following(z$phi^2 / z$d))[e], sizes[s])
      later <- seq_len(sizes[s])[-1]
      P[cbind(later, later - 1L)] <- P[cbind(later - 1L, later)] <- (-z$phi / z$d)[e][-1]
      P
    }
  )
}

# rho per unit of the times from rho_h, the correlation over the unit h of
# the parameter of pglmm_field_ar1() (rho_h is negative only for h = 1)
pglmm_ar1_rho <- function(rho.h, unit) sign(rho.h) * abs(rho.h)^(1 / unit)

# The precision of an AR1 term of cov_ranef for the levels of a grouping
# variable, in the format of pglmm_mesh_tree_info(): the field over the
# nodes, and the rows A (one 1 per level, at the node of its time)
pglmm_ar1_tree_info <- function(spec, group.name, levels) {
  nodes <- pglmm_ar1_nodes(spec, levels, group.name)
  times <- pglmm_ar1_times(spec, levels, group.name)
  field <- pglmm_field_ar1(nodes, spec$rho)
  # (the temporal terms of the variable share one rho, see pglmm_field_index())
  if (isTRUE(spec$share_rho)) field$share <- group.name
  A <- Matrix::sparseMatrix(i = seq_along(levels), j = match(times[levels], nodes), x = 1,
                            dims = c(length(levels), length(nodes)), dimnames = list(levels, NULL))
  list(Q = pglmm_field_Q(field), logdetQ = field$logdet(field$factor(field$par)), field = field, A = A,
       tip.label = levels, node.label = paste0("t", format(nodes, trim = TRUE)), tip.var = rep(1, length(levels)),
       mean.diag = 1, tree = spec, is.field = TRUE)
}

# The rows of an AR1 term (term: in object$sparse$terms, or the information
# of a bayesian fit) for the levels of newdata, as pglmm_field_newdata_A():
# the node of the time of each level (the levels of the fit, and those of
# spec$times; known = FALSE for other levels and missing values)
pglmm_ar1_newdata_A <- function(object, term, newdata) {
  spec <- pglmm_field_spec(object, term$group)
  g <- term$group
  fit.levels <- unique(as.character(object$data[[g]]))
  fit.levels <- fit.levels[!is.na(fit.levels)]
  nodes <- pglmm_ar1_nodes(spec, fit.levels, g)
  times <- if (is.null(spec$times)) pglmm_ar1_times(spec, fit.levels, g) else spec$times
  lev <- as.character(newdata[[g]])
  node <- match(times[lev], nodes)
  known <- !is.na(node)
  A <- Matrix::sparseMatrix(i = which(known), j = node[known], x = 1, dims = c(length(lev), length(nodes)))
  list(A = A, known = known)
}
