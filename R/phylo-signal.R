#' Phylogenetic signal with known measurement error
#'
#' Estimates Pagel's lambda or Blomberg's K for a continuous trait, optionally
#' accounting for known standard errors of the species means (Ives et al. 2007).
#' It fits the same models as \code{phytools::phylosig()} with \code{se}, but
#' evaluates the likelihood in time linear in the number of species with the
#' three-point algorithm (Ho & Ane 2014) instead of inverting the full
#' phylogenetic covariance matrix, so it scales to trees with many thousands of
#' tips.
#'
#' @param x Trait values: a column of \code{data} (see below), or a numeric
#'   vector named by species (names matching \code{phy$tip.label}), or an
#'   unnamed one with the species given in \code{species}. Species with
#'   \code{NA} are dropped with a warning, and tips without data are pruned from
#'   the tree.
#' @param phy A phylogeny of class "phylo" with branch lengths.
#' @param se Optional standard errors of \code{x}, given the same way as
#'   \code{x}: a column of \code{data}, a vector named by species, or an unnamed
#'   vector in the same order as \code{x}. \code{NULL} (default) means no
#'   measurement error.
#' @param data An optional data frame (or tibble) with one row per species.
#'   \code{x}, \code{se} and \code{species} are then looked up in its columns,
#'   as in \code{subset()} or \code{lm()}: a bare column name
#'   (\code{x = log_mass}), a string (\code{x = "log_mass"}), or an expression
#'   (\code{x = log(mass)}).
#' @param species The species of each value of \code{x}: a column of
#'   \code{data}, or a vector as long as \code{x}. If \code{NULL} (default),
#'   the row names of \code{data} are used when it has them (a tibble never has
#'   row names, and neither does a data frame read from a file without
#'   \code{row.names}), otherwise the names of \code{x}.
#' @param method "lambda" (default) or "K".
#' @param test Logical. For lambda, a likelihood-ratio test against lambda = 0;
#'   for K, a randomization test that shuffles the trait values (together with
#'   their standard errors) across the tips.
#' @param nsim Number of randomizations for the K test.
#' @details
#' With measurement error, the covariance of the trait is
#' \deqn{V = \sigma^2 C(\lambda) + diag(se^2),}
#' where \eqn{C(\lambda)} is the phylogenetic covariance with off-diagonal
#' elements multiplied by \eqn{\lambda}. For lambda, \eqn{\sigma^2} and
#' \eqn{\lambda} are estimated by maximum likelihood with the mean profiled out
#' by GLS; \eqn{\lambda} is searched on \[0, maximum lambda\], first on a
#' grid and then refined, so results do not depend on random starting values.
#' For an ultrametric tree, the maximum is the largest value that keeps the
#' covariance valid: the height of the tree divided by the depth of its deepest
#' internal node (slightly above 1 for most trees, 1 for a star phylogeny); for a
#' tree that is not ultrametric, it is 1 (as in \code{phytools::phylosig()}).
#'
#' With \code{se}, the likelihood can have several local maxima in \eqn{\sigma^2};
#' the highest one is used. \eqn{\sigma^2} is zero when the measurement errors
#' explain all the variation: \eqn{\lambda} then has no effect on the likelihood,
#' and is given as zero. If only one species has a standard error of zero (or if several do,
#' with the same trait value), the likelihood increases without limit as \eqn{\sigma^2}
#' goes to zero, and has no maximum: a warning says so, the estimates are those of the
#' highest local maximum, and the test of lambda is not done (\code{logL0}, \code{LR} and
#' \code{P} are \code{NA}).
#'
#' There is no maximum either when the closest species of an ultrametric tree (those of its deepest nodes) have
#' the same value, without a standard error (species of these nodes with a standard error do not matter): the likelihood increases without limit as \eqn{\lambda} goes to
#' its largest value. A warning says so, the estimates are those of the highest local maximum below it (if there is
#' none, of a lambda close to the largest one), and lambda is not tested.
#'
#' The P-value for lambda is that of a chi-square distribution with one degree of
#' freedom, as in \code{phytools::phylosig()}. As lambda = 0 is at the limit of
#' its range, it is conservative (about twice that of the mixture of
#' distributions with 0 and 1 degrees of freedom).
#'
#' For K, \eqn{\sigma^2} of \eqn{V = \sigma^2 C + diag(se^2)} is estimated by
#' maximum likelihood, multiplied by \eqn{n/(n-1)}, and K is computed from
#' \eqn{V} as in Blomberg et al. (2003), following \code{phytools::phylosig()}.
#' Without \code{se}, \eqn{\sigma^2} cancels and K is the usual Blomberg's K.
#' The P-value is \eqn{(1 + \#\{K_{sim} \ge K\}) / (nsim + 1)}, with values equal up
#' to rounding errors counted as ties (for a star phylogeny, all of them: P = 1).
#' @return An object of class "phylo_signal": a list with, for lambda,
#'   \code{lambda}, \code{sig2}, \code{logL}, and with \code{test = TRUE}
#'   \code{logL0} (lambda = 0), \code{LR} and \code{P}; for K, \code{K},
#'   \code{sig2}, \code{logL} (at the maximum-likelihood \eqn{\sigma^2}, before
#'   the \eqn{n/(n-1)} correction; both \code{NA} without \code{se}), and with
#'   \code{test = TRUE} \code{P} and \code{sim_K}. Also \code{method} and
#'   \code{n}.
#' @references
#' Blomberg S.P., Garland T. & Ives A.R. 2003. Testing for phylogenetic signal
#' in comparative data: behavioral traits are more labile. Evolution 57, 717-745.
#'
#' Ives A.R., Midford P.E. & Garland T. 2007. Within-species variation and
#' measurement error in phylogenetic comparative methods. Systematic Biology
#' 56, 252-270.
#'
#' Ho L.S.T. & Ane C. 2014. A linear-time algorithm for Gaussian and
#' non-Gaussian trait evolution models. Systematic Biology 63, 397-408.
#'
#' Revell L.J. 2012. phytools: an R package for phylogenetic comparative
#' biology (and other things). Methods in Ecology and Evolution 3, 217-223.
#' @export
#' @examples
#' set.seed(1)
#' phy <- ape::rcoal(200)
#' dat <- data.frame(sp = phy$tip.label,
#'                   se = runif(200, 0.1, 0.3))
#' dat$mass <- as.vector(t(chol(ape::vcv(phy))) %*% rnorm(200)) + rnorm(200, 0, dat$se)
#'
#' # a column of species names (also for tibbles)
#' phylo_signal(mass, phy, se = se, data = dat, species = sp)
#' phylo_signal(mass, phy, se = se, data = dat, species = sp, method = "K", nsim = 199)
#'
#' # species as row names
#' rownames(dat) <- dat$sp
#' phylo_signal(mass, phy, se = se, data = dat, test = FALSE)
#'
#' # named vectors
#' x <- setNames(dat$mass, dat$sp)
#' s <- setNames(dat$se, dat$sp)
#' phylo_signal(x, phy, se = s, test = FALSE)
phylo_signal <- function(x, phy, se = NULL, data = NULL, species = NULL,
                         method = c("lambda", "K"), test = TRUE, nsim = 1000) {
  method <- match.arg(method)
  if (!inherits(phy, "phylo")) phyr_abort("phy should be an object of class \"phylo\".")
  if (method == "K" && test && (!is_whole_number(nsim) || nsim < 1))
    phyr_abort("`nsim` must be a positive whole number of randomizations.")
  env <- parent.frame()
  x <- ps_get(substitute(x), data, env, "x")
  se <- ps_get(substitute(se), data, env, "se")
  species <- ps_get(substitute(species), data, env, "species")
  v <- ps_name(x, se, species, data, phy)
  pr <- ps_prepare(v$x, phy, v$se)
  out <- if (method == "lambda") ps_lambda(pr, test) else ps_K(pr, test, nsim)
  if (pr$unbounded) ps_warn_unbounded(pr$tips[pr$se2 == 0])
  out$method <- method
  out$n <- pr$n
  class(out) <- "phylo_signal"
  out
}

# Evaluate an argument of phylo_signal(): without data, as usual; with data, in
# its columns (then the calling environment), and a single string is taken as a
# column name. A value computed from columns of data is in the order of its
# rows: its names (e.g. of a tibble column) are dropped, so that ps_name()
# matches by names only vectors from outside data.
ps_get <- function(expr, data, env, what) {
  if (is.null(data)) return(eval(expr, env))
  if (is.null(expr)) return(NULL)
  if (!is.data.frame(data)) phyr_abort("data should be a data frame.")
  v <- eval(expr, data, env)
  if (is.null(v)) return(NULL)
  in_data <- any(ps_vars(expr) %in% names(data))
  if (is.character(v) && length(v) == 1 && nrow(data) != 1) {
    if (!v %in% names(data)) phyr_abort("column \"", v, "\" (", what, ") not found in data.")
    v <- data[[v]]
    in_data <- TRUE
  }
  if (length(v) != nrow(data)) {
    phyr_abort(what, " should be a column of data (or have one value per row of data).")
  }
  if (in_data) names(v) <- NULL
  v
}

# The variables of an expression, as all.vars() but without the names after
# `$` or `@` and the package and function of `::` (in dat$se, only dat).
ps_vars <- function(expr) {
  if (is.symbol(expr)) return(as.character(expr))
  if (!is.call(expr)) return(character(0))
  fn <- expr[[1]]
  call.args <- as.list(expr)[-1]
  if (identical(fn, as.name("$")) || identical(fn, as.name("@"))) call.args <- call.args[1]
  if (identical(fn, as.name("::")) || identical(fn, as.name(":::"))) return(character(0))
  unique(c(if (is.call(fn)) ps_vars(fn), unlist(lapply(call.args, ps_vars))))
}

# Name x (and an unnamed se) by species: from `species`, else the row names of
# data, else x's own names. With data, a named vector (not a column of data)
# is matched to the species by its names.
ps_name <- function(x, se, species, data, phy) {
  if (is.data.frame(x)) phyr_abort("x should be a vector; give the data frame as data and the column as x.")
  if (!is.numeric(x)) phyr_abort("x should be numeric.")
  sp <- NULL
  from <- NULL
  if (!is.null(species)) {
    if (length(species) != length(x)) phyr_abort("species should have one value per value of x.")
    sp <- as.character(species)
    from <- "species"
  } else if (!is.null(data)) {
    if (.row_names_info(data) <= 0) {
      phyr_abort("data has no row names to use as species; give the column of species names",
                 " with `species =`.")
    }
    sp <- rownames(data)
    from <- "row names"
  }
  if (!is.null(sp)) {
    if (anyNA(sp)) phyr_abort("species names have NA values.")
    if (from == "row names" && !any(sp %in% phy$tip.label)) {
      phyr_abort("none of the row names of data are in phy$tip.label; if the species are",
                 " in a column, give it with `species =`.", ps_label_hint(sp, phy$tip.label))
    }
    if (!is.null(data) && !is.null(names(x))) {
      x <- ps_match_names(x, sp, "x")
    } else {
      x <- stats::setNames(as.vector(x), sp)
    }
    # a column of data, or a vector in the order of x
    if (!is.null(se)) {
      if (is.null(names(se))) {
        se <- stats::setNames(as.vector(se), sp)
      } else if (!is.null(data)) {
        se <- ps_match_names(se, sp, "se")
      }
    }
  }
  list(x = x, se = se)
}

# A named vector v (with one value per row of data) in the order of the
# species sp, by its names.
ps_match_names <- function(v, sp, what) {
  nm <- names(v)
  miss <- setdiff(sp, nm)
  if (length(miss) || anyDuplicated(nm)) {
    phyr_abort(what, " is a named vector whose names are not the species of data",
               if (length(miss)) paste0(" (missing: ", ps_some(miss), ")"),
               ". Give it as a column of data, unnamed in the order of the rows of data,",
               " or named by species.")
  }
  stats::setNames(as.vector(v[sp]), sp)
}

# "a, b, c, d, e, ..." for messages
ps_some <- function(v, k = 5) {
  paste0(paste(utils::head(v, k), collapse = ", "), if (length(v) > k) ", ...")
}

# If names would match the tip labels up to spaces/underscores, case or
# surrounding white space, say so (with an example).
ps_label_hint <- function(nm, tips) {
  # (spaces and underscores dropped: also "sp 1" vs "sp1")
  normalize.name <- function(v) tolower(gsub("[[:space:]_]+", "", v))
  i <- match(normalize.name(nm), normalize.name(tips))
  if (all(is.na(i))) return("")
  j <- which(!is.na(i))[1]
  paste0("\n", sum(!is.na(i)), " of them differ from a tip label only in spaces vs underscores,",
         " capitalization or white space (e.g. \"", nm[j], "\" vs \"", tips[i[j]], "\").")
}

# Match data to tree and set up the pieces the three-point pass needs.
ps_prepare <- function(x, phy, se) {
  if (is.null(phy$edge.length)) phyr_abort("phy needs branch lengths.")
  check_brlen(phy)
  if (!is.numeric(x) || is.null(names(x))) {
    phyr_abort("x should be a column of data, or a numeric vector named by species",
               " (or with the species given in `species`).")
  }
  if (!is.null(se)) {
    if (!is.numeric(se)) phyr_abort("se should be numeric.")
    if (is.null(names(se))) {
      if (length(se) != length(x)) phyr_abort("an unnamed se should have the same length as x.")
      names(se) <- names(x)
    }
    if (!all(names(x) %in% names(se))) phyr_abort("se is missing values for some species in x.")
    dup <- unique(names(se)[duplicated(names(se)) & names(se) %in% names(x)])
    if (length(dup)) phyr_abort("se has more than one value for some species: ", ps_some(dup), ".")
    se <- se[names(x)]
    if (any(is.na(se) & !is.na(x))) phyr_abort("se has NA values.")
    if (any(se < 0, na.rm = TRUE)) phyr_abort("se should be non-negative.")
    if (any(is.infinite(se))) {
      phyr_abort("se has infinite values: ", ps_some(names(se)[is.infinite(se)]))
    }
  }
  if (anyNA(x)) {
    phyr_warn(sum(is.na(x)), " species with NA in x were dropped.")
    x <- x[!is.na(x)]
  }
  if (any(is.infinite(x))) {
    phyr_abort("x has infinite values: ", ps_some(names(x)[is.infinite(x)]))
  }
  if (anyDuplicated(phy$tip.label)) {
    dup <- unique(phy$tip.label[duplicated(phy$tip.label)])
    phyr_abort("phy has duplicated tip labels: ", ps_some(dup))
  }
  miss <- setdiff(names(x), phy$tip.label)
  if (length(miss)) {
    phyr_abort(length(miss), " of ", length(x), " species are not in phy$tip.label: ", ps_some(miss),
               ps_label_hint(miss, phy$tip.label))
  }
  if (anyDuplicated(names(x))) {
    dup <- unique(names(x)[duplicated(names(x))])
    phyr_abort("species with more than one value: ", ps_some(dup),
               ". phylo_signal() needs one value per species: summarize repeated measures",
               " (e.g. the mean, with its standard error as se), or use pglmm().")
  }
  to.drop <- setdiff(phy$tip.label, names(x))
  if (length(to.drop)) {
    phyr_inform(length(to.drop), " tips without data were dropped from phy.")
    phy <- ape::drop.tip(phy, to.drop)
  }
  n <- length(phy$tip.label)
  if (n < 3) phyr_abort("at least 3 species are needed.")
  # (constant up to rounding errors, whose signal was reported)
  if (diff(range(x)) <= ps_same * max(abs(x))) {
    phyr_abort("x has the same value (", signif(x[[1]], 6), ") for all species, so it has no variation to measure ",
               "the phylogenetic signal of.")
  }
  phy <- ape::reorder.phylo(phy, "postorder")

  dep <- ape::node.depth.edgelength(phy)
  h <- dep[1:n] # root-to-tip heights, diag(vcv(phy))
  max_inner <- max(dep[(n + 1):(n + phy$Nnode)])
  # largest lambda: for ultrametric trees, the one keeping
  # lambda * C + (1 - lambda) * diag(h) a covariance, max(C) / max(off-diagonal
  # C); 1 otherwise (as phytools::maxLambda()): above 1, the variance of the
  # branch of a tip, lambda * t + (1 - lambda) * h, can be negative for tips
  # whose height is less than that of other tips, which the three-point
  # algorithm cannot use
  ultrametric <- diff(range(h)) <= 1e-8 * max(h)
  max_lambda <- if (ultrametric && max_inner > 0) max(h) / max_inner else 1

  # (centred: lambda, K, sig2 and the likelihood do not depend on the origin of x,
  # but the quadratic forms of values far from zero cancel)
  y <- unname(x[phy$tip.label])
  y <- y - mean(y)
  se2 <- if (is.null(se)) rep(0, n) else unname(se[phy$tip.label])^2
  list(
    parent = phy$edge[, 1], child = phy$edge[, 2], len = phy$edge.length,
    n = n, nnode = phy$Nnode, y = y, se2 = se2, h = h,
    has_se = any(se2 > 0),
    unbounded = ps_unbounded(y, se2, max(abs(x))),
    max_lambda = max_lambda, tips = phy$tip.label,
    tied = ultrametric && max_inner > 0 && ps_tied(phy, dep, max_inner, y, se2)
  )
}

# Whether the likelihood increases without limit as lambda goes to its largest value: the
# covariance matrix is then singular, with zero variance for the contrasts of the closest
# species without measurement error, those below the same deepest node. This is so when the species of
# each of these nodes have the same value (and at least one has two or more); otherwise, the likelihood
# goes to zero. Species with a measurement error do not matter: their variances do not go to zero.
ps_tied <- function(phy, dep, max_inner, y, se2) {
  n <- length(phy$tip.label)
  is.deepest <- c(rep(FALSE, n), dep[-(1:n)] >= max_inner * (1 - 1e-12))
  parent <- integer(length(dep))
  parent[phy$edge[, 2]] <- phy$edge[, 1]
  # (deepest nodes joined by branches of length zero: the same one)
  group <- parent[seq_len(n)]
  repeat {
    up <- parent[group]
    higher <- up > 0 & is.deepest[group] & is.deepest[pmax(up, 1)]
    if (!any(higher)) break
    group[higher] <- up[higher]
  }
  exact <- is.deepest[group] & se2 == 0
  values <- split(y[exact], group[exact])
  any(lengths(values) > 1) && all(vapply(values, function(v) all(v == v[1]), TRUE))
}

# Values whose relative difference is at most this are the same, up to the rounding
# errors of their calculation
ps_same <- 64 * .Machine$double.eps

# Whether the likelihood of V = sig2 V1 + diag(se2) increases without limit as
# sig2 goes to zero: the mean can then be the value of the species without
# measurement error, if they have the same one (or there is only one), with residuals
# of zero and variances that go to zero.
ps_unbounded <- function(y, se2, size) {
  exact <- se2 == 0
  any(exact) && !all(exact) && diff(range(y[exact])) <= ps_same * size
}

ps_warn_unbounded <- function(exact) {
  phyr_warn("The likelihood has no maximum: ",
            if (length(exact) > 1) "the species without measurement error (se = 0: " else "only one species has no measurement error (se = 0: ",
            ps_some(exact), ")", if (length(exact) > 1) " have the same value", ", and the likelihood increases without ",
            "limit as sig2 goes to zero. The estimates are those of a local maximum, and lambda is not tested. ",
            "If the standard errors of zero are unknown ones (e.g. of species with one measurement), give ",
            "estimates of them.")
}

ps_no_maximum <- function() {
  phyr_abort("The likelihood has no maximum, not even a local one, with these standard errors (se): give ",
             "standard errors larger than zero for all species.")
}

# c(log|V|, 1'V^-1 1, the GLS mean a = 1'V^-1 y / 1'V^-1 1, and the residual sum of
# squares (y - a)'V^-1 (y - a)) for V = s * C + diag(d).
ps_tp <- function(pr, s, d, y = pr$y) {
  .three_point(pr$parent, pr$child, pr$len * s, d, y, pr$n, pr$nnode)
}

ps_loglik <- function(tp, n) {
  if (anyNA(tp)) return(-Inf)
  -0.5 * (tp[4] + tp[1] + n * log(2 * pi))
}

# Maximize over log(sig2) for a covariance sig2 * V1 + diag(se2), where
# V1 = s1 * C + diag(d1) does not depend on sig2. Returns c(logL, sig2).
ps_profile_sig2 <- function(pr, s1, d1) {
  n <- pr$n
  if (!pr$has_se) {
    # sig2 has a closed form: quad(V1) / n
    tp <- ps_tp(pr, s1, d1)
    if (anyNA(tp)) return(c(-Inf, NA))
    sig2 <- tp[4] / n
    if (!(sig2 > 0)) return(c(-Inf, NA))
    return(c(-0.5 * (n + n * log(sig2) + tp[1] + n * log(2 * pi)), sig2))
  }
  nll <- function(log.values) {
    sig2 <- exp(log.values)
    ll <- ps_loglik(ps_tp(pr, sig2 * s1, sig2 * d1 + pr$se2), n)
    if (is.finite(ll)) -ll else .Machine$double.xmax
  }
  # The likelihood can have several local maxima in sig2 when the measurement
  # errors differ among species (some explained by the errors alone, others not):
  # it is computed on a grid of log(sig2) with steps of about 1 (it changes
  # smoothly at this scale, as sig2 h / (sig2 h + se2)), each local maximum of the
  # grid is refined, and the best is kept. The grid covers three scales:
  # var(y) / mean(h), the GLS sig2 of V1 without measurement error (phytools' upper
  # end, usually above the estimate), and the smallest measurement error
  # relative to the height, well below which sig2 has no effect. When V1 is
  # singular or nearly so (lambda at its maximum) its GLS sig2 is missing or
  # huge, which only widens the grid. If the maximum is at the upper end, the
  # grid is extended.
  ref <- log(max(stats::var(pr$y) / mean(pr$h), .Machine$double.eps))
  tp0 <- ps_tp(pr, s1, d1)
  gls <- if (anyNA(tp0)) NA else tp0[4] / n
  ref_gls <- if (is.finite(gls) && gls > 0) log(gls) else ref
  positive <- pr$se2 > 0
  ref_se <- log(min(pr$se2[positive]) / max(pr$h))
  low <- min(ref, ref_gls)
  log.values <- seq(max(min(low, ref_se) - 7, low - 25), max(ref, ref_gls) + 2, by = 1)
  value <- vapply(log.values, nll, 0)
  k <- length(log.values)
  while (which.min(value) == k && k < 150) {
    log.values <- c(log.values, log.values[k] + 1)
    value <- c(value, nll(log.values[k + 1]))
    k <- k + 1
  }
  inner <- which(value[-c(1, k)] <= value[-c(k - 1, k)] & value[-c(1, k)] <= value[-(1:2)]) + 1
  best <- c(-Inf, NA)
  for (i in inner) {
    if (value[i] == .Machine$double.xmax) next
    fit <- stats::optimise(nll, interval = log.values[c(i - 1, i + 1)], tol = 1e-10)
    if (-fit$objective > best[1]) best <- c(-fit$objective, exp(fit$minimum))
  }
  if (all(positive)) {
    # sig2 = 0: measurement error explains all the variation
    ll0 <- ps_loglik(ps_tp(pr, 0, pr$se2), n)
    if (ll0 >= best[1]) best <- c(ll0, 0)
  } else if (best[1] == -Inf && !pr$unbounded) {
    # (with species without measurement error, the covariance is singular
    # for sig2 = 0: the ends of the grid are used only if there is no maximum
    # inside; when the likelihood increases without limit towards sig2 = 0
    # (ps_unbounded()), they are not an estimate)
    i <- which.min(value)
    if (value[i] < .Machine$double.xmax) best <- c(-value[i], exp(log.values[i]))
  }
  best
}

ps_lambda <- function(pr, test) {
  h <- pr$h
  # V = sig2 * [lambda * C + (1 - lambda) * diag(h)] + diag(se2)
  prof <- function(lambda) ps_profile_sig2(pr, s1 = lambda, d1 = (1 - lambda) * h)
  # the grid includes the maximum lambda itself, where the estimate often lands
  # when signal is strong; if V is singular there, the likelihood is -Inf
  # (without a maximum there, see ps_tied(): only the maxima below it)
  top <- if (pr$tied) pr$max_lambda * (1 - 1e-6) else pr$max_lambda
  grid.values <- seq(0, top, length.out = 21)
  grid.ll <- vapply(grid.values, function(l) prof(l)[1], numeric(1))
  if (all(grid.ll == -Inf)) {
    if (pr$unbounded) ps_no_maximum()
    # the covariance is singular for every lambda: tips at the root (their
    # variance is their height for any lambda) without measurement error
    zero <- pr$tips[pr$h <= 0 & pr$se2 == 0]
    phyr_abort("lambda cannot be estimated: the covariance matrix is singular for every lambda",
               if (length(zero)) paste0(" (tips at distance zero from the root, with zero variance: ",
                                        ps_some(zero), "). Give their standard errors (se), or",
                                        " fix the branch lengths") else "", ".")
  }
  # (a large finite value where V is not a covariance, instead of Inf, which
  # optimise() warns about)
  minimize <- function(f, interval, tol) {
    stats::optimise(function(z) {
      ll <- f(z)
      if (is.finite(ll)) -ll else .Machine$double.xmax
    }, interval = interval, tol = tol)
  }
  # each local maximum of the grid is refined, and the best is kept (not if
  # equal: with sig2 = 0, the likelihood does not depend on lambda, and the first value
  # of the grid, 0, is kept)
  k <- length(grid.values)
  best.value <- max(grid.ll)
  lambda <- grid.values[which.max(grid.ll)]
  peaks <- which(is.finite(grid.ll) & grid.ll >= c(-Inf, grid.ll[-k]) & grid.ll >= c(grid.ll[-1], -Inf))
  # (a flat likelihood is one peak)
  if (length(peaks) > 1) peaks <- peaks[c(TRUE, diff(peaks) > 1 | diff(grid.ll[peaks]) != 0)]
  if (pr$tied) {
    # (no maximum: the estimates are those of a local one, if any, and lambda is not tested, as with ps_unbounded())
    peaks <- setdiff(peaks, k)
    if (length(peaks)) {
      best.value <- max(grid.ll[peaks])
      lambda <- grid.values[peaks[which.max(grid.ll[peaks])]]
    }
    phyr_warn("The likelihood has no maximum: it increases without limit as lambda goes to its largest value, ",
              signif(pr$max_lambda, 6), ", because the closest species have the same value, without ",
              "measurement error. The estimates are those of a ", if (length(peaks)) "local maximum" else "lambda close to it",
              ", and lambda is not tested. Give the standard errors of these values (se), if they are known.")
  }
  for (i in peaks) {
    fit <- minimize(function(l) prof(l)[1], grid.values[c(max(i - 1, 1), min(i + 1, k))], 1e-10)
    if (pr$tied && fit$minimum > top * (1 - 1e-6)) next
    if (-fit$objective > best.value) {
      best.value <- -fit$objective
      lambda <- fit$minimum
    }
  }
  # The likelihood can have another, very narrow maximum next to the largest lambda, for
  # strong signal, or when the closest species have almost the same value: closer than
  # optimise() can resolve (about 1.5e-8, whatever its tol), and not seen on the grid. The
  # log of the distance to the largest lambda is searched, on a grid with steps of 1 whose
  # local maxima are refined.
  # With measurement errors for all species, the likelihood does not change any more at
  # distances whose variance is far below the errors.
  closest <- if (all(pr$se2 > 0)) max(1e-13, 1e-5 * min(pr$se2) / stats::var(pr$y)) else 1e-13
  distance <- seq(log(grid.values[k] - grid.values[k - 1]), min(log(closest * grid.values[k]), log(grid.values[k] - grid.values[k - 1]) - 3), by = -1)
  prof_distance <- function(d) prof(pr$max_lambda - exp(d))[1]
  value <- if (pr$tied) numeric(0) else vapply(distance, prof_distance, 0)
  k <- length(distance)
  mid <- if (pr$tied) numeric(0) else value[-c(1, k)]
  local.maximum <- if (!pr$tied) is.finite(mid) & mid >= value[-c(k - 1, k)] & mid >= value[-(1:2)]
  for (j in which(local.maximum %in% TRUE) + 1) {
    # (steps of 1 are small for these maxima: those far below the best one are left out)
    if (value[j] < best.value - 2) next
    fit <- minimize(prof_distance, distance[c(j + 1, j - 1)], 1e-6)
    # (not for differences of the size of rounding errors)
    if (-fit$objective > best.value + 1e-8) {
      best.value <- -fit$objective
      lambda <- pr$max_lambda - exp(fit$minimum)
    }
  }
  best <- prof(lambda)
  out <- list(lambda = lambda, sig2 = best[2], logL = best[1])
  if (test) {
    out$logL0 <- grid.ll[1]
    if (pr$unbounded || pr$tied) out$logL0 <- NA_real_
    out$LR <- max(2 * (out$logL - out$logL0), 0)
    out$P <- stats::pchisq(out$LR, df = 1, lower.tail = FALSE)
  }
  out
}

ps_K <- function(pr, test, nsim) {
  n <- pr$n
  sum_h <- sum(pr$h)
  K_one <- function(y, se2) {
    p <- pr
    p$y <- y
    p$se2 <- se2
    if (pr$has_se) {
      ml <- ps_profile_sig2(p, s1 = 1, d1 = rep(0, n))
      if (pr$unbounded && ml[1] == -Inf) return(c(K = NA_real_, sig2 = NA_real_, logL = NA_real_))
      sig2 <- ml[2] * n / (n - 1)
      logL <- ml[1]
    } else {
      sig2 <- 1 # cancels out of K
      logL <- NA_real_
    }
    tp <- ps_tp(p, sig2, se2, y)
    if (anyNA(tp)) {
      zero <- pr$tips[pr$h <= 0 & pr$se2 == 0]
      phyr_abort("K cannot be computed: the phylogenetic covariance matrix is singular (",
                 if (length(zero)) paste0("tips at distance zero from the root: ", ps_some(zero))
                 else "tips at distance zero from each other, e.g. identical species",
                 "). Give their standard errors (se), or use method = \"lambda\".")
    }
    trV <- sig2 * sum_h + sum(se2)
    K <- (sum((y - tp[3])^2) / tp[4]) / ((trV - n / tp[2]) / (n - 1))
    c(K = K, sig2 = if (pr$has_se) sig2 else NA_real_, logL = logL)
  }
  obs <- K_one(pr$y, pr$se2)
  if (is.na(obs[["K"]])) ps_no_maximum()
  out <- list(K = unname(obs["K"]), sig2 = unname(obs["sig2"]), logL = unname(obs["logL"]))
  if (test) {
    sim_K <- if (!pr$has_se) {
      # (in batches of at most about 1e6 values)
      batches <- split(seq_len(nsim), (seq_len(nsim) - 1) %/% max(1, 1e6 %/% n))
      unlist(lapply(batches, function(b) {
        orders <- vapply(b, function(i) sample.int(n), integer(n))
        .k_permutations(pr$parent, pr$child, pr$len, pr$y, pr$nnode, sum_h, orders)
      }), use.names = FALSE)
    } else {
      vapply(seq_len(nsim), function(i) {
        o <- sample.int(n)
        K_one(pr$y[o], pr$se2[o])[["K"]]
      }, numeric(1))
    }
    if (pr$unbounded) {
      # (randomizations without a local maximum have no K)
      if (anyNA(sim_K)) phyr_warn(sum(is.na(sim_K)), " of the ", nsim, " randomizations have no local maximum of the ",
                                  "likelihood; they are left out of the test.")
      sim_K <- sim_K[!is.na(sim_K)]
      nsim <- length(sim_K)
    }
    if (!all(is.finite(sim_K))) phyr_abort("internal error: K of some of the randomizations is not finite.")
    # (equal up to rounding errors: a tie, e.g. all of them for a star
    # phylogeny, or permutations of the tips of a polytomy)
    out$P <- (1 + sum(sim_K >= out$K * (1 - 1e-8))) / (nsim + 1)
    out$sim_K <- sim_K
  }
  out
}

#' @export
print.phylo_signal <- function(x, digits = max(3, getOption("digits") - 3), ...) {
  print.line <- function(label, value) cat(formatC(label, width = -16), ": ", value, "\n", sep = "")
  f <- function(v) format(v, digits = digits)
  fp <- function(p) {
    p <- format.pval(p, digits = digits)
    if (startsWith(p, "<")) p else paste("=", p)
  }
  cat("Phylogenetic signal (", x$n, " species)\n\n", sep = "")
  if (x$method == "lambda") {
    print.line("lambda", f(x$lambda))
    print.line("sig2", f(x$sig2))
    print.line("logLik", f(x$logL))
    if (!is.null(x$LR) && is.na(x$LR)) {
      print.line("LR (lambda = 0)", "not tested (the likelihood has no maximum)")
    } else if (!is.null(x$LR)) {
      print.line("LR (lambda = 0)", paste0(f(x$LR), ", P ", fp(x$P)))
    }
  } else {
    print.line("K", f(x$K))
    if (!is.na(x$sig2)) {
      print.line("sig2", f(x$sig2))
      print.line("logLik", f(x$logL))
    }
    if (!is.null(x$P)) {
      print.line("P", paste0(sub("^= ", "", fp(x$P)), " (", length(x$sim_K), " randomizations)"))
    }
  }
  invisible(x)
}

#' Tidy and glance methods for phylogenetic signal
#'
#' Methods of the generics `tidy()` and `glance()` (package generics, used by
#' broom) for the results of [phylo_signal()], to get them as one-row data
#' frames. The columns are the same for lambda and K, with or without test, so
#' the results of several traits (or of both methods) can be combined with
#' `rbind()` or `dplyr::bind_rows()`.
#'
#' `tidy()` gives `term` (`"lambda"` or `"K"`), `estimate`, `statistic` (the
#' likelihood ratio of the test of lambda = 0; `NA` for K, whose test has no
#' statistic other than K itself), `p.value` and `method` (the test). Without
#' test (`test = FALSE`), `statistic`, `p.value` and `method` are `NA`.
#'
#' `glance()` gives `nobs` (the number of species), `sig2`, `logLik`,
#' `logLik0` (the log-likelihood at lambda = 0, for lambda with test) and
#' `nsim` (the number of randomizations, for K with test); `NA` where they do
#' not apply. For K, `sig2` and `logLik` are `NA` without standard errors (see
#' [phylo_signal()]).
#'
#' `nobs()` gives the number of species too.
#'
#' @param x An object of class "phylo_signal", from [phylo_signal()].
#' @param ... Ignored.
#' @return A data frame with one row (`nobs()`: a number).
#' @examples
#' set.seed(1)
#' phy <- ape::rcoal(100)
#' dat <- data.frame(sp = phy$tip.label, se = runif(100, 0.1, 0.3))
#' dat$mass <- as.vector(t(chol(ape::vcv(phy))) %*% rnorm(100)) + rnorm(100, 0, dat$se)
#' dat$len <- rnorm(100)
#'
#' fit <- phylo_signal(mass, phy, se = se, data = dat, species = sp)
#' tidy(fit)
#' glance(fit)
#'
#' # several traits in one data frame
#' do.call(rbind, lapply(c("mass", "len"), function(v) {
#'   cbind(trait = v, tidy(phylo_signal(v, phy, data = dat, species = sp)))
#' }))
#' @method tidy phylo_signal
#' @export
tidy.phylo_signal <- function(x, ...) {
  has_test <- !is.null(x$P)
  method <- if (!has_test) {
    NA_character_
  } else if (x$method == "lambda") {
    "Likelihood-ratio test (lambda = 0)"
  } else {
    "Randomization test"
  }
  data.frame(
    term = x$method,
    estimate = x[[x$method]],
    statistic = if (x$method == "lambda" && has_test) x$LR else NA_real_,
    p.value = if (has_test) x$P else NA_real_,
    method = method,
    stringsAsFactors = FALSE
  )
}

#' @rdname tidy.phylo_signal
#' @method glance phylo_signal
#' @export
glance.phylo_signal <- function(x, ...) {
  data.frame(
    nobs = x$n,
    sig2 = x$sig2,
    logLik = x$logL,
    logLik0 = if (is.null(x$logL0)) NA_real_ else x$logL0,
    nsim = if (is.null(x$sim_K)) NA_integer_ else length(x$sim_K)
  )
}

#' @rdname tidy.phylo_signal
#' @param object An object of class "phylo_signal".
#' @method nobs phylo_signal
#' @export
nobs.phylo_signal <- function(object, ...) object$n
