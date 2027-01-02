# Correlated random intercepts and slopes, (1 + x | g) ----
#
# (1 + x | sp) is the two terms 1|sp and x|sp whose values b0 and b1 of each
# level have the correlation r, and (1 + x | sp__) also has the pair 1|sp__ and
# x|sp__, with its own correlation: the covariance matrix of (b0, b1) is
#   [s0^2, r s0 s1; r s0 s1, s1^2] x V  (V: that of the phylogeny, or I).
# Each term keeps its variance (theta of the sparse and Laplace code), and the
# values v of both relative to it have the precision matrix R^-1 x V^-1,
# R = [1, r; r, 1]: the Kronecker product (pglmm_field_kron()) of a field with
# the parameter atanh(r) (pglmm_field_cor()) and the precision matrix of the
# term. So the pair is one field over the columns of the two terms (next to
# each other), and what is done for the parameters of the other fields (the
# likelihood, its gradient and information, restarts, profiles, refits) is done
# for r. A variance of zero is not a special case, but r is then not defined.
#
# In the list of terms (pglmm_sparse_terms()), the first term of the pair (the
# intercept) has the precision matrix and the field of both, and the second one
# (the slope) an empty one (0 x 0): all of them are the blocks of Q, in order.

# The largest correlation (in absolute value): R is singular at 1
pglmm_cor_max <- 0.9999

# The field of the correlation of a pair of terms
pglmm_field_cor <- function() {
  field <- list(
    type = "cor", n = 2L, i = c(0L, 0L, 1L), j = c(0L, 1L, 1L),
    # r = tanh(par): 1 / (1 - r^2) = cosh(par)^2, r / (1 - r^2) = sinh(par) cosh(par)
    values = function(par) unname(c(cosh(par)^2, -sinh(par) * cosh(par), cosh(par)^2)),
    dvalues = function(par) matrix(unname(c(sinh(2 * par), -cosh(2 * par), sinh(2 * par))), ncol = 1),
    par = c(atanh.cor = 0), lower = c(atanh.cor = atanh(-pglmm_cor_max)), upper = c(atanh.cor = atanh(pglmm_cor_max)),
    fixed = FALSE, what = "cor", natural = function(par) tanh(par[[1]]), unnatural = function(x) c(atanh.cor = atanh(x)),
    k = 2,
    # (log|R^-1| = -log(1 - r^2))
    factor = function(par) par[[1]], logdet = function(state) 2 * log(cosh(state)),
    dlogdet = function(par, state) 2 * tanh(state)
  )
  field$sample <- function(par, nsim) {
    r <- tanh(par[[1]])
    z <- matrix(stats::rnorm(2 * nsim), 2)
    rbind(z[1, ], r * z[1, ] + sqrt(1 - r^2) * z[2, ])
  }
  pglmm_field_pattern(field)
}

# The name of a pair of terms: "1+x|sp__" for c("1|sp__", "x|sp__")
pglmm_cor_name <- function(pair) paste0("1+", pair[2])

# The terms (pglmm_sparse_terms()) with the pairs of correlated ones (pairs:
# those of pglmm_parse_re()) joined
pglmm_cor_join <- function(terms, pairs) {
  for (pair in pairs) {
    k <- match(pair, names(terms))
    stopifnot(!anyNA(k), k[2] == k[1] + 1L)
    z <- terms[[k[1]]]
    if (!is.null(z$field)) {
      phyr_abort("Correlated intercepts and slopes are not available for spatial or temporal terms yet: write (1 + ",
                 sub("|", " | ", pair[2], fixed = TRUE), ") as (1 | ", z$group, "__) + (", sub("|", " | ", pair[2], fixed = TRUE), ").")
    }
    field <- pglmm_field_kron(pglmm_field_cor(), pglmm_field_fixed(z$Q, z$logdetQ))
    field$name <- pglmm_cor_name(pair)
    field$n.terms <- 2L
    terms[[k[1]]]$field <- field
    terms[[k[1]]]$Q <- pglmm_field_Q(field)
    terms[[k[1]]]$logdetQ <- 2 * z$logdetQ # (r = 0)
    terms[[k[2]]]$Q <- Matrix::Diagonal(0)
    terms[[k[2]]]$logdetQ <- 0
    # (the phylogenetic flow of bayes = TRUE: not for these terms)
    terms[[k[1]]]$flow <- terms[[k[2]]]$flow <- NULL
  }
  terms
}

# The columns, in the setup, of a field f of pglmm_field_terms(): those of its
# term, or of both terms of a pair
pglmm_field_cols <- function(f, setup) setup$cols[[f$k]][1] - 1L + seq_len(f$field$n)

# The terms (positions) of a field f of pglmm_field_terms()
pglmm_field_ks <- function(f) f$k + seq_len(if (is.null(f$field$n.terms)) 1L else f$field$n.terms) - 1L

# Whether the likelihood depends on the parameter of an element of
# pglmm_field_vars(), when the terms on (TRUE or FALSE for each) have variances
# above zero: if one of its terms has, and for the correlation of a pair, both
pglmm_field_defined <- function(field.var, on) {
  if (isTRUE(field.var$all)) all(on[field.var$vars]) else any(on[field.var$vars])
}

# The pairs of correlated terms of a fit: a list of c(intercept, slope), named
# as in confint() without ":cor" ("1+x|sp"), empty if none
pglmm_cor_pairs <- function(object) {
  nm <- names(object$spatial$cor)
  stats::setNames(lapply(nm, function(z) {
    slope <- sub("^1[+]", "", z)
    c(sub("^[^|]*", "1", slope), slope)
  }), nm)
}

# The correlation of the term with another one of the fit (list(partner, cor),
# the intercept for a slope), NULL if none
pglmm_cor_partner <- function(object, term) {
  for (nm in names(object$spatial$cor)) {
    pair <- pglmm_cor_pairs(object)[[nm]]
    if (identical(term, pair[2])) return(list(partner = pair[1], cor = object$spatial$cor[[nm]], name = nm))
  }
  NULL
}

# The correlations of the pairs of a fit as reported: NA where a variance is
# (nearly) zero (pglmm_zero_terms())
pglmm_cor_values <- function(object, tol = 1e-4) {
  out <- object$spatial$cor
  if (!length(out) || pglmm_is_bayes(object)) return(out)
  zero <- pglmm_zero_terms(object, tol)
  for (nm in names(out)) if (any(pglmm_cor_pairs(object)[[nm]] %in% zero)) out[[nm]] <- NA_real_
  out
}

# Errors for the models that cannot have correlated terms (pairs of
# pglmm_parse_re())
pglmm_cor_check_model <- function(pairs, family, bayes, sparse, has.sv, laplace) {
  if (!length(pairs)) return(invisible(TRUE))
  what <- paste0("Correlated intercepts and slopes, (1 + ", sub("|", " | ", pairs[[1]][2], fixed = TRUE), "),")
  instead <- paste0(" (or independent terms, (", sub("|", " | ", pairs[[1]][1], fixed = TRUE), ") + (",
                    sub("|", " | ", pairs[[1]][2], fixed = TRUE), "))")
  if (has.sv) phyr_abort(what, " are not available with sampling variances (samp_var) yet; use independent terms.")
  if (family != "gaussian" && !bayes && !laplace) phyr_abort(what, " need method = \"Laplace\"", instead, ".")
  if (!laplace && !isTRUE(sparse)) phyr_abort(what, " need sparse = TRUE", instead, ".")
  invisible(TRUE)
}

# Covariates far from zero (e.g. raw years) ----
#
# (1 + x | sp) is the same model wherever x is zero, but the variance of the
# intercept s0^2 and the correlation r, at x = 0, are those of an extrapolation
# when x is far from zero: r is close to 1 or -1, beyond pglmm_cor_max for raw
# years, and s0 and r are nearly confounded. These models are first fitted with
# x - m (m: the mean of x) as the covariate of the slopes, with s0c and rc:
#   s0^2 = s0c^2 - 2 m rc s0c s1 + m^2 s1^2,  r s0 s1 = rc s0c s1 - m s1^2,
# which give the fit of the model itself (pglmm_cor_transform()): the likelihood, the fixed effects and
# the linear predictor are the same. It is not fitted again at x = 0, where the search was slower and
# could end at another optimum. For the same reason, refits, profiles, the predictions and their standard
# errors go back to the centred covariates (pglmm_cor_centered(); sparse$cor.first: the estimates there,
# and the means m).

# |mean / sd| of the covariate of each pair, and its mean. 0 for constant covariates, and for those with
# two values whose zero is a choice, e.g. 0/1 or -1/1 (but not 2000/2001)
pglmm_cor_shift <- function(pairs, data) {
  out <- lapply(pairs, function(pair) {
    x <- as.numeric(data[[sub("[|].*$", "", pair[2])]])
    x <- x[is.finite(x)]
    values <- unique(x)
    if (length(values) < 2 || (length(values) == 2 && prod(sign(values)) <= 0)) return(c(mean = 0, ratio = 0))
    c(mean = mean(x), ratio = abs(mean(x)) / stats::sd(x))
  })
  list(mean = vapply(out, `[[`, 0, "mean"), ratio = vapply(out, `[[`, 0, "ratio"))
}

# The fit of an engine for bayes = FALSE, for the centred covariates if it is needed
pglmm_cor_fit <- function(engine, model) {
  cor.pairs.given <- model$re.parsed$cor.pairs
  if (!length(cor.pairs.given)) return(engine(model))
  names(cor.pairs.given) <- vapply(cor.pairs.given, pglmm_cor_name, "")
  shift <- pglmm_cor_shift(cor.pairs.given, model$data)
  if (!any(shift$ratio > 10)) {
    # (its warnings, given only if this is the fit returned)
    warnings.z <- list()
    z <- withCallingHandlers(engine(model), warning = function(w) {
      warnings.z[[length(warnings.z) + 1L]] <<- w
      tryInvokeRestart("muffleWarning")
    })
    r <- z$spatial$cor[names(cor.pairs.given)]
    if (!any(shift$ratio > 1 & abs(r) > 0.99, na.rm = TRUE)) {
      for (w in warnings.z) warning(w)
      return(z)
    }
  }
  # (the other covariates, with a mean near zero, as they are)
  m <- stats::setNames(shift$mean, names(cor.pairs.given))[shift$ratio > 1]
  model$cor.basis <- pglmm_cor_basis(m)
  model["s2.init"] <- list(NULL) # (variances at x = 0)
  first <- engine(model)
  z <- pglmm_cor_transform(first, lapply(model$cor.basis, pglmm_cor_inverse))
  z$sparse$cor.first <- list(means = m, theta = first$sparse$theta, par = first$spatial$par)
  z
}

# The random line of a level, b0 + b1 x, has the coefficients b = (b0, b1). In another basis,
# they are T b, with a 2 x 2 matrix T of determinant 1 or -1 for each pair of correlated terms (named as the
# pairs). For covariates minus their means m: b0 + m b1, the value at the mean, and b1
pglmm_cor_basis <- function(m) lapply(m, function(m) matrix(c(1, 0, m, 1), 2))

# The inverse of T (solve() stops with large means, e.g. dates in seconds)
pglmm_cor_inverse <- function(T) {
  matrix(c(T[2, 2], -T[2, 1], -T[1, 2], T[1, 1]), 2) / (T[1, 1] * T[2, 2] - T[1, 2] * T[2, 1])
}

# The variances v0 and v1 and atanh of the correlation z of the coefficients of a pair, for T times
# them, and this correlation (cor). From the determinant of the covariance matrix, the same for both bases,
# it is accurate when it is very close to 1 or -1. Only z has the limit of the likelihood (max)
pglmm_cor_map <- function(v0, v1, z, T, max = pglmm_cor_atanh_max) {
  covariance <- tanh(z) * sqrt(v0 * v1)
  new.var <- T[, 1]^2 * v0 + 2 * T[, 1] * T[, 2] * covariance + T[, 2]^2 * v1
  new.cov <- T[1, 1] * T[2, 1] * v0 + (T[1, 1] * T[2, 2] + T[1, 2] * T[2, 1]) * covariance + T[1, 2] * T[2, 2] * v1
  z <- asinh(new.cov * cosh(z) / sqrt(v0 * v1))
  if (is.nan(z)) z <- 0
  list(v = pmax(new.var, 0), z = min(max(z, -max), max), cor = tanh(z))
}

# The bound of atanh(r) for covariates far from zero: closer to 1, the likelihood is
# not accurate (its rounding errors gave a log-likelihood 48 units too high at 1 - 1e-13)
pglmm_cor_atanh_max <- atanh(1 - 1e-10)

# A fit with correlated slopes in another basis (pglmm_cor_basis()) of the coefficients of its pairs.
# estimates: its standard deviations theta and parameters par of spatial, instead of
# calculated ones. as: a fit in the new basis, whose matrices are used for the result (for many
# fits of the same model, pglmm_fit_shifter())
pglmm_cor_transform <- function(object, basis, estimates = NULL, as = NULL) {
  sparse.info <- object$sparse
  setup <- sparse.info$pre
  theta <- sparse.info$theta
  par.values <- object$spatial$par
  term.names <- vapply(sparse.info$terms, function(z) z$name, "")
  field.names <- vapply(sparse.info$fields, function(f) f$name, "")
  for (nm in names(basis)) {
    T <- basis[[nm]]
    pair <- pglmm_cor_pairs(object)[[nm]]
    k <- match(pair, term.names)
    par.name <- paste0(nm, ":atanh.cor")
    new.part <- pglmm_cor_map(theta[[k[1]]]^2, theta[[k[2]]]^2, par.values[[par.name]], T)
    theta[k] <- if (is.null(estimates)) sqrt(new.part$v) else estimates$theta[k]
    z <- if (is.null(estimates)) new.part$z else estimates$par[[par.name]]
    par.values[[par.name]] <- z
    object$spatial$cor[[nm]] <- if (is.null(estimates)) new.part$cor else tanh(z)
    object$ss[k] <- theta[k]
    object$s2r[pair] <- theta[k]^2 * (if (object$family == "gaussian") pglmm_gaussian_scale(object) else 1)
    # (Z b = Z T^-1 (T b))
    cols <- setup$cols[k]
    u <- cbind(sparse.info$u[cols[[1]]], sparse.info$u[cols[[2]]]) %*% t(T)
    for (i in 1:2) sparse.info$u[cols[[i]]] <- u[, i]
    if (!is.null(as)) next
    setup$Z[, unlist(cols)] <- pglmm_cor_design(setup$Z[, cols[[1]]], setup$Z[, cols[[2]]], T)
    # the precision matrix of the pair (that of the correlation and that of the levels), and its
    # log determinant, in the setup and in the field
    cor.field <- pglmm_field_cor()
    i <- match(nm, field.names)
    field <- sparse.info$fields[[i]]
    part <- setup$parts[[k[1]]]
    change <- length(cols[[1]]) * (cor.field$logdet(z) - cor.field$logdet(field$par[[1]]))
    part$logdetQ <- part$logdetQ + change
    if (!is.null(field$logdetQ)) field$logdetQ <- field$logdetQ + change
    part$kron.factors[[2]] <- pglmm_field_Q(cor.field, z)
    setup$parts[[k[1]]] <- part
    field$par[] <- z
    # (the correlation can be closer to 1 or -1 than in the basis of the fit)
    wide <- max(atanh(pglmm_cor_max), abs(z))
    field$lower[] <- -wide
    field$upper[] <- wide
    sparse.info$fields[[i]] <- field
  }
  sparse.info$theta <- theta
  object$spatial$par <- par.values
  sparse.info$pre <- if (is.null(as)) setup else as$sparse$pre
  if (!is.null(as)) sparse.info[c("fields", "cor.first")] <- as$sparse[c("fields", "cor.first")]
  object$sparse <- sparse.info
  object
}

# The columns of Z of the intercepts (Z0) and slopes (Z1) of a pair, in the basis T
pglmm_cor_design <- function(Z0, Z1, T) {
  inverse <- pglmm_cor_inverse(T)
  cbind(inverse[1, 1] * Z0 + inverse[2, 1] * Z1, inverse[1, 2] * Z0 + inverse[2, 2] * Z1)
}

# The terms with the pairs in the bases of basis (pglmm_cor_basis(), named as the pairs)
pglmm_cor_terms <- function(terms, basis) {
  for (nm in names(basis)) {
    k <- match(sub("^1[+]", "", nm), names(terms)) - 0:1
    n <- ncol(terms[[k[2]]]$Z)
    Z <- pglmm_cor_design(terms[[k[2]]]$Z, terms[[k[1]]]$Z, basis[[nm]])
    terms[[k[2]]]$Z <- Z[, seq_len(n), drop = FALSE]
    terms[[k[1]]]$Z <- Z[, n + seq_len(n), drop = FALSE]
  }
  terms
}

# A fit of pglmm_cor_fit() for its covariates minus their means (other fits: unchanged), with
# sparse$cor.basis: the bases of the pairs, and sparse$cor.origin: these means, for new data. at.zero: the
# pairs in the basis of the profile of the variance of their intercepts at x = 0 (pglmm_cor_profiled()); flip:
# those with the slopes of -x
pglmm_cor_centered <- function(object, at.zero = character(0), flip = character(0)) {
  first <- object$sparse$cor.first
  if (is.null(first)) return(object)
  object$sparse$cor.first <- NULL
  basis <- pglmm_cor_basis(first$means)
  out <- pglmm_cor_transform(object, basis, estimates = first)
  if (length(at.zero)) {
    # the value at x = 0, b0 / m (its variance is then in the units of that of the slopes), and that
    # at the mean, b0 + m b1
    values <- lapply(first$means[at.zero], function(m) matrix(c(1 / m, 1, -1, 0), 2))
    out <- pglmm_cor_transform(out, values)
    for (nm in at.zero) {
      basis[[nm]] <- values[[nm]] %*% basis[[nm]]
      # the scale factors (pglmm_sparse_sf()) with the new columns of Z (those of the intercepts were 1)
      k <- match(pglmm_cor_pairs(out)[[nm]], vapply(out$sparse$terms, function(z) z$name, ""))
      rms <- vapply(out$sparse$pre$cols[k], function(cols) pglmm_rms(out$sparse$pre$Z[, cols, drop = FALSE]), 0)
      out$sparse$sf[k] <- out$sparse$sf[[k[1]]] * rms^2
    }
  }
  if (length(flip)) {
    out <- pglmm_cor_transform(out, lapply(first$means[flip], function(m) diag(c(1, -1))))
    for (nm in flip) basis[[nm]] <- diag(c(1, -1)) %*% basis[[nm]]
  }
  out$sparse$cor.basis <- basis
  out$sparse$cor.origin <- first$means
  out
}

# Profiles of covariates far from zero ----
#
# The profile likelihood (pglmm_profile_fun()) of a variance or a correlation of a fit of pglmm_cor_fit() is that for
# the covariates minus their means, except for the parameters that depend on where x is zero, whose
# likelihood would be inaccurate, or not available, for the covariates as given:
# - the variance of the intercepts at x = 0: that of the value at zero, b0 / m, when the other
#   coefficient is the value at the mean. With a variance of zero, the model is that of random slopes only,
#   for x / m;
# - the correlation at x = 0, a function of the parameters for the centred covariate
#   (pglmm_cor_profile_at_zero()).

# Which of these profiles is that of the terms k (variances or correlations): the name of the pair and the
# parameter, or "" for the others
pglmm_cor_profile_key <- function(object, k) {
  key <- ""
  for (nm in names(object$sparse$cor.first$means)) {
    pair <- pglmm_cor_pairs(object)[[nm]]
    if (paste0(nm, ":cor") %in% k) key <- c(key, paste0(nm, ":cor"))
    if (pair[1] %in% k && !pair[2] %in% k) key <- c(key, nm)
  }
  paste(key[nzchar(key)], collapse = "\r")
}

# This profile, with unit: what its values of the variances are multiplied by (named; 1 for the others)
pglmm_cor_profiled <- function(object, k) {
  first <- object$sparse$cor.first
  if (is.null(first)) return(pglmm_profile_fun(object))
  key <- strsplit(pglmm_cor_profile_key(object, k), "\r", fixed = TRUE)[[1]]
  key <- key[key %in% c(names(first$means), paste0(names(first$means), ":cor"))]
  at.zero <- intersect(key, names(first$means))
  # (the correlation of slopes without variance is not defined: its likelihood is flat)
  cor.name <- setdiff(key, at.zero)
  if (length(cor.name) && is.na(pglmm_cor_values(object)[[sub(":cor$", "", cor.name)]])) return(pglmm_profile_fun(object))
  # (for a mean below zero, r0 is close to 1: that of the slopes of -x, close to -1, is profiled)
  cor.pair <- sub(":cor$", "", cor.name)
  flip <- cor.pair[first$means[cor.pair] < 0]
  prof <- pglmm_profile_fun(pglmm_cor_centered(object, at.zero, flip), cor.at.zero = if (length(cor.name)) {
    list(name = cor.name, m = abs(first$means[[cor.pair]]))
  })
  if (is.null(prof)) return(NULL)
  prof$flip <- length(flip) > 0
  prof$unit <- stats::setNames(first$means[at.zero]^2, vapply(pglmm_cor_pairs(object)[at.zero], `[`, "", 1))
  prof
}

# The likelihood of a profile (pglmm_profile_ll_laplace() or pglmm_profile_ll_gaussian()) with the
# correlation r0 at x = 0 as a parameter, instead of the variance v0 of the values at the mean m. With z =
# atanh(r) at the mean and z0 = atanh(r0),
#   sinh(z0) = sinh(z) - m sqrt(v1 / v0) cosh(z),  v0 = v1 (m cosh(z) / (sinh(z) - sinh(z0)))^2,
# so that the other parameters, v1 and z, are well determined by the data. m is above zero. (Correlations are
# exp(4 z) here, see pglmm_field_profile_info())
pglmm_cor_profile_at_zero <- function(likelihood, pair, name, m) {
  i0 <- likelihood$idx.var[[pair[1]]]
  i1 <- likelihood$idx.var[[pair[2]]]
  iz <- likelihood$idx.var[[name]]
  ll <- likelihood$ll
  grad <- likelihood$grad
  difference <- function(y) sinh(log(y[iz]) / 4) - sinh(log(y[i0]) / 4)
  centred <- function(y) {
    replace(y, i0, max(y[i1] * (m * cosh(log(y[iz]) / 4) / difference(y))^2, likelihood$lower[i0]))
  }
  valid <- function(y) isTRUE(difference(y) > 0)
  z.max <- pglmm_cor_at_zero_max
  par.hat <- likelihood$par.hat
  z <- log(par.hat[[iz]]) / 4
  z0 <- asinh(sinh(z) - m * sqrt(par.hat[[i1]] / par.hat[[i0]]) * cosh(z))
  # (z is larger than z0)
  z.upper <- log(likelihood$upper[[iz]]) / 4
  z0.upper <- z.upper - 0.05
  z0 <- min(max(z0, -z.max), z0.upper)
  # the starting points for the parameters y: y itself, and the best of a grid of z (above z0) and v1. When
  # the values at the mean vary little, the likelihood with r0 fixed has several maxima
  likelihood$starts <- function(y) {
    z0 <- log(y[i0]) / 4
    grid.values <- expand.grid(z = seq(max(z0 + 0.05, -z.upper), z.upper, length.out = 12), times = c(1, 0.3, 0.1, 0.01))
    v1 <- max(y[i1], par.hat[[i1]])
    start.points <- lapply(seq_len(nrow(grid.values)), function(i) replace(y, c(iz, i1), c(exp(4 * grid.values$z[i]), v1 * grid.values$times[i])))
    values <- vapply(start.points, function(y) likelihood$ll(y), 0)
    values[!is.finite(values)] <- -Inf
    c(if (valid(y)) list(y), if (any(values > -Inf)) start.points[which.max(values)])
  }
  likelihood$ll <- function(y) if (valid(y)) ll(centred(y)) else -Inf
  likelihood$grad <- function(y) {
    if (!valid(y)) return(rep(NA_real_, length(y)))
    y.c <- centred(y)
    g <- grad(y.c)
    g0 <- g[i0] * y.c[i0]
    z <- log(y[iz]) / 4
    z0 <- log(y[i0]) / 4
    g[i1] <- g[i1] + g0 / y[i1]
    g[iz] <- g[iz] + g0 * 2 * (tanh(z) - cosh(z) / difference(y)) / (4 * y[iz])
    g[i0] <- g0 * 2 * cosh(z0) / difference(y) / (4 * y[i0])
    g
  }
  likelihood$par.hat[i0] <- likelihood$par.scale[i0] <- exp(4 * z0)
  likelihood$lower[i0] <- exp(-4 * z.max)
  likelihood$upper[i0] <- exp(4 * z0.upper)
  likelihood$idx.var <- likelihood$idx.var[names(likelihood$idx.var) != pair[1]]
  likelihood$idx.var[[name]] <- i0
  likelihood
}

# The limit of atanh(r0) of these profiles (r0 is 1 or -1 to 17 digits)
pglmm_cor_at_zero_max <- 20

# With bayes = TRUE, the priors are those of the intercepts at x = 0: an error for
# a covariate far from zero, whose slopes had a variance near zero (raw years)
pglmm_cor_check_shift <- function(pairs, data) {
  if (!length(pairs)) return(invisible(TRUE))
  ratio <- pglmm_cor_shift(pairs, data)$ratio
  k <- which(ratio > 10)
  if (length(k)) {
    slope <- sub("[|].*$", "", pairs[[k[1]]][2])
    phyr_abort("bayes = TRUE: the mean of ", slope, " is ", round(ratio[k[1]]), " standard deviations from zero, too far for ",
               "the correlated intercepts and slopes of (1 + ", sub("|", " | ", pairs[[k[1]]][2], fixed = TRUE), "), whose priors ",
               "are for species at ", slope, " = 0. Center it, e.g. ", slope, " - mean(", slope, ").")
  }
  invisible(TRUE)
}

# The random terms of re.form or of a formula with "1+x|g" as its two terms
pglmm_cor_split_names <- function(nm) {
  unlist(lapply(nm, function(z) {
    lhs <- strsplit(sub("[|].*$", "", z), "+", fixed = TRUE)[[1]]
    if (length(lhs) == 2 && "1" %in% lhs) paste0(c("1", setdiff(lhs, "1")), sub("^[^|]*", "", z)) else z
  }))
}

# Bayesian fits (INLA) ----
#
# The values (b0, b1) of a pair of terms are one latent model of INLA, defined in
# R ('rgeneric', pglmm_cor_rgeneric()): Gaussian with the precision matrix
# S^-1 x Q, S the covariance matrix of the pair and Q the precision matrix of one
# term. It is the f() term of the intercept, with all the values of the pair, and
# the f() term of the slope, weighted by the covariate, is a copy of it (INLA's
# 'copy'), linked to the second half of the values. The hyperparameters are the
# two log precisions, with the priors of the other terms, and log((1 + r) / (1 -
# r)), with a uniform prior on r. The marginal likelihood is complete (no
# logdetC). The results of INLA are then given the names of those of the other
# terms (pglmm_bayes_cor_results()).

# The elements of pglmm_bayes_sparse_terms() of the two terms of a pair: z0 (with
# the field of the pair) and z1, terms of pglmm_sparse_terms(). report: the
# function of the rows of ranef()
pglmm_bayes_cor_terms <- function(z0, z1, n, report) {
  n.cols <- ncol(z0$Z)
  make <- function(z, type, offset) {
    Zt <- as(z$Z, "TsparseMatrix")
    idx <- rep(offset + 1L, n)
    w <- rep(0, n)
    idx[Zt@i + 1L] <- offset + Zt@j + 1L
    w[Zt@i + 1L] <- Zt@x
    z$phy <- isTRUE(z$phy)
    rows <- report(z)
    rows$rows <- offset + rows$rows
    list(name = z$name, nested = FALSE, type = type, idx = idx, w = if (all(w == 1)) NULL else w,
         values = seq_len(2L * n.cols), logdetC = 0, phy = z$phy, labels = z$labels, mean.diag = z$mean.diag,
         cov.rms = pglmm_rms(z$Z), report = rows, latent.rows = offset + seq_len(n.cols),
         # (as the parameters of spatial and temporal terms)
         what = "cor", fixed.value = list(), pair = c(z0$name, z1$name))
  }
  first <- make(z0, "cor", 0L)
  first$Q <- pglmm_field_Q(z0$field$factors[[1]])
  first$logdetQ <- z0$field$factors[[1]]$logdet(NULL)
  list(first, make(z1, "cor.copy", n.cols))
}

# The model of INLA of a pair ('rgeneric'): Q, logdetQ: the precision matrix of
# one term and its log determinant; prior.prec: the prior of each log precision
# (list(prior, param) of INLA: "pc.prec" or "loggamma"); init: the starting values
pglmm_cor_rgeneric <- function(cmd = c("graph", "Q", "mu", "initial", "log.norm.const", "log.prior", "quit"),
                               theta = NULL) {
  # (the arguments of inla.rgeneric.define() are in the environment of the
  # function, in the process of INLA, without the functions of phyr)
  model.env <- parent.env(environment())
  if (!length(theta)) theta <- get("init", model.env)
  Q.term <- get("Q.term", model.env)
  r <- tanh(theta[3] / 2)
  one.minus.r2 <- 1 / cosh(theta[3] / 2)^2
  switch(match.arg(cmd),
    graph = Matrix::kronecker(matrix(1, 2, 2), Q.term),
    Q = {
      off <- -r * exp((theta[1] + theta[2]) / 2)
      Matrix::kronecker(matrix(c(exp(theta[1]), off, off, exp(theta[2])), 2) / one.minus.r2, Q.term)
    },
    mu = numeric(0),
    initial = get("init", model.env),
    log.norm.const = {
      n <- nrow(Q.term)
      -n * log(2 * pi) + 0.5 * n * (theta[1] + theta[2] - log(one.minus.r2)) + get("logdetQ.term", model.env)
    },
    log.prior = {
      prior.prec <- get("prior.prec", model.env)
      log.prior.of <- function(log.prec, p) {
        if (p$prior == "pc.prec") {
          rate <- -log(p$param[2]) / p$param[1]
          log(rate / 2) - rate * exp(-log.prec / 2) - log.prec / 2
        } else { # loggamma (shape, rate) on the precision
          p$param[1] * log(p$param[2]) - lgamma(p$param[1]) + p$param[1] * log.prec - p$param[2] * exp(log.prec)
        }
      }
      # (uniform prior of r: |dr / dtheta| / 2)
      log.prior.of(theta[1], prior.prec[[1]]) + log.prior.of(theta[2], prior.prec[[2]]) + log(one.minus.r2 / 4)
    },
    quit = invisible()
  )
}

# The latent model of INLA of the pair of terms term (type "cor"), with the
# hyperparameters hyper of its two terms (NULL: the prior of INLA) and the
# starting log precisions and correlation (NULL: 0)
pglmm_bayes_cor_model <- function(term, hyper, log.prec, cor.init = NULL) {
  prior.of <- function(h) if (is.null(h)) list(prior = "loggamma", param = c(1, 5e-5)) else h$prec[c("prior", "param")]
  # (a start far from 1 and -1, where INLA does not find its mode)
  r <- if (is.null(cor.init) || !is.finite(cor.init)) 0 else max(min(cor.init, 0.8), -0.8)
  INLA::inla.rgeneric.define(pglmm_cor_rgeneric, Q.term = as(as(term$Q, "generalMatrix"), "CsparseMatrix"),
                             logdetQ.term = term$logdetQ, prior.prec = lapply(1:2, function(i) prior.of(hyper[[i]])),
                             init = c(unname(log.prec), 2 * atanh(r)))
}

# INLA::inla() for a model with pairs of terms. INLA runs models defined in R in an
# R of its own, inside its program, which cannot load the packages of an R that is
# newer than the one it was built with (e.g. "unable to load shared object
# stats.so"); its error does not say so. If INLA's own example of such a model
# fails as well, the installation is the reason, not this model
pglmm_bayes_cor_inla <- function(argus) {
  tryCatch(do.call(INLA::inla, argus), error = function(e) {
    if (pglmm_inla_rgeneric_works()) stop(e)
    phyr_abort("pglmm(bayes = TRUE) with correlated intercepts and slopes, (1 + x | g), needs the models of INLA ",
               "that are defined in R ('rgeneric'), which do not run on this computer: the installed INLA is ",
               "probably built for another version of R (R here: ", as.character(getRversion()), "; INLA: ",
               as.character(utils::packageVersion("INLA")), "). Install the INLA made for this version of R, use ",
               "independent terms, (1 | g) + (x | g), or bayes = FALSE.")
  })
}

pglmm_inla_rgeneric_works <- function() {
  isTRUE(tryCatch({
    model <- INLA::inla.rgeneric.define(INLA::inla.rgeneric.iid.model, n = 5)
    utils::capture.output(fit <- suppressWarnings(suppressMessages(
      INLA::inla(y ~ 1 + f(i, model = model), data = list(y = c(0.1, -0.3, 0.5, 1.2, 0.4), i = 1:5),
                 num.threads = "1:1", safe = FALSE)
    )))
    is.numeric(fit$summary.fixed$mean)
  }, error = function(e) FALSE))
}

# The results of INLA with the pairs of terms as the other terms: the summaries
# and marginals of the random effects in the order of the terms (INLA has the
# copies last), and the hyperparameters "Theta1", "Theta2" and "Theta3" of each
# pair as the precisions of its two terms ("Precision for ...") and its
# correlation ("Cor for ...")
pglmm_bayes_cor_results <- function(out, sparse_terms) {
  first <- Filter(function(z) z$type == "cor", sparse_terms)
  if (!length(first)) return(out)
  # (their f() terms are inla_effects_cor<position>)
  label <- function(term) {
    ifelse(vapply(sparse_terms[term], function(z) z$type %in% c("cor", "cor.copy"), TRUE),
           paste0("inla_effects_cor", match(term, names(sparse_terms))), paste0("inla_effects[[\"", term, "\"]]"))
  }
  plain <- function(x) gsub("'", "\"", x, fixed = TRUE)
  ord <- match(label(names(sparse_terms)), plain(names(out$summary.random)))
  stopifnot(!anyNA(ord))
  # (the cutpoints of ordinal models are after the terms)
  ord <- c(ord, match("inla_cut", names(out$summary.random), nomatch = 0L))
  out$summary.random <- out$summary.random[ord]
  if (length(out$marginals.random) == length(ord)) out$marginals.random <- out$marginals.random[ord]

  to.cor <- function(theta) tanh(theta / 2)
  # the internal names, and those of the parameters
  new.names <- list(internal = character(0), natural = character(0))
  tag <- character(0)
  for (z in first) {
    tag <- c(tag, paste0("Theta", 1:3, " for ", label(z$pair[1])))
    new.names$internal <- c(new.names$internal, paste0("Log precision for ", label(z$pair)), paste0("Cor_intern for ", label(z$pair[1])))
    new.names$natural <- c(new.names$natural, paste0("Precision for ", label(z$pair)), paste0("Cor for ", label(z$pair[1])))
  }
  rename <- function(x, new.names) {
    at <- match(plain(x), tag)
    ifelse(is.na(at), x, new.names[at])
  }
  rows <- which(plain(rownames(out$summary.hyperpar)) %in% tag)
  is.cor <- startsWith(rownames(out$summary.hyperpar)[rows], "Theta3 for ")
  for (i in seq_along(rows)) {
    k <- rows[i]
    fun <- if (is.cor[i]) to.cor else exp
    quant <- grep("quant$", names(out$summary.hyperpar))
    internal <- out$internal.marginals.hyperpar[[k]]
    out$summary.hyperpar[k, quant] <- fun(out$summary.hyperpar[k, quant])
    if (is.null(internal)) {
      out$summary.hyperpar[k, c("mean", "mode")] <- fun(out$summary.hyperpar[k, c("mean", "mode")])
      out$summary.hyperpar[k, "sd"] <- NA_real_
      next
    }
    m <- INLA::inla.emarginal(function(theta) cbind(fun(theta), fun(theta)^2), internal)
    marg <- INLA::inla.tmarginal(fun, internal)
    out$summary.hyperpar[k, "mean"] <- m[1]
    out$summary.hyperpar[k, "sd"] <- sqrt(max(m[2] - m[1]^2, 0))
    out$summary.hyperpar[k, "mode"] <- tryCatch(INLA::inla.mmarginal(marg), error = function(e) NA_real_)
    if (length(out$marginals.hyperpar)) out$marginals.hyperpar[[k]] <- marg
  }
  rownames(out$summary.hyperpar) <- rename(rownames(out$summary.hyperpar), new.names$natural)
  if (length(out$marginals.hyperpar)) names(out$marginals.hyperpar) <- rename(names(out$marginals.hyperpar), new.names$natural)
  if (!is.null(out$internal.summary.hyperpar)) {
    rownames(out$internal.summary.hyperpar) <- rename(rownames(out$internal.summary.hyperpar), new.names$internal)
  }
  if (length(out$internal.marginals.hyperpar)) {
    names(out$internal.marginals.hyperpar) <- rename(names(out$internal.marginals.hyperpar), new.names$internal)
  }
  if (!is.null(out$joint.hyper)) names(out$joint.hyper) <- rename(names(out$joint.hyper), new.names$internal)
  # (and for inla.posterior.sample())
  at <- match(plain(out$misc$theta.tags), tag)
  for (k in which(!is.na(at))) {
    if (length(out$misc$from.theta) >= k) {
      out$misc$from.theta[[k]] <- if (startsWith(out$misc$theta.tags[k], "Theta3 for ")) to.cor else function(x) exp(x)
    }
  }
  out$misc$theta.tags <- rename(out$misc$theta.tags, new.names$internal)
  out
}

# The names of the hyperparameters of inla.posterior.sample() (its values are the
# precisions and correlations, by the from.theta of pglmm_bayes_cor_results(),
# but with the names "Theta1 for inla_effects_cor1 -- unknown", ...) as in
# summary.hyperpar
pglmm_bayes_cor_draw_names <- function(x) {
  for (i in grep("^Theta[123] for inla_effects_cor", x)) {
    par.number <- as.integer(substr(x[i], 6, 6))
    k <- as.integer(sub("^.*inla_effects_cor([0-9]+).*$", "\\1", x[i]))
    x[i] <- if (par.number == 3) paste0("Cor for inla_effects_cor", k) else paste0("Precision for inla_effects_cor", k + par.number - 1L)
  }
  x
}
