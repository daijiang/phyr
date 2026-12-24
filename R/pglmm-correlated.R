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
  args <- parent.env(environment())
  if (!length(theta)) theta <- get("init", args)
  Q.term <- get("Q.term", args)
  r <- tanh(theta[3] / 2)
  one.minus.r2 <- 1 / cosh(theta[3] / 2)^2
  switch(match.arg(cmd),
    graph = Matrix::kronecker(matrix(1, 2, 2), Q.term),
    Q = {
      off <- -r * exp((theta[1] + theta[2]) / 2)
      Matrix::kronecker(matrix(c(exp(theta[1]), off, off, exp(theta[2])), 2) / one.minus.r2, Q.term)
    },
    mu = numeric(0),
    initial = get("init", args),
    log.norm.const = {
      n <- nrow(Q.term)
      -n * log(2 * pi) + 0.5 * n * (theta[1] + theta[2] - log(one.minus.r2)) + get("logdetQ.term", args)
    },
    log.prior = {
      prior.prec <- get("prior.prec", args)
      log.prior.of <- function(t, p) {
        if (p$prior == "pc.prec") {
          rate <- -log(p$param[2]) / p$param[1]
          log(rate / 2) - rate * exp(-t / 2) - t / 2
        } else { # loggamma (shape, rate) on the precision
          p$param[1] * log(p$param[2]) - lgamma(p$param[1]) + p$param[1] * t - p$param[2] * exp(t)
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
  out$summary.random <- out$summary.random[ord]
  if (length(out$marginals.random) == length(ord)) out$marginals.random <- out$marginals.random[ord]

  to.cor <- function(t) tanh(t / 2)
  # the internal names, and those of the parameters
  new.names <- list(internal = character(0), natural = character(0))
  tag <- character(0)
  for (z in first) {
    tag <- c(tag, paste0("Theta", 1:3, " for ", label(z$pair[1])))
    new.names$internal <- c(new.names$internal, paste0("Log precision for ", label(z$pair)), paste0("Cor_intern for ", label(z$pair[1])))
    new.names$natural <- c(new.names$natural, paste0("Precision for ", label(z$pair)), paste0("Cor for ", label(z$pair[1])))
  }
  rename <- function(x, new) {
    at <- match(plain(x), tag)
    ifelse(is.na(at), x, new[at])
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
    m <- INLA::inla.emarginal(function(t) cbind(fun(t), fun(t)^2), internal)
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
    par <- as.integer(substr(x[i], 6, 6))
    k <- as.integer(sub("^.*inla_effects_cor([0-9]+).*$", "\\1", x[i]))
    x[i] <- if (par == 3) paste0("Cor for inla_effects_cor", k) else paste0("Precision for inla_effects_cor", k + par - 1L)
  }
  x
}
