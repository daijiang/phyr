# Sparse representations for bayes = TRUE ----
#
# With bayes = TRUE and sparse = TRUE, the random terms of pglmm_sparse_terms()
# are given to INLA in one of two ways (sparse_method):
#
# "precision": each term is a 'generic0' model on all levels of the term, with
#   the precision matrix Q of pglmm_sparse_terms() (for a phylogeny: all nodes
#   but the root), and each observation linked to one level (its tip). This is
#   the representation of sparse = TRUE with bayes = FALSE, and gives the
#   values of the internal nodes (ancestral states) directly.
# "flow": each phylogenetic term is u = D r, with r the rates of evolution on
#   the branches (pairs of branches for nested terms with two phylogenies), D
#   the phylogenetic flow matrix of the observations (see phylo_flow()), and
#   r ~ N(0, s2 diag(1 / C)), C the branch lengths: a 'generic0' model on the
#   rates with Cmatrix diag(C), linked to the observations by the matrix A of
#   control.predictor (A = [I, D_1, D_2, ...]: the identity for the other
#   terms and the fixed effects), as in the fibre package. This gives the same
#   covariance matrix of u as "precision", and the rates on the scale of the
#   trait per unit of branch length. Terms without phylogeny are as for
#   "precision". (INLA's 'z' model, u = D r + a small noise, gives the same
#   model, but often failed to find the mode for more than a few hundred
#   species.)
#
# Nested terms with repulsion (covariance matrix V^-1 for a phylogeny) are
# 'generic0' models with both methods, with the precision matrix of
# phylo_repulsion_kirchhoff() (a field over the branches; V^-1 has no sparse
# flow representation).
#
# INLA leaves out the log determinant of Cmatrix from the marginal likelihood
# of 'generic0' models, so it is added back (logdetC).

# One element per random term (in the order of the formula, as random.effects
# of the default code), with the observation-level term 1|obs last if has.obs
pglmm_bayes_sparse_terms <- function(tm, n, sparse_method = c("precision", "flow"),
                                     has.obs = FALSE) {
  sparse_method <- match.arg(sparse_method)
  # the levels reported by ranef(): their rows in the latent field of the term
  # (rows), with their labels; for the flow, the matrix Dlev that gives their
  # values from the rates of the branches (see pglmm_ranef_bayes_sparse())
  report <- function(z, flow) {
    if (isTRUE(z$nested)) {
      out <- list(rows = z$pick, labels = z$labels)
    } else {
      rows <- if (isTRUE(z$phy)) z$level.order else seq_len(ncol(z$Z))
      level.labels <- data.frame(z$labels[rows], stringsAsFactors = FALSE)
      names(level.labels) <- z$group
      out <- list(rows = rows, labels = level.labels)
    }
    if (flow) out$Dlev <- z$flow$Dlev
    out
  }
  generic0 <- function(z) {
    # (repulsion: terms of pglmm_sparse_terms(kirchhoff = TRUE), whose
    # precision matrix Q is complete; the auxiliary variables of the code with
    # bayes = FALSE cannot be given to INLA)
    if (length(z$aux)) phyr_abort("Internal error: a random term with auxiliary variables cannot be given to INLA.")
    Zt <- as(z$Z, "TsparseMatrix")
    if (anyDuplicated(Zt@i)) phyr_abort("Each observation must have one level in each random term.")
    idx <- rep(1L, n)
    w <- rep(0, n)
    idx[Zt@i + 1L] <- Zt@j + 1L
    w[Zt@i + 1L] <- Zt@x
    list(name = z$name, nested = z$nested, type = "generic0", idx = idx,
         w = if (all(w == 1)) NULL else w, C = z$Q, values = seq_len(nrow(z$Q)),
         logdetC = z$logdetQ, phy = any(z$phy), labels = z$labels, mean.diag = z$mean.diag,
         # (the root mean square of the covariate of slopes, for the prior)
         cov.rms = pglmm_rms(z$Z))
  }
  # (INLA does not share the range of several terms, see pglmm_mesh(share_range
  # = ): each has its own; the terms are fitted separately anyway)
  share <- unlist(lapply(tm$terms, function(z) if (!is.null(z$field) && is.null(z$field$n.terms)) {
    pars <- pglmm_field_pars(z$field)
    unique(pars$share[!pars$fixed & !is.na(pars$share)])
  }))
  if (anyDuplicated(share)) {
    phyr_inform("With bayes = TRUE, each spatial or temporal term of ",
                paste(unique(share[duplicated(share)]), collapse = ", "),
                " has its own range or rho (INLA cannot share one between terms; pglmm_mesh(share_range = FALSE) or ",
                "pglmm_ar1(share_rho = FALSE) gives the same model without this message).")
  }
  term.list <- tm$terms[tm$formula.order]
  out <- lapply(seq_along(term.list), function(k) {
    z <- term.list[[k]]
    # (correlated intercepts and slopes, next to each other)
    for (first in setdiff(c(k, k - 1L), 0L)) {
      if (!is.null(term.list[[first]]$field$n.terms)) {
        return(pglmm_bayes_cor_terms(term.list[[first]], term.list[[first + 1L]], n, function(z) report(z, FALSE))[[k - first + 1L]])
      }
    }
    if (!is.null(z$field)) return(pglmm_bayes_field_term(z)) # (a spatial or temporal term)
    if (sparse_method == "flow" && !is.null(z$flow)) {
      n.flow.cols <- length(z$flow$C)
      list(name = z$name, nested = z$nested, type = "flow", idx = seq_len(n.flow.cols),
           D = as(z$flow$D, "CsparseMatrix"), C = Matrix::Diagonal(x = z$flow$C),
           values = seq_len(n.flow.cols), logdetC = sum(log(z$flow$C)), phy = TRUE,
           labels = z$flow$labels, len.scale = z$flow$len.scale, mean.diag = z$mean.diag,
           cov.rms = pglmm_rms(z$Z), report = report(z, TRUE))
    } else {
      c(generic0(z), list(report = report(z, FALSE)))
    }
  })
  if (has.obs) {
    out[[length(out) + 1]] <- list(name = "1|obs", nested = TRUE, type = "generic0", idx = seq_len(n),
                                   w = NULL, C = Matrix::Diagonal(n), values = seq_len(n),
                                   logdetC = 0, phy = FALSE, labels = seq_len(n), mean.diag = 1,
                                   report = list(rows = seq_len(n), labels = NULL))
  }
  names(out) <- vapply(out, function(z) z$name, "")
  out
}

# Estimates of the latent variables of the phylogenetic terms of a model fitted
# with bayes = TRUE and sparse = TRUE: for "flow", the rates of the branches,
# on the scale of the trait per unit of branch length of the phylogenies in
# cov_ranef; for "precision", the values of all nodes of non-nested terms
pglmm_bayes_sparse_latent <- function(out, sparse_terms, n) {
  cols <- c("mean", "sd", "0.025quant", "0.5quant", "0.975quant", "mode")
  res <- list()
  for (i in seq_along(sparse_terms)) {
    term.k <- sparse_terms[[i]]
    if (!term.k$phy) next
    summ.random <- out$summary.random[[i]]
    if (term.k$type == "flow") {
      s <- summ.random[, intersect(cols, names(summ.random)), drop = FALSE] * term.k$len.scale
      labels.k <- if (is.data.frame(term.k$labels)) term.k$labels else data.frame(branch = term.k$labels)
      res[[term.k$name]] <- cbind(labels.k, s, row.names = NULL)
    } else if (!term.k$nested) {
      # (correlated terms: the summaries have the values of both)
      if (!is.null(term.k$latent.rows)) summ.random <- summ.random[term.k$latent.rows, , drop = FALSE]
      s <- summ.random[, intersect(cols, names(summ.random)), drop = FALSE]
      res[[term.k$name]] <- cbind(data.frame(node = term.k$labels), s, row.names = NULL)
    }
  }
  res
}


# Posterior summaries of the random effects of the levels of a model fitted
# with bayes = TRUE and sparse = TRUE, in the format of pglmm_ranef_bayes():
# the rows of the latent field of each term that are levels in the data (for
# phylogenies, the tips, not the internal nodes; for nested terms, the
# combinations in the data). With sparse_method = "flow", the latent field is
# the rates of the branches, and the value of a level is a sum of rates
# (Dlev r): its posterior mean is Dlev times the posterior means of the rates,
# and its other summaries come from nsamp samples of the joint posterior (of
# all flow terms at once). estimates.only = TRUE (predictions): only the
# estimates, without samples when they are posterior means (sd, lower and
# upper are then NA).
pglmm_ranef_bayes_sparse <- function(object, nsamp = 1000, estimates.only = FALSE, level = 0.95) {
  sparse.report <- object$bayes_sparse$report
  summ.random <- object$inla.model$summary.random
  marg.summ <- object$marginal.summ
  if (is.null(marg.summ)) marg.summ <- "mean"
  if (marg.summ == "median") marg.summ <- "0.5quant"
  obs <- rownames(object$X)
  if (is.null(obs)) obs <- seq_len(nrow(object$X))
  flow <- which(vapply(sparse.report, function(r) !is.null(r$Dlev), TRUE))
  sample.flow <- length(flow) && !(estimates.only && marg.summ == "mean")
  if (sample.flow) {
    if (is.null(object$inla.model$misc$configs)) {
      phyr_abort("ranef() of terms fitted with sparse_method = \"flow\" and of spatial terms needs ",
                 "posterior samples: refit the model with posterior.sample = TRUE.")
    }
    latent <- pglmm_bayes_posterior_draws(object$inla.model, nsamp, names(summ.random)[flow])$latent
  }
  out <- lapply(seq_along(sparse.report), function(i) {
    r <- sparse.report[[i]]
    d <- if (is.null(r$labels)) data.frame(obs = obs, stringsAsFactors = FALSE) else r$labels
    if (is.null(r$Dlev)) {
      s <- summ.random[[i]][r$rows, , drop = FALSE]
      d$estimate <- s[[marg.summ]]
      d$sd <- s[["sd"]]
      ci <- pglmm_bayes_ranef_ci(object, i, r$rows, level)
      d$lower <- ci[, 1]
      d$upper <- ci[, 2]
    } else if (!sample.flow) {
      d$estimate <- as.vector(r$Dlev %*% summ.random[[i]][["mean"]])
      d$sd <- d$lower <- d$upper <- NA_real_
    } else {
      # the rows of the term in the samples (named "<term>:<index>")
      R <- latent[startsWith(rownames(latent), paste0(names(summ.random)[i], ":")), , drop = FALSE]
      U <- as.matrix(r$Dlev %*% R)
      d$estimate <- switch(marg.summ,
        mean = as.vector(r$Dlev %*% summ.random[[i]][["mean"]]),
        "0.5quant" = apply(U, 1, stats::median),
        mode = apply(U, 1, pglmm_sample_mode)
      )
      d$sd <- apply(U, 1, stats::sd)
      d$lower <- apply(U, 1, stats::quantile, (1 - level) / 2)
      d$upper <- apply(U, 1, stats::quantile, (1 + level) / 2)
    }
    rownames(d) <- NULL
    d
  })
  names(out) <- names(sparse.report)
  out
}

# The equal-tailed credible intervals of the rows of the latent values of term i: the
# quantiles of INLA for level 0.95, and those of the marginals for others (without the
# marginals, mean +/- z sd)
pglmm_bayes_ranef_ci <- function(object, i, rows, level = 0.95) {
  s <- object$inla.model$summary.random[[i]][rows, , drop = FALSE]
  if (isTRUE(all.equal(level, 0.95))) return(cbind(s[["0.025quant"]], s[["0.975quant"]]))
  p <- c(1 - level, 1 + level) / 2
  marg <- object$inla.model$marginals.random[[i]][rows]
  if (length(marg) != nrow(s) || !all(vapply(marg, is.matrix, TRUE))) {
    return(s$mean + outer(s$sd, stats::qnorm(p)))
  }
  t(vapply(marg, function(m) INLA::inla.qmarginal(p, m), c(0, 0)))
}

# Posterior summaries of the latent random effects of a model fitted by INLA.
# rows = TRUE (models fitted with sparse = FALSE): for each term, the rows of
# its latent field (summary.random) that are the rows of ranef()
pglmm_ranef_bayes <- function(object, rows = FALSE, level = 0.95) {
  if (!is.null(object$bayes_sparse)) {
    if (is.null(object$bayes_sparse$report)) {
      phyr_abort("ranef() needs models fitted with bayes = TRUE and sparse = TRUE by phyr 1.9.0 or ",
                 "later (see object$bayes_sparse$latent); refit the model.")
    }
    return(pglmm_ranef_bayes_sparse(object, level = level))
  }
  re <- object$random.effects
  summ.random <- object$inla.model$summary.random
  summ.random <- summ.random[setdiff(names(summ.random), "inla_cut")] # (the cutpoints of ordinal models)
  if (is.null(summ.random) || length(summ.random) != length(re)) {
    phyr_abort("The fitted model does not have the posterior summaries of random effects.")
  }
  marg.summ <- object$marginal.summ
  if (is.null(marg.summ)) marg.summ <- "mean"
  if (marg.summ == "median") marg.summ <- "0.5quant"
  term.names <- re_term_names(object)

  out <- vector("list", length(re))
  names(out) <- term.names

  # the terms were given to INLA in the order of random.effects
  for (i in seq_along(re)) {
    re.i <- re[[i]]
    s <- summ.random[[i]]
    n.i <- nrow(s)
    observed <- rep(TRUE, n.i)
    if (length(re.i) == 3) { # one value per level
      lev <- levels(re.i[[2]])
      group.var <- gsub("__$", "", names(re.i)[2])
      if (!length(group.var) || is.na(group.var) || group.var == "") group.var <- "level"
      d <- data.frame(if (n.i == length(lev)) lev else lev[s$ID], stringsAsFactors = FALSE)
      names(d) <- group.var
    } else if (length(re.i) == 4) { # one value per level of [[2]], replicated over levels of [[4]]
      lev <- levels(re.i[[2]])
      lev.rep <- levels(re.i[[4]])
      group.var <- names(re.i)[c(2, 4)]
      if (is.null(group.var) || anyNA(group.var) || any(group.var == "")) group.var <- re_group_vars(term.names[i])
      if (length(group.var) != 2 || group.var[1] == group.var[2]) group.var <- c("group1", "group2")
      if (n.i == length(lev) * length(lev.rep)) {
        d <- data.frame(rep(lev, times = length(lev.rep)), rep(lev.rep, each = length(lev)),
          stringsAsFactors = FALSE
        )
        names(d) <- gsub("__$", "", group.var)
        observed <- paste(d[[1]], d[[2]], sep = "\r") %in%
          paste(re.i[[2]], re.i[[4]], sep = "\r")
        # (the columns in the order of the term, e.g. sp, site for 1|sp@site__)
        group.vars <- gsub("__$", "", re_group_vars(term.names[i]))
        if (length(group.vars) == 2 && setequal(group.vars, names(d))) d <- d[group.vars]
      } else {
        d <- data.frame(level = s$ID, stringsAsFactors = FALSE)
      }
    } else { # one value per observation
      mat <- re.i[[length(re.i)]]
      obs <- rownames(object$data)
      if (is.null(obs) || length(obs) != nrow(mat)) obs <- seq_len(nrow(mat))
      d <- pglmm_obs_labels(object, term.names[i], rownames(mat), obs)
      # (repeated observations of a combination: one value, see pglmm_bayes_merged())
      if (n.i < nrow(mat)) d <- d[!duplicated(pglmm_merge_rows(mat)$group), , drop = FALSE]
    }
    if (rows) {
      out[[i]] <- which(observed)
      next
    }
    d$estimate <- s[[marg.summ]]
    d$sd <- s[["sd"]]
    ci <- pglmm_bayes_ranef_ci(object, i, seq_len(n.i), level)
    d$lower <- ci[, 1]
    d$upper <- ci[, 2]
    d <- d[observed, , drop = FALSE]
    rownames(d) <- NULL
    out[[i]] <- d
  }

  out
}

# Posterior draws for predict(se.fit, interval) of models fitted with bayes =
# TRUE (k samples): with the random effects, from the joint posterior
# (pglmm_bayes_posterior_draws(), which needs posterior.sample = TRUE), of the
# linear predictor of the observations (predictor = TRUE: Predictor, or
# APredictor for sparse_method = "flow", with the offset), or of the fixed
# effects (beta, a p x k matrix, in the order of the columns of X) and the
# random effects of the levels reported by ranef() (ranef = TRUE: u, one
# matrix per term, its rows those of ranef() for the term), with the
# variances of the terms (s2, 1 / their precisions, one row per term) and the
# zero-inflation probability zi (NULL for the other families) of each sample.
# Without the random effects, the fixed effects are drawn from their posterior
# marginals with their posterior correlations (see pglmm_bayes_draw_fixed():
# the posterior standard deviations of X beta are those of B.cov, while those
# of the joint posterior draws differ by a few percent), and zi from its
# marginal; zi.joint = TRUE (the mean of zero-inflated and ordered beta models): from the joint
# posterior, with the correlation of zi and the fixed effects, if the fit has
# the posterior samples.
pglmm_bayes_predict_draws <- function(object, k, predictor = FALSE, ranef = FALSE, zi.joint = FALSE) {
  fit <- object$inla.model
  fixed.names <- if (!is.null(fit$names.fixed)) fit$names.fixed else rownames(fit$summary.fixed)
  zi.row <- function(nm) grep("zero-probability", nm, fixed = TRUE)[1]
  # (ziformula with covariates: draws of its coefficients, zi.coef, instead of zi)
  zi.A <- object$zi.scaling
  is.hurdle <- !is.null(fit$hurdle) # (the probability of zero is independent of the rest)
  is.ordinal <- isTRUE(object$cut.setup$ordinal)
  configs <- !is.null(fit$misc$configs)
  if ((predictor || ranef) && !configs) {
    phyr_abort("se.fit and interval with the random effects (re.form = NULL) of models fitted with ",
               "bayes = TRUE need the posterior samples: refit the model with posterior.sample = ",
               "TRUE, or use re.form = NA.")
  }
  if (!predictor && !ranef && !(zi.joint && configs)) {
    zi <- NULL
    i <- zi.row(rownames(fit$summary.hyperpar))
    if (!is.na(i) && !is.null(fit$marginals.hyperpar)) {
      zi <- INLA::inla.rmarginal(k, fit$marginals.hyperpar[[i]])
    } else if (is.hurdle) {
      zi <- pglmm_bayes_zi_quantile(fit, stats::runif(k))
    }
    return(list(beta = pglmm_bayes_draw_fixed(object, k), zi = zi,
                cuts = if (!is.null(object$cut.setup) && (!is.ordinal || zi.joint)) pglmm_bayes_cut_draws(fit, object$cut.setup, k),
                zi.coef = if (!is.null(zi.A)) pglmm_bayes_zi_draws(fit, zi.A, k)))
  }
  sr.names <- setdiff(names(fit$summary.random), "inla_cut")
  cut.name <- if (is.ordinal && length(object$cut.setup$start) > 1) "inla_cut"
  sel <- if (predictor) {
    if (pglmm_bayes_has_A(object)) "APredictor" else "Predictor"
  } else {
    c(fixed.names, if (ranef) sr.names, cut.name)
  }
  draws <- pglmm_bayes_posterior_draws(fit, k, sel)
  latent <- draws$latent
  hyper <- draws$hyper
  rownames(hyper) <- pglmm_bayes_cor_draw_names(rownames(hyper))
  i <- zi.row(rownames(hyper))
  n <- nrow(object$X)
  # (ordinal models: the cutpoints are latent values, after those of the observations in the linear
  # predictor, see pglmm_bayes_ordinal_args())
  ordinal_cuts <- function() {
    if (!predictor || is.null(cut.name)) return(pglmm_bayes_ordinal_cuts(object$cut.setup, latent))
    cuts <- latent[n + seq_len(length(object$cut.setup$start) - 1), , drop = FALSE]
    pglmm_bayes_ordinal_cuts(object$cut.setup, cuts = cuts, k = k)
  }
  out <- list(zi = if (!is.na(i)) hyper[i, ] else if (is.hurdle) pglmm_bayes_zi_quantile(fit, stats::runif(k)),
              # (the cutpoints of ordered beta models: a 2 x k matrix)
              cuts = if (is.ordinal) ordinal_cuts() else if (!is.null(object$cut.setup)) {
                x <- hyper[pglmm_bayes_cut_rows(rownames(hyper)), , drop = FALSE]
                pglmm_bayes_cutpoints(object$cut.setup, if (nrow(x)) x else matrix(0, 1, k))
              },
              zi.coef = if (!is.null(zi.A)) if (is.hurdle) pglmm_bayes_zi_draws(fit, zi.A, k) else zi.A %*% hyper[pglmm_bayes_zi_rows(rownames(hyper)), , drop = FALSE])
  if (predictor) {
    out$eta <- latent[seq_len(nrow(object$X)), , drop = FALSE]
    return(out)
  }
  out$beta <- latent[match(paste0(fixed.names, ":1"), rownames(latent)), , drop = FALSE]
  if (ranef) {
    rows <- if (is.null(object$bayes_sparse)) pglmm_ranef_bayes(object, rows = TRUE)
    sparse.report <- object$bayes_sparse$report
    if (!is.null(object$bayes_sparse) && is.null(sparse.report)) pglmm_ranef_bayes(object) # (its error)
    # (spatial terms: the draws of the nodes of the mesh too, by term, for
    # the field at new locations, see pglmm_predict_ranef())
    out$latent <- list()
    for (nm in names(object$bayes_sparse$fields)) {
      i <- match(nm, names(sparse.report))
      out$latent[[nm]] <- latent[startsWith(rownames(latent), paste0(sr.names[i], ":")), , drop = FALSE]
    }
    out$u <- lapply(seq_along(sr.names), function(i) {
      # the rows of the term in the samples (named "<term>:<index>")
      R <- latent[startsWith(rownames(latent), paste0(sr.names[i], ":")), , drop = FALSE]
      if (is.null(sparse.report)) {
        R[rows[[i]], , drop = FALSE]
      } else if (!is.null(sparse.report[[i]]$Dlev)) {
        as.matrix(sparse.report[[i]]$Dlev %*% R)
      } else {
        R[sparse.report[[i]]$rows, , drop = FALSE]
      }
    })
    prec <- hyper[match(paste0("Precision for ", sr.names), rownames(hyper)), , drop = FALSE]
    out$s2 <- 1 / prec
    # (the correlations of intercepts and slopes, by pair)
    cor.pairs <- pglmm_cor_pairs(object)
    out$cor <- lapply(cor.pairs, function(pair) {
      hyper[paste0("Cor for ", sr.names[match(pair[1], names(object$bayes_sparse$report))]), ]
    })
    # (spatial terms: the squares of their standard deviations)
    sd.rows <- match(paste0("Stdev for ", sr.names), rownames(hyper))
    if (any(!is.na(sd.rows))) out$s2[!is.na(sd.rows), ] <- hyper[sd.rows[!is.na(sd.rows)], , drop = FALSE]^2
  }
  out
}

# Simulations from a model fitted with bayes = TRUE: draws of the mean of the
# response (re.form = NULL: from the posterior of the fitted values; re.form =
# NA: from the posterior of the fixed effects, plus the offset and new values
# of the random effects drawn with their posterior mean variances), then
# responses drawn from the family with these means (gaussian: plus the
# residual errors). full = TRUE draws from the joint posterior
# (pglmm_bayes_posterior_draws()), full = FALSE from the marginal posteriors of each
# fitted value or fixed effect (fits without the marginals of the linear
# predictor, return.fitted.marginals = FALSE: from the joint posterior). Columns
# with missing values (e.g. from the tails of the marginals) are drawn again,
# up to ntry times. With sparse_method = "flow", the linear predictor of the
# observations is APredictor, and the fixed effects are inla_X1, inla_X2, ...
bayes_simulate <- function(object, nsim = 250, re.form, ntry = 5, full = FALSE) {
  cond <- is.null(re.form)
  if (!cond && !(identical(re.form, NA) ||
                 (inherits(re.form, "formula") && identical(deparse(re.form), "~0")))) {
    phyr_abort("For models fitted with bayes = TRUE, re.form must be NULL or NA.")
  }
  fit <- object$inla.model
  flow <- pglmm_bayes_has_A(object)
  has.configs <- !is.null(fit$misc$configs)
  if (cond && !full && is.null(fit$marginals.linear.predictor) && is.null(fit$marginals.fitted.values)) {
    if (!has.configs) {
      phyr_abort("simulate() needs the marginals of the fitted values (return.fitted.marginals = TRUE) ",
                 "or the posterior samples (posterior.sample = TRUE); refit the model with one of them.")
    }
    full <- TRUE
  }
  if (full && !has.configs) {
    phyr_abort("simulate(full = TRUE) needs the posterior samples: refit the model with ",
               "posterior.sample = TRUE.")
  }
  n <- nrow(object$X)
  spec <- pglmm_family_spec(object$family) # NULL for gaussian
  linkinv <- if (is.null(spec)) identity else spec$linkinv
  trials <- pglmm_trials_family(object$family)
  size <- if (trials) rep_len(pglmm_binomial_size(object), n) else 1
  value <- if (!is.null(spec)) pglmm_disp_value(object, spec)
  pw <- if (is.null(object$prior.weights)) 1 else object$prior.weights
  if (!is.null(object$prior.weights) && !is.null(spec) && !trials) {
    # (weights of the log-likelihood of poisson and negative binomial models,
    # as with bayes = FALSE)
    phyr_warn("ignoring prior weights")
  }

  # k draws of the mean (of the count distribution, for zero-inflated
  # families), as an n x k matrix
  draw_mu <- function(k) {
    if (cond) {
      if (full) {
        eta <- pglmm_bayes_posterior_draws(fit, k, if (flow) "APredictor" else "Predictor")$latent
        linkinv(unname(eta[seq_len(n), , drop = FALSE]))
      } else if (!is.null(fit$marginals.linear.predictor)) {
        # draws of the linear predictor (those of the interpolated marginals of
        # the fitted values can be slightly negative near zero)
        linkinv(do.call(rbind, lapply(fit$marginals.linear.predictor[seq_len(n)],
                                      INLA::inla.rmarginal, n = k)))
      } else {
        mu <- do.call(rbind, lapply(fit$marginals.fitted.values[seq_len(n)], INLA::inla.rmarginal, n = k))
        # (means of the other families are positive; those of gaussian models are not)
        if (is.null(spec)) mu else pmax(mu, 0)
      }
    } else {
      beta.draws <- if (full) {
        # (the names of INLA: inla_X1, ...; fits of phyr 1.9.7 or earlier
        # without sparse_method = "flow": those of the formula)
        fixed.names <- if (!is.null(fit$names.fixed)) fit$names.fixed else rownames(fit$summary.fixed)
        pglmm_bayes_posterior_draws(fit, k, fixed.names)$latent
      } else {
        pglmm_bayes_draw_fixed(object, k)
      }
      linkinv(as.matrix(object$X %*% beta.draws) + pglmm_offset(object) + pglmm_sim_ranef_bayes(object, k))
    }
  }
  # responses for the means mu (an n x k matrix)
  respond <- function(mu) {
    if (is.null(spec)) {
      # with prior weights w, the residual variance is s2resid / w
      return(mu + sqrt(as.numeric(object$s2resid) / pw) * matrix(stats::rnorm(length(mu)), nrow(mu)))
    }
    y <- matrix(spec$simulate(as.vector(mu), value, rep_len(size, length(mu))), nrow(mu))
    # binomial proportions with the numbers of trials as weights: proportions
    if (trials && !is.null(object$prior.weights)) y <- y / size
    y
  }

  sim <- respond(draw_mu(nsim))
  for (i in seq_len(ntry)) {
    bad <- which(colSums(is.na(sim)) > 0)
    if (!length(bad)) break
    sim[, bad] <- respond(draw_mu(length(bad)))
  }
  if (anyNA(sim)) {
    phyr_warn("Simulation resulted in some NA values after ", ntry, " tries. Consider increasing ntry or using full = TRUE")
  }
  sim
}

# New values of the random effects of a model fitted with bayes = TRUE, drawn
# with the posterior mean standard deviations of its terms (sd.terms), summed for
# each observation (an n x nsim matrix). The terms are those of the sparse
# code: from the covariance matrices in random.effects (dense fits, and
# random.effects lists), or from the formula and cov_ranef (sparse fits, which
# keep no covariance matrices).
pglmm_sim_ranef_bayes <- function(object, nsim) {
  n <- nrow(object$X)
  obs <- rownames(object$data)
  if (is.null(obs)) obs <- as.character(seq_len(n))
  re <- object$random.effects
  has.cov <- length(re) && all(vapply(re, function(z) length(z) > 0, TRUE))
  tm <- if (has.cov) {
    # (without the message for pglmm() that a covariance matrix is that of a
    # phylogeny, which should be given instead)
    suppressMessages(pglmm_sparse_terms_re(re, obs))
  } else {
    cov.ranef <- object$cov_ranef
    if (!is.list(cov.ranef)) cov.ranef <- NULL
    # the repulsion of the fit (one value for each phylogenetic variable of
    # nested terms, see pglmm_re_repulsion()), with the positive definite
    # precision matrices of phylo_repulsion_kirchhoff()
    nested.terms <- Filter(function(re.term) isTRUE(re.term$nested), object$re_terms)
    repul <- unlist(lapply(nested.terms, function(re.term) re.term$repulsion[re.term$phy]))
    pglmm_sparse_terms(object$formula_original, object$data, cov.ranef,
                       standardize_cov = if (is.null(object$standardize_cov)) "det" else object$standardize_cov,
                       repulsion = if (length(repul)) repul else FALSE, kirchhoff = TRUE)
  }
  if (!is.null(tm$singular)) {
    phyr_abort("simulate() with re.form = NA cannot draw the random effects of a term with a singular ",
               "covariance matrix.")
  }
  term.list <- tm$terms
  sd.terms <- object$ss[names(object$ss) != "residual"]
  if (is.null(names(sd.terms)) || any(names(sd.terms) == "")) {
    # random.effects without names: the terms are named by their position, as
    # by re_term_names() (sd.terms: the terms with one value per level first)
    sd.terms <- object$ss[seq_len(length(object$s2r) + length(object$s2n))]
    labels.k <- function(k, prefix) if (k) paste(prefix, seq_len(k)) else character(0)
    names(sd.terms) <- c(labels.k(length(object$s2r), "non-nested"), labels.k(length(object$s2n), "nested"))
  }
  out <- matrix(0, n, nsim)
  for (nm in names(sd.terms)) {
    if (nm == "1|obs" && !nm %in% names(term.list)) {
      out <- out + matrix(stats::rnorm(n * nsim, 0, sd.terms[[nm]]), n)
      next
    }
    z <- term.list[[nm]]
    if (is.null(z)) {
      phyr_abort("simulate() with re.form = NA cannot find the random term ", nm, ".")
    }
    if (length(z$aux)) {
      phyr_abort("simulate() with re.form = NA is not available yet for models with repulsion.")
    }
    # (correlated terms: the values of both, at once)
    pair <- Filter(function(pair) nm %in% pair, pglmm_cor_pairs(object))
    if (length(pair)) {
      if (nm == pair[[1]][2]) next
      v <- z$field$sample(c(atanh(object$spatial$cor[[names(pair)]])), nsim)
      half <- seq_len(ncol(z$Z))
      out <- out + as.matrix(z$Z %*% (sd.terms[[nm]] * v[half, , drop = FALSE])) +
        as.matrix(term.list[[pair[[1]][2]]]$Z %*% (sd.terms[[pair[[1]][2]]] * v[-half, , drop = FALSE]))
      next
    }
    # (spatial and temporal terms: their precision matrix at the estimated
    # range or rho)
    Q <- if (!is.null(z$field) && length(z$field$par)) {
      pglmm_field_Q(z$field, z$field$unnatural(vapply(z$field$what, function(w) object$spatial[[w]][[nm]], 1, USE.NAMES = FALSE)))
    } else {
      Matrix::forceSymmetric(z$Q)
    }
    L <- Matrix::Cholesky(Q, perm = TRUE, LDL = FALSE, super = FALSE)
    v <- as.matrix(Matrix::solve(L, Matrix::solve(L, matrix(stats::rnorm(nrow(Q) * nsim), ncol = nsim),
                                                  system = "Lt"), system = "Pt"))
    out <- out + as.matrix(z$Z %*% (sd.terms[[nm]] * v))
  }
  out
}

# The summary (marginal.summ) of a monotone function fun of the hyperparameter
# i of INLA: its mean, median or mode
pglmm_bayes_hyper_summary <- function(out, i, fun, marginal.summ) {
  marg <- out$marginals.hyperpar[[i]]
  med <- fun(out$summary.hyperpar[i, "0.5quant"])
  if (marginal.summ == "0.5quant" || is.null(marg)) return(med)
  v <- tryCatch({
    if (marginal.summ == "mean") {
      INLA::inla.emarginal(fun, marg)
    } else {
      INLA::inla.mmarginal(INLA::inla.tmarginal(fun, marg))
    }
  }, error = function(e) NA_real_)
  if (is.finite(v)) v else med
}

pglmm_bayes_inv_summary <- function(out, marginal.summ) {
  hyper.ci <- out$summary.hyperpar[, marginal.summ]
  # (standard deviations of spatial terms: the summaries of their squares)
  is.sd <- startsWith(rownames(out$summary.hyperpar), "Stdev for ")
  to.var <- function(i) if (is.sd[i]) function(x) x^2 else function(x) 1 / x
  marg <- out$marginals.hyperpar
  if (marginal.summ == "0.5quant" || is.null(marg) || length(marg) != length(hyper.ci)) {
    return(ifelse(is.sd, hyper.ci^2, 1 / hyper.ci))
  }
  # (the means of the variances from the marginals on INLA's internal scale,
  # the log precision (or the log standard deviation), over which the
  # densities are smooth: the marginals of the precisions have long grids
  # whose tails near zero, inaccurate, made E[1 / precision] too large for
  # poorly identified variances, by a factor of 3 for an independent term
  # partnered with a spatial one, and up to 1e6 in rare fits)
  marg.int <- out$internal.marginals.hyperpar
  internal.of <- function(i) {
    nm <- names(marg.int)[i]
    if (is.null(marg.int) || length(marg.int) != length(hyper.ci) || is.null(nm)) return(NULL)
    if (startsWith(nm, "Log precision for ") && !is.sd[i]) return(function(log.prec) exp(-log.prec))
    if (startsWith(nm, "log(Stdev) for ") && is.sd[i]) return(function(log.sd) exp(2 * log.sd))
    NULL
  }
  vapply(seq_along(hyper.ci), function(i) {
    v <- tryCatch({
      if (marginal.summ == "mean") {
        f.int <- internal.of(i)
        if (!is.null(f.int)) INLA::inla.emarginal(f.int, marg.int[[i]]) else INLA::inla.emarginal(to.var(i), marg[[i]])
      } else {
        # (from the internal scale too: the transformed marginals of the precisions
        # had NaN in their tails)
        f.int <- internal.of(i)
        INLA::inla.mmarginal(if (is.null(f.int)) INLA::inla.tmarginal(to.var(i), marg[[i]]) else INLA::inla.tmarginal(f.int, marg.int[[i]]))
      }
    }, error = function(e) NA_real_)
    if (is.finite(v)) v else to.var(i)(hyper.ci[i])
  }, 1)
}

# With the default prior of INLA on the precisions (log-gamma(1, 5e-5), whose
# median is log(2) / 5e-5, about 13900, i.e. a variance of 7e-5), a posterior
# that is about the prior shows that the data say little about the variance,
# and that the prior, which gives most of its weight to variances near 0,
# decides the estimate: warned, with the terms
pglmm_bayes_prior_check <- function(out, variances, family, base_family, random.effects, y.scale = 1) {
  summ.hyper <- out$summary.hyperpar
  # (not the precision parameters of Gamma and beta models)
  prec <- grepl("^Precision for ", rownames(summ.hyper))
  med <- summ.hyper[, "0.5quant"] * y.scale^2 # (on the scale of the prior)
  hit <- prec & med > 0.5 * log(2) / 5e-5
  if (!any(hit)) return(invisible(NULL))
  # the names of the terms, in the order of the hyperparameters
  labels.k <- rownames(summ.hyper)
  re.names <- re_term_names(list(random.effects = random.effects))
  idx.re <- which(prec & !grepl("observations", rownames(summ.hyper)))
  if (!is.null(re.names) && length(idx.re) == length(re.names)) labels.k[idx.re] <- re.names
  labels.k[grepl("observations", rownames(summ.hyper)) & prec] <- "residual"
  phyr_warn(check = "variances", terms = labels.k[hit], "The posterior of the variance of ", paste(labels.k[hit], collapse = ", "),
            " is about its prior (the default prior of INLA, log-gamma(1, 5e-5) on the precision, ",
            "which puts most of its weight on variances near 0, about ", signif(1e-4 * y.scale^2, 1), "): the data do not tell ",
            if (sum(hit) > 1) "these variances" else "this variance",
            " from 0, and the estimate is set by the prior. prior = \"pc.prior.auto\" is a weakly ",
            "informative alternative.")
  invisible(NULL)
}

# Initial values of bayes = TRUE with the dense code (sparse = FALSE) and
# ML.init = TRUE: from the fit by maximum likelihood of the dense code
# (gaussian, binomial and poisson models), or of the sparse code (Laplace)
# for the other families, whose terms have the names of random.effects. m:
# the list of pglmm_fit(); formula, data and random.effects: those of the
# dense code (prep_dat_pglmm()). Returns list(s2.init, B.init, disp.init).
pglmm_bayes_dense_ml_init <- function(m, formula, data, random.effects) {
  fam.name <- m$family
  s2.init <- m$s2.init
  B.init <- m$B.init
  disp.init <- NULL
  if (!m$ML.init) return(list(s2.init = s2.init, B.init = B.init))
  # INLA takes the variances in the order of random.effects; the fit gives
  # those of the terms with one value per level (s2r) and of the nested terms
  # (s2n); NULL (the default initial values) if they do not match the terms
  ml_init_s2 <- function(z) {
    nested <- vapply(random.effects, length, 1L) %in% c(1, 2, 4)
    if (length(z$s2r) != sum(!nested) || length(z$s2n) != sum(nested)) return(NULL)
    s2 <- numeric(length(random.effects))
    s2[!nested] <- z$s2r
    s2[nested] <- z$s2n
    s2
  }
  if (fam.name == "gaussian") {
    ML.init.z <- try(pglmm_engine_dense_gaussian(
      formula = formula, data = data, random.effects = random.effects, REML = m$REML,
      s2.init = s2.init, B.init = B.init, reltol = m$reltol, maxit = m$maxit,
      verbose = m$verbose, cpp = m$cpp, optimizer = m$optimizer
    ))
    if (!inherits(ML.init.z, "try-error")) {
      s2 <- ml_init_s2(ML.init.z)
      s2.init <- if (!is.null(s2)) c(s2, ML.init.z$s2resid)
      B.init <- ML.init.z$B[, 1, drop = TRUE]
    } else {
      warning("Initial model fitting with maximum likelihood approach failed.", immediate. = TRUE,
              call. = FALSE)
    }
  } else if (fam.name %in% c("binomial", "poisson")) { # this may take too long if dataset is large...
    if (is.null(s2.init)) s2.init <- 0.25
    ML.init.z <- try(pglmm_engine_dense_pql(
      formula = formula, data = data, family = fam.name, random.effects = random.effects,
      REML = m$REML, s2.init = s2.init, B.init = B.init, reltol = m$reltol, maxit = m$maxit,
      tol.pql = m$tol.pql, maxit.pql = m$maxit.pql, verbose = m$verbose, cpp = m$cpp,
      optimizer = m$optimizer
    ))
    if (!inherits(ML.init.z, "try-error")) {
      s2.init <- ml_init_s2(ML.init.z)
      B.init <- ML.init.z$B[, 1, drop = TRUE]
    } else {
      warning("Initial model fitting with maximum likelihood approach failed.", immediate. = TRUE,
              call. = FALSE)
    }
  } else if (m$prep_re || fam.name == "tweedie") {
    init <- pglmm_bayes_ml_init(
      formula = m$fm_original, data = data, family = fam.name, cov_ranef = m$cov_ranef,
      random.effects = if (!m$prep_re) m$random.effects, REML = m$REML, add.obs.re = m$add.obs.re, maxit = m$maxit,
      standardize_cov = m$standardize_cov, phylo_only = m$phylo_only, terms = names(random.effects),
      repulsion = m$repulsion, B.init = B.init, quiet = m$ML.init.quiet,
      hyper = m$bayes_options$control.family$hyper
    )
    if (!is.null(init)) {
      s2.init <- init$s2
      B.init <- init$B
      disp.init <- init$disp
    }
  } else {
    phyr_warn("ML.init is only available with random terms in the formula for family = \"", fam.name,
              "\" and sparse = FALSE.")
  }
  list(s2.init = s2.init, B.init = B.init, disp.init = disp.init)
}
