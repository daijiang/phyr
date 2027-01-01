# Bayesian fits (INLA) ----
#
# With bayes = TRUE, a spatial term is a model 'spde2.pcmatern' of INLA over
# the nodes of the mesh (the same field as pglmm_field_spde(): Matern of
# smoothness 1, with variance s2 = Stdev^2 and range sqrt(8) / kappa, from the
# same finite element matrices), and a temporal term the model 'ar1' of INLA
# over the integer steps from the first to the last time (the same process
# as pglmm_field_ar1(), whose nodes are the times of the data: with gaps, the
# steps without data are latent values of INLA). Both are linked to the
# observations by the matrix A of control.predictor (A = [I, D_1, D_2, ...],
# as for sparse_method = "flow"; D: the design matrix Z of the term times
# to.latent, the matrix from the columns of the term to the latent values of
# INLA). Nested terms of a mesh and an independent variable (1|sp@site__) are
# replicates of the field, one per level; INLA orders their latent values with
# the nodes varying fastest within each replicate (to.latent: a permutation).
# Nested terms with a phylogeny and a mesh (1|sp__@site__) are not models of
# INLA. Nested terms of an AR1 process are replicates of 'ar1' for an
# independent variable (1|sp@year__), and for a phylogeny (1|sp__@year__), the
# model 'generic0' of the phylogeny grouped by the steps of time, with the
# model 'ar1' for the groups (the Kronecker product of the two precision
# matrices; the latent values of the phylogeny vary the fastest). Space-time
# terms (1|site__@year__) are the spatial field grouped by the steps of time
# in the same way. Priors: for the standard deviation (the precision of 'ar1'), that of
# the other random terms (penalized complexity); for the range, prior.range
# of pglmm_mesh(); for rho, INLA's default. Fixed ranges and rho are fixed
# hyperparameters. Unlike 'generic0' terms, the marginal likelihood of INLA
# includes the log determinant of their precision matrices (logdetC = 0).

# The element of pglmm_bayes_sparse_terms() of a spatial or temporal term z
# of pglmm_sparse_terms()
pglmm_bayes_field_term <- function(z) {
  field <- z$field
  level.labels <- if (isTRUE(z$nested)) z$labels else stats::setNames(data.frame(z$labels, stringsAsFactors = FALSE), z$group)
  is.ar1 <- if (field$type == "kron") vapply(field$factors, function(f) identical(f$type, "ar1"), TRUE) else field$type == "ar1"
  # (space-time terms: below, as spatial fields grouped by the steps of time)
  space.time <- field$type == "kron" && any(is.ar1) && !is.null(field$factors[[which(!is.ar1)]]$mesh)
  steps.of <- function(ar1.field) {
    if (!ar1.field$whole) {
      phyr_abort("The temporal term ", z$name, " has times whose steps are not whole numbers: not available with ",
                 "bayes = TRUE yet (INLA's AR1 is over equally spaced times); use bayes = FALSE, or times in ",
                 "whole units.")
    }
    round(ar1.field$nodes - ar1.field$nodes[1]) + 1
  }
  if (any(is.ar1) && !space.time) {
    # (nested terms: ar1 is one of the two variables, other the other one)
    nested <- field$type == "kron"
    other <- if (nested) field$factors[[which(!is.ar1)]]
    if (nested) field <- field$factors[[which(is.ar1)]]
    step.size <- steps.of(field)
    n.steps <- max(step.size)
    rho <- if (field$fixed) field$natural(field$par)
    out <- list(type = "ar1", what = "rho", fixed.value = list(rho = rho))
    if (!nested) {
      to.latent <- Matrix::sparseMatrix(i = seq_along(step.size), j = step.size, x = 1, dims = c(length(step.size), n.steps))
      out <- c(out, list(idx = seq_len(n.steps), n.cols = n.steps))
    } else {
      n.other <- other$n
      # the time and the level (or node) of each column of the term, whose
      # first variable varies the fastest
      level.grid <- expand.grid(first = seq_len(z$field$factors[[1]]$n), second = seq_len(z$field$factors[[2]]$n))
      time.step <- step.size[level.grid[[which(is.ar1)]]]
      level <- level.grid[[which(!is.ar1)]]
      phy <- z$phy[!is.ar1]
      latent <- if (phy) (time.step - 1) * n.other + level else (level - 1) * n.steps + time.step
      to.latent <- Matrix::sparseMatrix(i = seq_along(latent), j = latent, x = 1, dims = c(length(latent), n.steps * n.other))
      out <- c(out, if (phy) {
        list(idx = rep(seq_len(n.other), n.steps), groups = rep(seq_len(n.steps), each = n.other),
             C = pglmm_field_Q(other), values = seq_len(n.other), logdetC = n.steps * other$logdet(NULL))
      } else {
        list(idx = rep(seq_len(n.steps), n.other), reps = rep(seq_len(n.other), each = n.steps))
      }, list(n.cols = n.steps * n.other))
    }
  } else if (space.time) {
    time.field <- field$factors[[which(is.ar1)]]
    spde <- field$factors[[which(!is.ar1)]]
    step.size <- steps.of(time.field)
    n.steps <- max(step.size)
    n.nodes <- spde$n
    level.grid <- expand.grid(first = seq_len(field$factors[[1]]$n), second = seq_len(field$factors[[2]]$n))
    # (the nodes of the mesh vary the fastest)
    latent <- (step.size[level.grid[[which(is.ar1)]]] - 1) * n.nodes + level.grid[[which(!is.ar1)]]
    to.latent <- Matrix::sparseMatrix(i = seq_along(latent), j = latent, x = 1, dims = c(length(latent), n.steps * n.nodes))
    out <- list(type = "spde", idx = rep(seq_len(n.nodes), n.steps), groups = rep(seq_len(n.steps), each = n.nodes),
                n.cols = n.nodes * n.steps, mesh = spde$mesh, what = c("range", "rho"),
                fixed.value = list(range = spde$mesh$range, rho = if (time.field$fixed) time.field$natural(time.field$par)))
  } else {
    n.rep <- 1L
    if (field$type == "kron") {
      is.spde <- vapply(field$factors, function(f) identical(f$type, "spde"), TRUE)
      if (any(z$phy[!is.spde])) {
        phyr_abort("The nested term ", z$name, " of a phylogeny and a mesh is not available with bayes = TRUE ",
                   "yet; use bayes = FALSE, or a nested term with an independent variable (e.g. 1|sp@site__).")
      }
      spde <- field$factors[[which(is.spde)]]
      n.rep <- field$factors[[which(!is.spde)]]$n
    } else {
      spde <- field
    }
    n.nodes <- spde$n
    perm <- if (field$type == "kron" && !is.spde[1]) {
      # (columns of kronecker(Q_site, I): node * n.rep + level)
      rep(seq_len(n.nodes) - 1L, n.rep) * n.rep + rep(seq_len(n.rep), each = n.nodes)
    } else {
      seq_len(n.nodes * n.rep)
    }
    # (latent value l of INLA is column perm[l] of the term)
    to.latent <- Matrix::sparseMatrix(i = perm, j = seq_along(perm), x = 1)
    out <- list(type = "spde", idx = rep(seq_len(n.nodes), n.rep), reps = if (n.rep > 1) rep(seq_len(n.rep), each = n.nodes),
                n.cols = n.nodes * n.rep, mesh = spde$mesh, what = "range", fixed.value = list(range = spde$mesh$range))
  }
  # the levels from the latent values (Dlev): when each level is one latent
  # value (AR1 terms, and sites at nodes of the mesh, as with the default
  # mesh), ranef() and predict() take them from the summaries of INLA (rows)
  # instead of from posterior samples
  Dlev <- as(as(z$A.levels %*% to.latent, "generalMatrix"), "CsparseMatrix")
  # (weights below 1e-10: the rounding-sized weights of fmesher next to the
  # weight 1 of a site at a node, see pglmm_mesh())
  T.lev <- as(Dlev, "TsparseMatrix")
  real <- abs(T.lev@x) > 1e-10
  T.i <- T.lev@i[real]
  T.j <- T.lev@j[real]
  one.entry <- all(abs(T.lev@x[real] - 1) < 1e-8) && !anyDuplicated(T.i) && length(T.i) == nrow(Dlev)
  report <- if (one.entry) {
    list(rows = (T.j + 1L)[order(T.i)], labels = level.labels)
  } else {
    list(rows = seq_len(nrow(level.labels)), labels = level.labels, Dlev = Dlev)
  }
  c(out[names(out) != "logdetC"], list(name = z$name, nested = z$nested, group = z$group,
              D = as(z$Z %*% to.latent, "CsparseMatrix"), to.latent = to.latent,
              logdetC = if (is.null(out$logdetC)) 0 else out$logdetC, phy = FALSE, labels = level.labels, mean.diag = z$mean.diag, cov.rms = pglmm_rms(z$Z),
              col.labels = z$col.labels, report = report,
              # (the latent values in the support of the levels, for the
              # variational Bayes correction of INLA)
              vb.rows = sort(unique(T.j + 1L))))
}

# The model of INLA of a spatial term (term: pglmm_bayes_field_term()), with
# the penalized complexity prior sigma = c(U, alpha) of its standard deviation
# (P(sd > U) = alpha), and starting values of the standard deviation and
# range (NULL: those of INLA)
pglmm_bayes_spde <- function(term, sigma, sd.init = NULL, range.init = NULL) {
  mesh <- term$mesh
  prior.range <- if (is.null(mesh$range)) mesh$prior.range else c(mesh$range, NA)
  spde <- INLA::inla.spde2.pcmatern(mesh$mesh, prior.range = prior.range, prior.sigma = sigma)
  hyper <- spde$f$hyper.default
  if (!is.null(range.init) && is.finite(range.init) && is.null(mesh$range) && !is.null(hyper$theta1)) {
    spde$f$hyper.default$theta1$initial <- log(range.init)
  }
  # (theta1 is the log range, fixed or not, and theta2 the log standard
  # deviation)
  if (!is.null(sd.init) && is.finite(sd.init) && sd.init > 0 && !is.null(hyper$theta2)) {
    spde$f$hyper.default$theta2$initial <- log(sd.init)
  }
  spde
}

# The hyperparameters of INLA's 'ar1' of a temporal term (term:
# pglmm_bayes_field_term()): the prior of its precision (pc.prec, that of the
# other terms, prec.prior) with its starting value (log.prec.init, NULL: that
# of INLA), and rho fixed or starting from rho.init (NULL: INLA's start)
pglmm_bayes_ar1_hyper <- function(term, prec.prior, log.prec.init = NULL, rho.init = NULL) {
  prec <- if (is.null(prec.prior)) list() else prec.prior$prec
  if (!is.null(log.prec.init) && is.finite(log.prec.init)) prec$initial <- log.prec.init
  # (INLA's internal scale of rho: log((1 + rho) / (1 - rho)))
  rho <- if (!is.null(term$fixed.value$rho)) {
    list(initial = 2 * atanh(term$fixed.value$rho), fixed = TRUE)
  } else if (!is.null(rho.init) && is.finite(rho.init) && abs(rho.init) < 1) {
    list(initial = 2 * atanh(rho.init))
  } else {
    list()
  }
  # (the prior of rho of 'ar1', also for the groups of 'generic0')
  if (!is.null(term$groups)) rho <- c(rho, list(prior = "normal", param = c(0, 0.15)))
  Filter(length, list(prec = prec, rho = rho))
}

# The posterior summaries (marginal.summ) of the parameters of the spatial and
# temporal terms (ranges, rho), with their credible intervals (ci, rows
# "term:range", "term:rho"), from the hyperparameters of INLA ("Range for
# ...", "Rho for ...", "GroupRho for ..."; rows: their positions in
# summary.hyperpar, terms and what: the name of the term and the parameter,
# "range" or "rho", of each one); fixed ones (not
# hyperparameters) are those given to pglmm_mesh() or pglmm_ar1()
pglmm_bayes_field_par <- function(out, rows, terms, what, marginal.summ, sparse_terms) {
  field.terms <- pglmm_bayes_par_terms(sparse_terms)
  res <- list()
  for (w in c("range", "rho", "cor")) {
    f.w <- Filter(function(z) w %in% z$what, field.terms)
    if (!length(f.w)) next
    values <- stats::setNames(rep(NA_real_, length(f.w)), names(f.w))
    for (nm in names(f.w)) if (!is.null(f.w[[nm]]$fixed.value[[w]])) values[[nm]] <- f.w[[nm]]$fixed.value[[w]]
    k <- which(what == w)
    values[terms[k]] <- vapply(rows[k], function(i) pglmm_bayes_hyper_summary(out, i, identity, marginal.summ), 1)
    res[[w]] <- values
  }
  ci <- NULL
  if (length(rows)) {
    ci <- out$summary.hyperpar[rows, c("0.025quant", "0.975quant"), drop = FALSE]
    rownames(ci) <- paste0(terms, ":", what)
  }
  # (the estimates on the scale of the optimization of bayes = FALSE)
  par.values <- vapply(seq_along(terms), function(k) {
    if (what[k] == "range") log(res$range[[terms[k]]]) else atanh(res[[what[k]]][[terms[k]]])
  }, 1)
  list(range = res$range, rho = res$rho, cor = res$cor, ci = ci,
       par = stats::setNames(par.values, paste0(terms, ifelse(what == "range", ":log.range", paste0(":atanh.", what)))))
}

# The terms of pglmm_bayes_sparse_terms() with other parameters than their
# variances: the spatial and temporal terms, by name, and the pairs of correlated
# terms, by the name of the pair
pglmm_bayes_par_terms <- function(sparse_terms) {
  # (NULL with sparse = FALSE)
  out <- as.list(Filter(function(z) z$type %in% c("spde", "ar1", "cor"), sparse_terms))
  names(out) <- vapply(out, function(z) if (z$type == "cor") pglmm_cor_name(z$pair) else z$name, "")
  out
}
