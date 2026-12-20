# Spatial random terms from a mesh (SPDE) ----
#
# A spatial term such as (1 | site__), with cov_ranef = list(site = mesh) and
# mesh = pglmm_mesh(...), is a Gaussian field with a Matern covariance
# (smoothness nu = 1) over the sites, approximated by the SPDE approach of
# Lindgren, Rue and Lindstrom (2011): the field is written on the nodes of a
# triangular mesh, u ~ N(0, s2 Q(kappa)^-1), and the value at a site is a
# linear combination of the values of the corners of its triangle (the rows of
# the projector matrix A of the sites). With the finite element matrices C
# (lumped, diagonal), G1 and G2 of the mesh (fmesher::fm_fem()),
#   Q(kappa) = (kappa^4 C + 2 kappa^2 G1 + G2) / (4 pi kappa^2),
# whose marginal variance is one (away from the boundary of the mesh), so that
# s2 is the variance of the field, and range = sqrt(8) / kappa (the distance
# at which the correlation is about 0.13).
#
# In the sparse code, the term is a term like 1|sp__ (see
# pglmm_sparse_terms()) with Z = A[site of each observation, ] and the
# precision matrix Q(kappa); the pattern of Q does not depend on kappa, so the
# symbolic factorization of M of pglmm_sparse_setup() is done once, and only
# the values of Q (and log|Q|) change with the range.
#
# Precision models with parameters ("fields") ----
#
# A field is the precision matrix of a random term that depends on parameters
# (e.g. the log range of a spatial field; later the correlation of an AR1
# model of time, and their Kronecker product for space-time terms such as
# 1|site__@year__). It is a list with:
#   n: the number of rows of Q;
#   i, j: the entries of the upper triangle of the pattern of Q (0-based);
#   comps: the values of the components of Q on this pattern (a matrix with
#     one column per component), so that the values of Q are
#     comps %*% coef(par): a few vectors of the size of the pattern, whatever
#     the number of parameter values tried;
#   coef(par), dcoef(par): the coefficients of the components, and their
#     derivatives (a matrix with one column per parameter);
#   factor(par): the sparse Cholesky factorization of Q (its symbolic part
#     done once), for log|Q| and the selected inverse of Q;
#   par: the starting values of the parameters (named), with lower and upper
#     bounds, and fixed = TRUE when they are not estimated.
# The values of Q for par are put in place in the values of M of the setup of
# the sparse code (pglmm_field_update()). A new kind of field (e.g. AR1)
# needs only these elements; a Kronecker product of two fields has the
# Kronecker products of their components, with the products of their
# coefficients.

# The precision matrix (symmetric, sparse) of field for the parameters par
pglmm_field_Q <- function(field, par = field$par) {
  Matrix::sparseMatrix(i = field$i, j = field$j, x = as.vector(field$comps %*% field$coef(par)),
                       dims = c(field$n, field$n), symmetric = TRUE, index1 = FALSE)
}

# The SPDE field of a mesh of pglmm_mesh() (the starting value or fixed value
# of the range: mesh$range, or a fifth of the diameter of the sites)
pglmm_field_spde <- function(mesh) {
  fem <- mesh$fem
  pattern <- Matrix::forceSymmetric(abs(fem$c0) + abs(fem$g1) + abs(fem$g2), "U")
  pattern <- as(as(pattern, "generalMatrix"), "TsparseMatrix")
  upper <- pattern@i <= pattern@j
  i <- pattern@i[upper]
  j <- pattern@j[upper]
  # values of the components on the pattern
  at <- function(A) {
    A <- as(as(A, "generalMatrix"), "CsparseMatrix")
    A[cbind(i + 1L, j + 1L)]
  }
  comps <- cbind(at(fem$c0), at(fem$g1), at(fem$g2))
  # Q = (kappa^2 C + 2 G1 + G2 / kappa^2) / (4 pi), kappa^2 = 8 / range^2,
  # with par = log(range): d kappa^2 / d par = -2 kappa^2
  coef <- function(par) {
    kappa2 <- 8 / exp(2 * par[["log.range"]])
    c(kappa2, 2, 1 / kappa2) / (4 * pi)
  }
  dcoef <- function(par) {
    kappa2 <- 8 / exp(2 * par[["log.range"]])
    matrix(c(-2 * kappa2, 0, 2 / kappa2) / (4 * pi), ncol = 1)
  }
  range.init <- if (is.null(mesh$range)) mesh$diameter / 5 else mesh$range
  field <- list(
    type = "spde", n = nrow(fem$c0), i = i, j = j, comps = comps, coef = coef, dcoef = dcoef,
    par = c(log.range = log(range.init)),
    lower = c(log.range = log(mesh$range.bounds[1])), upper = c(log.range = log(mesh$range.bounds[2])),
    fixed = !is.null(mesh$range)
  )
  pglmm_field_add_factor(field)
}

# field with factor(par) (see above), and the positions in the factorization
# of the entries of the pattern of Q (inv.pos), for its selected inverse
# (pglmm_field_Qinv()): the symbolic factorization, and thus these positions,
# are the same for all parameters
pglmm_field_add_factor <- function(field) {
  chol.Q <- Matrix::Cholesky(pglmm_field_Q(field), perm = TRUE, LDL = FALSE, super = TRUE)
  field$factor <- function(par) Matrix::update(chol.Q, pglmm_field_Q(field, par))
  field$inv.pos <- pglmm_sparse_inv_pos(chol.Q, field$i, field$j)
  field
}

# Entries of Q^-1 on the pattern of Q of a field, from its factorization chol.Q
pglmm_field_Qinv <- function(field, chol.Q) {
  if (!is.null(field$inv.pos) && methods::is(chol.Q, "dCHMsuper")) {
    sparse_inv_super_pos(chol.Q@super, chol.Q@pi, chol.Q@px, chol.Q@s, chol.Q@x, field$inv.pos)
  } else {
    pglmm_sparse_inv_at(chol.Q, field$i, field$j)
  }
}

# Entries of M^-1 on the pattern of A (as pglmm_sparse_inv_ia()) and on the
# patterns of the Q of the fields, from one selected inverse when the
# positions in the factorization L are known (supernodal factorizations).
# Returns list(ia = those of A, fields = a list with those of each field).
pglmm_field_Minv <- function(L, setup, fields) {
  n.ia <- length(setup$ia)
  if (!is.null(setup$inv.pos) && methods::is(L, "dCHMsuper") &&
      all(vapply(fields, function(f) !is.null(f$inv.pos), TRUE))) {
    pos <- c(setup$inv.pos, unlist(lapply(fields, function(f) f$inv.pos)))
    values <- sparse_inv_super_pos(L@super, L@pi, L@px, L@s, L@x, pos)
    sizes <- vapply(fields, function(f) length(f$pos), 1L)
    ends <- n.ia + cumsum(sizes)
    return(list(ia = values[seq_len(n.ia)],
                fields = lapply(seq_along(fields), function(f) values[(ends[f] - sizes[f] + 1L):ends[f]])))
  }
  list(ia = pglmm_sparse_inv_ia(L, setup),
       fields = lapply(fields, function(f) pglmm_sparse_inv_at(L, setup$mi[f$pos], setup$mj[f$pos])))
}

# log|Q| from the factorization chol.Q of a field
pglmm_field_logdet <- function(chol.Q) as.numeric(Matrix::determinant(chol.Q, sqrt = FALSE)$modulus)

# The fields of the terms of setup (pglmm_sparse_setup()): for each term k
# with a field, the positions of the entries of its precision matrix in the
# values of M (setup$qx), the factorization of Q and log|Q| at the starting
# parameters. Returns a list (one element per term with a field, empty if
# none).
pglmm_field_terms <- function(setup, terms) {
  fields <- list()
  q.aux <- setup$qa
  key.M <- setup$mi + as.numeric(setup$mj) * q.aux
  for (k in seq_along(terms)) {
    field <- terms[[k]]$field
    if (is.null(field)) next
    offset <- setup$cols[[k]][1] - 1L
    pos <- match((field$i + offset) + as.numeric(field$j + offset) * q.aux, key.M)
    if (anyNA(pos)) phyr_abort("internal error: the pattern of the spatial term ", names(terms)[k],
                               " is not in that of M")
    fields[[length(fields) + 1]] <- list(k = k, name = names(terms)[k], field = field, pos = pos,
                                         logdetQ = terms[[k]]$logdetQ,
                                         # (positions in setup$L of the entries of M^-1 needed)
                                         inv.pos = if (!is.null(setup$L)) {
                                           pglmm_sparse_inv_pos(setup$L, setup$mi[pos], setup$mj[pos])
                                         },
                                         # (2 for the entries off the diagonal, in sums over all entries)
                                         mult = ifelse(field$i == field$j, 1, 2))
  }
  fields
}

# The parameters of all the fields (fields: pglmm_field_terms()) that are
# estimated, with their bounds, named term:parameter
pglmm_field_par <- function(fields) {
  free <- Filter(function(f) !f$field$fixed, fields)
  pick <- function(what) unlist(lapply(free, function(f) {
    stats::setNames(f$field[[what]], paste0(f$name, ":", names(f$field$par)))
  }))
  list(par = pick("par"), lower = pick("lower"), upper = pick("upper"))
}

# setup with the values of Q (and log|Q|) of the fields for the parameters par
# (the estimated ones, in the order of pglmm_field_par(); NULL: those of the
# fields), and the fields with their parameters and the factorizations of their Q
pglmm_field_update <- function(setup, fields, par = NULL) {
  offset <- 0L
  for (f in seq_along(fields)) {
    field <- fields[[f]]$field
    if (!field$fixed && !is.null(par)) {
      n.par <- length(field$par)
      field$par[] <- par[offset + seq_len(n.par)]
      offset <- offset + n.par
    }
    setup$qx[fields[[f]]$pos] <- as.vector(field$comps %*% field$coef(field$par))
    chol.Q <- field$factor(field$par)
    logdetQ <- pglmm_field_logdet(chol.Q)
    setup$logdetQ <- setup$logdetQ - fields[[f]]$logdetQ + logdetQ
    fields[[f]]$logdetQ <- logdetQ
    fields[[f]]$chol <- chol.Q
    fields[[f]]$field <- field
  }
  list(setup = setup, fields = fields)
}

# Gradient of pglmm_sparse_LL() over the estimated parameters of the fields
# (in the order of pglmm_field_par()), from evaluation = pglmm_sparse_eval()
# with setup and fields of pglmm_field_update(). Only Q depends on them, so
# with dQ = d Q / d par (on the block of the term),
#   d log|V| = tr(M^-1 dQ) - tr(Q^-1 dQ),
# from the selected inverses of M (on the pattern of Q) and of Q, and with
# U = M^-1 R (pglmm_sparse_eval()), dG = U' dQ U for G = [X Y]' V^-1 [X Y];
# then as in pglmm_sparse_LL_grad().
pglmm_field_LL_grad <- function(setup, fields, evaluation, REML,
                                Minv.fields = pglmm_field_Minv(evaluation$L, setup, fields)$fields, s2 = NULL) {
  n <- setup$n
  p <- setup$p
  cols.X <- seq_len(p)
  col.Y <- p + 1L
  B <- evaluation$Bs
  XiVX.inv <- if (REML) solve(evaluation$XiVX)
  # (with s2: at the residual variance s2 instead of its estimate, as
  # pglmm_sparse_LL_grad())
  inv.s2 <- if (is.null(s2)) (if (REML) n - p else n) / evaluation$rss else 1 / s2
  unlist(lapply(which(vapply(fields, function(f) !f$field$fixed, TRUE)), function(i.field) {
    f <- fields[[i.field]]
    field <- f$field
    dQ.values <- field$comps %*% field$dcoef(field$par) # one column per parameter
    Minv <- Minv.fields[[i.field]]
    Qinv <- pglmm_field_Qinv(field, f$chol)
    U.k <- evaluation$U[setup$cols[[f$k]], , drop = FALSE]
    vapply(seq_len(ncol(dQ.values)), function(l) {
      dQ <- Matrix::sparseMatrix(i = field$i, j = field$j, x = dQ.values[, l], dims = c(field$n, field$n),
                                 symmetric = TRUE, index1 = FALSE)
      dlogdetV <- sum(f$mult * (Minv - Qinv) * dQ.values[, l])
      dG <- as.matrix(Matrix::crossprod(U.k, dQ %*% U.k))
      dG.X <- dG[cols.X, cols.X, drop = FALSE]
      d.rss <- dG[col.Y, col.Y] - 2 * sum(dG[col.Y, cols.X] * B) + sum(B * (dG.X %*% B))
      0.5 * (inv.s2 * d.rss + dlogdetV + if (REML) sum(XiVX.inv * dG.X) else 0)
    }, 1)
  }))
}

# Maximization of the profiled (restricted) likelihood of a gaussian model
# with fields over the variances (relative to the residual one, multiplied by
# their scale factors, as in pglmm_sparse_gaussian_optim()) and the parameters
# of the fields (e.g. the log range), jointly with nlminb() and the analytic
# gradient, with the restarts of pglmm_optim_corners(). With the
# derivative-free optimizers, the parameters of the fields are optimized in an
# outer loop (optimize() for one parameter, nlminb() otherwise), with the
# variances optimized for each value. Returns the result of
# pglmm_sparse_gaussian_optim() at the best parameters, with the setup and
# the fields for them.
pglmm_field_gaussian_optim <- function(setup, fields, scale.factors, pairs, REML, s2.init = NULL,
                                       reltol = 1e-10, maxit = 500, verbose = FALSE, optimizer = "nlminb",
                                       warn = TRUE) {
  field.par <- pglmm_field_par(fields)
  # setup and fields at the starting parameters (log|Q| of the setup is
  # updated from that of the fields, so they are kept together)
  updated <- pglmm_field_update(setup, fields)
  setup <- updated$setup
  fields <- updated$fields
  if (!length(field.par$par)) {
    result <- pglmm_sparse_gaussian_optim(setup, scale.factors, pairs, REML, s2.init, reltol, maxit, verbose, optimizer)
    return(c(result, list(setup = setup, fields = fields, field.par = numeric(0))))
  }
  result <- if (optimizer %in% c("nlminb", "lbfgs")) {
    pglmm_field_optim_joint(setup, fields, field.par, scale.factors, pairs, REML, s2.init, reltol, maxit, verbose)
  } else {
    pglmm_field_optim_profile(setup, fields, field.par, scale.factors, pairs, REML, s2.init, reltol, maxit,
                              verbose, optimizer)
  }
  names(result$field.par) <- names(field.par$par)
  # a parameter at its bound: the range is not well estimated by the data
  at.bound <- abs(result$field.par - field.par$lower) < 1e-3 | abs(result$field.par - field.par$upper) < 1e-3
  if (warn && any(at.bound)) {
    phyr_warn("The estimated ", paste(names(result$field.par)[at.bound], collapse = ", "),
              " is at its bound: the data do not estimate the range well (give a fixed range with ",
              "pglmm_mesh(range = ), or compare a few ranges by their log-likelihood).")
  }
  result
}

# The joint optimization of pglmm_field_gaussian_optim()
pglmm_field_optim_joint <- function(setup, fields, field.par, scale.factors, pairs, REML, s2.init, reltol, maxit,
                                    verbose) {
  n.terms <- length(scale.factors)
  var.idx <- seq_len(n.terms)
  var.init <- if (is.null(s2.init)) rep(1, n.terms) else pglmm_s2_init(s2.init, n.terms, resid = TRUE) * scale.factors
  cache <- new.env(parent = emptyenv())
  fn <- function(x) {
    theta <- sqrt(pmax(x[var.idx], 0) / scale.factors)
    cache$ev <- NULL # (frees the previous factorization before the next one)
    updated <- tryCatch(pglmm_field_update(setup, fields, x[-var.idx]), error = function(e) NULL)
    evaluation <- if (!is.null(updated)) tryCatch(pglmm_sparse_eval(theta, updated$setup), error = function(e) NULL)
    cache$x <- x
    cache$theta <- theta
    cache$updated <- updated
    cache$ev <- evaluation
    LL <- pglmm_sparse_LL_value(evaluation, if (is.null(updated)) setup else updated$setup, REML)
    if (verbose) show(c(LL = LL, theta = theta, exp(x[-var.idx])))
    LL
  }
  gradient <- function(x) {
    if (!identical(cache$x, x)) fn(x)
    if (is.null(cache$ev)) return(rep(NA_real_, length(x)))
    # (one selected inverse of M for the variances and the fields)
    Minv <- pglmm_field_Minv(cache$ev$L, cache$updated$setup, cache$updated$fields)
    grad.var <- pglmm_sparse_LL_grad(cache$theta, cache$updated$setup, cache$ev, REML, Minv.ia = Minv$ia) /
      (2 * cache$theta * scale.factors)
    grad <- c(grad.var, pglmm_field_LL_grad(cache$updated$setup, cache$updated$fields, cache$ev, REML,
                                            Minv.fields = Minv$fields))
    grad[!is.finite(grad)] <- NA
    grad
  }
  ctrl <- list(rel.tol = reltol, eval.max = maxit, iter.max = maxit)
  lower <- c(rep(pglmm_var_lb, n.terms), field.par$lower)
  upper <- c(rep(Inf, n.terms), field.par$upper)
  run <- function(x, iter.max = maxit) {
    pglmm_laplace_optim(fn, pmin(pmax(x, lower), upper), lower, modifyList(ctrl, list(iter.max = iter.max)),
                        grad = gradient, upper = upper)
  }
  corner.fit <- pglmm_optim_corners(run, c(var.init, field.par$par), pairs, var.idx = var.idx)
  par <- corner.fit$par[-var.idx]
  updated <- pglmm_field_update(setup, fields, par)
  theta <- sqrt(pglmm_var_snap(corner.fit$par[var.idx]) / scale.factors)
  convcode <- corner.fit$convergence
  list(theta = theta, LL = pglmm_sparse_LL(theta, updated$setup, REML), convcode = convcode,
       conv.msg = if (convcode != 0) paste0("nlminb: ", corner.fit$message),
       n.eval = corner.fit$evaluations[["function"]], setup = updated$setup, fields = updated$fields,
       field.par = par)
}

# The profile optimization of pglmm_field_gaussian_optim() (derivative-free
# optimizers)
pglmm_field_optim_profile <- function(setup, fields, field.par, scale.factors, pairs, REML, s2.init, reltol, maxit,
                                      verbose, optimizer) {
  cache <- new.env(parent = emptyenv())
  cache$s2 <- s2.init
  cache$best <- Inf
  cache$n.eval <- 0
  profile <- function(par) {
    updated <- pglmm_field_update(setup, fields, par)
    result <- pglmm_sparse_gaussian_optim(updated$setup, scale.factors, pairs, REML, cache$s2, reltol, maxit,
                                          FALSE, optimizer)
    cache$n.eval <- cache$n.eval + result$n.eval
    if (is.finite(result$LL) && result$LL < 1e10) cache$s2 <- result$theta^2 # warm start
    if (result$LL < cache$best) {
      cache$best <- result$LL
      cache$result <- c(result, updated, list(field.par = par))
    }
    if (verbose) show(c(LL = result$LL, exp(par), theta = result$theta))
    result$LL
  }
  if (length(field.par$par) == 1) {
    stats::optimize(profile, c(field.par$lower, field.par$upper), tol = 1e-4)
  } else {
    stats::nlminb(field.par$par, profile, lower = field.par$lower, upper = field.par$upper,
                  control = list(rel.tol = 1e-8))
  }
  result <- cache$result
  result$n.eval <- cache$n.eval # (evaluations of the likelihood in all the inner optimizations)
  result
}

# The estimated (or fixed) ranges of the fields of a fit, by term
pglmm_field_ranges <- function(fields) {
  stats::setNames(vapply(fields, function(f) exp(f$field$par[["log.range"]]), 1),
                  vapply(fields, function(f) f$name, ""))
}

# Meshes for spatial terms ----

#' Mesh for a spatial random term of pglmm()
#'
#' Builds a triangular mesh over the locations of the sites, for a spatial
#' random term of [pglmm()] such as `(1 | site__)`, given as
#' `cov_ranef = list(site = pglmm_mesh(...))`. The term is then a Gaussian field
#' with a Matern covariance (smoothness 1) over space, whose variance and range
#' are estimated by `pglmm()` (with the sparse precision matrix of the SPDE
#' approach of Lindgren et al. 2011). Each site has one location. This is a
#' prototype: only gaussian models with `bayes = FALSE` can use it for now.
#'
#' In the fitted model, `summary()` gives the range (the distance at which the
#' correlation of the field is about 0.13), `ranef()` the values of the field
#' at the sites (with `condVar = TRUE`, their conditional standard deviations),
#' and `confint()` a profile interval of the range (row `"1|site__:range"`)
#' with those of the variances. `predict()` and `simulate()` with `newdata`
#' give the field at new sites from their locations: the columns of the
#' formula of `coords` (or named as the columns of `coords`) in `newdata`, or
#' sites given to `pglmm_mesh()` without data. The non-spatial term of the
#' sites, `(1 | site)`, has no value at new sites: use `allow.new.levels = TRUE`
#' (its effect is then zero). Refits (e.g. [pglmm_boot_LRT()]) estimate the
#' range again.
#'
#' @param coords The locations of the sites: a matrix or data frame with two
#'   numeric columns (e.g. x and y) and the names of the sites as row names; or
#'   a one-sided formula such as `~ x + y`, with `data` and `group`.
#' @param data,group With a formula as `coords`: the data (e.g. those of
#'   `pglmm()`) and the name of its column of the sites. Each site must have a
#'   single location.
#' @param mesh A mesh made with `fmesher::fm_mesh_2d()` (or `INLA::inla.mesh.2d()`)
#'   to use instead of the default one.
#' @param max.edge,cutoff,offset Arguments of `fmesher::fm_mesh_2d()` for the default
#'   mesh: the largest length of the edges of the triangles (inside the domain
#'   of the sites, and in its extension), the smallest distance between nodes,
#'   and the width of the extension. By default, `max.edge` is a fifteenth of the
#'   diameter of the sites (and three times that in the extension), `cutoff` a
#'   fifth of `max.edge`, and `offset` a fifth and a half of the diameter. The
#'   mesh should have edges shorter than about a fifth of the range.
#' @param range A fixed range of the field (the distance at which the
#'   correlation is about 0.13), not estimated; `NULL` (default): estimated.
#' @return An object of class `pglmm_mesh`.
#' @examples
#' \donttest{
#' if (requireNamespace("fmesher", quietly = TRUE)) {
#'   set.seed(1)
#'   xy <- data.frame(site = paste0("s", 1:60), X = runif(60, 0, 10), Y = runif(60, 0, 10))
#'   d <- merge(expand.grid(sp = paste0("sp", 1:5), site = xy$site), xy)
#'   d$x <- rnorm(nrow(d))
#'   d$y <- 0.5 * d$x + sin(d$X / 2) + rnorm(5)[as.integer(factor(d$sp))] + rnorm(nrow(d))
#'   mesh <- pglmm_mesh(~ X + Y, data = d, group = "site")
#'   fit <- pglmm(y ~ x + (1 | sp) + (1 | site__), data = d, cov_ranef = list(site = mesh))
#'   print(summary(fit))
#'   print(head(ranef(fit)[["1|site__"]]))
#'   # a new site, from its location
#'   predict(fit, newdata = data.frame(sp = "sp1", site = "new", X = 5, Y = 5, x = 0),
#'           allow.new.levels = TRUE)
#' }
#' }
#' @references Lindgren F, Rue H, Lindstrom J (2011). An explicit link between
#'   Gaussian fields and Gaussian Markov random fields: the stochastic partial
#'   differential equation approach. Journal of the Royal Statistical Society B
#'   73: 423-498.
#' @export
pglmm_mesh <- function(coords, data = NULL, group = NULL, mesh = NULL, max.edge = NULL, cutoff = NULL,
                       offset = NULL, range = NULL) {
  pglmm_need_pkgs("fmesher", "pglmm_mesh")
  coord.vars <- if (inherits(coords, "formula")) all.vars(coords) else colnames(coords)
  coords <- pglmm_mesh_coords(coords, data, group)
  diameter <- sqrt(sum(apply(coords, 2, function(x) diff(range(x)))^2))
  if (!is.finite(diameter) || diameter <= 0) phyr_abort("The sites should have at least two different locations.")
  if (is.null(mesh)) {
    if (is.null(max.edge)) max.edge <- diameter / 15
    if (length(max.edge) == 1) max.edge <- c(max.edge, 3 * max.edge)
    if (is.null(cutoff)) cutoff <- max.edge[1] / 5
    if (is.null(offset)) offset <- c(diameter / 5, diameter / 2)
    mesh <- fmesher::fm_mesh_2d(loc = coords, max.edge = max.edge, cutoff = cutoff, offset = offset)
  }
  if (!is.null(range) && (!is.numeric(range) || length(range) != 1 || !is.finite(range) || range <= 0)) {
    phyr_abort("range should be a positive number (or NULL, to estimate it).")
  }
  fem <- fmesher::fm_fem(mesh, order = 2)
  fem <- lapply(fem[c("c0", "g1", "g2")], function(x) as(as(x, "generalMatrix"), "CsparseMatrix"))
  A <- as(as(fmesher::fm_basis(mesh, loc = coords), "generalMatrix"), "CsparseMatrix")
  if (any(Matrix::rowSums(A) < 1 - 1e-8)) phyr_abort("Some sites are outside the mesh.")
  rownames(A) <- rownames(coords)
  # bounds of the range: half the median length of the edges of the mesh,
  # and ten times the diameter of the sites
  tv <- mesh$graph$tv
  loc <- mesh$loc[, 1:2, drop = FALSE]
  edge.len <- sqrt(rowSums((loc[tv[, 1], ] - loc[tv[, 2], ])^2))
  structure(list(mesh = mesh, coords = coords, coord.vars = coord.vars, fem = fem, A = A, range = range,
                 diameter = diameter,
                 range.bounds = c(stats::median(edge.len) / 2, 10 * diameter), n.nodes = nrow(fem$c0)),
            class = "pglmm_mesh")
}

# The locations of the sites for pglmm_mesh(): a matrix with two columns and
# the sites as row names
pglmm_mesh_coords <- function(coords, data, group) {
  if (inherits(coords, "formula")) {
    if (is.null(data) || is.null(group)) phyr_abort("With a formula as coords, give data and group.")
    vars <- all.vars(coords)
    if (length(vars) != 2) phyr_abort("coords should name two columns, e.g. ~ x + y.")
    if (!all(c(vars, group) %in% names(data))) {
      phyr_abort("data has no column ", paste(setdiff(c(vars, group), names(data)), collapse = ", "), ".")
    }
    site <- as.character(data[[group]])
    xy <- as.matrix(data[vars])
    first <- !duplicated(site)
    coords <- xy[first, , drop = FALSE]
    rownames(coords) <- site[first]
    moved <- rowSums(abs(xy - coords[site, , drop = FALSE])) > 0
    if (any(moved, na.rm = TRUE)) {
      phyr_abort("Some sites have more than one location (e.g. ", site[which(moved)[1]], "): each site ",
                 "should have a single location.")
    }
  }
  coords <- as.matrix(coords)
  if (ncol(coords) != 2 || !is.numeric(coords)) phyr_abort("coords should have two numeric columns.")
  if (is.null(rownames(coords)) || anyDuplicated(rownames(coords))) {
    phyr_abort("coords should have the (unique) names of the sites as row names.")
  }
  if (anyNA(coords)) phyr_abort("coords has missing values.")
  coords
}

#' @export
print.pglmm_mesh <- function(x, ...) {
  cat("Mesh of ", nrow(x$coords), " sites with ", x$n.nodes, " nodes; range ",
      if (is.null(x$range)) "estimated" else paste("fixed at", format(x$range)), "\n", sep = "")
  invisible(x)
}

#' @export
plot.pglmm_mesh <- function(x, ...) {
  plot(x$mesh, ...)
  graphics::points(x$coords, col = "red", pch = 19, cex = 0.5)
  invisible(x)
}

# The precision of a mesh of cov_ranef for the levels (sites) of a grouping
# variable, in the format of pglmm_sparse_tree() (tree.info), with the field
# and the rows of the projector matrix A for the levels
pglmm_mesh_tree_info <- function(mesh, group.name, levels) {
  miss <- setdiff(levels, rownames(mesh$A))
  if (length(miss)) pglmm_stop_missing_levels(group.name, levels, rownames(mesh$A), what = "mesh")
  field <- pglmm_field_spde(mesh)
  list(Q = pglmm_field_Q(field), logdetQ = pglmm_field_logdet(field$factor(field$par)), field = field, A = mesh$A, tip.label = rownames(mesh$A),
       node.label = paste0("node", seq_len(field$n)), tip.var = rep(1, nrow(mesh$A)), mean.diag = 1,
       tree = mesh, is.field = TRUE)
}

# Error for a spatial term (grouping variable g) in a model that the prototype
# does not fit yet (what: e.g. "nested terms")
pglmm_field_stop_term <- function(g, what) {
  phyr_abort("The spatial term of ", g, " (a mesh in cov_ranef) cannot be used with ", what, " yet.")
}

# Error for a mesh in cov_ranef with a model that the prototype does not fit
# yet: only gaussian models with the sparse code and bayes = FALSE (no known
# sampling variances, no random.effects lists)
pglmm_field_check_model <- function(cov_ranef, family, bayes, sparse, has.sv, prep_re) {
  if (!any(vapply(cov_ranef, inherits, TRUE, "pglmm_mesh"))) return(invisible(TRUE))
  if (bayes) phyr_abort("Spatial terms (a mesh in cov_ranef) are not available with bayes = TRUE yet.")
  if (!isTRUE(sparse)) phyr_abort("Spatial terms (a mesh in cov_ranef) need sparse = TRUE.")
  if (family != "gaussian" || has.sv || !prep_re) {
    phyr_abort("Spatial terms (a mesh in cov_ranef) are only available for gaussian models for now.")
  }
  invisible(TRUE)
}

# Values of spatial fields at sites ----

# The estimates (and with condVar, the conditional standard deviations) of a
# spatial term z of a fit (sp: object$sparse, setup: its setup, offset: the
# position of the first column of the term in u, evaluation:
# pglmm_sparse_eval() at the fit when condVar) at the sites of the data: the
# values of the sites are A u_nodes (A: the rows of the projector matrix of the
# sites, z$A.levels), with variances theta^2 s2 A M^-1 A' (diagonal, from the
# selected inverse: the nodes of each row of A are those of a triangle of
# the mesh, and thus on the pattern of M).
pglmm_field_cond_modes <- function(z, sp, setup, offset, evaluation, condVar, object) {
  A <- z$A.levels
  n.nodes <- ncol(A)
  d <- data.frame(rownames(A), stringsAsFactors = FALSE)
  names(d) <- z$group
  d$estimate <- as.vector(A %*% sp$u[offset + seq_len(n.nodes)])
  if (condVar) {
    s2 <- if (object$family != "gaussian") 1 else pglmm_gaussian_scale(object)
    k <- setup$term.of.col[offset + 1L]
    quad <- pglmm_sparse_quad_rows(pglmm_field_rows_t(A, offset, setup$q), evaluation$L)
    d$se <- sp$theta[[k]] * sqrt(s2 * pmax(quad, 0))
  }
  d
}

# The transpose (q rows, a CsparseMatrix) of the rows A over the nodes of a
# term whose first column in u is offset + 1
pglmm_field_rows_t <- function(A, offset, q) {
  At <- as(as(Matrix::t(A), "generalMatrix"), "CsparseMatrix")
  Matrix::sparseMatrix(i = At@i + offset + 1L, p = At@p, x = At@x, dims = c(q, ncol(At)))
}

# The rows of the projector matrix of the mesh of a spatial term (term: the
# term in object$sparse$terms) for the sites of newdata: those of the sites of
# the mesh (its coords, e.g. sites given to pglmm_mesh() without data), and for
# the other sites, from their locations in newdata (the columns of the
# formula of pglmm_mesh(), or the columns named as those of its coords). A
# matrix with one row per row of newdata, with zero rows (and known = FALSE)
# for sites without location or with a missing site.
pglmm_field_newdata_A <- function(object, term, newdata) {
  mesh <- pglmm_field_mesh(object, term$group)
  site <- as.character(newdata[[term$group]])
  n.sites <- nrow(mesh$A)
  # the row of each row of newdata in rbind(mesh$A, A.new, a zero row)
  rows <- match(site, rownames(mesh$A))
  rows[is.na(site)] <- NA
  A.new <- NULL
  new.site <- is.na(rows) & !is.na(site)
  vars <- mesh$coord.vars
  if (any(new.site) && !is.null(vars) && all(vars %in% names(newdata))) {
    loc <- as.matrix(newdata[new.site, vars, drop = FALSE])
    ok <- stats::complete.cases(loc)
    if (any(ok)) {
      A.new <- as(as(fmesher::fm_basis(mesh$mesh, loc = loc[ok, , drop = FALSE]), "generalMatrix"), "CsparseMatrix")
      if (any(Matrix::rowSums(A.new) < 1 - 1e-8)) {
        phyr_abort("Some locations of newdata are outside the mesh of ", term$group, ".")
      }
      rows[which(new.site)[ok]] <- n.sites + seq_len(sum(ok))
    }
  }
  known <- !is.na(rows)
  n.all <- n.sites + (if (is.null(A.new)) 0L else nrow(A.new))
  rows[!known] <- n.all + 1L
  A.all <- rbind(mesh$A, A.new, Matrix::sparseMatrix(i = integer(0), j = integer(0), x = numeric(0),
                                                     dims = c(1L, ncol(mesh$A))))
  A <- A.all[rows, , drop = FALSE]
  rownames(A) <- NULL
  list(A = A, known = known)
}

# The mesh (pglmm_mesh()) of the grouping variable g of a fit
pglmm_field_mesh <- function(object, g) {
  mesh <- if (is.list(object$cov_ranef)) object$cov_ranef[[g]]
  if (!inherits(mesh, "pglmm_mesh")) phyr_abort("internal error: no mesh for ", g)
  mesh
}

# The message for new sites of spatial terms without locations
pglmm_field_new_sites_msg <- function(term, sites, mesh) {
  vars <- mesh$coord.vars
  paste0("newdata has sites of the spatial term '", term$name, "' that are not in its mesh: ",
         paste(utils::head(unique(sites), 5), collapse = ", "), if (length(unique(sites)) > 5) ", ...",
         ". Give their locations in newdata (columns ",
         if (is.null(vars)) "named as those of the coords of pglmm_mesh()" else paste(vars, collapse = ", "),
         "), or use allow.new.levels = TRUE to set their spatial effects to zero.")
}

# The estimates of the nodes of the mesh of the spatial term term_name of a fit
pglmm_field_node_values <- function(object, term_name) {
  sp <- object$sparse
  k <- match(term_name, names(sp$terms))
  offset <- match(k, sp$pre$term.of.col) - 1L
  sp$u[offset + seq_len(ncol(sp$terms[[k]]$A.levels))]
}

# Refits and profiles ----

# What fitted models keep of their fields (pglmm_field_terms()): the term, its
# grouping variable, the positions of its entries in the values of M, log|Q|
# and the parameters at the estimates; the field itself is built again from
# the mesh (pglmm_field_restore())
pglmm_field_keep <- function(fields) {
  lapply(fields, function(f) {
    list(k = f$k, name = f$name, pos = f$pos, logdetQ = f$logdetQ, mult = f$mult, par = f$field$par)
  })
}

# The fields of a fit (object$sparse$fields, pglmm_field_keep()) for its setup
# (at the estimates, with its factorization L, see pglmm_sparse_with_L()), as
# pglmm_field_terms() gives them; with start = "default", the parameters start
# from their starting values of the fit, with "fit" from the estimates
pglmm_field_restore <- function(object, setup, start = c("default", "fit")) {
  start <- match.arg(start)
  lapply(object$sparse$fields, function(f) {
    term <- object$sparse$terms[[f$name]]
    field <- pglmm_field_spde(pglmm_field_mesh(object, term$group))
    if (start == "fit" || field$fixed) field$par[] <- f$par
    c(f[c("k", "name", "pos", "logdetQ", "mult")],
      list(field = field, inv.pos = if (!is.null(setup$L)) {
        pglmm_sparse_inv_pos(setup$L, setup$mi[f$pos], setup$mj[f$pos])
      }))
  })
}

# Names of the ranges of the spatial terms of a fit, as in confint()
pglmm_field_range_names <- function(object) {
  fields <- object$sparse$fields
  if (is.null(fields) || !length(object$spatial$par)) return(character(0))
  free <- Filter(function(f) length(f$par) && names(f$par)[1] %in% "log.range" &&
                   paste0(f$name, ":log.range") %in% names(object$spatial$par), fields)
  vapply(free, function(f) paste0(f$name, ":range"), "")
}

# The lower bounds of the ranges of pglmm_field_range_names()
pglmm_field_range_lower <- function(object) {
  free <- Filter(function(f) paste0(f$name, ":log.range") %in% names(object$spatial$par), object$sparse$fields)
  vapply(free, function(f) pglmm_field_mesh(object, object$sparse$terms[[f$name]]$group)$range.bounds[1], 1)
}

# The field of the spatial term term_name of a fit, at its estimates
pglmm_field_fitted <- function(object, term_name) {
  f <- Filter(function(f) f$name == term_name, object$sparse$fields)[[1]]
  field <- pglmm_field_spde(pglmm_field_mesh(object, object$sparse$terms[[term_name]]$group))
  field$par[] <- f$par
  field
}

# nsim draws (columns) of the spatial term term_name (of variance s2) at the
# rows of newdata (zero for rows without site): the values v of the nodes are
# drawn from N(0, Q^-1) with the Cholesky factorization Q = P' L L' P,
# v = P' L'^-1 z, and those of the sites are A v (rows of A of newdata)
pglmm_field_sim_newdata <- function(object, term_name, newdata, nsim, s2) {
  term <- object$sparse$terms[[term_name]]
  field.new <- pglmm_field_newdata_A(object, term, newdata)
  site <- newdata[[term$group]]
  if (any(!field.new$known & !is.na(site))) {
    phyr_abort(sub("use allow.new.levels = TRUE to set their spatial effects to zero",
                   "give pglmm_mesh() the locations of all sites", 
                   pglmm_field_new_sites_msg(term, as.character(site[!field.new$known & !is.na(site)]),
                                             pglmm_field_mesh(object, term$group)), fixed = TRUE))
  }
  field <- pglmm_field_fitted(object, term_name)
  chol.Q <- Matrix::Cholesky(pglmm_field_Q(field), perm = TRUE, LDL = FALSE, super = FALSE)
  z <- matrix(stats::rnorm(field$n * nsim), ncol = nsim)
  v <- Matrix::solve(chol.Q, Matrix::solve(chol.Q, z, system = "Lt"), system = "Pt")
  out <- sqrt(s2) * as.matrix(field.new$A %*% v)
  lhs <- object$re_terms[[term_name]]$lhs
  if (!is.null(lhs) && lhs != "1") out <- out * as.numeric(newdata[[lhs]])
  out
}
