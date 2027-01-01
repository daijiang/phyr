# New data: the rows of newdata for the random terms, and their new levels ----

# The rows of newdata for the random terms of a fit, for predict() (the predictions, their
# standard errors, and the derivatives of these, which predict again for each parameter) and
# simulate(). What is calculated is kept for the next use:
#   term(name): the variables of the term called name: info (pglmm_term_info()), the grouping variables
#     (group; without info, the argument group), the covariate of its slopes (slope, NULL if
#     none), the variables that newdata does not have (missing), and, for each row of newdata,
#     the values of the covariate (x, 1 without one; minus its mean for the fits of
#     pglmm_cor_centered()), the key of its level (pglmm_level_key()) and
#     whether it has a missing group (na)
#   cov(v): the covariance matrix of the species of the variable v (pglmm_predict_cov_new())
#   once(what, name, value): value, calculated the first time only, for quantities that depend on
#     the rows and the terms of the fit but not on its parameters
pglmm_prepare_newdata <- function(object, newdata, cov_ranef = NULL) {
  kept <- new.env(parent = emptyenv())
  once <- function(what, name, value) {
    key <- paste(what, name, sep = "\r")
    if (!exists(key, envir = kept, inherits = FALSE)) assign(key, value, envir = kept)
    get(key, envir = kept, inherits = FALSE)
  }
  read_term <- function(name, group) {
    info <- pglmm_term_info(object, name)
    if (!is.null(info)) group <- info$group
    slope <- if (!is.null(info) && !identical(info$lhs, "1")) info$lhs
    out <- list(info = info, group = group, slope = slope, missing = setdiff(c(group, slope), names(newdata)))
    if (is.null(group) || length(out$missing)) return(out)
    x <- if (is.null(slope)) rep(1, nrow(newdata)) else as.numeric(newdata[[slope]])
    center <- object$sparse$cor.origin
    if (paste0("1+", name) %in% names(center)) x <- x - center[[paste0("1+", name)]]
    c(out, list(x = x,
                key = pglmm_level_key(newdata, group), na = !stats::complete.cases(newdata[group])))
  }
  list(
    term = function(name, group = NULL) once("term", name, read_term(name, group)),
    cov = function(v) once("cov", v, pglmm_predict_cov_new(object, cov_ranef, v)),
    once = once
  )
}

# The levels of a random term of the rows of data, from its grouping variables groups, as strings
pglmm_level_key <- function(data, groups) {
  do.call(paste, c(lapply(groups, function(g) as.character(data[[g]])), sep = "\r"))
}

# The covariance matrix of the levels of the phylogenetic grouping variable v
# from cov_ranef (as in pglmm(): a phylogeny or a covariance matrix with the
# names of the levels), or NULL
pglmm_predict_cov <- function(cov_ranef, v) {
  if (is.null(cov_ranef) || is.null(cov_ranef[[v]])) return(NULL)
  x <- cov_ranef[[v]]
  if (inherits(x, "phylo")) {
    if (is.null(x$edge.length)) phyr_abort("The phylogeny of ", v, " in cov_ranef has no branch lengths.")
    x <- ape::vcv(x)
  }
  x <- as.matrix(x)
  if (is.null(rownames(x)) || !identical(rownames(x), colnames(x))) {
    phyr_abort("The covariance matrix of ", v, " in cov_ranef needs the names of the levels as row ",
               "and column names.")
  }
  x
}

# The same for the new levels of predict(): from cov_ranef if it has the
# variable v, otherwise the phylogeny (or covariance matrix) of the fit, which
# has the species of the data only (enough for new combinations of a nested
# term such as sp__@site: a species at a site where it was not observed)
pglmm_predict_cov_new <- function(object, cov_ranef, v) {
  cov.mat <- pglmm_predict_cov(cov_ranef, v)
  if (is.null(cov.mat) && is.list(object$cov_ranef) && !inherits(object$cov_ranef[[v]], "pglmm_field_spec")) {
    cov.mat <- pglmm_predict_cov(object$cov_ranef, v)
  }
  cov.mat
}

# Error for new levels (new species) of a random term with repulsion: they
# cannot be predicted from cov_ranef
pglmm_stop_new_repulsion <- function(term) {
  phyr_abort("newdata has levels of the random term '", term, "' that were not in the data used to fit ",
             "the model; their random effects cannot be predicted from cov_ranef in a term with ",
             "repulsion. Use allow.new.levels = TRUE to set them to zero.")
}

# Best linear unbiased predictions of the random effects of new levels of a
# phylogenetic term from the estimates of its levels: for a new species s,
# u_s = C[s, S] C[S, S]^-1 u_S, with S the species of the estimated levels (for
# a nested term such as sp__@site, those with the same values of the other
# grouping variables, e.g. at the same site), and the variance of u_s given
# u_S, C[s, s] - C[s, S] C[S, S]^-1 C[S, s] (on the scale of C). lev: the group
# values of the estimated levels (columns groups); newgv: those of the rows to
# predict; phy: which of groups is phylogenetic (one); C: covariance matrix of the
# species. The sets of pglmm_blup_sets() with these weights w and variances var (pglmm_blup_given())
pglmm_blup_weights <- function(lev, groups, phy, newgv, cov.mat) {
  lapply(pglmm_blup_sets(lev, groups, phy, newgv, cov.mat), function(set) c(set, pglmm_blup_given(set, cov.mat, var.only = TRUE)))
}

# pglmm_blup_weights() for these rows of newdata, calculated once for the predictions and their standard
# errors (they do not depend on the parameters), whose levels lev can be in another order
pglmm_blup_once <- function(prepared, term, lev, groups, phy, newdata, rows, cov.mat) {
  rows <- which(rows)
  level.keys <- pglmm_level_key(lev, groups)
  weights_of <- function() pglmm_blup_weights(lev, groups, phy, newdata[rows, groups, drop = FALSE], cov.mat)
  kept <- prepared$once("blup", term, list(rows = rows, levels = level.keys, sets = weights_of()))
  if (!identical(kept$rows, rows) || length(kept$levels) != length(level.keys)) return(weights_of())
  if (identical(kept$levels, level.keys)) return(kept$sets)
  at <- match(kept$levels, level.keys)
  if (anyNA(at)) return(weights_of())
  lapply(kept$sets, function(set) {
    set$idx <- lapply(set$idx, function(i) at[i])
    set
  })
}

# The sets of pglmm_blup_weights() for each of the n rows: NULL (no prediction: a species that is
# not in C) or list(idx = rows of lev, w = weights, condvar)
pglmm_blup_rows <- function(sets, n) {
  out <- vector("list", n)
  for (set in sets) {
    for (k in seq_along(set$rows)) {
      for (i in seq_along(set$rows[[k]])) {
        at <- set$at[[k]][i]
        out[[set$rows[[k]][i]]] <- list(idx = set$idx[[k]], w = set$w[, at], condvar = set$var[at])
      }
    }
  }
  out
}

# The predictions of the n rows from these sets, for the estimates of the levels of the fit (NA: not
# available)
pglmm_blup_estimate <- function(sets, estimate, n) {
  out <- rep(NA_real_, n)
  for (set in sets) {
    # (one column per site)
    pred <- crossprod(set$w, matrix(estimate[unlist(set$idx)], nrow = length(set$species)))
    out[unlist(set$rows)] <- pred[cbind(unlist(set$at), rep(seq_along(set$rows), lengths(set$rows)))]
  }
  out
}

# The rows of newgv with predictions (pglmm_blup_weights()), by sets of sites (the
# other grouping variables) with estimates for the same species, whose
# covariance matrix is then factorized once: a list with, for each set, the
# species with estimates (species, in the order of C), the new species (new.species), and for each
# site, its rows of newgv (rows), their positions in new.species (at), and the
# rows of lev of its species (idx)
pglmm_blup_sets <- function(lev, groups, phy, newgv, cov.mat) {
  phy.groups <- groups[phy]
  if (length(phy.groups) != 1 || is.null(cov.mat) || !nrow(newgv)) return(list())
  obs.var <- groups[!phy]
  sp.new <- as.character(newgv[[phy.groups]])
  sp.lev <- as.character(lev[[phy.groups]])
  site_key <- function(d) if (length(obs.var)) pglmm_level_key(d, obs.var) else rep("", nrow(d))
  ok.new <- !is.na(sp.new) & sp.new %in% rownames(cov.mat)
  for (g in obs.var) ok.new <- ok.new & !is.na(newgv[[g]])
  key.lev <- site_key(lev)
  key.new <- site_key(newgv)
  sites <- intersect(unique(key.new[ok.new]), key.lev)
  if (!length(sites)) return(list())
  rows <- split(which(ok.new), factor(key.new[ok.new], levels = sites))
  # (in the order of C: the same for all sites)
  position <- match(sp.lev, rownames(cov.mat))
  use.rows <- which(key.lev %in% sites & !is.na(position))
  use.rows <- use.rows[order(position[use.rows])]
  idx <- split(use.rows, factor(key.lev[use.rows], levels = sites))
  some <- lengths(idx) > 0
  rows <- unname(rows[some])
  idx <- unname(idx[some])
  if (!length(idx)) return(list())
  set.key <- vapply(idx, function(i) paste(sp.lev[i], collapse = "\r"), "")
  lapply(unname(split(seq_along(idx), match(set.key, unique(set.key)))), function(k) {
    new.species <- unique(sp.new[unlist(rows[k])])
    list(species = sp.lev[idx[[k[1]]]], new.species = new.species, rows = rows[k], idx = idx[k],
         at = lapply(rows[k], function(i) match(sp.new[i], new.species)))
  })
}

# For a set of pglmm_blup_sets(): the weights of the species with estimates in the
# predictions of the new ones (w, one column per new species), and the
# covariance matrix of the new species given them (cov, on the scale of C), or with
# var.only, its diagonal only (var)
pglmm_blup_given <- function(set, cov.mat, var.only = FALSE) {
  C.new <- cov.mat[set$species, set$new.species, drop = FALSE]
  w <- unname(pglmm_solve_ginv(cov.mat[set$species, set$species, drop = FALSE], C.new))
  if (var.only) {
    own.var <- cov.mat[cbind(match(set$new.species, rownames(cov.mat)), match(set$new.species, colnames(cov.mat)))]
    return(list(w = w, var = pmax(own.var - unname(colSums(C.new * w)), 0)))
  }
  cond.cov <- unname(cov.mat[set$new.species, set$new.species, drop = FALSE] - crossprod(C.new, w))
  cond.cov <- (cond.cov + t(cond.cov)) / 2
  diag(cond.cov) <- pmax(diag(cond.cov), 0)
  list(w = w, cov = cond.cov)
}

pglmm_solve_ginv <- function(A, b) tryCatch(solve(A, b), error = function(e) MASS::ginv(A) %*% b)

# A matrix R with R R' = S, for a covariance matrix S that can be singular
pglmm_cov_root <- function(S) {
  if (nrow(S) == 1) return(sqrt(pmax(S, 0)))
  R <- tryCatch(t(chol(S)), error = function(e) NULL)
  if (!is.null(R)) return(R)
  e <- eigen(S, symmetric = TRUE)
  e$vectors %*% (sqrt(pmax(e$values, 0)) * diag(nrow(S)))
}
