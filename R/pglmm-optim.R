# Restarts of the optimizers of the variances ----

# Pairs of positions (in terms) of a phylogenetic term and its
# non-phylogenetic partner, e.g. 1|sp and 1|sp__ (non-nested terms): by name
# (formula terms), or else by content (random.effects lists, whose terms have
# the names of the list): a non-phylogenetic, non-nested term with the same
# covariate on the same rows and the same groups of rows
pglmm_sparse_pairs <- function(terms) {
  nm <- names(terms)
  out <- list()
  used <- integer(0)
  for (k in seq_along(terms)) {
    z <- terms[[k]]
    if (isTRUE(z$phy) && !isTRUE(z$nested)) {
      l <- match(paste0(z$lhs, "|", z$group), nm)
      if (is.na(l) || isTRUE(terms[[l]]$phy) || isTRUE(terms[[l]]$nested)) {
        l <- NA_integer_
        for (j in setdiff(seq_along(terms), c(k, used))) {
          if (!isTRUE(terms[[j]]$phy) && !isTRUE(terms[[j]]$nested) &&
              pglmm_same_groups(z$Z, terms[[j]]$Z)) {
            l <- j
            break
          }
        }
      }
      if (!is.na(l)) {
        out[[length(out) + 1]] <- c(l, k)
        used <- c(used, l)
      }
    }
  }
  out
}

# Whether the design matrices Z1 and Z2 of two non-nested terms (one value of
# the covariate per row, in the column of its level) have the same covariate
# on the same rows, and levels that correspond one to one
pglmm_same_groups <- function(Z1, Z2) {
  if (is.null(Z1) || is.null(Z2) || nrow(Z1) != nrow(Z2)) return(FALSE)
  trip <- function(Z) {
    z.trip <- Matrix::summary(as(as(Z, "generalMatrix"), "CsparseMatrix"))
    z.trip[order(z.trip$i), c("i", "j", "x")]
  }
  a <- trip(Z1)
  b <- trip(Z2)
  if (nrow(a) != nrow(b) || anyDuplicated(a$i) || !identical(as.integer(a$i), as.integer(b$i)) ||
      !isTRUE(all.equal(a$x, b$x))) {
    return(FALSE)
  }
  na <- length(unique(a$j))
  na == length(unique(b$j)) && na == nrow(unique(cbind(a$j, b$j)))
}

# Local optimization run(x0) (a function returning the result of nlminb()),
# restarted from the "corners" of each pair of positions in pairs (the
# variances of a phylogenetic term and its non-phylogenetic partner, on the
# same scale, see pglmm_sparse_pairs()). These two terms are nearly
# confounded (one value per species, with or without phylogenetic
# covariance), and the likelihood can have a local optimum with both
# variances, and a better one with one of them at zero (or the reverse),
# separated by a barrier. The corners give the sum of the two variances to
# one of them; the corner the solution is already at is skipped. Each corner
# is first screened with a few iterations (run(x, iter.max)): the optimization
# goes on only if it is then already better than the best solution (in our
# checks, two iterations from the right corner were enough to get below a
# local optimum, while the runs from the other corners went back to it in 15
# to 20 iterations; with 120 simulated data sets of 200 species and
# gaussian, binomial and poisson models, REML, ML and PQL, screening with 2
# iterations gave the same fits as with 4, and one iteration missed an
# optimum better by 0.38).
#
# A corner whose objective is then within 10 units of the best solution gets 4
# more iterations (a gamma model of 60 species: 3.7 units worse after 2
# iterations, but 0.7 better at its optimum).
#
# With zeros = TRUE, each variance at zero is then checked for a better
# optimum inside: the likelihood can have a small local optimum at zero,
# separated by a low barrier from the global one, and a long first step of
# nlminb() from the starting value can land in it (gaussian ML fits of
# pglmm_compare(sparse = TRUE): 6 of 80 simulated data sets of 100 and 300
# species, with log-likelihoods lower by 0.5 to 25 than those of
# phylolm::phylolm()). The optimization is run for 3 iterations (run(x, 3))
# from the variance at x0 / 10, ..., x0 / 10^4, and restarted from the best of
# them if it is better than the solution. With zero.screen (a function giving
# the objective at x, for fits whose evaluations are expensive, e.g. those
# with spatial terms), the four starting values are first screened with one
# evaluation each, and only the best one is run for 3 iterations (about 9
# evaluations instead of 20 for each variance at zero).
#
# field.vars: for the models with spatial or temporal terms (fields), the
# position in x of each of their parameters (par: e.g. the log range) and of
# the variances of the terms that have it (vars). When these variances are at
# zero, the likelihood does not depend on the parameter, whose value is then
# arbitrary: the restarts take its starting value (an unlucky value kept the
# variance at zero, up to 0.9 log-likelihood units below the optimum). A
# solution with such a parameter at one of its bounds (bounds) is checked by a
# run from its starting value.
#
# disp.idx: the positions in x of dispersion parameters that are checked as the
# variances at zero, when they are nearly zero.
#
# starts: other starting points, screened as the corners (those of a previous
# optimization of nearly the same function).
#
# The best solution is returned, with the total number of evaluations of the
# function, and the results of the screening of the corners (trials).
pglmm_optim_corners <- function(run, x0, pairs, lower = pglmm_var_lb, screen = 2, zeros = TRUE,
                                var.idx = seq_along(x0), zero.screen = NULL, starts = list(),
                                field.vars = list(), disp.idx = integer(0)) {
  # x (from the best solution) with the starting values (+ shift) of the
  # parameters of the fields whose variances are all at zero in it
  free.fields <- function(x, shift = 0) {
    for (f in field.vars) {
      if (all(best$par[f$vars] <= lower * (1 + 1e-8))) x[f$par] <- x0[f$par] + shift
    }
    x
  }
  best <- run(x0)
  trials <- list()
  n.eval <- best$evaluations[["function"]]
  # a parameter of a field at one of its bounds: again from its starting value
  # (and those of its variances)
  for (f in field.vars) {
    if (min(abs(best$par[f$par] - f$bounds)) > 1e-3 || all(best$par[f$vars] <= lower * (1 + 1e-8))) next
    x <- best$par
    x[c(f$par, f$vars)] <- x0[c(f$par, f$vars)]
    trial <- run(x, 5)
    n.eval <- n.eval + trial$evaluations[["function"]]
    if (trial$objective < best$objective + 0.5) trial <- run(trial$par)
    if (trial$objective < best$objective) best <- trial
  }
  for (pair.entries in pairs) {
    # When one variance of the pair is at zero or small (under 10% of their
    # sum), the corners are also tried with 4 and 16 times the sum: the other
    # optimum can be far beyond it (in the simulations of Williams et al. 2025,
    # 25 species with 30 observations each, a phylogenetic variance of 1.38 for
    # a sum of 0.27, 1.1 log-likelihood units better), and a run from the sum
    # goes back to the solution.
    pair.par <- best$par[pair.entries[1:2]]
    scales <- if (min(pair.par) <= 0.1 * sum(pair.par)) c(1, 4, 16) else 1
    field.pair <- any(pair.entries %in% unlist(lapply(field.vars, `[[`, "vars")))
    corner <- function(side, scale) {
      x <- best$par
      x[pair.entries[side]] <- sum(x[pair.entries[1:2]]) * scale
      x[pair.entries[3 - side]] <- lower
      free.fields(x)
    }
    for (side in 1:2) for (scale in scales) {
      if (sum(best$par[pair.entries[1:2]]) <= 1e-8 || best$par[pair.entries[3 - side]] <= lower * (1 + 1e-8)) next
      if (field.pair && !is.null(zero.screen) && length(scales) > 1) {
        # (spatial and temporal terms, whose evaluations are expensive: only
        # the scale with the best objective)
        if (scale != scales[1]) next
        obj.screen <- vapply(scales, function(k) zero.screen(corner(side, k)), 1)
        n.eval <- n.eval + length(scales)
        obj.screen[!is.finite(obj.screen)] <- Inf
        scale <- scales[which.min(obj.screen)]
      }
      trial <- run(corner(side, scale), screen)
      n.eval <- n.eval + trial$evaluations[["function"]]
      # (not better yet, but close enough to become so: some more iterations)
      # (not for the pairs of spatial and temporal terms, whose evaluations are
      # expensive: it found no better optimum in our simulations)
      if (!field.pair && trial$objective >= best$objective && trial$objective < best$objective + 10) {
        trial <- run(trial$par, 4)
        n.eval <- n.eval + trial$evaluations[["function"]]
      }
      trials <- c(trials, list(trial[c("par", "objective")]))
      if (trial$objective < best$objective) {
        trial <- run(trial$par)
        n.eval <- n.eval + trial$evaluations[["function"]]
        if (trial$objective < best$objective) best <- trial
      }
    }
  }
  for (x in starts) {
    trial <- run(x, screen)
    n.eval <- n.eval + trial$evaluations[["function"]]
    if (trial$objective < best$objective) {
      trial <- run(trial$par)
      n.eval <- n.eval + trial$evaluations[["function"]]
      if (trial$objective < best$objective) best <- trial
    }
  }
  if (zeros) {
    # (var.idx: the positions of the variances in x, e.g. after the fixed
    # effects of the joint ML fits of the Laplace approximation)
    at.zero <- c(intersect(which(best$par <= lower * (1 + 1e-8) & x0 > 10 * lower), var.idx),
                 disp.idx[best$par[disp.idx] < 1e-4 * x0[disp.idx]])
    for (k in at.zero) {
      cand <- lapply(x0[k] * 10^-(1:4), function(v) {
        x <- best$par
        x[k] <- v
        free.fields(x)
      })
      # (a field with no other variance above zero: also with a longer range,
      # or a larger correlation)
      if (!identical(free.fields(x0, 1), x0) && any(vapply(field.vars, function(f) k %in% f$vars, TRUE))) {
        cand <- c(cand, lapply(cand, function(x) free.fields(x, 0.7)))
      }
      if (!is.null(zero.screen)) {
        # (the best candidate by one evaluation, then 3 iterations from it)
        obj.screen <- vapply(cand, zero.screen, 1)
        n.eval <- n.eval + length(cand)
        obj.screen[!is.finite(obj.screen)] <- Inf
        cand <- cand[which.min(obj.screen)]
      }
      # (3 iterations from each candidate: one evaluation missed optima just
      # inside the boundary, 0.2 log-likelihood units better, in those simulations)
      cand.fits <- lapply(cand, run, iter.max = 3)
      n.eval <- n.eval + sum(vapply(cand.fits, function(trial) trial$evaluations[["function"]], 1))
      obj <- vapply(cand.fits, function(trial) trial$objective, 1)
      j <- which.min(obj)
      if (length(j) && obj[j] < best$objective - 1e-8 * (abs(best$objective) + 1)) {
        trial <- run(cand[[j]])
        n.eval <- n.eval + trial$evaluations[["function"]]
        if (trial$objective < best$objective) best <- trial
      }
    }
  }
  best$evaluations[["function"]] <- n.eval
  best$trials <- trials
  best
}
