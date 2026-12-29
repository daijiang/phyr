# The gradients over the variances and the parameters of spatial (range), temporal (rho) and
# correlated terms, of gaussian models and Laplace approximations, at points visited by the
# optimizer, and of gaussian models also at others up to near the bounds:
#   Rscript terms.R
# PRUNE=1: the pruned terms (pglmm_field_pruned()), otherwise used from 1000 random effects on,
# also in these small data.
source("common.R")
prune <- nzchar(Sys.getenv("PRUNE"))
if (prune) {
  code <- deparse(phyr.ns$pglmm_field_term_nested)
  stopifnot(sum(grepl("ncol(Z) >= 1000", code, fixed = TRUE)) == 1)
  code <- sub("ncol(Z) >= 1000", "ncol(Z) >= 10", code, fixed = TRUE)
  assignInNamespace("pglmm_field_term_nested", eval(parse(text = code), phyr.ns), phyr.ns)
}

# data ----

set.seed(11)
n.sp <- 8
n.site <- 10
tree <- ape::rcoal(n.sp)
V <- ape::vcv(tree)
V <- V / mean(diag(V))
sites <- data.frame(site = paste0("s", seq_len(n.site)), X = runif(n.site, 0, 10), Y = runif(n.site, 0, 10))
mesh <- pglmm_mesh(~ X + Y, data = sites, group = "site", max.edge = c(4, 8))
mesh.separate <- pglmm_mesh(~ X + Y, data = sites, group = "site", max.edge = c(4, 8), share_range = FALSE)
simulate_data <- function(years, rho = 0.6, keep = 0.35) {
  d <- expand.grid(sp = tree$tip.label, site = sites$site, year = years, stringsAsFactors = FALSE)
  d <- d[sort(sample(nrow(d), round(keep * nrow(d)))), ]
  n <- nrow(d)
  n.year <- length(years)
  i <- match(d$sp, tree$tip.label)
  j <- match(d$site, sites$site)
  k <- match(d$year, years)
  d[c("X", "Y")] <- sites[j, c("X", "Y")]
  root <- function(C) t(chol(C))
  L.sp <- root(V)
  L.site <- root(exp(-as.matrix(dist(sites[2:3])) / 4))
  L.year <- root(rho^abs(outer(years, years, "-")))
  E <- function(a, b) matrix(rnorm(a * b), a)
  slopes <- function(r) chol(matrix(c(1, r, r, 1), 2))
  d$x <- rnorm(n)
  b.phy <- 0.6 * L.sp %*% E(n.sp, 2) %*% slopes(0.5)
  b.sp <- 0.5 * E(n.sp, 2) %*% slopes(-0.5)
  eta <- 0.3 + 0.4 * d$x + b.phy[i, 1] + b.phy[i, 2] * d$x + b.sp[i, 1] + b.sp[i, 2] * d$x +
    0.6 * (L.site %*% rnorm(n.site))[j] + 0.4 * (L.site %*% rnorm(n.site))[j] * d$x + 0.6 * (L.year %*% rnorm(n.year))[k] +
    0.6 * (L.site %*% E(n.site, n.year) %*% t(L.year))[cbind(j, k)] + 0.5 * (L.sp %*% E(n.sp, n.site) %*% t(L.site))[cbind(i, j)] +
    0.5 * (L.sp %*% E(n.sp, n.year) %*% t(L.year))[cbind(i, k)] + 0.5 * (E(n.sp, n.year) %*% t(L.year))[cbind(i, k)]
  d$y <- eta + rnorm(n, 0, 0.5)
  d$w <- runif(n, 0.5, 2)
  eta <- eta - mean(eta)
  d$count <- rpois(n, exp(0.6 * eta))
  d$present <- rbinom(n, 1, plogis(eta))
  d$count.nb <- rnbinom(n, mu = exp(0.6 * eta), size = 2)
  d
}
even <- 2001:2006
uneven <- c(0, 0.7, 1.1, 2.9, 3.2, 6)
data.sets <- list(even = simulate_data(even), negative = simulate_data(even, -0.6), gaps = simulate_data(c(1, 2, 3, 5, 6, 9)),
                  uneven = simulate_data(uneven), full = simulate_data(2001:2003, keep = 1),
                  # many combinations missing
                  sparse = simulate_data(even, keep = 0.08), sparse.uneven = simulate_data(uneven, keep = 0.08),
                  sparse.negative = simulate_data(even, -0.6, keep = 0.08))
# (separate: ranges and rho not shared by the terms)
cases <- read.table(header = TRUE, sep = ";", strip.white = TRUE, stringsAsFactors = FALSE, text = "
data; separate; random
even; FALSE; (1 | site__)
uneven; FALSE; (1 | year__)
negative; FALSE; (1 | year__)
gaps; FALSE; (1 | year__)
even; FALSE; (1 | site__) + (x | site__)
even; TRUE; (1 | site__) + (x | site__)
even; FALSE; (1 | site__@year__)
uneven; FALSE; (1 | site__) + (1 | year__) + (1 | site__@year__)
negative; TRUE; (1 | site__) + (1 | year__) + (1 | site__@year__)
even; FALSE; (1 | sp__) + (1 | sp__@site__)
full; FALSE; (1 | sp__) + (1 | sp__@site__)
even; FALSE; (1 | sp__) + (1 | sp@site__)
even; FALSE; (1 | sp__) + (1 | sp__@year__)
negative; FALSE; (1 | sp__) + (1 | sp@year__)
uneven; FALSE; (1 | sp__) + (1 | sp@year__) + (1 | sp__@year__)
full; FALSE; (1 | sp__) + (1 | sp__@year__)
even; FALSE; (1 | site@year__)
gaps; FALSE; (1 | site__@year)
even; FALSE; (1 + x | sp)
even; FALSE; (1 + x | sp__)
uneven; FALSE; (1 + x | sp__) + (1 | site__) + (1 | sp@year__) + (1 | site__@year__)
even; FALSE; (1 | sp__) + (1 | site) + (1 | sp__@site)
full; FALSE; (1 | sp__) + (1 | site)
full; FALSE; (1 | sp__) + (1 | site) + (1 | sp__@site)
sparse; FALSE; (1 | sp__@site__)
sparse; FALSE; (1 | sp__) + (1 | sp__@year__)
sparse.uneven; FALSE; (1 | sp__@year__) + (1 | sp@year__)
sparse.negative; FALSE; (1 | sp__@year__)
sparse; FALSE; (1 | sp__) + (1 | sp__@site__) + (1 | sp__@year__)
sparse; FALSE; (1 | sp__) + (1 | sp__@site)")

# comparison ----

# gaussian models: replaces the points of the fit by others, up to near the bounds
extreme_points <- function(n.terms, REML) {
  bounds <- phyr.ns$pglmm_field_par(record$fields)
  n.par <- length(bounds$par)
  setup <- record$setup
  fields <- record$fields
  record$points <- list()
  set.seed(3)
  for (k in 1:12) {
    at <- if (k == 1) rep(0.001, n.par) else if (k == 2) rep(0.999, n.par) else runif(n.par, 0.02, 0.98)
    sd <- exp(runif(n.terms, log(0.05), log(5)))
    updated <- phyr.ns$pglmm_field_update(setup, fields, bounds$lower + at * (bounds$upper - bounds$lower))
    evaluation <- phyr.ns$pglmm_sparse_eval(sd, updated$setup)
    phyr.ns$pglmm_sparse_LL_grad(sd, updated$setup, evaluation, REML)
    phyr.ns$pglmm_field_LL_grad(updated$setup, updated$fields, evaluation, REML)
  }
}

field_type <- function(f) {
  paste0(f$field$type, if (!is.null(f$field$factors)) paste0("(", paste(vapply(f$field$factors, `[[`, "", "type"), collapse = ","), ")"))
}

check <- function(case, family, REML, weights = FALSE, extreme = FALSE) {
  d <- data.sets[[case$data]]
  response <- switch(family, gaussian = "y", poisson = "count", binomial = "present", nbinomial = "count.nb")
  the.mesh <- if (case$separate) mesh.separate else mesh
  cov_ranef <- list(sp = tree, site = the.mesh, year = pglmm_ar1(share_rho = !case$separate))
  cov_ranef <- cov_ranef[vapply(names(cov_ranef), function(v) grepl(paste0(v, "__"), case$random), TRUE)]
  args <- list(as.formula(paste(response, "~ x +", case$random)), d, family = family, REML = REML, add.obs.re = FALSE, cov_ranef = cov_ranef)
  if (weights) args$weights <- d$w
  record$fields <- list()
  record$points <- list()
  fit <- quiet(do.call(pglmm, args))
  n.terms <- length(fit$sparse$terms)
  if (extreme) extreme_points(n.terms, REML)
  fields <- record$fields
  index <- phyr.ns$pglmm_field_index(fields)
  random <- ref_terms(names(fit$sparse$terms), lapply(seq_along(fields), function(f) {
    list(k = fields[[f]]$k, names = names(fields[[f]]$field$par), at = index[[f]])
  }), d, tree, mesh)
  y <- d[[response]]
  X <- cbind(1, d$x)
  result <- NULL
  for (reml in unique(vapply(record$points, `[[`, TRUE, "REML"))) {
    points <- spread(Filter(function(p) p$REML == reml, record$points), if (extreme) 12 else 5)
    if (points[[1]]$gaussian) {
      tape <- MakeTape(ref_gaussian(random, X, y, reml, if (weights) d$w), c(points[[1]]$sd, points[[1]]$par))
    }
    for (p in points) {
      if (p$gaussian) {
        at <- c(p$sd, p$par)
        value <- as.numeric(tape(at))
        reference <- as.vector(tape$jacobian(at))
        ours <- tight <- p$gradient
        use <- rep(TRUE, length(at))
      } else {
        compared <- compare_laplace(p, random, y, ref_density(family), dispersions = if (family == "nbinomial") unname(p$phi))
        value <- compared$value
        reference <- compared$reference
        ours <- compared$fit
        tight <- compared$tight
        use <- compared$use
      }
      scale <- max(1, abs(reference[use]))
      result <- rbind(result, data.frame(value = value - p$value, fit = max(abs(ours - reference)[use]) / scale, tight = max(abs(tight - reference)[use]) / scale))
    }
  }
  data.frame(data = case$data, separate = case$separate, random = case$random, types = paste(vapply(fields, field_type, ""), collapse = " "),
             family = family, weights = weights, REML = REML, extreme = extreme, points = nrow(result),
             # (constant differences: the scale of X with REML)
             value = signif(diff(range(result$value)), 2), gradient.fit = signif(max(result$fit), 2), gradient.tight = signif(max(result$tight), 2))
}

k <- seq_len(nrow(cases))
several <- c(6, 8, 10, 14, 15, 20, 21, 25, 27, 29)
no.fields <- c(22:24, 30)
jobs <- rbind(
  expand.grid(REML = c(FALSE, TRUE), family = c("gaussian", "poisson"), k = k, weights = FALSE, extreme = FALSE, stringsAsFactors = FALSE),
  expand.grid(REML = c(FALSE, TRUE), family = c("binomial", "nbinomial"), k = several, weights = FALSE, extreme = FALSE, stringsAsFactors = FALSE),
  expand.grid(REML = c(FALSE, TRUE), family = "gaussian", k = c(1, 8, 13, 20, 21, 24), weights = TRUE, extreme = FALSE, stringsAsFactors = FALSE),
  expand.grid(REML = c(FALSE, TRUE), family = "gaussian", k = setdiff(k, no.fields), weights = FALSE, extreme = TRUE, stringsAsFactors = FALSE))
if (prune) jobs <- jobs[jobs$k %in% c(10, 12:15, 21, 25:29), ]
result <- parallel::mclapply(seq_len(nrow(jobs)), function(j) {
  job <- jobs[j, ]
  tryCatch(check(cases[job$k, ], job$family, job$REML, job$weights, job$extreme), error = function(e) paste("job", j, conditionMessage(e)))
}, mc.cores = 6, mc.preschedule = FALSE)
failed <- !vapply(result, is.data.frame, TRUE)
if (any(failed)) print(unlist(result[failed]))
result <- do.call(rbind, result[!failed])
options(width = 220)
cat(nrow(result), "fits,", sum(result$points), "points,", sum(failed), "errors\n\nlargest differences:\n")
print(aggregate(result[c("value", "gradient.fit", "gradient.tight")], list(gaussian = result$family == "gaussian", extreme = result$extreme), max), row.names = FALSE)
cat("\n")
print(table(result$types))
print(head(result[order(-result$gradient.tight), ], 12), row.names = FALSE)
