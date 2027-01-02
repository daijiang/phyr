# phylo_signal(): the three-point kernel and the lambda / K fits, checked against
# dense-matrix versions of the same likelihoods (as in phytools::phylosig()).

sim_trait <- function(n, lambda, seed, tree = c("ultra", "nonultra")) {
  tree <- match.arg(tree)
  set.seed(seed)
  phy <- if (tree == "ultra") ape::rcoal(n) else ape::rtree(n)
  C <- ape::vcv(phy)
  Cl <- lambda * C + (1 - lambda) * diag(diag(C))
  se <- setNames(runif(n, 0.05, 0.4), phy$tip.label)
  x <- setNames(as.vector(t(chol(Cl)) %*% rnorm(n)), phy$tip.label) + rnorm(n, 0, se)
  list(phy = phy, x = x, se = se, C = C)
}

# dense log-likelihood of x ~ N(a 1, V), a by GLS
dense_loglik <- function(x, V) {
  Vi <- solve(V)
  one <- rep(1, length(x))
  a <- sum(Vi %*% x) / sum(Vi)
  r <- x - a
  -0.5 * (sum(r * (Vi %*% r)) + as.numeric(determinant(V)$modulus) + length(x) * log(2 * pi))
}
dense_V_lambda <- function(C, sig2, lambda, se) {
  sig2 * (lambda * C + (1 - lambda) * diag(diag(C))) + diag(se^2)
}

test_that("lambda with se is the dense maximum likelihood estimate", {
  for (lam in c(0.2, 0.8)) {
    d <- sim_trait(80, lam, seed = 100 * lam)
    fit <- phylo_signal(d$x, d$phy, se = d$se, method = "lambda")
    # logL is the dense likelihood at the reported estimates
    V <- dense_V_lambda(d$C, fit$sig2, fit$lambda, d$se)
    expect_equal(fit$logL, dense_loglik(d$x, V), tolerance = 1e-8)
    # and no dense optimisation from several starts does better
    nll <- function(th) -dense_loglik(d$x, dense_V_lambda(d$C, exp(th[1]), plogis(th[2]), d$se))
    best <- min(vapply(c(-2, 0, 2), function(s) {
      optim(c(log(fit$sig2), s), nll, control = list(reltol = 1e-12))$value
    }, numeric(1)))
    expect_gte(fit$logL, -best - 1e-6)
    # LR test against lambda = 0
    V0 <- dense_V_lambda(d$C, 1, 0, d$se)
    ll0 <- -optimise(function(ls) -dense_loglik(d$x, exp(ls) * diag(diag(d$C)) + diag(d$se^2)),
                     c(-15, 5), tol = 1e-10)$objective
    expect_equal(fit$logL0, ll0, tolerance = 1e-6)
    expect_equal(fit$P, pchisq(2 * (fit$logL - fit$logL0), 1, lower.tail = FALSE))
  }
})

test_that("lambda without se has the closed-form sig2", {
  d <- sim_trait(60, 0.7, seed = 5)
  fit <- phylo_signal(d$x, d$phy, method = "lambda")
  V1 <- fit$lambda * d$C + (1 - fit$lambda) * diag(diag(d$C))
  expect_equal(fit$logL, dense_loglik(d$x, fit$sig2 * V1), tolerance = 1e-8)
  ll <- function(l) {
    V1 <- l * d$C + (1 - l) * diag(diag(d$C))
    s2 <- optimise(function(ls) -dense_loglik(d$x, exp(ls) * V1), c(-10, 5), tol = 1e-10)
    -s2$objective
  }
  grid_best <- max(vapply(seq(0, 1, 0.05), ll, numeric(1)))
  expect_gte(fit$logL, grid_best - 1e-8)
})

test_that("lambda can exceed 1 up to the maximum lambda", {
  d <- sim_trait(50, 1, seed = 3, tree = "nonultra")
  fit <- phylo_signal(d$x, d$phy, method = "lambda", test = FALSE)
  max_lambda <- max(diag(d$C)) / max(d$C[upper.tri(d$C)])
  expect_lte(fit$lambda, max_lambda)
  expect_gte(fit$lambda, 0)
})

test_that("the maximum of the likelihood is found very close to the maximum lambda", {
  # optimise() alone stopped 1.3 log-likelihood units below it with the fifth tree
  set.seed(32)
  close_to_max <- 0
  for (r in 1:20) {
    tr <- ape::rcoal(200)
    x <- ape::rTraitCont(tr)
    pr <- ps_prepare(x, tr, NULL)
    fit <- phylo_signal(x, tr)
    distance <- exp(seq(log(1e-12), log(1e-2), length.out = 200))
    ll <- vapply(pr$max_lambda - distance, function(l) ps_profile_sig2(pr, l, (1 - l) * pr$h)[1], 0)
    expect_gte(fit$logL, max(ll) - 1e-6)
    if (distance[which.max(ll)] < 1e-8) close_to_max <- close_to_max + 1
    expect_lte(fit$lambda, pr$max_lambda)
  }
  expect_gt(close_to_max, 0)
  # when the closest species have the same value, the likelihood increases without limit
  # towards the maximum lambda: this is not taken as the maximum
  tr <- ape::rcoal(30)
  h <- ape::node.depth.edgelength(tr)
  parent <- tr$edge[tr$edge[, 2] <= 30, 1]
  closest <- tr$edge[tr$edge[, 1] == parent[which.max(h[parent])], 2]
  x <- ape::rTraitCont(tr)
  x[closest] <- x[closest[1]]
  set.seed(1)
  noise <- rnorm(30, 0, 0.5)
  noise[closest] <- noise[closest[1]]
  expect_warning(fit <- phylo_signal(x + noise, tr), "no maximum")
  expect_true(is.finite(fit$logL))
  expect_lt(fit$lambda, 0.999)
})

test_that("sig2 is profiled correctly at the maximum lambda", {
  # without se the covariance there is singular, or positive only by rounding,
  # so its GLS sig2 is no guide to where sig2 lies; with strong signal the
  # estimate is often there
  for (seed in c(40, 1:9)) {
    d <- sim_trait(80, 1, seed = seed)
    pr <- phyr:::ps_prepare(d$x, d$phy, d$se)
    l <- pr$max_lambda
    prof <- phyr:::ps_profile_sig2(pr, l, (1 - l) * pr$h)
    ref <- optimise(function(ls) dense_loglik(d$x, dense_V_lambda(d$C, exp(ls), l, d$se)),
                    c(-10, 10), maximum = TRUE, tol = 1e-10)
    expect_equal(prof[1], ref$objective, tolerance = 1e-8)
    # the maximum of a flat profile is poorly determined: compare the likelihood there
    expect_equal(dense_loglik(d$x, dense_V_lambda(d$C, prof[2], l, d$se)), ref$objective, tolerance = 1e-8)
  }
})

test_that("K with se follows the phytools formula", {
  d <- sim_trait(70, 0.9, seed = 21)
  fit <- phylo_signal(d$x, d$phy, se = d$se, method = "K", test = FALSE)
  n <- length(d$x)
  M <- diag(d$se^2)
  ml <- optimise(function(s) dense_loglik(d$x, s * d$C + M), c(1e-8, 10),
                 maximum = TRUE, tol = 1e-12)
  sig2 <- ml$maximum * n / (n - 1)
  Ce <- sig2 * d$C + M
  Vi <- solve(Ce)
  a <- sum(Vi %*% d$x) / sum(Vi)
  r <- d$x - a
  K <- (sum(r^2) / sum(r * (Vi %*% r))) / ((sum(diag(Ce)) - n / sum(Vi)) / (n - 1))
  expect_equal(fit$sig2, sig2, tolerance = 1e-5)
  expect_equal(fit$logL, ml$objective, tolerance = 1e-8)
  expect_equal(fit$K, K, tolerance = 1e-5)
})

test_that("K without se is Blomberg's K", {
  d <- sim_trait(70, 1, seed = 8)
  fit <- phylo_signal(d$x, d$phy, method = "K", test = FALSE)
  n <- length(d$x)
  Ci <- solve(d$C)
  a <- sum(Ci %*% d$x) / sum(Ci)
  r <- d$x - a
  K <- (sum(r^2) / sum(r * (Ci %*% r))) / ((sum(diag(d$C)) - n / sum(Ci)) / (n - 1))
  expect_equal(fit$K, K, tolerance = 1e-10)
  expect_true(is.na(fit$sig2))
})

test_that("K randomization test", {
  d <- sim_trait(60, 1, seed = 2)
  set.seed(1)
  fit <- phylo_signal(d$x, d$phy, se = d$se, method = "K", nsim = 99)
  expect_length(fit$sim_K, 99)
  expect_equal(fit$P, (1 + sum(fit$sim_K >= fit$K)) / 100)
  expect_lt(fit$P, 0.05) # strong signal
  expect_output(print(fit), "randomizations")
})

test_that("data are matched to the tree", {
  d <- sim_trait(40, 0.5, seed = 4)
  ref <- phylo_signal(d$x, d$phy, se = d$se, test = FALSE)
  # order of x and se does not matter; an unnamed se follows x
  o <- sample(40)
  expect_equal(phylo_signal(d$x[o], d$phy, se = d$se, test = FALSE)$logL, ref$logL)
  expect_equal(phylo_signal(d$x[o], d$phy, se = unname(d$se[o]), test = FALSE)$logL, ref$logL)
  # NA in x: dropped with a warning; tips without data: pruned with a message
  x2 <- d$x
  x2[1:3] <- NA
  sub <- ape::drop.tip(d$phy, names(d$x)[1:3])
  ref2 <- phylo_signal(d$x[-(1:3)], sub, se = d$se, test = FALSE)
  expect_warning(expect_message(f2 <- phylo_signal(x2, d$phy, se = d$se, test = FALSE), "dropped"), "NA")
  expect_equal(f2$logL, ref2$logL)
  expect_equal(f2$n, 37)
  # errors
  expect_error(phylo_signal(unname(d$x), d$phy), "named")
  expect_error(phylo_signal(c(d$x, zz = 1), d$phy), "1 of 41 species are not in phy")
  expect_error(phylo_signal(d$x, d$phy, se = d$se[1:10]), "missing")
  expect_error(phylo_signal(d$x, d$phy, se = -d$se), "non-negative")
})

test_that("x, se and species can be columns of a data frame", {
  d <- sim_trait(40, 0.5, seed = 4)
  ref <- phylo_signal(d$x, d$phy, se = d$se, test = FALSE)
  dat <- data.frame(sp = names(d$x), mass = unname(d$x), mass_se = unname(d$se[names(d$x)]))
  dat <- dat[sample(nrow(dat)), ] # row order does not matter
  rownames(dat) <- NULL
  ll <- function(...) phylo_signal(..., test = FALSE)$logL
  # bare names, strings, a variable holding a column name, expressions
  expect_equal(ll(mass, d$phy, se = mass_se, data = dat, species = sp), ref$logL)
  expect_equal(ll("mass", d$phy, se = "mass_se", data = dat, species = "sp"), ref$logL)
  col <- "mass"
  expect_equal(ll(col, d$phy, se = mass_se, data = dat, species = sp), ref$logL)
  expect_equal(ll(log(exp(mass)), d$phy, se = mass_se, data = dat, species = sp), ref$logL)
  # species as row names
  dat_rn <- dat
  rownames(dat_rn) <- dat$sp
  expect_equal(ll(mass, d$phy, se = mass_se, data = dat_rn), ref$logL)
  # species column wins over row names
  dat_rn$sp2 <- dat$sp
  rownames(dat_rn) <- paste0("row", seq_len(nrow(dat)))
  expect_equal(ll(mass, d$phy, se = mass_se, data = dat_rn, species = sp2), ref$logL)
  # K too
  expect_equal(
    phylo_signal(mass, d$phy, se = mass_se, data = dat, species = sp, method = "K", test = FALSE)$K,
    phylo_signal(d$x, d$phy, se = d$se, method = "K", test = FALSE)$K)
  # an unnamed vector with species, without data
  expect_equal(ll(dat$mass, d$phy, se = dat$mass_se, species = dat$sp), ref$logL)
  # vectors named by species (not columns of data) are matched by their names
  s_rev <- rev(stats::setNames(dat$mass_se, dat$sp))
  expect_equal(ll(mass, d$phy, se = s_rev, data = dat, species = sp), ref$logL)
  expect_equal(ll(rev(d$x), d$phy, se = mass_se, data = dat, species = sp), ref$logL)
  expect_error(ll(mass, d$phy, se = stats::setNames(dat$mass_se, paste0("z", 1:40)),
                  data = dat, species = sp), "names are not the species")
})

test_that("tibbles need a species column", {
  skip_if_not_installed("dplyr")
  d <- sim_trait(40, 0.5, seed = 4)
  ref <- phylo_signal(d$x, d$phy, se = d$se, test = FALSE)
  tb <- dplyr::tibble(sp = names(d$x), mass = unname(d$x), mass_se = unname(d$se[names(d$x)]))
  expect_equal(phylo_signal(mass, d$phy, se = mass_se, data = tb, species = sp, test = FALSE)$logL,
               ref$logL)
  expect_error(phylo_signal(mass, d$phy, se = mass_se, data = tb), "species =")
})

test_that("problems with data give clear errors", {
  d <- sim_trait(40, 0.5, seed = 4)
  dat <- data.frame(sp = names(d$x), mass = unname(d$x), mass_se = unname(d$se[names(d$x)]))
  # automatic row names, or row names that are not species (e.g. after subsetting)
  expect_error(phylo_signal(mass, d$phy, data = dat), "no row names")
  expect_error(phylo_signal(mass, d$phy, data = dat[5:40, ]), "none of the row names")
  expect_error(phylo_signal(mas, d$phy, data = dat, species = sp), "not found")
  expect_error(phylo_signal("mas", d$phy, data = dat, species = sp), "not found in data")
  expect_error(phylo_signal(mass, d$phy, data = dat, species = sp[1:3]), "one value per row")
  expect_error(phylo_signal(dat, d$phy), "give the data frame as data")
  dup <- rbind(dat, dat[1:2, ])
  expect_error(phylo_signal(mass, d$phy, data = dup, species = sp), "more than one value")
  # NA in x: dropped, and se stays matched to the right species
  dat_na <- dat
  dat_na$mass[1:3] <- NA
  ref <- suppressMessages(phylo_signal(d$x[-(1:3)], d$phy, se = d$se, test = FALSE))
  expect_warning(expect_message(
    f <- phylo_signal(mass, d$phy, se = mass_se, data = dat_na, species = sp, test = FALSE),
    "dropped"), "NA")
  expect_equal(f$logL, ref$logL)
})

test_that("species are checked against the tip labels", {
  d <- sim_trait(30, 0.5, seed = 6)
  dat <- data.frame(sp = names(d$x), mass = unname(d$x))
  # species missing from the tree: an error naming them (not silently dropped)
  extra <- rbind(dat, data.frame(sp = c("zz", "yy"), mass = 1:2))
  expect_error(phylo_signal(mass, d$phy, data = extra, species = sp),
               "2 of 32 species are not in phy\\$tip.label: zz, yy")
  # names that differ only in spaces / underscores / case get a hint
  phy2 <- d$phy
  phy2$tip.label <- sub("^t", "Genus_sp", phy2$tip.label)
  dat2 <- data.frame(sp = sub("^t", "Genus sp", dat$sp), mass = dat$mass)
  expect_error(phylo_signal(mass, phy2, data = dat2, species = sp),
               "30 of them differ from a tip label only in spaces vs underscores")
  dat3 <- dat2
  dat3$sp <- toupper(sub(" ", "_", dat3$sp)) # case only
  expect_error(phylo_signal(mass, phy2, data = dat3, species = sp), "30 of them differ")
  rownames(dat2) <- dat2$sp
  expect_error(phylo_signal(mass, phy2, data = dat2), "none of the row names.*differ from a tip label")
  # duplicated tip labels: an error, not one species' value copied to two tips
  phy3 <- d$phy
  phy3$tip.label[2] <- phy3$tip.label[1]
  expect_error(phylo_signal(mass, phy3, data = dat[-2, ], species = sp, test = FALSE),
               "duplicated tip labels")
  # tips without data are pruned, with a message
  expect_message(f <- phylo_signal(mass, d$phy, data = dat[-(1:4), ], species = sp, test = FALSE),
                 "4 tips without data were dropped")
  expect_equal(f$n, 26)
})

test_that("tidy() and glance() give one-row data frames with the same columns", {
  d <- sim_trait(60, 0.7, seed = 3)
  lam <- phylo_signal(d$x, d$phy, se = d$se)
  lam0 <- phylo_signal(d$x, d$phy, test = FALSE)
  set.seed(1)
  K <- phylo_signal(d$x, d$phy, se = d$se, method = "K", nsim = 49)
  K0 <- phylo_signal(d$x, d$phy, method = "K", test = FALSE)

  t_lam <- tidy(lam)
  expect_s3_class(t_lam, "data.frame")
  expect_equal(nrow(t_lam), 1)
  expect_equal(t_lam$term, "lambda")
  expect_equal(t_lam$estimate, lam$lambda)
  expect_equal(t_lam$statistic, lam$LR)
  expect_equal(t_lam$p.value, lam$P)
  expect_match(t_lam$method, "Likelihood-ratio")

  t_K <- tidy(K)
  expect_equal(t_K$term, "K")
  expect_equal(t_K$estimate, K$K)
  expect_true(is.na(t_K$statistic))
  expect_equal(t_K$p.value, K$P)
  expect_match(t_K$method, "Randomization")

  t_lam0 <- tidy(lam0)
  expect_true(is.na(t_lam0$statistic) && is.na(t_lam0$p.value) && is.na(t_lam0$method))

  all_t <- do.call(rbind, lapply(list(lam, lam0, K, K0), tidy))
  expect_equal(nrow(all_t), 4)
  expect_equal(names(all_t), c("term", "estimate", "statistic", "p.value", "method"))

  g_lam <- glance(lam)
  expect_equal(g_lam$nobs, 60)
  expect_equal(g_lam$sig2, lam$sig2)
  expect_equal(g_lam$logLik, lam$logL)
  expect_equal(g_lam$logLik0, lam$logL0)
  expect_true(is.na(g_lam$nsim))
  g_K <- glance(K)
  expect_equal(g_K$nsim, 49)
  expect_true(is.na(g_K$logLik0))
  expect_true(is.na(glance(K0)$sig2))
  all_g <- do.call(rbind, lapply(list(lam, lam0, K, K0), glance))
  expect_equal(nrow(all_g), 4)
  expect_equal(names(all_g), c("nobs", "sig2", "logLik", "logLik0", "nsim"))
})

test_that("lambda is at most 1 for trees that are not ultrametric, without warnings", {
  set.seed(4)
  phy <- ape::rtree(100)
  x <- setNames(as.vector(t(chol(ape::vcv(phy))) %*% rnorm(100)), phy$tip.label)
  expect_no_warning(r <- phylo_signal(x, phy, method = "lambda", test = FALSE))
  expect_lte(r$lambda, 1)
  expect_gt(r$lambda, 0.9)
})

test_that("K stops with a clear message when the covariance matrix is singular", {
  phy <- ape::read.tree(text = "((a:0,b:0):1,(c:0.5,d:0.5):0.5);")
  x <- c(a = 1, b = 1.2, c = 0.3, d = -0.4)
  expect_error(phylo_signal(x, phy, method = "K", test = FALSE), "singular")
  expect_true(is.finite(phylo_signal(x, phy, method = "K", se = rep(0.1, 4), test = FALSE)$K))
})

test_that("infinite values and tips at the root give clear errors", {
  phy <- ape::read.tree(text = "((a:1,b:1):1,(c:1,d:1):1,e:2);")
  x <- c(a = 1, b = 1.2, c = 0.3, d = -0.4, e = 0.8)
  for (m in c("lambda", "K")) {
    expect_error(phylo_signal(replace(x, 2, Inf), phy, method = m, test = FALSE),
                 "x has infinite values: b")
    expect_error(phylo_signal(x, phy, se = replace(rep(0.1, 5), 3, Inf), method = m, test = FALSE),
                 "se has infinite values: c")
  }
  # a tip at distance zero from the root has zero variance for every lambda
  p0 <- ape::read.tree(text = "((a:1,b:1):1,c:0,d:2);")
  x0 <- c(a = 1, b = 2, c = 3, d = 0.5)
  expect_error(phylo_signal(x0, p0, test = FALSE), "singular for every lambda.*: c")
  expect_error(phylo_signal(x0, p0, method = "K", test = FALSE), "distance zero from the root: c")
  expect_true(is.finite(phylo_signal(x0, p0, se = rep(0.1, 4), test = FALSE)$logL))
})

test_that("nsim is checked for the K test", {
  phy <- ape::read.tree(text = "((a:1,b:1):1,(c:1,d:1):1);")
  x <- c(a = 1, b = 1.2, c = 0.3, d = -0.4)
  expect_error(phylo_signal(x, phy, method = "K", nsim = 0), "nsim")
  expect_error(phylo_signal(x, phy, method = "K", nsim = 9.5), "nsim")
  expect_no_error(phylo_signal(x, phy, method = "K", nsim = 0, test = FALSE))
})

test_that("a trait without variation gives an error", {
  phy <- ape::read.tree(text = "((a:1,b:1):1,(c:1,d:1):1);")
  for (v in c(0, 1, 3)) for (m in c("lambda", "K")) {
    expect_error(phylo_signal(c(a = v, b = v, c = v, d = v), phy, method = m), "same value .* for all species")
  }
  # (small variation around a large mean is variation)
  expect_no_error(phylo_signal(1e6 + c(a = 1, b = 1.2, c = 0.3, d = -0.4), phy, test = FALSE))
})

test_that("the signal does not depend on the origin of the trait", {
  set.seed(9)
  phy <- ape::rcoal(30)
  x <- setNames(rnorm(30), phy$tip.label)
  se <- setNames(runif(30, 0.1, 0.3), phy$tip.label)
  for (method in c("lambda", "K")) {
    for (s in list(NULL, se)) {
      f <- function(x) {
        set.seed(1)
        unclass(phylo_signal(x, phy, se = s, method = method, nsim = 19))
      }
      expect_equal(f(x + 1e8), f(x), tolerance = 1e-5)
    }
  }
})

test_that("a tip with a branch of length zero has the value of its node", {
  phy <- ape::read.tree(text = "((a:0,b:1):1,c:1);")
  x <- c(a = 1, b = 3, c = 2)
  dense_K <- function(x, V) {
    n <- length(x)
    iV <- solve(V)
    r <- x - sum(iV %*% x) / sum(iV)
    (sum(r^2) / sum(r * (iV %*% r))) / ((sum(diag(V)) - n / sum(iV)) / (n - 1))
  }
  expect_equal(phylo_signal(x, phy, method = "K", test = FALSE)$K, dense_K(x, ape::vcv(phy)))
  # the three-point pass against dense algebra, with several branches of length zero
  set.seed(2)
  n.regular <- 0
  for (i in 1:60) {
    phy <- ape::reorder.phylo(ape::rtree(sample(4:12, 1)), "postorder")
    n <- ape::Ntip(phy)
    phy$edge.length[sample(nrow(phy$edge), sample(1:4, 1))] <- 0
    V <- ape::vcv(phy)
    y <- rnorm(n)
    r <- .three_point(phy$edge[, 1], phy$edge[, 2], phy$edge.length, rep(0, n), y, n, phy$Nnode)
    if (qr(V)$rank < n) {
      expect_true(all(is.na(r)))
    } else {
      n.regular <- n.regular + 1
      iV <- solve(V)
      expect_equal(r, c(determinant(V)$modulus, sum(iV), sum(iV %*% y) / sum(iV),
                        sum(y * (iV %*% y)) - sum(iV %*% y)^2 / sum(iV)))
    }
  }
  expect_gt(n.regular, 20)
})

test_that("the highest of several maxima in sig2 is used, and sig2 can be zero", {
  tr <- ape::read.tree(text = "((t1:0.5,t2:0.5):0.5,((t3:0.6,t4:0.6):0.2,(t5:0.7,t6:0.7):0.1):0.2);")
  x <- setNames(c(-0.457, -0.322, -0.339, 5.635, 0.065, 1.622), tr$tip.label)
  se <- setNames(c(0.162, 0.0987, 0.347, 1.8, 0.610, 0.564), tr$tip.label)
  ll0 <- function(s2) dense_loglik(x, diag(s2 + se^2))
  best <- optimize(ll0, c(0.1, 2), maximum = TRUE, tol = 1e-8)
  fit <- phylo_signal(x, tr, se = se)
  # (it stopped at sig2 = 0, with a log-likelihood of ll0(0) = -11.76)
  expect_equal(fit$logL0, best$objective, tolerance = 1e-8)
  expect_equal(fit$logL, dense_loglik(x, dense_V_lambda(ape::vcv(tr), fit$sig2, fit$lambda, se)), tolerance = 1e-8)
  expect_gte(fit$logL, fit$logL0)
  # no variation beyond the measurement errors
  set.seed(1)
  se <- setNames(rep(1, 6), tr$tip.label)
  x <- setNames(rnorm(6, 0, 0.1), tr$tip.label)
  fit <- phylo_signal(x, tr, se = se)
  expect_equal(fit[c("lambda", "sig2", "LR", "P")], list(lambda = 0, sig2 = 0, LR = 0, P = 1))
  expect_equal(fit$logL, dense_loglik(x, diag(6)))
  expect_true(is.finite(phylo_signal(x, tr, se = se, method = "K", nsim = 9)$K))
  # one species without measurement error: the likelihood has no limit as sig2 goes to zero
  se[2] <- 0
  x <- setNames(c(-1, 0.5, 2, 1, -2, 0.3) * 3, tr$tip.label)
  expect_warning(fit <- phylo_signal(x, tr, se = se), "no maximum")
  expect_gt(fit$sig2, 0.1)
  expect_true(all(is.na(c(fit$logL0, fit$LR, fit$P))))
  expect_output(print(fit), "not tested")
  # (also with several exact values, if they are equal)
  se[1] <- 0
  expect_no_warning(phylo_signal(x, tr, se = se, test = FALSE))
  x[1] <- x[2]
  expect_warning(k <- phylo_signal(x, tr, se = se, method = "K", nsim = 19), "same value")
  expect_true(all(is.finite(c(k$K, k$P, k$sim_K))))
})

test_that("very short branches do not change K and lambda", {
  tree <- ape::read.tree(text = "((a:1,b:1):1,c:1);")
  x <- c(a = 1, b = 2, c = 4)
  K <- vapply(c(1e-10, 1e-16, 1e-30, 0), function(eps) {
    tree$edge.length[tree$edge[, 2] == 1] <- eps
    set.seed(45)
    k <- phylo_signal(x, tree, method = "K", nsim = 99)
    expect_gt(min(k$sim_K), 0)
    c(k$K, k$P)
  }, c(0, 0))
  expect_equal(K[1, ], rep(0.690909, 4), tolerance = 1e-6) # (dense GLS)
  expect_equal(K[2, ], rep(K[2, 4], 4))
  # the likelihood and K against the dense matrices
  set.seed(12)
  for (i in 1:20) {
    tree <- ape::rtree(30)
    tree$edge.length[which(tree$edge[, 2] <= 30 & tree$edge[, 1] != 31)[1]] <- c(0, 1e-16, 1e-10, 1)[i %% 4 + 1]
    y <- setNames(rnorm(30), tree$tip.label)
    C <- ape::vcv(tree)
    W <- solve(C)
    r <- y - sum(W %*% y) / sum(W)
    ref <- sum(r^2) / sum(r * (W %*% r)) / ((sum(diag(C)) - 30 / sum(W)) / 29)
    expect_equal(phylo_signal(y, tree, method = "K", test = FALSE)$K, ref, tolerance = 1e-11)
    s2 <- sum(r * (W %*% r)) / 30
    po <- ape::reorder.phylo(tree, "postorder")
    tp <- .three_point(po$edge[, 1], po$edge[, 2], po$edge.length * s2, rep(0, 30), unname(y), 30, po$Nnode)
    expect_equal(-0.5 * (tp[4] + tp[1] + 30 * log(2 * pi)), dense_loglik(y, s2 * C), tolerance = 1e-10)
  }
})

test_that("the K of the randomizations (without se) are those of the permuted traits", {
  set.seed(7)
  for (tr in list(ape::rtree(30), ape::di2multi(ape::rcoal(30), tol = 0.05))) {
    x <- setNames(rnorm(30), tr$tip.label)
    set.seed(2)
    fit <- phylo_signal(x, tr, method = "K", nsim = 20)
    seed <- .Random.seed
    set.seed(2)
    y <- unname(x[tr$tip.label])
    K <- vapply(1:20, function(i) {
      phylo_signal(setNames(y[sample.int(30)], tr$tip.label), tr, method = "K", test = FALSE)$K
    }, 0)
    expect_identical(.Random.seed, seed)
    expect_equal(fit$sim_K, K, tolerance = 1e-10)
  }
  # a star phylogeny: K is 1 for all the permutations (up to rounding errors)
  star <- ape::stree(30)
  star$edge.length <- rep(1, 30)
  expect_equal(phylo_signal(setNames(rnorm(30), star$tip.label), star, method = "K", nsim = 50)$P, 1)
})

test_that("nobs() gives the number of species", {
  tr <- ape::rcoal(12)
  expect_equal(nobs(phylo_signal(setNames(rnorm(12), tr$tip.label), tr, test = FALSE)), 12)
})

test_that("a narrow maximum next to the largest lambda is found when another one is on the grid", {
  set.seed(1)
  tr <- ape::rcoal(12)
  x <- setNames(rnorm(12), tr$tip.label)
  x[10] <- x[9] + 1e-4 # (the closest species)
  C <- ape::vcv(tr)
  limit <- max(diag(C)) / max(C[lower.tri(C)])
  lambda <- limit - 5.51103e-10
  R <- chol(lambda * C + (1 - lambda) * diag(diag(C)))
  z <- backsolve(R, cbind(x, 1), transpose = TRUE)
  r <- z[, 1] - z[, 2] * sum(z[, 1] * z[, 2]) / sum(z[, 2]^2)
  ll <- -sum(log(diag(R))) - 6 * (1 + log(2 * pi * mean(r^2)))
  fit <- phylo_signal(x, tr)
  expect_gte(fit$logL, ll - 1e-6)
  expect_equal(phylo_signal(rev(x), tr)$logL, fit$logL)
  # the same value: the likelihood has no limit there, and the other maximum is used
  x[10] <- x[9]
  expect_warning(fit <- phylo_signal(x, tr), "no maximum.*local maximum, and lambda is not tested")
  expect_lt(fit$lambda, 0.9)
  expect_true(is.na(fit$P))
  expect_equal(suppressWarnings(phylo_signal(rev(x), tr))$logL, fit$logL)
  # (a warning if there is no other maximum)
  set.seed(4)
  y <- ape::rTraitCont(tr)
  y[tr$tip.label[10]] <- y[tr$tip.label[9]]
  expect_warning(fit <- phylo_signal(y, tr), "no maximum")
  expect_gt(fit$lambda, 0.99)
  # with measurement errors, no such maximum
  se <- setNames(seq(0.1, 0.3, length.out = 12), tr$tip.label)
  x[10] <- x[9] + 1e-4
  with.se <- phylo_signal(x, tr, se = se)
  pr <- ps_prepare(x, tr, se)
  values <- vapply(pr$max_lambda * (1 - 10^-(1:12)), function(l) ps_profile_sig2(pr, l, (1 - l) * pr$h)[1], 0)
  expect_gte(with.se$logL, max(values) - 1e-8)
})

test_that("repeated names of se are an error, and large values with variation are not constant", {
  tr <- ape::read.tree(text = "(((a:1,b:1):1,c:2):1,d:3);")
  x <- c(a = 1, b = 2, c = 3, d = 4)
  expect_error(phylo_signal(x, tr, se = c(a = 0.1, a = 50, b = 0.2, c = 0.3, d = 0.4)), "more than one value")
  expect_equal(phylo_signal(x + 1e13, tr, method = "K")$K, phylo_signal(x, tr, method = "K")$K, tolerance = 1e-2)
  expect_error(phylo_signal(0 * x + 1e13, tr), "same value")
})

test_that("closest species with the same value: no maximum, also with errors of other species", {
  tr <- ape::read.tree(text = "((a:1,b:1):1,(c:1,d:1):1);")
  # (P was 1.4e-5)
  for (x.se in list(list(c(a = 0, b = 0, c = 1, d = 2), c(a = 0, b = 0, c = 0, d = 0.5)))) {
    expect_warning(fit <- phylo_signal(x.se[[1]], tr, se = x.se[[2]]), "no maximum")
    expect_true(is.na(fit$P) && is.na(fit$LR))
  }
  # a third species of the node with an error, and nodes joined by a branch of length zero
  tied <- function(text, x, se) ps_prepare(x, ape::read.tree(text = text), se)$tied
  expect_true(tied("((a:1,b:1,e:1):1,(c:1,d:1):1);", c(a = 0, b = 0, e = 3, c = 1, d = 2), c(a = 0, b = 0, e = 0.2, c = 0.1, d = 0.5)))
  expect_true(tied("(((a:1,b:1):0,e:1):1,(c:1,d:1):1);", c(a = 0, b = 1, e = 0, c = 1, d = 2), c(a = 0, b = 0.2, e = 0, c = 0.1, d = 0.5)))
  # not when two others without errors differ, or without a pair
  expect_false(tied("((a:1,b:1):1,(c:1,d:1):1);", c(a = 0, b = 0, c = 1, d = 2), c(a = 0, b = 0, c = 0, d = 0)))
  expect_false(tied("(((a:1,b:1):0,e:1):1,(c:1,d:1):1);", c(a = 0, b = 0, e = 1, c = 1, d = 2), c(a = 0, b = 0, e = 0, c = 0.1, d = 0.5)))
  expect_false(tied("((a:1,b:1):1,(c:1,d:1):1);", c(a = 0, b = 0, c = 1, d = 2), c(a = 0, b = 0.1, c = 0, d = 0.5)))
})
