# Plots of the random terms and of the posteriors

test_that("pglmm_plot_ranef() works with models fitted with the sparse code", {
  # models fitted with sparse = TRUE or method = "Laplace" (the defaults) do
  # not keep the covariance matrices of their random terms
  set.seed(1)
  phy <- ape::rcoal(6, tip.label = paste0("s", 1:6))
  ts <- ape::rcoal(4, tip.label = paste0("t", 1:4))
  d <- expand.grid(sp = phy$tip.label, site = ts$tip.label, stringsAsFactors = FALSE)
  d$y <- rnorm(nrow(d))
  d$cnt <- rpois(nrow(d), 2)
  cr <- list(sp = phy, site = ts)
  vcv_of <- function(...) {
    m <- quiet(pglmm(..., data = d, cov_ranef = cr))
    pdf(NULL)
    on.exit(grDevices::dev.off())
    lapply(pglmm_plot_ranef(x = m, show.image = FALSE, show.sim.image = FALSE)$vcv, as.matrix)
  }
  f <- y ~ 1 + (1 | sp__) + (1 | site) + (1 | sp__@site__)
  expect_equal(vcv_of(f, repulsion = c(TRUE, FALSE)),
               vcv_of(f, repulsion = c(TRUE, FALSE), sparse = FALSE))
  f <- cnt ~ 1 + (1 | sp__) + (1 | sp__@site)
  v <- vcv_of(f, family = "poisson")
  expect_named(v, c("1|sp", "1|sp__", "1|sp__@site", "1|obs"))
  expect_equal(v, vcv_of(f, family = "poisson", sparse = FALSE, method = "PQL"))
  # models without phylogenies (no cov_ranef: NULL with the sparse code, NA with the dense one)
  for (sparse in c(TRUE, FALSE)) {
    m <- quiet(pglmm(y ~ 1 + (1 | sp) + (1 | site), data = d, sparse = sparse))
    expect_named(pglmm_plot_ranef(m, show.image = FALSE)$vcv, c("1|sp", "1|site"))
  }
  # the images with the phylogenies of the species and of the sites (the latter
  # was an error: the color key was on the same side), also not ultrametric
  skip_if_not_installed("gridExtra")
  skip_if_not_installed("latticeExtra")
  pdf(NULL)
  on.exit(grDevices::dev.off())
  phy$edge.length[1] <- phy$edge.length[1] * 1.5
  m <- quiet(pglmm(y ~ 1 + (1 | sp__) + (1 | site__), data = d, cov_ranef = list(sp = phy, site = ts)))
  p <- pglmm_plot_ranef(m, show.sim.image = TRUE, add.tree.site = TRUE)
  expect_named(p$plt_sim_list, names(m$random.effects))
  expect_named(p$plt_sim_list[[1]]$legend, c("left", "top", "right"), ignore.order = TRUE)
  # (the rows and columns in the order of the tips of the dendrograms, which can
  # differ from that of tip.label; the dendrogram of the sites from the bottom)
  phy2 <- ape::rotateConstr(ts, rev(ts$tip.label))
  m <- quiet(pglmm(y ~ 1 + (1 | site__), data = d, cov_ranef = list(site = phy2)))
  p <- pglmm_plot_ranef(m, show.sim.image = TRUE, add.tree.sp = FALSE, add.tree.site = TRUE)
  shown <- labels(p$plt_sim_list[[1]]$legend$right$args$x)
  expect_equal(shown, rev(rownames(p$sim[[1]])))
})

test_that("plot_bayes() works when the posterior of a precision has a long right tail", {
  testthat::skip_on_cran()
  skip_if_no_inla()
  testthat::skip_if_not_installed("ggridges")
  # the posteriors of the precisions of 1|site and disturbance|sp__ reach about
  # 3e5; inla.tmarginal(sqrt(1 / x)) of them gave NaN and plot_bayes() failed
  m <- quiet(pglmm(pres ~ disturbance + (1 | sp__) + (1 | site) + (disturbance | sp__) + (1 | sp__@site),
                   data = oldfield$data, cov_ranef = list(sp = oldfield$phy), family = "binomial",
                   bayes = TRUE, prior = "pc.prior.auto"))
  set.seed(1)
  p <- plot_bayes(m, n_samp = 2000)
  expect_s3_class(p, "ggplot")
  sds <- p$data[p$data$effect_type == "Random Effects", ]
  expect_true(all(is.finite(sds$val) & sds$val > 0))
  # posterior medians of the standard deviations are those of INLA
  med <- tapply(sds$val, as.character(sds$var), median)[names(m$random.effects)]
  expect_equal(as.vector(med), as.vector(1 / sqrt(m$inla.model$summary.hyperpar[, "0.5quant"])), tolerance = 0.1)
})

test_that("pglmm_plot_ranef() has the covariance matrices of spatial and temporal terms", {
  skip_if_not_installed("fmesher")
  set.seed(1)
  xy <- data.frame(site = paste0("t", 1:12), X = runif(12, 0, 10), Y = runif(12, 0, 10))
  d <- merge(expand.grid(sp = letters[1:6], site = xy$site, year = 1:4), xy)
  d <- d[runif(nrow(d)) < 0.5, ]
  d$y <- rnorm(nrow(d))
  mesh <- pglmm_mesh(~ X + Y, data = d, group = "site", max.edge = c(2.5, 5), range = 4)
  m <- suppressMessages(pglmm(y ~ 1 + (1 | site) + (1 | sp@year__) + (1 | site__@year__), data = d,
                              cov_ranef = list(site = mesh, year = pglmm_ar1(rho = 0.5))))
  vcv <- pglmm_plot_ranef(m, show.image = FALSE)$vcv
  expect_named(vcv, names(m$random.effects))
  same <- function(x) outer(as.character(x), as.character(x), "==")
  rho.t <- 0.5^abs(outer(m$data$year, m$data$year, "-"))
  expect_equal(vcv[["1|site"]], same(m$data$site) * 1, ignore_attr = TRUE)
  expect_equal(vcv[["1|sp@year__"]], same(m$data$sp) * rho.t, ignore_attr = TRUE)
  # (separable: the ratio of the covariance to that within a year is rho^|t - t'|)
  v <- vcv[["1|site__@year__"]]
  i <- which(m$data$site == m$data$site[1])
  expect_equal(v[i, i] / v[i[1], i[1]], rho.t[i, i], ignore_attr = TRUE)
})

test_that("plot_bayes() works when a random term has the name of a fixed effect", {
  skip_if_no_inla()
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggridges")
  skip_if_not_installed("dplyr")
  skip_if_not_installed("tidyr")
  s <- sim_bayes_data()
  V <- ape::vcv(s$phy)
  V <- V / max(V)
  sp <- factor(s$d$sp, levels = s$phy$tip.label)
  re <- list(sp = list(1, sp = sp, covar = V), x = list(s$d$x, sp = sp, covar = diag(20)))
  m <- pglmm(y ~ x, data = s$d, random.effects = re, bayes = TRUE,
             bayes_options = list(num.threads = "1:1"))
  for (so in c(TRUE, FALSE)) {
    # (it failed with sort = TRUE, and gave twice the samples of x with sort = FALSE)
    p <- expect_silent(plot_bayes(m, sort = so, n_samp = 500))
    expect_true(all(table(p$data$key) == 500))
    b <- ggplot2::ggplot_build(p)
    labs <- lapply(b$layout$panel_params, function(pp) as.vector(pp$y$get_labels()))
    expect_setequal(labs[[1]], c("sp", "x", "residual"))
    expect_setequal(labs[[2]], c("(Intercept)", "x"))
  }
})

test_that("the variables of the species and the sites are found from the random terms (#65)", {
  s <- sim_pglmm_data(nsp = 8, nsite = 4)
  d <- s$d
  renamed <- d
  names(renamed)[match(c("sp", "site"), names(d))] <- c("species", "plot")
  vcv <- function(...) unname(lapply(pglmm_plot_ranef(..., show.image = FALSE)$vcv, function(V) unname(as.matrix(V))))
  expected <- vcv(y ~ 1 + (1 | sp__) + (1 | site) + (1 | sp__@site), data = d, cov_ranef = list(sp = s$phy))
  expect_equal(vcv(y ~ 1 + (1 | species__) + (1 | plot) + (1 | species__@plot), data = renamed,
                   cov_ranef = list(species = s$phy)), expected)
  fit <- qpglmm(y ~ 1 + (1 | plot) + (1 | species__), renamed, cov_ranef = list(species = s$phy))
  expect_length(vcv(fit), 3)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_no_error(plot_data(fit))
  find <- function(formula, ...) phyr:::pglmm_plot_vars(formula, ...)
  expect_equal(find(y ~ (1 | plot) + (1 | species__), renamed), c(sp = "species", site = "plot"))
  expect_equal(find(y ~ (1 | plot) + (1 | species), renamed, sp.var = "species"), c(sp = "species", site = "plot"))
  expect_equal(find(y ~ (1 | sp) + (1 | site), d), c(sp = "sp", site = "site"))
  expect_equal(find(y ~ (1 | site) + (1 | species), cbind(renamed, site = d$site)), c(sp = "species", site = "site"))
  expect_error(find(y ~ (1 | species), renamed), "not clear")
  expect_error(pglmm_plot_ranef(fit, sp.var = "sp", show.image = FALSE), "is not in the data")
})

test_that("plots of data with one site or one species", {
  skip_if_not_installed("gridExtra")
  s <- sim_pglmm_data(nsp = 8, nsite = 6)
  one.site <- s$d[s$d$site == s$d$site[1], ]
  one.sp <- s$d[s$d$sp == s$d$sp[1], ]
  pdf(NULL)
  on.exit(dev.off())
  p <- pglmm_plot_ranef(y ~ 1 + (1 | sp__), data = one.site, cov_ranef = list(sp = s$phy), show.image = FALSE)
  expect_equal(nrow(p$vcv[[1]]), 8)
  # (no phylogeny with one species)
  p <- pglmm_plot_ranef(y ~ 1 + (1 | site), data = one.sp, show.image = FALSE)
  expect_equal(nrow(p$vcv[[1]]), 6)
  m <- qpglmm(y ~ 1 + (1 | sp__), data = one.site, cov_ranef = list(sp = s$phy))
  expect_no_error(plot_data(m, predicted = TRUE))
  m <- qpglmm(y ~ x + (1 | g), data = transform(rbind(one.sp, one.sp), g = site))
  expect_no_error(plot_data(m, predicted = TRUE))
})
