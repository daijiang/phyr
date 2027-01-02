#context("test cor_phylo output")

test_that("cor_phylo produces proper output", {
  skip_slow()
  
  skip_on_cran()
  
  # ----------------------------*
  
  # Simulating data ----
  
  # ----------------------------*
  
  # Set up parameter values for simulating data
  set.seed(1)
  n <- 50
  p <- 2
  Rs <- c(0.8)
  d <- c(0.3, 0.6)
  M <- matrix(c(0.25, 0.6), nrow = n, ncol = p, byrow = TRUE)
  X_means <- c(1, 2)
  X_sds <- c(1, 0.5)
  U_means <- list(NULL, 2)
  U_sds <- list(NULL, 10)
  B <- list(NULL, 0.1)
  # Simulate them using this internal function
  data_list <- phyr:::sim_cor_phylo_variates(n, Rs, d, M, X_means, X_sds, U_means, U_sds, B)
  
  # Converting to matrices for the call to ape::corphylo
  SeM <- as.matrix(data_list$data[, grepl("^se", colnames(data_list$data))])
  rownames(SeM) <- data_list$data$species
  X <- as.matrix(data_list$data[, grepl("^par", colnames(data_list$data))])
  rownames(X) <- data_list$data$species
  U <- lapply(1:p, function(i) {
    UM <- as.matrix(data_list$data[,grepl(paste0("^cov", i), colnames(data_list$data))])
    if (ncol(UM) == 0) return(NULL)
    rownames(UM) <- data_list$data$species
    return(UM)
  })
  
  
  # ----------------------------*
  
  # compare to corphylo ----
  
  # ----------------------------*
  
  
  phyr_cp <- cor_phylo(variates = ~ par1 + par2,
                       covariates = list(par2 ~ cov2a),
                       meas_errors = list(par1 ~ se1, par2 ~ se2),
                       data = data_list$data, phy = data_list$phy,
                       species = ~ species, method = "nelder-mead-r",
                       lower_d = 0)
  ape_cp <- ape::corphylo(X = X, SeM = SeM, U = U, phy = data_list$phy, 
                          method = "Nelder-Mead")
  
  
  # ----------------------------*
  
  # Test output
  
  # ----------------------------*
  
  expect_s3_class(phyr_cp, "cor_phylo")
  expect_equal(names(phyr_cp), c("corrs", "d", "B", "B_cov", "logLik", "AIC",
                                      "BIC", "niter", "convcode", "rcond_vals",
                                      "bootstrap", "settings", "call"),
                    label = "Names not correct.",
               ignore_attr = TRUE)
  phyr_cp_names <- sapply(names(phyr_cp), function(x) class(phyr_cp[[x]]))
  expected_classes <- c(corrs = "matrix", d = "matrix", B = "matrix", B_cov = "matrix", 
                        logLik = "numeric", AIC = "numeric", BIC = "numeric", 
                        niter = "numeric", convcode = "integer", rcond_vals = "numeric",
                        bootstrap = "list", settings = "list", call = "call")
  expect_class_equal <- function(par_name) {
    eval(bquote(expect_equal(class(phyr_cp[[.(par_name)]])[1], 
                             expected_classes[[.(par_name)]], ignore_attr = TRUE)))
  }
  for (n_ in names(phyr_cp)) expect_class_equal(n_)
  
  
  # (Below, I'm intentionally not testing for equal `B` and `B_cov` fields bc cor_phylo
  # has a mistake fixed in it that results in slightly different values here.)
  
  expect_par_equal <- function(cp_par, ape_par = NULL) {
    if (is.null(ape_par)) ape_par <- cp_par
    eval(bquote(expect_equal(phyr_cp[[.(cp_par)]], ape_cp[[.(ape_par)]], ignore_attr = TRUE)))
  }
  # (d = lower_d + exp(par) in cor_phylo, d = par in ape::corphylo: the
  # optimizers do not follow the same path; cor_phylo, with restarts, reaches
  # at least the optimum of one run of ape::corphylo())
  expect_equal(phyr_cp[["corrs"]], ape_cp[["cor.matrix"]], tolerance = 0.01, ignore_attr = TRUE)
  expect_par_equal("convcode")
  # the restricted log-likelihood of ape::corphylo() includes log(XX' XX) / 2,
  # with XX the variates standardized to a standard deviation of one: log(p (n - 1)) / 2
  c_reml <- 0.5 * log(p * (n - 1))
  # (that of ape::corphylo() is of the standardized variates; that of
  # cor_phylo() of the data: the restricted likelihood of the variate i has
  # n - k_i dimensions, k_i its intercept and covariates, and the covariates
  # are standardized too)
  dd <- data_list$data
  std <- (n - 1) * log(sd(dd$par1)) + (n - 2) * log(sd(dd$par2)) + log(sd(dd$cov2a))
  expect_gte(phyr_cp$logLik + std, ape_cp$logLik - c_reml - 1e-6)
  expect_lt(phyr_cp$logLik + std, ape_cp$logLik - c_reml + 0.1)
  # AIC and BIC (with log(n); ape::corphylo() uses log(n / pi))
  k <- (phyr_cp$AIC + 2 * phyr_cp$logLik) / 2
  expect_equal(k, (ape_cp$AIC + 2 * ape_cp$logLik) / 2)
  expect_equal(phyr_cp$BIC, -2 * phyr_cp$logLik + k * log(n))
  # the default (bobyqa, restarted) reaches at least the same optimum
  phyr_def <- cor_phylo(variates = ~ par1 + par2,
                        covariates = list(par2 ~ cov2a),
                        meas_errors = list(par1 ~ se1, par2 ~ se2),
                        data = data_list$data, phy = data_list$phy,
                        species = ~ species, lower_d = 0)
  expect_gte(phyr_def$logLik + std, ape_cp$logLik - c_reml - 1e-6)
  expect_equal(phyr_def$corrs, phyr_cp$corrs, tolerance = 1e-3)
  
  
  # Test that not converging produces proper warning:
  phyr_cp$convcode <- 1
  expect_output(print(phyr_cp), regexp = "Warning: convergence in .* not reached")
  
  
  # ----------------------------*
  
  # different inputs -----
  
  # ----------------------------*
  
  Vphy <- ape::vcv(data_list$phy)
  
  
  phyr_cp <- cor_phylo(variates = ~ par1 + par2,
                       meas_errors = list(par1 ~ se1, par2 ~ se2),
                       data = data_list$data, phy = Vphy,
                       REML = FALSE,
                       species = ~ species, method = "subplex")
  
  expect_s3_class(phyr_cp, "cor_phylo")
  expect_equal(names(phyr_cp), c("corrs", "d", "B", "B_cov", "logLik", "AIC",
                                      "BIC", "niter", "convcode", "rcond_vals",
                                      "bootstrap", "settings", "call"),
                    label = "Names not correct.", 
               ignore_attr = TRUE)
  phyr_cp_names <- sapply(names(phyr_cp), function(x) class(phyr_cp[[x]]))
  expected_classes <- c(corrs = "matrix", d = "matrix", B = "matrix", B_cov = "matrix", 
                        logLik = "numeric", AIC = "numeric", BIC = "numeric", 
                        niter = "numeric", convcode = "integer", rcond_vals = "numeric",
                        bootstrap = "list", settings = "list", call = "call")
  for (n_ in names(phyr_cp)) expect_class_equal(n_)
  
  
  # Test that not converging produces proper warning:
  phyr_cp$convcode <- 1
  expect_output(print(phyr_cp), regexp = "Warning: convergence in .* not reached")
  
  # Inspecting verbose output and testing `sann_options`:
  cp_out <- capture.output({
    phyr_cp_sann <- cor_phylo(variates = ~ par1 + par2,
                              meas_errors = list(par1 ~ se1, par2 ~ se2),
                              data = data_list$data, phy = Vphy,
                              species = ~ species, method = "sann",
                              verbose = TRUE,
                              sann_options = list(maxit = 100, temp = 1.1, tmax = 2))
  })
  cp_out <- unique(sapply(strsplit(cp_out, split = "\\s+"), length))
  expect_identical(cp_out, 6L)
  
  # ----------------------------*
  
  # Test for errors
  
  # ----------------------------*
  
  
  
  expect_error(cor_phylo(variates = ~ par1 + par2,
                         covariates = list(par2 ~ cov2a),
                         meas_errors = list(par1 ~ se1, par2 ~ se2),
                         species = ~ species,
                         data = data_list$data, 
                         phy = ape::rtree(n, br = NULL)), 
               regexp = "The input phylogeny has no branch lengths")
  
  expect_error(cor_phylo(variates = ~ par1,
                         data = data_list$data,
                         phy = data_list$phy,
                         species = ~ species), 
               regexp = "argument `variates` should have >= 2 variables.")
  
  expect_error(cor_phylo(variates = c("par1", "par2"),
                         data = data_list$data, phy = data_list$phy,
                         species = ~ species), 
               regexp = "The `variates` argument to `cor_phylo` must be a formula or matrix")
  expect_error(cor_phylo(variates = ~ par1 + par2,
                         covariates = c("cov2a"),
                         data = data_list$data, phy = data_list$phy,
                         species = ~ species), 
               regexp = "arg `covariates` must be NULL or a list")
  expect_error(cor_phylo(variates = ~ par1 + par2,
                         meas_errors = c("se2"),
                         data = data_list$data, phy = data_list$phy,
                         species = ~ species), 
               regexp = paste("The `meas_errors` argument to `cor_phylo` must be NULL,",
                              "a list, or matrix."))
  
  # ---------*
  # Inserting NAs:
  # ---------*
  x <- data_list$data$par1[10]
  data_list$data$par1[10] <- NA
  expect_error(cor_phylo(variates = ~ par1 + par2,
                         covariates = list(par2 ~ cov2a),
                         meas_errors = list(par1 ~ se1, par2 ~ se2),
                         data = data_list$data, phy = data_list$phy,
                         species = ~ species), 
               regexp = "NAs are not allowed in `variates`")
  data_list$data$par1[10] <- x
  
  x <- data_list$data$cov2a[10]
  data_list$data$cov2a[10] <- NA
  expect_error(cor_phylo(variates = ~ par1 + par2,
                         covariates = list(par2 ~ cov2a),
                         meas_errors = list(par1 ~ se1, par2 ~ se2),
                         data = data_list$data, phy = data_list$phy,
                         species = ~ species), 
               regexp = "NAs are not allowed in `covariates`")
  data_list$data$cov2a[10] <- x
  
  x <- data_list$data$se1[10]
  data_list$data$se1[10] <- NA
  expect_error(cor_phylo(variates = ~ par1 + par2,
                         covariates = list(par2 ~ cov2a),
                         meas_errors = list(par1 ~ se1, par2 ~ se2),
                         data = data_list$data, phy = data_list$phy,
                         species = ~ species), 
               regexp = "NAs are not allowed in `meas_errors`")
  data_list$data$se1[10] <- x
  
  x <- data_list$data$species[10]
  data_list$data$species[10] <- NA
  expect_error(cor_phylo(variates = ~ par1 + par2,
                         covariates = list(par2 ~ cov2a),
                         meas_errors = list(par1 ~ se1, par2 ~ se2),
                         data = data_list$data, phy = data_list$phy,
                         species = ~ species), 
               regexp = "NAs are not allowed in `species`")
  data_list$data$species[10] <- x
  
  
  # ----------------------------*
  
  
  # To store output:
  cp_output_tests <- list(forms = NA,
                          matrices = NA)
  
  # Using formulas:
  cp_output_tests$forms <- 
    cor_phylo(variates = ~ par1 + par2,
              covariates = list(par2 ~ cov2a),
              meas_errors = list(par1 ~ se1, par2 ~ se2),
              species = ~ species,
              phy = data_list$phy, data = data_list$data)
  
  # Using matrices:
  
  X <- as.matrix(data_list$data[,c("par1", "par2")])
  U <- list(par2 = cbind(cov2a = data_list$data$cov2a))
  M <- cbind(par1 = data_list$data$se1, par2 = data_list$data$se2)
  
  cp_output_tests$matrices <- 
    cor_phylo(variates = X,
              covariates = U,
              meas_errors = M,
              species = data_list$data$species,
              phy = data_list$phy)
  
  for (i in 2:length(cp_output_tests)) {
    # I'm adding `-length(cp_output_tests[[<index>]])` to exclude the `call` field
    # from each `cor_phylo` object, because is not expected to be the same.
    expect_equal(cp_output_tests[[1]][-length(cp_output_tests[[1]])], 
                 cp_output_tests[[i]][-length(cp_output_tests[[i]])],
                 label = names(cp_output_tests)[1],
                 expected.label = names(cp_output_tests)[i])
  }
  
  # ==================================================================*
  # ==================================================================*
  
  # bootstrapping -----
  
  # ==================================================================*
  # ==================================================================*
  
  
  cp <- cor_phylo(variates = ~ par1 + par2,
                  covariates = list(par2 ~ cov2a),
                  meas_errors = list(par1 ~ se1, par2 ~ se2),
                  data = data_list$data, phy = data_list$phy,
                  species = ~ species, boot = 10, keep_boots = "all")
  
  # With matrices as input
  cp2 <- 
    cor_phylo(variates = X,
              covariates = U,
              meas_errors = M,
              species = data_list$data$species,
              phy = data_list$phy,
              boot = 10, keep_boots = "all")
  
  cp_bci <- boot_ci(cp)
  cp_bci2 <- boot_ci(cp2)
  
  expect_identical(names(cp_bci), c("corrs", "d", "B0", "B_cov"))
  expect_identical(names(cp_bci2), c("corrs", "d", "B0", "B_cov"))
  expect_identical(paste(sapply(cp_bci, function(i) class(i)[1])), rep("matrix", 4))
  expect_identical(paste(sapply(cp_bci2, function(i) class(i)[1])), rep("matrix", 4))
  
  expect_output(print(cp), regexp = "Bootstrapped 95\\% CIs \\(.* reps\\):")
  expect_output(print(cp2), regexp = "Bootstrapped 95\\% CIs \\(.* reps\\):")
  
  # Check that not all reps are the same:
  for (n in c("corrs", "d", "B0")) {
    expect_false(all(cp_bci[[n]][,1] == cp_bci[[n]][,2]))
    expect_false(all(cp_bci2[[n]][,1] == cp_bci2[[n]][,2]))
  }
  expect_false(all(cp_bci$B_cov[lower.tri(cp_bci$B_cov)] == 
                     cp_bci$B_cov[upper.tri(cp_bci$B_cov)]))
  expect_false(all(cp_bci2$B_cov[lower.tri(cp_bci2$B_cov)] == 
                     cp_bci2$B_cov[upper.tri(cp_bci2$B_cov)]))
  
  
  cp_refit <- refit_boots(cp)
  cp_refit2 <- refit_boots(cp2)
  
  expect_output(print(cp_refit), "< Refits to cor_phylo bootstraps >")
  expect_output(print(cp_refit2), "< Refits to cor_phylo bootstraps >")
 
  
  # ----------------------------*
  
  # no correlation -----
  
  # ----------------------------*
  
  
  data_list$data$par3 <- runif(nrow(data_list$data)) * data_list$data$par1
  
  phyr_cp_nc <- cor_phylo(variates = ~ par1 + par2 + par3,
                          data = data_list$data, phy = data_list$phy,
                          species = ~ species, method = "nelder-mead-r",
                          no_corr = TRUE)
  
  
  expect_equal(sum(phyr_cp_nc$corrs[lower.tri(phyr_cp_nc$corrs)]), 0)
  expect_equal(sum(phyr_cp_nc$corrs[upper.tri(phyr_cp_nc$corrs)]), 0)
 
  # ----------------------------*
  
  # Testing for fix of error in printing when using `T` or `F` instead of `TRUE` or `FALSE`
  
  # ----------------------------*
  
  
  phyr_cp <- cor_phylo(variates = ~ par1 + par2,
                       data = data_list$data, phy = data_list$phy,
                       species = ~ species, constrain_d = TRUE)
  
  
  expect_output(print(phyr_cp), "Call to cor_phylo:")
})

test_that("cor_phylo measurement errors do not depend on the order of rows", {
  set.seed(21)
  n <- 30
  phy <- ape::rcoal(n)
  d <- data.frame(
    sp = phy$tip.label, a = ape::rTraitCont(phy), b = ape::rTraitCont(phy),
    se1 = runif(n, 0.05, 1), se2 = runif(n, 0.05, 1)
  )
  d$a <- d$a + rnorm(n, sd = d$se1)
  d$b <- d$b + rnorm(n, sd = d$se2)
  ds <- d[sample(n), ]
  fit <- function(dat) {
    quiet(cor_phylo(
      variates = ~ a + b, species = ~sp, phy = phy, data = dat,
      meas_errors = list(a ~ se1, b ~ se2)
    ))
  }
  f1 <- fit(d)
  f2 <- fit(ds)
  expect_equal(f2$corrs, f1$corrs, tolerance = 1e-4)
  expect_equal(f2$logLik, f1$logLik, tolerance = 1e-4)
  # measurement errors given as a matrix
  f3 <- quiet(cor_phylo(
    variates = ~ a + b, species = ~sp, phy = phy, data = ds,
    meas_errors = as.matrix(setNames(ds[c("se1", "se2")], c("a", "b")))
  ))
  expect_equal(f3$logLik, f1$logLik, tolerance = 1e-4)
})


test_that("cor_phylo restarts the optimizer from its solution", {
  skip_slow()
  skip_on_cran()
  sim <- function(n, p, seed = 1) {
    set.seed(seed)
    phy <- ape::rcoal(n, tip.label = paste0("sp", 1:n))
    C <- ape::vcv(phy)
    C <- C / max(C)
    R <- matrix(0.6, p, p)
    diag(R) <- 1
    X <- matrix(t(chol(kronecker(R, C) + diag(1e-8, n * p))) %*% rnorm(n * p), n, p)
    d <- data.frame(species = phy$tip.label)
    for (i in 1:p) d[[paste0("x", i)]] <- X[, i]
    d$u <- rnorm(n)
    d$x2 <- d$x2 + 0.5 * d$u
    d$se1 <- d$se2 <- 0.2
    list(d = d, phy = phy)
  }
  s <- sim(200, 2)
  f <- function(...) cor_phylo(~ x1 + x2, ~ species, s$phy, covariates = list(x2 ~ u),
                               meas_errors = list(x1 ~ se1, x2 ~ se2), data = s$d, ...)
  # one run of Nelder-Mead stops far from the optimum; with restarts, both
  # methods reach it
  once <- f(method = "nelder-mead-r", restart = FALSE)
  nm <- f(method = "nelder-mead-r")
  bq <- f()
  expect_lt(once$logLik, bq$logLik - 10)
  # (the likelihood is flat near the optimum: the two methods stop within
  # 0.01 of each other, at slightly different places on different platforms)
  expect_lt(abs(nm$logLik - bq$logLik), 0.01)
  expect_equal(nm$corrs, bq$corrs, tolerance = 0.01)
  expect_equal(bq$convcode, 0)
  expect_gt(bq$niter, f(restart = FALSE)$niter)
  # bootstrap without measurement errors: the fitted d is above one, which
  # gave a covariance matrix that is not positive definite (and an error in
  # the Cholesky decomposition) when the likelihood accepted such matrices
  s <- sim(50, 2)
  set.seed(2)
  fb <- cor_phylo(~ x1 + x2, ~ species, s$phy, data = s$d, boot = 5)
  expect_gt(max(fb$d), 1)
  expect_equal(dim(fb$bootstrap$corrs), c(2, 2, 5))
})


test_that("cor_phylo bootstrap replicates do not depend on how they are run", {
  skip_on_cran()
  # (the R sessions of macOS and Windows load the installed phyr)
  skip_if(!phyr_can_fork() && exists(".__DEVTOOLS__", envir = asNamespace("phyr"), inherits = FALSE))
  set.seed(3)
  phy <- ape::rcoal(30, tip.label = paste0("t", 1:30))
  d <- data.frame(species = phy$tip.label, a = rnorm(30), b = rnorm(30))
  set.seed(1)
  b1 <- cor_phylo(~ a + b, ~ species, phy, data = d, boot = 4, ncores = 1)
  set.seed(1)
  b2 <- cor_phylo(~ a + b, ~ species, phy, data = d, boot = 4, ncores = 2)
  expect_equal(b1$bootstrap$corrs, b2$bootstrap$corrs)
  expect_equal(b1$bootstrap$d, b2$bootstrap$d)
})

test_that("cor_phylo coefficients are on the scale of the data, in the order of their names", {
  skip_slow()
  skip_on_cran()
  set.seed(2)
  n <- 80
  phy <- ape::rcoal(n)
  L <- t(chol(ape::vcv(phy)))
  d <- data.frame(sp = phy$tip.label, u = rnorm(n, 20, 5))
  d$x1 <- as.vector(L %*% rnorm(n)) + 3 + 0.8 * d$u
  d$x2 <- as.vector(L %*% rnorm(n)) - 2
  fit <- function(v, cv, data = d, ...) {
    cor_phylo(v, ~ sp, phy, covariates = cv, data = data, rel_tol = 1e-12, ...)
  }
  f12 <- fit(~ x1 + x2, list(x1 ~ u))
  f21 <- fit(~ x2 + x1, list(x1 ~ u))
  expect_equal(rownames(f12$B), c("x1_0", "x1_u", "x2_0"))
  # the same model with the variates in the other order
  expect_equal(f12$B[rownames(f21$B), ], f21$B, tolerance = 1e-4)
  expect_equal(f12$B_cov[rownames(f21$B), rownames(f21$B)], f21$B_cov, tolerance = 1e-4)
  expect_equal(f12$B["x1_u", 1], 0.8, tolerance = 0.05)
  # shifting the covariate changes only the intercept, by slope * shift
  d2 <- d
  d2$u <- d2$u - 20
  fs <- fit(~ x1 + x2, list(x1 ~ u), data = d2)
  expect_equal(fs$B[-1, ], f12$B[-1, ], tolerance = 1e-4)
  expect_equal(fs$B["x1_0", 1], f12$B["x1_0", 1] + 20 * f12$B["x1_u", 1], tolerance = 1e-4)
  expect_equal(fs$B_cov[-1, -1], f12$B_cov[-1, -1], tolerance = 1e-4)
  # multiplying the variates by 10 multiplies the coefficients by 10
  d3 <- d
  d3[, c("x1", "x2")] <- 10 * d3[, c("x1", "x2")]
  f10 <- fit(~ x1 + x2, list(x1 ~ u), data = d3)
  expect_equal(f10$B[, 1:2], 10 * f12$B[, 1:2], tolerance = 1e-3)
  # bootstrap replicates are centred on the estimates
  set.seed(3)
  fb <- fit(~ x1 + x2, list(x1 ~ u), boot = 20)
  expect_equal(rowMeans(fb$bootstrap$B0)[2], f12$B[2, 1], tolerance = 0.05, ignore_attr = TRUE)
})

test_that("cor_phylo() drops constant covariates and the tips without data", {
  set.seed(8)
  n <- 30
  phy <- ape::rcoal(n + 3)
  phy$tip.label <- paste0("s", 1:(n + 3))
  d <- data.frame(species = phy$tip.label[1:n], x1 = rnorm(n), x2 = rnorm(n), u = rnorm(n), k = 1)
  expect_message(f0 <- cor_phylo(~ x1 + x2, ~ species, phy, data = d),
                 "3 species of the phylogeny without data were dropped: s31, s32, s33")
  f1 <- cor_phylo(~ x1 + x2, ~ species, ape::keep.tip(phy, d$species), data = d)
  expect_equal(f0$corrs, f1$corrs)
  expect_equal(f0$logLik, f1$logLik)
  # constant covariates
  fu <- suppressMessages(cor_phylo(~ x1 + x2, ~ species, phy, data = d,
                                   covariates = list(x1 ~ u)))
  expect_message(fk <- suppressWarnings(cor_phylo(~ x1 + x2, ~ species, phy, data = d,
                                                  covariates = list(x1 ~ u + k))),
                 "Constant covariates were dropped .*x1: k")
  expect_equal(fk$B, fu$B)
})

test_that("the log-likelihood of cor_phylo() is that of the data (not of the standardized variates)", {
  # (by brute force: the likelihood of the data in their units, maximized)
  set.seed(28)
  n <- 40
  phy <- ape::rcoal(n, tip.label = paste0("t", 1:n))
  C <- ape::vcv(phy)
  R <- matrix(c(1, 0.5, 0.5, 1), 2)
  Z <- MASS::mvrnorm(1, rep(0, 2 * n), kronecker(R, C))
  u <- rnorm(n)
  dat <- data.frame(species = phy$tip.label, x1 = 3 * Z[1:n] + rnorm(n, 0, 0.3),
                    x2 = 1 + 0.5 * u + Z[n + 1:n] / 4 + rnorm(n, 0, 0.3), u = 10 * u)
  V0 <- C / max(C)
  V0 <- V0 / exp(determinant(V0)$modulus[1] / n)
  tau <- diag(V0) - V0
  X <- c(dat$x1, dat$x2)
  UU <- cbind(rep(1:0, each = n), rep(0:1, each = n), c(rep(0, n), dat$u))
  nll <- function(par, REML) {
    L <- matrix(0, 2, 2)
    L[lower.tri(L, TRUE)] <- par[1:3]
    Rm <- t(L) %*% L
    d <- exp(par[4:5]) # (d can be larger than 1)
    Cm <- matrix(0, 2 * n, 2 * n)
    for (i in 1:2) for (j in 1:2) {
      Cm[(n * (i - 1) + 1):(i * n), (n * (j - 1) + 1):(j * n)] <-
        Rm[i, j] * (d[i]^tau * t(d[j]^tau) * (1 - (d[i] * d[j])^V0)) / (1 - d[i] * d[j])
    }
    ch <- tryCatch(chol(Cm), error = function(e) NULL)
    if (is.null(ch)) return(1e10)
    tryCatch({
      iV <- chol2inv(ch)
      G <- t(UU) %*% iV %*% UU
      H <- X - UU %*% solve(G, t(UU) %*% iV %*% X)
      0.5 * (2 * sum(log(diag(ch))) + drop(t(H) %*% iV %*% H) +
               (if (REML) determinant(G)$modulus[1] else 0) + (2 * n - if (REML) 3 else 0) * log(2 * pi))
    }, error = function(e) 1e10)
  }
  for (REML in c(FALSE, TRUE)) {
    cp <- cor_phylo(variates = ~ x1 + x2, species = ~species, phy = phy, covariates = list(x2 ~ u),
                    data = dat, REML = REML)
    best <- Inf
    for (s in 1:3) {
      # (from starting values on the scale of the data)
      st <- c(sd(dat$x1), 0.3 * sd(dat$x2), sd(dat$x2), rnorm(2, -0.5, 0.5))
      o <- optim(st, nll, REML = REML, method = "BFGS", control = list(maxit = 2000))
      o <- optim(o$par, nll, REML = REML, control = list(maxit = 5000, reltol = 1e-12))
      best <- min(best, o$value)
    }
    expect_equal(cp$logLik, -best, tolerance = 1e-4)
  }
})

test_that("cor_phylo() checks a var-cov matrix given as `phy` (names, order of the columns, Matrix)", {
  set.seed(10)
  phy <- ape::rcoal(20, tip.label = paste0("t", 1:20))
  d <- data.frame(species = phy$tip.label, par1 = rnorm(20), par2 = rnorm(20))
  V <- ape::vcv(phy)
  a <- cor_phylo(~ par1 + par2, ~ species, V, data = d)
  # columns in another order than the rows: reordered
  b <- cor_phylo(~ par1 + par2, ~ species, V[, rev(colnames(V))], data = d)
  expect_equal(b$corrs, a$corrs)
  # Matrix class
  m <- cor_phylo(~ par1 + par2, ~ species, Matrix::Matrix(V), data = d)
  expect_equal(m$corrs, a$corrs)
  # another scale: the same fit (up to the convergence of the optimizer)
  s <- cor_phylo(~ par1 + par2, ~ species, 5 * V, data = d)
  expect_equal(s$corrs, a$corrs, tolerance = 0.01)
  V2 <- V
  V2[1, 2] <- V2[1, 2] + 0.1
  expect_error(cor_phylo(~ par1 + par2, ~ species, V2, data = d), "must be symmetric")
  V3 <- V
  colnames(V3)[1] <- "x"
  expect_error(cor_phylo(~ par1 + par2, ~ species, V3, data = d), "row and column names")
  expect_error(cor_phylo(~ par1 + par2, ~ species, unname(V), data = d), "row and column names")
  expect_error(cor_phylo(~ par1 + par2, ~ species, V[, -1], data = d), "square")
})

test_that("cor_phylo() keeps its settings: arguments given as variables, refit_boots() in a function and with tips without data", {
  set.seed(10)
  phy <- ape::rcoal(30, tip.label = paste0("t", 1:30))
  d <- data.frame(species = phy$tip.label, par1 = rnorm(30), par2 = rnorm(30))
  cd <- TRUE
  f <- cor_phylo(~ par1 + par2, ~ species, phy, data = d, constrain_d = cd)
  expect_true(f$settings$constrain_d)
  expect_output(print(f), "values of d constrained")
  expect_error(cor_phylo(~ par1 + par2, ~ species, phy, data = d, REML = NA),
               "`REML` argument must be TRUE or FALSE")
  # cor_phylo() and refit_boots() called inside a function, with variables;
  # tips of the phylogeny without data
  fit_fun <- function(dd, rr) {
    set.seed(1)
    fit <- suppressMessages(cor_phylo(~ par1 + par2, ~ species, phy, data = dd,
                                      REML = rr, boot = 2, keep_boots = "all"))
    list(fit = fit, refits = refit_boots(fit))
  }
  out <- fit_fun(d[3:30, ], FALSE)
  expect_false(out$fit$settings$REML)
  r1 <- out$refits[[1]]
  expect_s3_class(r1, "cor_phylo")
  expect_false(r1$settings$REML)
  expect_equal(r1$settings$boot, 0)
  # the refit of a converged replicate gives its estimates
  expect_equal(c(r1$d), out$fit$bootstrap$d[, 1], tolerance = 1e-4)
  expect_equal(r1$corrs[1, 2], out$fit$bootstrap$corrs[1, 2, 1], tolerance = 1e-4)
  expect_identical(r1$call$REML, quote(rr))
  # settings changed in refit_boots()
  r2 <- refit_boots(out$fit, inds = 1, REML = TRUE)
  expect_true(r2[[1]]$settings$REML)
  expect_true(is.na(r2[[2]]))
  expect_error(refit_boots(out$fit, data = d), "cannot change the data")
})

test_that("cor_phylo() covariates and measurement errors of a variate that is not one: an error; of a transformed variate", {
  set.seed(10)
  phy <- ape::rcoal(30, tip.label = paste0("t", 1:30))
  d <- data.frame(species = phy$tip.label, par1 = rnorm(30), par2 = rnorm(30),
                  par3 = rnorm(30), cov2 = rnorm(30, 10, 4), se = 0.2)
  d$a <- exp(d$par2 + 0.1 * d$cov2)
  expect_error(cor_phylo(~ par1 + par2, ~ species, phy, data = d,
                         covariates = list(par3 ~ cov2)),
               "must be a variate \\(par1, par2\\), not par3")
  expect_error(cor_phylo(~ par1 + par2, ~ species, phy, data = d,
                         meas_errors = list(par3 ~ se)), "must be a variate")
  expect_error(cor_phylo(~ par1 + par2, ~ species, phy, data = d,
                         covariates = list(par2 ~ cov2, par2 ~ par3)),
               "more than one item for variate\\(s\\) par2")
  f <- cor_phylo(~ par1 + log(a), ~ species, phy, data = d,
                 covariates = list(log(a) ~ cov2), meas_errors = list(log(a) ~ se))
  expect_equal(rownames(f$B), c("par1_0", "log(a)_0", "log(a)_cov2"))
  d$la <- log(d$a)
  f2 <- cor_phylo(~ par1 + la, ~ species, phy, data = d,
                  covariates = list(la ~ cov2), meas_errors = list(la ~ se))
  expect_equal(unname(f$B), unname(f2$B))
})

test_that("cor_phylo(): constant variates, all-zero covariates, negative measurement errors, failed bootstrap replicates", {
  set.seed(10)
  phy <- ape::rcoal(20, tip.label = paste0("t", 1:20))
  d <- data.frame(species = phy$tip.label, par1 = rnorm(20), par2 = rnorm(20), k = 1,
                  neg = -0.5, z = 0)
  expect_error(cor_phylo(~ par1 + k, ~ species, phy, data = d),
               "the variates must not be constant: k")
  expect_error(cor_phylo(~ par1 + par2, ~ species, phy, data = d,
                         meas_errors = list(par1 ~ neg)), "must not be negative")
  # all-zero covariates: dropped as other constant covariates
  f0 <- cor_phylo(~ par1 + par2, ~ species, phy, data = d)
  X <- as.matrix(d[, c("par1", "par2")])
  expect_message(fz <- cor_phylo(X, species = d$species, phy = phy,
                                 covariates = list(par1 = cbind(z = rep(0, 20)))),
                 "Constant covariates were dropped .*par1: z")
  expect_equal(fz$B, f0$B)
  expect_message(fz2 <- cor_phylo(~ par1 + par2, ~ species, phy, data = d,
                                  covariates = list(par1 ~ z)), "par1: z")
  expect_equal(fz2$B, f0$B)
  # failed bootstrap replicates: left out of the CIs
  set.seed(2)
  fb <- cor_phylo(~ par1 + par2, ~ species, phy, data = d, boot = 4)
  fb$bootstrap$convcodes[1] <- 1L
  ci <- boot_ci(fb)
  fb2 <- fb
  for (n in c("corrs", "B_cov")) fb2$bootstrap[[n]] <- fb2$bootstrap[[n]][, , -1, drop = FALSE]
  for (n in c("d", "B0")) fb2$bootstrap[[n]] <- fb2$bootstrap[[n]][, -1, drop = FALSE]
  fb2$bootstrap$convcodes <- fb2$bootstrap$convcodes[-1]
  expect_equal(ci, boot_ci(fb2))
  expect_output(print(fb), "\\(3 reps\\)")
  expect_output(print(fb), "failed on 1 bootstrap replicate")
  fb$bootstrap$convcodes[] <- 1L
  expect_error(boot_ci(fb), "None of the 4 bootstrap replicates converged")
  expect_output(print(fb), "none of the 4 bootstrap replicates converged")
})

test_that("cor_phylo(): variates and species of different lengths, duplicated tips: errors", {
  set.seed(23)
  phy <- ape::rcoal(10)
  X <- cbind(a = rnorm(11), b = rnorm(11))
  # (the last row was ignored)
  expect_error(cor_phylo(X, phy$tip.label, phy), "11 rows, but `species` has 10")
  expect_error(cor_phylo(X[1:9, ], phy$tip.label, phy), "9 rows, but `species` has 10")
  expect_error(cor_phylo(~ a + b, phy$tip.label, phy, data = as.data.frame(X)), "11 rows")
  phy$tip.label[2] <- phy$tip.label[1]
  expect_error(cor_phylo(X[1:9, ], phy$tip.label[-1], phy), "duplicated tip labels")
})

test_that("the covariance of cor_phylo() is that of the process along the branches", {
  # innovations at each step of the branches (the first step of a and b is
  # shared), on a tree whose tips have different heights
  V <- ape::vcv(ape::read.tree(text = "((a:1,b:4):1,c:1);"))
  tau <- diag(V) - V
  x <- matrix(c(1, 3, 4, 1, -2, 2))
  X <- kronecker(diag(2), matrix(1, 3, 1))
  ll <- function(d, r, grad = FALSE) {
    f <- if (grad) cor_phylo_LL_grad else cor_phylo_LL
    f(c(sqrt(1 - r^2), r, 1, log(d)), x, X, matrix(0, 6, 1), V, tau, FALSE, FALSE, 0, FALSE, 1e-10)
  }
  direct <- function(d, r) {
    steps <- function(d) rbind(c(d, 1, 0, 0, 0, 0, 0), c(d^4, 0, d^3, d^2, d, 1, 0), c(0, 0, 0, 0, 0, 0, 1))
    B <- as.matrix(Matrix::bdiag(steps(d[1]), steps(d[2])))
    C <- B %*% kronecker(matrix(c(1, r, r, 1), 2), diag(7)) %*% t(B)
    W <- solve(C)
    h <- x - X %*% solve(t(X) %*% W %*% X, t(X) %*% W %*% x)
    0.5 * (as.numeric(determinant(C)$modulus) + sum(h * (W %*% h)))
  }
  # (d1 d2 = 1: Brownian motion, or its limit, which had no value)
  for (d in list(c(0.2, 0.95), c(0.7, 0.7), c(1, 1), c(0.5, 2), c(1.2, 1.1), c(0.9, 1.05), c(1 + 1e-9, 1))) {
    for (r in c(0.5, 0.9)) {
      expect_equal(ll(d, r), direct(d, r), tolerance = 1e-9)
      num <- vapply(1:2, function(i) {
        e <- replace(c(0, 0), i, 1e-5)
        (direct(d * exp(e), r) - direct(d * exp(-e), r)) / 2e-5
      }, 0)
      expect_equal(ll(d, r, TRUE)[4:5], num, tolerance = 1e-6)
    }
  }
})

test_that("the decay times of cor_phylo() are those of each species (tips of different heights)", {
  # (as in the constructor of the fits: logLik at the estimates by brute force)
  set.seed(12)
  phy <- ape::rtree(25)
  L <- t(chol(ape::vcv(phy)))
  e <- drop(L %*% rnorm(25))
  d <- data.frame(sp = phy$tip.label, a = e + rnorm(25, 0, 0.5), b = 0.5 * e + drop(L %*% rnorm(25)))
  m <- cor_phylo(~ a + b, ~ sp, phy, data = d, REML = FALSE)
  V <- ape::vcv(phy)
  V <- V / max(V)
  V <- V / exp(determinant(V)$modulus[1] / 25)
  tau <- diag(V) - V
  D <- m$d[, 1]
  C <- function(i, j) D[i]^tau * t(D[j]^tau) * (1 - (D[i] * D[j])^V) / (1 - D[i] * D[j])
  nll <- function(par) {
    S <- crossprod(matrix(c(par[1:2], 0, par[3]), 2))
    W <- rbind(cbind(S[1, 1] * C(1, 1), S[1, 2] * C(1, 2)), cbind(S[1, 2] * C(2, 1), S[2, 2] * C(2, 2)))
    U <- tryCatch(chol(W), error = function(e) NULL)
    if (is.null(U)) return(1e10)
    z <- backsolve(U, c(d$a, d$b), transpose = TRUE)
    X <- backsolve(U, kronecker(diag(2), matrix(1, 25, 1)), transpose = TRUE)
    sum(log(diag(U))) + 0.5 * sum(qr.resid(qr(X), z)^2) + 25 * log(2 * pi)
  }
  best <- min(vapply(c(-0.5, 0.5), function(s) {
    o <- optim(c(1, s, 1), nll, control = list(maxit = 5000, reltol = 1e-13))
    optim(o$par, nll, control = list(maxit = 5000, reltol = 1e-13))$value
  }, 0))
  expect_equal(m$logLik, -best, tolerance = 1e-5)
})

test_that("the simulator of the tests has the correlations requested", {
  none <- list(NULL, NULL)
  for (r in c(-0.5, 0, 0.5)) {
    s <- sim_cor_phylo_variates(10, r, c(0.7, 0.7), matrix(0, 10, 2), U_means = none, U_sds = none, B = none)
    expect_equal(cov2cor(tcrossprod(s$iD))[1, 11], r)
  }
})

test_that("traits of Brownian motion (d = 1) are simulated", {
  none <- list(NULL, NULL)
  cov_of <- function(d) {
    set.seed(3)
    s <- sim_cor_phylo_variates(10, 0.5, d, matrix(0, 10, 2), U_means = none, U_sds = none, B = none)
    tcrossprod(s$iD)
  }
  expect_true(all(is.finite(cov_of(c(1, 1)))))
  for (d in list(c(1, 1), c(0.5, 2))) {
    expect_equal(cov_of(d), cov_of(d * (1 - 1e-7)), tolerance = 1e-5)
  }
})

test_that("tidy() and glance() give the estimates and intervals of cor_phylo()", {
  set.seed(3)
  phy <- ape::rcoal(25, tip.label = paste0("t", 1:25))
  d <- data.frame(species = phy$tip.label, a = rnorm(25), b = rnorm(25), c = rnorm(25))
  fit <- cor_phylo(~ a + b + c, ~species, phy, data = d)
  z <- tidy(fit, conf.int = TRUE, conf.level = 0.9)
  expect_equal(unname(as.matrix(z[2:5])), unname(as.matrix(fit$B)))
  expect_equal(z$conf.high, unname(z$estimate + qnorm(0.95) * z$std.error))
  expect_equal(tidy(fit, "signal")$estimate, as.numeric(fit$d))
  r <- tidy(fit, "correlations")
  expect_equal(r$estimate, fit$corrs[cbind(r$term1, r$term2)])
  expect_equal(nrow(r), 3)
  expect_error(tidy(fit, "signal", conf.int = TRUE), "argument boot")
  g <- glance(fit)
  expect_equal(c(g$logLik, g$AIC, g$boot), c(fit$logLik, fit$AIC, 0))
  fit <- quiet(cor_phylo(~ a + b, ~species, phy, data = d, boot = 10))
  ci <- boot_ci(fit, alpha = 0.1)
  r <- tidy(fit, "correlations", conf.int = TRUE, conf.level = 0.9)
  expect_equal(c(r$conf.low, r$conf.high), c(ci$corrs[2, 1], ci$corrs[1, 2]))
  expect_equal(unname(as.matrix(tidy(fit, conf.int = TRUE, conf.level = 0.9)[6:7])), unname(ci$B0))
  expect_equal(glance(fit)$boot, 10)
})

test_that("small P-values of the coefficients are not zero", {
  set.seed(2)
  phy <- ape::rcoal(30)
  X <- cbind(a = 3 + rnorm(30), b = rnorm(30))
  rownames(X) <- phy$tip.label
  B <- cor_phylo(variates = X, phy = phy, species = phy$tip.label)$B
  expect_gt(B[1, "Z-score"], 10)
  expect_equal(B[, "P-value"], 2 * pnorm(-abs(B[, "Z-score"])), tolerance = 1e-10)
})

test_that("bootstrap replicates with simulated annealing do not depend on the number of cores", {
  skip_long_on_cran()
  set.seed(2)
  phy <- ape::rcoal(20)
  X <- cbind(a = rnorm(20), b = rnorm(20))
  rownames(X) <- phy$tip.label
  fit <- function(ncores) {
    set.seed(3)
    m <- quiet(cor_phylo(variates = X, phy = phy, species = phy$tip.label, method = "sann", boot = 3,
                         keep_boots = "all", sann_options = list(maxit = 200, temp = 0.25), restart = FALSE,
                         ncores = ncores))
    list(m$bootstrap$corrs, runif(1))
  }
  expect_equal(fit(1), fit(2), tolerance = 1e-8)
})

test_that("cor_phylo() reaches the optimum with species separated by very short branches", {
  # two sister species separated by a branch of length v: the matrices at the optimum are badly conditioned,
  # and the fits stopped far from it (logLik = -1e10 at worst), with convcode 0
  for (v in c(1e-10, 1e-12)) {
    for (seed in c(101, 106, 108)) {
      set.seed(seed)
      phy <- ape::rcoal(40)
      node <- which(tabulate(phy$edge[phy$edge[, 2] <= 40, 1]) == 2)[1]
      sisters <- which(phy$edge[, 1] == node)
      above <- which(phy$edge[, 2] == node)
      phy$edge.length[above] <- phy$edge.length[above] + phy$edge.length[sisters[1]] - v
      phy$edge.length[sisters] <- v
      z <- t(chol(ape::vcv(phy) + diag(1e-14, 40))) %*% matrix(rnorm(80), 40) %*% chol(matrix(c(1, 0.8, 0.8, 1), 2))
      d <- data.frame(sp = phy$tip.label, a = z[, 1], b = z[, 2])
      fit <- cor_phylo(~ a + b, species = ~sp, data = d, phy = phy)
      # the correlation of the independent contrasts, and the likelihood of brownian motion (d = 1), which
      # that of the fit cannot be much below
      contrasts <- cbind(ape::pic(z[, 1], phy), ape::pic(z[, 2], phy))
      R <- crossprod(contrasts)
      expect_lt(abs(fit$corrs[1, 2] - cov2cor(R)[1, 2]), 0.1)
      V <- kronecker(R / 39, ape::vcv(phy))
      X <- kronecker(diag(2), rep(1, 40))
      V.inv <- solve(V, tol = 0)
      e <- as.vector(z) - X %*% solve(t(X) %*% V.inv %*% X, t(X) %*% V.inv %*% as.vector(z))
      logLik.BM <- -0.5 * (78 * log(2 * pi) + determinant(V)$modulus[1] + sum(e * (V.inv %*% e)) +
                             determinant(t(X) %*% V.inv %*% X)$modulus[1])
      expect_gt(fit$logLik, logLik.BM - 0.5)
    }
  }
})

test_that("cor_phylo(): input that cannot be fitted gives clear errors", {
  set.seed(2)
  phy <- ape::rcoal(20)
  d <- data.frame(sp = phy$tip.label, a = rnorm(20), b = rnorm(20), x = rnorm(20), se = 0.2)
  d$x2 <- 2 * d$x + 1
  d$a2 <- 3 * d$a
  fit <- function(...) cor_phylo(..., species = ~sp, data = d)
  expect_error(fit(~ a + b, covariates = list(a ~ x + x2), phy = phy), "covariates of a .*linear combinations.* x2")
  expect_error(fit(~ a + b + a2, phy = phy), "variates must not be linear combinations.* a2")
  d.inf <- d
  d.inf$a[3] <- Inf
  expect_error(cor_phylo(~ a + b, species = ~sp, data = d.inf, phy = phy), "infinite")
  V <- ape::vcv(phy)
  V[1, 2] <- V[2, 1] <- 5
  expect_error(fit(~ a + b, phy = V), "not positive definite")
  zero <- phy
  node <- which(tabulate(zero$edge[zero$edge[, 2] <= 20, 1]) == 2)[1]
  zero$edge.length[zero$edge[, 1] == node] <- 0
  expect_error(fit(~ a + b, phy = zero, meas_errors = list(a ~ se)), "branches of length zero")
  # a threshold that no matrix passes
  expect_error(fit(~ a + b, phy = phy, rcond_threshold = 1), "likelihood could not be calculated")
})

test_that("cor_phylo(): names with spaces", {
  set.seed(3)
  phy <- ape::rcoal(20)
  d <- data.frame(sp = phy$tip.label, a = rnorm(20), b = rnorm(20), x = rnorm(20))
  ref <- cor_phylo(~ a + b, species = ~sp, data = d, phy = phy, covariates = list(a ~ x))
  names(d) <- c("the species", "body mass", "b", "x 1")
  fit <- cor_phylo(~ `body mass` + b, species = ~`the species`, data = d, phy = phy, covariates = list(`body mass` ~ `x 1`))
  expect_equal(unname(fit$corrs), unname(ref$corrs))
  expect_equal(unname(fit$B), unname(ref$B))
  expect_equal(colnames(fit$corrs), c("body mass", "b"))
})

test_that("constrain_d = TRUE gives the unconstrained fit if it has d <= 1, and the best one at the bound otherwise", {
  data_of <- function(i, d.true = NULL) {
    set.seed(i)
    tree <- ape::rcoal(25)
    x <- rnorm(25)
    if (!is.null(d.true)) {
      tree$edge.length <- tree$edge.length / max(ape::node.depth.edgelength(tree))
      # (a late burst: d > 1)
      V <- ape::vcv(tree)
      x <- as.vector(t(chol(d.true^(2 * (1 - V)) * (1 - d.true^(2 * V)) / (1 - d.true^2))) %*% x)
    }
    list(tree = tree, d = data.frame(sp = tree$tip.label, x = x, y = x / 2 + rnorm(25)))
  }
  fit <- function(s, limit, ...) cor_phylo(~ x + y, ~ sp, s$tree, data = s$d, constrain_d = limit, REML = FALSE, ...)
  for (i in c(1, 23, 31, 35)) {
    s <- data_of(i)
    free <- fit(s, FALSE)
    expect_true(all(free$d <= 1))
    constrained <- fit(s, TRUE)
    expect_equal(constrained$logLik, free$logLik)
    expect_equal(constrained$corrs, free$corrs)
    expect_equal(constrained$d, free$d)
  }
  # the bound binds: the best of fits from many starting values of the other parameters with d at the bound
  binds <- 0
  for (i in 1:12) {
    s <- data_of(i, 3)
    free <- fit(s, FALSE)
    if (all(free$d <= 1)) next
    binds <- binds + 1
    constrained <- fit(s, TRUE)
    expect_identical(constrained$convcode, 0L)
    expect_true(all(constrained$d <= 1) && any(constrained$d > 1 - 1e-6))
    expect_lt(constrained$logLik, free$logLik + 1e-6)
    for (method in c("bobyqa", "subplex", "nelder-mead-r")) {
      # (for one of these data sets, the likelihood has two maxima that differ by 0.07)
      expect_lte(fit(s, TRUE, method = method)$logLik, constrained$logLik + if (i == 12) 0.1 else 1e-3)
    }
  }
  expect_gt(binds, 2)
  expect_error(fit(data_of(1), TRUE, lower_d = 1), "less than 1")
})
