# Ordinal models (family = "ordinal") fitted with bayes = TRUE ----
#
# INLA has a likelihood for them ("pom"), with at most 10 categories, without an intercept, and with a
# Dirichlet prior of the first cutpoint. Here, the model is given to INLA as a regression of binary data, with the same
# likelihood: as in pglmm_family_ordinal(), for an observation in category k,
#   P(y = k) = P(y > k - 1) P(y <= k) (1 - exp(-(c_k - c_(k - 1)))),
# i.e. a success with the linear predictor eta - c_(k - 1) (k > 1), a failure with eta - c_k (k < K), both
# with the logit link, and for 1 < k < K, a failure with the linear predictor -(c_k - c_(k - 1)) and the
# log link (one for each category, whose weight is the number of its observations).
# The cutpoints c_2, ..., c_(K - 1) are then fixed effects, normal with a standard deviation of 10 around
# their values without covariates and random terms (start, given as offsets), c_1 = 0, and the model has the intercept of
# bayes = FALSE. The linear predictors are A (eta, c - start), with the matrix A of control.predictor; its
# first rows are those of eta for the n observations (as with the spatial terms: pglmm_bayes_has_A()),
# and the next ones the cutpoints. With two categories, it is the binomial model.
# The variational Bayes correction of the means of INLA is not used: it fails with these three
# likelihoods (estimates far from those of maximum likelihood).

# What the engine needs: the starting values of the cutpoints (all of them, the first one 0)
pglmm_bayes_ordinal_setup <- function(Y) {
  n.cat <- max(Y)
  above <- vapply(seq_len(n.cat - 1), function(k) mean(Y > k), 1)
  cuts <- -stats::qlogis(above)
  list(ordinal = TRUE, start = cuts - cuts[1])
}

# The arguments of INLA (argus, from pglmm_bayes_inla_args()) with these data. env: the frame with the
# objects of the f() terms (inla_effects, phyr_inla), whose values are extended to the rows of the cutpoints
pglmm_bayes_ordinal_args <- function(argus, setup, Y, prior.weights, env) {
  n <- length(Y)
  wt <- if (is.null(prior.weights)) rep(1, n) else prior.weights
  if (length(setup$start) == 1) {
    argus$family <- "binomial"
    argus$data$.pglmm_response <- Y - 1
    argus$Ntrials <- rep(1, n)
    if (!is.null(prior.weights)) argus$weights <- wt
    return(argus)
  }
  if (length(argus$control.family)) {
    phyr_abort("bayes_options$control.family is not available for family = \"ordinal\", which has no hyperparameters in INLA.")
  }
  start <- setup$start
  n.cut <- length(start) - 1
  A <- argus$control.predictor$A
  if (is.null(A)) A <- Matrix::Diagonal(n)
  n.pred <- ncol(A)
  extend <- function(x, by) if (length(x) == n.pred) c(x, rep(by, n.cut)) else x
  for (name in grep("^inla_effects", ls(env), value = TRUE)) {
    x <- get(name, envir = env)
    assign(name, if (is.list(x)) lapply(x, extend, by = NA) else extend(x, NA), envir = env)
  }
  phyr_inla <- get("phyr_inla", envir = env)
  phyr_inla$weights <- lapply(phyr_inla$weights, extend, by = 0)
  for (k in c("reps", "groups")) if (length(phyr_inla[[k]])) phyr_inla[[k]] <- lapply(phyr_inla[[k]], extend, by = NA)
  assign("phyr_inla", phyr_inla, envir = env)
  data.names <- setdiff(names(argus$data), ".pglmm_response")
  argus$data[data.names] <- lapply(argus$data[data.names], extend, by = 0)
  argus$data$inla_cut <- c(rep(NA, n.pred), seq_len(n.cut))

  # the rows of A: eta and the cutpoints (without a response), and the binary data
  above <- which(Y > 1)
  below <- which(Y <= n.cut + 1)
  observation <- c(above, below)
  cutpoint <- c(Y[above] - 1, Y[below])
  n.binary <- length(observation)
  with.cut <- which(cutpoint > 1)
  cut.part <- Matrix::sparseMatrix(i = with.cut, j = cutpoint[with.cut] - 1, x = -1, dims = c(n.binary, n.cut))
  gaps <- diag(-1, n.cut)
  gaps[cbind(seq_len(n.cut), seq_len(n.cut) - 1)[-1, , drop = FALSE]] <- 1
  none <- function(rows, columns) Matrix::sparseMatrix(i = integer(0), j = integer(0), x = numeric(0), dims = c(rows, columns))
  argus$control.predictor$A <- methods::as(rbind(
    cbind(A, none(n, n.cut)), cbind(none(n.cut, n.pred), Matrix::Diagonal(n.cut)),
    cbind(A[observation, , drop = FALSE], cut.part), cbind(none(n.cut, n.pred), Matrix::Matrix(gaps, sparse = TRUE))
  ), "CsparseMatrix")
  argus$offset <- c(rep(0, n), start[-1], -start[cutpoint], -diff(start))
  argus$family <- c("binomial", "binomial")
  argus$control.family <- list(list(), list(control.link = list(model = "log")))
  argus$data$.pglmm_response <- cbind(
    c(rep(NA, n + n.cut), rep(1:0, c(length(above), length(below))), rep(NA, n.cut)), c(rep(NA, n + n.cut + n.binary), rep(0, n.cut))
  )
  argus$Ntrials <- rep(1, n + 2 * n.cut + n.binary)
  argus$weights <- c(rep(1, n + n.cut), wt[observation], vapply(seq_len(n.cut) + 1, function(k) sum(wt[Y == k]), 1))
  argus$formula <- stats::update(argus$formula, . ~ . + f(inla_cut, model = "iid", hyper = list(
    prec = list(initial = log(1 / 100), fixed = TRUE)
  )))
  argus$control.inla$control.vb <- utils::modifyList(as.list(argus$control.inla$control.vb), list(enable = FALSE))
  argus
}

# The setup with the posterior means and standard deviations of the distances between the cutpoints, the last
# rows of the linear predictor of INLA (with the sign changed)
pglmm_bayes_ordinal_gaps <- function(setup, fit, Y) {
  n.cut <- length(setup$start) - 1
  if (n.cut == 0) return(setup)
  rows <- length(Y) + n.cut + sum(Y > 1) + sum(Y <= n.cut + 1) + seq_len(n.cut)
  s <- fit$summary.linear.predictor[rows, , drop = FALSE]
  setup$gaps <- data.frame(mean = -s[["mean"]], sd = s[["sd"]])
  setup
}

# k draws of the cutpoints (rows; the first one 0) from draws of the latent values of INLA (latent, with the
# rows inla_cut:1, ...), or from the draws of the other cutpoints (cuts). The joint posterior of INLA is normal: with few
# observations in a category, the distance between its cutpoints would be negative in some draws. The distances
# are given a lognormal distribution instead, with the same mean and standard deviation (and normal scores, and so about
# the same correlations), which is nearly the same as the normal distribution if the category is not rare.
pglmm_bayes_ordinal_cuts <- function(setup, latent, k = ncol(latent), cuts = NULL) {
  n.cut <- length(setup$start) - 1
  if (n.cut == 0) return(matrix(0, 1, k))
  if (is.null(cuts)) cuts <- latent[match(paste0("inla_cut:", seq_len(n.cut)), rownames(latent)), , drop = FALSE] + setup$start[-1]
  gaps <- cuts - rbind(0, cuts[-n.cut, , drop = FALSE])
  score <- (gaps - setup$gaps$mean) / setup$gaps$sd
  average <- pmax(setup$gaps$mean, 1e-8)
  log.var <- log1p((setup$gaps$sd / average)^2)
  gaps <- exp(log(average) - log.var / 2 + sqrt(log.var) * score)
  unname(rbind(0, matrix(apply(gaps, 2, cumsum), n.cut)))
}

# What the fit has for the cutpoints: posterior summaries, with 95% credible intervals
pglmm_bayes_ordinal_results <- function(fit, setup, marginal.summ, categories) {
  s <- fit$summary.random$inla_cut
  stopifnot(length(setup$start) == 1 || !is.null(s))
  cut.names <- pglmm_cutpoint_names(categories)
  cuts <- setup$start + c(0, s[[marginal.summ]])
  ci <- data.frame("0.025quant" = setup$start + c(0, s[["0.025quant"]]), "0.975quant" = setup$start + c(0, s[["0.975quant"]]),
                   row.names = cut.names, check.names = FALSE)
  list(categories = categories, cutpoints = stats::setNames(cuts, cut.names), cutpoints.ci = ci, cut.setup = setup)
}

# The DIC and the WAIC of the model with more than two categories, from draws of the joint posterior: for INLA,
# the binary data of an observation are independent observations, which changes the WAIC, and the DIC is missing if the posterior of the distance between
# two cutpoints has negative values. DIC: the deviance at the posterior means of the linear predictor and the
# cutpoints, plus two times the effective number of parameters, as in INLA
pglmm_bayes_ordinal_ic <- function(fit, setup, Y, prior.weights, k = 4000) {
  n <- length(Y)
  n.cut <- length(setup$start) - 1
  latent <- pglmm_fixed_seed(pglmm_bayes_posterior_draws(fit, k, "APredictor")$latent)
  cuts <- pglmm_bayes_ordinal_cuts(setup, cuts = latent[n + seq_len(n.cut), , drop = FALSE], k = k)
  wt <- if (is.null(prior.weights)) 1 else prior.weights
  log_density <- function(eta, cuts) log(pglmm_ordinal_prob(eta, cuts)[cbind(seq_len(n), Y)]) * wt
  logp <- vapply(seq_len(k), function(j) log_density(latent[seq_len(n), j], cuts[, j]), numeric(n))
  largest <- apply(logp, 1, max)
  log.mean <- largest + log(rowMeans(exp(logp - largest)))
  s <- fit$summary.linear.predictor[["mean"]]
  at.mean <- sum(log_density(s[seq_len(n)], c(0, cumsum(setup$gaps$mean))))
  deviance <- -2 * mean(colSums(logp))
  list(DIC = 2 * deviance + 2 * at.mean, WAIC = -2 * sum(log.mean - apply(logp, 1, stats::var)))
}
