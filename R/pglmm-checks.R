# Checks of the arguments of pglmm() before fitting ----

# cov_ranef: a named list of phylogenies (class phylo) and covariance matrices
# (matrix or Matrix; data frames of numbers are taken as matrices). Other
# objects gave errors such as "object 'Vphy' not found", and a phylogeny not
# in a list one naming its components (edge, tip.label, ...). Returns
# cov_ranef.
pglmm_check_cov_ranef <- function(cov_ranef) {
  if (is.null(cov_ranef)) return(NULL)
  example.text <- "e.g. cov_ranef = list(sp = tree, site = Vsite), named by the grouping variables"
  if (inherits(cov_ranef, c("phylo", "multiPhylo", "matrix", "Matrix", "dist", "data.frame")) ||
      !is.list(cov_ranef)) {
    phyr_abort("cov_ranef should be a list of phylogenies or covariance matrices, ", example.text, ".")
  }
  if (!length(cov_ranef)) return(NULL)
  nm <- names(cov_ranef)
  if (is.null(nm) || any(is.na(nm) | !nzchar(nm))) {
    phyr_abort("The elements of cov_ranef should have names, ", example.text, ".")
  }
  for (g in nm) {
    x <- cov_ranef[[g]]
    # an unrooted phylogeny (e.g. from maximum likelihood, not ultrametric,
    # with a basal trichotomy): its basal node is taken as the root, which
    # sets the shared branch lengths, i.e. the covariances (an ultrametric
    # phylogeny with a basal polytomy is a rooted one)
    if (inherits(x, "phylo") && !is.null(x$edge.length) && !ape::is.rooted(x) &&
        !ape::is.ultrametric(x)) {
      phyr_warn("The phylogeny of ", g, " is unrooted: its basal node is taken as the root, which ",
                "sets the covariances of the ", g, ". Root it first (e.g. ape::root() with an ",
                "outgroup, or phytools::midpoint.root()).")
    }
    if (inherits(x, "phylo") || inherits(x, c("matrix", "Matrix"))) {
      pglmm_check_dup_labels(x, g)
      next
    }
    if (inherits(x, "pglmm_field_spec")) next # (spatial and temporal terms, see pglmm_mesh(), pglmm_ar1())
    if (inherits(x, "multiPhylo")) {
      phyr_abort("cov_ranef$", g, " has several phylogenies (multiPhylo): give one; to fit a set of ",
                 "phylogenies, fit the model to each of them.")
    }
    if (inherits(x, "dist")) {
      phyr_abort("cov_ranef$", g, " is a distance matrix (dist), not a covariance matrix: give a ",
                 "covariance matrix, e.g. exp(-as.matrix(d) / range).")
    }
    if (is.data.frame(x) && all(vapply(x, is.numeric, TRUE))) {
      cov.matrix <- as.matrix(x)
      if (is.null(colnames(cov.matrix)) || is.null(rownames(cov.matrix)) || identical(rownames(cov.matrix), as.character(seq_len(nrow(cov.matrix))))) {
        rownames(cov.matrix) <- colnames(cov.matrix)
      }
      pglmm_check_dup_labels(cov.matrix, g)
      cov_ranef[[g]] <- cov.matrix
      next
    }
    phyr_abort("cov_ranef$", g, " should be a phylogeny (class phylo) or a covariance matrix; it is of class ",
               paste(class(x), collapse = "/"), ".")
  }
  cov_ranef
}

# A phylogeny or covariance matrix of cov_ranef (g) with duplicated tip labels
# or row names: an error (the rows of the data were matched to the first of
# them, without a warning)
pglmm_check_dup_labels <- function(x, g, what = paste0("cov_ranef$", g)) {
  label <- if (inherits(x, "phylo")) x$tip.label else rownames(x)
  dup <- unique(label[duplicated(label)])
  if (length(dup)) {
    phyr_abort(what, " has ", length(dup), if (inherits(x, "phylo")) " duplicated tip label" else
                 " duplicated row name", if (length(dup) > 1) "s", ": ", ps_some(dup),
               if (length(dup) <= 5) ".", " Each ", if (inherits(x, "phylo")) "tip" else "row",
               " should be a different level of ", g, ": drop or rename the duplicates.")
  }
  invisible(NULL)
}

# The family: a name of the families of pglmm(), with a suggestion for a
# misspelled one
pglmm_check_family <- function(family, bayes) {
  # (the same families with bayes = TRUE and FALSE)
  fams <- c("gaussian", pglmm_laplace_families)
  if (is.character(family) && length(family) == 1 && family %in% fams) return(invisible(NULL))
  near <- if (is.character(family) && length(family) == 1) {
    fams[utils::adist(tolower(family), tolower(fams)) <= 2]
  }
  phyr_abort("family = \"", paste(family, collapse = " "), "\" is not available",
             if (bayes) " with bayes = TRUE", "; the families are ", paste0("\"", fams, "\"", collapse = ", "),
             ".", if (length(near)) paste0(" Did you mean \"", near[1], "\"?"))
}

# data with the variables of the fixed effects that are not in data but in
# the environment of the formula, with one value per row of data (as
# model.frame() finds them), as columns: the rows with missing values are then
# dropped from them too (they gave "variable lengths differ" when rows were
# dropped)
pglmm_add_env_vars <- function(formula, data) {
  if (!inherits(formula, "formula") || is.null(data)) return(data)
  env <- environment(formula)
  if (is.null(env)) return(data)
  for (v in setdiff(all.vars(pglmm_nobars(formula)), names(data))) {
    if (!exists(v, envir = env)) next
    x <- get(v, envir = env)
    if ((is.atomic(x) || is.factor(x)) && is.null(dim(x)) && length(x) == nrow(data) && nrow(data) > 1) {
      data[[v]] <- x
    }
  }
  data
}

# The data of a model fitted without data, as lm() and lme4 (model.frame())
# find them: the variables of the formula (fixed effects, response, grouping
# variables without "__" and covariates of random slopes) and of the
# ziformula, from the environment env (that of the formula), with as many
# values as the response; NULL if there are none (pglmm() then says which
# variables it does not find).
pglmm_env_data <- function(formula, ziformula, env) {
  if (!inherits(formula, "formula") || is.null(env)) return(NULL)
  zi.formula <- if (inherits(ziformula, "formula")) ziformula
  vars <- unique(sub("__$", "", c(all.vars(formula), if (!is.null(zi.formula)) all.vars(zi.formula))))
  vals <- list()
  for (v in vars) {
    if (!exists(v, envir = env)) next
    x <- get(v, envir = env)
    if ((is.atomic(x) || is.factor(x)) && is.null(dim(x)) && !is.function(x)) vals[[v]] <- x
  }
  y <- if (length(formula) == 3) all.vars(formula[[2]]) else character(0)
  n <- if (length(y) && y[1] %in% names(vals)) length(vals[[y[1]]]) else NA
  if (is.na(n) || n < 1) return(NULL)
  vals <- vals[lengths(vals) == n]
  if (!length(vals)) return(NULL)
  as.data.frame(vals, stringsAsFactors = FALSE, optional = TRUE)
}

# Stop for the smooth terms of mgcv (s(), te(), ti(), t2()) in a formula, which
# are not available (they gave 'could not find function "s"', or an error of
# model.frame() with mgcv loaded); not for other functions with these names in
# the environment of the formula
pglmm_check_smooths <- function(formula) {
  if (!inherits(formula, "formula")) return(invisible(NULL))
  env <- environment(formula)
  if (is.null(env)) env <- globalenv()
  is.smooth <- function(f) {
    fun <- get0(f, envir = env, mode = "function")
    is.null(fun) || identical(environmentName(environment(fun)), "mgcv")
  }
  find.smooth <- function(e) {
    if (!is.call(e)) return(NULL)
    f <- e[[1]]
    if (is.name(f) && as.character(f) %in% c("s", "te", "ti", "t2") && is.smooth(as.character(f))) return(e)
    if (is.call(f) && identical(f[[1]], as.name("::")) && identical(f[[2]], as.name("mgcv"))) return(e)
    for (a in as.list(e)[-1]) if (!is.null(found <- find.smooth(a))) return(found)
    NULL
  }
  smooth.term <- find.smooth(formula[[length(formula)]])
  if (is.null(smooth.term)) return(invisible(NULL))
  x <- all.vars(smooth.term)
  phyr_abort("Smooth terms such as ", deparse1(smooth.term), " are not available. For a non-linear effect, use a ",
             "spline in the fixed effects, e.g. splines::ns(", if (length(x)) x[1] else "x", ", 3).")
}

# The variables of the fixed effects that are neither in data nor in the
# environment of the formula
pglmm_check_vars <- function(formula, data) {
  v <- all.vars(pglmm_nobars(formula))
  if ("." %in% v) {
    phyr_abort("Formulas with . (all the other columns of data) are not supported: give the ",
               "covariates by name.")
  }
  env <- environment(formula)
  if (is.null(env)) env <- parent.frame()
  # (variables outside data: not functions, e.g. t or c, found by exists())
  found <- function(x) exists(x, envir = env) && !is.function(get(x, envir = env))
  miss <- v[!v %in% names(data) & !vapply(v, found, TRUE)]
  if (length(miss)) {
    phyr_abort("The variable", if (length(miss) > 1) "s", " ", paste(miss, collapse = ", "),
               " of the formula ", if (length(miss) > 1) "are" else "is", " not in data.")
  }
  invisible(NULL)
}

# Random terms whose grouping variable (or combination of variables) has a
# single level in the data: their variance cannot be estimated (as lme4)
pglmm_check_levels <- function(terms, data) {
  for (re.term in terms) {
    g <- re.term$group
    key <- unique(do.call(paste, c(lapply(g, function(v) as.character(data[[v]])), sep = ":")))
    if (length(key) < 2) {
      phyr_abort("The grouping variable", if (length(g) > 1) "s", " of the random term ", re.term$name,
                 " ha", if (length(g) > 1) "ve" else "s", " a single level in the data (", key[1],
                 "), so its variance cannot be estimated: remove the term.")
    }
  }
  invisible(NULL)
}

# Warn for an intercept without phylogeny with one level per observation
# (e.g. 1|sp@site with one observation per combination of its grouping
# variables, or 1|id; see pglmm_is_obs_term()): an observation-level term, whose variance cannot be estimated
# with gaussian data (it is confounded with the residual variance) and binary
# data, and overlaps the dispersion parameter of the families that have one
# (it is the observation-level term 1|obs of poisson and binomial data with
# trials, see pglmm_re_obs()). Returns the names of the terms that cannot be
# estimated (gaussian and binary data), which pglmm_fit() drops. With
# stop.all = TRUE (bayes = FALSE), stops if all the random terms would be
# dropped (the model would have none).
pglmm_check_obs_terms <- function(terms, data, formula, family, stop.all = FALSE) {
  family <- as.character(family)
  resp <- tryCatch(model.response(model.frame(pglmm_nobars(formula), data, na.action = NULL)),
                   error = function(e) NULL)
  binary <- family == "binomial" && !pglmm_has_trials(resp, data) || family == "ordinal"
  spec <- pglmm_family_spec(family)
  disp <- if (!is.null(spec$disp)) {
    label <- spec$disp$name[spec$disp$name != "zi"]
    if (length(label)) label
  }
  why <- if (family == "gaussian") {
    "its variance is confounded with the residual variance, so it cannot be estimated"
  } else if (binary) {
    paste0("its variance cannot be estimated with ", if (family == "ordinal") "ordinal" else "binary (0/1)", " data")
  } else if (!is.null(disp)) {
    paste0("it overlaps the dispersion parameter (", disp[1], ") of the ", family,
           " family, so that the two are hard to separate")
  }
  if (is.null(why)) return(invisible(character(0)))
  to.drop <- family == "gaussian" || binary
  if (to.drop && stop.all && length(terms) &&
      all(vapply(terms, pglmm_is_obs_term, TRUE, terms = terms, data = data))) {
    nm <- vapply(terms, `[[`, "", "name")
    phyr_abort("The random term", if (length(nm) > 1) "s", " ", paste(nm, collapse = ", "),
               if (length(nm) > 1) " have" else " has", " one level per observation: ",
               if (length(nm) > 1) "they are observation-level terms" else "it is an observation-level term",
               ", and ", why, ". Without ", if (length(nm) > 1) "them" else "it", ", the model has no ",
               "random terms: use lm() or glm() for models with fixed effects only.")
  }
  out <- character(0)
  for (re.term in terms) {
    if (pglmm_is_obs_term(re.term, terms, data)) {
      phyr_warn("The random term ", re.term$name, " has one level per observation (one observation for each ",
                if (length(re.term$group) > 1) paste0("combination of ", paste(re.term$group, collapse = " and "))
                else paste0("level of ", re.term$group), "): it is an observation-level ",
                "term, and ", why, ". ",
                if (to.drop) "It is dropped from the model (with bayes = FALSE)." else "Consider removing it",
                if (!to.drop) " (with several observations for some combinations, it is not an observation-level term).")
      if (to.drop) out <- c(out, re.term$name)
    }
  }
  invisible(out)
}

# A formula without a response (~ x), which gave unclear errors
pglmm_check_two_sided <- function(formula) {
  if (inherits(formula, "formula") && length(formula) == 2) {
    phyr_abort("The formula has no response: it should be e.g. y ~ ", deparse1(formula[[2]]), ".")
  }
}

# The formula without the random terms named drop (as the names of the terms
# of pglmm_parse_re(), e.g. "1|sp@site")
pglmm_drop_terms <- function(formula, drop) {
  bars <- reformulas::findbars(formula)
  nm <- vapply(bars, function(b) paste0(deparse1(b[[2]]), "|", deparse1(b[[3]])), "")
  # (names with spaces, `my x`, have backticks in calls only: the formula is made of calls, not of
  # strings)
  plain <- function(x) gsub("[ `]", "", x)
  keep <- bars[!plain(nm) %in% plain(drop)]
  fixed <- pglmm_nobars(formula)
  rhs <- Reduce(function(a, b) call("+", a, call("(", b)), keep, fixed[[length(fixed)]])
  f <- call("~", fixed[[2]], rhs)
  stats::as.formula(f, env = environment(formula))
}

# data with the unused levels of the factors of the fixed effects dropped (as
# lm() and lme4 do), e.g. levels whose rows all have missing values. Only the
# factors with unused levels are changed: droplevels() also drops the
# contrasts set on a factor (contrasts(f) <- contr.sum(3)), which were then
# replaced by treatment contrasts; when levels are dropped, these contrasts
# no longer fit, and a warning says so.
pglmm_drop_unused_levels <- function(formula, data) {
  v <- intersect(all.vars(pglmm_nobars(formula)), names(data))
  for (z in v) {
    f <- data[[z]]
    if (!is.factor(f) || all(levels(f) %in% as.character(f))) next
    if (!is.null(attr(f, "contrasts"))) {
      phyr_warn("The unused levels of ", z, " are dropped, and with them the contrasts set on it ",
                "(the default contrasts are used); set them on the factor without these levels.")
    }
    data[[z]] <- droplevels(f)
  }
  data
}

# Stops when the design matrix of the fixed effects (rows without missing
# values) does not have full column rank, naming the columns that are linear
# combinations of the others (the fitting code otherwise fails with errors
# such as "exactly singular" or "NA/NaN gradient evaluation")
pglmm_check_rank <- function(formula, data, family = NULL, bayes = FALSE) {
  fixed.formula <- pglmm_nobars(formula)
  mframe <- tryCatch(model.frame(fixed.formula, data = data, na.action = stats::na.omit), error = function(e) NULL)
  if (is.null(mframe) || !nrow(mframe)) return(invisible(NULL))
  # infinite values (e.g. log(0)) are kept by na.omit() and complete.cases():
  # the sparse code returned a fit of NaN without an error
  y <- model.response(mframe)
  pglmm_check_response(y, family, data, bayes)
  # (factor and logical responses are those of binomial models, as glm(), and ordered
  # factors those of ordinal models, checked by pglmm_check_response())
  if (!identical(as.character(family), "ordinal") && (is.factor(y) || is.logical(y)) && !is.null(family) &&
      !family %in% c("binomial", "betabinomial", "zeroinflated.binomial")) {
    phyr_abort("The response is a ", if (is.factor(y)) "factor" else "logical", "; family = \"", family,
               "\" needs numbers (factor and logical responses are for binomial models, and ordered factors for ",
               "family = \"ordinal\").")
  }
  if (is.numeric(y) && any(!is.finite(y))) {
    n.bad <- sum(!is.finite(as.matrix(y)))
    phyr_abort("The response has ", n.bad, " infinite value", if (n.bad > 1) "s", " (e.g. log(0)); drop ",
               if (n.bad > 1) "these rows" else "this row", " or transform the response otherwise.")
  }
  if (!bayes) pglmm_check_family_response(y, family, data)
  X <- model.matrix(attr(mframe, "terms"), data = mframe)
  bad <- colnames(X)[colSums(!is.finite(X)) > 0]
  if (length(bad)) {
    phyr_abort("The fixed effect", if (length(bad) > 1) "s", " ", paste(bad, collapse = ", "), " ha",
               if (length(bad) > 1) "ve" else "s", " infinite values (e.g. log(0)); drop these rows or ",
               "transform the covariates otherwise.")
  }
  # gaussian models need more observations than fixed effects, for the
  # residual variance (with as many, the residuals are zero: the sparse code
  # returned a log-likelihood of -1e10, or an unbounded one for ML); not with
  # known sampling variances (samp_var) or bayes = TRUE (with priors)
  if (identical(family, "gaussian") && !bayes && nrow(X) <= ncol(X) && ncol(X) > 0 &&
      !(".pglmm_samp_var" %in% names(data))) {
    phyr_abort("The model has ", nrow(X), " observation", if (nrow(X) > 1) "s", " and ", ncol(X),
               " fixed effect", if (ncol(X) > 1) "s", ": gaussian models need more observations than ",
               "fixed effects (to estimate the residual variance).")
  }
  if (!ncol(X)) {
    phyr_abort("Models without fixed effects (e.g. y ~ 0 + (1 | sp)) are not supported: keep the ",
               "intercept (y ~ 1 + (1 | sp)).")
  }
  # (centred and scaled as in the fits, so that a covariate with a large mean
  # is not taken for a multiple of the intercept)
  qr.of.X <- qr(X %*% pglmm_x_cond(X, joint = FALSE)$A)
  if (qr.of.X$rank < ncol(X)) {
    aliased.names <- colnames(X)[qr.of.X$pivot[(qr.of.X$rank + 1):ncol(X)]]
    phyr_abort("The fixed effects are not identifiable: ",
               paste0("\"", aliased.names, "\"", collapse = ", "),
               if (length(aliased.names) > 1) " are linear combinations" else " is a linear combination",
               " of the other columns of the design matrix (e.g. a predictor that is a multiple of ",
               "another, or an interaction of factors with a combination without observations); drop ",
               if (length(aliased.names) > 1) "them" else "it", " from the formula.")
  }
  # the effects of hurdle Gamma models are only for the positive values
  if (identical(as.character(family), "hurdle.Gamma") && is.numeric(y)) {
    X.pos <- X[y > 0, , drop = FALSE]
    qr.of.pos <- if (nrow(X.pos)) qr(X.pos %*% pglmm_x_cond(X, joint = FALSE)$A)
    if (!is.null(qr.of.pos) && qr.of.pos$rank < ncol(X)) {
      phyr_abort("The fixed effects are not identifiable from the ", nrow(X.pos), " positive values of the response, which ",
                 "are the only ones that they describe in a hurdle model: ",
                 paste0("\"", colnames(X)[qr.of.pos$pivot[(qr.of.pos$rank + 1):ncol(X)]], "\"", collapse = ", "),
                 " (e.g. a level of a factor with only zeros). Drop them from the formula (they can be in ziformula), or merge ",
                 "the levels with others.")
    }
  }
  invisible(colnames(X))
}

# Responses that the families cannot take (y, the response of the model frame
# of the rows used): character vectors (they were coerced to NA, with a
# warning, and the fit failed with "missing value where TRUE/FALSE needed" or
# was of the rows that are numbers), matrices other than cbind(successes,
# failures) of binomial models (gaussian models failed with "non-conformable
# arguments"), and constant gaussian responses (the fit had standard errors of
# 0, without a message; also Gamma and beta); a warning for non-integer poisson
# responses
pglmm_check_response <- function(y, family = NULL, data = NULL, bayes = FALSE) {
  if (identical(as.character(family), "ordinal")) return(pglmm_check_ordinal(y))
  if (is.character(y)) {
    phyr_abort("The response is a character vector: give numbers",
               if (is.null(family) || family %in% pglmm_binomial_families)
                 ", or a factor or logical for binomial models", ".")
  }
  binom <- !is.null(family) && family %in% pglmm_binomial_families
  if (is.matrix(y) && ncol(y) > 1 && !(binom && ncol(y) == 2)) {
    phyr_abort("The response is a matrix of ", ncol(y), " columns: ",
               if (binom) "binomial responses with more than one trial are cbind(successes, failures)."
               else paste0("family = \"", family, "\" needs one column (cbind() responses are for binomial ",
                           "models with more than one trial)."))
  }
  # (also Gamma and beta: their dispersion went to its bound, with a large
  # log-likelihood and no message)
  if (!is.null(family) && family %in% c("gaussian", "Gamma", "gamma", "beta", "ordbeta") && is.numeric(y) &&
      length(y) > 1 && all(is.finite(y)) &&
      diff(range(y)) == 0 && !(".pglmm_samp_var" %in% names(data))) {
    phyr_abort("The response is ", format(y[1]), " for all observations, so the model cannot be fitted.")
  }
  # (one warning, instead of one of dpois() for each observation; not when the
  # fit stops on the response anyway: negative or infinite values, or bayes =
  # TRUE, which needs counts)
  if (identical(family, "poisson") && !bayes && is.numeric(y) && all(is.finite(y)) && all(y >= 0) &&
      any(abs(y - round(y)) > 1e-7)) {
    phyr_warn(check = "likelihood", 'The response of family = "poisson" has non-integer values: the log-likelihood ',
              "(and AIC) is not that of counts.")
  }
  invisible(NULL)
}

# The response of ordinal models: an ordered factor, or whole numbers for the categories (of a
# factor without an order, and of names, the order is not known)
pglmm_check_ordinal <- function(y) {
  give <- "give an ordered factor with the categories from the lowest to the highest, factor(y, levels = ..., ordered = TRUE)"
  if (is.matrix(y) && ncol(y) > 1) phyr_abort("family = \"ordinal\" needs one column as response: ", give, ".")
  if (is.character(y) || is.logical(y) || is.factor(y) && !is.ordered(y)) {
    phyr_abort("The response of family = \"ordinal\" is ", if (is.factor(y)) "a factor without an order"
               else if (is.logical(y)) "logical" else "a character vector", ": ", give,
               if (is.factor(y)) paste0(" (its levels are ", paste(utils::head(levels(y), 5), collapse = ", "),
                                        if (nlevels(y) > 5) ", ...", ")"), ".")
  }
  if (is.numeric(y)) {
    if (any(!is.finite(y))) phyr_abort("The response has infinite values.")
    if (any(y != round(y))) {
      phyr_abort("The response of family = \"ordinal\" has numbers that are not whole numbers: ", give, ".")
    }
  }
  categories <- pglmm_categories(y)
  if (length(categories) < 2) {
    phyr_abort("The response is ", categories[1], " for all observations, so the model cannot be fitted.")
  }
  if (length(categories) > 50) {
    phyr_abort("The response of family = \"ordinal\" has ", length(categories), " categories (at most 50): each one adds a ",
               "parameter. Combine categories, or use a family for numbers.")
  }
  invisible(NULL)
}

# The checks of the response of the family (spec$check of
# pglmm_family_spec()) before the code paths are chosen, so that all of them
# (bayes = FALSE) give the same errors: the sparse and Laplace code check it
# (pglmm_glmm_data()), but the dense code (PQL) failed inside glm() ("y values
# must be 0 <= y <= 1") or solve() ("solution not found", for a binomial
# response of zeros). y: the response of the model frame of the rows used.
# Proportions of binomial models with their numbers of trials as weights are
# left to pglmm_glmm_data(), which has errors of its own for them.
pglmm_check_family_response <- function(y, family, data) {
  spec <- pglmm_family_spec(family)
  if (is.null(spec) || is.character(y)) return(invisible(NULL))
  if (pglmm_trials_family(family) && !is.null(pglmm_prior_weights(data))) return(invisible(NULL))
  y <- pglmm_response_numeric(y, family)
  if (is.matrix(y) && ncol(y) == 2) {
    size <- rowSums(y)
    y <- y[, 1]
  } else {
    size <- rep(1, NROW(y))
  }
  y <- as.numeric(y)
  spec$check(y, size)
}

# Checks the starting values given to pglmm(), once for all the engines:
# s2.init must be finite and non-negative (variances of exactly 0 are moved to
# 1e-4, since the optimizers cannot leave a variance of 0), and B.init must
# have one value per column of the design matrix (xcols, from
# pglmm_check_rank()). Returns s2.init.
pglmm_check_init <- function(s2.init, B.init, xcols) {
  if (!is.null(s2.init)) {
    if (!is.numeric(s2.init) || !length(s2.init) || any(!is.finite(s2.init)) || any(s2.init < 0)) {
      phyr_abort("s2.init should contain finite, non-negative variances.")
    }
    s2.init <- pmax(as.numeric(s2.init), 1e-4)
  }
  if (!is.null(B.init) && !is.null(xcols)) {
    if (!is.numeric(B.init) || any(!is.finite(B.init))) {
      phyr_abort("B.init should contain finite numbers.")
    }
    if (length(B.init) != length(xcols)) {
      phyr_abort("B.init should have one value per fixed effect (", length(xcols), ": ",
                 paste(xcols, collapse = ", "), "); it has ", length(B.init), ".")
    }
  }
  s2.init
}

# Factor levels (of the main effects) whose responses are all 0 (poisson and
# negative binomial data), or all 0 or all successes (binomial data): their
# fixed effect is infinite, and the fits fail with a generic error (or stop
# with a huge estimate). Stops, naming them.
pglmm_check_extreme_levels <- function(formula, data, family) {
  bad <- pglmm_extreme_levels(formula, data, family)
  if (length(bad)) {
    phyr_abort("The responses of ", if (length(bad) > 1) "these levels" else "this level",
               " of the fixed effects are all at a bound: ", paste(bad, collapse = ", "),
               ". Their fixed effects would be infinite (complete separation), and the model ",
               "cannot be fitted: drop these rows, merge the level with another, or model the ",
               "variable as a random term (e.g. (1 | ", sub(" = .*", "", bad[1]), ")).")
  }
  invisible(NULL)
}

# The levels of the factors with a main effect whose responses are all at a
# bound, as "v = level (all 0)"; with interactions = TRUE, also the
# combinations of levels of the interactions between factors, as
# "v1 = a and v2 = b (all 0)". Combinations within a level (or a smaller
# combination) already found are left out.
pglmm_extreme_levels <- function(formula, data, family, interactions = FALSE) {
  fam <- if (is.character(family)) family else family$family
  ordinal <- fam == "ordinal"
  binom <- fam %in% c("binomial", "betabinomial", "ordbeta") || ordinal
  cnt <- fam %in% c("poisson", "nbinomial", "tweedie")
  if (!binom && !cnt) return(character(0))
  fixed.formula <- pglmm_nobars(formula)
  mframe <- tryCatch(model.frame(fixed.formula, data = data, na.action = stats::na.omit), error = function(e) NULL)
  if (is.null(mframe) || !nrow(mframe)) return(character(0))
  y <- model.response(mframe)
  if (is.matrix(y)) {
    if (ncol(y) != 2) return(character(0))
    total <- rowSums(y)
    y <- ifelse(total > 0, y[, 1] / total, NA)
  }
  # (the position between the lowest and the highest category)
  if (ordinal) {
    y <- pglmm_response_numeric(y, "ordinal") - 1
    y <- y / max(y)
  }
  if (!is.numeric(y) && !is.logical(y)) return(character(0))
  y <- as.numeric(y)
  # (factors with a main effect: those only in interactions, e.g. f:x, can
  # have levels whose responses are all 0, with finite estimates)
  model.terms <- terms(mframe)
  in.term <- attr(model.terms, "factors")
  if (!length(in.term)) return(character(0)) # (no fixed effects but the intercept)
  is.fac <- vapply(mframe, function(x) is.null(dim(x)) && (is.factor(x) || is.character(x) || is.logical(x)), NA)
  bad <- character(0)
  found <- rep(FALSE, length(y)) # rows of the levels found
  for (k in which(interactions | attr(model.terms, "order") == 1)) { # (by increasing order)
    vars <- rownames(in.term)[in.term[, k] > 0]
    if (!all(is.fac[vars])) next
    values <- lapply(mframe[vars], as.character)
    cell <- do.call(paste, c(values, sep = "\r"))
    for (z in unique(cell)) {
      rows <- which(cell == z)
      y.lev <- y[rows]
      y.lev <- y.lev[!is.na(y.lev)]
      if (!length(y.lev) || all(found[rows])) next
      bound <- if (all(y.lev == 0)) if (ordinal) "all in the lowest category" else "all 0" else if (binom && all(y.lev == 1)) {
        if (ordinal) "all in the highest category" else if (fam == "ordbeta") "all 1" else "all successes"
      }
      if (is.null(bound)) next
      lev <- vapply(values, function(x) x[rows[1]], "")
      bad <- c(bad, paste0(paste(vars, lev, sep = " = ", collapse = " and "), " (", bound, ")"))
      if (interactions) found[rows] <- TRUE
    }
  }
  bad
}

# Sentence for the errors and warnings of fits without finite estimates: the
# levels and combinations of levels at a bound ("" if there are none)
pglmm_extreme_levels_msg <- function(formula, data, family, max.show = 5) {
  bad <- pglmm_extreme_levels(formula, data, family, interactions = TRUE)
  if (!length(bad)) return("")
  more <- length(bad) - max.show
  paste0("The responses of ", if (length(bad) > 1) "these groups are" else "this group are", " all at a bound: ",
         paste(utils::head(bad, max.show), collapse = ", "), if (more > 0) paste0(", and ", more, " more"),
         ". Their fixed effects would be infinite (complete separation): drop these rows, merge the ",
         "levels with others, or leave out the interaction. ")
}
