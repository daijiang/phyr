# Parsing of random terms, data preparation and checks shared by all the code
# paths of pglmm() ----

# Whether a (symmetric) matrix is positive definite, numerically: its
# Cholesky decomposition exists and its smallest pivot is not negligible
pglmm_is_pd <- function(V, tol = 1e-10) {
  V <- as.matrix(V)
  # (with missing values, chol() fails with some BLAS and gives NaN with others)
  if (!all(is.finite(V))) return(FALSE)
  R <- tryCatch(chol(V), error = function(e) NULL)
  !is.null(R) && isTRUE(min(diag(R))^2 > tol * max(abs(diag(V))))
}

# Whether a matrix is symmetric, up to rounding (missing values are left to
# pglmm_cov_problem())
pglmm_is_symmetric <- function(V) {
  V <- as.matrix(V)
  max.abs <- max(abs(V[is.finite(V)]), 0)
  !any(abs(V - t(V)) > 1e-8 * max.abs, na.rm = TRUE)
}

# Why the covariance matrix V of `what` (e.g. "variable sp in cov_ranef") is
# not positive definite, in words that do not need linear algebra: the levels
# at fault (row names of V), the usual cause and a fix. tree: V comes from a
# phylogeny. The message ends with the technical term, for those who know it.
pglmm_cov_problem <- function(V, what, tree = FALSE) {
  V <- as.matrix(V)
  lev <- rownames(V)
  if (is.null(lev)) lev <- as.character(seq_len(nrow(V)))
  n <- nrow(V)
  msg <- function(..., tech = TRUE) {
    paste0("The covariance matrix of ", what, " cannot be used: ", ...,
           if (tech) "\n(Technically, the matrix is not positive definite.)")
  }
  fix_diag <- "add a small amount to its diagonal, e.g. V + diag(1e-6 * mean(diag(V)), nrow(V))"
  bad <- !is.finite(V)
  if (any(bad)) {
    return(msg("it has missing or infinite values (in the rows of ",
               ps_some(lev[rowSums(bad) > 0]), ")."))
  }
  if (!pglmm_is_symmetric(V)) {
    asym.pos <- which(abs(V - t(V)) > 1e-8 * max(abs(V)), arr.ind = TRUE)[1, ]
    return(msg("it is not symmetric: the value for ", lev[asym.pos[1]], " and ", lev[asym.pos[2]],
               " is not the value for ", lev[asym.pos[2]], " and ", lev[asym.pos[1]], ".", tech = FALSE))
  }
  if (any(diag(V) <= 0)) {
    return(msg("the variance (diagonal value) of ", ps_some(lev[diag(V) <= 0]),
               " is zero or negative; every level needs a positive variance."))
  }
  # levels with the same row (up to rounding): their effects are the same
  # random variable, so the model cannot tell them apart. Rows are compared
  # through two fixed projections (cheap for large matrices)
  proj <- V %*% cbind(sin(seq_len(n)), cos(1.7 * seq_len(n))) / max(abs(V))
  key <- paste(signif(proj[, 1], 8), signif(proj[, 2], 8))
  grp <- split(lev, factor(key, levels = unique(key)))
  grp <- grp[lengths(grp) > 1]
  if (length(grp)) {
    same <- vapply(utils::head(grp, 3), function(g) {
      if (length(g) == 2) paste(g, collapse = " and ") else paste(ps_some(g), "(all the same)")
    }, "")
    return(msg(
      "some levels have exactly the same values, so the model cannot tell their effects apart: ",
      paste(same, collapse = "; "), if (length(grp) > 3) "; ...", ".\n",
      if (tree) {
        paste0("In a phylogeny, this happens when tips are joined by branches of length zero. ",
               "Give these tips short branches, or merge them into one level in the data.")
      } else {
        paste0("This happens, for example, when species have the same trait values or sites ",
               "the same coordinates. Merge these levels into one in the data, or ", fix_diag, ".")
      }))
  }
  # nearly singular if adding a little to the diagonal makes it usable (the
  # fix suggested below), otherwise it has clearly negative eigenvalues
  if (!pglmm_is_pd(V + diag(1e-6 * mean(diag(V)), n))) {
    return(msg(
      "it is not a valid covariance matrix, as it implies negative variances for some ",
      "combinations of levels.\nThis happens with similarities computed as 1 - distance, ",
      "with correlations computed from incomplete data, and with matrices edited by hand. ",
      "Compute it from distances d with a kernel such as exp(-d / l), or use the closest ",
      "valid matrix, Matrix::nearPD(V)$mat."))
  }
  corr <- stats::cov2cor(V)
  diag(corr) <- NA
  asym.pos <- which(corr == max(corr, na.rm = TRUE), arr.ind = TRUE)[1, ]
  msg("some levels are (almost) exact combinations of other levels, so the model cannot tell ",
      "their effects apart",
      if (corr[asym.pos[1], asym.pos[2]] > 0.9999) {
        paste0(" (e.g. ", lev[asym.pos[1]], " and ", lev[asym.pos[2]], " are almost identical: correlation ",
               signif(corr[asym.pos[1], asym.pos[2]], 6), ")")
      }, ".\n",
      "This happens with a Gaussian kernel exp(-(d / l)^2) of distances d (exp(-d / l) works ",
      "better), with matrices computed as T %*% t(T) from fewer traits than levels, and with ",
      "levels that are almost identical. To use the matrix, ", fix_diag, ".")
}

# standardize_cov of pglmm(), pglmm_compare() and prep_dat_pglmm(): "diag"
# (the default), "det" or "none". TRUE and FALSE, its values before phyr
# 1.9.7, are "det" (the standardization TRUE meant) and "none".
pglmm_standardize_arg <- function(x) {
  if (isTRUE(x)) return("det")
  if (isFALSE(x)) return("none")
  if (!is.character(x) || !length(x) || anyNA(x)) {
    phyr_abort('standardize_cov must be "diag", "det" or "none".')
  }
  match.arg(x, c("diag", "det", "none"))
}

# A covariance matrix V standardized as standardize_cov (pglmm_standardize_arg()):
# "diag", to a mean diagonal of one (for the covariance matrix of an
# ultrametric phylogeny, its correlation matrix, ape::vcv(tree, corr = TRUE));
# "det", divided by its maximum, then to a determinant of one (on the log
# scale: det() under- or overflows for large matrices); "none": as given
pglmm_standardize_matrix <- function(V, standardize) {
  switch(standardize,
    diag = V / mean(diag(V)),
    det = {
      V <- V / max(V)
      V / exp(determinant(V)$modulus[1] / nrow(V))
    },
    none = V
  )
}

#' Process the var-cov matrices of random terms
#'
#' @param x A named list of var-cov matrices of random terms. The names should be the
#' group variables that are used as random terms and must be presented. The actual object
#' can be a phylogeny with class "phylo" or a prepared var-cov matrix. If it is a phylogeny,
#' we will prune it and then convert it to a var-cov matrix assuming brownian motion evolution.
#' The var-cov matrices are then standardized as \code{standardize} says (see
#' \code{pglmm_standardize_matrix()}).
#' @param df A data frame that includes the group variables, i.e., names of \code{x}.
#' @param standardize How to standardize the var-cov matrices: \code{"diag"},
#'   \code{"det"} or \code{"none"} (or \code{TRUE} / \code{FALSE}, see
#'   \code{pglmm_standardize_arg()}).
#' @return A named list, which includes the processed var-cov matrices of random terms.
#' @noRd

parse_conv_ranef <- function(x, df, standardize = "diag") {
  if (is.null(names(x))) phyr_abort("conv_ranef list must have names")
  standardize <- pglmm_standardize_arg(standardize)
  x2 <- x
  out_list <- lapply(1:length(x), function(i) {
    cov.i <- x[[i]]
    levels.i <- levels(df[, names(x)[i]])
    if ("phylo" %in% class(cov.i)) {
      # phylogeny
      cov.i <- pglmm_match_levels(names(x)[i], levels.i, cov.i)
      Vphy <- ape::vcv(cov.i)
      if (!pglmm_is_pd(Vphy)) {
        phyr_abort(pglmm_cov_problem(Vphy, paste0("the phylogeny of variable ", names(x)[i],
                                                  " in cov_ranef"), tree = TRUE))
      }
      Vphy <- pglmm_standardize_matrix(Vphy, standardize)
      Vphy <- Vphy[levels.i, levels.i] # same order as species levels
    }

    if (inherits(cov.i, c("matrix", "Matrix"))) {
      # already a cov matrix
      pglmm_match_levels(names(x)[i], levels.i, cov.i)
      # keep the levels in the data only, in the same order as the levels
      # (also when the matrix has the same names but in a different order)
      if (is.null(colnames(cov.i)) || !identical(rownames(cov.i), colnames(cov.i))) {
        phyr_abort(paste0("The row and column names of the matrix of variable ", names(x)[i],
                          " must be the same and in the same order"))
      }
      cov.i <- cov.i[levels.i, levels.i, drop = FALSE]
      # (chol() uses only the upper triangle, so a matrix that is not
      # symmetric could pass the test of positive definiteness)
      if (!pglmm_is_symmetric(cov.i) || !pglmm_is_pd(cov.i)) {
        phyr_abort(pglmm_cov_problem(cov.i, paste0("variable ", names(x)[i], " in cov_ranef")))
      }
      # standardized as documented (no warning); "det": only if its
      # determinant is not already one
      if (standardize != "det" || abs(determinant(cov.i)$modulus[1]) > 1e-4) {
        cov.i <- pglmm_standardize_matrix(cov.i, standardize)
      }
      Vphy <- cov.i
    }
    x2[[i]] <<- cov.i # update the phylo or cov matrix
    Vphy
  })
  names(out_list) <- names(x)
  list(updated_orgi_list = x2, cleaned_list = out_list)
}

# ---- Random terms of the formula ----
#
# Random terms with more than two grouping variables, as lme4 allows them: e.g.
# (1 | a/b/c), which is (1 | a) + (1 | b:a) + (1 | c:b:a), or (1 | sp__:b:a).
# Nested terms have two grouping variables (sp@site), so the grouping
# variables without a phylogeny of these terms are combined into one, the
# column of their interaction, named as them with dots (c.b.a for c:b:a, as
# lme4 names the term c:b:a), whose levels are those of the combinations
# ("1:2:1"): the term is that of lme4 (one level per combination,
# independent), and pglmm_parse_re() writes it with this column (1 | c.b.a).
# Returns list(data, cols): data with the new columns, and cols, the grouping
# variables of each new column (stored in the fit, to make them for newdata;
# see pglmm_add_group_cols_newdata()).
pglmm_add_group_cols <- function(formula, data) {
  out <- list(data = data, cols = NULL)
  if (is.null(data) || !inherits(formula, "formula")) return(out)
  bars <- reformulas::findbars(formula)
  parts <- lapply(bars, function(b) strsplit(gsub(" ", "", deparse1(b[[3]])), "[:@]")[[1]])
  big <- which(lengths(parts) > 2)
  if (!length(big)) return(out)
  cols <- list()
  for (k in big) {
    groups <- parts[[k]]
    phy <- grepl("__$", groups)
    if (sum(phy) > 1) {
      phyr_abort("Random terms with a phylogeny (or covariance matrix) for two grouping variables have ",
                 "no other grouping variables: ", deparse1(bars[[k]]), ".")
    }
    groups.nonphy <- groups[!phy]
    miss <- setdiff(groups.nonphy, names(data))
    if (length(miss)) {
      phyr_abort("The grouping variable", if (length(miss) > 1) "s", " ", paste(miss, collapse = " and "),
                 " of the random term (", deparse1(bars[[k]]), ")", if (length(miss) > 1) " are" else " is",
                 " not in the data.")
    }
    nm <- paste(groups.nonphy, collapse = ".")
    v <- pglmm_group_interaction(data, groups.nonphy)
    if (nm %in% names(data) && !identical(as.character(data[[nm]]), v)) {
      phyr_abort("The data have a column ", nm, ", the name of the interaction of the grouping variables ",
                 paste(groups.nonphy, collapse = ", "), " of (", deparse1(bars[[k]]), "): rename it.")
    }
    data[[nm]] <- v
    cols[[nm]] <- groups.nonphy
  }
  list(data = data, cols = cols)
}

# The formula f of a fit (in the standard form of pglmm_parse_re()) with the
# columns of interactions of grouping variables (cols, of
# pglmm_add_group_cols()) written as these interactions, e.g. (1 | c:b:a) for
# (1 | c.b.a), as lme4 names the term: the formula of formula(), which update()
# and refits fit to data without these columns
pglmm_group_cols_formula <- function(f, cols) {
  if (!length(cols)) return(f)
  fix <- function(e) {
    if (!is.call(e)) return(e)
    if (identical(e[[1]], as.name("|"))) {
      groups <- strsplit(gsub(" ", "", deparse1(e[[3]])), "@", fixed = TRUE)[[1]]
      if (any(groups %in% names(cols))) {
        groups <- unlist(lapply(groups, function(g) if (g %in% names(cols)) cols[[g]] else g))
        e[[3]] <- str2lang(paste(groups, collapse = ":"))
      }
      return(e)
    }
    for (i in seq_along(e)[-1]) e[[i]] <- fix(e[[i]])
    e
  }
  f.env <- environment(f)
  f[[length(f)]] <- fix(f[[length(f)]])
  environment(f) <- f.env
  f
}

# The interaction of the grouping variables vars of data, as a character
# vector ("1:2:1"; NA if one of them is NA)
pglmm_group_interaction <- function(data, vars) {
  v <- do.call(paste, c(lapply(vars, function(z) as.character(data[[z]])), sep = ":"))
  v[Reduce(`|`, lapply(vars, function(z) is.na(data[[z]])))] <- NA
  v
}

# The columns of the interactions of grouping variables of the fit object
# (pglmm_add_group_cols()) for newdata, when it has these variables
pglmm_add_group_cols_newdata <- function(object, newdata) {
  for (nm in names(object$group.cols)) {
    vars <- object$group.cols[[nm]]
    if (nm %nin% names(newdata) && all(vars %in% names(newdata))) {
      newdata[[nm]] <- pglmm_group_interaction(newdata, vars)
    }
  }
  newdata
}

# pglmm_parse_re() is the only function that reads the random terms of the
# formula: pglmm(), pglmm_compare(), prep_dat_pglmm(), the sparse and Laplace
# code (pglmm_sparse_terms(), pglmm_glmm_data()) and the Bayesian code all use
# its output. It checks the terms (with the same rules and messages for all
# code paths), writes them in a standard form, and returns:
# - formula: the formula with the terms in their standard form;
# - specs: one element per random term of the formula (after the changes
#   below), with lhs ("1" or the covariate of a slope), group (the grouping
#   variables, without "__"), phy (whether each grouping variable has a
#   phylogeny or covariance matrix, i.e. ends with "__"), nested (two grouping
#   variables, e.g. sp@site), grp (e.g. "sp__@site") and name ("1|sp__@site");
# - terms: the terms of the model in the order of the formula, as fitted by
#   all code paths: a non-nested phylogenetic term such as 1|sp__ gives two
#   terms, 1|sp (phy = FALSE) and 1|sp__ (phy = TRUE), unless phylo_only = TRUE
#   (pglmm_compare(): the phylogenetic term only, with phylo_only = TRUE);
# - vars: the variables of the random terms (grouping variables and covariates
#   of slopes).
# Changes to the formula:
# - (0 + x | sp) is written (x | sp) (a slope without intercept in phyr);
# - interactions of grouping factors (lme4), e.g. 1|sp:site (also from
#   1|site/sp), are written as nested terms, 1|sp@site; those of more than two
#   (1|c:b:a, from 1|a/b/c) with the column of the interaction of the factors
#   without a phylogeny (1|c.b.a), when data has it (pglmm_add_group_cols());
# - a term that a phylogenetic term already includes as its non-phylogenetic
#   partner (1|sp with 1|sp__) is dropped, with a message (fitting it twice
#   gives two variances that cannot be told apart), and so is the same term
#   twice.
# The checks: grouping variables and covariates of slopes are columns of data,
# covariates are numeric, nested terms have two grouping variables, and terms
# have one covariate (no x1 + x2 | g). Parsing a formula already in its
# standard form gives the same formula (no messages).
pglmm_parse_re <- function(formula, data, phylo_only = FALSE) {
  bars <- unique(reformulas::findbars(formula))
  if (!length(bars)) {
    return(list(formula = formula, specs = list(), terms = list(), vars = character(0)))
  }
  rewritten <- FALSE
  specs <- vector("list", length(bars))
  for (k in seq_along(bars)) {
    x2 <- as.character(bars[[k]])
    # slopes without an intercept as in lme4 (0 + x, x + 0, -1 + x, x - 1)
    # are x, as the slopes of pglmm() have no intercept
    lhs <- gsub("^(0 ?[+]|-1 ?[+]) ?| ?([+] ?0|- ?1)$", "", x2[2])
    grp <- x2[3]
    term <- paste0("(", x2[2], " | ", grp, ")")
    bad <- grep("`", c(lhs, strsplit(grp, " ?[@:] ?")[[1]]), value = TRUE, fixed = TRUE)
    if (length(bad)) {
      phyr_abort("The grouping variables and covariates of random terms need syntactic names (letters, ",
                 "digits, dots and underscores), unlike ", bad[1], " in ", term, ": rename the column ",
                 "(e.g. names(data) <- make.names(names(data))).")
    }
    if (grepl("+", lhs, fixed = TRUE)) {
      phyr_abort("Random terms with several covariates, such as ", term, ", are not allowed yet. ",
                 "Split them into terms with one covariate each (e.g. (1 | sp) + (x | sp), or ",
                 "(x || sp)); the terms are independent.")
    }
    if (lhs != x2[2]) {
      bars[[k]][[2]] <- str2lang(lhs)
      rewritten <- TRUE
    }
    if (grepl(":", grp, fixed = TRUE)) {
      # the interaction of two grouping factors (lme4), e.g. 1|sp:site, also
      # from 1|site/sp, is the nested term 1|sp@site: one level per
      # combination, independent
      grp <- gsub(" ?: ?", "@", grp)
      bars[[k]][[3]] <- str2lang(grp)
      rewritten <- TRUE
    }
    groups <- strsplit(grp, "@", fixed = TRUE)[[1]]
    # (more than two grouping variables, e.g. from 1|a/b/c: those without a
    # phylogeny are their interaction, the column of pglmm_add_group_cols())
    groups.nonphy <- groups[!grepl("__$", groups)]
    if (length(groups) > 2 && sum(!grepl("__$", groups)) < length(groups) - 1) groups.nonphy <- character(0)
    if (length(groups) > 2 && length(groups.nonphy) > 1 && paste(groups.nonphy, collapse = ".") %in% names(data)) {
      groups <- c(groups[grepl("__$", groups)], paste(groups.nonphy, collapse = "."))
      grp <- paste(groups, collapse = "@")
      bars[[k]][[3]] <- str2lang(grp)
      rewritten <- TRUE
    }
    if (length(groups) > 2) {
      phyr_abort("Nested terms have two grouping variables (e.g. 1 | sp@site), not ", length(groups),
                 " as in ", term, ".")
    }
    g <- sub("__$", "", groups)
    miss <- setdiff(g, names(data))
    if (length(miss)) {
      phyr_abort("The grouping variable", if (length(miss) > 1) "s", " ", paste(miss, collapse = " and "),
                 " of the random term ", term, if (length(miss) > 1) " are" else " is",
                 " not in the data.")
    }
    if (lhs %in% c("0", "-1")) {
      phyr_abort("Random terms without an intercept, such as ", term, ", are not supported: use ",
                 "(1 | g) for a random intercept, or (x | g) for a random slope of x (without the ",
                 "intercept).")
    }
    if (lhs != "1") {
      if (lhs %nin% names(data)) {
        phyr_abort("The covariate ", lhs, " of the random slope ", term, " must be a column of data",
                   if (make.names(lhs) != lhs) " (e.g. compute it as a new column first)", ".")
      }
      v <- data[[lhs]]
      if (!is.numeric(v) && !is.logical(v)) {
        phyr_abort("The covariate ", lhs, " of the random slope ", term, " is not numeric (class ",
                   class(v)[1], "). Random slopes need numeric covariates; for a factor, use numeric ",
                   "(0/1) columns for its levels, each in its own random term.")
      }
    }
    specs[[k]] <- list(lhs = lhs, group = g, phy = grepl("__$", groups), nested = length(groups) == 2,
                       grp = grp, name = paste0(lhs, "|", grp))
  }
  nm <- vapply(specs, `[[`, "", "name")
  partners <- unlist(lapply(specs, function(s) {
    if (!s$nested && s$phy && !phylo_only) paste0(s$lhs, "|", s$group)
  }))
  dup <- nm %in% partners
  if (any(dup)) {
    phyr_inform("The random term", if (sum(dup) > 1) "s", " ",
                paste0("(", sub("|", " | ", nm[dup], fixed = TRUE), ")", collapse = " and "),
                " ", if (sum(dup) > 1) "are" else "is", " dropped: ",
                "a phylogenetic term such as (1 | sp__) already includes its non-phylogenetic ",
                "term (1 | sp).")
  }
  # the same term twice (e.g. 1|sp:site and 1|sp@site): kept once
  dup <- dup | duplicated(nm)
  if (any(dup) || rewritten) {
    rhs <- pglmm_nobars(formula)
    rhs <- rhs[[length(rhs)]]
    for (b in bars[!dup]) rhs <- call("+", rhs, call("(", b))
    formula[[length(formula)]] <- rhs
  }
  specs <- specs[!dup]

  # the terms of the model
  terms <- list()
  for (s in specs) {
    if (!s$nested && s$phy) {
      if (!phylo_only) {
        terms[[length(terms) + 1]] <- c(s[c("lhs", "group")], list(
          phy = FALSE, nested = FALSE, phylo_only = FALSE, name = paste0(s$lhs, "|", s$group)))
      }
      terms[[length(terms) + 1]] <- c(s[c("lhs", "group", "phy", "nested", "name")],
                                      list(phylo_only = phylo_only))
    } else {
      terms[[length(terms) + 1]] <- c(s[c("lhs", "group", "phy", "nested", "name")],
                                      list(phylo_only = FALSE))
    }
  }
  vars <- unique(unlist(lapply(specs, function(s) c(s$group, if (s$lhs != "1") s$lhs))))
  list(formula = formula, specs = specs, terms = terms, vars = vars)
}

# Rows of data without missing values in the response, the fixed effects
# (offsets included), the variables of the random terms (vars) and the prior
# weights (if any), and with prior weights other than 0 (rows with weights of
# 0 are not used, as lm() and glm() fit them, and as lme4 and glmmTMB, whose
# fits do not depend on them; see pglmm_zero_weight_rows())
pglmm_complete_rows <- function(formula, data, vars) {
  vars <- c(vars, intersect(c(".pglmm_weights", ".pglmm_samp_var"), names(data)))
  mframe <- tryCatch(model.frame(pglmm_nobars(formula), data, na.action = NULL),
                 error = function(e) NULL)
  ok <- stats::complete.cases(data[, intersect(vars, names(data)), drop = FALSE])
  if (!is.null(mframe)) ok <- ok & stats::complete.cases(mframe)
  ok & !pglmm_zero_weight_rows(data) & !pglmm_zero_trial_rows(formula, data)
}

# The rows of data with prior weights of 0
pglmm_zero_weight_rows <- function(data) {
  if (is.null(data) || ".pglmm_weights" %nin% names(data)) return(rep(FALSE, NROW(data)))
  data$.pglmm_weights %in% 0
}

# The rows of data with binomial responses of zero trials, cbind(0, 0): they
# add nothing to the likelihood, and are not used, as rows with weights of 0
# (the working response of PQL is 0 / 0 there: the fits failed with
# "Estimation of B failed")
pglmm_zero_trial_rows <- function(formula, data) {
  none <- rep(FALSE, NROW(data))
  if (is.null(data) || !inherits(formula, "formula") || length(formula) < 3) return(none)
  y <- tryCatch(eval(formula[[2]], data, environment(formula)), error = function(e) NULL)
  if (!is.matrix(y) || !is.numeric(y) || ncol(y) != 2 || nrow(y) != NROW(data)) return(none)
  y[, 1] %in% 0 & y[, 2] %in% 0
}

# A message for the rows of data that are not used (ok = FALSE: missing
# values), with the variables of the model that have missing values in these
# rows; `extra` is added to the message. With na.action = "fail" (na.fail),
# an error.
pglmm_na_message <- function(ok, formula, data, vars = character(0), extra = NULL, na.action = "omit") {
  if (all(ok)) return(invisible(NULL))
  # (rows with weights of 0: a message of their own, and not an error with
  # na.fail)
  zero.w <- !ok & pglmm_zero_weight_rows(data)
  if (any(zero.w) && any(ok)) {
    phyr_inform(sum(zero.w), " row", if (sum(zero.w) > 1) "s", " of the data with weights of 0 ",
                if (sum(zero.w) > 1) "were" else "was", " not used", extra, ".",
                class = "phyr_message_rows_dropped")
  }
  # (and rows of binomial responses with zero trials)
  zero.trials <- !ok & !zero.w & pglmm_zero_trial_rows(formula, data)
  if (any(zero.trials) && any(ok)) {
    phyr_inform(sum(zero.trials), " row", if (sum(zero.trials) > 1) "s", " of the data with zero trials (cbind(0, 0)) ",
                if (sum(zero.trials) > 1) "were" else "was", " not used", extra, ".",
                class = "phyr_message_rows_dropped")
  }
  # (no complete row: an error here, rather than that of a later check, e.g.
  # of a grouping variable with a single level)
  none <- !any(ok)
  ok <- ok | zero.w | zero.trials
  if (all(ok) && !none) return(invisible(NULL))
  n <- if (none) length(ok) else sum(!ok)
  v <- intersect(unique(c(all.vars(pglmm_nobars(formula)), vars, ".pglmm_weights",
                          ".pglmm_samp_var")),
                 names(data))
  v <- v[vapply(v, function(z) anyNA(data[[z]][!ok | none]), TRUE)]
  v[v == ".pglmm_weights"] <- "weights"
  v[v == ".pglmm_samp_var"] <- "samp_var"
  if (none) {
    phyr_abort("None of the ", n, " rows of the data has values of all the variables of the model",
               if (length(v)) paste0(" (missing values in ", paste(v, collapse = ", "), ")"),
               if (any(zero.w)) " and a weight other than 0", if (any(zero.trials)) " and at least one trial", ".")
  }
  if (identical(na.action, "fail")) {
    phyr_abort("na.action = na.fail: ", n, " row", if (n > 1) "s", " of the data ha", if (n > 1) "ve" else "s",
               " missing values", if (length(v)) paste0(" (in ", paste(v, collapse = ", "), ")"), ".")
  }
  phyr_inform(n, " row", if (n > 1) "s", " of the data with missing values",
              if (length(v)) paste0(" (in ", paste(v, collapse = ", "), ")"),
              if (n > 1) " were" else " was", " not used", extra, ".",
              class = "phyr_message_rows_dropped")
}

# The phylogenetic variables of the terms of pglmm_parse_re() (those with a
# phylogeny or covariance matrix in cov_ranef)
pglmm_re_phy_vars <- function(terms) {
  unique(unlist(lapply(terms, function(t) t$group[t$phy])))
}

# repulsion of each term of pglmm_parse_re(): one value for each phylogenetic
# variable of nested terms, in the order of the formula. A single value
# applies to the phylogenies of species only, i.e. the first variable of
# nested terms (e.g. sp in 1|sp__@site__); phylogenies of the second variable
# (sites) are not inverted. As in Ives & Helmus (2011, Appendix A), repulsion
# comes from competition among related species. Returns the terms, with
# `repulsion` (one logical per grouping variable) for nested terms.
pglmm_re_repulsion <- function(terms, repulsion) {
  nested <- which(vapply(terms, function(t) t$nested, TRUE))
  n.rep <- sum(vapply(terms[nested], function(t) sum(t$phy), 1L))
  if (length(repulsion) == 1) {
    repulsion <- unlist(lapply(terms[nested], function(t) (repulsion & c(TRUE, FALSE))[t$phy]))
  }
  if (length(repulsion) != n.rep) {
    labs <- unlist(lapply(terms[nested], function(t) {
      label <- paste0(t$lhs, "|", paste0(t$group, ifelse(t$phy, "__", ""), collapse = "@"))
      if (sum(t$phy)) paste0(t$group[t$phy], "__ of ", label)
    }))
    phyr_abort("repulsion should have one value, or one value per phylogenetic variable of the nested ",
               "terms (", n.rep, if (n.rep) paste0(": ", paste(labs, collapse = ", ")), "); it has ",
               length(repulsion), ".")
  }
  i <- 0
  for (k in nested) {
    phy <- terms[[k]]$phy
    repul <- c(FALSE, FALSE)
    repul[phy] <- as.logical(repulsion[i + seq_len(sum(phy))])
    i <- i + sum(phy)
    terms[[k]]$repulsion <- repul
  }
  terms
}

# Whether binomial data have numbers of trials larger than one:
# cbind(successes, failures), or proportions with prior weights (the numbers
# of trials, see pglmm_glmm_data()); not when all are 1 (binary data given as
# cbind(y, 1 - y) or with weights of 1), which get no 1|obs. Nor do binary
# responses (0/1, logical or factor) with prior weights: the weights are then
# case weights (as in glm() and lme4), not numbers of trials, and the
# variance of 1|obs cannot be estimated with all-or-nothing outcomes (the fit
# gave absurd variances).
pglmm_has_trials <- function(resp, data) {
  w <- pglmm_prior_weights(data)
  # (a response of two columns, cbind(successes, failures); a vector can be
  # a one-dimensional array, e.g. from array(), whose ncol() is NA)
  if (is.matrix(resp) && ncol(resp) == 2) {
    n <- rowSums(resp)
    return(any(!is.na(n) & n != 1))
  }
  if (is.null(w) || !any(!is.na(w) & w != 1)) return(FALSE)
  if (is.logical(resp) || is.factor(resp)) return(FALSE)
  if (is.numeric(resp)) {
    y <- as.vector(resp)
    return(any(!is.na(y) & y > 0 & y < 1))
  }
  TRUE
}

# Whether a term has one level per observation, i.e. each combination of its
# variables (one, or two for nested terms) appears once
pglmm_one_obs_per_cell <- function(data, g) {
  # (one number per combination of levels: much faster than duplicated rows of
  # a data frame)
  cell <- 0
  for (v in g) {
    level <- match(data[[v]], unique(data[[v]]))
    cell <- cell * max(1L, level) + level - 1
  }
  !anyDuplicated(cell)
}

# Whether the random term t (of terms, from pglmm_parse_re()) is an
# observation-level term: an intercept without phylogeny with one level per
# observation, nested (1|sp@site) or not (1|id, as in lme4). Not the term
# 1|sp added with 1|sp__ (one observation per species: see
# pglmm_compare_hint()).
pglmm_is_obs_term <- function(t, terms, data) {
  if (any(t$phy) || t$lhs != "1") return(FALSE)
  if (!t$nested) {
    phy.groups <- unlist(lapply(terms, function(u) if (!u$nested && any(u$phy)) u$group))
    if (t$group %in% phy.groups) return(FALSE)
  }
  pglmm_one_obs_per_cell(data, t$group)
}

# Whether the model has the observation-level term 1|obs (terms of
# pglmm_parse_re()): poisson models and binomial models with more than one
# trial (cbind(successes, failures)), with add.obs.re = TRUE, unless a nested
# intercept without phylogeny (e.g. 1|sp@site) already has one level per
# observation. Shows the messages of earlier versions.
pglmm_re_obs <- function(terms, data, formula, family, add.obs.re = TRUE) {
  resp <- tryCatch(model.response(model.frame(pglmm_nobars(formula), data, na.action = NULL)),
                   error = function(e) NULL)
  trials <- pglmm_has_trials(resp, data)
  if (!(family == "poisson" || (family == "binomial" && trials))) return(FALSE)
  obs.term <- any(vapply(terms, pglmm_is_obs_term, TRUE, terms = terms, data = data))
  if (obs.term) {
    if (add.obs.re) {
      phyr_inform("It seems that you specified an observation-level random term already, e.g. ",
                  "(1|sp@site); we will set 'add.obs.re' to FALSE.",
                  class = "phyr_message_obs_term")
    }
    return(FALSE)
  }
  if (add.obs.re && "1|obs" %in% vapply(terms, `[[`, "", "name")) {
    phyr_abort("The random term 1|obs has the name of the observation-level term that pglmm() adds for ",
               "poisson and binomial data: rename the variable obs.")
  }
  if (add.obs.re) {
    phyr_inform("We add an observation-level random term '1|obs' for poisson and binomial data.",
    class = "phyr_message_obs_term")
  } else {
    phyr_inform("For poisson and binomial data, it would be a good idea to add an observation-level random term (add.obs.re = TRUE).",
    class = "phyr_message_obs_term")
  }
  add.obs.re
}

# Stop if the suggested packages pkgs (needed by the function fun) are not
# installed
pglmm_need_pkgs <- function(pkgs, fun) {
  miss <- pkgs[!vapply(pkgs, requireNamespace, TRUE, quietly = TRUE)]
  if (length(miss)) {
    phyr_abort(fun, "() needs the package", if (length(miss) > 1) "s", " ",
               paste(miss, collapse = ", "), ". Install ", if (length(miss) > 1) "them" else "it",
               " with install.packages(", paste0("c(", paste0('"', miss, '"', collapse = ", "), ")"),
               ").")
  }
  invisible(TRUE)
}

# The value of an argument of pglmm() on the rows of the data (weights,
# offset, samp_var): expr evaluated in data, then in env (the environment of
# the formula); if that fails, e.g. through a wrapper function, value() forces
# the argument where it was given. A single string is the name of a column of
# data. Returns list(v, col), with col the name of the column given as a
# string (NULL otherwise).
pglmm_eval_row_arg <- function(expr, data, env, value, what) {
  v <- tryCatch(eval(expr, data, env), error = function(e) value())
  col <- NULL
  if (is.character(v) && length(v) == 1 && nrow(data) != 1) {
    if (v %nin% names(data)) phyr_abort("column \"", v, "\" (", what, ") not found in data.")
    col <- v
    v <- data[[v]]
  }
  list(v = v, col = col)
}

# The prior weights of pglmm() and pglmm_compare(): evaluated as lm() and
# glm() do (a column of data, given by name, or a vector, with one value per
# row of data: wexpr is evaluated in data, then in env, the environment of the
# formula; if that fails, e.g. through a wrapper function, value() forces the
# argument where it was given), and kept in data as the column .pglmm_weights,
# so that the code paths that drop the rows with missing values keep them
# aligned; see pglmm_prior_weights().
pglmm_add_weights <- function(data, wexpr, env, value) {
  if (is.null(wexpr)) return(data)
  if (is.null(data)) phyr_abort("weights need data.")
  w <- pglmm_eval_row_arg(wexpr, data, env, value, "weights")$v
  if (is.null(w)) return(data)
  if (!is.numeric(w) || length(w) != nrow(data)) {
    phyr_abort("weights should be numeric, with one value per row of data.")
  }
  # (rows with weights of 0 are not used in the fit, as rows with missing
  # values: see pglmm_complete_rows())
  if (any(!is.na(w) & (!is.finite(w) | w < 0))) {
    phyr_abort("weights should be zero or positive.")
  }
  data$.pglmm_weights <- as.numeric(w)
  data
}

# The offset argument of pglmm() and pglmm_compare() (as lm(), glm() and lme4):
# added to the formula as an offset() term, so that all the code paths (and
# predict(newdata), refits and update()) use it as offset() terms of the
# formula. An expression of columns of data (offset = log(area)) is added as
# it is (offset(log(area))); a column given by name ("off") as that column;
# other values (a vector with one value per row of data, or a single value),
# evaluated as the weights, are kept in data as the column .pglmm_offset
# (offset(.pglmm_offset)), so that they stay aligned with the rows of data
# when rows are dropped. The term is not added again when the formula has it
# (refits of the formula of the fit). Returns list(formula, data).
pglmm_add_offset <- function(formula, data, expr, env, value) {
  out <- list(formula = formula, data = data)
  if (is.null(expr)) return(out)
  if (is.null(data)) phyr_abort("offset needs data.")
  vars <- all.vars(expr)
  if (!is.character(expr) && length(vars) && all(vars %in% names(data))) {
    term <- expr
    v <- eval(expr, data, env)
  } else {
    arg.value <- pglmm_eval_row_arg(expr, data, env, value, "offset")
    v <- arg.value$v
    if (is.null(v)) return(out)
    term <- if (is.null(arg.value$col)) quote(.pglmm_offset) else as.name(arg.value$col)
  }
  if (!is.numeric(v) || !length(v) %in% c(1, nrow(data))) {
    phyr_abort("offset should be numeric, with one value per row of data.")
  }
  if (identical(term, quote(.pglmm_offset))) data$.pglmm_offset <- rep_len(as.numeric(v), nrow(data))
  has <- function(e) {
    if (!is.call(e)) return(FALSE)
    if (identical(e[[1]], as.name("offset")) && length(e) == 2 && identical(e[[2]], term)) return(TRUE)
    any(vapply(as.list(e)[-1], has, TRUE))
  }
  if (!has(formula[[length(formula)]])) {
    f.env <- environment(formula)
    formula[[length(formula)]] <- call("+", formula[[length(formula)]], call("offset", term))
    environment(formula) <- f.env
  }
  list(formula = formula, data = data)
}

# the environment of a formula (as model.frame()), or env
pglmm_formula_env <- function(formula, env) {
  f.env <- if (inherits(formula, "formula")) environment(formula)
  if (is.null(f.env)) env else f.env
}

# The prior weights of the rows of data (after rows were dropped), or NULL
pglmm_prior_weights <- function(data) {
  if (is.null(data) || ".pglmm_weights" %nin% names(data)) NULL else data$.pglmm_weights
}

# The arguments tree and tree_site of pglmm() and pglmm_plot_ranef(),
# deprecated since 2019 and defunct since phyr 1.9.0: the phylogenies go in
# cov_ranef
pglmm_defunct_tree <- function(tree, tree_site) {
  if (is.null(tree) && is.null(tree_site)) return(invisible(NULL))
  phyr_abort("the arguments `tree` and `tree_site` were removed in phyr 1.9.0; give the phylogenies ",
             "in `cov_ranef` instead, e.g. `cov_ranef = list(sp = tree, site = tree_site)`.")
}

# Errors for the phylogenies and covariance matrices of cov_ranef ----

# Levels of the grouping variable g that are not in the phylogeny (or
# covariance matrix) of cov_ranef: which ones, and a hint when they differ from
# the tip labels only in spaces vs underscores or capitalization
pglmm_stop_missing_levels <- function(g, lev, labels, what = "phylogeny") {
  if (is.null(labels)) {
    phyr_abort("The ", what, " cov_ranef$", g, " has no row and column names: name them by the ",
               "levels of ", g, " (rownames(V) <- colnames(V) <- the levels).")
  }
  miss <- setdiff(lev, labels)
  is_num <- function(v) length(v) && !anyNA(suppressWarnings(as.numeric(v)))
  num.hint <- if (is_num(miss) && !is_num(labels)) {
    paste0("\nThe levels of ", g, " are numbers, and the ", what, " has names such as \"",
           labels[1], "\": give the names in the data.")
  }
  phyr_abort(length(miss), " of the ", length(lev), " levels of ", g, if (length(miss) > 1) " are" else " is",
             " not in the ", what, " of cov_ranef$", g, ": ", ps_some(miss), if (length(miss) <= 5) ".",
             ps_label_hint(miss, labels), num.hint,
             "\nDrop these rows from the data, or give a ", what, " that has them.")
}

# The levels lev of the grouping variable g matched with its phylogeny or
# covariance matrix x in cov_ranef (the same check for all the code paths): an
# error for the levels that are not in x; the tips of a phylogeny without
# data are dropped, with a warning. Returns x.
pglmm_match_levels <- function(g, lev, x) {
  phylo <- inherits(x, "phylo")
  labels <- if (phylo) x$tip.label else rownames(x)
  if (length(setdiff(lev, labels))) {
    pglmm_stop_missing_levels(g, lev, labels, if (phylo) "phylogeny" else "covariance matrix")
  }
  if (phylo && length(setdiff(labels, lev))) {
    phyr_warn("Drop species from the phylogeny that are not in the variable ", g,
              class = "phyr_warning_species_dropped")
    x <- ape::keep.tip(x, lev)
  }
  x
}

# The formula without its random terms, y ~ 1 for y ~ (1|g). For a response
# that is a call (log(y) ~ (1|g), cbind(k, n - k) ~ (1|g)),
# reformulas::nobars() returns the call instead of a formula
pglmm_nobars <- function(formula) {
  out <- reformulas::nobars(formula)
  if (inherits(out, "formula") || !inherits(formula, "formula") || length(formula) != 3) return(out)
  formula[[3]] <- 1
  formula
}

# A phylogenetic term (e.g. 1|sp__) without its phylogeny in cov_ranef
pglmm_stop_no_cov <- function(g, cov_ranef) {
  nm <- names(cov_ranef)
  phyr_abort("The phylogenetic term(s) of ", g, " (", g, "__) need a phylogeny or a covariance ",
             "matrix named ", g, " in cov_ranef, e.g. cov_ranef = list(", g, " = tree); ",
             if (length(nm)) paste0("cov_ranef has ", paste(nm, collapse = ", "), ".") else "cov_ranef is empty.")
}

# Checks of the arguments of pglmm() before fitting ----

# cov_ranef: a named list of phylogenies (class phylo) and covariance matrices
# (matrix or Matrix; data frames of numbers are taken as matrices). Other
# objects gave errors such as "object 'Vphy' not found", and a phylogeny not
# in a list one naming its components (edge, tip.label, ...). Returns
# cov_ranef.
pglmm_check_cov_ranef <- function(cov_ranef) {
  if (is.null(cov_ranef)) return(NULL)
  example <- "e.g. cov_ranef = list(sp = tree, site = Vsite), named by the grouping variables"
  if (inherits(cov_ranef, c("phylo", "multiPhylo", "matrix", "Matrix", "dist", "data.frame")) ||
      !is.list(cov_ranef)) {
    phyr_abort("cov_ranef should be a list of phylogenies or covariance matrices, ", example, ".")
  }
  if (!length(cov_ranef)) return(NULL)
  nm <- names(cov_ranef)
  if (is.null(nm) || any(is.na(nm) | !nzchar(nm))) {
    phyr_abort("The elements of cov_ranef should have names, ", example, ".")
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
      max.abs <- as.matrix(x)
      if (is.null(colnames(max.abs)) || is.null(rownames(max.abs)) || identical(rownames(max.abs), as.character(seq_len(nrow(max.abs))))) {
        rownames(max.abs) <- colnames(max.abs)
      }
      pglmm_check_dup_labels(max.abs, g)
      cov_ranef[[g]] <- max.abs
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
  for (t in terms) {
    g <- t$group
    key <- unique(do.call(paste, c(lapply(g, function(v) as.character(data[[v]])), sep = ":")))
    if (length(key) < 2) {
      phyr_abort("The grouping variable", if (length(g) > 1) "s", " of the random term ", t$name,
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
  binary <- family == "binomial" && !pglmm_has_trials(resp, data)
  spec <- pglmm_family_spec(family)
  disp <- if (!is.null(spec$disp)) {
    label <- spec$disp$name[spec$disp$name != "zi"]
    if (length(label)) label
  }
  why <- if (family == "gaussian") {
    "its variance is confounded with the residual variance, so it cannot be estimated"
  } else if (binary) {
    "its variance cannot be estimated with binary (0/1) data"
  } else if (!is.null(disp)) {
    paste0("it overlaps the dispersion parameter (", disp[1], ") of the ", family,
           " family, so that the two are hard to separate")
  }
  if (is.null(why)) return(invisible(character(0)))
  drop <- family == "gaussian" || binary
  if (drop && stop.all && length(terms) &&
      all(vapply(terms, pglmm_is_obs_term, TRUE, terms = terms, data = data))) {
    nm <- vapply(terms, `[[`, "", "name")
    phyr_abort("The random term", if (length(nm) > 1) "s", " ", paste(nm, collapse = ", "),
               if (length(nm) > 1) " have" else " has", " one level per observation: ",
               if (length(nm) > 1) "they are observation-level terms" else "it is an observation-level term",
               ", and ", why, ". Without ", if (length(nm) > 1) "them" else "it", ", the model has no ",
               "random terms: use lm() or glm() for models with fixed effects only.")
  }
  out <- character(0)
  for (t in terms) {
    if (pglmm_is_obs_term(t, terms, data)) {
      phyr_warn("The random term ", t$name, " has one level per observation (one observation for each ",
                if (length(t$group) > 1) paste0("combination of ", paste(t$group, collapse = " and "))
                else paste0("level of ", t$group), "): it is an observation-level ",
                "term, and ", why, ". ",
                if (drop) "It is dropped from the model (with bayes = FALSE)." else "Consider removing it",
                if (!drop) " (with several observations for some combinations, it is not an observation-level term).")
      if (drop) out <- c(out, t$name)
    }
  }
  invisible(out)
}

# The formula without the random terms named drop (as the names of the terms
# of pglmm_parse_re(), e.g. "1|sp@site")
pglmm_drop_terms <- function(formula, drop) {
  bars <- reformulas::findbars(formula)
  nm <- vapply(bars, function(b) paste0(deparse1(b[[2]]), "|", deparse1(b[[3]])), "")
  nm <- gsub(" ", "", nm)
  keep <- bars[!nm %in% gsub(" ", "", drop)]
  fixed <- pglmm_nobars(formula)
  rhs <- c(deparse1(fixed[[length(fixed)]]), vapply(keep, function(b) paste0("(", deparse1(b), ")"), ""))
  f <- stats::as.formula(paste(deparse1(fixed[[2]]), "~", paste(rhs, collapse = " + ")))
  environment(f) <- environment(formula)
  f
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
  # (factor and logical responses are those of binomial models, as glm())
  if ((is.factor(y) || is.logical(y)) && !is.null(family) &&
      !family %in% c("binomial", "betabinomial", "zeroinflated.binomial")) {
    phyr_abort("The response is a ", if (is.factor(y)) "factor" else "logical", "; family = \"", family,
               "\" needs numbers (factor and logical responses are for binomial models).")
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
  qr.X <- qr(X %*% pglmm_x_cond(X)$A)
  if (qr.X$rank < ncol(X)) {
    alias <- colnames(X)[qr.X$pivot[(qr.X$rank + 1):ncol(X)]]
    phyr_abort("The fixed effects are not identifiable: ",
               paste0("\"", alias, "\"", collapse = ", "),
               if (length(alias) > 1) " are linear combinations" else " is a linear combination",
               " of the other columns of the design matrix (e.g. a predictor that is a multiple of ",
               "another, or an interaction of factors with a combination without observations); drop ",
               if (length(alias) > 1) "them" else "it", " from the formula.")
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
  if (!is.null(family) && family %in% c("gaussian", "Gamma", "gamma", "beta") && is.numeric(y) &&
      length(y) > 1 && all(is.finite(y)) &&
      diff(range(y)) == 0 && !(".pglmm_samp_var" %in% names(data))) {
    phyr_abort("The response is ", format(y[1]), " for all observations, so the model cannot be fitted.")
  }
  # (one warning, instead of one of dpois() for each observation; not when the
  # fit stops on the response anyway: negative or infinite values, or bayes =
  # TRUE, which needs counts)
  if (identical(family, "poisson") && !bayes && is.numeric(y) && all(is.finite(y)) && all(y >= 0) &&
      any(abs(y - round(y)) > 1e-7)) {
    phyr_warn('The response of family = "poisson" has non-integer values: the log-likelihood ',
              "(and AIC) is not that of counts.")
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
  if (is.factor(y)) y <- as.numeric(y != levels(y)[1])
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
  fam <- if (is.character(family)) family else family$family
  binom <- fam %in% c("binomial", "betabinomial")
  cnt <- fam %in% c("poisson", "nbinomial")
  if (!binom && !cnt) return(invisible(NULL))
  fixed.formula <- pglmm_nobars(formula)
  mframe <- tryCatch(model.frame(fixed.formula, data = data, na.action = stats::na.omit), error = function(e) NULL)
  if (is.null(mframe) || !nrow(mframe)) return(invisible(NULL))
  y <- model.response(mframe)
  if (is.matrix(y)) {
    if (ncol(y) != 2) return(invisible(NULL))
    total <- rowSums(y)
    y <- ifelse(total > 0, y[, 1] / total, NA)
  }
  if (!is.numeric(y) && !is.logical(y)) return(invisible(NULL))
  y <- as.numeric(y)
  # (factors with a main effect: those only in interactions, e.g. f:x, can
  # have levels whose responses are all 0, with finite estimates)
  vars <- intersect(attr(terms(fixed.formula), "term.labels"), names(mframe))
  bad <- character(0)
  for (v in vars) {
    x <- mframe[[v]]
    if (!is.factor(x) && !is.character(x) && !is.logical(x)) next
    x <- as.character(x)
    for (lev in unique(x)) {
      y.lev <- y[x == lev & !is.na(y)]
      if (!length(y.lev)) next
      if (all(y.lev == 0)) {
        bad <- c(bad, paste0(v, " = ", lev, " (all 0)"))
      } else if (binom && all(y.lev == 1)) {
        bad <- c(bad, paste0(v, " = ", lev, " (all successes)"))
      }
    }
  }
  if (length(bad)) {
    phyr_abort("The responses of ", if (length(bad) > 1) "these levels" else "this level",
               " of the fixed effects are all at a bound: ", paste(bad, collapse = ", "),
               ". Their fixed effects would be infinite (complete separation), and the model ",
               "cannot be fitted: drop these rows, merge the level with another, or model the ",
               "variable as a random term (e.g. (1 | ", sub(" = .*", "", bad[1]), ")).")
  }
  invisible(NULL)
}

# Arguments of pglmm() and pglmm_compare() on the rows of the data, as in
# lm() and lme4: na.action ----

# na.action of pglmm() and pglmm_compare(): "omit" (na.omit, or NULL, the
# default: not options("na.action"), so that the fits do not change with it;
# MuMIn::dredge() then does not ask for options(na.action = "na.fail"), as
# before the argument),
# "exclude" (na.exclude: the rows with missing values are not used, and the
# residuals, fitted values, predictions and simulations of the data have NA
# for them) or "fail" (na.fail: an error if a row has missing values), from
# the function or its name. na.pass, which would keep the missing values in
# the fit, is an error.
pglmm_na_action_arg <- function(na.action) {
  if (is.null(na.action)) return("omit")
  if (is.function(na.action)) {
    for (a in c("omit", "exclude", "fail")) {
      if (identical(na.action, get(paste0("na.", a), envir = asNamespace("stats")))) return(a)
    }
  } else if (is.character(na.action) && length(na.action) == 1) {
    a <- sub("^na[.]", "", na.action)
    if (a %in% c("omit", "exclude", "fail")) return(a)
  }
  phyr_abort("na.action should be na.omit (the default), na.exclude or na.fail (or their names): the rows ",
             "with missing values cannot be used in the fit.")
}

# The rows of data (the data given, after subset and weights) that are not
# used by the fit z, whose data are the rows used (with their row names), as
# na.action of lm(): their indices, named by their row names, with class
# "omit" or "exclude" ("omit" for na.action = "fail", when rows with weights
# of 0 are not used); NULL if all the rows are used. `rows`: the names of the rows of the data given (default: those
# of data), `used`: those of the rows used.
pglmm_na_store <- function(na.action, data, used, rows = rownames(data)) {
  # (with na.fail, only rows with weights of 0 can be left out)
  if (identical(na.action, "fail")) na.action <- "omit"
  if (is.null(rows) || is.null(used)) return(NULL)
  omit <- which(!rows %in% used)
  if (!length(omit)) return(NULL)
  structure(omit, names = rows[omit], class = na.action)
}

# Whether the values of the rows of the fit are padded with NA for the rows
# with missing values (na.action = na.exclude)
pglmm_na_exclude <- function(object) inherits(object$na.action, "exclude")

# Whether the methods of communityPGLMM pad their values (the methods of
# pglmm_compare() pad them after putting them in the order of the data)
pglmm_na_pad <- function(object) pglmm_na_exclude(object) && !inherits(object, "pglmm_compare")

# The model without its na.action (for the methods that pad their values)
pglmm_na_strip <- function(object) {
  object$na.action <- NULL
  object
}

# Values for the rows of the fit (a vector, or a matrix or data frame with one
# row per observation) padded with NA for the rows with missing values of
# na.exclude, as naresid() of lm(): the rows are then those of the data given
# (also for a list, e.g. list(fit, se.fit) of predict()). The rows (or names)
# that are added are named as in the data.
pglmm_napad <- function(object, x) {
  omit <- object$na.action
  if (!inherits(omit, "exclude") || is.null(x)) return(x)
  if (is.list(x) && !is.data.frame(x)) return(lapply(x, pglmm_napad, object = object))
  n <- if (is.null(dim(x))) length(x) else nrow(x)
  keep <- rep(NA_integer_, n + length(omit))
  keep[-omit] <- seq_len(n)
  if (is.null(dim(x))) {
    nm <- names(x)
    x <- x[keep]
    if (!is.null(nm)) {
      nm <- nm[keep]
      nm[omit] <- names(omit)
      names(x) <- nm
    }
  } else {
    rnames <- rownames(x)
    has.rn <- !is.null(rnames) && !(is.data.frame(x) && .row_names_info(x) < 0)
    x <- x[keep, , drop = FALSE]
    if (has.rn) {
      rnames <- rnames[keep]
      rnames[omit] <- names(omit)
      rownames(x) <- rnames
    } else if (is.data.frame(x)) {
      rownames(x) <- NULL
    }
  }
  x
}

# subset ----

# The rows of data given by subset of pglmm() and pglmm_compare(), as lm():
# sexpr (the expression of the argument) is evaluated in data, then in env
# (the environment of the formula; if that fails, e.g. through a wrapper
# function, value() forces the argument where it was given). A logical vector
# with one value per row (NA: not used), or the indices or the row names of
# the rows. The variables of the formula in env (not in data) are added to
# data first, so that they are subset with it (see pglmm_add_env_vars()).
pglmm_subset <- function(data, sexpr, env, value, formula) {
  if (is.null(sexpr)) return(data)
  if (is.null(data)) phyr_abort("subset needs data.")
  data <- as.data.frame(data)
  r <- tryCatch(eval(sexpr, data, env), error = function(e) value())
  if (is.null(r)) return(data)
  if (is.logical(r)) {
    # (TRUE or FALSE, recycled as by lm())
    if (length(r) == 1) r <- rep(r, nrow(data))
    if (length(r) != nrow(data)) {
      phyr_abort("subset should be a logical vector with one value per row of data (", nrow(data),
                 "), or the indices or names of rows.")
    }
    r <- r & !is.na(r)
  } else if (is.character(r)) {
    if (anyNA(i <- match(r, rownames(data)))) {
      phyr_abort("subset has names that are not row names of data: ",
                 paste(utils::head(r[is.na(i)], 3), collapse = ", "), ".")
    }
    r <- i
  } else if (is.numeric(r)) {
    if (anyNA(r) || any(abs(r) > nrow(data)) || (any(r < 0) && any(r > 0))) {
      phyr_abort("subset should be indices of the rows of data (1 to ", nrow(data), "), all positive or ",
                 "all negative.")
    }
  } else {
    phyr_abort("subset should be a logical vector, or the indices or names of rows of data.")
  }
  if (inherits(formula, "formula")) data <- pglmm_add_env_vars(formula, data)
  data <- data[r, , drop = FALSE]
  if (!nrow(data)) phyr_abort("subset leaves no rows of the data.")
  data
}

# contrasts ----

# data with the contrasts of the factors of the fixed effects given by
# contrasts of pglmm() and pglmm_compare() (a named list, as contrasts.arg of
# model.matrix() and contrasts of lm(): for each factor, a contrast function,
# its name, or a matrix), set on the factors (character and logical
# variables are made factors, as model.matrix() does), as contrasts(f) <-:
# all the code paths, predict(newdata = ), emmeans and the other methods use
# the contrasts of the factors of the data of the fit (pglmm_predict_X()).
# Called after the unused levels are dropped (pglmm_drop_unused_levels()).
pglmm_set_contrasts <- function(data, contrasts, formula, ziformula = NULL) {
  if (is.null(contrasts)) return(data)
  if (!is.list(contrasts) || is.null(names(contrasts)) || any(names(contrasts) == "")) {
    phyr_abort("contrasts should be a named list, e.g. contrasts = list(f = \"contr.sum\"), as for lm().")
  }
  # (the fixed effects of the formula and of the ziformula, if any)
  fixed <- c(all.vars(pglmm_nobars(formula)[[3]]), if (!is.null(ziformula)) all.vars(ziformula))
  for (v in names(contrasts)) {
    if (v %nin% fixed || v %nin% names(data)) {
      phyr_warn("The variable ", v, " of contrasts is not a variable of the fixed effects: its ",
                "contrasts are not used.")
      next
    }
    x <- data[[v]]
    if (is.character(x) || is.logical(x)) x <- factor(x)
    if (!is.factor(x)) {
      phyr_abort("contrasts are for factors: ", v, " is not a factor (nor a character or logical ",
                 "variable).")
    }
    contr <- contrasts[[v]]
    if (is.character(contr) && (length(contr) != 1 || !is.function(get0(contr, mode = "function")))) {
      phyr_abort("contrasts$", v, " should be a contrast function (e.g. contr.sum), its name, or a ",
                 "matrix.")
    }
    tryCatch(contrasts(x) <- contr, error = function(e) {
      phyr_abort("contrasts$", v, ": ", conditionMessage(e), " (", v, " has ", nlevels(x),
                 " levels in the data used).")
    })
    data[[v]] <- x
  }
  data
}

# random.effects given as lists (instead of random terms in the formula) ----
#
# Each element of random.effects is one random term, in the format of the
# dense code (see get_design_matrix()):
#   list(x, g, covar): one value per level of the factor g, with covariance
#     matrix covar (in the order of the levels of g), times the covariate x
#     (1 for intercepts, or a vector with one value per row of the data);
#   list(x, g1, covar1, g2): one value per combination of g1 and g2, with
#     covariance matrix kronecker(I, covar1) (the combinations of the same level
#     of g2 have the covariance matrix covar1), times x;
#   list(V): one value per row of the data, with covariance matrix V;
#   list(x, V): the same, times x (bayes = TRUE only, as with the dense code).
# These functions drop the rows of the data that are not used (missing values
# in the response or predictors) from random.effects, and give the random
# terms of the sparse code (in the format of pglmm_sparse_terms()).

# Rows of the data used with random.effects (no missing values in the
# response and predictors), the data and random.effects for these rows, with
# the covariance matrices of non-nested terms in the order of the levels of
# their factors
pglmm_re_list_prepare <- function(formula, data, random.effects, na.action = "omit") {
  if (!is.list(random.effects) || !all(vapply(random.effects, is.list, TRUE))) {
    phyr_abort("random.effects should be a list of lists, e.g. ",
               "list(re1 = list(1, sp = sp, covar = Vsp)).")
  }
  # (the random terms are those of the list: terms of the formula were
  # silently ignored)
  bars <- reformulas::findbars(formula)
  if (length(bars)) {
    phyr_abort("With random.effects, give all the random terms in random.effects: the formula has ",
               paste0("(", vapply(bars, deparse1, ""), ")", collapse = ", "), ", which would not be ",
               "fitted. Use either random terms in the formula (with cov_ranef) or random.effects.")
  }
  # (the rows of the data given, when rows were dropped before, by subset or
  # for missing values in the ziformula: see pglmm(), columns .pglmm_row and
  # .pglmm_nrow; the elements of random.effects have the rows of the data
  # given)
  orig <- data$.pglmm_row
  n.rows <- if (is.null(orig)) nrow(data) else data$.pglmm_nrow[1]
  data$.pglmm_row <- data$.pglmm_nrow <- NULL
  ok <- pglmm_complete_rows(formula, data, character(0))
  pglmm_na_message(ok, formula, data, na.action = na.action)
  keep <- which(ok)
  idx <- if (is.null(orig)) keep else orig[keep]
  # an element with one value per row of the data (or a single value)
  rows <- function(v, i) {
    if (length(v) == n.rows) return(v[idx])
    if (length(v) == 1) return(v)
    phyr_abort("random.effects[[", i, "]] has ", length(v), " values; it should have one value per ",
               "row of the data (", n.rows, ").")
  }
  as_factor <- function(g) if (is.factor(g)) g else factor(g)
  re <- random.effects
  for (i in seq_along(re)) {
    re.i <- re[[i]]
    len <- length(re.i)
    if (len == 3 || len == 4) {
      re.i[[1]] <- rows(re.i[[1]], i)
      re.i[[2]] <- rows(as_factor(re.i[[2]]), i)
      if (len == 4) re.i[[4]] <- rows(as_factor(re.i[[4]]), i)
      covar <- re.i[[3]]
      lev <- levels(re.i[[2]])
      if (nrow(covar) != length(lev) || ncol(covar) != length(lev)) {
        phyr_abort("the covariance matrix of random.effects[[", i, "]] should have one row and column ",
                   "per level of its grouping variable (", length(lev), ").")
      }
      rnames <- rownames(covar)
      if (!is.null(rnames)) {
        if (!identical(rnames, colnames(covar))) {
          phyr_abort("the row and column names of the covariance matrix in random.effects[[", i,
                     "]] are not in the same order")
        }
        if (!identical(rnames, lev)) {
          if (length(setdiff(lev, rnames))) {
            phyr_abort("some levels in the grouping variable of random.effects[[", i,
                       "]] are not in the covariance matrix")
          }
          warning("the row/column names of the covariance matrix in random.effects[[", i,
                  "]] are not in the order of the levels of its grouping variable; reordering now",
                  immediate. = TRUE, call. = FALSE)
          re.i[[3]] <- covar[lev, lev]
        }
      }
    } else if (len == 1 || len == 2) {
      V <- re.i[[len]]
      if (!inherits(V, c("matrix", "Matrix"))) {
        phyr_abort("random.effects[[", i, "]] with ", len, " element", if (len == 2) "s",
                   " should end with a covariance matrix.")
      }
      if (nrow(V) == n.rows && n.rows != length(keep)) {
        V <- V[idx, idx, drop = FALSE]
      } else if (nrow(V) != length(keep)) {
        phyr_abort("the covariance matrix of random.effects[[", i, "]] should have one row per row ",
                   "of the data (", n.rows, ").")
      }
      re.i[[len]] <- V
      if (len == 2) re.i[[1]] <- rows(re.i[[1]], i)
    } else {
      phyr_abort("random.effects[[", i, "]] should have 1 to 4 elements.")
    }
    re[[i]] <- re.i
  }
  list(data = data[keep, , drop = FALSE], random.effects = re)
}

# Merge the identical rows (and columns) of a covariance matrix of the
# observations (e.g. two observations of the same species at the same site in
# kronecker(V_site, V_sp) for the observations): such observations have the
# same random effect. Returns the group of each row, and the covariance matrix
# of the groups.
pglmm_merge_rows <- function(V) {
  V <- as.matrix(V)
  n <- nrow(V)
  tol <- 1e-10 * max(abs(diag(V)), .Machine$double.eps)
  # candidates: equal projections on a (fixed) vector; then checked
  hash <- signif(as.vector(V %*% (2 + cos(seq_len(n) * 1.2345))), 10)
  cand <- match(hash, unique(hash))
  grp <- seq_len(n)
  for (max.abs in split(seq_len(n), cand)) {
    while (length(max.abs) > 1) {
      same <- vapply(max.abs, function(j) max(abs(V[j, ] - V[max.abs[1], ])) <= tol, TRUE)
      grp[max.abs[same]] <- max.abs[1]
      max.abs <- max.abs[!same]
    }
  }
  first <- !duplicated(grp)
  grp <- match(grp, grp[first])
  list(group = grp, V = V[first, first, drop = FALSE])
}

# Precision matrix of a covariance matrix of random.effects[[i]], with the
# column of the precision matrix of each level (col) and the labels of all its
# columns (node.labels; levels: the labels of the levels). A diagonal matrix
# gives a diagonal one; the covariance matrix of a phylogeny gives the sparse
# precision matrix of that phylogeny, with its internal nodes as extra columns
# (see pglmm_matrix_tree()); other matrices, their (dense) inverse.
pglmm_re_precision <- function(V, i, levels = NULL) {
  V <- as.matrix(V)
  q <- nrow(V)
  if (is.null(levels)) levels <- as.character(seq_len(q))
  out <- list(identity = FALSE, col = seq_len(q), ncol = q, node.labels = levels)
  if (all(V[row(V) != col(V)] == 0)) {
    V.diag <- diag(V)
    if (any(V.diag <= 0)) {
      phyr_abort("the covariance matrix of random.effects[[", i, "]] has variances that are not ",
                 "positive.")
    }
    out[c("Q", "logdetQ", "identity")] <- list(Matrix::Diagonal(x = 1 / V.diag), -sum(log(V.diag)), all(V.diag == 1))
    return(out)
  }
  if (!pglmm_is_symmetric(V) || !pglmm_is_pd(V)) {
    dimnames(V) <- list(levels, levels)
    phyr_abort(pglmm_cov_problem(V, paste0("random.effects[[", i, "]]")))
  }
  dimnames(V) <- list(paste0("l", seq_len(q)), paste0("l", seq_len(q)))
  matrix.tree <- pglmm_matrix_tree(V)
  if (!is.null(matrix.tree) || q >= 100) pglmm_matrix_hint(paste0("in random.effects[[", i, "]]"), !is.null(matrix.tree))
  if (is.null(matrix.tree)) {
    out[c("Q", "logdetQ")] <- cov_precision(V)[c("Q", "logdetQ")]
    return(out)
  }
  tree.prec <- phylo_precision(matrix.tree, standardize = FALSE)
  out$col <- match(rownames(V), tree.prec$tip.label)
  out$ncol <- nrow(tree.prec$Q)
  out$node.labels <- tree.prec$node.label
  out$node.labels[out$col] <- levels
  out[c("Q", "logdetQ")] <- tree.prec[c("Q", "logdetQ")]
  out
}

# Random terms of the sparse code (in the format of pglmm_sparse_terms()) for
# random.effects (from pglmm_re_list_prepare()), with obs the names of the
# rows. Returns list(singular = i) if the covariance matrix of the
# observations of term i is not positive definite after merging its identical
# rows.
pglmm_sparse_terms_re <- function(random.effects, obs) {
  n <- length(obs)
  term.names <- re_term_names(list(random.effects = random.effects))
  scale.factors <- compute_scale_factors(random.effects)
  rep_n <- function(x) rep_len(as.numeric(x), n)
  label <- function(nm, default) {
    if (is.null(nm) || is.na(nm) || nm == "") default else gsub("__$", "", nm)
  }
  terms <- vector("list", length(random.effects))
  for (i in seq_along(random.effects)) {
    re.i <- random.effects[[i]]
    len <- length(re.i)
    names.i <- names(re.i)
    if (len == 3) { # one value per level of g
      x <- rep_n(re.i[[1]])
      group.factor <- re.i[[2]]
      ok <- !is.na(group.factor)
      re.prec <- pglmm_re_precision(re.i[[3]], i, levels(group.factor))
      g <- label(names.i[2], "level")
      terms[[i]] <- list(
        name = term.names[i], group = g, lhs = if (length(re.i[[1]]) == 1) "1" else "x",
        phy = !re.prec$identity, nested = FALSE,
        Z = Matrix::sparseMatrix(i = which(ok), j = re.prec$col[as.integer(group.factor)[ok]], x = x[ok],
                                 dims = c(n, re.prec$ncol)),
        Q = re.prec$Q, logdetQ = re.prec$logdetQ, labels = re.prec$node.labels, n.levels = nlevels(group.factor),
        level.order = re.prec$col, mean.diag = scale.factors[[i]]
      )
    } else if (len == 4) { # one value per combination of g1 and g2
      x <- rep_n(re.i[[1]])
      factor1 <- re.i[[2]]
      factor2 <- re.i[[4]]
      ok <- !is.na(factor1) & !is.na(factor2)
      re.prec <- pglmm_re_precision(re.i[[3]], i, levels(factor1))
      n.cols1 <- re.prec$ncol
      col <- (as.integer(factor2) - 1) * n.cols1 + re.prec$col[as.integer(factor1)]
      first <- ok & !duplicated(col)
      if (re.prec$identity) {
        # independent combinations: only those in the data
        col <- match(col, col[first])
        Q <- Matrix::Diagonal(sum(first))
        logdetQ <- 0
      } else {
        Q <- Matrix::forceSymmetric(as(Matrix::kronecker(Matrix::Diagonal(nlevels(factor2)), re.prec$Q),
                                       "CsparseMatrix"))
        logdetQ <- nlevels(factor2) * re.prec$logdetQ
      }
      g <- c(label(names.i[2], "group1"), label(names.i[4], "group2"))
      if (g[1] == g[2]) g <- c("group1", "group2")
      labels <- data.frame(as.character(factor1)[first], as.character(factor2)[first],
                           stringsAsFactors = FALSE)
      names(labels) <- g
      terms[[i]] <- list(
        name = term.names[i], group = g, lhs = if (length(re.i[[1]]) == 1) "1" else "x",
        phy = c(!re.prec$identity, FALSE), nested = TRUE, repulsion = c(FALSE, FALSE),
        Z = Matrix::sparseMatrix(i = which(ok), j = col[ok], x = x[ok], dims = c(n, nrow(Q))),
        Q = Q, logdetQ = logdetQ, aux = list(), labels = labels, pick = col[first],
        mean.diag = scale.factors[[i]]
      )
    } else { # one value per row (rows with the same values merged)
      x <- if (len == 2) rep_n(re.i[[1]]) else rep(1, n)
      V <- re.i[[len]]
      merged <- pglmm_merge_rows(V)
      if (!pglmm_is_pd(merged$V)) return(list(singular = i))
      re.prec <- pglmm_re_precision(merged$V, i)
      grp <- re.prec$col[merged$group] # column of each row
      # labels of the rows, as the dense code (see pglmm_cond_modes())
      labels <- re_obs_labels(rownames(V), term.names[i], obs)
      pick <- grp
      if (names(labels)[1] != "obs") {
        first <- !duplicated(labels)
        labels <- labels[first, , drop = FALSE]
        pick <- pick[first]
        rownames(labels) <- NULL
      }
      terms[[i]] <- list(
        name = term.names[i], group = "obs", lhs = if (len == 2) "x" else "1",
        phy = c(TRUE, FALSE), nested = TRUE, repulsion = c(FALSE, FALSE),
        Z = Matrix::sparseMatrix(i = seq_len(n), j = grp, x = x, dims = c(n, re.prec$ncol)),
        Q = re.prec$Q, logdetQ = re.prec$logdetQ, aux = list(), labels = labels, pick = pick,
        mean.diag = scale.factors[[i]]
      )
    }
  }
  names(terms) <- term.names
  # non-nested terms first, as the parameters (ss) of the default code
  ord <- order(vapply(terms, function(z) z$nested, TRUE))
  list(terms = terms[ord], formula.order = order(ord), cov_ranef_updated = list())
}

# Messages shown once per session (hints) ----

# ---- hint about the BLAS library used by R ----

# environment to remember that the hint was shown in this session
.phyr_state <- new.env(parent = emptyenv())

# Whether the hint `key` is off: turned off with options(<option> = FALSE), or
# already shown in this session
pglmm_hint_off <- function(option, key) {
  !isTRUE(getOption(option, TRUE)) || isTRUE(.phyr_state[[key]])
}

# Shows the hint `key` (once per session), with how to turn it off
pglmm_hint_show <- function(option, ..., key) {
  .phyr_state[[key]] <- TRUE
  phyr_inform(..., " This message is shown once per session; set options(", option,
              " = FALSE) to turn it off.", class = "phyr_message_hint")
  invisible(TRUE)
}

# TRUE if R on a Mac uses the reference BLAS while the Accelerate version that
# comes with R is available
blas_hint_needed <- function(sysname = Sys.info()[["sysname"]],
                             blas = extSoftVersion()[["BLAS"]],
                             has_veclib = file.exists(file.path(R.home("lib"), "libRblas.vecLib.dylib"))) {
  identical(sysname, "Darwin") && isTRUE(has_veclib) &&
    grepl("libRblas\\.0\\.dylib$", blas)
}

# One message per session, for models with many observations fitted on a Mac
# where R uses the (slow) reference BLAS. Nothing is changed on the computer.
pglmm_blas_hint <- function(n, min.n = 1000) {
  if (pglmm_hint_off("phyr.blas.hint", "blas.hint.shown")) {
    return(invisible(FALSE))
  }
  if (is.null(n) || n < min.n) {
    return(invisible(FALSE))
  }
  needed <- tryCatch(blas_hint_needed(), error = function(e) FALSE)
  if (!needed) {
    return(invisible(FALSE))
  }
  pglmm_hint_show(
    "phyr.blas.hint", key = "blas.hint.shown",
    "R is using the reference BLAS library, which is slow for large models. ",
    "On a Mac, R can use Apple's Accelerate instead, which can make pglmm() several times faster: ",
    "see 'Which BLAS is used and how can it be changed?' in the R for macOS FAQ ",
    "(https://cran.r-project.org/bin/macosx/RMacOSX-FAQ.html)."
  )
}

# Suggest sparse = TRUE for large models whose covariance matrices all come from
# phylogenies (shown once per session; options(phyr.sparse.hint = FALSE) turns it off).
pglmm_sparse_hint <- function(n, covs, min.n = 2000, min.sp = 300) {
  if (pglmm_hint_off("phyr.sparse.hint", "sparse.hint.shown")) {
    return(invisible(FALSE))
  }
  covs <- Filter(Negate(is.null), covs)
  if (!length(covs) || !all(vapply(covs, inherits, logical(1), "phylo"))) {
    return(invisible(FALSE))
  }
  n.sp <- max(vapply(covs, ape::Ntip, numeric(1)))
  if (n < min.n && n.sp < min.sp) {
    return(invisible(FALSE))
  }
  pglmm_hint_show(
    "phyr.sparse.hint", key = "sparse.hint.shown",
    "This model is large; sparse = TRUE fits the same model with the sparse precision ",
    "matrix of the phylogeny, which is usually much faster and uses less memory (see ?pglmm)."
  )
}

# Suggest pglmm_compare() when a phylogenetic term such as (1 | sp__) (not
# nested) has one row per level of its grouping variable: the
# non-phylogenetic term (1 | sp) that pglmm() adds automatically is then
# confounded with the residual (or observation-level) variance. Shown once per
# session; options(phyr.compare.hint = FALSE) turns it off.
pglmm_compare_hint <- function(specs, data) {
  if (pglmm_hint_off("phyr.compare.hint", "compare.hint.shown")) {
    return(invisible(FALSE))
  }
  # variables of phylogenetic intercepts such as (1 | sp__) (specs of pglmm_parse_re())
  vars <- unique(unlist(lapply(specs, function(s) if (s$lhs == "1" && !s$nested && s$phy) s$group)))
  if (!length(vars)) {
    return(invisible(FALSE))
  }
  one.row <- vapply(vars, function(v) {
    x <- as.character(data[[v]])
    x <- x[!is.na(x)]
    length(x) > 1 && !anyDuplicated(x)
  }, logical(1))
  if (!any(one.row)) {
    return(invisible(FALSE))
  }
  v <- vars[one.row][1]
  pglmm_hint_show(
    "phyr.compare.hint", key = "compare.hint.shown",
    "Each level of '", v, "' has only one row: the non-phylogenetic term (1 | ", v, ") that ",
    "pglmm() adds with (1 | ", v, "__) is then confounded with the residual variance. ",
    "For comparative data (one row per species), pglmm_compare() fits the model with the ",
    "phylogenetic term only."
  )
}
