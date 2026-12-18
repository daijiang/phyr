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
  stop("na.action should be na.omit (the default), na.exclude or na.fail (or their names): the rows ",
       "with missing values cannot be used in the fit.", call. = FALSE)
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
    rn <- rownames(x)
    has.rn <- !is.null(rn) && !(is.data.frame(x) && .row_names_info(x) < 0)
    x <- x[keep, , drop = FALSE]
    if (has.rn) {
      rn <- rn[keep]
      rn[omit] <- names(omit)
      rownames(x) <- rn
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
  if (is.null(data)) stop("subset needs data.", call. = FALSE)
  data <- as.data.frame(data)
  r <- tryCatch(eval(sexpr, data, env), error = function(e) value())
  if (is.null(r)) return(data)
  if (is.logical(r)) {
    # (TRUE or FALSE, recycled as by lm())
    if (length(r) == 1) r <- rep(r, nrow(data))
    if (length(r) != nrow(data)) {
      stop("subset should be a logical vector with one value per row of data (", nrow(data),
           "), or the indices or names of rows.", call. = FALSE)
    }
    r <- r & !is.na(r)
  } else if (is.character(r)) {
    if (anyNA(i <- match(r, rownames(data)))) {
      stop("subset has names that are not row names of data: ",
           paste(utils::head(r[is.na(i)], 3), collapse = ", "), ".", call. = FALSE)
    }
    r <- i
  } else if (is.numeric(r)) {
    if (anyNA(r) || any(abs(r) > nrow(data)) || (any(r < 0) && any(r > 0))) {
      stop("subset should be indices of the rows of data (1 to ", nrow(data), "), all positive or ",
           "all negative.", call. = FALSE)
    }
  } else {
    stop("subset should be a logical vector, or the indices or names of rows of data.", call. = FALSE)
  }
  if (inherits(formula, "formula")) data <- pglmm_add_env_vars(formula, data)
  data <- data[r, , drop = FALSE]
  if (!nrow(data)) stop("subset leaves no rows of the data.", call. = FALSE)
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
    stop("contrasts should be a named list, e.g. contrasts = list(f = \"contr.sum\"), as for lm().",
         call. = FALSE)
  }
  # (the fixed effects of the formula and of the ziformula, if any)
  fixed <- c(all.vars(reformulas::nobars(formula)[[3]]), if (!is.null(ziformula)) all.vars(ziformula))
  for (v in names(contrasts)) {
    if (v %nin% fixed || v %nin% names(data)) {
      warning("The variable ", v, " of contrasts is not a variable of the fixed effects: its ",
              "contrasts are not used.", call. = FALSE)
      next
    }
    x <- data[[v]]
    if (is.character(x) || is.logical(x)) x <- factor(x)
    if (!is.factor(x)) {
      stop("contrasts are for factors: ", v, " is not a factor (nor a character or logical ",
           "variable).", call. = FALSE)
    }
    cv <- contrasts[[v]]
    if (is.character(cv) && (length(cv) != 1 || !is.function(get0(cv, mode = "function")))) {
      stop("contrasts$", v, " should be a contrast function (e.g. contr.sum), its name, or a ",
           "matrix.", call. = FALSE)
    }
    tryCatch(contrasts(x) <- cv, error = function(e) {
      stop("contrasts$", v, ": ", conditionMessage(e), " (", v, " has ", nlevels(x),
           " levels in the data used).", call. = FALSE)
    })
    data[[v]] <- x
  }
  data
}
