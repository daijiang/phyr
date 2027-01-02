# ================================================================================*
# ================================================================================*

# Inner "info" functions -----
# ... for extracting info from `cor_phylo` call

# ================================================================================*
# ================================================================================*




#' Check and extract var-cov matrix from phylogeny.
#' 
#' If `phy` is a phylogeny, it checks for it being `phylo` class, having branch
#' lengths, and having tip labels.
#' It then creates the var-cov matrix using `ape::vcv`.`
#'
#' @param phy A phylogeny that should be a `phylo` object or var-cov matrix.
#'
#' @return A var-cov matrix from a phylogenetic tree that's been reordered using
#' `ape::reorder.phylo(phy, "postorder")`
#'
#' @noRd
#' 
get_Vphy <- function(phy) {
  
  Vphy <- matrix(NA_real_, 0, 0)
  
  if (inherits(phy, "phylo")) {
    
    if (is.null(phy$edge.length)) {
      phyr_abort("\nThe input phylogeny has no branch lengths.")
    }
    if (is.null(phy$tip.label)) {
      phyr_abort("\nThe input phylogeny has no tip labels.")
    }
    phy$tip.label <- paste(phy$tip.label)
    if (anyDuplicated(phy$tip.label)) {
      phyr_abort("\nThe input phylogeny has duplicated tip labels: ",
                 paste(unique(phy$tip.label[duplicated(phy$tip.label)]), collapse = ", "), ".")
    }
    phy <- ape::reorder.phylo(phy, "postorder")
    Vphy <- ape::vcv(phy)
    
  } else if (inherits(phy, c("matrix", "Matrix"))) {
    
    # (the matrix is standardized to a determinant of one by cor_phylo_cpp)
    Vphy <- as.matrix(phy)
    if (!is.numeric(Vphy) || nrow(Vphy) != ncol(Vphy)) {
      phyr_abort("The var-cov matrix in the `phy` argument to `cor_phylo` must be a ",
                 "square numeric matrix.")
    }
    rn <- rownames(Vphy)
    cn <- colnames(Vphy)
    if (is.null(rn)) rn <- cn
    if (is.null(cn)) cn <- rn
    if (is.null(rn) || anyDuplicated(rn) || !setequal(rn, cn)) {
      phyr_abort("The var-cov matrix in the `phy` argument to `cor_phylo` must have the ",
                 "species as row and column names (the same names, without duplicates).")
    }
    dimnames(Vphy) <- list(rn, cn)
    # columns in the order of the rows
    Vphy <- Vphy[, rn, drop = FALSE]
    if (!isSymmetric(Vphy)) {
      phyr_abort("The var-cov matrix in the `phy` argument to `cor_phylo` must be symmetric.")
    }
    
  } else phyr_abort("\nThe `phy` argument to `cor_phylo` is not of class \"phylo\" ",
                    "or a matrix.")
  

  return(Vphy)
}




#' Deparse a formula to a single string.
#'
#' @noRd
#'
f_deparse <- function(form) {
  ss <- deparse(form, 500L)
  if (length(ss) > 1) ss <- paste(ss, collapse = "")
  return(ss)
}


#' Check that a formula is proper for a given argument, then output as a matrix.
#' 
#' @noRd
#' 
proper_formula <- function(formula, arg, data) {
  
  arg <- match.arg(arg, c("variates", "species", "covariates", "meas_errors"))
  
  em <- function(...) phyr_abort(paste0("\nIn `cor_phylo`, argument `", arg, "` ", 
                                        paste(..., collapse = " "), "."))
  
  if (arg == "variates") {
    one_sided <- TRUE
    allow_inter <- FALSE
    max_vars <- Inf
    min_vars <- 2
  } else if (arg == "species") {
    one_sided <- TRUE
    allow_inter <- FALSE
    max_vars <- 1
    min_vars <- 1
  } else if (arg == "covariates") {
    one_sided <- FALSE
    allow_inter <- TRUE
    max_vars <- Inf
    min_vars <- 1
  } else {  # meas_errors
    one_sided <- FALSE
    allow_inter <- FALSE
    max_vars <- 2
    min_vars <- 2
  }
  
  if (!inherits(formula, "formula") || !identical(quote(`~`), formula[[1]])) {
    em("is not a formula")
  }
  if (sum(all.names(formula) == "~") > 1) em("should never include > 1 tilde (`~`)")
  
  if (one_sided && length(formula) != 2) em("is not a one-sided formula")
  if (!one_sided && length(formula) != 3) em("is not a two-sided formula")
  
  if (!allow_inter && grepl("\\*", f_deparse(formula))) {
    em("is not allowed to include interactions, so should never contain \"*\"")
  }
  
  var_names <- all.vars(formula)
  
  if (length(var_names) > max_vars) em("should have <=", max_vars, "variables")
  if (length(var_names) < min_vars) em("should have >=", min_vars, "variables")
  
  for (v in var_names) {
    vv <- eval(as.name(v), data)
    if (arg %in% c("variates", "covariates", "meas_errors")) {
      if (!inherits(vv, c("integer", "numeric"))) {
        em("should point to only numeric or integer variables")
      }
    }
    if (any(is.na(vv))) phyr_abort("\nIn `cor_phylo`, NAs are not allowed in `", arg, "`.")
  }
  
  if (arg == "species") {
    mmat <- paste(eval(as.name(var_names[1]), data))
  } else {
    mmat <- model.matrix(formula, data)
    if ("(Intercept)" %in% colnames(mmat)) {
      mmat <- mmat[, -which(colnames(mmat) == "(Intercept)"), drop=FALSE]
    }
    attr(mmat, "assign") <- NULL
    rownames(mmat) <- NULL
    # (names with spaces are in backticks in model.matrix())
    if (!is.null(colnames(mmat))) colnames(mmat) <- gsub("^`([^`]*)`$", "\\1", colnames(mmat))
    if (max_vars == 1) dim(mmat) <- NULL
  }
  
  return(mmat)
  
}


#' Get values and check validity of the `species` argument passed to `cor_phylo`
#'
#' @inheritParams cor_phylo
#' @param Vphy var-cov matrix from a phylogeny.
#'
#' @return A vector of species names.
#'
#' @noRd
#' 
cp_get_species <- function(species, data, Vphy) {
  
  if (inherits(species, "formula")) {
    spp_vec <- proper_formula(species, "species", data)
  } else {
    spp_vec <- paste(species)
    if (any(is.na(spp_vec))) {
      phyr_abort("\nIn `cor_phylo`, NAs are not allowed in `species`.")
    }
    
  }
  
  if (sum(duplicated(spp_vec)) > 0) {
    phyr_abort("\nDuplicate species not allowed in `cor_phylo`.")
  }
  if (!all(spp_vec %in% rownames(Vphy))) {
    phyr_abort("\nIn `cor_phylo`, the following species in the `species` argument are not ",
               "found in the phylogeny: ",
               paste(spp_vec[!spp_vec %in% rownames(Vphy)], collapse = " "))
  }
  # (species of the phylogeny that are not in the data are dropped by cor_phylo())
  return(spp_vec)
}





#' Extract variates matrix from arguments input to `cor_phylo`.
#' 
#' @inheritParams cor_phylo
#' @param phy_order The order of species as indicated by the phylogeny.
#' 
#' @noRd
#' 
extract_variates <- function(variates, phy_order, data) {
  
  
  if (inherits(variates, "formula")) {
    variates <- proper_formula(variates, "variates", data)
  } else if (inherits(variates, "matrix")) {
    if (ncol(variates) < 2) {
      phyr_abort("\nIf a matrix, the argument `variates` input to `cor_phylo` should have ",
                 ">= 2 columns, one for each variate.")
    }
    if (is.null(colnames(variates))) colnames(variates) <- paste0("par_", 1:ncol(variates))
    if (any(is.na(variates))) {
      phyr_abort("\nIn `cor_phylo`, NAs are not allowed in `variates`.")
    }
  } else {
    phyr_abort("\nThe `variates` argument to `cor_phylo` must be a formula or matrix.")
  }

  if (nrow(variates) != length(phy_order)) {
    phyr_abort("\nIn `cor_phylo`, `variates` has ", nrow(variates), " rows, but `species` has ",
               length(phy_order), " species: they must be the same, in the same order.")
  }

  # Ordering the same as the phylogeny
  variates <- variates[phy_order, , drop = FALSE]
  
  return(variates)
}




#' Process an input list for covariates or measurement error in `cor_phylo`.
#' 
#' @param cov_me Either the `covariates` or `meas_errors` arguments to `cor_phylo`.
#' @param variate_names Names of the variates used from the `variates` argument to `cor_phylo`.
#' @inheritParams phy_order extract_variates
#' @param is_me Logical for whether it's measurement errors (vs covariates).
#' @inheritParams data cor_phylo
#' 
#' @noRd
#' 
process_cov_me_list <- function(cov_me, variate_names, phy_order, data, arg) {
  
  n <- length(phy_order)
  p <- length(variate_names)
  
  # If it's NULL or length 0, then return 1-column matrices of zeros
  if (is.null(cov_me) || length(cov_me) == 0) {
    out <- rep(list(matrix(0, n, 1)), p)
    names(out) <- variate_names
    return(out)
  }
  
  if (!inherits(cov_me, "list")) {
    phyr_abort(sprintf("\nIn `cor_phylo`, arg `%s` must be NULL or a list.", arg))
  }
  
  cm_mats <- cov_me
  
  for (i in 1:length(cov_me)) {
    if (inherits(cov_me[[i]], "formula")) {
      cm_mats[[i]] <- proper_formula(cov_me[[i]], arg, data)
      if (ncol(cm_mats[[i]]) == 0) cm_mats[[i]] <- matrix(0, n, 1)
      lhs <- deparse1(cov_me[[i]][[2]])
      if (!lhs %in% variate_names) {
        phyr_abort("In `cor_phylo`, the left-hand side of the formulas in argument `", arg,
                   "` must be a variate (", paste(variate_names, collapse = ", "),
                   "), not ", lhs, ".")
      }
      names(cm_mats)[i] <- lhs
    } else if (inherits(cov_me[[i]], "matrix")) {
      if (is.null(names(cov_me)) || names(cov_me)[i] == "") {
        phyr_abort("\nFor `cor_phylo` argument `", arg, "`, all items that are matrices ",
                   "must be named.")
      }
      if (!names(cov_me)[i] %in% variate_names) {
        phyr_abort("\nFor `cor_phylo` argument `", arg, "`, all items that are matrices ",
                   "have names that match variate names.")
      }
      if (any(is.na(cov_me[[i]]))) {
        phyr_abort("\nIn `cor_phylo`, NAs are not allowed in `", arg, "`.")
      }
    } else {
      phyr_abort("\nIn `cor_phylo`, all items in argument `", arg, "` must be formulas ",
                 "or matrices.")
    }
    if (nrow(cm_mats[[i]]) != n) {
      phyr_abort("\nItem ", i, " of the `", arg, "` argument of `cor_phylo` ",
                 "is being interpreted as a matrix with a number of rows not equal to `n`. ")
    }
    # Making sure there aren't multiple columns specified for a measurement error:
    if (arg == "meas_errors" && ncol(cm_mats[[i]]) > 1) {
      phyr_abort("\nItem ", i, " of the `", arg, "` argument of `cor_phylo` ",
                 "is being interpreted as a matrix more than one column, ",
                 "which does not work for measurement error.")
    }
    # Ordering the same as the phylogeny
    cm_mats[[i]] <- cm_mats[[i]][phy_order, , drop = FALSE]
  }
  
  if (anyDuplicated(names(cm_mats))) {
    phyr_abort("In `cor_phylo`, argument `", arg, "` has more than one item for variate(s) ",
               paste(unique(names(cm_mats)[duplicated(names(cm_mats))]), collapse = ", "),
               ".")
  }
  # Filling in any names that are missing:
  for (tn in variate_names[!variate_names %in% names(cm_mats)]) {
    cm_mats[[tn]] <- matrix(0, n, 1)
  }
  # Reordering `cm_mats` in the same order as `variate_names`:
  cm_mats <- cm_mats[variate_names]
  
  return(cm_mats)
}


#' Extract covariates from arguments input to `cor_phylo`.
#' 
#' 
#' @inheritParams covariates cor_phylo
#' @inheritParams phy_order extract_variates
#' @param variate_names Names of the variates used from the `variates` argument to `cor_phylo`.
#' @inheritParams data cor_phylo
#' 
#' @noRd
#' 
extract_covariates <- function(covariates, phy_order, variate_names, data) {
  
  
  
  cov_mats <- process_cov_me_list(covariates, variate_names, phy_order, data, "covariates")
  
  # Naming unnamed covariates
  j <- 1
  for (i in 1:length(cov_mats)) {
    if (!cp_no_covariates(cov_mats[[i]])) {
      names_ <- paste0("cov_", j:(j+ncol(cov_mats[[i]])-1))
      if (is.null(colnames(cov_mats[[i]]))) {
        colnames(cov_mats[[i]]) <- names_
      } else if (any(is.na(colnames(cov_mats[[i]])))) {
        inds_ <- which(is.na(colnames(cov_mats[[i]])))
        colnames(cov_mats[[i]])[inds_] <- names_[inds_]
      }
      j <- j + ncol(cov_mats[[i]])
    }
  }
  
  return(cov_mats)
}

#' Extract covariates or measurement errors from arguments input to `cor_phylo`.
#' 
#' 
#' @inheritParams meas_errors cor_phylo
#' @inheritParams phy_order extract_variates
#' @inheritParams variate_names extract_covariates
#' @inheritParams data cor_phylo
#' 
#' @noRd
#' 
extract_meas_errors <- function(meas_errors, phy_order, variate_names, data) {
  
  n <- length(phy_order)
  
  if (inherits(meas_errors, "matrix")) {
    if (any(!colnames(meas_errors) %in% variate_names)) {
      phyr_abort("\nIf `meas_errors` argument to `cor_phylo` is a matrix, then it must ",
                 "have column names that all correspond to variate names.")
    }
    if (nrow(meas_errors) != n) {
      phyr_abort("\nIf `meas_errors` argument to `cor_phylo` is a matrix, ",
                 "then it must have `n` rows.")
    }
    cnames <- colnames(meas_errors)
    # Split it to use `process_cov_me_list`
    meas_errors <- lapply(split(meas_errors, col(meas_errors)), cbind)
    names(meas_errors) <- cnames
  } else if (!is.null(meas_errors) && !inherits(meas_errors, "list")) {
    phyr_abort("\nThe `meas_errors` argument to `cor_phylo` must be NULL, a list, ",
               "or matrix.")
  }
  
  me_mat <- process_cov_me_list(meas_errors, variate_names, phy_order,
                                data, "meas_errors")
  cnames <- names(me_mat)
  me_mat <- do.call(cbind, me_mat)
  colnames(me_mat) <- cnames
  # (already ordered the same as the phylogeny by `process_cov_me_list`)
  
  return(me_mat)
}


# Input with which the model cannot be fitted, with errors that say what is wrong: infinite values,
# variates or covariates that are linear combinations of others, and covariance matrices of the
# phylogeny (tree: from a phylogeny) that are singular, e.g. with tips joined by branches of length zero
cp_check_input <- function(X, U, M, Vphy, tree) {
  if (any(!is.finite(X)) || any(!is.finite(M)) || any(!is.finite(unlist(U)))) {
    phyr_abort("In `cor_phylo`, the variates, covariates and measurement errors must not have infinite values ",
               "(e.g. log(0)).")
  }
  # the names of the columns of Z that are linear combinations of the previous ones and a constant
  aliased <- function(Z) {
    qr.Z <- qr(cbind(1, scale(Z)))
    if (qr.Z$rank > ncol(Z)) return(NULL)
    colnames(Z)[qr.Z$pivot[(qr.Z$rank + 1):(ncol(Z) + 1)] - 1]
  }
  bad <- aliased(X)
  if (length(bad)) {
    phyr_abort("In `cor_phylo`, the variates must not be linear combinations of each other (e.g. the same variate ",
               "twice, or in two units): remove ", paste(bad, collapse = ", "), ".")
  }
  for (i in seq_along(U)) {
    bad <- if (!cp_no_covariates(U[[i]])) aliased(U[[i]])
    if (length(bad)) {
      phyr_abort("In `cor_phylo`, the covariates of ", names(U)[i], " must not be linear combinations of each other: ",
                 "remove ", paste(bad, collapse = ", "), ".")
    }
  }
  # (species separated by tiny branches are fine: only matrices that are singular up to rounding)
  if (!pglmm_is_pd(Vphy, tol = 1e-15)) {
    phyr_abort(pglmm_cov_problem(Vphy, "`phy`", tree = tree))
  }
  invisible(NULL)
}

# A variate without covariates has a column of zeros without a name.
cp_no_covariates <- function(u) {
  ncol(u) == 1 && is.null(colnames(u)) && all(u == 0)
}

# Constant covariates (confounded with the intercept of their variate; the
# fitting code leaves them out) are dropped, with a message.
cp_drop_constant_covariates <- function(U) {
  dropped <- character(0)
  for (i in seq_along(U)) {
    u <- U[[i]]
    if (cp_no_covariates(u)) next
    const <- apply(u, 2, function(z) all(z == z[1]))
    if (any(const)) {
      dropped <- c(dropped, paste0(names(U)[i], ": ", colnames(u)[const]))
      U[[i]] <- if (all(const)) matrix(0, nrow(u), 1) else u[, !const, drop = FALSE]
    }
  }
  if (length(dropped)) {
    phyr_inform("Constant covariates were dropped (they are confounded with the intercepts): ",
                paste(dropped, collapse = ", "), ".")
  }
  U
}

#' Get row names for output based on variate names and list of covariate(s).
#'
#' @inheritParams variate_names process_cov_me_list
#' @inheritParams U cor_phylo_cpp
#'
#' @return A vector of row names.
#' 
#' @noRd
#'
cp_get_row_names <- function(variate_names, U) {
  
  cov_names <- lapply(U, colnames)
  names(cov_names) <- variate_names
  
  row_names <- lapply(variate_names,
                      function(n) {
                        uu <- cov_names[[n]]
                        paste(n, c("0", uu), sep = "_")
                      })
  row_names <- c(row_names, recursive = TRUE)
  
  return(row_names)
}






# ================================================================================*
# ================================================================================*

# Simulating data -----

# ================================================================================*
# ================================================================================*

#' Simulate `p` correlated variates (with phylogenetic signal) from `n` species.
#' 
#' Inner function used for testing. Can also incorporate covariates.
#' 
#' @param n Number of species.
#' @param Rs vector of the correlations between variates.
#' @param d `p`-length vector of variate phylogenetic signals.
#' @param M `n` x `p` matrix of variate measurement errors by species. Set this column
#'   to zero for no measurement error.
#' @param X_means A list of means for the variates. Defaults to 0 for all.
#' @param X_sds A list of standard deviations for the variates. Defaults to 1 for all.
#' @param U_means A list of means for the covariates. Make a parameter's item in 
#'   this list `NULL` to make it not have a covariate.
#' @param U_sds A list of standard deviations for the covariates.
#'   Make a parameter's item in this list `NULL` to make it not have a covariate.
#' @param B `p`-length list of covariate coefficients for each variate. Leave empty
#'   as for `U_means` and `U_sds`.
#' 
#' 
#' @noRd
#' 
sim_cor_phylo_variates <- function(n, Rs, d, M, X_means, X_sds, U_means, U_sds, B) {
  
  p <- length(d)
  
  if (missing(X_means)) X_means <- rep(0, p)
  if (missing(X_sds)) X_sds <- rep(1, p)
  
  stopifnot(length(Rs) == sum(1:(p-1)))
  stopifnot(length(d) == p)
  stopifnot(nrow(M) == n & ncol(M) == p)
  stopifnot(length(X_means) == p)
  stopifnot(length(X_sds) == p)
  stopifnot(length(U_means) == p)
  stopifnot(length(U_sds) == p)
  stopifnot(length(B) == p)
  
  R <- diag(p)
  R[upper.tri(R)] <- Rs
  R[lower.tri(R)] <- t(R)[lower.tri(R)]
  
  phy <- ape::rcoal(n, tip.label = 1:n)
  
  Vphy <- ape::vcv(phy)
  Vphy <- Vphy/max(Vphy)
  Vphy <- Vphy/exp(determinant(Vphy)$modulus[1]/n)
  
  tau <- diag(Vphy) - Vphy # (the height of the species of the row)
  cov.mat <- matrix(0, nrow = p * n, ncol = p * n)
  for (i in 1:p) for (j in 1:p) {
    dd <- d[i] * d[j]
    # ((1 - dd^Vphy) / (1 - dd), which is Vphy when dd = 1)
    S <- if (dd == 1) Vphy else if (dd > 0) expm1(log(dd) * Vphy) / expm1(log(dd)) else 1 - dd^Vphy
    Cd <- d[i]^tau * d[j]^t(tau) * S
    cov.mat[(n * (i - 1) + 1):(i * n), (n * (j - 1) + 1):(j * n)] <- R[i, j] * Cd
  }
  MM <- matrix(M^2, ncol = 1)
  V <- cov.mat + diag(as.numeric(MM))
  
  iD <- t(chol(V))
  
  U <- rep(list(NULL), p)
  for (i in 1:p) {
    if (!is.null(U_means[[i]])) {
      if (length(U_means[[i]]) != length(U_sds[[i]])) {
        phyr_abort("\nAll U_means items should have same length as corresponding item in ",
                   "U_sds")
      }
      U[[i]] <- matrix(0, n, length(U_means[[i]]))
      for (j in 1:length(U_means[[i]])) {
        Uij <- rnorm(n)
        Uij <- (Uij - mean(Uij)) / sd(Uij)
        Uij <- Uij * U_sds[[i]][j]
        Uij <- Uij + U_means[[i]][j]
        U[[i]][,j] <- Uij
      }
    }
  }
  
  XX <- iD %*% rnorm(p * n)
  X_rnd <- matrix(XX, n, p)
  X <- matrix(0, n, p)
  
  for (i in 1:p) {
    if (!is.null(U[[i]])) {
      if (ncol(U[[i]]) != length(B[[i]])) {
        phyr_abort("\nAll B items should have same length as number of columns in ",
                   "corresponding matrix of U")
      }
      # Adding effect(s) of U[[i]]:
      for (j in 1:ncol(U[[i]])) {
        b1 <- B[[i]][j]
        x <- U[[i]][,j]
        X[,i] <- X[,i] + b1 * x - b1 * mean(x)
      }
    }
    # Adding noise:
    X[,i] <- X[,i] + X_rnd[,i]
    # Setting mean to zero:
    X[,i] <- X[,i] - mean(X[,i])
    # Setting SD to specified value:
    X[,i] <- X[,i] * X_sds[i] / sd(X[,i])
    # Setting mean to specified value:
    X[,i] <- X[,i] + X_means[i]
  }
  
  # Combining to one data frame:
  data_df <- data.frame(species = phy$tip.label)
  for (i in 1:p) {
    data_df[,paste0("par", i)] <- X[,i]
    if (!is.null(U[[i]])) {
      for (j in 1:ncol(U[[i]])) {
        data_df[, paste0("cov", i, letters[j])] <- U[[i]][,j]
      }
    }
    if (any(M[,i] != 0)) {
      data_df[, paste0("se", i)] <- M[,i]
    }
  }
  
  return(list(phy = phy, data = data_df, iD = iD, B = B))
}







# ================================================================================*
# ================================================================================*

# Main function -----

# ================================================================================*
# ================================================================================*




#' Correlations among multiple variates with phylogenetic signal
#' 
#' This function calculates Pearson correlation coefficients for multiple continuous
#' variates that may have phylogenetic signal, allowing users to specify measurement
#' error as the standard error of variate values at the tips of the phylogenetic tree.
#' Phylogenetic signal for each variate is estimated from the data assuming that variate
#' evolution is given by an Ornstein-Uhlenbeck process.  Thus, the function allows the
#' estimation of phylogenetic signal in multiple variates while incorporating
#' correlations among variates. It is also possible to include independent variables
#' (covariates) for each variate to remove possible confounding effects.
#' `cor_phylo` returns the correlation matrix for variate values, estimates
#' of phylogenetic signal for each variate, and regression coefficients for
#' independent variables affecting each variate.
#' 
#' 
#' 
#' @section Walkthrough:
#' For the case of two variables, the function estimates parameters for the model of
#' the form, for example,
#' 
#' \deqn{X[1] =  B[1,0] + B[1,1] * u[1,1] + \epsilon[1]}
#' \deqn{X[2] =  B[2,0] + B[2,1] * u[2,1] + \epsilon[2]}
#' \deqn{\epsilon ~ Gaussian(0, V) }
#' 
#' where \eqn{B[1,0]}, \eqn{B[1,1]}, \eqn{B[2,0]}, and \eqn{B[2,1]} are regression 
#' coefficients, and \eqn{V} is a variance-covariance matrix containing the correlation 
#' coefficient r, parameters of the OU process \eqn{d1} and \eqn{d2}, and diagonal 
#' matrices \eqn{M1} and \eqn{M2} of measurement standard errors for \eqn{X[1]} and 
#' \eqn{X[2]}. The matrix \eqn{V} is \eqn{2n x 2n}, with \eqn{n x n} blocks given by
#' 
#' \deqn{V[1,1] = C[1,1](d1) + M1}
#' \deqn{V[1,2] = C[1,2](d1,d2)}
#' \deqn{V[2,1] = C[2,1](d1,d2)}
#' \deqn{V[2,2] = C[2,2](d2) + M2}
#' 
#' where \eqn{C[i,j](d1,d2)} are derived from `phy` under the assumption of joint 
#' OU evolutionary processes for each variate (see Zheng et al. 2009). This formulation 
#' extends in the obvious way to more than two variates.
#'
#' With \eqn{h} the height of the most recent common ancestor of species k and l above
#' the root, and \eqn{t_k}{t[k]} and \eqn{t_l}{t[l]} the lengths of the branches from
#' it to each of them, element (k, l) of \eqn{C[i,j]} is
#' \deqn{r_{ij} d_i^{t_k} d_j^{t_l} (1 - (d_i d_j)^h) / (1 - d_i d_j)}{r[i,j] d[i]^t[k] d[j]^t[l] (1 - (d[i] d[j])^h) / (1 - d[i] d[j])}
#' (when \eqn{d_i d_j = 1}{d[i] d[j] = 1}, the ratio is \eqn{h}{h}; with \eqn{d_i = d_j = 1}{d[i] = d[j] = 1},
#' the element is then \eqn{r_{ij} h}{r[i,j] h}, Brownian motion), as in
#' Zheng et al. (2009). It is the covariance of a process in steps of one unit of time,
#' applied to branches of any length (`phy` is scaled so that the determinant of its
#' covariance matrix is one). For heights less than one unit and very different
#' values of \eqn{d}, it may not be a valid covariance matrix for some strong correlations;
#' these values of the parameters are not allowed in the fit, and the estimates of the
#' correlations can then be limited by it.
#' 
#'
#' @param variates A formula or a matrix specifying variates between which correlations
#'   are being calculated.
#'   The formula should be one-sided of the form `~ A + B + C` for variate vectors
#'   `A`, `B`, and `C` that are present in `data`.
#'   In the matrix case, the matrix must have `n` rows and `p` columns (for `p` variates);
#'   if the matrix columns aren't named, `cor_phylo` will name them `par_1 ... par_p`.
#' @param species A one-sided formula implicating the variable inside `data`
#'   representing species, or a vector directly specifying the species.
#'   If a formula, it must be of the form `~ spp` for the `spp` object containing
#'   the species information inside `data`.
#'   If a vector, it gives the species of each row of the variates, and it will be
#'   coerced to a character vector like `phy`'s tip labels. All species must be in
#'   `phy`; tips of `phy` without data are dropped with a message.
#' @param phy Either a phylogeny of class `phylo` or a prepared variance-covariance
#'   matrix (symmetric, with the species as row and column names).
#'   If it is a phylogeny, we will coerce tip labels to a character vector, and
#'   convert it to a variance-covariance matrix assuming Brownian motion evolution.
#'   We will also standardize all var-cov matrices to have determinant of one.
#'   Species of the phylogeny (or rows and columns of the matrix) without data are dropped,
#'   with a message. The root of a phylogeny is then the common ancestor of the species
#'   with data, and the intercepts are the values there, while a matrix keeps the original root: the
#'   standard errors of the intercepts can differ.
#' @param covariates A list specifying covariate(s) for each variate.
#'   The list can contain only two-sided formulas or matrices.
#'   Formulas should be of the typical form: `y ~ x1 + x2` or `y ~ x1 * x2`.
#'   If using a list of matrices, each item must be named (e.g.,
#'   `list(y = matrix(...))` specifying variate `y`'s covariates).
#'   If the matrix columns aren't named, `cor_phylo` will name them `cov_1 ... cov_q`,
#'   where `q` is the total number of covariates for all variates.
#'   Having factor covariates is not supported. Constant covariates (confounded with the
#'   intercepts) are dropped, with a message.
#'   Defaults to `NULL`, which indicates no covariates.
#' @param meas_errors A list or matrix containing standard errors for each variate.
#'   If a list, it must contain only two-sided formulas like those for `covariates`
#'   (except that you can't have multiple measurement errors for a single variate).
#'   You can additionally pass an `n`-row matrix with column names
#'   corresponding to the associated variate names.
#'   Defaults to `NULL`, which indicates no measurement errors.
#' @param data An optional data frame, list, or environment that contains the
#'   variables in the model. By default, variables are taken from the environment
#'   from which `cor_phylo` was called.
#' @param REML Whether REML (versus ML) should be used for model fitting.
#'   Defaults to `TRUE`.
#' @param method Method of optimization using `nlopt` or \code{\link[stats]{optim}}.
#'   Options include `"lbfgs"`, `"bobyqa"`, `"nelder-mead-nlopt"`, `"subplex"`,
#'   `"nelder-mead-r"`, and `"sann"`.
#'   The first four are carried out by `nlopt`, and the latter two by
#'   \code{\link[stats]{optim}}. `"lbfgs"` uses the analytic gradient of the
#'   log-likelihood; the others are derivative-free.
#'   See \url{https://nlopt.readthedocs.io/en/latest/NLopt_Algorithms/} for information
#'   on the `nlopt` algorithms.
#'   Defaults to `"lbfgs"` (previously `"bobyqa"`, and before that `"nelder-mead-r"`).
#' @param restart Logical: after `method` converges, restart the optimizer from
#'   its solution, alternating between another method (`"nelder-mead-r"` for
#'   `"bobyqa"`, `"bobyqa"` for the others) and `method`, until the
#'   log-likelihood improves by less than `rel_tol` (relative). The optimizers
#'   can stop far from the optimum on the ridges of this likelihood, and a
#'   restart resets them: e.g. with 500 species, `"nelder-mead-r"` alone stopped at a
#'   log-likelihood 56 units below the optimum in a simulation, and `"bobyqa"`
#'   alone with a correlation of 0.08 instead of 0.46 in another, while both
#'   reached it with restarts. Also used for bootstrap replicates.
#'   `FALSE` runs `method` once, as before. Defaults to `TRUE`.
#' @param no_corr A single logical for whether to make all correlations zero.
#'   Running `cor_phylo` with `no_corr = TRUE` is useful for comparing it to the same
#'   model run with correlations != 0.
#'   Defaults to `FALSE`.
#' @param constrain_d If `constrain_d` is `TRUE`, the estimates of `d` are 
#'   constrained to be between `lower_d` and 1: the estimates without the constraint if they
#'   are at most 1, and otherwise the maximum of the likelihood with some of them at 1. This can make estimation more stable and 
#'   can be tried if convergence is problematic. This does not necessarily lead to 
#'   loss of generality of the results, because before using `cor_phylo`, 
#'   branch lengths of `phy` can be transformed so that the "starter" tree
#'   has strong phylogenetic signal.
#'   Defaults to `FALSE`.
#' @param lower_d Lower bound on the phylogenetic signal parameter:
#'   \eqn{d}{d} is estimated as `lower_d + exp(par)`, so that
#'   it cannot go below `lower_d` (the likelihood keeps increasing as \eqn{d}{d} goes to
#'   zero for data without phylogenetic signal). Defaults to `1e-7`.
#' @param rel_tol A control parameter dictating the relative tolerance for convergence 
#'   in the optimization. Defaults to `1e-6`.
#' @param max_iter A control parameter dictating the maximum number of iterations 
#'   in the optimization. Defaults to \code{1000}.
#' @param sann_options A named list containing the control parameters for SANN
#'   minimization.
#'   This is only relevant if `method == "sann"`.
#'   This list can only contain the names `"maxit"`, `"temp"`, and/or `"tmax"`,
#'   which will control the maximum number of iterations,
#'   starting temperature, and number of function evaluations at each temperature,
#'   respectively.
#'   Defaults to `NULL`, which results in `maxit = 1000`, `temp = 1`, and `tmax = 1`.
#'   Note that these are different from the defaults for \code{\link[stats]{optim}}.
#' @param verbose If `TRUE`, the model `logLik` and running estimates of the
#'   correlation coefficients and values of `d` are printed each iteration
#'   during optimization. Defaults to `FALSE`.
#' @param rcond_threshold Threshold for the reciprocal condition number of two
#'   matrices inside the log likelihood function. 
#'   Increasing this threshold makes the optimization process more strongly
#'   "bounce away" from badly conditioned matrices and can help with convergence
#'   and with estimates that are nonsensical. With species separated by tiny branches, the
#'   matrices at the maximum of the likelihood are badly conditioned themselves, and a threshold
#'   above their values stops the optimizer far from it.
#'   Defaults to `1e-16` (`1e-10` in earlier versions).
#' @param boot Number of parametric bootstrap replicates. Defaults to `0`.
#' @param keep_boots Character specifying when to output data (convergence codes
#'   and simulated variate data) from bootstrap replicates.
#'   This is useful for troubleshooting when one or more bootstrap replicates
#'   fails to converge or outputs ridiculous results.
#'   Setting this to `"all"` keeps all `boot` parameter sets,
#'   `"fail"` keeps sets from replicates that failed to converge,
#'   and `"none"` keeps no sets.
#'   Defaults to `"fail"`.
#' @param ncores Number of cores to fit the bootstrap replicates with: forked
#'   processes on Linux, R sessions started for the call on macOS and Windows.
#'   With one core, a plan of the future package is used if one is set (e.g.
#'   `future::plan("multisession")`, with future.apply installed). The default
#'   is `getOption("phyr.ncores", 1)`. The simulated data are drawn before the
#'   replicates are fitted, so that the results are the same however they are
#'   run.
#'
#' @return `cor_phylo` returns an object of class `cor_phylo`:
#'   \item{`call`}{The matched call.}
#'   \item{`corrs`}{The `p` x `p` matrix of correlation coefficients.}
#'   \item{`d`}{Values of `d` from the OU process for each variate.}
#'   \item{`B`}{A matrix of regression-coefficient estimates, SE, Z-scores, and P-values,
#'     respectively. Rownames indicate which coefficient it refers to.}
#'   \item{`B_cov`}{Covariance matrix for regression coefficients.}
#'   \item{`logLik`}{The log likelihood for either the restricted likelihood
#'     (\code{REML = TRUE}) or the overall likelihood (\code{REML = FALSE}) of the data.
#'     The restricted likelihood is the likelihood integrated over
#'     the coefficients, as in [pglmm()], `lme4` and `nlme`; versions of phyr before 1.5.0
#'     (and `ape::corphylo()`) added \eqn{\log(p(n-1))/2}{log(p (n - 1)) / 2} to it.
#'     The model is fitted to the standardized variates (and covariates), and the
#'     log-likelihood is converted to the units of the data, so that it can be compared
#'     with that of other models of the data; in earlier versions, it was that of the
#'     standardized variates (as in `ape::corphylo()`).}
#'   \item{`AIC`}{AIC for either the restricted likelihood (\code{REML = TRUE}) or the
#'     overall likelihood (\code{REML = FALSE}).}
#'   \item{`BIC`}{BIC for either the restricted likelihood (\code{REML = TRUE}) or the
#'     overall likelihood (\code{REML = FALSE}), with a penalty of \eqn{\log(n)}{log(n)}
#'     per parameter (\eqn{\log(n/\pi)}{log(n / pi)} before phyr 1.9.7, as in
#'     `ape::corphylo()`).}
#'   \item{`niter`}{Number of iterations the optimizer used (in all runs, with
#'     `restart = TRUE`).}
#'   \item{`convcode`}{Convergence code for the optimizer.
#'     This number is \code{0} on success and positive on failure. With
#'     `restart = TRUE`, it is \code{0} if the last restart converged without
#'     improving the fit, and otherwise the code of the best fit.
#'     \describe{
#'       \item{1}{iteration limit reached}
#'       \item{2}{generic failure code (nlopt optimizers only).}
#'       \item{3}{invalid arguments (nlopt optimizers only).}
#'       \item{4}{out of memory (nlopt optimizers only).}
#'       \item{5}{roundoff errors limited progress (nlopt optimizers only).}
#'       \item{6}{user-forced termination (nlopt optimizers only).}
#'       \item{10}{degeneracy of the Nelder-Mead simplex (\code{stats::optim} only).}
#'     }
#'     For more information on the nlopt return codes, see
#'     \url{https://nlopt.readthedocs.io/en/latest/NLopt_Reference/#return-values}.}
#'   \item{`rcond_vals`}{Reciprocal condition numbers for two matrices inside
#'     the log likelihood function. These are provided to potentially help guide
#'     the changing of the `rcond_threshold` parameter. 
#'     If they are listed as `NaN`, then one or more of the matrices contains
#'     `NA` before being passed through the `rcond` function.}
#'   \item{`bootstrap`}{A list of bootstrap output, which is simply `list()` if
#'     `boot = 0`. If `boot > 0`, then the list contains fields for 
#'     estimates of correlations (`corrs`), phylogenetic signals (`d`),
#'     coefficients (`B0`), and coefficient covariances (`B_cov`), plus 
#'     a vector of convergence codes (`convcodes`).
#'     Depending on the value of `keep_boots`, this list may also contain a 
#'     list of matrices containing the bootstrapped parameter sets (`mats`).
#'     If `keep_boots == "fail"`, then `mats` will contain a `<0 x 0 matrix>` 
#'     for rep(s) that succeed. With `mats`, it also contains the inputs of the fit
#'     (`inputs`), used by [refit_boots()].
#'     To view bootstrapped confidence intervals, use `boot_ci`.}
#'   \item{`settings`}{A list of the settings of the fit (`REML`, `method`, `no_corr`,
#'     `constrain_d`, `lower_d`, `rel_tol`, `max_iter`, `restart`, `sann_options`,
#'     `verbose`, `rcond_threshold`, `boot`, `keep_boots`).}
#' 
#' @export
#'
#' @examples
#' 
#' 
#' ## Simple example using data without correlations or phylogenetic
#' ## signal. This illustrates the structure of the input data.
#' 
#' set.seed(10)
#' phy <- ape::rcoal(10, tip.label = 1:10)
#' data_df <- data.frame(
#'     species = phy$tip.label,
#'     # variates:
#'     par1 = rnorm(10),
#'     par2 = rnorm(10),
#'     par3 = rnorm(10),
#'     # covariate for par2:
#'     cov2 = rnorm(10, mean = 10, sd = 4),
#'     # measurement error for par1 and par2, respectively:
#'     se1 = 0.2,
#'     se2 = 0.4
#' )
#' data_df$par2 <- data_df$par2 + 0.5 * data_df$cov2
#' 
#' 
#' cp <- cor_phylo(variates = ~ par1 + par2 + par3,
#'                 covariates = list(par2 ~ cov2),
#'                 meas_errors = list(par1 ~ se1, par2 ~ se2),
#'                 species = ~ species,
#'                 phy = phy,
#'                 data = data_df)
#' 
#' # If you've already created matrices/lists...
#' X <- as.matrix(data_df[,c("par1", "par2", "par3")])
#' U <- list(par2 = cbind(cov2 = data_df$cov2))
#' M <- cbind(par1 = data_df$se1, par2 = data_df$se2)
#' 
#' # ... you can also use those directly
#' # (notice that I'm inputting an object for `species`
#' # because I omitted `data`):
#' cp2 <- cor_phylo(variates = X, species = data_df$species,
#'                  phy = phy, covariates = U,
#'                  meas_errors = M)
#' 
#' 
#' 
#' @references Zheng, L., A. R. Ives, T. Garland, B. R. Larget, Y. Yu, and K. F. Cao.
#'     2009. New multivariate tests for phylogenetic signal and trait correlations 
#'     applied to ecophysiological phenotypes of nine \emph{Manglietia} species.
#'     \emph{Functional Ecology} \bold{23}:1059--1069.
#' @author Anthony R. Ives, Lucas A. Nell
#' @keywords regression
#' 
#' 
#' 
#' @usage cor_phylo(variates, species, phy,
#'           covariates = NULL, 
#'           meas_errors = NULL,
#'           data = sys.frame(sys.parent()),
#'           REML = TRUE, 
#'           method = c("lbfgs", "bobyqa", "nelder-mead-r",
#'               "subplex", "nelder-mead-nlopt", "sann"),
#'           no_corr = FALSE,
#'           constrain_d = FALSE,
#'           lower_d = 1e-7,
#'           rel_tol = 1e-6,
#'           max_iter = 1000,
#'           restart = TRUE,
#'           sann_options = NULL,
#'           verbose = FALSE,
#'           rcond_threshold = 1e-16,
#'           boot = 0,
#'           keep_boots = c("fail", "none", "all"),
#'           ncores = getOption("phyr.ncores", 1L))
#' 
cor_phylo <- function(variates, 
                      species,
                      phy,
                      covariates = NULL,
                      meas_errors = NULL,
                      data = sys.frame(sys.parent()),
                      REML = TRUE, 
                      method = c("lbfgs", "bobyqa", "nelder-mead-r", "subplex",
                                 "nelder-mead-nlopt", "sann"),
                      no_corr = FALSE,
                      constrain_d = FALSE,
                      lower_d = 1e-7,
                      rel_tol = 1e-6, 
                      max_iter = 1000, 
                      restart = TRUE,
                      sann_options = NULL,
                      verbose = FALSE,
                      rcond_threshold = 1e-16,
                      boot = 0,
                      keep_boots = c("fail", "none", "all"),
                      ncores = getOption("phyr.ncores", 1L)) {
  
  if (rel_tol <= 0) {
    phyr_abort("\nIn `cor_phylo`, the `rel_tol` argument must be > 0")
  }

  sann <- c(maxit = 1000, temp = 1, tmax = 1)
  if (!is.null(sann_options)) {
    if (!inherits(sann_options, "list")) {
      phyr_abort("\nThe `sann_options` argument to `cor_phylo` must be a list.")
    } else if (is.null(names(sann_options))) {
      phyr_abort("\nThe `sann_options` argument to `cor_phylo` must be a named list.")
    } else if (any(!names(sann_options) %in% names(sann))) {
      phyr_abort("\nThe `sann_options` argument to `cor_phylo` must be a list with only ",
                 "the following names: \"maxit\", \"temp\", and/or \"tmax\".")
    }
    for (n in names(sann_options)) sann[n] <- sann_options[[n]]
  }

  keep_boots <- match.arg(keep_boots, c("fail", "none", "all"))
  
  method <- match.arg(method, c("lbfgs", "bobyqa", "nelder-mead-r", "subplex",
                                "nelder-mead-nlopt", "sann"))

  for (log_par in c("REML", "no_corr", "constrain_d", "verbose", "restart")) {
    lp <- get(log_par)
    if (!is.logical(lp) || length(lp) != 1 || is.na(lp)) {
      phyr_abort("In `cor_phylo`, the `", log_par, "` argument must be TRUE or FALSE.")
    }
  }
  if (constrain_d && lower_d >= 1) phyr_abort("In `cor_phylo`, `lower_d` must be less than 1 with constrain_d = TRUE.")
  # the settings of the fit, used by print() and refit_boots()
  settings <- list(REML = REML, method = method, no_corr = no_corr,
                   constrain_d = constrain_d, lower_d = lower_d, rel_tol = rel_tol,
                   max_iter = max_iter, restart = restart, sann_options = as.list(sann),
                   verbose = verbose, rcond_threshold = rcond_threshold, boot = boot,
                   keep_boots = keep_boots)

  call_ <- match.call()
  # So it doesn't show the whole function if using do.call:
  if (call_[1] != as.call(quote(cor_phylo()))) {
    call_[1] <- as.call(quote(cor_phylo()))
  }
  
  Vphy <- get_Vphy(phy)

  spp_vec <- cp_get_species(species, data, Vphy)
  # tips of the phylogeny without data are dropped
  extra <- setdiff(rownames(Vphy), spp_vec)
  if (length(extra)) {
    phyr_inform(length(extra), " species of the phylogeny without data ",
                if (length(extra) > 1) "were" else "was", " dropped: ",
                paste(utils::head(extra, 5), collapse = ", "), if (length(extra) > 5) ", ...", ".")
    Vphy <- if (inherits(phy, "phylo")) {
      get_Vphy(ape::keep.tip(phy, spp_vec))
    } else {
      keep <- rownames(Vphy) %in% spp_vec
      Vphy[keep, keep, drop = FALSE]
    }
  }
  
  phy_order <- match(rownames(Vphy), spp_vec)
  X <- extract_variates(variates, phy_order, data)
  variate_names <- colnames(X)
  U <- extract_covariates(covariates, phy_order, variate_names, data)
  M <- extract_meas_errors(meas_errors, phy_order, variate_names, data)
  # Check for NAs:
  if (sum(is.na(X)) > 0) {
    phyr_abort("\nIn `cor_phylo`, no NAs allowed in `variates`.")
  }
  if (any(sapply(U, function(x) sum(is.na(x)) > 0))) {
    phyr_abort("\nIn `cor_phylo`, no NAs allowed in `covariates`.")
  }
  if (sum(is.na(M)) > 0) {
    phyr_abort("\nIn `cor_phylo`, no NAs allowed in `meas_errors`.")
  }
  const <- apply(X, 2, function(z) all(z == z[1]))
  if (any(const)) {
    phyr_abort("In `cor_phylo`, the variates must not be constant: ",
               paste(variate_names[const], collapse = ", "), ".")
  }
  if (any(M < 0)) {
    phyr_abort("In `cor_phylo`, the measurement errors (standard errors) must not be negative.")
  }
  U <- cp_drop_constant_covariates(U)
  cp_check_input(X, U, M, Vphy, inherits(phy, "phylo"))

  # `cor_phylo_cpp` returns a list with the following objects:
  # corrs, d, B, (previously B, B_se, B_zscore, and B_pvalue),
  #     B_cov, logLik, AIC, BIC
  output <- cor_phylo_cpp(X, U, M, Vphy, REML, constrain_d, lower_d, verbose,
                          rcond_threshold, rel_tol, max_iter, method, no_corr, 
                          sann, restart)
  # Taking care of row and column names:
  colnames(output$corrs) <- rownames(output$corrs) <- variate_names
  rownames(output$d) <- variate_names
  colnames(output$d) <- "d"
  rownames(output$B) <- cp_get_row_names(variate_names, U)
  colnames(output$B) <- c("Estimate", "SE", "Z-score", "P-value")
  colnames(output$B_cov) <- rownames(output$B_cov) <- cp_get_row_names(variate_names, U)
  
  if (boot > 0) {
    # the normal deviates of all the replicates, drawn here (as by the
    # replicates in turn) so that the replicates draw no random numbers
    rnd <- matrix(rnorm(nrow(Vphy) * ncol(X) * boot), ncol = boot)
    # (simulated annealing draws random numbers: a seed for each replicate, so that the
    # results do not depend on how the replicates are run)
    seeds <- if (method == "sann") sample.int(.Machine$integer.max, boot)
    .boot_fun <- function(i) {
      if (!is.null(seeds)) set.seed(seeds[i], kind = "default", normal.kind = "default", sample.kind = "default")
      .rnd_vec <- rnd[, i]
      .bo <- one_boot_cpp(.rnd_vec,
                          output$min_par, output$B, output$d, keep_boots,
                          X, U, M, Vphy, REML, constrain_d, lower_d, verbose,
                          rcond_threshold, rel_tol, max_iter, method, no_corr, 
                          sann, restart)
      return(.bo)
    }
    if (!is.null(seeds)) {
      # (the state of the generator after the call: as if only the seeds were drawn)
      random.state <- list(kind = RNGkind(), seed = get(".Random.seed", envir = globalenv()))
      on.exit({
        do.call(RNGkind, as.list(random.state$kind))
        assign(".Random.seed", random.state$seed, envir = globalenv())
      }, add = TRUE)
    }
    boot_list <- phyr_lapply(seq_len(boot), .boot_fun, ncores = ncores)
    failed <- vapply(boot_list, inherits, TRUE, what = "try-error")
    if (any(failed)) {
      phyr_abort("The fit of a bootstrap replicate failed: ", trimws(as.character(boot_list[[which(failed)[1]]])))
    }
    
    output$bootstrap <- organize_boots(boot_list)
    
    if (keep_boots == "none") {
      output$bootstrap$mats <- NULL
    } else {
      # the inputs (in the order of the phylogeny) for refit_boots()
      output$bootstrap$inputs <- list(X = X, U = U, M = M, Vphy = Vphy,
                                      phy_order = phy_order)
      # Ordering output matrices back to original order (bc they were previously
      # reordered based on the phylogeny)
      order_ <- match(spp_vec, rownames(Vphy))
      for (i in 1:length(output$bootstrap$mats)) {
        if (nrow(output$bootstrap$mats[[i]]) > 0) {
          output$bootstrap$mats[[i]] <-
            output$bootstrap$mats[[i]][order_, , drop = FALSE]
        }
      }
    }
    
  }


  # This was only useful to pass between `cor_phylo_cpp` and `one_boot_cpp`.
  # It'll just be confusing outside that context.
  output$min_par <- NULL
  
  output <- c(output, list(settings = settings, call = call_))
  class(output) <- "cor_phylo"
  
  return(output)
}






#' Refit bootstrap replicates that failed to converge in a call to `cor_phylo`
#'
#' This function is to be called on a `cor_phylo` object if one or more bootstrap
#' replicates fail to converge.
#' It allows the user to change parameters for the optimizer to get it to converge.
#' One or more of the resulting `cp_refits` object(s) can be supplied to
#' `boot_ci` along with the original `cor_phylo` object to calculate confidence 
#' intervals from only bootstrap replicates that converged.
#' 
#'
#' @param cp_obj The original `cor_phylo` object that was bootstrapped.
#' @param inds Vector of indices indicating the bootstraps you want to refit.
#'     This is useful if you want to try refitting only a portion of bootstrap
#'     replicates.
#'     By passing `NULL`, it refits all bootstrap replicates present in 
#'     `cp_obj$bootstrap$mats`.
#'     If, in the original call to `cor_phylo`, `keep_boots` was set to
#'     `"fail"`, then any successful replicates cannot be refit here.
#'     An error will be thrown if you use `inds` to request a successful rep
#'     to be refit when `keep_boots` was set to `"fail"`.
#'     Any bootstrap replicates not present in `inds` will have `NA` in the output
#'     object.
#'     Defaults to `NULL`.
#' @param ... Arguments that should be changed from the original call to `cor_phylo`
#'     (settings such as `method`, `max_iter` or `rel_tol`; not the data).
#'     The other settings are those of the original fit.
#'     The `boot` argument is always set to `0` for refits because you don't want
#'     to bootstrap your bootstraps.
#'
#' @return A `cp_refits` object, which is a list of `cor_phylo` objects
#'     corresponding to each matrix in `<original cor_phylo object>$bootstrap$mats`.
#'
#' @examples
#' set.seed(1)
#' phy <- ape::rcoal(30, tip.label = paste0("t", 1:30))
#' d <- data.frame(species = phy$tip.label, a = rnorm(30), b = rnorm(30))
#' cp <- cor_phylo(~ a + b, ~ species, phy, data = d, boot = 5, keep_boots = "all")
#' # refit replicates (e.g. those that did not converge) with other settings
#' refit_boots(cp, inds = 1:2, method = "bobyqa")
#' @export
#'
refit_boots <- function(cp_obj, inds = NULL, ...) {
  
  if (!inherits(cp_obj, "cor_phylo")) {
    phyr_abort("\nFunction refit_boots only applies to `cor_phylo` objects.")
  }
  if (length(cp_obj$bootstrap) == 0) {
    phyr_abort("\nFunction refit_boots only applies to `cor_phylo` objects that ",
               "have been bootstrapped (i.e., called with boot > 0).")
  }
  if (is.null(cp_obj$bootstrap$mats)) {
    phyr_abort("\nFunction refit_boots only applies to `cor_phylo` objects that ",
               "have been bootstrapped with `keep_boots` = \"fail\" or \"all\".")
  }
  if (all(sapply(cp_obj$bootstrap$mats, nrow) == 0)) {
    phyr_abort("\nYou are trying to use `refit_boots` on a `cor_phylo` object that ",
               "was bootstrapped with `keep_boots` = \"fail\", but where none of ",
               "the replicates failed. Either run it again with `keep_boots` = ",
               "\"all\" or don't bother refitting any replicates. ",
               "There is no obvious need to.")
  }
  if (is.null(inds)) {
    # Only choose those reps where a simulated matrix was returned
    inds <- which(sapply(cp_obj$bootstrap$mats, nrow) > 0)
  } else {
    if (any(inds < 1) | any(inds > length(cp_obj$bootstrap$mats))) {
      phyr_abort("\nThe `inds` argument must only contain integers > 0 and <= ",
                 "length(cp_obj$bootstrap$mats)")
    }
    if (any(sapply(cp_obj$bootstrap$mats[inds], nrow) == 0)) {
      phyr_abort("\nThe `inds` argument must only refer to objects inside ",
                 "cp_obj$bootstrap$mats with >0 rows.")
    }
  }
  
  inputs <- cp_obj$bootstrap$inputs
  if (is.null(inputs) || is.null(cp_obj$settings)) {
    phyr_abort("This `cor_phylo` object was fitted with an older version of phyr: ",
               "please fit it again to use `refit_boots`.")
  }
  new_args <- list(...)
  inputs_args <- c("variates", "species", "phy", "covariates", "meas_errors", "data")
  if (any(names(new_args) %in% inputs_args)) {
    phyr_abort("In `refit_boots`, the arguments in `...` cannot change the data (",
               paste0("`", inputs_args, "`", collapse = ", "), ").")
  }
  # the settings of the original fit, with those in `...`; never bootstrapped
  settings <- utils::modifyList(cp_obj$settings, new_args)
  settings$boot <- 0
  settings$keep_boots <- NULL
  
  new_call <- cp_obj$call
  new_call$boot <- NULL
  new_call$keep_boots <- NULL
  for (x in names(new_args)) new_call[[x]] <- new_args[[x]]
  
  variate_names <- rownames(cp_obj$corrs)
  new_cps <- as.list(rep(NA, length(cp_obj$bootstrap$mats)))
  
  for (i in inds) {
    
    X <- cp_obj$bootstrap$mats[[i]][inputs$phy_order, , drop = FALSE]
    colnames(X) <- variate_names
    
    new_cps[[i]] <- do.call("cor_phylo",
                            c(list(variates = X, species = rownames(inputs$Vphy),
                                   phy = inputs$Vphy, covariates = inputs$U,
                                   meas_errors = inputs$M), settings))
    new_cps[[i]]$call <- new_call
  }
  
  class(new_cps) <- "cp_refits"
  
  return(new_cps)
}

#' @describeIn refit_boots prints `cp_refits` objects
#'
#' @param x an object of class \code{cp_refits}.
#' @param digits the number of digits to be printed.
#'
#' @export
#'
print.cp_refits <- function(x, digits = max(3, getOption("digits") - 3), ...) {
  if (length(x) == 0) {
    cat("< Empty refits to cor_phylo bootstraps >\n")
    return(invisible(x))
  }
  cat("< Refits to cor_phylo bootstraps >\n")
  cat(sprintf("* Total bootstraps: %i\n", length(x)))
  non_na <- which(sapply(x, inherits, what = "cor_phylo"))
  cat(sprintf("* Attempted refits: %i\n", length(non_na)))
  converged <- sapply(x, 
                      function(f) {
                        if (inherits(f, "cor_phylo")) return(f$convcode == 0)
                        return(FALSE)
                      })
  cat(sprintf("* Converged refits: %i\n", sum(converged)))
  if (length(non_na)) {
    cat("\nNew call:\n")
    cat(paste(trimws(deparse(x[[non_na[1]]]$call)), collapse = " "), "\n\n")
  }
  invisible(x)
}











#' Generic method to output bootstrap confidence intervals from an object
#'
#' Implemented only for `cor_phylo` objects thus far.
#'
#' @param mod A `cor_phylo` object.
#' @param ... Additional arguments.
#' @examples
#' set.seed(1)
#' phy <- ape::rcoal(30, tip.label = paste0("t", 1:30))
#' d <- data.frame(species = phy$tip.label, a = rnorm(30), b = rnorm(30))
#' cp <- cor_phylo(~ a + b, ~ species, phy, data = d, boot = 20)
#' boot_ci(cp)
#' @export
#' @return A list of confidence intervals.
#'
boot_ci <- function(mod, ...) {
  UseMethod("boot_ci")
}




#' @describeIn cor_phylo returns bootstrapped confidence intervals from a `cor_phylo` object
#' 
#' 
#' @param mod `cor_phylo` object that was run with the `boot` argument > 0.
#' @param refits One or more `cp_refits` objects containing refits of `cor_phylo`
#'     bootstrap replicates. These are used when the original fit did not converge.
#'     Multiple `cp_refits` objects should be input as a list.
#'     For a given bootstrap replicate, the original fit's estimates will be used
#'     when the fit converged.
#'     If multiple `cp_refits` objects are input and more than one converged for a given
#'     replicate, the estimates from the first `cp_refits` object that contains a converged
#'     fit for that replicate will be used.
#'     Defaults to `NULL`.
#' @param alpha Alpha used for the confidence intervals. Defaults to `0.05`.
#' @return `boot_ci` returns confidence intervals from the bootstrap replicates
#'   that converged (in the original fit or in `refits`): a list of confidence
#'   intervals with the following fields:
#'   \describe{
#'     \item{`corrs`}{
#'       Estimates of correlations.
#'       This is a matrix the values above the diagonal being the
#'       upper limits and values below being the lower limits.}
#'     \item{`d`}{Phylogenetic signals.}
#'     \item{`B0`}{Coefficient estimates.}
#'     \item{`B_cov`}{Coefficient covariances.}
#'   }
#' 
#' @export
#' 
boot_ci.cor_phylo <- function(mod, refits = NULL, alpha = 0.05, ...) {
  
  if (length(mod$bootstrap) == 0) {
    phyr_abort("\nThis `cor_phylo` object was not bootstrapped. ",
               "Please re-run with the `boot` argument set to >0. ",
               "We recommend >= 2000, but expect this to take 20 minutes or ",
               "longer.")
  }
  # Indices for failed convergences:
  fails <- which(mod$bootstrap$convcodes != 0)
  # Data to be estimated:
  corrs <- mod$bootstrap$corrs
  d <- mod$bootstrap$d
  B0 <- mod$bootstrap$B0
  B_cov <- mod$bootstrap$B_cov
  
  # ----------------*
  # Dealing with failed convergences:
  # ----------------*
  
  if (length(fails) > 0) {
    if (!is.null(refits)) {
      # Check validity of refits argument:
      if (!inherits(refits, "list") & !inherits(refits, "cp_refits")) {
        phyr_abort("\nIn boot_ci for a cor_phylo object, the refits argument must be a list, ",
                   "a cp_refits object, or NULL.")
      }
      if (inherits(refits, "list")) {
        if (any(!sapply(refits, inherits, what = "cp_refits"))) {
          phyr_abort("\nIn boot_ci for a cor_phylo object, if the refits argument is a list, ",
                     "all items in that list must be cp_refits objects.")
        }
      }
      # If just one input, make it a list so it can be treated the same:
      if (inherits(refits, "cp_refits")) refits <- list(refits)
      # Add estimates from refits when they didn't converge in original:
      fails_to_keep <- rep(TRUE, length(fails))  # which to keep as failed
      for (fi in 1:length(fails)) {
        i <- fails[fi]
        for (j in 1:length(refits)) {
          re_ji <- refits[[j]][[i]]
          if (inherits(re_ji, "cor_phylo") && re_ji$convcode == 0) {
            corrs[,,i] <- re_ji$corrs
            d[,i] <- re_ji$d
            B0[,i] <- re_ji$B[,1]
            B_cov[,,i] <- re_ji$B_cov
            fails_to_keep[fi] <- FALSE
            break
          }
        }
      }
      # Remove from `fails` if it converged in refits:
      fails <- fails[fails_to_keep]
    }
    if (length(fails) == length(mod$bootstrap$convcodes)) {
      phyr_abort("None of the ", length(fails), " bootstrap replicates converged: ",
                 "see `refit_boots`.")
    }
    # If some still failed, remove those from the estimate objects:
    if (length(fails) > 0) {
      corrs <- corrs[,,-fails,drop=FALSE]
      d <- d[,-fails,drop=FALSE]
      B0 <- B0[,-fails,drop=FALSE]
      B_cov <- B_cov[,,-fails,drop=FALSE]
    }
  }
  
  # Now calculate CIs:
  corrs_list <- list(lower = apply(corrs, c(1, 2), quantile, probs = alpha / 2),
                     upper = apply(corrs, c(1, 2), quantile, probs = 1 - alpha / 2))
  corrs <- corrs_list$lower
  corrs[upper.tri(corrs)] <- corrs_list$upper[upper.tri(corrs_list$upper)]
  
  ds <- t(apply(d, 1, quantile, probs = c(alpha / 2, 1 - alpha / 2)))
  
  B0s <- t(apply(B0, 1, quantile, probs = c(alpha / 2, 1 - alpha / 2)))
  
  B_covs_list <- list(lower = apply(B_cov, c(1, 2), quantile, probs = alpha / 2),
                      upper = apply(B_cov, c(1, 2), quantile, probs = 1 - alpha / 2))
  
  B_covs <- B_covs_list$lower
  B_covs[upper.tri(B_covs)] <- B_covs_list$upper[upper.tri(B_covs_list$upper)]
  
  rownames(corrs) <- rownames(mod$corrs)
  colnames(corrs) <- colnames(mod$corrs)
  rownames(ds) <- rownames(mod$d)
  rownames(B0s) <- rownames(mod$B)
  colnames(B0s) <- colnames(ds) <- c("lower", "upper")
  rownames(B_covs) <- rownames(mod$B_cov)
  colnames(B_covs) <- colnames(mod$B_cov)

  return(list(corrs = corrs, d = ds, B0 = B0s, B_cov = B_covs))
  
}




#' @describeIn cor_phylo prints `cor_phylo` objects
#'
#' @param x an object of class \code{cor_phylo}.
#' @param digits the number of digits to be printed.
#' @param ... arguments passed to and from other methods.
#'
#' @export
#'
#'
print.cor_phylo <- function(x, digits = max(3, getOption("digits") - 3), ...) {
  cat("\nCall to cor_phylo:\n")
  cat(paste(trimws(deparse(x$call)), collapse = " "), "\n\n")
  nums <- c(logLik = x$logLik, AIC = x$AIC, BIC = x$BIC)
  print(nums, digits = digits)
  cat("\nCorrelation matrix:\n")
  print(x$corrs, digits = digits)
  cat("\nPhylogenetic signal (OU process):\n")
  d <- data.frame(d = x$d)
  print(d, digits = digits)
  if (isTRUE(x$settings$constrain_d)) {
    cat("\nvalues of d constrained to be in [0, 1]\n")
  }
  cat("\nCoefficients:\n")
  coef.table <- as.data.frame(x$B)
  printCoefmat(coef.table, digits = digits, P.values = TRUE, has.Pvalue = TRUE)
  if (x$convcode != 0) {
    if (isTRUE(x$settings$method %in% c("nelder-mead-r", "sann"))) {
      cat("\n~~~~~~~~~~~\nWarning: convergence in optim() not reached after",
          x$niter, "iterations\n~~~~~~~~~~~\n")
    } else {
      cat("\n~~~~~~~~~~~\nWarning: convergence in nlopt optimizer (method \"",
          x$settings$method,
          "\") not reached after ", x$niter," iterations\n~~~~~~~~~~~\n", sep = "")
    }
  }
  failed <- sum(x$bootstrap$convcodes != 0)
  if (length(x$bootstrap) > 0 && failed == length(x$bootstrap$convcodes)) {
    cat("\n---------\nBootstrapped 95% CIs: none of the ", failed,
        " bootstrap replicates converged (see refit_boots())\n", sep = "")
  } else if (length(x$bootstrap) > 0) {
    cis <- boot_ci(x)
    cat("\n---------\nBootstrapped 95% CIs (", length(x$bootstrap$convcodes) - failed,
        " reps):\n\n", sep = "")
    cat("* Correlation matrix:\n")
    cat("  (lower limits below diagonal, upper above)\n")
    print(cis$corrs, digits = digits)
    
    cat("\n* Phylogenetic signal:\n")
    print(cis$d, digits = digits)
    
    cat("\n* Coefficients:\n")
    print(cis$B0, digits = digits)
    
    if (failed > 0) {
      cat("\n~~~~~~~~~~~\nWarning: convergence failed on ", failed,
          " bootstrap replicate(s), left out of the CIs\n~~~~~~~~~~~\n", sep = "")
    }
  }
  cat("\n")
  invisible(x)
}



#' Tidy and glance methods for cor_phylo
#'
#' Methods of the generics `tidy()` and `glance()` (package generics, used by
#' broom) for the results of [cor_phylo()], to get them as data frames.
#'
#' `tidy()` gives one row for each parameter of a `component` of the model:
#' - `"coefficients"`: `term`, `estimate`, `std.error`, `statistic` and `p.value`.
#' - `"signal"`: `term` (the variate) and `estimate`, its phylogenetic signal d.
#' - `"correlations"`: `term1` and `term2` (the pair of variates) and `estimate`.
#'
#' With `conf.int = TRUE`, the columns `conf.low` and `conf.high` have the bootstrap
#' intervals of [boot_ci()] when the model was fitted with `boot` larger than zero. Without
#' bootstrap, only the coefficients have intervals, from their standard errors.
#'
#' `glance()` gives one row: `logLik`, `AIC`, `BIC`, `converged`, `iterations`, and
#' the numbers of bootstrap replicates (`boot`) and of those that did not
#' converge (`boot.failed`), which are left out of the intervals.
#'
#' @param x An object of class "cor_phylo", from [cor_phylo()].
#' @param component The parameters to give, see Details.
#' @param conf.int Whether to add confidence intervals.
#' @param conf.level Their confidence level.
#' @param ... Ignored.
#' @return A data frame.
#' @examples
#' set.seed(1)
#' phy <- ape::rcoal(30, tip.label = paste0("t", 1:30))
#' d <- data.frame(species = phy$tip.label, a = rnorm(30), b = rnorm(30))
#' fit <- cor_phylo(~ a + b, ~ species, phy, data = d)
#' tidy(fit, conf.int = TRUE)
#' tidy(fit, component = "correlations")
#' glance(fit)
#' @method tidy cor_phylo
#' @export
tidy.cor_phylo <- function(x, component = c("coefficients", "signal", "correlations"), conf.int = FALSE,
                           conf.level = 0.95, ...) {
  component <- match.arg(component)
  booted <- length(x$bootstrap) > 0
  if (isTRUE(conf.int)) {
    if (!is.numeric(conf.level) || length(conf.level) != 1 || !(conf.level > 0 && conf.level < 1)) {
      phyr_abort("conf.level should be a number between 0 and 1.")
    }
    if (!booted && component != "coefficients") {
      phyr_abort("The confidence intervals of the ", if (component == "signal") "phylogenetic signals" else component,
                 " need bootstrap replicates: fit the model with the argument boot.")
    }
    ci <- if (booted) boot_ci(x, alpha = 1 - conf.level)
  }
  if (component == "coefficients") {
    out <- data.frame(term = rownames(x$B), estimate = x$B[, 1], std.error = x$B[, 2], statistic = x$B[, 3],
                      p.value = x$B[, 4], stringsAsFactors = FALSE)
    limits <- if (isTRUE(conf.int)) {
      if (booted) ci$B0 else x$B[, 1] + outer(x$B[, 2], stats::qnorm(c(1 - conf.level, 1 + conf.level) / 2))
    }
  } else if (component == "signal") {
    out <- data.frame(term = rownames(x$d), estimate = as.numeric(x$d), stringsAsFactors = FALSE)
    limits <- if (isTRUE(conf.int)) ci$d
  } else {
    index.pairs <- which(upper.tri(x$corrs), arr.ind = TRUE)
    out <- data.frame(term1 = rownames(x$corrs)[index.pairs[, 1]], term2 = colnames(x$corrs)[index.pairs[, 2]],
                      estimate = x$corrs[index.pairs], stringsAsFactors = FALSE)
    # (boot_ci(): lower limits below the diagonal, upper limits above)
    limits <- if (isTRUE(conf.int)) cbind(ci$corrs[index.pairs[, 2:1, drop = FALSE]], ci$corrs[index.pairs])
  }
  if (isTRUE(conf.int)) {
    out$conf.low <- as.numeric(limits[, 1])
    out$conf.high <- as.numeric(limits[, 2])
  }
  rownames(out) <- NULL
  out
}

#' @rdname tidy.cor_phylo
#' @method glance cor_phylo
#' @export
glance.cor_phylo <- function(x, ...) {
  codes <- x$bootstrap$convcodes
  data.frame(logLik = x$logLik, AIC = x$AIC, BIC = x$BIC, converged = x$convcode == 0, iterations = x$niter,
             boot = length(codes), boot.failed = sum(codes != 0))
}
