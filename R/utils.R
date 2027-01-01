#' @useDynLib phyr, .registration = TRUE
#' @importFrom Rcpp sourceCpp
NULL

#' @importFrom ape drop.tip compute.brlen vcv.phylo vcv is.rooted
#' @importClassesFrom Matrix dgCMatrix
#' @importMethodsFrom Matrix t solve %*% determinant diag crossprod tcrossprod image
#' @importFrom methods as show is
#' @importFrom graphics image
#' @importFrom utils compareVersion packageVersion modifyList
#' @import stats
NULL

# the columns used by dplyr and ggplot2 (e.g. in plot_bayes())
utils::globalVariables(c("effect_type", "lower", "upper", "key",
                         "val", "var", "sig", ".pglmm_weights"))

#' Remove species that are not observed in any site
#'
#' Removes the species (columns) that have no observations in any site.
#'
#' @author Daijiang Li
#' @param df A data frame in wide form, i.e. site by species data frame, with site names as row names.
#' @param warn Whether to warn when any species does not occur in at least one site? Default is `FALSE`.
#' @examples
#' comm <- comm_a
#' comm[, 1] <- 0
#' dim(rm_sp_noobs(comm))
#' @export
#' @return  A site by species data frame.
rm_sp_noobs = function(df, warn = FALSE) {
  # (not those with missing values, whose observations are not known)
  empty <- colSums(df) %in% 0
  if (any(empty)) {
    if(warn)
      warning("Removing species that do not appear in any site", immediate. = TRUE, call. = FALSE)
    df = df[, !empty, drop = FALSE]
  }
  df
}

#' Remove sites that have no observations of any species
#'
#' Removes the sites (rows) that have no observations of any species.
#'
#' @author Daijiang Li
#'
#' @param df A data frame in wide form, i.e. site by species data frame, with site names as row names.
#' @param warn Whether to warn when any site has no species? Default is `FALSE`.
#' @examples
#' comm <- comm_a
#' comm[1, ] <- 0
#' dim(rm_site_noobs(comm))
#' @export
#' @return  A site by species data frame.
rm_site_noobs = function(df, warn = FALSE) {
  empty <- rowSums(df) %in% 0
  if (any(empty)) {
    if(warn)
      warning("Removing sites that have no species", immediate. = TRUE, call. = FALSE)
    df = df[!empty, , drop = FALSE]
  }
  df
}

#' Not in
#'
#' This function will return elements of x not in y
#'
#' @param x A vector.
#' @param y A vector.
#' @return A vector.
#' @rdname nin
#' @examples
#' c("a", "b", "z") %nin% letters[1:3]
#' @export
#'
"%nin%" <- function(x, y) {
  return(!(x %in% y))
}

#' Match phylogeny with community data
#'
#' Removes the species of the community data that are not in the phylogeny, and
#' the tips of the phylogeny that are not in the community data; the columns of
#' the community data are then in the order of the tips.
#'
#' @param comm A site by species data frame (or matrix), with site names as row names.
#' @param tree A phylogeny with "phylo" as class.
#' @param comm_2 Another optional site by species data frame, e.g. the species pool of
#'   [pcd()]. The phylogeny then keeps the species of `comm` or `comm_2` (the union, that
#'   are in the phylogeny), and both community data sets get the same columns, those
#'   of the tips: a species that is in only one of them gets a column of zeros in the
#'   other, with a message.
#' @return A list of the community data (`comm`, and `comm_2` if given) and the phylogeny.
#' @examples
#' x <- match_comm_tree(comm_a, phylotree)
#' dim(x$comm)
#' ape::Ntip(x$tree)
#' @export
#'
match_comm_tree = function(comm, tree, comm_2 = NULL){
  if(!inherits(comm, c("data.frame", "matrix"))){
    phyr_abort("Community data needs to be a data frame or a matrix")
  }

  if(!is.null(comm_2) && !inherits(comm_2, c("data.frame", "matrix"))){
    phyr_abort("Community data needs to be a data frame or a matrix")
  }

  tree_tips = tree$tip.label
  comm_taxa = union(colnames(comm), if (!is.null(comm_2)) colnames(comm_2))
  intersect_taxa = intersect(tree_tips, comm_taxa)

  if(length(intersect_taxa) == 0){
    phyr_abort("No species in common between the community data and the phylogeny")
  }

  if(!all(tree_tips %in% intersect_taxa)){
    phyr_inform("Dropping tips from the phylogeny that are not in the community data")
    tree = ape::drop.tip(tree, setdiff(tree_tips, intersect_taxa))
  }

  if(!all(comm_taxa %in% tree_tips)){
    phyr_inform("Dropping species from the community data that are not in the phylogeny")
  }
  # the columns of the tips (in their order), with zeros for the species that
  # are only in the other data set
  fill = function(x, what) {
    miss = setdiff(tree$tip.label, colnames(x))
    if (length(miss)) {
      phyr_inform(length(miss), " species of the phylogeny that are not in ", what,
                  " were added to it with zeros")
      z = matrix(0, nrow(x), length(miss), dimnames = list(rownames(x), miss))
      x = if (is.data.frame(x)) cbind(x, as.data.frame(z)) else cbind(x, z)
    }
    x[, tree$tip.label, drop = FALSE]
  }
  comm = fill(comm, "comm")

  if(!is.null(comm_2)){
    return(list(comm = comm, tree = tree, comm_2 = fill(comm_2, "comm_2")))
  } else {
    return(list(comm = comm, tree = tree))
  }
}

#' Create phylogenetic var-cov matrix
#'
#' This function will convert a phylogeny to a Var-cov matrix.
#' 
#' @param phy A phylogeny with "phylo" as class.
#' @param corr Whether to return a correlation matrix instead of Var-cov matrix. Default is FALSE.
#' @return A phylogenetic var-cov matrix.
#' @examples
#' V <- vcv2(phylotree)
#' V[1:3, 1:3]
#' vcv2(phylotree, corr = TRUE)[1:3, 1:3]
#' @export
#'
vcv2 = function(phy, corr = FALSE){
  if(corr){
    vcv = ape::vcv.phylo(phy, corr = FALSE)
    cov2cor_cpp(vcv) # (in place)
    return(vcv)
  } else {
    return(ape::vcv.phylo(phy, corr = FALSE))
  }
}

#' Create phylogenetic var-cov matrix based on phylogeny and community data
#'
#' This function will remove species from community data that are not in the phylogeny.
#' It will also remove tips from the phylogeny that are not in the community data. And
#' then convert the phylogeny to a Var-cov matrix.
#'
#' With the default \code{prune.tree = FALSE}, the matrix is the one of the whole
#' phylogeny, restricted to the species of the community data. It is computed
#' from the phylogeny pruned to these species and shifted by the depth of their
#' most recent common ancestor, which gives exactly the same matrix without
#' building the matrix of all tips: large phylogenies need no more memory than
#' the species in the community data.
#'
#' @param comm A site by species data frame or matrix, with site names as row names
#'   and species names as column names.
#' @param tree A phylogeny with "phylo" as class; or a phylogenetic var-covar matrix
#'   with species names as column names.
#' @param prune.tree Whether to prune the tree first then use vcv.phylo function. Default
#' is FALSE: the var-cov matrix of the whole phylogeny, for the species in \code{comm}.
#' Pruning first measures the covariances from the most recent common ancestor of
#' the species in \code{comm} instead of from the root of \code{tree}.
#' @param scale.vcv Whether to scale vcv to a correlation matrix. This also applies
#'   when \code{tree} is a var-covar matrix.
#' @return A list of the community data and the phylogenetic var-cov matrix.
#' @examples
#' x <- align_comm_V(comm_a, phylotree)
#' str(x, max.level = 1)
#' @export
#'
align_comm_V = function(comm, tree, prune.tree = FALSE, scale.vcv = TRUE){
  comm_sp = check_comm_species(comm)
  if (inherits(tree, "phylo")) {
    tree = check_phylo(tree)
    sp = tree$tip.label[tree$tip.label %in% comm_sp] # in the order of the tips
    check_species_overlap(comm_sp, sp, "phylogeny")
    if (prune.tree) {
      phyr_warn("Pruning the tree before converting it to a var-cov matrix may give different ",
                "results (covariances from the most recent common ancestor of the species ",
                "instead of the root)")
      tree = ape::drop.tip(tree, tree$tip.label[tree$tip.label %nin% comm_sp])
      Cmatrix = vcv2(tree, corr = FALSE)
    } else {
      Cmatrix = vcv_tips(tree, sp)
    }
    Cmatrix = Cmatrix[sp, sp, drop = FALSE]
    if (scale.vcv) {
      check_variances(Cmatrix)
      cov2cor_cpp(Cmatrix)
    }
  } else {
    Cmatrix = check_cov_matrix(tree)
    sp = colnames(Cmatrix)[colnames(Cmatrix) %in% comm_sp]
    check_species_overlap(comm_sp, sp, "covariance matrix")
    Cmatrix = Cmatrix[sp, sp, drop = FALSE]
    if (scale.vcv) Cmatrix = cov_to_cor(Cmatrix)
  }
  comm = comm[, colnames(Cmatrix), drop = FALSE]

  return(list(Cmatrix = Cmatrix, comm = comm))
}

# ---- the community data and the phylogeny of the diversity functions ----
#
# comm_matrix() checks the community data (a numeric site x species matrix);
# tree_prep() tells a phylogeny, a var-cov matrix and a distance matrix apart
# and checks them; comm_prep() drops the species not in the phylogeny (with
# one message); align_comm_V() (psv(), mpd(), pcd()) and pd_prep() (pd(),
# phylo_beta()) then match the two.

# The species names of the community data (its column names): given, unique
check_comm_species = function(comm) {
  sp = colnames(comm)
  if (is.null(sp))
    phyr_abort("The community data must have species names as column names.")
  if (anyDuplicated(sp))
    phyr_abort("Species names in the community data are not unique: ",
               name_list(unique(sp[duplicated(sp)])))
  sp
}

# A phylogeny with unique tip labels and branch lengths (all 1 if it has none),
# none missing or negative
check_phylo = function(tree) {
  if (anyDuplicated(tree$tip.label))
    phyr_abort("The phylogeny has duplicated tip labels: ",
               name_list(unique(tree$tip.label[duplicated(tree$tip.label)])))
  if (is.null(tree$edge.length)) tree = ape::compute.brlen(tree, 1)
  check_brlen(tree)
}

# Branch lengths that are missing or negative: an error
check_brlen = function(tree) {
  if (anyNA(tree$edge.length) || any(tree$edge.length < 0))
    phyr_abort("The phylogeny has missing or negative branch lengths.")
  invisible(tree)
}

# `tree` of the diversity functions: kind "phylo" (a phylogeny), "vcv" (a
# var-cov matrix, checked) or, with dist_ok, "dist" (a distance matrix D, as
# -D / 2: the var-cov matrix whose PSV is the mean of D / 2 over the pairs of
# species). Returns list(tree, kind).
tree_prep = function(tree, dist_ok = FALSE) {
  if (inherits(tree, "phylo")) return(list(tree = tree, kind = "phylo"))
  tree = check_cov_matrix(tree, dist_ok = dist_ok)
  if (dist_ok && all(diag(tree) == 0)) return(list(tree = -tree / 2, kind = "dist"))
  list(tree = tree, kind = "vcv")
}

# The community data (comm_matrix()) without the species that are not in the
# phylogeny, dropped here so that the message is given once by the functions
# that match the data with the phylogeny several times
comm_prep = function(comm, tree) {
  comm = comm_matrix(comm)
  sp = colnames(comm)
  if (inherits(tree, "phylo") && !is.null(sp) && !anyDuplicated(sp)) {
    keep = sp %in% tree$tip.label
    check_species_overlap(sp, sp[keep], "phylogeny")
    comm = comm[, keep, drop = FALSE]
  }
  comm
}

# The var-cov matrix of `tips` in the phylogeny `tree`, without building the
# matrix of all tips: the covariances of the pruned phylogeny, plus the depth
# of the most recent common ancestor of `tips` (the root of the pruned tree)
# in `tree`. Equal to ape::vcv(tree)[tips, tips].
vcv_tips = function(tree, tips) {
  if (length(tips) == length(tree$tip.label)) return(vcv2(tree, corr = FALSE))
  depth = ape::node.depth.edgelength(tree)
  if (length(tips) == 1) {
    return(matrix(depth[match(tips, tree$tip.label)], 1, 1, dimnames = list(tips, tips)))
  }
  sub.tree = ape::drop.tip(tree, tree$tip.label[tree$tip.label %nin% tips])
  V = vcv2(sub.tree, corr = FALSE)
  V + depth[ape::getMRCA(tree, tips)]
}

# A covariance matrix given as `tree`: square, symmetric, named, no NA; with
# dist_ok = FALSE, not a distance matrix (zeros on the diagonal; only mpd() and
# phylo_alpha() take one, and give -D / 2 to align_comm_V()).
check_cov_matrix = function(V, dist_ok = FALSE) {
  if (inherits(V, "dist")) V = as.matrix(V) # a distance matrix (e.g. for mpd())
  if (inherits(V, "Matrix")) V = as.matrix(V)
  if (is.data.frame(V)) V = as.matrix(V)
  if (!is.matrix(V) || !is.numeric(V) || nrow(V) != ncol(V)) {
    phyr_abort("`tree` must be a phylogeny (class \"phylo\") or a square ",
               "phylogenetic var-covar matrix.")
  }
  if (is.null(colnames(V))) colnames(V) = rownames(V)
  if (is.null(colnames(V)))
    phyr_abort("The phylogenetic var-covar matrix must have species names as column names.")
  if (is.null(rownames(V))) rownames(V) = colnames(V)
  if (!identical(rownames(V), colnames(V)))
    phyr_abort("The row names and column names of the phylogenetic var-covar matrix differ.")
  if (anyDuplicated(colnames(V)))
    phyr_abort("The phylogenetic var-covar matrix has duplicated species names: ",
               name_list(unique(colnames(V)[duplicated(colnames(V))])))
  if (anyNA(V))
    phyr_abort("The phylogenetic var-covar matrix has missing values (NA).")
  if (!is_symmetric_cpp(V, 1e-8))
    phyr_abort("The phylogenetic var-covar matrix is not symmetric.")
  if (!dist_ok && all(diag(V) == 0) && any(V > 0))
    phyr_abort("`tree` is a distance matrix (zeros on its diagonal), not a phylogenetic ",
               "var-covar matrix: give the phylogeny, or its var-covar matrix (e.g. from ",
               "ape::vcv()).")
  V
}

# A covariance matrix scaled to correlations (unchanged if it already is one)
cov_to_cor = function(V) {
  if (all(abs(diag(V) - 1) <= 1e-12)) return(V)
  check_variances(V)
  stats::cov2cor(V)
}

check_variances = function(V) {
  check_heights(diag(V), colnames(V))
  invisible(V)
}

# (the variances of the species sp are their heights in the phylogeny)
check_heights = function(height, sp) {
  bad = height <= 0
  if (any(bad)) {
    phyr_abort("Cannot scale the phylogenetic var-covar matrix to correlations: ",
               "zero or negative variance (distance from the root) for ",
               name_list(sp[bad]), ".")
  }
  invisible(height)
}

check_species_overlap = function(comm_sp, sp, what) {
  if (length(sp) == 0) {
    phyr_abort("No species in common between the community data and the ", what,
               ". Check that the column names of the community data are species names ",
               "spelled as in the ", what, ".")
  }
  out = comm_sp[comm_sp %nin% sp]
  if (length(out)) {
    phyr_inform("Dropping ", length(out), " species of the community data not in the ",
                what, ": ", name_list(out))
  }
  invisible(NULL)
}

# One finite whole number
is_whole_number = function(x) {
  is.numeric(x) && length(x) == 1 && is.finite(x) && x == round(x)
}

# "a, b, c and 7 more"
name_list = function(x, max = 5) {
  x = as.character(x)
  if (length(x) > max) {
    paste0(paste(x[seq_len(max)], collapse = ", "), " and ", length(x) - max, " more")
  } else {
    paste(x, collapse = ", ")
  }
}

.onLoad <- function(libname, pkgname){
  # (INLA is not attached: phyr calls its functions as INLA::, and loading
  # phyr put INLA on the search path, which packages must not change)
  # Below prevents `function 'nlopt_create' not provided by package 'nloptr'`
  # error in `cor_phylo` when using bobyqa optimizer
  z <- nloptr::bobyqa(0, function(.x) .x^2, 
                      control = list(maxeval = 10))
  invisible()
}

# lapply(X, FUN) in parallel, the same way for all the functions of phyr:
# with ncores > 1, on that many forked processes on Linux
# (parallel::mclapply()), or R sessions started for the call on macOS and
# Windows (parallel::makePSOCKcluster(); forked processes crash on macOS when
# the main process has used Apple's Accelerate BLAS with several threads);
# otherwise with the plan of the future package when future.apply is
# installed and a plan other than sequential is set (future::plan(), e.g.
# future::plan("multisession")); otherwise sequentially. FUN must not draw
# random numbers (draw them before, in the main process), so that the results
# do not depend on how they are run. The errors of FUN are returned as objects
# of class try-error.
phyr_lapply <- function(X, FUN, ncores = 1L) {
  ncores <- min(max(1L, as.integer(ncores)), length(X))
  safe <- function(x) try(FUN(x), silent = TRUE)
  if (ncores > 1L) {
    if (phyr_can_fork()) {
      return(parallel::mclapply(X, safe, mc.cores = ncores, mc.set.seed = FALSE))
    }
    cl <- parallel::makePSOCKcluster(ncores)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    phyr_check_workers(cl)
    return(parallel::parLapply(cl, X, safe))
  }
  if (length(X) > 1L && requireNamespace("future.apply", quietly = TRUE) &&
      !inherits(future::plan(), "sequential")) {
    return(future.apply::future_lapply(X, safe, future.seed = FALSE))
  }
  lapply(X, safe)
}

# The R sessions of a cluster with the libraries of this session, set before they
# load phyr (they start with the default ones, which can have another version of
# phyr), and a warning if their phyr is still not the one of this session
phyr_check_workers <- function(cl) {
  # (calls evaluated in the global environment of the workers: a function of phyr
  # would load phyr with the default libraries)
  parallel::clusterCall(cl, eval, bquote(.libPaths(.(.libPaths()))), envir = .GlobalEnv)
  path <- quote(tryCatch(normalizePath(getNamespaceInfo(asNamespace("phyr"), "path")), error = function(e) ""))
  here <- normalizePath(getNamespaceInfo(asNamespace("phyr"), "path"))
  there <- unique(unlist(parallel::clusterCall(cl, eval, path, envir = .GlobalEnv)))
  if ("" %in% there) {
    phyr_abort("The R sessions started for ncores > 1 cannot load phyr: install it (packages loaded with ",
               "devtools::load_all() are not available to them), or use ncores = 1.")
  }
  if (!identical(there, here)) {
    phyr_warn("The R sessions started for ncores > 1 use the phyr installed in ", paste(there, collapse = ", "),
              ", not that of this session (", here, "): the results are those of the installed one.")
  }
  invisible(NULL)
}

phyr_can_fork <- function() .Platform$OS.type == "unix" && Sys.info()[["sysname"]] != "Darwin"
