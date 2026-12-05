#' Faith's phylogenetic diversity (PD) and its exact standardized effect size
#'
#' Calculate Faith's phylogenetic diversity (PD) of each site and, with
#' \code{standardize = TRUE}, its exact mean and standard deviation when the
#' species of a site are drawn at random from the species pool, and its
#' standardized effect size (\code{PD_ses}).
#'
#' PD is the sum of the lengths of the branches that connect the species of a
#' site (Faith 1992). With \code{include.root = TRUE} (the default, as in
#' \code{picante::pd()}), these are the branches between the species and the
#' root of \code{tree}; with \code{include.root = FALSE}, the branches of the
#' smallest subtree that spans the species (unrooted PD, as in the PhyloMeasures
#' package), so that a site with one species has a PD of zero. The root edge of
#' \code{tree} (\code{tree$root.edge}) is not included.
#'
#' The null model draws the \code{SR} species of a site uniformly at random,
#' without replacement, from the species pool, keeping species richness (as the
#' "taxa.labels" or "richness" null models of randomization approaches do). The
#' pool is the set of species that are columns of \code{comm} and are tips of
#' \code{tree}: to use all the tips of the phylogeny as the pool, give
#' \code{comm} a column for each tip (with zeros for species absent from all
#' sites). The mean and variance of PD under this null model are computed
#' exactly from the phylogeny (for rooted PD, see e.g. O'Dwyer et al. 2012; for
#' unrooted PD, Tsirogiannis & Sandel 2016 give the same values), instead of
#' being estimated from randomizations as \code{picante::ses.pd()} does, which
#' is slow and inexact. \code{PD_ses = (PD - PD_mean) / PD_sd} (the phylogenetic
#' diversity index, PDI): negative values mean species more closely related
#' than expected by chance (less PD for their number). The null distribution of
#' PD is skewed for small numbers of species, so \code{PD_ses} is not normally
#' distributed there.
#'
#' @param comm Community data matrix, site as rows and species as columns, site
#'   names as row names; abundances or presence/absence (any value above zero is
#'   a presence). A vector of one site, named by species, also works. Species not
#'   in \code{tree} are dropped with a message.
#' @param tree A phylogeny of class "phylo". If it has no branch lengths, all
#'   branches have length one.
#' @param include.root Logical, default is TRUE: include the branches between the
#'   species of a site and the root of \code{tree}. FALSE gives unrooted PD.
#' @param standardize Logical, default is TRUE: compute the mean and standard
#'   deviation of PD under the null model, and \code{PD_ses}.
#' @return A data frame with one row per site: \code{PD}, species richness
#'   \code{SR} and, with \code{standardize = TRUE}, \code{PD_mean} and
#'   \code{PD_sd} (mean and standard deviation of PD under the null model) and
#'   \code{PD_ses}, the standardized effect size. \code{PD_ses} is NA for sites
#'   whose PD does not vary under the null model
#'   (no species, all species of the pool, one species for unrooted PD, or one
#'   species on an ultrametric tree for rooted PD).
#' @references Faith D.P. 1992. Conservation evaluation and phylogenetic
#'   diversity. Biological Conservation, 61, 1-10.
#'
#'   O'Dwyer J.P., Kembel S.W. & Green J.L. 2012. Phylogenetic diversity theory
#'   sheds light on the structure of microbial communities. PLoS Computational
#'   Biology, 8, e1002832.
#'
#'   Tsirogiannis C. & Sandel B. 2016. PhyloMeasures: a package for computing
#'   phylogenetic biodiversity measures and their statistical moments. Ecography,
#'   39, 709-714.
#' @seealso \code{\link{mpd}}, \code{\link{psv}}, \code{\link{phylo_beta}},
#'   \code{\link{phylo_alpha}} (all the indices, with the same names; see the
#'   section on names in \code{\link{psd}})
#' @export
#' @examples
#' pd(comm_a, phylotree)
pd <- function(comm, tree, include.root = TRUE, standardize = TRUE) {
  dat <- pd_prep(comm, tree, rooted = include.root)
  site_df(pd_cols(dat, include.root, standardize), dat$comm)
}

# PD, SR and, with standardize, PD_mean, PD_sd and PD_ses of each site, from the
# result of pd_prep()
pd_cols <- function(dat, include.root, standardize) {
  tree <- dat$tree
  SR <- as.integer(rowSums(dat$pa[, dat$in_tree, drop = FALSE]))
  ns <- if (standardize) sort(unique(SR[SR > 0])) else integer(0)
  x <- pd_cpp(tree$edge[, 1], tree$edge[, 2], tree$edge.length, ape::Ntip(tree),
              tree$Nnode, dat$tip_col, dat$pa, as.integer(ns), include.root)
  cols <- list(PD = x$PD, SR = x$SR)
  if (standardize) {
    i <- match(x$SR, ns)
    cols$PD_mean <- x$mean[i]
    v <- x$var[i]
    # PD does not vary with all species of the pool, or one species for
    # unrooted PD, and in other cases such as one species on an ultrametric
    # tree; the computed variance is then only rounding error, much smaller
    # than any variance of PD (e.g. that of the pool without one species,
    # (length of its branch)^2 / N)
    v[v <= 1e4 * .Machine$double.eps * x$total^2] <- 0
    cols$PD_sd <- sqrt(v)
    fixed <- x$SR == x$N | (!include.root & x$SR == 1)
    cols$PD_mean[fixed] <- cols$PD[fixed]
    cols$PD_sd[fixed] <- 0
    ses <- (cols$PD - cols$PD_mean) / cols$PD_sd
    ses[!is.finite(ses)] <- NA
    cols$PD_ses <- ses
  }
  cols
}

# Check the community data and the phylogeny of pd() and phylo_beta(), and
# match them: the tree in postorder with branch lengths, the presence/absence
# matrix, and for each tip its column in it (-1 if none)
pd_prep <- function(comm, tree, rooted = TRUE) {
  if (!inherits(tree, "phylo")) {
    stop("`tree` must be a phylogeny (class \"phylo\").", call. = FALSE)
  }
  # measures from the root (rooted PD, PhyloSor, UniFrac, PE) use the first
  # node of an unrooted phylogeny as its root (unrooted phylogenies have a
  # basal trichotomy; other basal polytomies, e.g. star trees, are taken as
  # rooted)
  if (rooted && !ape::is.rooted(tree) && sum(tree$edge[, 1] == ape::Ntip(tree) + 1L) == 3) {
    warning("The phylogeny is unrooted: its basal node is used as the root. Root it ",
            "(e.g. with ape::root()) for measures that include the branches to the root.",
            call. = FALSE)
  }
  comm <- comm_matrix(comm)
  sp <- colnames(comm)
  if (is.null(sp))
    stop("The community data must have species names as column names.", call. = FALSE)
  if (anyDuplicated(sp))
    stop("Species names in the community data are not unique: ",
         name_list(unique(sp[duplicated(sp)])), call. = FALSE)
  in_tree <- sp %in% tree$tip.label
  check_species_overlap(sp, sp[in_tree], "phylogeny")
  if (anyDuplicated(tree$tip.label))
    stop("Tip labels of the phylogeny are not unique.", call. = FALSE)
  if (is.null(tree$edge.length)) tree <- ape::compute.brlen(tree, 1)
  if (anyNA(tree$edge.length) || any(tree$edge.length < 0))
    stop("The phylogeny has missing or negative branch lengths.", call. = FALSE)
  tree <- ape::reorder.phylo(tree, "postorder")
  tip_col <- match(tree$tip.label, sp) - 1L
  tip_col[is.na(tip_col)] <- -1L
  list(comm = comm, pa = (comm > 0) * 1, tree = tree, tip_col = as.integer(tip_col),
       in_tree = in_tree)
}
