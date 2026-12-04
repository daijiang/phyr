#' Phylogenetic beta diversity: PhyloSor, UniFrac and PCD
#'
#' Calculate the phylogenetic dissimilarity between each pair of sites (or
#' among all sites): 1 - PhyloSor (Bryant et al. 2008), UniFrac (Lozupone &
#' Knight 2005), their abundance-weighted versions, or the phylogenetic
#' community dissimilarity (PCD, Ives & Helmus 2010); and optionally their
#' components.
#'
#' @section PhyloSor and UniFrac:
#' For sites i and j, let \code{a} be the total length of the branches shared
#' by i and j, and \code{b} and \code{c} the lengths of the branches only in i
#' and only in j. The branches of a site are those between its species and the
#' root of \code{tree} (rooted PD, as in \code{pd(include.root = TRUE)}), so
#' that \code{a + b} is the PD of i and \code{a + b + c} the PD of the two sites
#' together. The dissimilarities are
#' \itemize{
#'   \item \code{index = "phylosor"}: \code{(b + c) / (2a + b + c)}, that is
#'     1 - PhyloSor, with PhyloSor \code{= 2a / (2a + b + c)} the phylogenetic
#'     Sorensen similarity (\code{picante::phylosor()} returns PhyloSor itself);
#'   \item \code{index = "unifrac"}: \code{(b + c) / (a + b + c)}, the unweighted
#'     UniFrac, the fraction of the branch length of the two sites that is not
#'     shared (a phylogenetic Jaccard dissimilarity).
#' }
#' With \code{partition = TRUE}, the dissimilarity (\code{total}) is split into
#' \code{turnover}, the replacement of lineages (\code{min(b, c) / (a + min(b,
#' c))} for PhyloSor, the phylogenetic Simpson dissimilarity, and \code{2 min(b,
#' c) / (a + 2 min(b, c))} for UniFrac), and \code{nestedness = total -
#' turnover}, the difference in PD between sites whose lineages are nested
#' (Baselga 2010, 2012; Leprieur et al. 2012). With \code{pairwise = FALSE}, the
#' multiple-site versions of these indices are computed among all sites. The
#' values are those of \code{betapart::phylo.beta.pair()} and
#' \code{betapart::phylo.beta.multi()} (\code{index.family = "sorensen"} for
#' PhyloSor, \code{"jaccard"} for UniFrac), computed with one pass over the
#' tree instead of a pruned tree for each pair of sites.
#'
#' @section Abundance-weighted PhyloSor and UniFrac:
#' With \code{abundance = TRUE}, each branch gets, in each site, the abundance
#' of the species of the site below it, \code{x_i} in site i, and the lengths
#' above become sums over branches of the branch length times \code{a = min(x_i,
#' x_j)}, \code{b = x_i - min(x_i, x_j)} and \code{c = x_j - min(x_i, x_j)}.
#' (With presence/absence data, the abundance of a branch is then the number of
#' species of the site below it.)
#' \itemize{
#'   \item \code{index = "phylosor"} gives the phylogenetic Bray-Curtis
#'     dissimilarity \code{(b + c) / (2a + b + c)} on the abundances as given,
#'     which reduces to the Bray-Curtis dissimilarity on a star phylogeny with
#'     branches of equal lengths. With \code{partition = TRUE}, it is split into
#'     \code{balanced} variation in abundance and abundance \code{gradient}
#'     components (Baselga 2013; the formulas are those of the turnover and
#'     nestedness components above), and \code{pairwise = FALSE} gives their
#'     multiple-site versions, as \code{betapart::beta.pair.abund()} and
#'     \code{betapart::beta.multi.abund()} (\code{index.family = "bray"}) do
#'     for species.
#'   \item \code{index = "unifrac"} gives the (normalized) weighted UniFrac of
#'     Lozupone et al. (2007): the same formula on relative abundances (the
#'     abundances of each site divided by their sum), which is the sum over
#'     branches of the branch length times the difference between the
#'     proportions of the individuals of the two sites below it, divided by the
#'     mean distance from the root to the individuals of both sites. It has
#'     no partition and no multiple-site version.
#' }
#' Software for microbial communities (e.g. \code{GUniFrac::GUniFrac()},
#' \code{d_1}) usually prunes the phylogeny to the species of the community
#' data first, so that the branches below the root of the phylogeny and above
#' the common ancestor of these species do not count. To get their values,
#' prune it yourself: \code{ape::keep.tip(tree, colnames(comm))}. This also
#' changes PhyloSor and unweighted UniFrac, by removing branches all sites
#' share.
#'
#' @section PCD:
#' \code{index = "pcd"} gives the phylogenetic community dissimilarity of Ives &
#' Helmus (2010) computed by \code{\link{pcd}}: how much of the phylogenetic
#' variation of the species of a site is not predicted by the species of the
#' other site, relative to its expected value for random sites of the same
#' richness. PCD uses presence/absence (no \code{abundance = TRUE}) and has no
#' multiple-site version. Its expected values come from random draws (see
#' \code{\link{pcd_pred}}); arguments in \code{...} are passed to \code{pcd()},
#' e.g. \code{expectation} (the result of \code{pcd_pred()}) or \code{reps}.
#' With \code{partition = TRUE}, the components are \code{compositional}
#' (PCDc, the Sorensen dissimilarity relative to its expected value) and
#' \code{phylogenetic} (PCDp): note that \code{total = compositional *
#' phylogenetic}, a product, not a sum. PCD is 1 for random sites of the
#' expected richness and can exceed 1. Unlike PhyloSor and UniFrac, which
#' measure the branch lengths that sites share, PCD works with the
#' phylogenetic covariances, so \code{tree} can also be a var-cov matrix.
#'
#' @param comm Community data matrix, site as rows and species as columns, site
#'   names as row names; abundances or presence/absence (any value above zero is
#'   a presence). Species not in \code{tree} are dropped with a message.
#' @param tree A phylogeny of class "phylo". If it has no branch lengths, all
#'   branches have length one. With \code{index = "pcd"}, also a phylogenetic
#'   var-cov matrix (see \code{\link{pcd}}).
#' @param index \code{"phylosor"} (the default), \code{"unifrac"} or
#'   \code{"pcd"}.
#' @param abundance Logical, default is FALSE: use presence/absence. TRUE
#'   weights branches by the abundances of the species below them (see the
#'   section on abundance-weighted indices); not for \code{index = "pcd"}.
#' @param partition Logical, default is FALSE: also return the components of
#'   the dissimilarity.
#' @param pairwise Logical, default is TRUE: dissimilarities between each pair
#'   of sites. FALSE gives the multiple-site dissimilarity among all sites; not
#'   for PCD and weighted UniFrac.
#' @param ... With \code{index = "pcd"}, arguments passed to \code{\link{pcd}}
#'   (e.g. \code{expectation}, \code{reps}, \code{cpp}, \code{verbose}, which
#'   is FALSE by default here).
#' @return With \code{pairwise = TRUE}, a \code{dist} object of dissimilarities
#'   between sites or, with \code{partition = TRUE}, a list of three \code{dist}
#'   objects: the two components and \code{total} (\code{turnover} and
#'   \code{nestedness} for PhyloSor and UniFrac, \code{balanced} and
#'   \code{gradient} for abundance-weighted PhyloSor, \code{compositional} and
#'   \code{phylogenetic} for PCD). With \code{pairwise = FALSE}, a number or,
#'   with \code{partition = TRUE}, a named vector of the three. The
#'   dissimilarity is NA between two sites without species (and the components
#'   when one site has no species, as they are then 0/0; and PCD for any site
#'   without species).
#' @references Bryant J.A., Lamanna C., Morlon H., Kerkhoff A.J., Enquist B.J. &
#'   Green J.L. 2008. Microbes on mountainsides: contrasting elevational patterns
#'   of bacterial and plant diversity. Proceedings of the National Academy of
#'   Sciences, 105, 11505-11511.
#'
#'   Lozupone C. & Knight R. 2005. UniFrac: a new phylogenetic method for
#'   comparing microbial communities. Applied and Environmental Microbiology, 71,
#'   8228-8235.
#'
#'   Lozupone C.A., Hamady M., Kelley S.T. & Knight R. 2007. Quantitative and
#'   qualitative beta diversity measures lead to different insights into factors
#'   that structure microbial communities. Applied and Environmental
#'   Microbiology, 73, 1576-1585.
#'
#'   Baselga A. 2010. Partitioning the turnover and nestedness components of beta
#'   diversity. Global Ecology and Biogeography, 19, 134-143.
#'
#'   Baselga A. 2012. The relationship between species replacement,
#'   dissimilarity derived from nestedness, and nestedness. Global Ecology and
#'   Biogeography, 21, 1223-1232.
#'
#'   Baselga A. 2013. Separating the two components of abundance-based
#'   dissimilarity: balanced changes in abundance vs. abundance gradients.
#'   Methods in Ecology and Evolution, 4, 552-557.
#'
#'   Leprieur F., Albouy C., De Bortoli J., Cowman P.F., Bellwood D.R. & Mouillot
#'   D. 2012. Quantifying phylogenetic beta diversity: distinguishing between
#'   "true" turnover of lineages and phylogenetic diversity gradients. PLoS ONE,
#'   7, e42760.
#'
#'   Ives A.R. & Helmus M.R. 2010. Phylogenetic metrics of community similarity.
#'   The American Naturalist, 176, E128-E142.
#' @seealso \code{\link{pd}}, \code{\link{pcd}}
#' @export
#' @examples
#' phylo_beta(comm_a, phylotree)
#' phylo_beta(comm_a, phylotree, index = "unifrac", partition = TRUE)
#' phylo_beta(comm_a, phylotree, pairwise = FALSE)
#' phylo_beta(comm_a, phylotree, abundance = TRUE, partition = TRUE)
#' phylo_beta(comm_a, phylotree, index = "unifrac", abundance = TRUE)
#' set.seed(1)
#' phylo_beta(comm_a, phylotree, index = "pcd", reps = 100)
phylo_beta <- function(comm, tree, index = c("phylosor", "unifrac", "pcd"),
                       abundance = FALSE, partition = FALSE, pairwise = TRUE, ...) {
  index <- match.arg(index)
  if (index == "pcd") return(phylo_beta_pcd(comm, tree, abundance, partition, pairwise, ...))
  if (...length()) {
    stop("Arguments in `...` are only used with index = \"pcd\": ",
         name_list(names(list(...))), call. = FALSE)
  }
  weighted_unifrac <- abundance && index == "unifrac"
  if (weighted_unifrac && partition)
    stop("Weighted UniFrac has no partition: use partition = FALSE.", call. = FALSE)
  if (weighted_unifrac && !pairwise)
    stop("Weighted UniFrac has no multiple-site version: use pairwise = TRUE.", call. = FALSE)
  dat <- pd_prep(comm, tree)
  if (nrow(dat$pa) < 2) stop("At least two sites are needed.", call. = FALSE)
  x <- if (abundance) dat$comm else dat$pa
  if (weighted_unifrac) {
    tot <- rowSums(x[, dat$in_tree, drop = FALSE])
    x <- x / ifelse(tot > 0, tot, 1)
  }
  tree <- dat$tree
  sh <- beta_pd_cpp(tree$edge[, 1], tree$edge[, 2], tree$edge.length, ape::Ntip(tree),
                    tree$Nnode, dat$tip_col, x, !abundance)
  S <- sh$A
  # branch length (weighted) of the row site not shared with the column site
  B <- pmax(diag(S) - S, 0)
  low <- lower.tri(S)
  b_ij <- B[low]
  b_ji <- t(B)[low]
  mn <- pmin(b_ij, b_ji)
  mx <- pmax(b_ij, b_ji)
  # unweighted UniFrac has the Jaccard form; PhyloSor, its abundance-weighted
  # version and weighted UniFrac the Sorensen (Bray-Curtis) form
  family <- if (index == "unifrac" && !abundance) "jaccard" else "sorensen"
  parts <- if (abundance) c("balanced", "gradient") else c("turnover", "nestedness")
  if (pairwise) {
    labs <- site_labels(dat$comm)
    out <- lapply(beta_parts(family, S[low], mn, mx), function(v) {
      v[!is.finite(v)] <- NA
      d <- matrix(0, nrow(S), ncol(S), dimnames = list(labs, labs))
      d[low] <- v
      new_dist(d)
    })
  } else {
    # multiple-site version (Baselga 2010, 2013; Leprieur et al. 2012)
    out <- beta_parts(family, sh$multi, sum(mn), sum(mx))
    out <- vapply(out, function(v) if (is.finite(v)) v else NA_real_, numeric(1))
  }
  names(out)[1:2] <- parts
  if (partition) out else out[["total"]]
}

# Turnover, nestedness and total dissimilarity from the (weighted) shared
# branch length (a) and the smaller and larger unshared ones (min(b, c),
# max(b, c)), of the Sorensen or Jaccard family
beta_parts <- function(family, a, mn, mx) {
  if (family == "sorensen") {
    total <- (mn + mx) / (2 * a + mn + mx)
    turnover <- mn / (mn + a)
    nestedness <- (mx - mn) / (2 * a + mn + mx) * a / (mn + a)
  } else {
    total <- (mn + mx) / (a + mn + mx)
    turnover <- 2 * mn / (2 * mn + a)
    nestedness <- (mx - mn) / (a + mn + mx) * a / (2 * mn + a)
  }
  list(turnover = turnover, nestedness = nestedness, total = total)
}

# PCD from pcd(), as dist objects over all sites (NA for the sites pcd() drops
# because they have no species)
phylo_beta_pcd <- function(comm, tree, abundance, partition, pairwise, ...) {
  if (abundance)
    stop("PCD uses presence/absence: abundance = TRUE is not available with ",
         "index = \"pcd\".", call. = FALSE)
  if (!pairwise)
    stop("PCD has no multiple-site version: use pairwise = TRUE.", call. = FALSE)
  comm <- comm_matrix(comm)
  if (nrow(comm) < 2) stop("At least two sites are needed.", call. = FALSE)
  labs <- site_labels(comm)
  rownames(comm) <- seq_len(nrow(comm))
  args <- list(...)
  if (is.null(args$verbose)) args$verbose <- FALSE
  x <- do.call(pcd, c(list(comm = comm, tree = tree), args))
  out <- list(compositional = x$PCDc, phylogenetic = x$PCDp, total = x$PCD)
  out <- lapply(out, function(d) {
    d <- as.matrix(d)
    full <- matrix(NA_real_, length(labs), length(labs))
    keep <- as.integer(rownames(d))
    full[keep, keep] <- d
    dimnames(full) <- list(labs, labs)
    new_dist(full)
  })
  if (partition) out else out[["total"]]
}

site_labels <- function(comm) {
  labs <- rownames(comm)
  if (is.null(labs)) labs <- as.character(seq_len(nrow(comm)))
  labs
}

# a dist object from the lower triangle of a square matrix with dimnames
new_dist <- function(d) {
  d <- stats::as.dist(d)
  attr(d, "call") <- NULL
  d
}
