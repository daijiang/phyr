#' Phylogenetic beta diversity: PhyloSor and UniFrac, with their turnover and nestedness components
#'
#' Calculate the phylogenetic dissimilarity between each pair of sites (or
#' among all sites) from the branch lengths they share: 1 - PhyloSor (Bryant et
#' al. 2008) or UniFrac (Lozupone & Knight 2005), and optionally their partition
#' into a turnover and a nestedness component (Leprieur et al. 2012).
#'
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
#' tree instead of a pruned tree for each pair of sites, and abundances are
#' allowed (any value above zero is a presence).
#'
#' These indices measure the branches that sites share. \code{\link{pcd}}, the
#' phylogenetic community dissimilarity, measures instead how well the species
#' of a site predict those of another through the phylogenetic covariances.
#'
#' @inheritParams pd
#' @param comm Community data matrix, site as rows and species as columns, site
#'   names as row names; abundances or presence/absence (any value above zero is
#'   a presence). Species not in \code{tree} are dropped with a message.
#' @param index \code{"phylosor"} (the default) or \code{"unifrac"}.
#' @param partition Logical, default is FALSE: also compute the turnover and
#'   nestedness components of the dissimilarity.
#' @param pairwise Logical, default is TRUE: dissimilarities between each pair
#'   of sites. FALSE gives the multiple-site dissimilarity among all sites.
#' @return With \code{pairwise = TRUE}, a \code{dist} object of dissimilarities
#'   between sites or, with \code{partition = TRUE}, a list of three: \code{turnover},
#'   \code{nestedness} and \code{total}. With \code{pairwise = FALSE}, a number
#'   or, with \code{partition = TRUE}, a named vector of the three. The
#'   dissimilarity is NA between two sites with no species (and the turnover and
#'   nestedness components when one site has no species, as they are then 0/0).
#' @references Bryant J.A., Lamanna C., Morlon H., Kerkhoff A.J., Enquist B.J. &
#'   Green J.L. 2008. Microbes on mountainsides: contrasting elevational patterns
#'   of bacterial and plant diversity. Proceedings of the National Academy of
#'   Sciences, 105, 11505-11511.
#'
#'   Lozupone C. & Knight R. 2005. UniFrac: a new phylogenetic method for
#'   comparing microbial communities. Applied and Environmental Microbiology, 71,
#'   8228-8235.
#'
#'   Baselga A. 2010. Partitioning the turnover and nestedness components of beta
#'   diversity. Global Ecology and Biogeography, 19, 134-143.
#'
#'   Baselga A. 2012. The relationship between species replacement,
#'   dissimilarity derived from nestedness, and nestedness. Global Ecology and
#'   Biogeography, 21, 1223-1232.
#'
#'   Leprieur F., Albouy C., De Bortoli J., Cowman P.F., Bellwood D.R. & Mouillot
#'   D. 2012. Quantifying phylogenetic beta diversity: distinguishing between
#'   "true" turnover of lineages and phylogenetic diversity gradients. PLoS ONE,
#'   7, e42760.
#' @seealso \code{\link{pd}}, \code{\link{pcd}}
#' @export
#' @examples
#' phylo_beta(comm_a, phylotree)
#' phylo_beta(comm_a, phylotree, index = "unifrac", partition = TRUE)
#' phylo_beta(comm_a, phylotree, pairwise = FALSE)
phylo_beta <- function(comm, tree, index = c("phylosor", "unifrac"),
                       partition = FALSE, pairwise = TRUE) {
  index <- match.arg(index)
  dat <- pd_prep(comm, tree)
  if (nrow(dat$pa) < 2) stop("At least two sites are needed.", call. = FALSE)
  tree <- dat$tree
  S <- shared_pd_cpp(tree$edge[, 1], tree$edge[, 2], tree$edge.length,
                     ape::Ntip(tree), tree$Nnode, dat$tip_col, dat$pa)
  PD <- diag(S)
  # branch length of the row site not shared with the column site
  B <- pmax(PD - S, 0)
  low <- lower.tri(S)
  a <- S[low]
  b_ij <- B[low]
  b_ji <- t(B)[low]
  mn <- pmin(b_ij, b_ji)
  mx <- pmax(b_ij, b_ji)
  if (pairwise) {
    x <- beta_parts(index, a, mn, mx)
    labs <- rownames(dat$comm)
    if (is.null(labs)) labs <- as.character(seq_len(nrow(S)))
    out <- lapply(x, function(v) {
      v[!is.finite(v)] <- NA
      d <- matrix(0, nrow(S), ncol(S), dimnames = list(labs, labs))
      d[low] <- v
      d <- stats::as.dist(d)
      attr(d, "call") <- NULL
      d
    })
  } else {
    # multiple-site version (Baselga 2010, Leprieur et al. 2012): the branch
    # length shared among sites is sum(PD) - PD of all sites together
    all_pd <- pd_cpp(tree$edge[, 1], tree$edge[, 2], tree$edge.length,
                     ape::Ntip(tree), tree$Nnode, dat$tip_col,
                     matrix(colSums(dat$pa) > 0, 1) * 1, integer(0), TRUE)$PD
    out <- beta_parts(index, sum(PD) - all_pd, sum(mn), sum(mx))
    out <- vapply(out, function(v) if (is.finite(v)) v else NA_real_, numeric(1))
  }
  if (partition) out else out[["total"]]
}

# Turnover, nestedness and total dissimilarity from the shared branch length
# (a) and the smaller and larger unshared ones (min(b, c), max(b, c))
beta_parts <- function(index, a, mn, mx) {
  if (index == "phylosor") {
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
