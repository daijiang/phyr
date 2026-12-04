#' Phylogenetic beta diversity: PhyloSor, UniFrac, weighted UniFrac and PCD
#'
#' Calculate phylogenetic dissimilarities between each pair of sites (or among
#' all sites), one or several in one call: 1 - PhyloSor (Bryant et al. 2008)
#' and its abundance-weighted version, unweighted UniFrac (Lozupone & Knight
#' 2005) and weighted UniFrac (Lozupone et al. 2007), and the phylogenetic
#' community dissimilarity (PCD, Ives & Helmus 2010); and optionally their
#' components. \code{index = "all"} computes all of them.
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
#' @section Abundance-weighted PhyloSor and weighted UniFrac:
#' With \code{abundance = TRUE}, each branch gets, in each site, the abundance
#' of the species of the site below it, \code{x_i} in site i, and the lengths
#' above become sums over branches of the branch length times \code{a =
#' min(x_i, x_j)}, \code{b = x_i - min(x_i, x_j)} and \code{c = x_j - min(x_i,
#' x_j)}.
#' (With presence/absence data, the abundance of a branch is then the number of
#' species of the site below it.)
#' \itemize{
#'   \item \code{index = "phylosor"} with \code{abundance = TRUE} gives the
#'     phylogenetic Bray-Curtis dissimilarity \code{(b + c) / (2a + b + c)} on
#'     the abundances as given, which reduces to the Bray-Curtis dissimilarity
#'     on a star phylogeny with branches of equal lengths. With \code{partition
#'     = TRUE}, it is split into \code{balanced} variation in abundance and
#'     abundance \code{gradient} components (Baselga 2013; the formulas are
#'     those of the turnover and nestedness components above), and
#'     \code{pairwise = FALSE} gives their multiple-site versions, as
#'     \code{betapart::beta.pair.abund()} and \code{betapart::beta.multi.abund()}
#'     (\code{index.family = "bray"}) do for species.
#'   \item \code{index = "unifrac"} with \code{abundance = TRUE} gives the
#'     (normalized) weighted UniFrac of Lozupone et al. (2007): the Bray-Curtis
#'     form above (not the Jaccard form of unweighted UniFrac) on relative
#'     abundances (the abundances of each site divided by their sum), which is
#'     the sum over
#'     branches of the branch length times the difference between the
#'     proportions of the individuals of the two sites below it, divided by the
#'     mean distance from the root to the individuals of both sites. It has
#'     no components and no multiple-site version.
#' }
#' Software for microbial communities (e.g. \code{GUniFrac::GUniFrac()},
#' \code{d_1}) usually prunes the phylogeny to the species of the community
#' data first, so that the branches below the root of the phylogeny and above
#' the common ancestor of these species do not count. To get their values,
#' prune it yourself: \code{ape::keep.tip(tree, colnames(comm))}. This also
#' changes PhyloSor and unweighted UniFrac, by removing branches all sites
#' share.
#'
#' @section Several indices:
#' With several indices (or \code{index = "all"}), or with \code{partition =
#' TRUE}, the result is a list of \code{dist} objects named by index, with the
#' components of an index before its total: e.g. \code{phylosor_turnover},
#' \code{phylosor_nestedness}, \code{phylosor}, \code{unifrac}.
#' \code{abundance = TRUE} applies to PhyloSor and UniFrac; PCD always uses
#' presence/absence. Weighted UniFrac has no components, so it only gives its
#' total; with \code{pairwise = FALSE}, weighted UniFrac and PCD, which have no
#' multiple-site version, are NA (with a message). PhyloSor and unweighted UniFrac come from the same pass
#' over the tree, so asking for both costs about the same as one. With
#' \code{long = TRUE}, the dissimilarities are columns of one data frame with a
#' row per pair of sites (\code{site1}, \code{site2}), e.g. for models of
#' distance decay.
#'
#' @section PCD:
#' \code{index = "pcd"} gives the phylogenetic community dissimilarity of Ives &
#' Helmus (2010) computed by \code{\link{pcd}}: how much of the phylogenetic
#' variation of the species of a site is not predicted by the species of the
#' other site, relative to its expected value for random sites of the same
#' richness. PCD uses presence/absence and has no multiple-site version. Its
#' expected values come from random draws (see \code{\link{pcd_pred}}), so it is
#' slower than the other indices and changes between calls unless the random
#' seed is set or \code{expectation} given; arguments in \code{...} are passed
#' to \code{pcd()}, e.g. \code{expectation} (the result of \code{pcd_pred()})
#' or \code{reps}.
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
#'   branches have length one. With \code{index = "pcd"} only, also a
#'   phylogenetic var-cov matrix (see \code{\link{pcd}}).
#' @param index One or several of \code{"phylosor"} (the default),
#'   \code{"unifrac"} and \code{"pcd"}, or \code{"all"} for all of them.
#' @param abundance Logical, default is FALSE: TRUE weights the branches by the
#'   abundances of the species below them, for abundance-weighted PhyloSor and
#'   weighted UniFrac (see the section on abundance-weighted indices). PCD
#'   always uses presence/absence.
#' @param partition Logical, default is FALSE: also return the components of
#'   the dissimilarities.
#' @param pairwise Logical, default is TRUE: dissimilarities between each pair
#'   of sites. FALSE gives the multiple-site dissimilarities among all sites;
#'   not for weighted UniFrac (UniFrac with \code{abundance = TRUE}) and PCD.
#' @param long Logical, default is FALSE: return the pairwise dissimilarities as
#'   one data frame with a row per pair of sites, instead of \code{dist}
#'   objects. Not used with \code{pairwise = FALSE}.
#' @param ... With \code{index = "pcd"}, arguments passed to \code{\link{pcd}}
#'   (e.g. \code{expectation}, \code{reps}, \code{cpp}, \code{verbose}, which
#'   is FALSE by default here).
#' @return With \code{pairwise = TRUE}, for one index without
#'   \code{partition}, a \code{dist} object of dissimilarities between sites;
#'   otherwise a named list of \code{dist} objects (see the section on several
#'   indices): the components are \code{turnover} and \code{nestedness} for
#'   PhyloSor and UniFrac, \code{balanced} and \code{gradient} for
#'   abundance-weighted PhyloSor, and \code{compositional} and
#'   \code{phylogenetic} for PCD. With \code{long = TRUE}, a data frame of
#'   them, a row per pair of sites. With \code{pairwise = FALSE}, a number,
#'   or a named vector for several values. The dissimilarity is NA between two
#'   sites without species (and the components when one site has no species, as
#'   they are then 0/0; and PCD for any site without species).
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
#' @seealso \code{\link{pd}}, \code{\link{pcd}}, \code{\link{phylo_alpha}};
#'   \code{hillR::hill_phylo_parti_pairwise()} for phylogenetic beta diversity
#'   based on Hill numbers
#' @export
#' @examples
#' phylo_beta(comm_a, phylotree)
#' phylo_beta(comm_a, phylotree, index = "unifrac", partition = TRUE)
#' phylo_beta(comm_a, phylotree, index = c("phylosor", "unifrac"), pairwise = FALSE)
#' phylo_beta(comm_a, phylotree, abundance = TRUE, partition = TRUE)
#' phylo_beta(comm_a, phylotree, index = "unifrac", abundance = TRUE)
#' set.seed(1)
#' head(phylo_beta(comm_a, phylotree, index = "all", long = TRUE, reps = 100))
phylo_beta <- function(comm, tree, index = "phylosor", abundance = FALSE,
                       partition = FALSE, pairwise = TRUE, long = FALSE, ...) {
  all_idx <- c("phylosor", "unifrac", "pcd")
  index <- unique(match.arg(index, c(all_idx, "all"), several.ok = TRUE))
  if ("all" %in% index) index <- all_idx
  if (abundance && !any(c("phylosor", "unifrac") %in% index))
    stop("`abundance = TRUE` weights PhyloSor and UniFrac only; ",
         "PCD uses presence/absence.", call. = FALSE)
  if (...length() && "pcd" %nin% index)
    stop("Arguments in `...` are only used with index = \"pcd\": ",
         name_list(names(list(...))), call. = FALSE)
  no_multi <- intersect(index, c(if (abundance) "unifrac", "pcd"))
  if (!pairwise && length(no_multi)) {
    what <- name_list(c(unifrac = "weighted UniFrac", pcd = "PCD")[no_multi])
    if (length(no_multi) == length(index))
      stop("No multiple-site version of ", what, ": use pairwise = TRUE.", call. = FALSE)
    message("No multiple-site version of ", what, ": NA.")
  }
  branch <- setdiff(index, "pcd")
  if (length(branch) && !inherits(tree, "phylo"))
    stop("PhyloSor and UniFrac need a phylogeny (class \"phylo\") as `tree`; ",
         "only PCD also works with a var-cov matrix.", call. = FALSE)
  comm <- comm_matrix(comm)
  if (nrow(comm) < 2) stop("At least two sites are needed.", call. = FALSE)
  sp <- colnames(comm)
  if (inherits(tree, "phylo") && !is.null(sp) && !anyDuplicated(sp)) {
    # drop the species not in the phylogeny here, so that the message is given once
    keep <- sp %in% tree$tip.label
    check_species_overlap(sp, sp[keep], "phylogeny")
    comm <- comm[, keep, drop = FALSE]
  }
  labs <- site_labels(comm)

  # for each index, its components and total, as dist objects or numbers
  res <- list()
  if (length(branch)) {
    dat <- pd_prep(comm, tree)
    tr <- dat$tree
    shared <- function(x, presence) {
      beta_pd_cpp(tr$edge[, 1], tr$edge[, 2], tr$edge.length, ape::Ntip(tr),
                  tr$Nnode, dat$tip_col, x, presence)
    }
    # without abundances, PhyloSor and UniFrac share the branch lengths of
    # presence/absence
    pres <- if (!abundance) shared(dat$pa, TRUE)
    for (idx in branch) {
      if (!abundance) {
        # unweighted UniFrac has the Jaccard form, PhyloSor the Sorensen form
        x <- beta_from_shared(pres, if (idx == "unifrac") "jaccard" else "sorensen",
                              pairwise, labs)
      } else if (idx == "phylosor") {
        # phylogenetic Bray-Curtis, on the abundances as given
        x <- beta_from_shared(shared(dat$comm, FALSE), "sorensen", pairwise, labs)
        names(x)[1:2] <- c("balanced", "gradient")
      } else if (!pairwise) {
        x <- list(total = NA_real_)   # weighted UniFrac: no multiple-site version
      } else {
        # weighted UniFrac: the Sorensen (Bray-Curtis) form on relative
        # abundances, without components
        tot <- rowSums(dat$comm[, dat$in_tree, drop = FALSE])
        sh <- shared(dat$comm / ifelse(tot > 0, tot, 1), FALSE)
        x <- beta_from_shared(sh, "sorensen", pairwise, labs)["total"]
      }
      res[[idx]] <- x
    }
  }
  if ("pcd" %in% index) {
    res$pcd <- if (pairwise) phylo_beta_pcd(comm, tree, labs, ...) else list(total = NA_real_)
  }

  # one flat list, in the order of index, components before totals
  out <- list()
  for (idx in index) {
    x <- if (partition) res[[idx]] else res[[idx]]["total"]
    out[ifelse(names(x) == "total", idx, paste0(idx, "_", names(x)))] <- x
  }
  if (!pairwise) {
    out <- unlist(out)
    return(if (length(out) == 1) unname(out) else out)
  }
  if (long) return(dist_long(out, labs))
  if (length(out) == 1) out[[1]] else out
}

# Turnover, nestedness and total dissimilarity, pairwise (dist objects with
# labels labs) or multiple-site, from the result of beta_pd_cpp()
beta_from_shared <- function(sh, family, pairwise, labs) {
  S <- sh$A
  # branch length (weighted) of the row site not shared with the column site
  B <- pmax(diag(S) - S, 0)
  low <- lower.tri(S)
  b_ij <- B[low]
  b_ji <- t(B)[low]
  mn <- pmin(b_ij, b_ji)
  mx <- pmax(b_ij, b_ji)
  if (pairwise) {
    lapply(beta_parts(family, S[low], mn, mx), function(v) {
      v[!is.finite(v)] <- NA
      d <- matrix(0, nrow(S), ncol(S), dimnames = list(labs, labs))
      d[low] <- v
      new_dist(d)
    })
  } else {
    # multiple-site version (Baselga 2010, 2013; Leprieur et al. 2012)
    x <- beta_parts(family, sh$multi, sum(mn), sum(mx))
    lapply(x, function(v) if (is.finite(v)) v else NA_real_)
  }
}

# A data frame with a row per pair of sites, in the order of dist objects
# (site1 < site2 in the order of the sites), and a column per dist object
dist_long <- function(out, labs) {
  n <- length(labs)
  first <- rep(seq_len(n - 1), (n - 1):1)
  second <- sequence((n - 1):1, from = 2:n)
  df <- data.frame(site1 = labs[first], site2 = labs[second])
  for (nm in names(out)) df[[nm]] <- as.vector(out[[nm]])
  df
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

# PCD from pcd(), its components and total as dist objects over all sites
# (labels labs; NA for the sites pcd() drops because they have no species)
phylo_beta_pcd <- function(comm, tree, labs, ...) {
  rownames(comm) <- seq_len(nrow(comm))
  args <- list(...)
  if (is.null(args$verbose)) args$verbose <- FALSE
  x <- do.call(pcd, c(list(comm = comm, tree = tree), args))
  lapply(list(compositional = x$PCDc, phylogenetic = x$PCDp, total = x$PCD), function(d) {
    d <- as.matrix(d)
    full <- matrix(NA_real_, length(labs), length(labs))
    keep <- as.integer(rownames(d))
    full[keep, keep] <- d
    dimnames(full) <- list(labs, labs)
    new_dist(full)
  })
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
