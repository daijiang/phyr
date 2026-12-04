#' Phylogenetic alpha diversity: PD, MPD, MNTD, VPD, PSV, PSR, PSE and PSC
#'
#' Calculate several phylogenetic alpha diversity indices of each site in one
#' call, optionally weighted by abundances and with the exact standardized
#' effect sizes of PD, MPD, PSV and PSR.
#'
#' The indices are
#' \describe{
#'   \item{\code{"pd"}}{Faith's phylogenetic diversity, the total length of the
#'     branches that connect the species of a site, with the branches to the
#'     root of \code{tree} (\code{include.root = TRUE}) or without them (see
#'     \code{\link{pd}}).}
#'   \item{\code{"mpd"}}{mean pairwise distance, the mean of the phylogenetic
#'     distances between the pairs of different species of a site (Webb et al.
#'     2002; see \code{\link{mpd}}).}
#'   \item{\code{"mntd"}}{mean nearest taxon distance, the mean over the species
#'     of a site of the distance to the nearest other species of the site (Webb
#'     et al. 2002).}
#'   \item{\code{"vpd"}}{variance of pairwise distances, the variance of the
#'     distances between pairs of different species, a measure of phylogenetic
#'     regularity (with denominator the number of pairs minus one, as
#'     \code{var()}).}
#'   \item{\code{"psv"}, \code{"psr"}, \code{"pse"}, \code{"psc"}}{phylogenetic
#'     species variability, richness, evenness and clustering (Helmus et al.
#'     2007; see \code{\link{psd}}), computed from the phylogenetic var-cov
#'     matrix (scaled to correlations with \code{scale.vcv = TRUE}).}
#' }
#' The default computes all of them but \code{"vpd"}, and \code{index = "all"}
#' all of them, among those \code{tree} allows: a var-cov matrix as \code{tree}
#' gives all but PD, a distance matrix only MPD, MNTD and VPD.
#'
#' With \code{abundance = TRUE}, MPD, MNTD and VPD are weighted by the
#' abundances of the species: each pair of species by the product of their
#' abundances for MPD and VPD, and each species by its abundance for MNTD (as
#' \code{picante::mntd(abundance.weighted = TRUE)}). The pairs are those of
#' different species, so that abundance-weighted MPD is a mean of distances
#' between species (de Bello et al. 2016); \code{picante::mpd(abundance.weighted
#' = TRUE)} also counts each species paired with itself, at distance zero, which
#' makes its values smaller. PSE always uses abundances; PD, PSV, PSR and PSC
#' always use presence/absence.
#'
#' With \code{standardize = TRUE}, PD, MPD, PSV and PSR get their exact mean,
#' standard deviation and standardized effect size (\code{_mean}, \code{_sd},
#' \code{_ses}) when the species of a site are drawn at random from the species
#' pool, the species of \code{comm} that are in \code{tree} (see
#' \code{\link{pd}} and \code{\link{mpd}}). \code{MPD_ses} is minus the net
#' relatedness index (NRI), and \code{PSR_ses} equals \code{PSV_ses}, as PSR is
#' PSV times species richness. This null model draws species, not
#' individuals, so abundance-weighted MPD gets no standardized values; MNTD,
#' VPD, PSE and PSC have no exact moments and get none either.
#'
#' The values are those of \code{\link{pd}}, \code{\link{mpd}} and
#' \code{\link{psd}}, computed from one var-cov matrix of the species instead of
#' one per function.
#'
#' @param comm Community data matrix, site as rows and species as columns, site
#'   names as row names; abundances or presence/absence (any value above zero is
#'   a presence). A vector of one site, named by species, also works. Species not
#'   in \code{tree} are dropped with a message.
#' @param tree A phylogeny of class "phylo", a phylogenetic var-cov matrix, or a
#'   phylogenetic distance matrix (with zeros on its diagonal, e.g. from
#'   \code{ape::cophenetic.phylo()}); matrices need species names as column
#'   names. If the phylogeny has no branch lengths, all branches have length one.
#' @param index Indices to compute, among \code{"pd"}, \code{"mpd"},
#'   \code{"mntd"}, \code{"vpd"}, \code{"psv"}, \code{"psr"}, \code{"pse"} and
#'   \code{"psc"}, or \code{"all"}. Default: all but \code{"vpd"} (among those
#'   \code{tree} allows).
#' @param abundance Logical, default is FALSE: TRUE weights MPD, MNTD and VPD by
#'   the abundances of the species.
#' @param standardize Logical, default is FALSE: TRUE adds the exact mean,
#'   standard deviation and standardized effect size of PD, MPD (with
#'   \code{abundance = FALSE}), PSV and PSR under the null model.
#' @param include.root Logical, default is TRUE: PD includes the branches between
#'   the species and the root of \code{tree}. FALSE gives unrooted PD.
#' @inheritParams psd
#' @return A data frame with one row per site: species richness \code{SR} and,
#'   in this order, \code{PD}, \code{MPD}, \code{MNTD}, \code{VPD}, \code{PSV},
#'   \code{PSR}, \code{PSE} and \code{PSC} (those asked for), each followed by
#'   its \code{_mean}, \code{_sd} and \code{_ses} with \code{standardize = TRUE}.
#'   MPD, MNTD, PSV, PSR, PSE and PSC are NA for sites with fewer than two
#'   species, VPD for sites with fewer than three.
#' @references Faith D.P. 1992. Conservation evaluation and phylogenetic
#'   diversity. Biological Conservation, 61, 1-10.
#'
#'   Webb C.O., Ackerly D.D., McPeek M.A. & Donoghue M.J. 2002. Phylogenies and
#'   community ecology. Annual Review of Ecology and Systematics, 33, 475-505.
#'
#'   Helmus M.R., Bland T.J., Williams C.K. & Ives A.R. 2007. Phylogenetic
#'   measures of biodiversity. American Naturalist, 169, E68-E83.
#'
#'   de Bello F., Carmona C.P., Leps J., Szava-Kovats R. & Partel M. 2016.
#'   Functional diversity through the mean trait dissimilarity: resolving
#'   shortcomings with existing paradigms and algorithms. Oecologia, 180,
#'   933-940.
#' @seealso \code{\link{pd}}, \code{\link{mpd}}, \code{\link{psd}},
#'   \code{\link{phylo_beta}}
#' @export
#' @examples
#' phylo_alpha(comm_a, phylotree)
#' phylo_alpha(comm_a, phylotree, index = "all", standardize = TRUE)
#' phylo_alpha(comm_a, phylotree, index = c("pd", "mpd"), standardize = TRUE)
#' phylo_alpha(comm_a, phylotree, index = c("mpd", "mntd", "vpd"), abundance = TRUE)
phylo_alpha <- function(comm, tree,
                        index = c("pd", "mpd", "mntd", "vpd", "psv", "psr", "pse", "psc"),
                        abundance = FALSE, standardize = FALSE, include.root = TRUE,
                        scale.vcv = TRUE, prune.tree = FALSE) {
  all_idx <- c("pd", "mpd", "mntd", "vpd", "psv", "psr", "pse", "psc")
  dist_idx <- c("mpd", "mntd", "vpd")
  is_phylo <- inherits(tree, "phylo")
  is_dist <- FALSE
  if (!is_phylo) {
    tree <- check_cov_matrix(tree)
    is_dist <- all(diag(tree) == 0)
  }
  use_all <- !missing(index) && "all" %in% index
  if (missing(index) || use_all) {
    index <- if (use_all) all_idx else setdiff(all_idx, "vpd")
    if (!is_phylo) index <- setdiff(index, "pd")
    if (is_dist) index <- intersect(index, dist_idx)
  } else {
    index <- match.arg(index, all_idx, several.ok = TRUE)
    if (!is_phylo && "pd" %in% index)
      stop("PD needs a phylogeny (class \"phylo\") as `tree`.", call. = FALSE)
    if (is_dist && any(index %nin% dist_idx))
      stop("With a distance matrix as `tree`, only MPD, MNTD and VPD can be ",
           "computed, not ", name_list(toupper(setdiff(index, dist_idx))), ".",
           call. = FALSE)
  }
  if (standardize && abundance && "mpd" %in% index)
    message("Abundance-weighted MPD has no standardized values (the null model draws species).")

  comm <- comm_matrix(comm)
  sp <- colnames(comm)
  if (is_phylo && !is.null(sp) && !anyDuplicated(sp)) {
    # drop the species not in the phylogeny here, so that the message is given once
    keep <- sp %in% tree$tip.label
    check_species_overlap(sp, sp[keep], "phylogeny")
    comm <- comm[, keep, drop = FALSE]
  }

  cols <- list()
  add <- function(name, value, z = NULL) {
    cols[[name]] <<- value
    if (standardize && !is.null(z)) {
      cols[[paste0(name, "_mean")]] <<- z$mean
      cols[[paste0(name, "_sd")]] <<- z$sd
      cols[[paste0(name, "_ses")]] <<- z$ses
    }
  }
  SR <- NULL
  if ("pd" %in% index) {
    x <- pd_cols(pd_prep(comm, tree), include.root, standardize)
    SR <- x$SR
    add("PD", x$PD, list(mean = x$PD_mean, sd = x$PD_sd, ses = x$PD_ses))
  }
  if (any(index != "pd")) {
    dat <- align_comm_V(comm, if (is_dist) -tree / 2 else tree,
                        prune.tree = prune.tree, scale.vcv = FALSE)
    C <- dat$Cmatrix
    pa <- (dat$comm > 0) * 1
    SR <- rowSums(pa)
    if ("mpd" %in% index && !abundance) {
      # MPD is twice the PSV of the unscaled var-cov matrix
      mpd <- 2 * psd_compute(dat$comm, C, psv = TRUE)$PSVs
      add("MPD", mpd, if (standardize) psv_null_stats(mpd, SR, C, k = 2))
    }
    if (any(c("mntd", "vpd") %in% index) || ("mpd" %in% index && abundance)) {
      st <- pair_dist_stats_cpp(if (abundance) dat$comm else pa, C)
      if ("mpd" %in% index && abundance) add("MPD", st[, 2])
      if ("mntd" %in% index) add("MNTD", st[, 4])
      if ("vpd" %in% index) {
        np <- SR * (SR - 1) / 2  # number of pairs
        vpd <- st[, 3] / st[, 1] * np / (np - 1)
        vpd[np < 2] <- NA
        add("VPD", vpd)
      }
    }
    if (any(c("psv", "psr", "pse", "psc") %in% index)) {
      if (scale.vcv && any(abs(diag(C) - 1) > 1e-12)) {
        check_variances(C)
        C <- C + 0     # a copy, scaled in place
        cov2cor_cpp(C)
      }
      x <- psd_compute(dat$comm, C, psv = any(c("psv", "psr") %in% index),
                       pse = "pse" %in% index, psc = "psc" %in% index)
      if (standardize && any(c("psv", "psr") %in% index)) moments <- psv_null_moments(C)
      if ("psv" %in% index) {
        add("PSV", x$PSVs,
            if (standardize) psv_null_stats(x$PSVs, SR, C, moments = moments))
      }
      if ("psr" %in% index) {
        add("PSR", x$PSVs * SR,
            if (standardize) psv_null_stats(x$PSVs * SR, SR, C, k = SR, moments = moments))
      }
      if ("pse" %in% index) add("PSE", x$PSEs)
      if ("psc" %in% index) add("PSC", x$PSCs)
    }
  }
  site_df(c(list(SR = as.integer(SR)), cols), comm)
}
