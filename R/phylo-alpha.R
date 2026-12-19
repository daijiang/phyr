#' Phylogenetic alpha diversity: PD, PE, MPD, MNTD, VPD, PSV, PSR, PSE and PSC
#'
#' Calculate several phylogenetic alpha diversity indices of each site in one
#' call, optionally weighted by abundances, with their standardized effect
#' sizes: exact for PD, MPD, PSV and PSR, and from randomizations for the
#' others.
#'
#' The indices are
#' \describe{
#'   \item{\code{"pd"}}{Faith's phylogenetic diversity, the total length of the
#'     branches that connect the species of a site, with the branches to the
#'     root of \code{tree} (\code{include.root = TRUE}) or without them (see
#'     \code{\link{pd}}).}
#'   \item{\code{"pe"}}{phylogenetic endemism (Rosauer et al. 2009), the sum
#'     over the branches between the species of a site and the root of
#'     \code{tree} of the length of each branch divided by its range, the number
#'     of sites of \code{comm} with species below it: the PD of a site, with
#'     each branch weighted by how restricted it is to the site. It depends on
#'     all sites of \code{comm} (the study area), uses presence/absence, and
#'     always includes the branches to the root.}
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
#' The default computes PD, MPD and MNTD, and \code{index = "all"} all of the
#' indices, among those \code{tree} allows: a var-cov matrix as \code{tree}
#' gives all but PD and PE, a distance matrix only MPD, MNTD and VPD.
#'
#' PSV and MPD measure the same thing. With \code{scale.vcv = FALSE}, PSV is
#' MPD / 2, on any phylogeny. With \code{scale.vcv = TRUE} (the default), the
#' var-cov matrix of an ultrametric phylogeny of height T is divided by T, so
#' that PSV is MPD / (2T), and \code{PSV_ses} equals \code{MPD_ses}. Only on
#' phylogenies that are not ultrametric do they differ: the scaling divides the
#' covariance of each pair of species by the geometric mean of their distances
#' to the root, which weights the pairs differently. Likewise, PSC and MNTD both
#' measure the relatedness of each species to its closest relative in the site,
#' from the covariances and the distances. For phylogenetic diversity based on Hill numbers (Chao et
#' al. 2010), which weights branches by the abundances below them with an order
#' \code{q}, see \code{hillR::hill_phylo()} (Li 2018).
#'
#' With \code{abundance = TRUE}, MPD, MNTD and VPD are weighted by the
#' abundances of the species: each pair of species by the product of their
#' abundances for MPD and VPD, and each species by its abundance for MNTD (as
#' \code{picante::mntd(abundance.weighted = TRUE)}). The pairs are those of
#' different species, so that abundance-weighted MPD is a mean of distances
#' between species (de Bello et al. 2016); \code{picante::mpd(abundance.weighted
#' = TRUE)} also counts each species paired with itself, at distance zero, which
#' makes its values smaller. PSE always uses abundances; PD, PE, PSV, PSR and
#' PSC always use presence/absence.
#'
#' With \code{standardize = TRUE}, the indices get their mean, standard
#' deviation and standardized effect size (\code{_mean}, \code{_sd},
#' \code{_ses}) under a null model that draws the species of a site at random
#' from the species pool, the species of \code{comm} that are in \code{tree}.
#' For PD, MPD (without abundances), PSV and PSR, these are exact (see
#' \code{\link{pd}} and \code{\link{mpd}}). \code{MPD_ses} is minus the net
#' relatedness index (NRI), and \code{PSR_ses} equals \code{PSV_ses}, as PSR is
#' PSV times species richness. The other indices have no exact moments: with
#' \code{reps} above zero, theirs are estimated from \code{reps}
#' randomizations that shuffle the species of \code{comm} across the pool,
#' with their abundances (the "taxa.labels" null model of
#' \code{picante::ses.mntd()}, with the pool of \code{comm}), and
#' \code{MNTD_ses} is minus the nearest taxon index (NTI). Set the random seed
#' for reproducible values. As the same species are shuffled in all sites,
#' each randomization keeps species richness, the abundances of each site, and
#' the range of each species; for PE, the ranges of the branches change.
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
#' @param index Indices to compute, among \code{"pd"}, \code{"pe"},
#'   \code{"mpd"}, \code{"mntd"}, \code{"vpd"}, \code{"psv"}, \code{"psr"},
#'   \code{"pse"} and \code{"psc"}, or \code{"all"}. Default: \code{"pd"},
#'   \code{"mpd"} and \code{"mntd"} (among those \code{tree} allows).
#' @param abundance Logical, default is FALSE: TRUE weights MPD, MNTD and VPD by
#'   the abundances of the species.
#' @param standardize Logical, default is FALSE: TRUE adds the mean, standard
#'   deviation and standardized effect size of the indices under the null
#'   model: exact for PD, MPD (with \code{abundance = FALSE}), PSV and PSR, and
#'   for the others from \code{reps} randomizations. (\code{\link{pd}()} and
#'   \code{\link{mpd}()} give their exact values by default; \code{psv()} and
#'   \code{psr()} give the expected variances, with \code{compute.var}: see
#'   the section on names in \code{\link{psd}}.)
#' @param reps Number of randomizations for the standardized values of the
#'   indices without exact ones (PE, MNTD, VPD, PSE, PSC, and MPD with
#'   \code{abundance = TRUE}), with \code{standardize = TRUE}. Default is 0: no
#'   standardized values for these indices (e.g. 999 gives them).
#' @param include.root Logical, default is TRUE: PD includes the branches between
#'   the species and the root of \code{tree}. FALSE gives unrooted PD.
#' @inheritParams psd
#' @return A data frame with one row per site: species richness \code{SR} and,
#'   in this order, \code{PD}, \code{PE}, \code{MPD}, \code{MNTD}, \code{VPD},
#'   \code{PSV}, \code{PSR}, \code{PSE} and \code{PSC} (those asked for), each
#'   followed by its \code{_mean}, \code{_sd} and \code{_ses} with
#'   \code{standardize = TRUE} (when it has them). MPD, MNTD, PSV, PSR, PSE and
#'   PSC are NA for sites with fewer than two species, VPD for sites with fewer
#'   than three. \code{_ses} is NA when the index does not vary under the null
#'   model (e.g. for a site with all species of the pool).
#' @references Faith D.P. 1992. Conservation evaluation and phylogenetic
#'   diversity. Biological Conservation, 61, 1-10.
#'
#'   Rosauer D., Laffan S.W., Crisp M.D., Donnellan S.C. & Cook L.G. 2009.
#'   Phylogenetic endemism: a new approach for identifying geographical
#'   concentrations of evolutionary history. Molecular Ecology, 18, 4061-4072.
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
#'
#'   Chao A., Chiu C.-H. & Jost L. 2010. Phylogenetic diversity measures based
#'   on Hill numbers. Philosophical Transactions of the Royal Society B, 365,
#'   3599-3609.
#'
#'   Li D. 2018. hillR: taxonomic, functional, and phylogenetic diversity and
#'   similarity through Hill Numbers. Journal of Open Source Software, 3, 1041.
#' @seealso \code{\link{pd}}, \code{\link{mpd}}, \code{\link{psd}},
#'   \code{\link{phylo_beta}}; \code{hillR::hill_phylo()} for Hill numbers
#' @export
#' @examples
#' phylo_alpha(comm_a, phylotree)
#' phylo_alpha(comm_a, phylotree, index = c("pd", "mpd", "psv"), standardize = TRUE)
#' phylo_alpha(comm_a, phylotree, index = c("mpd", "mntd", "vpd"), abundance = TRUE)
#' set.seed(1)
#' phylo_alpha(comm_a, phylotree, index = "all", standardize = TRUE, reps = 99)
phylo_alpha <- function(comm, tree,
                        index = c("pd", "mpd", "mntd"),
                        abundance = FALSE, standardize = FALSE, reps = 0,
                        include.root = TRUE, scale.vcv = TRUE, prune.tree = FALSE) {
  all_idx <- c("pd", "pe", "mpd", "mntd", "vpd", "psv", "psr", "pse", "psc")
  tree_idx <- c("pd", "pe")            # need a phylogeny
  dist_idx <- c("mpd", "mntd", "vpd")  # also from a distance matrix
  is_phylo <- inherits(tree, "phylo")
  is_dist <- FALSE
  if (!is_phylo) {
    tree <- check_cov_matrix(tree, dist_ok = TRUE)
    is_dist <- all(diag(tree) == 0)
  }
  use_all <- !missing(index) && "all" %in% index
  if (missing(index) || use_all) {
    if (use_all) index <- all_idx
    if (!is_phylo) index <- setdiff(index, tree_idx)
    if (is_dist) index <- intersect(index, dist_idx)
  } else {
    index <- match.arg(index, all_idx, several.ok = TRUE)
    if (!is_phylo && any(index %in% tree_idx))
      stop(name_list(toupper(intersect(index, tree_idx))),
           " needs a phylogeny (class \"phylo\") as `tree`.", call. = FALSE)
    if (is_dist && any(index %nin% dist_idx))
      stop("With a distance matrix as `tree`, only MPD, MNTD and VPD can be ",
           "computed, not ", name_list(toupper(setdiff(index, dist_idx))), ".",
           call. = FALSE)
  }
  if (!is.numeric(reps) || length(reps) != 1 || is.na(reps) || reps < 0 || reps == 1)
    stop("`reps` must be 0 or a number of randomizations of at least 2.", call. = FALSE)
  reps <- as.integer(reps)
  # the indices without exact null moments
  no_exact <- setdiff(index, c("pd", "psv", "psr", if (!abundance) "mpd"))
  if (standardize && reps == 0 && length(no_exact))
    message("No exact standardized values for ", name_list(toupper(no_exact)),
            ": set `reps` to estimate them from randomizations.")

  comm <- comm_matrix(comm)
  sp <- colnames(comm)
  if (is_phylo && !is.null(sp) && !anyDuplicated(sp)) {
    # drop the species not in the phylogeny here, so that the message is given once
    keep <- sp %in% tree$tip.label
    check_species_overlap(sp, sp[keep], "phylogeny")
    comm <- comm[, keep, drop = FALSE]
  }

  vals <- list()  # the values of each index
  z <- list()     # and their null mean, sd and ses
  pdat <- dat <- NULL
  if (any(index %in% tree_idx)) {
    # (PE is rooted; PD with include.root = TRUE)
    pdat <- pd_prep(comm, tree, rooted = "pe" %in% index || ("pd" %in% index && include.root))
    if ("pd" %in% index) {
      x <- pd_cols(pdat, include.root, standardize)
      vals$PD <- x$PD
      if (standardize) z$PD <- list(mean = x$PD_mean, sd = x$PD_sd, ses = x$PD_ses)
    }
  }
  if (any(index %nin% tree_idx)) {
    dat <- align_comm_V(comm, if (is_dist) -tree / 2 else tree,
                        prune.tree = prune.tree, scale.vcv = FALSE)
    C <- dat$Cmatrix
    if (any(c("psv", "psr", "pse", "psc") %in% index)) {
      Cs <- C
      if (scale.vcv && any(abs(diag(C) - 1) > 1e-12)) {
        check_variances(C)
        Cs <- C + 0     # a copy, scaled in place
        cov2cor_cpp(Cs)
      }
    }
  }
  # the community data with the species of the pool as columns (in the order
  # of C), whose columns the randomizations shuffle
  pool <- if (is.null(dat)) pdat$comm else dat$comm
  SR <- rowSums(pool > 0)
  if ("pe" %in% index) {
    tr <- pdat$tree
    tip_col <- match(tr$tip.label, colnames(pool)) - 1L
    tip_col[is.na(tip_col)] <- -1L
  }

  # exact values
  if ("mpd" %in% index && !abundance) {
    # MPD is twice the PSV of the unscaled var-cov matrix
    vals$MPD <- 2 * psd_compute(pool, C, psv = TRUE)$PSVs
    if (standardize) z$MPD <- psv_null_stats(vals$MPD, SR, C, k = 2)
  }
  if (any(c("psv", "psr", "pse", "psc") %in% index)) {
    # one pass for PSV, PSE and PSC
    x <- psd_compute(pool, Cs, psv = any(c("psv", "psr") %in% index),
                     pse = "pse" %in% index, psc = "psc" %in% index)
    psv <- x$PSVs
    moments <- if (standardize && any(c("psv", "psr") %in% index)) psv_null_moments(Cs)
    if ("psv" %in% index) {
      vals$PSV <- psv
      if (standardize) z$PSV <- psv_null_stats(psv, SR, Cs, moments = moments)
    }
    if ("psr" %in% index) {
      vals$PSR <- psv * SR
      if (standardize) z$PSR <- psv_null_stats(psv * SR, SR, Cs, k = SR, moments = moments)
    }
    vals$PSE <- x$PSEs
    vals$PSC <- x$PSCs
  }

  # the other indices, for the community data or a randomization of it (a
  # matrix with the columns of pool); PSE and PSC (above for the data) only
  # with psd = TRUE
  other <- function(W, psd = TRUE) {
    out <- list()
    if ("pe" %in% index) {
      out$PE <- pe_cpp(tr$edge[, 1], tr$edge[, 2], tr$edge.length, ape::Ntip(tr),
                       tr$Nnode, tip_col, W)
    }
    if (any(c("mntd", "vpd") %in% index) || ("mpd" %in% index && abundance)) {
      st <- pair_dist_stats_cpp(if (abundance) W else (W > 0) * 1, C)
      if ("mpd" %in% index && abundance) out$MPD <- st[, 2]
      if ("mntd" %in% index) out$MNTD <- st[, 4]
      if ("vpd" %in% index) {
        np <- SR * (SR - 1) / 2  # number of pairs
        vpd <- st[, 3] / st[, 1] * np / (np - 1)
        vpd[np < 2] <- NA
        out$VPD <- vpd
      }
    }
    if (psd && any(c("pse", "psc") %in% index)) {
      x <- psd_compute(W, Cs, pse = "pse" %in% index, psc = "psc" %in% index)
      out$PSE <- x$PSEs
      out$PSC <- x$PSCs
    }
    out
  }
  vals <- c(vals, other(pool, psd = FALSE))

  if (standardize && reps > 0 && length(no_exact)) {
    # "taxa.labels": shuffle the species of the pool, the same way in all sites
    rnd <- names(vals)[names(vals) %nin% names(z)]
    mu <- M2 <- lapply(vals[rnd], function(v) 0 * v)
    for (r in seq_len(reps)) {
      y <- other(pool[, sample.int(ncol(pool)), drop = FALSE])
      for (nm in rnd) {  # running mean and sum of squared deviations
        d <- y[[nm]] - mu[[nm]]
        mu[[nm]] <- mu[[nm]] + d / r
        M2[[nm]] <- M2[[nm]] + d * (y[[nm]] - mu[[nm]])
      }
    }
    for (nm in rnd) {
      s <- sqrt(pmax(M2[[nm]], 0) / (reps - 1))
      s[s <= 1e-10 * abs(mu[[nm]])] <- 0  # values that differ only by rounding
      ses <- (vals[[nm]] - mu[[nm]]) / s
      ses[!is.finite(ses)] <- NA
      z[[nm]] <- list(mean = mu[[nm]], sd = s, ses = ses)
    }
  }

  cols <- list(SR = as.integer(SR))
  for (nm in intersect(c("PD", "PE", "MPD", "MNTD", "VPD", "PSV", "PSR", "PSE", "PSC"),
                       names(vals))) {
    cols[[nm]] <- vals[[nm]]
    if (standardize && !is.null(z[[nm]])) {
      cols[[paste0(nm, "_mean")]] <- z[[nm]]$mean
      cols[[paste0(nm, "_sd")]] <- z[[nm]]$sd
      cols[[paste0(nm, "_ses")]] <- z[[nm]]$ses
    }
  }
  site_df(cols, comm)
}
