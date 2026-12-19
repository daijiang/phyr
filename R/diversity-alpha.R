#' Phylogenetic Species Diversity Metrics
#'
#' Calculate the bounded phylogenetic biodiversity metrics:
#' phylogenetic species variability, richness, evenness and clustering for one or multiple communities.
#'
#' @param comm Community data matrix, site as rows and species as columns, site names as row names.
#'   Abundances or presence/absence (0/1); a vector of one site, named by species, also works.
#'   PSV, PSR and PSC use presence/absence (any value above zero is a presence),
#'   PSE uses abundances. Missing values (NA) and negative values are not allowed.
#'   Species not in \code{tree} are dropped with a message.
#' @param tree A phylo tree object with class "phylo" or a phylogenetic covariance matrix
#'   with species names as column names.
#' @param compute.var Logical, default is TRUE, computes the expected variances
#'   for PSV and PSR for each community.
#' @param scale.vcv Logical, default is TRUE, scale the phylogenetic covariance
#'   matrix to bound the metric between 0 and 1 (i.e. correlations). This also applies
#'   when \code{tree} is a covariance matrix.
#' @param prune.tree Logical, default is FALSE, prune the phylogeny before converting
#'   to var-cov matrix? Pruning and then converting VS converting then subsetting may
#'   have different var-cov matrix resulted. With FALSE, large phylogenies are still
#'   pruned internally, with an exact correction, so they do not need a var-cov matrix
#'   of all their tips (see \code{\link{align_comm_V}}).
#' @param cpp Logical, default is TRUE, whether to use cpp for internal calculations.
#'   \code{cpp = FALSE} uses the original R code, which is much slower.
#' @details \emph{Phylogenetic species variability (PSV)} quantifies how
#'   phylogenetic relatedness decreases the variance of a hypothetical
#'   unselected/neutral trait shared by all species in a community.
#'   The expected value of PSV is statistically independent of species richness,
#'   is one when all species in a community are unrelated (i.e., a star phylogeny)
#'   and approaches zero as species become more related. PSV is the mean
#'   pairwise phylogenetic distance (MPD) on another scale: with
#'   \code{scale.vcv = FALSE}, PSV is MPD / 2 on any phylogeny; with
#'   \code{scale.vcv = TRUE}, PSV is MPD / (2T) on an ultrametric phylogeny of
#'   height T, so that both have the same standardized effect sizes. They
#'   differ only on phylogenies that are not ultrametric, where the scaling
#'   weights pairs of species differently. The expected variance of PSV for any community of a particular
#'   species richness, when its species are drawn at random from the species pool
#'   (the species in \code{comm}), is computed exactly (\code{vars}); its expected
#'   value is the PSV of the pool. See \code{\link{mpd}} for MPD and its
#'   standardized effect size. To address how individual species
#'   contribute to the mean PSV of a data set, the function \code{psv.spp} gives
#'   signed proportions of the total deviation from the mean PSV that occurs when
#'   all species are removed from the data set one at a time. The absolute values
#'   of these \dQuote{species effects} tend to positively correlate with species prevalence.
#'
#'   \code{psd} computes all the metrics from one var-cov matrix, so it is faster
#'   than calling \code{psv}, \code{psc}, \code{psr} and \code{pse} one by one.
#' @return Returns a dataframe of the respective phylogenetic species diversity metric values,
#'   one row per site, with species richness \code{SR} and, with
#'   \code{compute.var = TRUE}, the expected variance \code{vars} of PSV (for
#'   \code{psv}) or PSR (for \code{psr}); \code{psd} gives both, as \code{vars}
#'   (PSV) and \code{PSR_vars} (PSR). \code{psv.spp} returns a named vector.
#' @note These metrics are bounded either between zero and one (PSV, PSE, PSC)
#'   or zero and species richness (PSR); but the metrics asymptotically approach
#'   zero as relatedness increases. Communities with fewer than two species get NA.
#'   The data sets need not be
#'   species-community data sets but may be any community data set with an associated phylogeny.
#' @section Names of arguments and columns:
#'   \code{psv()}, \code{psr()}, \code{pse()}, \code{psc()} and \code{psd()}
#'   keep the names of \pkg{picante}: the columns \code{PSVs}, \code{PSR},
#'   \code{PSEs}, \code{PSCs} and \code{vars} (and \code{PSR_vars} of \code{psd()}), and the argument
#'   \code{compute.var}, which gives the expected variances under the null
#'   model (not standardized effect sizes). \code{\link{pd}()} and
#'   \code{\link{mpd}()} use instead \code{standardize = TRUE} (the default)
#'   for the mean, standard deviation and standardized effect size under the
#'   null model (e.g. \code{MPD_mean}, \code{MPD_sd}, \code{MPD_ses}).
#'   \code{\link{phylo_alpha}()} computes all these indices in one call, with
#'   the same names for all of them (\code{PSV}, \code{PSV_mean},
#'   \code{PSV_sd}, \code{PSV_ses}, ...); its \code{standardize} is
#'   \code{FALSE} by default, as the indices without exact null moments need
#'   randomizations. The standardized effect size of PSV is
#'   \code{(PSVs - PSV of the pool) / sqrt(vars)}, the \code{PSV_ses} of
#'   \code{phylo_alpha(standardize = TRUE)}.
#' @references Helmus M.R., Bland T.J., Williams C.K. & Ives A.R. 2007.
#'   Phylogenetic measures of biodiversity. American Naturalist, 169, E68-E83
#' @seealso \code{\link{phylo_alpha}} (all the indices, with standardized
#'   effect sizes), \code{\link{mpd}}, \code{\link{pd}}
#' @author Matthew Helmus \email{mrhelmus@@gmail.com}
#' @export
#' @rdname psd
#' @examples
#' psv(comm = comm_a, tree = phylotree)
psv <- function(comm, tree, compute.var = TRUE, scale.vcv = TRUE,
                prune.tree = FALSE, cpp = TRUE) {
  dat <- psd_prep(comm, tree, scale.vcv, prune.tree)
  x <- psd_compute(dat$comm, dat$Cmatrix, psv = TRUE, compute.var = compute.var, cpp = cpp)
  site_df(list(PSVs = x$PSVs, SR = x$SR, vars = if (compute.var) x$vars), dat$comm)
}

#' @rdname psd
#' @export
#'
psr <- function(comm, tree, compute.var = TRUE, scale.vcv = TRUE, prune.tree = FALSE, cpp = TRUE) {
  dat <- psd_prep(comm, tree, scale.vcv, prune.tree)
  x <- psd_compute(dat$comm, dat$Cmatrix, psv = TRUE, compute.var = compute.var, cpp = cpp)
  site_df(list(PSR = x$PSVs * x$SR, SR = x$SR, vars = if (compute.var) x$vars * x$SR^2),
          dat$comm)
}

#' @rdname psd
#' @export
pse <- function(comm, tree, scale.vcv = TRUE, prune.tree = FALSE, cpp = TRUE) {
  dat <- psd_prep(comm, tree, scale.vcv, prune.tree)
  x <- psd_compute(dat$comm, dat$Cmatrix, pse = TRUE, cpp = cpp)
  site_df(list(PSEs = x$PSEs, SR = x$SR), dat$comm)
}

#' @rdname psd
#' @export
psc <- function(comm, tree, scale.vcv = TRUE, prune.tree = FALSE, cpp = TRUE) {
  dat <- psd_prep(comm, tree, scale.vcv, prune.tree)
  x <- psd_compute(dat$comm, dat$Cmatrix, psc = TRUE, cpp = cpp)
  site_df(list(PSCs = x$PSCs, SR = x$SR), dat$comm)
}

#' @rdname psd
#' @export
psv.spp <- function(comm, tree, scale.vcv = TRUE, prune.tree = FALSE, cpp = TRUE) {
  dat <- psd_prep(comm, tree, scale.vcv, prune.tree)
  comm <- (dat$comm > 0) * 1
  Cmatrix <- dat$Cmatrix
  comm <- comm[rowSums(comm) > 1, , drop = FALSE]  # prune out locations with <2 species
  if (nrow(comm) == 0) stop("No site has two or more species.", call. = FALSE)

  # cut the species that are not found in the comm set after all communities with 1 species are removed
  indexcov <- colSums(comm) > 0
  Cmatrix <- Cmatrix[indexcov, indexcov, drop = FALSE]
  comm <- comm[, indexcov, drop = FALSE]
  nspecies <- ncol(comm)

  if (cpp) {
    # PSV of each site without each of its species, from the sums of the site
    n <- rowSums(comm)
    d <- diag(Cmatrix)
    tr <- drop(comm %*% d)
    CP <- comm %*% Cmatrix  # (C p_i)_j: sum of C_jk over the species k of site i
    q <- rowSums(CP * comm)
    psv_site <- (n * tr - q) / (n * (n - 1))
    obs.PSV <- mean(psv_site)
    dd <- matrix(d, nrow(comm), nspecies, byrow = TRUE)
    n1 <- n - 1
    loo <- (n1 * (tr - dd) - (q - 2 * CP + dd)) / (n1 * (n1 - 1))
    present <- comm > 0
    loo[!present] <- matrix(psv_site, nrow(comm), nspecies)[!present]
    loo[present & n1 < 2] <- NA
    spp.PSVs <- colMeans(loo, na.rm = TRUE)
  } else {
    obs.PSV <- mean(psd_compute(comm, Cmatrix, psv = TRUE, cpp = FALSE)$PSVs, na.rm = TRUE)
    spp.PSVs <- vector("numeric", nspecies)
    for (j in 1:nspecies) {
      spp.comm <- comm[, -j, drop = FALSE]
      spp.Cmatrix <- Cmatrix[-j, -j, drop = FALSE]
      spp.PSVs[j] <- mean(psd_compute(spp.comm, spp.Cmatrix, psv = TRUE, cpp = FALSE)$PSVs,
                          na.rm = TRUE)
    }
  }
  spp.PSVout <- (spp.PSVs - obs.PSV)/sum(abs(spp.PSVs - obs.PSV))
  names(spp.PSVout) <- colnames(comm)
  return(spp.PSVout)
}

#' @rdname psd
#' @export
psd <- function(comm, tree, compute.var = TRUE, scale.vcv = TRUE, prune.tree = FALSE, cpp = TRUE) {
  dat <- psd_prep(comm, tree, scale.vcv, prune.tree)
  x <- psd_compute(dat$comm, dat$Cmatrix, psv = TRUE, pse = TRUE, psc = TRUE,
                   compute.var = compute.var, cpp = cpp)
  if (compute.var) {
    cols <- list(PSVs = x$PSVs, vars = x$vars, PSCs = x$PSCs, PSR = x$PSVs * x$SR,
                 PSR_vars = x$vars * x$SR^2, PSEs = x$PSEs, SR = x$SR)
  } else {
    cols <- list(PSVs = x$PSVs, PSCs = x$PSCs, PSR = x$PSVs * x$SR, PSEs = x$PSEs, SR = x$SR)
  }
  site_df(cols, dat$comm)
}

#' Mean pairwise phylogenetic distance (MPD) and its exact standardized effect size (NRI)
#'
#' Calculate the mean pairwise phylogenetic distance (MPD) among the species of
#' each site and, with \code{standardize = TRUE}, its exact mean and standard
#' deviation when the species of a site are drawn at random from the species
#' pool, the standardized effect size (\code{MPD_ses}) and the net relatedness
#' index (NRI).
#'
#' MPD is the mean of the phylogenetic (patristic) distances between all pairs
#' of species of a site, and it is twice the PSV computed from the unscaled
#' phylogenetic var-cov matrix: \code{mpd(comm, tree)$MPD} equals
#' \code{2 * psv(comm, tree, scale.vcv = FALSE)$PSVs}, for any phylogeny.
#'
#' The null model draws the \code{SR} species of a site uniformly at random,
#' without replacement, from the species pool, keeping species richness (as the
#' "taxa.labels" or "richness" null models of randomization approaches do). The
#' pool is the set of species that are columns of \code{comm} and are in
#' \code{tree}: to use all the tips of the phylogeny as the pool, give \code{comm}
#' a column for each tip (with zeros for species absent from all sites). The mean
#' of MPD under this null model is the MPD of the pool, whatever the richness of
#' the site, and its variance is computed exactly (Tsirogiannis & Sandel 2016 give
#' the same values with algorithms on the tree), instead of being estimated from
#' randomizations as \code{picante::ses.mpd()} does, which is slow and inexact.
#' \code{MPD_ses = (MPD - MPD_mean) / MPD_sd} and \code{NRI = -MPD_ses} (Webb et al.
#' 2002): a positive NRI means species more closely related than expected by
#' chance (phylogenetic clustering). The null distribution of MPD is skewed for
#' small numbers of species, so \code{MPD_ses} is not normally distributed there.
#'
#' @inheritParams psv
#' @param comm Community data matrix, site as rows and species as columns, site
#'   names as row names; any value above zero is a presence (for MPD weighted by
#'   abundances, see \code{phylo_alpha(abundance = TRUE)}). A vector of one site,
#'   named by species, also works. Species not in \code{tree} are dropped with a message.
#' @param tree A phylogeny (class "phylo"), a phylogenetic var-cov matrix, or a
#'   phylogenetic distance matrix (with zeros on its diagonal, e.g. from
#'   \code{ape::cophenetic.phylo()}); matrices need species names as column names.
#' @param standardize Logical, default is TRUE: compute the mean and standard
#'   deviation of MPD under the null model, \code{MPD_ses} and NRI.
#' @return A data frame with one row per site: \code{MPD}, species richness
#'   \code{SR} and, with \code{standardize = TRUE}, \code{MPD_mean} and
#'   \code{MPD_sd} (mean and standard deviation of MPD under the null model),
#'   \code{MPD_ses} (standardized effect size) and \code{NRI}. NA for sites
#'   with fewer than two species (and \code{MPD_ses} and NRI for sites with all species of the pool, whose MPD does not vary).
#' @references Webb C.O., Ackerly D.D., McPeek M.A. & Donoghue M.J. 2002.
#'   Phylogenies and community ecology. Annual Review of Ecology and Systematics,
#'   33, 475-505.
#'
#'   Tsirogiannis C. & Sandel B. 2016. PhyloMeasures: a package for computing
#'   phylogenetic biodiversity measures and their statistical moments. Ecography,
#'   39, 709-714.
#' @seealso \code{\link{psv}}, \code{\link{pd}}, \code{\link{phylo_alpha}} (all the
#'   indices, with the same names; see the section on names in \code{\link{psd}})
#' @export
#' @examples
#' mpd(comm_a, phylotree)
mpd <- function(comm, tree, standardize = TRUE, prune.tree = FALSE, cpp = TRUE) {
  if (!inherits(tree, "phylo")) {
    tree <- check_cov_matrix(tree, dist_ok = TRUE)
    # a distance matrix D: PSV of -D / 2 is the mean of D / 2 over pairs
    if (all(diag(tree) == 0)) tree <- -tree / 2
  }
  dat <- psd_prep(comm, tree, scale.vcv = FALSE, prune.tree = prune.tree)
  x <- psd_compute(dat$comm, dat$Cmatrix, psv = TRUE, cpp = cpp)
  cols <- list(MPD = 2 * x$PSVs, SR = x$SR)
  if (standardize) {
    z <- psv_null_stats(cols$MPD, x$SR, dat$Cmatrix, k = 2, cpp = cpp)
    cols$MPD_mean <- z$mean
    cols$MPD_sd <- z$sd
    cols$MPD_ses <- z$ses
    cols$NRI <- -z$ses
  }
  site_df(cols, dat$comm)
}

# Community data as a numeric site x species matrix, checked, and aligned with
# the phylogenetic var-cov matrix (see align_comm_V()).
psd_prep <- function(comm, tree, scale.vcv, prune.tree) {
  align_comm_V(comm_matrix(comm), tree, prune.tree = prune.tree, scale.vcv = scale.vcv)
}

comm_matrix <- function(comm) {
  if (inherits(comm, "Matrix")) comm <- as.matrix(comm)
  if (is.null(dim(comm))) { # one site, as a vector named by species
    if (!is.numeric(comm) && !is.logical(comm)) {
      stop("`comm` must be a site by species matrix or data frame of numbers.", call. = FALSE)
    }
    comm <- matrix(comm, nrow = 1, dimnames = list(NULL, names(comm)))
  }
  if (is.data.frame(comm)) {
    num <- vapply(comm, function(x) is.numeric(x) || is.logical(x), logical(1))
    if (!all(num)) {
      stop("`comm` must have only numbers (abundances or 0/1); not numeric: ",
           name_list(names(comm)[!num]), ". Give site names as row names.", call. = FALSE)
    }
    comm <- as.matrix(comm)
  }
  if (!is.matrix(comm) || !(is.numeric(comm) || is.logical(comm))) {
    stop("`comm` must be a site by species matrix or data frame of numbers.", call. = FALSE)
  }
  storage.mode(comm) <- "double"
  rn <- rownames(comm)
  if (anyDuplicated(rn)) {
    # (only matrices: the row names of data frames are unique)
    rownames(comm) <- make.unique(rn)
    message("Duplicated site names (row names of `comm`) made unique with make.unique(): ",
            name_list(unique(rn[duplicated(rn)])), ".")
  }
  if (anyNA(comm)) {
    bad <- which(rowSums(is.na(comm)) > 0)
    stop("`comm` has missing values (NA) in ", length(bad), " site(s) (rows ",
         name_list(if (is.null(rownames(comm))) bad else rownames(comm)[bad]),
         "). Replace them with 0 if the species are absent, or remove these sites.",
         call. = FALSE)
  }
  if (any(is.infinite(comm))) {
    stop("`comm` has infinite values; use abundances or presence/absence (0/1).",
         call. = FALSE)
  }
  if (any(comm < 0)) {
    stop("`comm` has negative values; use abundances or presence/absence (0/1).",
         call. = FALSE)
  }
  comm
}

# One data frame of the metrics, one row per site (NULL columns are left out)
site_df <- function(cols, comm) {
  cols <- cols[!vapply(cols, is.null, logical(1))]
  out <- as.data.frame(lapply(cols, unname), col.names = names(cols),
                       check.names = FALSE)
  rn <- rownames(comm)
  if (!is.null(rn)) row.names(out) <- rn # (unique: see comm_matrix())
  out
}

# PSV (with its expected variance), PSE and PSC of each site (row) of comm,
# for the aligned var-cov matrix Cmatrix. PSV and PSC use presence/absence,
# PSE abundances. NA for sites with fewer than 2 species.
psd_compute <- function(comm, Cmatrix, psv = FALSE, pse = FALSE, psc = FALSE,
                        compute.var = FALSE, cpp = TRUE) {
  pa <- (comm > 0) * 1
  SR <- rowSums(pa)
  out <- list(SR = SR)
  if (cpp) {
    stats <- comm_cov_stats_cpp(if (pse) comm else pa, Cmatrix,
                                weighted = pse, maxrel = psc)
    d <- diag(Cmatrix)
    one <- SR < 2
    if (psv) {
      tr <- drop(pa %*% d)
      x <- (SR * tr - stats[, 1]) / (SR * (SR - 1))
      x[one] <- NA
      out$PSVs <- x
    }
    if (pse) {
      N <- rowSums(comm)
      trw <- drop(comm %*% d)
      x <- (N * trw - stats[, 2]) / (N^2 - N * N / SR)
      x[one] <- NA
      out$PSEs <- x
    }
    if (psc) {
      x <- 1 - stats[, 3] / SR
      x[one] <- NA
      out$PSCs <- x
    }
  } else {
    nlocations <- nrow(comm)
    if (psv) {
      PSVs <- vector(mode = "numeric", length = nlocations)
      for (i in seq_len(nlocations)) {
        index <- which(pa[i, ] > 0)  # species present
        n <- length(index)  # number of species present
        if (n > 1) {
          C <- Cmatrix[index, index]  # C for individual locations
          PSVs[i] <- (n * sum(diag(as.matrix(C))) - sum(C)) / (n * (n - 1))
        } else {
          PSVs[i] <- NA
        }
      }
      out$PSVs <- PSVs
    }
    if (pse) {
      PSEs <- vector("numeric", nlocations)
      for (i in seq_len(nlocations)) {
        index <- which(comm[i, ] > 0)  # species present
        n <- length(index)  # location species richness
        if (n > 1) {
          C <- Cmatrix[index, index, drop = FALSE]  # C for individual locations
          N <- sum(comm[i, ])  # location total abundance
          M <- comm[i, index]  # species abundance column
          mbar <- mean(M)  # mean species abundance
          PSEs[i] <- (N * t(diag(C)) %*% M - t(M) %*% C %*% M) / (N^2 - N * mbar)
        } else {
          PSEs[i] <- NA
        }
      }
      out$PSEs <- PSEs
    }
    if (psc) {
      PSCs <- vector("numeric", nlocations)
      for (i in seq_len(nlocations)) {
        index <- which(pa[i, ] > 0)  # species present
        n <- length(index)  # number of species present
        if (n > 1) {
          C <- Cmatrix[index, index, drop = FALSE]  # C for individual locations
          diag(C) <- -1
          PSCs[i] <- 1 - (sum(apply(C, 1, max)) / n)
        } else {
          PSCs[i] <- NA
        }
      }
      out$PSCs <- PSCs
    }
  }
  if (psv && compute.var) out$vars <- psv_expected_var(SR, Cmatrix, cpp)
  out
}

# The mean and variance of PSV for a site of richness SR, with its species
# drawn at random (without replacement) from the species of Cmatrix (the
# pool); exact, see psv_null_moments_cpp() in src/psv.cpp. Helmus et al.
# (2007, eq. 3 and B4) counted only part of the covariances between pairs of
# species that share a species.
psv_null_moments <- function(Cmatrix, cpp = TRUE) {
  N <- ncol(Cmatrix)
  if (N < 2) return(c(NA_real_, NA_real_, NA_real_, NA_real_))
  if (cpp) return(psv_null_moments_cpp(Cmatrix))
  d <- diag(Cmatrix)
  A <- outer(d, d, "+") / 2 - Cmatrix  # PSV is the mean of A over pairs
  abar <- mean(A[upper.tri(A)])
  X <- A - abar
  diag(X) <- 0
  A1 <- sum(X^2) / 2
  A2 <- sum(rowSums(X)^2) - 2 * A1
  A3 <- -A1 - A2
  c(abar, A1 / (N * (N - 1)),
    if (N > 2) A2 / (N * (N - 1) * (N - 2)) else 0,
    if (N > 3) A3 / (N * (N - 1) * (N - 2) * (N - 3)) else 0)
}

# Mean, standard deviation and standardized effect size of k * PSV (value), for
# sites of SR species drawn at random from the pool (the species of Cmatrix);
# k is a number or one per site. NA for sites with fewer than two species, and
# SES also for sites with all species of the pool.
psv_null_stats <- function(value, SR, Cmatrix, k = 1, cpp = TRUE,
                           moments = psv_null_moments(Cmatrix, cpp)) {
  mean <- ifelse(SR > 1, k * moments[1], NA_real_)
  sd <- k * sqrt(psv_expected_var(SR, Cmatrix, moments = moments))
  ses <- (value - mean) / sd
  ses[!is.finite(ses)] <- NA
  list(mean = mean, sd = sd, ses = ses)
}

psv_expected_var <- function(SR, Cmatrix, cpp = TRUE, moments = psv_null_moments(Cmatrix, cpp)) {
  nspecies <- ncol(Cmatrix)
  vars <- rep(NA_real_, length(SR))
  if (nspecies < 2) return(vars)
  ok <- SR > 1
  n <- SR[ok]
  v <- 4 / (n * (n - 1)) * (moments[2] + (n - 2) * moments[3] + (n - 2) * (n - 3) * moments[4])
  v[n == nspecies] <- 0  # all species of the pool: PSV does not vary
  vars[ok] <- pmax(v, 0) # rounding errors near n = nspecies
  vars
}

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
  check_brlen(tree)
  tree <- ape::reorder.phylo(tree, "postorder")
  tip_col <- match(tree$tip.label, sp) - 1L
  tip_col[is.na(tip_col)] <- -1L
  list(comm = comm, pa = (comm > 0) * 1, tree = tree, tip_col = as.integer(tip_col),
       in_tree = in_tree)
}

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
  if (!is_whole_number(reps) || reps < 0 || reps == 1)
    stop("`reps` must be 0 or a whole number of randomizations of at least 2.", call. = FALSE)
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
