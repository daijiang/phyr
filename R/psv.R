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
