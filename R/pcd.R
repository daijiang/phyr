# beta phylo diversity ----

#' Predicted PCD with species pool
#'
#' This function will calculate expected PCD from one or two sets of communities (depends on the species pool)
#'
#' The species pool is all the species (columns) of \code{comm_1} (and
#' \code{comm_2}) that are in \code{tree}, also those that are absent from all
#' sites, as for \code{\link{psv}()}: add columns of zeros to include species
#' of a regional pool. The correlation matrix of the species is computed from
#' the whole phylogeny (from its root), so that a phylogeny and its var-cov
#' matrix give the same results.
#'
#' @param comm_1 A site by species dataframe or matrix, with sites as rows and species as columns.
#' @param comm_2 An optional second site by species data frame. It should have the same number of rows as comm_1.
#'   This can be useful if we want to calculate temporal beta diversity, i.e. changes of the same site over time.
#'   Because data of the same site are not independent, setting comm_2 will use both communities as species pool
#'   to calculate expected PCD.
#' @param tree The phylogeny for all species, with "phylo" as class; or a var-cov matrix
#'   with species names as column names (scaled to a correlation matrix, as the
#'   var-cov matrix of a phylogeny is).
#' @param reps Number of random draws, default is 1000 times.
#' @param cpp Whether to use loops written with c++, default is TRUE. If you came across with errors, try to
#'   set cpp = FALSE. This normally will run without errors, but slower. The random draws of the
#'   two differ, so that the same seed gives different (equally valid) estimates of \code{psv_bar}.
#' @return A list with species richness of the pool (`nsp_pool`), expected PSV (`psv_bar`),
#'   PSV of the pool (`psv_pool`), the unique numbers of species richness across sites
#'   (`nsr`), and the species of the pool (`sp_pool`, used by [pcd()] to check its
#'   communities).
#' @export
#'
pcd_pred = function(comm_1, comm_2 = NULL, tree, reps = 10^3, cpp = TRUE) {
  # pcd_pred(comm, phylogeny): the phylogeny given as the second argument
  if (inherits(comm_2, "phylo")) {
    if (!missing(tree))
      stop("`comm_2` is a phylogeny: give the second community data as `comm_2` ",
           "and the phylogeny as `tree`.", call. = FALSE)
    tree = comm_2
    comm_2 = NULL
  }
  if (!is_whole_number(reps) || reps < 1)
    stop("`reps` must be a positive whole number of random draws.", call. = FALSE)
  # presence/absence; the species pool: all columns of the communities
  comm_1 = (comm_matrix(comm_1) > 0) * 1
  if (!is.null(comm_2)) comm_2 = (comm_matrix(comm_2) > 0) * 1
  sp_pool = unique(c(colnames(comm_1), colnames(comm_2)))
  # correlation matrix of the pool, as psv() (the covariances of the whole
  # phylogeny, from its root): the same for a phylogeny and its var-cov matrix
  pool = matrix(1, 1, length(sp_pool), dimnames = list(NULL, sp_pool))
  V = align_comm_V(pool, tree, scale.vcv = TRUE)$Cmatrix
  sp_pool = colnames(V)
  if (length(sp_pool) < 2)
    stop("The species pool (the species of the communities that are in `tree`) ",
         "needs at least two species.", call. = FALSE)
  comm_1 = rm_site_noobs(comm_1[, colnames(comm_1) %in% sp_pool, drop = FALSE], warn = TRUE)
  if (!is.null(comm_2))
    comm_2 = rm_site_noobs(comm_2[, colnames(comm_2) %in% sp_pool, drop = FALSE], warn = TRUE)

  # m=number of communities; n=number of species; nsr=maximum sp richness value across all communities
  n = length(sp_pool)
  if (is.null(comm_2)) {
    nsr = unique(rowSums(comm_1))
  } else {
    nsr = unique(c(rowSums(comm_1), rowSums(comm_2)))
  }

  if (cpp) {
    SSii = predict_cpp(n = n, nsr, reps = reps, V = V)
  } else {
    SSii = vector("numeric", length(nsr))
    n1 = 2  # the number of n1 does not matter
    for (n2 in 1:length(nsr)) {
      temp = array(0, reps)
      for (t in 1:reps) {
        rp = sample(n)
        pick1 = rp[1:n1]

        rp = sample(n)
        pick2 = rp[1:nsr[n2]]

        C11 = V[pick1, pick1]
        C22 = V[pick2, pick2]
        C12 = V[pick1, pick2]

        invC22 = solve(C22)
        # S11 = C11 - C12%*%invC22%*%t(C12)
        S11 = C11 - tcrossprod(C12 %*% invC22, C12)
        SS11 = (n1 * sum(diag(S11)) - sum(S11))/(n1 * (n1 - 1))
        temp[t] = SS11
      }
      SSii[n2] = mean(temp)
    }
  }
  names(SSii) = as.character(nsr)

  SCii = 1 - (sum(V) - sum(diag(V)))/(n * (n - 1))

  return(list(nsp_pool = n, psv_bar = SSii, psv_pool = SCii, nsr = nsr, sp_pool = sp_pool))
}

#' pairwise site phylogenetic community dissimilarity (PCD) within a community
#'
#' Calculate pairwise site PCD, users can specify expected values from \code{pcd_pred()}.
#'
#' @param comm A site by species data frame or matrix, sites as rows.
#' @param tree A phylogeny for species, or a var-cov matrix with species names as column
#'   names (scaled to a correlation matrix, as the var-cov matrix of a phylogeny is).
#'   Species with identical rows in the var-cov matrix (e.g. tips joined by branches
#'   of length zero) are allowed with \code{cpp = TRUE}: they count as one species
#'   in the conditional covariances.
#' @param expectation The result of \code{pcd_pred()} (\code{nsp_pool}, \code{psv_bar},
#'   \code{psv_pool}, \code{nsr} and \code{sp_pool}). If \code{NULL} (default), it is computed
#'   from \code{comm} with \code{pcd_pred()}. The species of \code{comm} must be in its pool
#'   (an error otherwise).
#' @param cpp Whether to use loops written with c++, default is TRUE.
#' @param verbose Whether to print the progress (the index of each site).
#' @param ... Arguments passed to \code{pcd_pred()} when \code{expectation} is \code{NULL}
#'   (e.g. \code{reps}).
#' @return A list of \code{dist} objects: \code{PCD}, its compositional (\code{PCDc}) and
#'   phylogenetic (\code{PCDp}) components (\code{PCD = PCDc * PCDp}), and the unstandardized
#'   \code{D_pairwise} and the Sorensen dissimilarity \code{dsor_pairwise}.
#' @references Ives, A. R., & Helmus, M. R. 2010. Phylogenetic metrics of community similarity. 
#'   The American Naturalist, 176(5), E128-E142.
#' @seealso \code{\link{phylo_beta}}, which also gives PCD, with PhyloSor and UniFrac
#' @export
#' @examples
#' x1 = pcd_pred(comm_1 = comm_a, comm_2 = comm_b, tree = phylotree, reps = 100)
#' pcd(comm = comm_a, tree = phylotree, expectation = x1)
pcd = function(comm, tree, expectation = NULL, cpp = TRUE, verbose = FALSE, ...) {
  # presence/absence, and the correlation matrix of the species (as in
  # pcd_pred(): the covariances of the whole phylogeny, so that D does not
  # depend on the other species of the pool)
  comm = (comm_matrix(comm) > 0) * 1
  dat = align_comm_V(comm, tree, scale.vcv = TRUE)
  V = dat$Cmatrix
  comm = rm_site_noobs(dat$comm, warn = TRUE)
  if (is.null(expectation)) {
    # (from the checked communities: the same pool, without repeating messages)
    expectation = pcd_pred(comm_1 = comm, tree = tree, ...)
  }
  nsp_pool = expectation$nsp_pool
  nsr = expectation$nsr
  SSii = expectation$psv_bar
  SCii = expectation$psv_pool
  # the species of the communities must be in the pool of the expectation
  # (sp_pool; not in the results of pcd_pred() of phyr before 1.9.7)
  if (!is.null(expectation$sp_pool)) {
    out.pool = setdiff(colnames(comm)[colSums(comm) > 0], expectation$sp_pool)
    if (length(out.pool)) {
      stop("Species of comm are not in the species pool of `expectation`: ",
           paste(utils::head(out.pool, 5), collapse = ", "), if (length(out.pool) > 5) ", ...",
           ". Compute the expectation with pcd_pred() from a pool that includes them.",
           call. = FALSE)
    }
  }

  richness = sort(unique(rowSums(comm)))
  missing_nsr = richness[richness %nin% nsr]
  if (length(missing_nsr)) {
    stop("`expectation` has no expected PSV (psv_bar) for sites with ",
         name_list(missing_nsr), " species. Compute it with pcd_pred() from these ",
         "communities, or from communities that have all these numbers of species.",
         call. = FALSE)
  }

  if (cpp) {
    xxx = pcd2_loop(SSii, nsr, SCii, as.matrix(comm), V, nsp_pool, verbose)
    PCD = xxx$PCD
    PCDc = xxx$PCDc
    PCDp = xxx$PCDp
    D_pairwise = xxx$D_pairwise
    dsor_pairwise = xxx$dsor_pairwise
  } else {
    # m=number of communities; n=number of species; nsr=maximum sp rich value across all communities
    m = dim(comm)[1]
    n = dim(comm)[2]

    # calculate PCD
    PCD = array(NA, c(m, m))
    PCDc = array(NA, c(m, m))
    PCDp = array(NA, c(m, m))
    D_pairwise = array(NA, c(m, m))
    dsor_pairwise = array(NA, c(m, m))
    for (i in 1:(m - 1)) {
      if(verbose) cat(i, " ")
      for (j in (i + 1):m) {
        # cat('i = ', i, ', j = ', j, '\n')
        pick1 = (1:n)[comm[i, ] == 1]
        pick2 = (1:n)[comm[j, ] == 1]

        n1 = length(pick1)
        n2 = length(pick2)

        C = V[c(pick1, pick2), c(pick1, pick2)]
        # cat('dim of C: ', dim(C), ' n1 = ', n1, ' n2 = ', n2, '\n')
        C11 = C[1:n1, 1:n1]
        C22 = C[(n1 + 1):(n1 + n2), (n1 + 1):(n1 + n2)]
        C12 = C[1:n1, (n1 + 1):(n1 + n2)]
        if (is.null(dim(C12))) {
          if (is.null(dim(C22))) {
            C12 = as.matrix(C12)
          } else {
            C12 = t(as.matrix(C12))
          }
        }

        invC11 = solve(C11)
        # S22 = C22 - t(C12)%*%invC11%*%C12
        S22 = C22 - crossprod(C12, invC11) %*% C12

        invC22 = solve(C22)
        # S11 = C11 - C12%*%invC22%*%t(C12)
        S11 = C11 - tcrossprod(C12 %*% invC22, C12)
        if (n1 > 1) {
          SC11 = (n1 * sum(diag(C11)) - sum(C11))/(n1 * (n1 - 1))
          SS11 = (n1 * sum(diag(S11)) - sum(S11))/(n1 * (n1 - 1))
        } else {
          SC11 = (n1 * sum(diag(C11)) - sum(C11))/(n1 * n1)
          SS11 = (n1 * sum(diag(S11)) - sum(S11))/(n1 * n1)
        }
        if (n2 > 1) {
          SC22 = (n2 * sum(diag(C22)) - sum(C22))/(n2 * (n2 - 1))
          SS22 = (n2 * sum(diag(S22)) - sum(S22))/(n2 * (n2 - 1))
        } else {
          SC22 = (n2 * sum(diag(C22)) - sum(C22))/(n2 * n2)
          SS22 = (n2 * sum(diag(S22)) - sum(S22))/(n2 * n2)
        }

        # (two sites of one species each: 0 / 0, NA)
        D = if (n1 * SC11 + n2 * SC22 > 0) (n1 * SS11 + n2 * SS22)/(n1 * SC11 + n2 * SC22) else NA

        dsor = 1 - 2 * length(intersect(pick1, pick2))/(n1 + n2)

        pred.D = unname((n1 * SSii[as.character(n2)] + n2 * SSii[as.character(n1)])/(n1 * SCii + n2 * SCii))
        pred.dsor = 1 - 2 * n1 * n2/((n1 + n2) * nsp_pool)

        PCD[i, j] = D/pred.D
        PCDc[i, j] = dsor/pred.dsor
        PCDp[i, j] = PCD[i, j]/PCDc[i, j]
        D_pairwise[i, j] = D
        dsor_pairwise[i, j] = dsor
      }
    }
  }

  colnames(PCD) = rownames(comm)
  rownames(PCD) = rownames(comm)
  colnames(PCDc) = rownames(comm)
  rownames(PCDc) = rownames(comm)
  colnames(PCDp) = rownames(comm)
  rownames(PCDp) = rownames(comm)
  colnames(D_pairwise) = rownames(comm)
  rownames(D_pairwise) = rownames(comm)
  colnames(dsor_pairwise) = rownames(comm)
  rownames(dsor_pairwise) = rownames(comm)

  output = list(PCD = as.dist(t(PCD)), PCDc = as.dist(t(PCDc)),
                PCDp = as.dist(t(PCDp)), D_pairwise = as.dist(t(D_pairwise)),
                dsor_pairwise = as.dist(t(dsor_pairwise)))

  output
}
