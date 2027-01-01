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
#' @param comm_1 A site by species data frame or matrix, with sites as rows and species as columns.
#' @param comm_2 An optional second site by species data frame. It should have the same number of rows as comm_1.
#'   This can be useful if we want to calculate temporal beta diversity, i.e. changes of the same site over time.
#'   Because data of the same site are not independent, setting comm_2 will use both communities as species pool
#'   to calculate expected PCD.
#' @param tree The phylogeny for all species, with "phylo" as class; or a var-cov matrix
#'   with species names as column names (scaled to a correlation matrix, as the
#'   var-cov matrix of a phylogeny is).
#' @param reps Number of random draws, default is 1000 times. A draw is a random community of
#'   each species richness and a random pair of species of the pool, as in Ives & Helmus (2010).
#'   With \code{cpp = TRUE}, the average over all the pairs of species is computed for each random
#'   community, with the same expected value and much less variation, so that fewer
#'   communities (at least 30) give estimates at least as precise as \code{reps} draws.
#' @param cpp Whether to use loops written with c++, default is TRUE. \code{FALSE} uses R
#'   code, which is slower. The random draws of the
#'   two differ, so that the same seed gives different (equally valid) estimates of \code{psv_bar}.
#'   With \code{cpp = TRUE} and more than 500 species, a phylogeny (the fastest) and its
#'   var-cov matrix also give different estimates for the same seed.
#' @return A list with species richness of the pool (`nsp_pool`), expected PSV (`psv_bar`),
#'   PSV of the pool (`psv_pool`), the unique numbers of species richness across sites
#'   (`nsr`), and the species of the pool (`sp_pool`, used by [pcd()] to check its
#'   communities).
#' @examples
#' # the expected PCD of random pairs of sites, used by pcd()
#' pp <- pcd_pred(comm_a, tree = phylotree, reps = 100)
#' str(pp)
#' @export
#'
pcd_pred = function(comm_1, comm_2 = NULL, tree, reps = 10^3, cpp = TRUE) {
  # pcd_pred(comm, phylogeny): the phylogeny given as the second argument
  if (inherits(comm_2, "phylo")) {
    if (!missing(tree))
      phyr_abort("`comm_2` is a phylogeny: give the second community data as `comm_2` ",
                 "and the phylogeny as `tree`.")
    tree = comm_2
    comm_2 = NULL
  }
  if (!is_whole_number(reps) || reps < 1)
    phyr_abort("`reps` must be a positive whole number of random draws.")
  # presence/absence; the species pool: all columns of the communities
  comm_1 = (comm_matrix(comm_1) > 0) * 1
  if (!is.null(comm_2)) comm_2 = (comm_matrix(comm_2) > 0) * 1
  sp_pool = unique(c(colnames(comm_1), colnames(comm_2)))
  # correlation matrix of the pool, as psv() (the covariances of the whole
  # phylogeny, from its root): the same for a phylogeny and its var-cov matrix
  pool = matrix(1, 1, length(sp_pool), dimnames = list(NULL, sp_pool))
  # (along the phylogeny, without the matrix: much faster for large pools)
  along_tree = cpp && inherits(tree, "phylo")
  if (along_tree) {
    pool_tree = pcd_pool_tree(pool, tree)
    sp_pool = pool_tree$sp
  } else {
    V = align_comm_V(pool, tree, scale.vcv = TRUE)$Cmatrix
    sp_pool = colnames(V)
  }
  if (length(sp_pool) < 2)
    phyr_abort("The species pool (the species of the communities that are in `tree`) ",
               "needs at least two species.")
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
    SSii = if (along_tree) {
      predict_tree_cpp(nsr, reps, pool_tree$parent, pool_tree$child, pool_tree$len, pool_tree$n_nodes,
                       pool_tree$tip, pool_tree$height)
    } else {
      predict_cpp(nsr, reps, V)
    }
  } else {
    SSii = vector("numeric", length(nsr))
    n1 = 2  # the number of n1 does not matter
    for (n2 in seq_along(nsr)) {
      temp = array(0, reps)
      for (i.rep in 1:reps) {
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
        temp[i.rep] = SS11
      }
      SSii[n2] = mean(temp)
    }
  }
  names(SSii) = as.character(nsr)

  SCii = if (along_tree) pool_tree$psv else 1 - (sum(V) - sum(diag(V)))/(n * (n - 1))

  return(list(nsp_pool = n, psv_bar = SSii, psv_pool = SCii, nsr = nsr, sp_pool = sp_pool))
}

# The species pool of pcd_pred() (pool: a matrix with the species as column
# names) on a phylogeny: the edges in postorder, the tips of the species, their
# heights, and the PSV of the pool. With the checks and the order of the species of
# align_comm_V(). The sum of the correlation matrix is that over the branches
# of length * s^2, with s the sum of 1 / sqrt(height) of the species below the branch.
pcd_pool_tree = function(pool, tree) {
  comm_sp = check_comm_species(pool)
  phy = ape::reorder.phylo(check_phylo(tree), "postorder")
  tip = which(phy$tip.label %in% comm_sp)
  sp = phy$tip.label[tip]
  check_species_overlap(comm_sp, sp, "phylogeny")
  height = ape::node.depth.edgelength(phy)[tip]
  check_heights(height, sp)
  parent = phy$edge[, 1]
  child = phy$edge[, 2]
  n_nodes = length(phy$tip.label) + phy$Nnode
  s = numeric(n_nodes)
  s[tip] = 1 / sqrt(height)
  for (i in seq_along(parent)) s[parent[i]] = s[parent[i]] + s[child[i]]
  n = length(tip)
  list(sp = sp, tip = tip, height = height, parent = parent, child = child, len = phy$edge.length, n_nodes = n_nodes,
       psv = 1 - (sum(phy$edge.length * s[child]^2) - n) / (n * (n - 1)))
}

# The expected PSV of pcd_pred() by species richness: nsr and psv_bar in the same order
# (psv_bar has the richness as names, which can be in another order than nsr if it was
# changed), checked
pcd_expected_psv = function(expectation) {
  psv_bar = expectation$psv_bar
  nsr = expectation$nsr
  # (none for communities without species)
  if (!is.numeric(psv_bar) || !is.numeric(nsr) || length(nsr) != length(psv_bar)) {
    phyr_abort("`expectation` should be a result of pcd_pred(): psv_bar and nsr should have the same length.")
  }
  if (length(nsr) && !is.null(names(psv_bar))) {
    i = match(as.character(nsr), names(psv_bar))
    if (anyNA(i) || anyDuplicated(names(psv_bar))) {
      phyr_abort("`expectation`: the names of psv_bar should be the numbers of species in nsr.")
    }
    psv_bar = psv_bar[i]
  } else {
    names(psv_bar) = as.character(nsr)
  }
  if (anyNA(nsr) || anyDuplicated(nsr) || any(nsr < 1 | nsr != round(nsr) | nsr > expectation$nsp_pool)) {
    phyr_abort("`expectation`: nsr should be different numbers of species, from one to nsp_pool.")
  }
  if (!all(is.finite(psv_bar))) phyr_abort("`expectation`: psv_bar should not have missing or infinite values.")
  list(nsr = nsr, psv_bar = psv_bar)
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
#'   \code{D_pairwise} and the Sorensen dissimilarity \code{dsor_pairwise}. For sites with the
#'   same species, \code{PCD} and \code{PCDc} are 0 and \code{PCDp}, their ratio, is \code{NA}; all are
#'   \code{NA} where they are not defined (\code{PCD} of two sites of one species each, or of two
#'   sites with all the species of the pool).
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
  expected = pcd_expected_psv(expectation)
  nsr = expected$nsr
  SSii = expected$psv_bar
  SCii = expectation$psv_pool
  # the species of the communities must be in the pool of the expectation
  # (sp_pool; not in the results of pcd_pred() of phyr before 1.9.7)
  if (!is.null(expectation$sp_pool)) {
    out.pool = setdiff(colnames(comm)[colSums(comm) > 0], expectation$sp_pool)
    if (length(out.pool)) {
      phyr_abort("Species of comm are not in the species pool of `expectation`: ",
                 name_list(out.pool),
                 ". Compute the expectation with pcd_pred() from a pool that includes them.")
    }
  }

  richness = sort(unique(rowSums(comm)))
  missing_nsr = richness[richness %nin% nsr]
  if (length(missing_nsr)) {
    phyr_abort("`expectation` has no expected PSV (psv_bar) for sites with ",
               name_list(missing_nsr), " species. Compute it with pcd_pred() from these ",
               "communities, or from communities that have all these numbers of species.")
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
    # (no pairs with less than two sites)
    for (i in seq_len(max(m - 1, 0))) {
      if(verbose) cat(i, " ")
      for (j in (i + 1):m) {
        # cat('i = ', i, ', j = ', j, '\n')
        pick1 = (1:n)[comm[i, ] == 1]
        pick2 = (1:n)[comm[j, ] == 1]

        n1 = length(pick1)
        n2 = length(pick2)

        cov.mat = V[c(pick1, pick2), c(pick1, pick2)]
        # cat('dim of C: ', dim(C), ' n1 = ', n1, ' n2 = ', n2, '\n')
        C11 = cov.mat[1:n1, 1:n1]
        C22 = cov.mat[(n1 + 1):(n1 + n2), (n1 + 1):(n1 + n2)]
        C12 = cov.mat[1:n1, (n1 + 1):(n1 + n2)]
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
        pcd.value = if (n1 * SC11 + n2 * SC22 > 0) (n1 * SS11 + n2 * SS22)/(n1 * SC11 + n2 * SC22) else NA

        # (sites with the same species: exactly zero, not rounding errors)
        if (identical(pick1, pick2) && !is.na(pcd.value)) pcd.value = 0

        dsor = 1 - 2 * length(intersect(pick1, pick2))/(n1 + n2)

        pred.D = unname((n1 * SSii[as.character(n2)] + n2 * SSii[as.character(n1)])/(n1 * SCii + n2 * SCii))
        pred.dsor = 1 - 2 * n1 * n2/((n1 + n2) * nsp_pool)

        ratio = function(a, b) if (is.na(a) || is.na(b) || abs(b) < 1e-12) NA_real_ else a/b
        PCD[i, j] = ratio(pcd.value, pred.D)
        PCDc[i, j] = ratio(dsor, pred.dsor)
        PCDp[i, j] = ratio(PCD[i, j], PCDc[i, j])
        D_pairwise[i, j] = pcd.value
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
    phyr_abort("`abundance = TRUE` weights PhyloSor and UniFrac only; ",
               "PCD uses presence/absence.")
  if (...length() && "pcd" %nin% index)
    phyr_abort("Arguments in `...` are only used with index = \"pcd\": ",
               name_list(names(list(...))))
  no_multi <- intersect(index, c(if (abundance) "unifrac", "pcd"))
  if (!pairwise && length(no_multi)) {
    what <- name_list(c(unifrac = "weighted UniFrac", pcd = "PCD")[no_multi])
    if (length(no_multi) == length(index))
      phyr_abort("No multiple-site version of ", what, ": use pairwise = TRUE.")
    phyr_inform("No multiple-site version of ", what, ": NA.")
  }
  branch <- setdiff(index, "pcd")
  if (length(branch) && !inherits(tree, "phylo"))
    phyr_abort("PhyloSor and UniFrac need a phylogeny (class \"phylo\") as `tree`; ",
               "only PCD also works with a var-cov matrix.")
  comm <- comm_prep(comm, tree)
  if (nrow(comm) < 2) phyr_abort("At least two sites are needed.")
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
                              pairwise, labs, total.only = !partition)
      } else if (idx == "phylosor") {
        # phylogenetic Bray-Curtis, on the abundances as given
        x <- beta_from_shared(shared(dat$comm, FALSE), "sorensen", pairwise, labs, total.only = !partition)
        names(x)[names(x) != "total"] <- c("balanced", "gradient")
      } else if (!pairwise) {
        x <- list(total = NA_real_)   # weighted UniFrac: no multiple-site version
      } else {
        # weighted UniFrac: the Sorensen (Bray-Curtis) form on relative
        # abundances, without components
        tot <- rowSums(dat$comm[, dat$in_tree, drop = FALSE])
        sh <- shared(dat$comm / ifelse(tot > 0, tot, 1), FALSE)
        x <- beta_from_shared(sh, "sorensen", pairwise, labs, total.only = TRUE)["total"]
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
# Only the total with total.only (without the partition). The matrix is used once, for its lower
# triangle: the other vectors have one value per pair.
beta_from_shared <- function(sh, family, pairwise, labs, total.only = FALSE) {
  S <- sh$A
  n <- nrow(S)
  own <- diag(S)
  a <- S[lower.tri(S)]
  # branch length (weighted) of each site of the pairs not shared with the other
  b <- pmax(own[sequence((n - 1):0, from = seq_len(n) + 1)] - a, 0)
  only.second <- pmax(rep.int(own, (n - 1):0) - a, 0)
  if (pairwise) {
    parts <- if (total.only) {
      list(total = (b + only.second) / (if (family == "sorensen") 2 * a + b + only.second else a + b + only.second))
    } else {
      beta_parts(family, a, pmin(b, only.second), pmax(b, only.second))
    }
    lapply(parts, function(v) {
      v[!is.finite(v)] <- NA
      structure(v, Labels = labs, Size = n, class = "dist", Diag = FALSE, Upper = FALSE)
    })
  } else {
    # multiple-site version (Baselga 2010, 2013; Leprieur et al. 2012)
    x <- beta_parts(family, sh$multi, sum(pmin(b, only.second)), sum(pmax(b, only.second)))
    lapply(x, function(v) if (is.finite(v)) v else NA_real_)
  }
}

# A data frame with a row per pair of sites, in the order of dist objects
# (site1 < site2 in the order of the sites), and a column per dist object
dist_long <- function(out, labs) {
  n <- length(labs)
  first <- rep(seq_len(n - 1), (n - 1):1)
  second <- sequence((n - 1):1, from = 2:n)
  out.df <- data.frame(site1 = labs[first], site2 = labs[second])
  for (nm in names(out)) out.df[[nm]] <- as.vector(out[[nm]])
  out.df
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
  dot.args <- list(...)
  if (is.null(dot.args$verbose)) dot.args$verbose <- FALSE
  x <- do.call(pcd, c(list(comm = comm, tree = tree), dot.args))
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
