# Community phylogenetic metrics: psv(), psr(), pse(), psc(), psd() (Helmus et
# al. 2007), pcd() (Ives & Helmus 2010), and vcv2()

# without the messages and the progress printed by pcd_pred() and pcd()
quiet_c <- function(expr) {
  utils::capture.output(out <- suppressWarnings(suppressMessages(expr)))
  out
}

test_that("psv(), psr(), pse() and psc() are the columns of psd()", {
  x <- quiet_c(psd(comm_a, phylotree))
  expect_equal(psv(comm_a, phylotree)$PSVs, x$PSVs)
  expect_equal(psr(comm_a, phylotree)$PSR, x$PSR)
  expect_equal(pse(comm_a, phylotree)$PSEs, x$PSEs)
  expect_equal(psc(comm_a, phylotree)$PSCs, x$PSCs)
  # one community
  expect_equal(psd(comm_a[2, ], phylotree), x[2, ], ignore_attr = TRUE)
})

test_that("psd() gives the same values as before", {
  # PSV, PSC, PSR and PSE are the values of picante::psd() (the original
  # implementation), checked when the snapshot was made; the variances are
  # exact (picante's follow Helmus et al. 2007, eq. B4, which misses some
  # covariances). Skipped on CRAN.
  expect_snapshot_value(psd(comm_a, phylotree), style = "deparse", tolerance = 1e-8)
})

test_that("the C++ and R code of psv() and pse() agree", {
  set.seed(1)
  nspp <- 100
  nsite <- 50
  tree_sim <- ape::rtree(n = nspp)
  comm_sim <- matrix(rbinom(nspp * nsite, size = 1, prob = 0.6), nrow = nsite, ncol = nspp,
                     dimnames = list(paste0("site_", 1:nsite), paste0("t", 1:nspp)))
  comm_sim <- comm_sim[, tree_sim$tip.label]
  expect_equal(psv(comm_sim, tree_sim, cpp = FALSE), psv(comm_sim, tree_sim, cpp = TRUE))
  comm_sim[] <- rpois(nspp * nsite, 3)
  expect_equal(pse(comm_sim, tree_sim, cpp = FALSE), pse(comm_sim, tree_sim, cpp = TRUE))
})

test_that("psr() and psv() with relative abundances", {
  rel <- comm_a / rowSums(comm_a)
  expect_equal(psr(rel, phylotree, cpp = FALSE), psr(rel, phylotree))
  expect_equal(psr(rel, phylotree)$PSR, psr(comm_a, phylotree)$PSR)
  expect_equal(psv(rel, phylotree, cpp = FALSE), psv(comm_a, phylotree, cpp = FALSE))
})

test_that("the C++ and R code of psc(), psd() and psv.spp() agree", {
  set.seed(2)
  tree_sim <- ape::rtree(n = 60)
  comm_sim <- matrix(rbinom(60 * 30, 1, 0.4) * rpois(60 * 30, 3), nrow = 30,
                     dimnames = list(paste0("site_", 1:30), tree_sim$tip.label))
  comm_sim[1, ] <- 0
  comm_sim[2, ] <- 0
  comm_sim[2, 5] <- 2
  expect_equal(psc(comm_sim, tree_sim, cpp = FALSE), psc(comm_sim, tree_sim))
  expect_equal(psd(comm_sim, tree_sim, cpp = FALSE), psd(comm_sim, tree_sim))
  expect_equal(psd(comm_sim, tree_sim, compute.var = FALSE, cpp = FALSE),
               psd(comm_sim, tree_sim, compute.var = FALSE))
  expect_equal(psv.spp(comm_sim, tree_sim, cpp = FALSE), psv.spp(comm_sim, tree_sim))
  expect_true(all(is.na(psd(comm_sim, tree_sim)[1:2, c("PSVs", "PSCs", "PSEs")])))
})

test_that("psv() and co. check the community data and the covariance matrix", {
  cm <- as.matrix(comm_a)
  cm_na <- cm
  cm_na[2, 3] <- NA
  expect_error(psv(cm_na, phylotree), "missing values")
  expect_error(pse(-cm, phylotree), "negative")
  expect_error(psv(unname(cm), phylotree), "species names")
  expect_error(psv(cm, unname(ape::vcv(phylotree))), "species names")
  cm_x <- cm
  colnames(cm_x) <- paste0("x", seq_len(ncol(cm)))
  expect_error(psv(cm_x, phylotree), "No species in common")
  expect_error(psv(cm, ape::vcv(phylotree)[, 1:5]), "square")
  # species not in the phylogeny are dropped, with a message
  cm_extra <- cbind(cm, not_a_tip = 1)
  expect_message(x <- psv(cm_extra, phylotree), "Dropping 1 species")
  expect_equal(x, psv(cm, phylotree))
  # a covariance matrix is scaled to correlations, as the phylogeny is
  expect_equal(psd(cm, ape::vcv(phylotree)), psd(cm, phylotree))
  expect_equal(psd(cm, ape::vcv(phylotree), scale.vcv = FALSE),
               psd(cm, phylotree, scale.vcv = FALSE))
  # one site as a vector named by species
  expect_equal(psd(cm[2, ], phylotree), psd(cm, phylotree)[2, ], ignore_attr = TRUE)
  expect_equal(psv(cm[2, ], phylotree, cpp = FALSE), psv(cm[2, ], phylotree))
  # two sites, three species
  small <- cm[2:3, colSums(cm[2:3, ]) > 0][, 1:3]
  small[2, ] <- c(1, 0, 0)
  expect_equal(psd(small, phylotree)$SR, c(sum(small[1, ] > 0), 1))
})

test_that("align_comm_V() gives the subset of the var-cov matrix of the whole tree", {
  set.seed(3)
  tree <- ape::rcoal(400)
  # species of one clade: their common ancestor is not the root
  clade <- ape::extract.clade(tree, ape::getMRCA(tree, tree$tip.label[1:2]))$tip.label
  while (length(clade) < 20) {
    parent <- tree$edge[tree$edge[, 2] == ape::getMRCA(tree, clade), 1]
    clade <- ape::extract.clade(tree, parent)$tip.label
  }
  sp <- sample(clade, 15)
  comm <- matrix(rbinom(10 * 15, 1, 0.5), 10, dimnames = list(NULL, sp))
  for (scale in c(TRUE, FALSE)) {
    V <- align_comm_V(comm, tree, scale.vcv = scale)$Cmatrix
    expect_equal(V, ape::vcv(tree, corr = scale)[colnames(V), colnames(V)])
  }
  expect_equal(psd(comm, tree), psd(comm, ape::vcv(tree)))
  # one species
  V1 <- align_comm_V(comm[, 1, drop = FALSE], tree, scale.vcv = FALSE)$Cmatrix
  expect_equal(V1, ape::vcv(tree)[sp[1], sp[1], drop = FALSE])
})

test_that("the expected variance of PSV is exact", {
  # all communities of n species from a pool of N: the mean and variance of PSV
  set.seed(4)
  N <- 8
  tree <- ape::rtree(N) # not ultrametric
  for (scale in c(TRUE, FALSE)) {
    C <- ape::vcv(tree, corr = scale)
    for (n in 2:N) {
      sets <- utils::combn(N, n)
      comm <- t(apply(sets, 2, function(s) as.numeric(seq_len(N) %in% s)))
      colnames(comm) <- tree$tip.label
      x <- psv(comm, tree, scale.vcv = scale)
      expect_equal(x$vars[1], mean((x$PSVs - mean(x$PSVs))^2), tolerance = 1e-10)
      expect_equal(x$vars, rep(x$vars[1], nrow(comm)))
      expect_equal(psv(comm, tree, scale.vcv = scale, cpp = FALSE)$vars, x$vars)
    }
  }
  # does not depend on the order of the species (Helmus et al. 2007, eq. B4, did)
  tree <- ape::rcoal(40)
  V <- ape::vcv(tree, corr = TRUE)
  comm <- matrix(rep(c(rep(1, 10), rep(0, 30)), 2), 2, byrow = TRUE,
                 dimnames = list(c("a", "b"), tree$tip.label))
  o <- sample(40)
  expect_equal(psv(comm[, o], V[o, o])$vars, psv(comm, V)$vars)
})

test_that("mpd() gives MPD and its exact mean and standard deviation", {
  set.seed(5)
  tree <- ape::rtree(30)
  comm <- matrix(rbinom(12 * 30, 1, 0.3), 12, dimnames = list(paste0("s", 1:12), tree$tip.label))
  comm[1, ] <- 0
  comm[1, 1] <- 1
  D <- ape::cophenetic.phylo(tree)
  x <- mpd(comm, tree)
  direct <- apply(comm, 1, function(z) {
    s <- which(z > 0)
    if (length(s) < 2) NA else mean(D[s, s][upper.tri(diag(length(s)))])
  })
  expect_equal(x$MPD, unname(direct))
  expect_equal(x$MPD, 2 * psv(comm, tree, scale.vcv = FALSE)$PSVs)
  expect_equal(x$MPD_mean[-1], rep(mean(D[upper.tri(D)]), 11))
  expect_true(all(is.na(x[1, c("MPD", "MPD_mean", "MPD_sd", "MPD_ses", "NRI")])))
  expect_equal(x$NRI, -x$MPD_ses)
  expect_equal(x$MPD_ses, (x$MPD - x$MPD_mean) / x$MPD_sd)
  # a distance matrix, a var-cov matrix, and the R code
  expect_equal(mpd(comm, D), x)
  expect_equal(mpd(comm, ape::vcv(tree)), x)
  expect_equal(mpd(comm, tree, cpp = FALSE), x)
  expect_equal(mpd(comm, tree, standardize = FALSE), x[, c("MPD", "SR")])
  skip_if_not_installed("picante")
  expect_equal(x$MPD, unname(picante::mpd(comm, D)))
})

test_that("the standard deviation of MPD is exact", {
  set.seed(6)
  N <- 7
  tree <- ape::rtree(N)
  for (n in 2:N) {
    sets <- utils::combn(N, n)
    comm <- t(apply(sets, 2, function(s) as.numeric(seq_len(N) %in% s)))
    colnames(comm) <- tree$tip.label
    x <- mpd(comm, tree)
    expect_equal(x$MPD_mean[1], mean(x$MPD))
    expect_equal(x$MPD_sd[1], sqrt(mean((x$MPD - mean(x$MPD))^2)), tolerance = 1e-10)
  }
})

test_that("pd() gives Faith's PD and its exact mean and standard deviation", {
  set.seed(7)
  # all communities of n species from a pool of 9 of the 25 tips, with polytomies
  tree <- ape::di2multi(ape::rtree(25), 0.1)
  pool <- sample(tree$tip.label, 9)
  for (root in c(TRUE, FALSE)) {
    for (n in 1:9) {
      sets <- utils::combn(9, n)
      comm <- t(apply(sets, 2, function(s) as.numeric(seq_len(9) %in% s)))
      colnames(comm) <- pool
      x <- pd(comm, tree, include.root = root)
      expect_equal(x$PD_mean, rep(mean(x$PD), nrow(comm)))
      expect_equal(x$PD_sd[1]^2, mean((x$PD - mean(x$PD))^2), tolerance = 1e-10)
      if (n == 9 || (!root && n == 1)) {
        expect_true(all(is.na(x$PD_ses)))
      } else {
        expect_equal(x$PD_ses, (x$PD - x$PD_mean) / x$PD_sd)
      }
    }
  }
  # PD that does not vary, whatever the computed variance's rounding error:
  # any species on a star tree with branches of equal lengths, and one
  # species on an ultrametric tree
  star <- ape::stree(40, "star")
  star$edge.length <- rep(0.3, 40)
  cs <- matrix(rbinom(20 * 40, 1, 0.3), 20, 40, dimnames = list(NULL, star$tip.label))
  x <- pd(cs, star)
  expect_equal(x$PD_sd, rep(0, 20))
  expect_true(all(is.na(x$PD_ses)))
  one <- diag(10)
  colnames(one) <- paste0("t", 1:10)
  x <- pd(one, ape::rcoal(10))
  expect_equal(x$PD_sd, rep(0, 10))
  expect_true(all(is.na(x$PD_ses)))
  # one site, abundances, a tree without branch lengths
  cm <- as.matrix(comm_a)
  expect_equal(pd(cm[2, ], phylotree), pd(cm, phylotree)[2, ], ignore_attr = TRUE)
  expect_equal(pd(cm * 3, phylotree), pd(cm, phylotree))
  tree_nobl <- phylotree
  tree_nobl$edge.length <- NULL
  expect_equal(pd(cm, tree_nobl, standardize = FALSE)$PD,
               pd(cm, ape::compute.brlen(phylotree, 1), standardize = FALSE)$PD)
  expect_equal(colnames(pd(cm, phylotree, standardize = FALSE)), c("PD", "SR"))
  expect_error(pd(cm, ape::vcv(phylotree)), "phylogeny")
  expect_message(pd(cbind(cm, not_a_tip = 1), phylotree), "Dropping 1 species")
  # the same PD as picante
  skip_if_not_installed("picante")
  expect_equal(pd(cm, phylotree)$PD, picante::pd(cm, phylotree)$PD)
  expect_equal(pd(cm, phylotree, include.root = FALSE)$PD[-1],
               suppressWarnings(picante::pd(cm, phylotree, include.root = FALSE))$PD[-1])
})

test_that("phylo_alpha() gives the alpha diversity indices of each site", {
  cm <- as.matrix(comm_a)
  cm[2, ] <- 0                                  # no species
  cm[3, ] <- 0
  cm[3, 4] <- 2                                 # one species
  cm[4, ] <- 0
  cm[4, 1:2] <- c(3, 1)                         # two species
  expect_named(phylo_alpha(cm, phylotree), c("SR", "PD", "MPD", "MNTD"))
  expect_message(x <- phylo_alpha(cm, phylotree, c("pd", "mpd", "mntd", "psv", "psr", "pse", "psc"),
                                  standardize = TRUE),
                 "No exact standardized values for MNTD, PSE, PSC: set `reps`")
  expect_equal(rownames(x), rownames(cm))
  expect_equal(names(x), c("SR", paste0(rep(c("PD", "MPD"), each = 4), c("", "_mean", "_sd", "_ses")),
                           "MNTD", paste0(rep(c("PSV", "PSR"), each = 4), c("", "_mean", "_sd", "_ses")),
                           "PSE", "PSC"))
  p <- pd(cm, phylotree)
  m <- mpd(cm, phylotree)
  s <- psd(cm, phylotree)
  expect_equal(x$SR, p$SR)
  expect_equal(x[c("PD", "PD_mean", "PD_sd", "PD_ses")], unname(p[c("PD", "PD_mean", "PD_sd", "PD_ses")]),
               ignore_attr = TRUE)
  expect_equal(x[c("MPD", "MPD_mean", "MPD_sd", "MPD_ses")],
               unname(m[c("MPD", "MPD_mean", "MPD_sd", "MPD_ses")]), ignore_attr = TRUE)
  expect_equal(x$PSV, s$PSVs)
  expect_equal(x$PSV_sd^2, s$vars)
  expect_equal(x$PSR, s$PSR)
  expect_equal(x$PSE, s$PSEs)
  expect_equal(x$PSC, s$PSCs)
  expect_equal(x$PSR_ses, x$PSV_ses)
  # on an ultrametric tree of height H, PSV is MPD / (2H), with the same ses
  um <- ape::rcoal(30)
  cu <- matrix(rbinom(10 * 30, 1, 0.4), 10, 30, dimnames = list(NULL, um$tip.label))
  u <- phylo_alpha(cu, um, c("mpd", "psv"), standardize = TRUE)
  expect_equal(u$PSV, u$MPD / (2 * max(ape::node.depth.edgelength(um))))
  expect_equal(u$PSV_ses, u$MPD_ses)
  # the null mean of PSV is the PSV of the pool (all the columns of comm)
  expect_equal(x$PSV_mean[5], psv(stats::setNames(rep(1, ncol(cm)), colnames(cm)), phylotree)$PSVs)
  # one species on an ultrametric tree: PD does not vary
  expect_equal(x$PD_sd[3], 0)
  expect_true(is.na(x$PD_ses[3]))
  # MNTD and VPD, unweighted and weighted, from the distances
  D <- ape::cophenetic.phylo(phylotree)
  ref <- t(apply(cm, 1, function(r) {
    sp <- names(r)[r > 0]
    if (length(sp) < 2) return(rep(NA, 5))
    d <- D[sp, sp]
    lt <- lower.tri(d)
    w <- outer(r[sp], r[sp])[lt]
    diag(d) <- Inf
    wm <- sum(w * d[lt]) / sum(w)
    np <- sum(lt)
    c(mean(apply(d, 1, min)), if (np > 1) var(d[lt]) else NA,
      wm, sum(r[sp] * apply(d, 1, min)) / sum(r[sp]),
      if (np > 1) sum(w * (d[lt] - wm)^2) / sum(w) * np / (np - 1) else NA)
  }))
  y <- phylo_alpha(cm, phylotree, index = c("mntd", "vpd"))
  expect_equal(y$MNTD, unname(ref[, 1]))
  expect_equal(y$VPD, unname(ref[, 2]))
  z <- phylo_alpha(cm, phylotree, index = c("mpd", "mntd", "vpd"), abundance = TRUE)
  expect_equal(z$MPD, unname(ref[, 3]))
  expect_equal(z$MNTD, unname(ref[, 4]))
  expect_equal(z$VPD, unname(ref[, 5]))
  expect_message(phylo_alpha(cm, phylotree, index = "mpd", abundance = TRUE, standardize = TRUE),
                 "No exact standardized values for MPD")
  # var-cov and distance matrices; species not in the tree, with one message
  expect_equal(phylo_alpha(cm, ape::vcv(phylotree)), x[c("SR", "MPD", "MNTD")])
  expect_equal(phylo_alpha(cm, ape::vcv(phylotree), c("mpd", "psv", "pse")), x[c("SR", "MPD", "PSV", "PSE")])
  expect_equal(phylo_alpha(cm, D), x[c("SR", "MPD", "MNTD")])
  expect_error(phylo_alpha(cm, D, index = c("mpd", "psv")), "only MPD, MNTD and VPD")
  expect_named(phylo_alpha(cm, phylotree, "all"),
               c("SR", "PD", "PE", "MPD", "MNTD", "VPD", "PSV", "PSR", "PSE", "PSC"))
  expect_named(phylo_alpha(cm, D, "all"), c("SR", "MPD", "MNTD", "VPD"))
  expect_error(phylo_alpha(cm, ape::vcv(phylotree), index = "pd"), "PD needs a phylogeny")
  expect_error(phylo_alpha(cm, ape::vcv(phylotree), index = c("pd", "pe")), "PD, PE needs")
  msgs <- testthat::capture_messages(phylo_alpha(cbind(cm, not_a_tip = 1), phylotree))
  expect_length(msgs, 1)
  expect_match(msgs, "Dropping 1 species")
  skip_if_not_installed("picante")
  expect_equal(x$MNTD, picante::mntd(cm, D))
  expect_equal(z$MNTD, picante::mntd(cm, D, abundance.weighted = TRUE))
})

test_that("phylo_alpha() gives phylogenetic endemism", {
  set.seed(2)
  tree <- ape::rtree(25)
  tree$root.edge <- 2                           # not counted
  cm <- matrix(rbinom(8 * 25, 1, 0.3) * rpois(8 * 25, 3), 8, 25,
               dimnames = list(paste0("s", 1:8), tree$tip.label))
  cm[, 1] <- 0                                  # a species of the pool in no site
  cm[8, ] <- 0                                  # a site without species
  # reference: the sites with species below each edge
  below <- sapply(seq_len(nrow(tree$edge)), function(e) {
    ch <- tree$edge[e, 2]
    colnames(cm) %in% if (ch <= 25) tree$tip.label[ch] else ape::extract.clade(tree, ch)$tip.label
  })
  P <- ((cm > 0) %*% below) > 0                 # sites x edges
  rng <- colSums(P)
  pe <- drop(P %*% ifelse(rng > 0, tree$edge.length / rng, 0))
  x <- phylo_alpha(cm, tree, c("pe", "pd"))
  expect_named(x, c("SR", "PD", "PE"))
  expect_equal(x$PE, unname(pe))
  expect_equal(x$PE[8], 0)
  # a site alone in a study area: PE is PD
  expect_equal(phylo_alpha(cm[1, ], tree, "pe")$PE, pd(cm[1, ], tree)$PD)
  # the sum of PE over sites is the PD of all sites together
  expect_equal(sum(x$PE), pd(colSums(cm), tree)$PD)
  expect_error(phylo_alpha(cm, ape::vcv(tree), "pe"), "PE needs a phylogeny")
})

test_that("phylo_alpha() standardizes the other indices with randomizations", {
  set.seed(5)
  tree <- ape::rtree(30)
  cm <- matrix(rbinom(10 * 30, 1, 0.3) * rpois(10 * 30, 3), 10, 30,
               dimnames = list(NULL, sample(tree$tip.label)))
  cm[1, ] <- 1                                  # all species of the pool
  idx <- c("pe", "mntd", "vpd", "pse", "psc")
  set.seed(1)
  x <- phylo_alpha(cm, tree, c("pd", idx), standardize = TRUE, reps = 30)
  expect_named(x, c("SR", paste0(rep(c("PD", "PE", "MNTD", "VPD", "PSE", "PSC"), each = 4),
                                 c("", "_mean", "_sd", "_ses"))))
  # the same as shuffling the species of the pool (in the order of the tips)
  # by hand
  pool <- cm[, intersect(tree$tip.label, colnames(cm))]
  set.seed(1)
  null <- replicate(30, {
    w <- pool[, sample.int(ncol(pool))]
    colnames(w) <- colnames(pool)
    as.matrix(phylo_alpha(w, tree, idx)[, -1])
  })
  expect_equal(x$PE_mean, apply(null[, "PE", ], 1, mean))
  expect_equal(x$MNTD_sd, apply(null[, "MNTD", ], 1, sd))
  expect_equal(x$PSE_sd[-1], apply(null[, "PSE", ], 1, sd)[-1])
  expect_equal(x$VPD_ses[-1],
               ((x$VPD - apply(null[, "VPD", ], 1, mean)) / apply(null[, "VPD", ], 1, sd))[-1])
  # all species of the pool: no variation, no ses
  expect_equal(x$MNTD_sd[1], 0)
  expect_true(all(is.na(unlist(x[1, paste0(c("MNTD", "VPD", "PSC"), "_ses")]))))
  # exact values do not change
  expect_equal(x$PD_ses, pd(cm, tree)$PD_ses)
  # abundance-weighted MPD gets randomizations, not exact values
  y <- phylo_alpha(cm, tree, "mpd", abundance = TRUE, standardize = TRUE, reps = 5)
  expect_named(y, c("SR", "MPD", "MPD_mean", "MPD_sd", "MPD_ses"))
  expect_error(phylo_alpha(cm, tree, "mntd", standardize = TRUE, reps = 1), "`reps`")
  # without standardize, reps does nothing
  expect_equal(phylo_alpha(cm, tree, idx, reps = 10), phylo_alpha(cm, tree, idx))
  skip_if_not_installed("picante")
  # picante's taxa.labels null model, on a pool of all tips: the same
  # distribution, within randomization error
  set.seed(2)
  a <- phylo_alpha(cm[-1, ], tree, "mntd", standardize = TRUE, reps = 1000)
  b <- picante::ses.mntd(cm[-1, ], ape::cophenetic.phylo(tree), runs = 1000)
  expect_equal(a$MNTD_mean, b$mntd.rand.mean, tolerance = 0.05)
  expect_equal(a$MNTD_sd, b$mntd.rand.sd, tolerance = 0.1)
})

test_that("phylo_beta() gives PhyloSor, UniFrac and their partitions", {
  set.seed(3)
  tree <- ape::di2multi(ape::rtree(40), 0.05)   # not ultrametric, with polytomies
  tree$root.edge <- 1                           # rooted for picante, not counted
  cm <- matrix(rbinom(12 * 40, 1, 0.2), 12, 40,
               dimnames = list(paste0("site", 1:12), tree$tip.label))
  cm[2, ] <- cm[1, ]                            # identical sites
  cm[3, ] <- pmax(cm[1, ], cm[4, ])             # nested sites
  cm[5, ] <- 0
  cm[5, 7] <- 1                                 # one species
  # reference: shared and unshared branch lengths from the PD of pairs of sites
  PD <- pd(cm, tree, standardize = FALSE)$PD
  pr <- utils::combn(12, 2)
  PDu <- pd(t(apply(pr, 2, function(p) colSums(cm[p, ]))), tree, standardize = FALSE)$PD
  a <- PD[pr[1, ]] + PD[pr[2, ]] - PDu
  b <- PD[pr[1, ]] - a
  c <- PD[pr[2, ]] - a
  mn <- pmin(b, c)
  mx <- pmax(b, c)
  ref <- list(
    phylosor = list(turnover = mn / (mn + a), total = (b + c) / (2 * a + b + c)),
    unifrac = list(turnover = 2 * mn / (2 * mn + a), total = (b + c) / (a + b + c)))
  # combn() lists pairs in the order of the lower triangle of a dist object
  for (idx in names(ref)) {
    x <- phylo_beta(cm, tree, idx, partition = TRUE)
    expect_named(x, paste0(idx, c("_turnover", "_nestedness", "")))
    names(x) <- c("turnover", "nestedness", "total")
    expect_s3_class(x$total, "dist")
    expect_equal(attr(x$total, "Labels"), rownames(cm))
    expect_equal(as.vector(x$turnover), ref[[idx]]$turnover, tolerance = 1e-12)
    expect_equal(as.vector(x$total), ref[[idx]]$total, tolerance = 1e-12)
    expect_equal(as.vector(x$nestedness), as.vector(x$total - x$turnover), tolerance = 1e-12)
    expect_equal(phylo_beta(cm, tree, idx), x$total)
    expect_equal(as.matrix(x$total)[1, 2], 0)
    # multiple-site version (betapart::phylo.beta.multi())
    shared <- sum(PD) - pd(colSums(cm), tree, standardize = FALSE)$PD
    m <- phylo_beta(cm, tree, idx, partition = TRUE, pairwise = FALSE)
    expect_named(m, paste0(idx, c("_turnover", "_nestedness", "")))
    expect_equal(m[[idx]], if (idx == "phylosor") {
      sum(b + c) / (2 * shared + sum(b + c))
    } else {
      sum(b + c) / (shared + sum(b + c))
    })
    expect_equal(phylo_beta(cm, tree, idx, pairwise = FALSE), m[[idx]])
  }
  # several indices: the same values, in one list, a data frame or a vector
  both <- phylo_beta(cm, tree, c("unifrac", "phylosor"))
  expect_named(both, c("unifrac", "phylosor"))
  expect_equal(both$phylosor, phylo_beta(cm, tree))
  expect_equal(both$unifrac, phylo_beta(cm, tree, "unifrac"))
  lg <- phylo_beta(cm, tree, c("phylosor", "unifrac"), partition = TRUE, long = TRUE)
  expect_equal(nrow(lg), choose(12, 2))
  expect_equal(lg$site1, rownames(cm)[pr[1, ]])
  expect_equal(lg$site2, rownames(cm)[pr[2, ]])
  expect_equal(lg$unifrac_turnover, ref$unifrac$turnover, tolerance = 1e-12)
  expect_equal(lg$phylosor, ref$phylosor$total, tolerance = 1e-12)
  expect_equal(phylo_beta(cm, tree, c("phylosor", "unifrac"), pairwise = FALSE),
               c(phylosor = phylo_beta(cm, tree, pairwise = FALSE),
                 unifrac = phylo_beta(cm, tree, "unifrac", pairwise = FALSE)))
  expect_message(m <- phylo_beta(cm, tree, c("phylosor", "unifrac"), abundance = TRUE,
                                  pairwise = FALSE),
                 "No multiple-site version of weighted UniFrac")
  expect_true(is.na(m[["unifrac"]]))
  expect_equal(m[["phylosor"]], phylo_beta(cm, tree, abundance = TRUE, pairwise = FALSE))
  expect_error(phylo_beta(cm, tree, "unifrac", abundance = TRUE, pairwise = FALSE),
               "No multiple-site version of weighted UniFrac")
  expect_error(phylo_beta(cm, tree, "wunifrac"), "should be one of")
  expect_error(phylo_beta(cm, ape::vcv(tree)), "need a phylogeny")
  # abundances, sites without species, species not in the tree
  cm2 <- cm * (1 + rpois(length(cm), 3))
  expect_equal(phylo_beta(cm2, tree), phylo_beta(cm > 0, tree))
  cm2[6:7, ] <- 0
  x <- as.matrix(phylo_beta(cm2, tree, partition = TRUE)$phylosor)
  expect_true(is.na(x[6, 7]))
  expect_equal(x[6, 1], 1)
  expect_message(phylo_beta(cbind(cm, not_a_tip = 1), tree), "Dropping 1 species")
  expect_error(phylo_beta(cm[1, ], tree), "two sites")
  # the same as picante
  skip_if_not_installed("picante")
  expect_equal(phylo_beta(cm, tree), 1 - picante::phylosor(cm, tree), ignore_attr = "call")
  expect_equal(phylo_beta(cm, tree, "unifrac"), picante::unifrac(cm, tree), ignore_attr = "call")
})

test_that("phylo_beta() weights branches by abundances", {
  set.seed(4)
  tree <- ape::rtree(30)
  cm <- matrix(rpois(10 * 30, 2) * rbinom(10 * 30, 1, 0.4), 10, 30,
               dimnames = list(paste0("site", 1:10), tree$tip.label))
  cm[2, ] <- 2 * cm[1, ]                        # same species, more individuals
  # reference: abundance of each site below each edge, from the tips below it
  below <- sapply(seq_len(nrow(tree$edge)), function(e) {
    tips <- if (tree$edge[e, 2] <= 30) tree$edge[e, 2] else
      ape::extract.clade(tree, tree$edge[e, 2])$tip.label
    tree$tip.label %in% if (is.character(tips)) tips else tree$tip.label[tips]
  })
  X <- cm[, tree$tip.label] %*% below           # sites x edges
  l <- tree$edge.length
  pr <- utils::combn(10, 2)
  pairs <- function(f) apply(pr, 2, function(p) f(X[p[1], ], X[p[2], ]))
  a <- pairs(function(x, y) sum(l * pmin(x, y)))
  b <- pairs(function(x, y) sum(l * (x - pmin(x, y))))
  c2 <- pairs(function(x, y) sum(l * (y - pmin(x, y))))
  mn <- pmin(b, c2)
  x <- phylo_beta(cm, tree, abundance = TRUE, partition = TRUE)
  expect_named(x, c("phylosor_balanced", "phylosor_gradient", "phylosor"))
  names(x) <- c("balanced", "gradient", "total")
  expect_equal(as.vector(x$total), (b + c2) / (2 * a + b + c2), tolerance = 1e-12)
  expect_equal(as.vector(x$balanced), mn / (mn + a), tolerance = 1e-12)
  expect_equal(as.vector(x$gradient), as.vector(x$total - x$balanced), tolerance = 1e-12)
  expect_equal(as.matrix(x$balanced)[1, 2], 0)  # only an abundance gradient
  expect_gt(as.matrix(x$gradient)[1, 2], 0)
  # multiple-site version: shared length is sum over edges of l * (sum - max)
  m <- phylo_beta(cm, tree, abundance = TRUE, partition = TRUE, pairwise = FALSE)
  A <- sum(l * (colSums(X) - apply(X, 2, max)))
  expect_equal(m[["phylosor"]], sum(b + c2) / (2 * A + sum(b + c2)))
  expect_equal(m[["phylosor_balanced"]], sum(mn) / (sum(mn) + A))
  # weighted UniFrac (Lozupone et al. 2007): sum of l * |p_i - p_j|, divided by
  # the mean distance from the root to the individuals of the two sites
  P <- X / rowSums(cm)
  depth <- ape::node.depth.edgelength(tree)[seq_len(30)]
  rel <- cm[, tree$tip.label] / rowSums(cm)
  wu <- apply(pr, 2, function(p) {
    sum(l * abs(P[p[1], ] - P[p[2], ])) / sum(depth * (rel[p[1], ] + rel[p[2], ]))
  })
  w <- phylo_beta(cm, tree, "unifrac", abundance = TRUE)
  expect_equal(as.vector(w), wu, tolerance = 1e-12)
  expect_equal(as.matrix(w)[1, 2], 0)           # same relative abundances
  expect_equal(phylo_beta(cm, tree, "unifrac", abundance = TRUE, partition = TRUE),
               w)                               # no components
  # both weighted indices in one call
  ab <- phylo_beta(cm, tree, c("phylosor", "unifrac"), abundance = TRUE, partition = TRUE)
  expect_named(ab, c("phylosor_balanced", "phylosor_gradient", "phylosor", "unifrac"))
  expect_equal(ab$phylosor, x$total)
  expect_equal(ab$unifrac, w)
  # Bray-Curtis on a star phylogeny
  star <- ape::stree(30, "star")
  star$edge.length <- rep(1, 30)
  star$tip.label <- tree$tip.label
  bray <- apply(pr, 2, function(p) {
    sum(abs(cm[p[1], ] - cm[p[2], ])) / sum(cm[p[1], ] + cm[p[2], ])
  })
  expect_equal(as.vector(phylo_beta(cm, star, abundance = TRUE)), bray)
})

test_that("phylo_beta() gives PCD", {
  set.seed(6)
  ex <- quiet_c(pcd_pred(comm_a, tree = phylotree, reps = 50))
  x <- quiet_c(pcd(comm_a, phylotree, expectation = ex, verbose = FALSE))
  y <- quiet_c(phylo_beta(comm_a, phylotree, "pcd", partition = TRUE, expectation = ex))
  expect_named(y, c("pcd_compositional", "pcd_phylogenetic", "pcd"))
  names(y) <- c("compositional", "phylogenetic", "total")
  expect_equal(y$total, x$PCD, ignore_attr = "call")
  expect_equal(y$compositional, x$PCDc, ignore_attr = "call")
  expect_equal(y$phylogenetic, x$PCDp, ignore_attr = "call")
  expect_equal(quiet_c(phylo_beta(comm_a, phylotree, "pcd", expectation = ex)), y$total)
  # sites without species are NA, and the other sites keep their values
  cm <- as.matrix(comm_a)
  cm[3, ] <- 0
  z <- as.matrix(quiet_c(phylo_beta(cm, phylotree, "pcd", expectation = ex)))
  expect_equal(rownames(z), rownames(cm))
  expect_true(all(is.na(z[3, -3])))
  expect_equal(z[-3, -3], as.matrix(y$total)[-3, -3])
  expect_error(phylo_beta(comm_a, phylotree, "pcd", abundance = TRUE), "PCD uses presence")
  expect_error(phylo_beta(comm_a, phylotree, "pcd", pairwise = FALSE), "multiple-site")
  expect_error(phylo_beta(comm_a, phylotree, expectation = ex), "only used with")
  # PCD with a var-cov matrix, and all indices at once
  expect_equal(quiet_c(phylo_beta(comm_a, ape::vcv(phylotree), "pcd", expectation = ex)),
               y$total)
  all3 <- quiet_c(phylo_beta(comm_a, phylotree, "all", expectation = ex))
  expect_named(all3, c("phylosor", "unifrac", "pcd"))
  expect_equal(all3$pcd, y$total)
  expect_equal(all3$unifrac, phylo_beta(comm_a, phylotree, "unifrac"))
  # abundances weight PhyloSor and UniFrac, not PCD
  ab <- quiet_c(phylo_beta(comm_a, phylotree, "all", abundance = TRUE, expectation = ex))
  expect_equal(ab$pcd, y$total)
  expect_equal(ab$unifrac, phylo_beta(comm_a, phylotree, "unifrac", abundance = TRUE))
})

test_that("the C++ and R code of pcd_pred() and pcd() agree", {
  set.seed(1)
  x1 <- quiet_c(pcd_pred(comm_a, comm_b, tree = phylotree, reps = 100))
  x2 <- quiet_c(pcd_pred(comm_a, comm_b, tree = phylotree, reps = 100, cpp = FALSE))
  expect_length(x1, 5)
  expect_equal(x1$nsp_pool, x2$nsp_pool, ignore_attr = TRUE)
  expect_equal(x1$psv_pool, x2$psv_pool, ignore_attr = TRUE)
  expect_equal(x1$nsr, x2$nsr, ignore_attr = TRUE)
  expect_equal(length(x1$psv_bar), length(x2$psv_bar))
  expect_equal(quiet_c(pcd(comm_a, phylotree, expectation = x1)),
               quiet_c(pcd(comm_a, phylotree, expectation = x1, cpp = FALSE)), ignore_attr = TRUE)
  # expectation from one community, or computed by pcd()
  x3 <- quiet_c(pcd_pred(comm_a, tree = phylotree, reps = 100))
  expect_equal(quiet_c(pcd(comm_a, phylotree, expectation = x3)),
               quiet_c(pcd(comm_a, phylotree, expectation = x3, cpp = FALSE)), ignore_attr = TRUE)
  expect_type(quiet_c(pcd(comm_a, phylotree)), "list")
  # a community matrix gives the same as a data frame
  ex <- quiet_c(pcd_pred(comm_1 = comm_a, tree = phylotree, reps = 20))
  expect_equal(quiet_c(pcd(as.matrix(comm_a), phylotree, expectation = ex)),
               quiet_c(pcd(comm_a, phylotree, expectation = ex)))
})

test_that("pcd() works with identical species and checks its expectation", {
  set.seed(5)
  tr <- ape::rcoal(30)
  # two sister tips, joined by branches of length zero below
  sis <- tr$edge[tr$edge[, 1] == tr$edge[which(tr$edge[, 2] <= 30)[1], 1], 2]
  skip_if_not(all(sis <= 30))
  cm <- matrix(rbinom(12 * 30, 1, 0.4), 12, 30, dimnames = list(paste0("s", 1:12), tr$tip.label))
  cm[1:4, sis] <- 1
  cm[5, sis[1]] <- 1
  cm[6, sis[2]] <- 1
  pcd_len <- function(len) {
    t2 <- tr
    t2$edge.length[t2$edge[, 2] %in% sis] <- len
    set.seed(9)
    ex <- quiet_c(pcd_pred(cm, tree = t2, reps = 50))
    unlist(quiet_c(pcd(cm, t2, expectation = ex)))
  }
  zero <- pcd_len(0)
  expect_true(all(is.finite(zero)))
  # the limit of very short branches
  expect_equal(pcd_len(1e-6), zero, tolerance = 1e-4)

  # the expectation must cover the numbers of species of all sites
  set.seed(2)
  ex <- quiet_c(pcd_pred(comm_a[1:3, ], tree = phylotree, reps = 20))
  expect_error(quiet_c(pcd(comm_a, phylotree, expectation = ex)), "no expected PSV")
  cm_na <- as.matrix(comm_a)
  cm_na[1, 1] <- NA
  expect_error(pcd(cm_na, phylotree, expectation = ex), "missing values")
})

test_that("vcv2() gives the same results as ape::vcv()", {
  phy <- ape::rtree(n = 300)
  expect_equal(ape::vcv(phy, corr = FALSE), vcv2(phy, corr = FALSE))
  expect_equal(ape::vcv(phy, corr = TRUE), vcv2(phy, corr = TRUE))
})

test_that("pcd() gives the same values with a phylogeny and its var-cov matrix", {
  set.seed(3)
  tr <- ape::rcoal(40)
  # communities of the species of one clade: the phylogeny has other tips
  sp <- tr$tip.label[1:20]
  cm <- matrix(rbinom(8 * 20, 1, 0.5), 8, 20, dimnames = list(paste0("s", 1:8), sp))
  cm[1, ] <- 0
  cm[1, 1:2] <- 1
  set.seed(3)
  ex_t <- quiet_c(pcd_pred(cm, tree = tr, reps = 30))
  set.seed(3)
  ex_v <- quiet_c(pcd_pred(cm, tree = ape::vcv(tr), reps = 30))
  expect_equal(ex_v, ex_t)
  expect_equal(quiet_c(pcd(cm, tr, expectation = ex_t)), quiet_c(pcd(cm, ape::vcv(tr), expectation = ex_t)))
  # the pool: all columns of comm, also species absent from all sites
  cm0 <- cbind(cm, matrix(0, 8, 5, dimnames = list(NULL, tr$tip.label[21:25])))
  expect_equal(quiet_c(pcd_pred(cm0, tree = tr, reps = 5))$nsp_pool, 25)
  # two sites with one species each: NA (0 / 0), not NaN
  cm2 <- matrix(0, 3, 20, dimnames = list(paste0("s", 1:3), sp))
  cm2[1, 1] <- cm2[2, 5] <- 1
  cm2[3, 1:6] <- 1
  ex2 <- quiet_c(pcd_pred(cm2, tree = tr, reps = 20))
  for (cpp in c(TRUE, FALSE)) {
    x <- as.matrix(quiet_c(pcd(cm2, tr, expectation = ex2, cpp = cpp))$PCD)
    expect_true(is.na(x[1, 2]) && !is.nan(x[1, 2]))
    expect_true(all(is.finite(x[3, 1:2])))
  }
})

test_that("diversity functions check tip labels and accept distance objects", {
  tr <- ape::rcoal(10)
  cm <- matrix(rbinom(30, 1, 0.6), 3, 10, dimnames = list(paste0("s", 1:3), tr$tip.label))
  tr2 <- tr
  tr2$tip.label[2] <- tr2$tip.label[1]
  expect_error(psv(cm, tr2), "duplicated tip labels")
  expect_error(mpd(cm, tr2), "duplicated tip labels")
  V <- ape::vcv(tr)
  colnames(V)[2] <- rownames(V)[2] <- colnames(V)[1]
  expect_error(psv(cm[, -2], V), "duplicated species names")
  expect_equal(mpd(cm, as.dist(ape::cophenetic.phylo(tr))), mpd(cm, tr))
  # a distance matrix where a var-cov matrix is needed: a clear error
  D <- ape::cophenetic.phylo(tr)
  for (sc in c(TRUE, FALSE))
    expect_error(psv(cm, D, scale.vcv = sc), "distance matrix")
  expect_error(pse(cm, D), "distance matrix")
  expect_error(pcd_pred(cm, tree = D, reps = 5), "distance matrix")
  # infinite abundances
  expect_error(pse(c(Inf, 1, 1, rep(0, 7)) |> stats::setNames(tr$tip.label), tr), "infinite")
  # missing or negative branch lengths
  for (bl in c(NA, -0.1)) {
    trn <- tr
    trn$edge.length[2] <- bl
    expect_error(psv(cm, trn), "missing or negative branch lengths")
    expect_error(mpd(cm, trn), "missing or negative branch lengths")
    expect_error(pcd(cm, trn, reps = 5), "missing or negative branch lengths")
    expect_error(phylo_alpha(cm, trn, index = "psv"), "missing or negative branch lengths")
    expect_error(phylo_signal(stats::setNames(rnorm(10), tr$tip.label), trn),
                 "missing or negative branch lengths")
  }
  expect_true(is.matrix(match_comm_tree(cm[1, , drop = FALSE], tr)$comm))
  # unrooted phylogenies: a warning for the measures from the root
  ut <- ape::unroot(tr)
  expect_warning(pd(cm, ut), "unrooted")
  expect_no_warning(pd(cm, ut, include.root = FALSE))
  expect_warning(phylo_beta(cm, ut), "unrooted")
})

test_that("match_comm_tree() keeps the species of both communities; pcd() checks the pool", {
  tr <- ape::rcoal(6, tip.label = paste0("s", 1:6))
  c1 <- data.frame(s1 = c(1, 0), s2 = c(1, 1), s3 = c(0, 1), x = 1, row.names = c("a", "b"))
  c2 <- data.frame(s1 = c(1, 1), s4 = c(0, 1), s5 = c(1, 1), row.names = c("a", "b"))
  m <- suppressMessages(match_comm_tree(c1, tr, c2))
  expect_setequal(m$tree$tip.label, paste0("s", 1:5))
  expect_equal(colnames(m$comm), m$tree$tip.label)
  expect_equal(colnames(m$comm_2), m$tree$tip.label)
  expect_equal(m$comm$s4, c(0, 0))
  expect_equal(m$comm_2$s2, c(0, 0))
  expect_message(match_comm_tree(c1, tr, c2), "added to it with zeros")
  # pcd() with an expectation from another pool
  pool <- matrix(1, 1, 3, dimnames = list(NULL, paste0("s", 1:3)))
  set.seed(1)
  e <- pcd_pred(pool, tree = tr, reps = 20)
  expect_setequal(e$sp_pool, paste0("s", 1:3))
  cm <- matrix(c(1, 1, 0, 0, 0, 1, 1, 1), 2, 4, byrow = TRUE,
               dimnames = list(c("a", "b"), paste0("s", 1:4)))
  expect_error(pcd(cm, tr, expectation = e), "not in the species pool of `expectation`: s4")
})

test_that("pcd_pred() checks its pool and takes a phylogeny as second argument", {
  tr <- ape::rcoal(5)
  cm <- matrix(1, 3, 1, dimnames = list(letters[1:3], tr$tip.label[1]))
  for (cpp in c(TRUE, FALSE))
    expect_error(pcd_pred(cm, tree = tr, reps = 5, cpp = cpp), "at least two species")
  expect_error(pcd(cm, tr, reps = 5), "at least two species")
  set.seed(1)
  a <- pcd_pred(comm_a, phylotree, reps = 5)
  set.seed(1)
  expect_identical(a, pcd_pred(comm_a, tree = phylotree, reps = 5))
  expect_error(pcd_pred(comm_a, phylotree, tree = phylotree), "`comm_2` is a phylogeny")
})

test_that("pcd() reports dropped species and empty sites once", {
  tr <- ape::rcoal(6, tip.label = paste0("t", 1:6))
  cm <- matrix(c(1, 1, 0, 0, 0, 0, 1,
                 0, 0, 0, 0, 0, 0, 1,
                 1, 0, 1, 1, 0, 0, 0,
                 0, 0, 0, 1, 1, 1, 0), 4, byrow = TRUE,
               dimnames = list(paste0("s", 1:4), c(paste0("t", 1:6), "zz")))
  msgs <- character(0)
  warns <- list()
  withCallingHandlers(
    pcd(cm, tr, reps = 10),
    message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") },
    warning = function(w) { warns <<- c(warns, list(w)); invokeRestart("muffleWarning") })
  expect_length(grep("Dropping 1 species", msgs), 1)
  expect_length(warns, 1)
  expect_match(conditionMessage(warns[[1]]), "Removing sites that have no species")
  expect_null(conditionCall(warns[[1]]))
})

test_that("duplicated site names are made unique, with a message", {
  tr <- ape::rcoal(6, tip.label = paste0("t", 1:6))
  cm <- matrix(c(1, 1, 1, 0, 0, 0,
                 0, 1, 1, 1, 1, 0,
                 1, 0, 0, 0, 1, 1), 3, byrow = TRUE,
               dimnames = list(c("a", "a", "b"), tr$tip.label))
  expect_message(x <- psv(cm, tr), "Duplicated site names.*: a")
  expect_equal(rownames(x), c("a", "a.1", "b"))
  expect_equal(suppressMessages(rownames(phylo_alpha(cm, tr))), c("a", "a.1", "b"))
  expect_equal(suppressMessages(labels(phylo_beta(cm, tr))), c("a", "a.1", "b"))
  expect_equal(suppressMessages(labels(pcd(cm, tr, reps = 5)$PCD)), c("a", "a.1", "b"))
})

test_that("prune.tree = TRUE warns once, without the internal call", {
  tr <- ape::rcoal(8, tip.label = paste0("t", 1:8))
  cm <- matrix(c(1, 1, 1, 0, 0, 0,
                 0, 1, 1, 1, 1, 0), 2, byrow = TRUE,
               dimnames = list(c("a", "b"), paste0("t", 1:6)))
  w <- tryCatch(psv(cm, tr, prune.tree = TRUE), warning = function(w) w)
  expect_match(conditionMessage(w), "^Pruning the tree")
  expect_identical(conditionCall(w), quote(psv()))
  sub <- ape::drop.tip(tr, c("t7", "t8"))
  expect_equal(suppressWarnings(psv(cm, tr, prune.tree = TRUE)), psv(cm, sub))
  expect_warning(phylo_alpha(cm, tr, index = "psv", prune.tree = TRUE), "Pruning")
})

test_that("numbers of randomizations are checked", {
  expect_error(phylo_alpha(comm_a, phylotree, standardize = TRUE, reps = 2.5), "whole number")
  expect_error(phylo_alpha(comm_a, phylotree, standardize = TRUE, reps = Inf), "whole number")
  expect_error(pcd_pred(comm_a, tree = phylotree, reps = 0), "positive whole number")
  expect_error(pcd_pred(comm_a, tree = phylotree, reps = 2.5), "positive whole number")
})

test_that("pcd_pred(): the expected PSV is that of all the communities and pairs of species", {
  set.seed(3)
  tr <- ape::rtree(9)
  tr$edge.length[c(2, 5)] <- 0
  # (depth zero is an error: tips on zero-length branches below the root)
  h <- ape::node.depth.edgelength(tr)[1:9]
  tr$edge.length[match(which(h == 0), tr$edge[, 2])] <- 0.2
  V <- ape::vcv(tr, corr = TRUE)
  expected <- function(n2) {
    mean(apply(utils::combn(9, n2), 2, function(p) {
      e <- eigen(V[p, p, drop = FALSE], symmetric = TRUE)
      keep <- e$values > 1e-10
      W <- t(e$vectors[, keep, drop = FALSE]) / sqrt(e$values[keep])
      S <- V - crossprod(W %*% V[p, , drop = FALSE])
      mean(diag(S)) - mean(S[upper.tri(S)])
    }))
  }
  cm <- t(vapply(c(2, 4, 8), function(k) as.numeric(seq_len(9) <= k), numeric(9)))
  dimnames(cm) <- list(c("a", "b", "c"), tr$tip.label)
  truth <- vapply(c(2, 4, 8), expected, 1)
  set.seed(4)
  from_tree <- quiet_c(pcd_pred(cm, tree = tr, reps = 20000))$psv_bar
  set.seed(4)
  from_V <- quiet_c(pcd_pred(cm, tree = ape::vcv(tr), reps = 20000))$psv_bar
  expect_equal(from_tree, from_V, tolerance = 1e-10)
  expect_equal(unname(from_tree), truth, tolerance = 0.03)
  # no bias from choosing the number of communities (it was 5% with the
  # communities that decide it in the estimate)
  x <- rowMeans(replicate(400, quiet_c(pcd_pred(cm, tree = tr, reps = 300))$psv_bar))
  expect_equal(unname(x), truth, tolerance = 0.03)
})

test_that("PCD with one or no site with species: missing, with R and C++", {
  tr <- ape::read.tree(text = "((a:1,b:1):1,c:1);")
  W <- matrix(c(0, 0, 0, 1, 0, 1), 2, dimnames = list(NULL, letters[1:3]))
  for (w in list(W, 0 * W)) {
    x <- quiet(phylo_beta(w, tr, index = "pcd", cpp = FALSE))
    expect_equal(x, quiet(phylo_beta(w, tr, index = "pcd")))
    expect_true(all(is.na(x)))
  }
})

test_that("MNTD alone is that with the statistics of all the pairs", {
  set.seed(4)
  tr <- ape::rtree(40)
  W <- matrix(sample(c(0, 0, 0, 1:8), 400, replace = TRUE), 10, dimnames = list(NULL, tr$tip.label))
  W[1, ] <- 0
  W[2, ] <- c(1, rep(0, 39))
  C <- ape::vcv(tr)
  expect_identical(pair_dist_stats_cpp(W, C, FALSE)[, 4], pair_dist_stats_cpp(W, C, TRUE)[, 4])
})

test_that("pcd_pred(): the PSV of the pool along the phylogeny is that of its correlation matrix", {
  set.seed(6)
  for (tr in list(ape::rtree(60), ape::rcoal(60))) {
    sp <- sample(tr$tip.label, 40)
    w <- matrix(rbinom(200, 1, 0.4), 5, dimnames = list(NULL, c(sp[1:39], "other")))
    w2 <- matrix(rbinom(200, 1, 0.4), 5, dimnames = list(NULL, sp))
    expect_message(p <- pcd_pred(w, w2, tr, reps = 20), "Dropping 1 species")
    R <- cov2cor(ape::vcv(tr))[p$sp_pool, p$sp_pool]
    expect_equal(p$psv_pool, 1 - mean(R[lower.tri(R)]), tolerance = 1e-12)
    expect_identical(p$sp_pool, tr$tip.label[tr$tip.label %in% sp])
    expect_equal(p$psv_pool, quiet(pcd_pred(w, w2, ape::vcv(tr), reps = 20))$psv_pool)
  }
  tr$edge.length[tr$edge[, 2] == 1 | tr$edge[, 2] > 60] <- 0
  w <- matrix(1, 1, 60, dimnames = list(NULL, tr$tip.label))
  expect_error(pcd_pred(w, tree = tr, reps = 20), "zero or negative variance .* t")
})

test_that("PCD of sites with the same species, and the names of the expected PSV", {
  set.seed(1)
  tr <- ape::rtree(10)
  comm <- rbind(a = rep(1:0, c(6, 4)), b = rep(1:0, c(6, 4)), c = rep(1:0, c(3, 7)), d = rep(0:1, c(9, 1)),
                e = rep(0:1, c(9, 1)), f = 1, g = 1)
  colnames(comm) <- tr$tip.label
  expected <- pcd_pred(comm, tree = tr, reps = 100)
  x <- lapply(c(TRUE, FALSE), function(cpp) lapply(pcd(comm, tr, expectation = expected, cpp = cpp), as.matrix))
  expect_equal(x[[1]], x[[2]])
  # (no species in common with other sites: 0 for PCD and PCDc, not defined for PCDp)
  expect_identical(x[[1]]$PCD["a", "b"], 0)
  expect_identical(x[[1]]$PCDc["a", "b"], 0)
  expect_true(is.na(x[[1]]$PCDp["a", "b"]))
  # sites of one species, and with all the species
  expect_true(is.na(x[[1]]$PCD["d", "e"]))
  expect_true(is.na(x[[1]]$PCD["f", "g"]))
  expect_false(any(is.infinite(unlist(x))))
  parts <- phylo_beta(comm, tr, "pcd", partition = TRUE, expectation = expected)
  expect_equal(as.matrix(parts$pcd), x[[1]]$PCD, ignore_attr = TRUE)
  # by names, in any order
  shuffled <- expected
  shuffled$psv_bar <- rev(expected$psv_bar)
  for (cpp in c(TRUE, FALSE)) {
    expect_equal(pcd(comm, tr, expectation = shuffled, cpp = cpp), pcd(comm, tr, expectation = expected, cpp = cpp))
  }
  shuffled$psv_bar <- unname(expected$psv_bar)
  expect_equal(pcd(comm, tr, expectation = shuffled), pcd(comm, tr, expectation = expected))
  names(shuffled$psv_bar) <- seq_along(shuffled$psv_bar) + 100
  expect_error(pcd(comm, tr, expectation = shuffled), "names of psv_bar")
  shuffled$psv_bar <- expected$psv_bar[-1]
  expect_error(pcd(comm, tr, expectation = shuffled), "same length")
  expect_length(quiet(pcd_pred(comm * 0, comm * 0, tr, reps = 10, cpp = FALSE))$psv_bar, 0)
})

test_that("the standard deviation of PD with very long branches that do not vary, and the others", {
  enumerate <- function(cm, tree, root) {
    x <- pd(cm, tree, include.root = root, standardize = FALSE)$PD
    c(mean(x), sqrt(mean((x - mean(x))^2)))
  }
  all_sets <- function(species, n) {
    sets <- t(combn(length(species), n, FUN = function(i) as.numeric(seq_along(species) %in% i)))
    colnames(sets) <- species
    sets
  }
  for (k in c(1, 1e6, 1e9)) {
    # (a stem that no path between species includes, and one in the middle of the tree)
    stem <- ape::read.tree(text = sprintf("((a:1,b:2,c:3,d:4):%f,e:1);", k))
    inside <- ape::read.tree(text = sprintf("(((a:1,b:2.5):1,c:3,d:4):%f,(e:1,f:3):2);", k))
    for (n in 1:4) {
      cm <- all_sets(letters[1:4], n)
      x <- pd(cm, stem, include.root = FALSE)
      expect_equal(x$PD_mean, rep(mean(x$PD), nrow(cm)))
      expect_equal(x$PD_sd, rep(enumerate(cm, stem, FALSE)[2], nrow(cm)), tolerance = 1e-6)
      expect_identical(all(is.na(x$PD_ses)), n %in% c(1, 4))
      expect_equal(phylo_alpha(cm, stem, index = "pd", standardize = TRUE, include.root = FALSE)$PD_sd, x$PD_sd)
      # (rooted: all the sets have the stem; its length rounds the observed values)
      if (k < 1e9) expect_equal(pd(cm, stem)$PD_sd, rep(enumerate(cm, stem, TRUE)[2], nrow(cm)), tolerance = 1e-6)
    }
    for (n in 2:5) {
      cm <- all_sets(letters[1:6], n)
      for (root in c(TRUE, FALSE)) {
        expect_equal(pd(cm, inside, include.root = root)$PD_sd, rep(enumerate(cm, inside, root)[2], nrow(cm)), tolerance = 1e-5)
      }
    }
  }
  # PD that does not vary
  star <- ape::stree(50, tip.label = paste0("s", 1:50))
  star$edge.length <- rep(0.1, 50)
  cm <- matrix(as.numeric(1:50 <= 20), 1, dimnames = list(NULL, star$tip.label))
  expect_identical(pd(cbind(cm), star)$PD_sd, 0)
  cm <- rbind(cm, rev(cm))
  for (root in c(TRUE, FALSE)) expect_identical(pd(cm, star, include.root = root)$PD_sd, c(0, 0))
  one <- diag(50)
  colnames(one) <- paste0("t", 1:50)
  set.seed(1)
  expect_identical(unique(pd(one, ape::rcoal(50))$PD_sd), 0)
})
