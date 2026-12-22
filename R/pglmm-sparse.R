# Sparse precision path for gaussian pglmm ----
#
# The default code of pglmm() works with the phylogenetic covariance matrix of
# the species, which is dense, so the time to fit a model grows with the cube
# of the number of species. Under Brownian motion, the precision (inverse
# covariance) matrix is sparse when the internal nodes of the phylogeny are
# included, because each node depends on its parent only. The code below uses
# that precision matrix, with a sparse Cholesky decomposition (as lme4 does).
#
# Model, in units of the residual variance s2:
#   y = X b + Z u + e,  e ~ N(0, I),  u ~ N(0, Theta Q^-1 Theta)
# with u the values of all levels (for phylogenetic terms: all nodes but the
# root), Q the block diagonal precision matrix (identity for non-phylogenetic
# terms), and Theta the diagonal matrix with theta_k for the columns of term k.
# With M = Q + Theta Z'Z Theta,
#   V^-1 = I - Z Theta M^-1 Theta Z'
#   log|V| = log|M| - log|Q|
# No term is divided by theta, so that theta = 0 is not a problem. The pattern
# of non-zero values of M does not depend on theta: the symbolic Cholesky
# decomposition is done once, and the size of the data (number of rows) does
# not affect the time of each evaluation of the likelihood.
#
# Nested terms (e.g. 1|sp__@site) have the covariance matrix
# kronecker(V_site, V_sp), with V the identity matrix for a variable without
# phylogeny, for the pairs (site, sp) of the observations. The precision
# matrix of a Kronecker product is the Kronecker product of the precision
# matrices, so u has the values of all pairs of nodes (or levels) of the two
# variables, with Q = kronecker(Q_site, Q_sp) and
# log|Q| = n_sp log|Q_site| + n_site log|Q_sp| (n_sp, n_site: sizes of Q_sp
# and Q_site). The pairs that are not in the data have no observation.
#
# With repulsion, the covariance matrix of a phylogeny in a nested term is
# V^-1, so its precision matrix is V (tips only), which is dense. But
# V = Lambda + P R^-1 P' (see phylo_repulsion()), with Lambda diagonal and P,
# R sparse. The precision matrix of the term is then a sparse part plus
# C B^-1 C' parts, written with auxiliary variables (the internal nodes) in
# K = [M0, C; C', -B], a symmetric quasi-definite matrix whose Schur
# complement M0 + C B^-1 C' is M, factorized by a sparse LDL' decomposition
# (see pglmm_sparse_setup()). INLA (bayes = TRUE) needs a positive definite
# precision matrix instead: there, the phylogeny of a term with repulsion is a
# field over the branches with a stiff penalty (phylo_repulsion_kirchhoff()).

#' Sparse precision matrix of a phylogeny under Brownian motion
#'
#' The precision matrix of the values of all nodes (tips and internal nodes,
#' without the root, whose value is fixed) of a phylogeny under Brownian
#' motion. The covariance matrix of the tips is standardized in the same way
#' as [pglmm()] does (`standardize_cov`): with `"diag"`, to a mean diagonal of
#' one (all branch lengths divided by the mean root-to-tip distance of the
#' tips); with `"det"`, divided by its maximum, then scaled to have a
#' determinant of one. Thus, the block of the tips of the inverse of the
#' returned matrix is the same as the covariance matrix used by `pglmm()`.
#'
#' @param tree A phylogeny with class "phylo", with branch lengths.
#' @param standardize `"diag"`, `"det"` or `"none"` (or `TRUE` for `"det"`
#'   and `FALSE` for `"none"`); with `"none"`, the covariance matrix of the
#'   tips is not standardized (it is then `ape::vcv(tree)`).
#' @return A list with `Q` (the sparse precision matrix; the first rows are
#'   the tips, in the order of `tree$tip.label`), `logdetQ` (its log
#'   determinant), `tip.label`, `node.label` (labels of all rows of `Q`),
#'   `tip.var` (variances of the tips, i.e. the diagonal of the covariance
#'   matrix of the tips), `mean.diag` (mean of `tip.var`), and, for the
#'   phylogenetic flow of `phylo_flow()`, `edge.len` (the length of the branch
#'   leading to each row of `Q`, after the standardization: `Q` is the
#'   precision matrix of Brownian motion on these lengths), `parent` (the row of
#'   `Q` of the parent of each row, 0 for the children of the root), and
#'   `len.scale` (`edge.len` divided by the branch lengths of `tree`).
#' @noRd
phylo_precision <- function(tree, standardize = "diag") {
  standardize <- pglmm_standardize_arg(standardize)
  if (is.null(tree$edge.length)) phyr_abort("The phylogeny has no branch lengths.")
  if (anyNA(tree$edge.length) || any(tree$edge.length < 0)) {
    phyr_abort("The phylogeny has negative or missing branch lengths.")
  }
  ntip <- ape::Ntip(tree)
  # internal branches with length zero: collapse to polytomies (di2multi()
  # collapses the branches shorter than tol, so tol = 0 would keep them)
  if (any(tree$edge.length[tree$edge[, 2] > ntip] == 0)) {
    tree <- ape::di2multi(tree, tol = .Machine$double.eps)
  }
  if (any(tree$edge.length == 0)) {
    phyr_abort("The phylogeny has terminal branches with length zero, ",
               "which is not supported with sparse = TRUE.")
  }
  root <- ntip + 1L
  n.nodes <- ntip + tree$Nnode - 1L # number of nodes without the root
  parent.node <- tree$edge[, 1]
  child <- tree$edge[, 2]
  # "det": same as Vphy / max(Vphy), the maximum is the largest root to tip
  # distance; "diag": Vphy / mean(diag(Vphy)), the mean root to tip distance
  len <- tree$edge.length
  depth <- ape::node.depth.edgelength(tree)[seq_len(ntip)]
  len.max <- switch(standardize, det = max(depth), diag = mean(depth), none = 1)
  len <- len / len.max
  idx <- function(node) node - (node > root) # index without the root

  build <- function(len) {
    keep <- parent.node != root # edges from the root only have the diagonal value
    Matrix::sparseMatrix(
      i = c(idx(child), idx(parent.node[keep]), idx(child[keep]), idx(parent.node[keep])),
      j = c(idx(child), idx(parent.node[keep]), idx(parent.node[keep]), idx(child[keep])),
      x = c(1 / len, 1 / len[keep], -1 / len[keep], -1 / len[keep]),
      dims = c(n.nodes, n.nodes)
    ) # repeated (i, j) are summed
  }
  Q <- build(len)
  logdetQ <- -sum(log(len))
  # log|V_tips| = log|Q_internal| - log|Q| (only needed for "det")
  logdetQi <- 0
  if (standardize == "det" && n.nodes > ntip) {
    Q.internal <- Matrix::forceSymmetric(Q[(ntip + 1):n.nodes, (ntip + 1):n.nodes, drop = FALSE])
    logdetQi <- 2 * sum(log(Matrix::diag(Matrix::expand1(
      Matrix::Cholesky(Q.internal, perm = TRUE, LDL = FALSE, super = FALSE), "L"
    ))))
  }
  logdetV <- logdetQi - logdetQ
  std.mult <- if (standardize == "det") exp(-logdetV / ntip) else 1 # V * s has a determinant of one
  tip.var <- depth / len.max * std.mult
  node.label <- c(tree$tip.label, if (n.nodes > ntip) {
    if (is.null(tree$node.label)) {
      paste0("Node", 2:tree$Nnode)
    } else {
      tree$node.label[-1]
    }
  })
  # Q / s is the precision matrix of Brownian motion on the branch lengths
  # len * s; each row of Q is the node at the end of one branch
  edge.len <- parent <- numeric(n.nodes)
  edge.len[idx(child)] <- len * std.mult
  parent[idx(child)] <- ifelse(parent.node == root, 0, idx(parent.node))
  list(
    Q = Matrix::forceSymmetric(Q / std.mult), logdetQ = logdetQ - n.nodes * log(std.mult),
    tip.label = tree$tip.label, node.label = node.label,
    tip.var = tip.var, mean.diag = mean(tip.var),
    edge.len = edge.len, parent = parent, len.scale = std.mult / len.max
  )
}

#' Phylogenetic flow matrix of a phylogeny
#'
#' The tips by branches matrix with, for each tip, the lengths of the branches
#' on its path from the root, and zero elsewhere (the root-to-tip matrix of the
#' phylogenetic flow representation, as in the phyf package). Each column is
#' the branch leading to one row of the precision matrix of
#' `phylo_precision()`, in the same order, so that the branches are labeled
#' by `pp$node.label`. With independent rates `r` on the branches, with
#' variances proportional to the inverse of their lengths
#' (\code{r ~ N(0, s2 diag(1 / edge.len))}), the values of the tips `F r` have the
#' covariance matrix `s2 F diag(1 / edge.len) F'`, which is `s2` times the
#' covariance matrix of the tips used by [pglmm()] (Brownian motion on the
#' branch lengths `edge.len`): the trait changes by `edge.len * r` along each
#' branch, with variance `s2 * edge.len`. The rates are thus on the scale of
#' the trait per unit of branch length.
#'
#' @param pp Output of `phylo_precision()`.
#' @return A sparse matrix with one row per tip (in the order of
#'   `pp$tip.label`) and one column per row of `pp$Q`.
#' @noRd
phylo_flow <- function(pp) {
  n.tips <- length(pp$tip.label)
  n.nodes <- length(pp$parent)
  i <- j <- vector("list", n.nodes)
  tips <- seq_len(n.tips)
  node <- seq_len(n.tips)
  k <- 0
  # walk from the tips to the root, one level at a time
  while (length(node)) {
    k <- k + 1
    i[[k]] <- tips
    j[[k]] <- node
    node <- pp$parent[node]
    keep <- node > 0
    tips <- tips[keep]
    node <- node[keep]
  }
  i <- unlist(i[seq_len(k)])
  j <- unlist(j[seq_len(k)])
  Matrix::sparseMatrix(i = i, j = j, x = pp$edge.len[j], dims = c(n.tips, n.nodes))
}

# Row-wise Kronecker product: row i is kronecker(A2[i, ], A1[i, ]), in the
# order of kronecker(F2, F1) of nested terms (see pglmm_sparse_terms())
row_kronecker <- function(A1, A2) {
  Matrix::t(Matrix::KhatriRao(Matrix::t(A2), Matrix::t(A1)))
}

# Pieces of a phylogeny for repulsion, where the covariance matrix of the tips
# is the inverse of V, the covariance matrix used without repulsion. Its
# precision matrix V is dense, but V = Lambda + P R^-1 P', with Lambda the
# (diagonal) variances of the tip branches, P (tips x internal nodes) the
# parent of each tip, and R the (sparse) precision matrix of the internal
# nodes without the tip branches. pp is the output of phylo_precision().
phylo_repulsion <- function(pp) {
  n.tips <- length(pp$tip.label)
  Q <- as(as(pp$Q, "generalMatrix"), "CsparseMatrix")
  tips <- seq_len(n.tips)
  internal <- seq_len(nrow(Q))[-tips]
  lambda <- 1 / Matrix::diag(Q)[tips] # Q_tt is diagonal: tips only have a parent
  logdet <- function(M) {
    if (!nrow(M)) return(0)
    2 * sum(log(Matrix::diag(Matrix::expand1(
      Matrix::Cholesky(Matrix::forceSymmetric(M), perm = TRUE, LDL = FALSE, super = FALSE), "L"
    ))))
  }
  Q.tip.internal <- Q[tips, internal, drop = FALSE]
  R <- Q[internal, internal, drop = FALSE] - Matrix::crossprod(Q.tip.internal, Matrix::Diagonal(x = lambda) %*% Q.tip.internal)
  # log|V| = log|Q_ii| - log|Q|
  logdetV <- logdet(Q[internal, internal, drop = FALSE]) - pp$logdetQ
  # diagonal of V^-1 = Q_tt - Q_ti Q_ii^-1 Q_it, for the scale factors; each
  # tip has one parent (none if its parent is the root)
  inv.lambda <- 1 / lambda
  if (length(internal)) {
    Q.tip.internal.trip <- as(Q.tip.internal, "TsparseMatrix")
    parents <- sort(unique(Q.tip.internal.trip@j + 1L))
    L.internal <- Matrix::Cholesky(Matrix::forceSymmetric(Q[internal, internal, drop = FALSE]), perm = TRUE, LDL = FALSE)
    dQi <- numeric(length(internal))
    for (idx in split(parents, ceiling(seq_along(parents) / 500))) {
      E <- Matrix::sparseMatrix(i = idx, j = seq_along(idx), x = 1, dims = c(length(internal), length(idx)))
      S <- as.matrix(Matrix::solve(L.internal, E, system = "A"))
      dQi[idx] <- S[cbind(idx, seq_along(idx))]
    }
    inv.lambda[Q.tip.internal.trip@i + 1L] <- inv.lambda[Q.tip.internal.trip@i + 1L] - Q.tip.internal.trip@x^2 * dQi[Q.tip.internal.trip@j + 1L]
  }
  list(lam = lambda, P = Matrix::Diagonal(x = -lambda) %*% Q.tip.internal, R = Matrix::forceSymmetric(R),
       logdetR = logdet(R), logdetV = logdetV, tip.var = inv.lambda)
}

# Relative stiffness of the penalty of phylo_repulsion_kirchhoff() (relative to
# the largest precision of the flows, see pglmm_kirchhoff_precision()): the
# precision matrix of the tips is then m V to about 1e-4 (relative), and the
# variances of the tips (the covariance matrix V^-1 / m) to about 1e-6 in our
# checks (coalescent, random, ladder-like trees and trees with branch lengths
# from 1e-4 to 10). Much larger values make the matrix too ill-conditioned
# for INLA (with 1e8, its marginal likelihood was off by about 5 units).
pglmm_kirchhoff_kappa <- 1e6

# Sparse precision matrix with repulsion for INLA (bayes = TRUE): a precision
# matrix whose block of the tips, after integrating out the other rows, is
# m V (V the covariance matrix of the tips under Brownian motion, i.e. the
# covariance matrix of the term is V^-1 / m). V is dense, and auxiliary
# Gaussian variables can only subtract from the precision matrix of the tips,
# so it is written as a field over the branches (the rows of
# phylo_precision(), each row the branch leading to that node): flows s with
# precision m * edge.len (independent), and at each internal node v (except
# the root) a stiff penalty kappa (s_v - sum of s_c over the children c of
# v)^2. When the penalty holds exactly (kappa -> Inf), the flow of each branch
# is the sum of the values of the tips below it (Kirchhoff's law, with the
# values of the tips as sources), s = A' u with A the tips x branches matrix
# of the paths from the root, so that the density of the tips (u = the flows
# of their branches) is proportional to
# exp(-m/2 sum(edge.len * (A'u)^2)) = exp(-m/2 u' A diag(edge.len) A' u),
# with A diag(edge.len) A' = V. The tips are in the first rows, as in
# phylo_precision(). Returns the precisions of the flows (base) and the
# matrix D of the penalty (one row per internal node, NULL without internal
# nodes); pglmm_kirchhoff_precision() assembles the precision matrix of a
# nested term. The matrix is sparse: each internal node links its branch and
# the branches of its children (no fill in its Cholesky factor).
phylo_repulsion_kirchhoff <- function(pp, m = 1) {
  n.tips <- length(pp$tip.label)
  n.nodes <- length(pp$parent)
  D <- NULL
  if (n.nodes > n.tips) {
    inner <- seq.int(n.tips + 1L, n.nodes)
    children <- which(pp$parent > 0)
    D <- Matrix::sparseMatrix(i = c(inner - n.tips, pp$parent[children] - n.tips), j = c(inner, children),
                              x = c(rep(1, length(inner)), rep(-1, length(children))),
                              dims = c(length(inner), n.nodes))
  }
  list(base = m * pp$edge.len, D = D)
}

# Precision matrix of a nested term for INLA when one or both of its variables
# have repulsion (phylo_repulsion_kirchhoff()):
#   Q0 + k1 kronecker(A2, D1'D1) + k2 kronecker(D2'D2, A1),
# with Q0 = kronecker(A2, A1) (A: the diagonal matrix of the precisions of the
# flows for a variable with repulsion, the precision matrix of the variable
# otherwise), the penalties D of the variables with repulsion (NULL otherwise),
# and k = kappa times the largest diagonal value of the A of that variable.
# With one variable with repulsion, this is kronecker(A2, A1 + k1 D1'D1): the
# penalty has the same stiffness, relative to the precisions of the flows, for
# each level (or node) of the other variable. With two, there is no kappa^2
# term (the Kronecker product of the two matrices of
# phylo_repulsion_kirchhoff() would have one, and a condition number that INLA
# cannot handle). As A2 and A1 are positive definite, the penalties are zero
# only when the penalties of each variable hold for each level of the other,
# so that, when they hold exactly, the flows are s = kronecker(F2, F1)' u for
# the pairs of tips u (F = A' for a variable with repulsion, I otherwise), and
# the precision matrix of u is kronecker(F2, F1) Q0 kronecker(F2, F1)', the
# Kronecker product of the precision matrices of the two variables. Returns Q
# and its log determinant (needed for the marginal likelihood of INLA, as the
# rows of the internal branches are part of the latent field).
pglmm_kirchhoff_precision <- function(A1, A2, D1 = NULL, D2 = NULL, kappa = pglmm_kirchhoff_kappa) {
  Q <- Matrix::kronecker(A2, A1)
  if (!is.null(D1)) {
    Q <- Q + kappa * max(Matrix::diag(A1)) * Matrix::kronecker(A2, Matrix::crossprod(D1))
  }
  if (!is.null(D2)) {
    Q <- Q + kappa * max(Matrix::diag(A2)) * Matrix::kronecker(Matrix::crossprod(D2), A1)
  }
  Q <- Matrix::forceSymmetric(as(Q, "CsparseMatrix"))
  L <- Matrix::Cholesky(Q, perm = TRUE, LDL = FALSE, super = FALSE)
  list(Q = Q, logdetQ = 2 * sum(log(Matrix::diag(Matrix::expand1(L, "L")))))
}

# H with H H' = A, from the Cholesky factor of A (for a tree: no fill)
chol_H <- function(A) {
  L <- Matrix::Cholesky(A, perm = TRUE, LDL = FALSE, super = FALSE)
  Matrix::t(Matrix::expand1(L, "P1")) %*% Matrix::expand1(L, "L")
}

# Precision matrix of a (dense) covariance matrix V, in the same format as
# phylo_precision() (the rows are the levels of the variable, no internal
# nodes), for covariance matrices in cov_ranef.
cov_precision <- function(V) {
  V <- as.matrix(V)
  chol.V <- tryCatch(chol(V), error = function(e) {
    phyr_abort(pglmm_cov_problem(V, "a variable in cov_ranef"))
  })
  Q.dense <- chol2inv(chol.V)
  Q <- Matrix::forceSymmetric(Matrix::Matrix((Q.dense + t(Q.dense)) / 2, sparse = TRUE))
  dimnames(Q) <- NULL
  list(Q = Q, logdetQ = -2 * sum(log(diag(chol.V))), tip.label = rownames(V),
       node.label = rownames(V), tip.var = diag(V), mean.diag = mean(diag(V)),
       is.matrix = TRUE, V = V)
}

# The phylogeny whose covariance matrix under Brownian motion is V (a
# covariance matrix with row names), or NULL if there is none. In such a
# matrix, V[i, j] is the depth of the most recent common ancestor of i and j,
# so single-linkage clustering of max(diag(V)) - V gives the tree (with
# zero-length branches for polytomies); the depth of each node is then V for
# two tips on each side of it. The tree is kept only if its covariance matrix
# is V (to tol, relative to the largest variance), with a root at depth zero
# and no terminal branch of length zero (which the precision matrix of
# phylo_precision() does not allow). Matrices of more than max.n rows are not
# tried (hclust() needs a distance matrix of their size).
pglmm_matrix_tree <- function(V, tol = 1e-10, max.n = 10000) {
  V <- as.matrix(V)
  n <- nrow(V)
  if (n < 2 || n > max.n || is.null(rownames(V)) || anyDuplicated(rownames(V)) ||
      !isSymmetric(unname(V))) return(NULL)
  max.var <- max(diag(V))
  if (!is.finite(max.var) || max.var <= 0) return(NULL)
  clusters <- stats::hclust(stats::as.dist(max.var - V), method = "single")
  tree <- ape::as.phylo(clusters)
  tip.row <- match(tree$tip.label, rownames(V)) # row of V of each tip.of.node
  n.all.nodes <- n + tree$Nnode
  # one descendant tip of each node, and the depth of each node; in the
  # numbering of as.phylo(), internal nodes have larger numbers than their
  # parents, so the nodes are done from the last to the first
  tip.of.node <- c(seq_len(n), integer(tree$Nnode))
  depth <- c(diag(V)[tip.row], numeric(tree$Nnode))
  kids <- split(tree$edge[, 2], factor(tree$edge[, 1], levels = seq_len(n.all.nodes)))
  for (nd in n.all.nodes:(n + 1)) {
    children <- kids[[nd]]
    if (length(children) < 2 || any(tip.of.node[children] == 0)) return(NULL)
    tip.of.node[nd] <- tip.of.node[children[1]]
    depth[nd] <- V[tip.row[tip.of.node[children[1]]], tip.row[tip.of.node[children[2]]]]
  }
  if (abs(depth[n + 1]) > tol * max.var) return(NULL) # a root edge (all covariances positive)
  len <- depth[tree$edge[, 2]] - depth[tree$edge[, 1]]
  if (any(len < -tol * max.var)) return(NULL)
  len <- pmax(len, 0)
  if (any(len[tree$edge[, 2] <= n] <= tol * max.var)) return(NULL)
  tree$edge.length <- len
  V.tree <- ape::vcv(tree)[rownames(V), colnames(V)]
  if (max(abs(V.tree - V)) > tol * max.var) return(NULL)
  tree
}

# Message (once per session for each kind; options(phyr.matrix.hint = FALSE)
# turns it off) for a covariance matrix (what: e.g. "cov_ranef$sp") that is
# (tree = TRUE) or is not that of a phylogeny
pglmm_matrix_hint <- function(what, tree) {
  key <- if (tree) "matrix.tree.hint.shown" else "matrix.dense.hint.shown"
  if (pglmm_hint_off("phyr.matrix.hint", key)) return(invisible(FALSE))
  if (tree) {
    pglmm_hint_show("phyr.matrix.hint", key = key,
                    "The covariance matrix ", what, " is that of a phylogeny: pglmm() recovered the ",
                    "phylogeny and uses its sparse precision matrix. If you have the phylogeny, give it ",
                    "instead (e.g. cov_ranef = list(sp = tree)): this gives the same model, without the ",
                    "conversion.")
  } else {
    pglmm_hint_show("phyr.matrix.hint", key = key,
                    "The covariance matrix ", what, " is not that of a phylogeny (to numerical ",
                    "precision), so pglmm() uses its dense inverse, which is slow with many levels. If it ",
                    "comes from a phylogeny (e.g. with transformed branch lengths), give the phylogeny ",
                    "instead (e.g. cov_ranef = list(sp = tree)), which is much faster.")
  }
}

# Random terms of the formula for the sparse path: a list with one element per
# term (`1|sp__` gives two terms, 1|sp and 1|sp__, as in prep_dat_pglmm()).
# The terms are in the order of the parameters of the default code: non-nested
# terms first, then nested terms. `formula.order` gives the order of the terms
# in the formula (as random.effects of the default code): terms[formula.order].
# cov_ranef can also have covariance matrices, whose (dense) inverse is used
# as precision matrix, and phylogenies with terminal branches of length zero
# (used as their covariance matrix). With flow = TRUE (bayes = TRUE, sparse_method = "flow"), each
# phylogenetic term also has `flow`: the design matrix D of the rates of its
# branches (or pairs of branches for nested terms, from the row-wise Kronecker
# product of the flow matrices, see phylo_flow()), the vector C of the
# precisions of these rates relative to the variance of the term (the branch
# lengths), their labels, and `len.scale` to put the rates on the scale of
# the branch lengths of the phylogenies in cov_ranef. Terms with repulsion have
# no `flow` (INLA gets them with their precision matrix, as covariance
# matrices). With kirchhoff = TRUE (bayes = TRUE), the phylogenies with
# repulsion use the precision matrix of phylo_repulsion_kirchhoff() (positive
# definite, no auxiliary variables) instead of the auxiliary variables of the
# code with bayes = FALSE.
pglmm_sparse_terms <- function(formula, data, cov_ranef, standardize_cov = "diag",
                               repulsion = FALSE, phylo_only = FALSE, flow = FALSE,
                               re.parsed = NULL, kirchhoff = FALSE, lazy = FALSE) {
  standardize_cov <- pglmm_standardize_arg(standardize_cov)
  if (is.null(re.parsed)) re.parsed <- pglmm_parse_re(formula, data, phylo_only = phylo_only)
  re.terms <- re.parsed$terms
  if (!length(re.terms)) phyr_abort("No random terms specified, use lm or glm instead.")
  if (!is.null(cov_ranef)) names(cov_ranef) <- gsub("__$", "", names(cov_ranef))
  # what the builders of the terms share: the data, the options, and the
  # pruned phylogenies with their precision matrices, by group variable
  # (trees, filled by pglmm_sparse_tree())
  ctx <- new.env(parent = emptyenv())
  ctx$data <- data
  ctx$n <- nrow(data)
  ctx$cov_ranef <- cov_ranef
  ctx$standardize_cov <- standardize_cov
  ctx$flow <- flow
  ctx$kirchhoff <- kirchhoff
  ctx$lazy <- lazy # (see pglmm_terms_complete())
  ctx$trees <- list()
  # repulsion: one value for each phylogenetic variable of nested terms
  re.terms <- pglmm_re_repulsion(re.terms, repulsion)
  terms <- lapply(re.terms, function(rt) {
    if (rt$nested) pglmm_sparse_term_nested(ctx, rt)
    else if (rt$phylo_only) pglmm_sparse_term_phylo_only(ctx, rt)
    else pglmm_sparse_term_simple(ctx, rt)
  })
  names(terms) <- vapply(terms, function(z) z$name, "")
  # non-nested terms first, as the parameters (ss) of the default code
  ord <- order(vapply(terms, function(z) z$nested, TRUE))
  list(terms = terms[ord], formula.order = order(ord),
       cov_ranef_updated = lapply(ctx$trees, function(z) z$tree))
}

# The group variable group.name of the data as a factor, with the levels in the
# order of appearance (ctx: see pglmm_sparse_terms())
pglmm_sparse_group <- function(ctx, group.name) {
  data <- ctx$data
  if (group.name %nin% names(data)) phyr_abort("Group variable ", group.name, " is not in the data.")
  factor(data[[group.name]], levels = unique(as.character(data[[group.name]])))
}

# The phylogeny of the group variable group.name (factor group.factor), pruned
# to its levels, and its precision matrix (computed once, kept in ctx$trees)
pglmm_sparse_tree <- function(ctx, group.name, group.factor) {
  if (!is.null(ctx$trees[[group.name]])) return(ctx$trees[[group.name]])
  tree <- ctx$cov_ranef[[group.name]]
  if (is.null(tree)) pglmm_stop_no_cov(group.name, ctx$cov_ranef)
  if (inherits(tree, "pglmm_field_spec")) {
    # a spatial field over a mesh, or an AR1 process over time (see
    # pglmm_mesh_tree_info(), pglmm_ar1_tree_info())
    tree.info <- if (inherits(tree, "pglmm_ar1")) {
      pglmm_ar1_tree_info(tree, group.name, levels(group.factor))
    } else {
      pglmm_mesh_tree_info(tree, group.name, levels(group.factor))
    }
    ctx$trees[[group.name]] <- tree.info
    return(tree.info)
  }
  # covariance matrices, and phylogenies with terminal branches of length
  # zero (whose precision matrix with internal nodes does not exist): the
  # (dense) inverse of their covariance matrix
  as_matrix <- !inherits(tree, "phylo") ||
    (!is.null(tree$edge.length) &&
       any(tree$edge.length[tree$edge[, 2] <= ape::Ntip(tree)] == 0, na.rm = TRUE))
  if (as_matrix) {
    df <- data.frame(group.factor)
    names(df) <- group.name
    parsed.cov <- parse_conv_ranef(stats::setNames(list(tree), group.name), df, standardize = ctx$standardize_cov)
    V <- parsed.cov$cleaned_list[[1]]
    # the covariance matrix of a phylogeny: the sparse precision matrix of
    # that phylogeny (V is already standardized); otherwise its inverse
    matrix.tree <- if (inherits(tree, "phylo")) NULL else pglmm_matrix_tree(V)
    if (!inherits(tree, "phylo")) pglmm_matrix_hint(paste0("cov_ranef$", group.name), !is.null(matrix.tree))
    tree.info <- if (!is.null(matrix.tree)) {
      c(phylo_precision(matrix.tree, standardize = FALSE),
        list(tree = parsed.cov$updated_orgi_list[[1]], from.matrix = TRUE))
    } else {
      c(cov_precision(V), list(tree = parsed.cov$updated_orgi_list[[1]]))
    }
    if (ctx$flow && !is.null(matrix.tree)) tree.info$F <- phylo_flow(tree.info)
  } else {
    tree <- pglmm_match_levels(group.name, levels(group.factor), tree)
    tree.info <- c(phylo_precision(tree, standardize = ctx$standardize_cov), list(tree = tree))
    if (ctx$flow) tree.info$F <- phylo_flow(tree.info)
  }
  ctx$trees[[group.name]] <- tree.info
  tree.info
}

# Rows of the flow matrix (phylogeny) or of the identity matrix (no
# phylogeny) for the observations, the precisions of the columns, their
# labels, and the scale of the rates; NULL for a covariance matrix (its term
# is then given to INLA with its precision matrix, as with "precision")
pglmm_sparse_flow_var <- function(ctx, group.name, phy) {
  group.factor <- pglmm_sparse_group(ctx, group.name)
  if (!phy) {
    return(list(D = Matrix::Diagonal(nlevels(group.factor))[as.integer(group.factor), , drop = FALSE],
                C = rep(1, nlevels(group.factor)), labels = levels(group.factor), len.scale = 1))
  }
  tree.info <- pglmm_sparse_tree(ctx, group.name, group.factor)
  if (isTRUE(tree.info$is.matrix)) return(NULL)
  list(D = tree.info$F[match(as.character(group.factor), tree.info$tip.label), , drop = FALSE], C = tree.info$edge.len,
       labels = tree.info$node.label, len.scale = tree.info$len.scale)
}

# One variable of a nested term: its precision matrix F = A + U B^-1 U' (U
# and B only with repulsion), H with H H' = A, the column of each observation,
# and the variance of each observation. With repulsion, the covariance
# matrix V^-1 is standardized again with standardize_cov = "diag", to a mean
# diagonal of one (as the dense code does): the covariance matrix is
# V^-1 / m and the precision matrix m V, with m the mean diagonal of V^-1
# (with "det", V^-1 already has a determinant of one)
pglmm_sparse_nested_var <- function(ctx, group.name, phy, repul) {
  group.factor <- pglmm_sparse_group(ctx, group.name)
  if (!phy) {
    I <- Matrix::Diagonal(nlevels(group.factor))
    return(list(A = I, H = I, logdetF = 0, col = as.integer(group.factor), var = rep(1, ctx$n),
                # (no parents, see pglmm_field_pruned())
                tree = list(parent = integer(nlevels(group.factor)), edge.len = rep(1, nlevels(group.factor))),
                col.labels = levels(group.factor)))
  }
  tree.info <- pglmm_sparse_tree(ctx, group.name, group.factor)
  if (isTRUE(tree.info$is.field)) {
    # a mesh or the times of an AR1 process: the field, and the rows of its
    # projector matrix for the observations (see pglmm_sparse_term_nested())
    if (repul) pglmm_field_stop_term(group.name, "repulsion")
    return(list(A = tree.info$Q, field = tree.info$field, logdetF = tree.info$logdetQ,
                rows = tree.info$A[match(as.character(group.factor), tree.info$tip.label), , drop = FALSE],
                var = rep(1, ctx$n), col.labels = NULL,
                reduce = function() {
                  # (AR1: only to be pruned, see pglmm_field_term_nested())
                  if (identical(tree.info$field$type, "ar1")) {
                    return(list(field = pglmm_ar1_reduced(tree.info$field), prune.only = TRUE,
                                rows = tree.info$A[match(as.character(group.factor), tree.info$tip.label), , drop = FALSE]))
                  }
                  reduced <- pglmm_mesh_reduced(tree.info, levels(group.factor))
                  if (!is.null(reduced)) {
                    list(field = reduced$field, rows = reduced$T[as.character(group.factor), , drop = FALSE])
                  }
                }))
  }
  i <- match(as.character(group.factor), tree.info$tip.label)
  if (repul && isTRUE(tree.info$is.matrix)) {
    # the covariance matrix of the term is V^-1: its precision matrix is V
    Q.diag <- Matrix::diag(tree.info$Q)
    std.mult <- if (ctx$standardize_cov == "diag") mean(Q.diag) else 1
    A <- Matrix::forceSymmetric(Matrix::Matrix(std.mult * tree.info$V, sparse = TRUE))
    return(list(A = A, H = function() chol_H(A), logdetF = -tree.info$logdetQ + length(Q.diag) * log(std.mult),
                col = i, var = Q.diag[i] / std.mult))
  }
  if (repul) {
    if (is.null(tree.info$repul)) ctx$trees[[group.name]]$repul <- tree.info$repul <- phylo_repulsion(tree.info)
    repul.info <- tree.info$repul
    std.mult <- if (ctx$standardize_cov == "diag") mean(repul.info$tip.var) else 1
    if (ctx$kirchhoff) {
      # (INLA) m V from the flows of the branches and the penalty D of
      # phylo_repulsion_kirchhoff(), without auxiliary variables (the
      # precision matrix of the term: pglmm_kirchhoff_precision()); the
      # rows of the tips come first, as in tree.info$Q
      k <- phylo_repulsion_kirchhoff(tree.info, std.mult)
      return(list(A = Matrix::Diagonal(x = k$base), D = k$D, col = i, var = repul.info$tip.var[i] / std.mult))
    }
    # m V = m Lambda + P (R / m)^-1 P'
    return(list(A = Matrix::Diagonal(x = std.mult * repul.info$lam), H = Matrix::Diagonal(x = sqrt(std.mult * repul.info$lam)),
                U = if (ncol(repul.info$P)) repul.info$P, B = repul.info$R / std.mult, logdetB = repul.info$logdetR - nrow(repul.info$R) * log(std.mult),
                logdetF = repul.info$logdetV + length(repul.info$lam) * log(std.mult), col = i, var = repul.info$tip.var[i] / std.mult))
  }
  # H from the Cholesky factor of Q (a tree: no fill), only needed with
  # repulsion on the other variable
  list(A = tree.info$Q, H = function() chol_H(tree.info$Q), logdetF = tree.info$logdetQ, col = i,
       tree = if (!is.null(tree.info$parent)) tree.info[c("parent", "edge.len")], # (pglmm_prune_term())
       var = tree.info$tip.var[i],
       # (the labels of the columns: the tips, then the internal nodes)
       col.labels = c(tree.info$tip.label, rep(NA_character_, nrow(tree.info$Q) - length(tree.info$tip.label))))
}

# A nested term (e.g. 1|sp__@site), from its two variables
pglmm_sparse_term_nested <- function(ctx, rt) {
  data <- ctx$data
  n <- ctx$n
  lhs <- rt$lhs
  group.name <- rt$group
  phy <- rt$phy
  if (lhs != "1") {
    phyr_abort("Nested random terms of slopes (e.g. x|sp__@site) are only available with bayes = TRUE ",
               "(and sparse = FALSE, the default for these terms).")
  }
  get_H <- function(v) if (is.function(v$H)) v$H() else v$H
  repul <- rt$repulsion
  term1 <- pglmm_sparse_nested_var(ctx, group.name[1], phy[1], repul[1])
  term2 <- pglmm_sparse_nested_var(ctx, group.name[2], phy[2], repul[2])
  if (!is.null(term1$field) || !is.null(term2$field)) {
    if (any(repul)) pglmm_field_stop_term(group.name[!is.null(term1$field) + 1L], "repulsion")
    return(pglmm_field_term_nested(ctx, rt, term1, term2))
  }
  n.levels1 <- nrow(term1$A)
  n.levels2 <- nrow(term2$A)
  # column of each observation: the pair (term2, term1), as in kronecker(F2, F1)
  col <- (as.numeric(term2$col) - 1) * n.levels1 + term1$col
  first <- !duplicated(col) # combinations in the data, in the order of appearance
  aux.vars <- list()
  kron.factors <- NULL
  if (isTRUE(ctx$lazy) && sum(phy) == 1 && !any(repul) && !is.null(list(term1, term2)[[which(phy)]]$tree)) {
    # (terms that can be pruned, pglmm_prune_term(): the product is not
    # computed until pglmm_terms_complete())
    Q <- NULL
    kron.factors <- list(term1$A, term2$A)
    logdetQ <- n.levels1 * term2$logdetF + n.levels2 * term1$logdetF
  } else if (any(phy)) {
    # kronecker(F2, F1) = kronecker(A2, A1) + the parts with U B^-1 U',
    # each written as C B^-1 C' with auxiliary variables (see
    # pglmm_sparse_setup()), e.g. kronecker(A2, U1 B1^-1 U1') =
    # kronecker(H2, U1) kronecker(I, B1)^-1 kronecker(H2, U1)'
    if (ctx$kirchhoff && (any(repul & phy))) {
      kirchhoff.Q <- pglmm_kirchhoff_precision(term1$A, term2$A, term1$D, term2$D)
      Q <- kirchhoff.Q$Q
      logdetQ <- kirchhoff.Q$logdetQ
    } else {
      Q <- Matrix::forceSymmetric(as(Matrix::kronecker(term2$A, term1$A), "CsparseMatrix"))
      logdetQ <- n.levels1 * term2$logdetF + n.levels2 * term1$logdetF
    }
    if (!is.null(term1$U)) {
      H2 <- get_H(term2)
      aux.vars[[length(aux.vars) + 1]] <- list(
        C = Matrix::kronecker(H2, term1$U), B = Matrix::kronecker(Matrix::Diagonal(ncol(H2)), term1$B),
        logdetB = ncol(H2) * term1$logdetB
      )
    }
    if (!is.null(term2$U)) {
      H1 <- get_H(term1)
      aux.vars[[length(aux.vars) + 1]] <- list(
        C = Matrix::kronecker(term2$U, H1), B = Matrix::kronecker(term2$B, Matrix::Diagonal(ncol(H1))),
        logdetB = ncol(H1) * term2$logdetB
      )
    }
    if (!is.null(term1$U) && !is.null(term2$U)) {
      aux.vars[[length(aux.vars) + 1]] <- list(
        C = Matrix::kronecker(term2$U, term1$U), B = Matrix::kronecker(term2$B, term1$B),
        logdetB = nrow(term1$B) * term2$logdetB + nrow(term2$B) * term1$logdetB
      )
    }
  } else {
    # identity matrix: only the combinations in the data are needed
    col <- match(col, col[first])
    Q <- Matrix::Diagonal(sum(first))
    logdetQ <- 0
  }
  labels <- data.frame(as.character(data[[group.name[1]]])[first], as.character(data[[group.name[2]]])[first],
                       stringsAsFactors = FALSE)
  names(labels) <- group.name
  term <- list(
    name = rt$name, group = group.name, lhs = lhs, phy = phy, nested = TRUE,
    repulsion = repul,
    Z = Matrix::sparseMatrix(i = seq_len(n), j = col, x = 1, dims = c(n, if (is.null(Q)) n.levels1 * n.levels2 else nrow(Q))),
    Q = Q, kron.factors = kron.factors, logdetQ = logdetQ, aux = aux.vars,
    # the estimates are reported for the combinations in the data
    labels = labels, pick = col[first], mean.diag = mean(term1$var * term2$var)
  )
  if (sum(phy) == 1 && !any(repul)) {
    vars <- if (phy[1]) list(term1, term2) else list(term2, term1)
    if (!is.null(vars[[1]]$tree)) {
      term$prune <- pglmm_prune_term(vars[[1]]$tree, vars[[1]]$col, vars[[2]]$col, nrow(vars[[2]]$A), node.first = phy[1])
    }
  }
  # with repulsion: no flow (the covariance matrix V^-1 has no sparse flow
  # representation), INLA gets the precision matrix (kirchhoff = TRUE)
  if (ctx$flow && any(phy) && !any(repul)) {
    flow1 <- pglmm_sparse_flow_var(ctx, group.name[1], phy[1])
    flow2 <- pglmm_sparse_flow_var(ctx, group.name[2], phy[2])
    # pairs of branches (or of a branch and a level), as in kronecker(F2, F1)
    if (!is.null(flow1) && !is.null(flow2)) {
      D <- row_kronecker(flow1$D, flow2$D)
      term$flow <- list(
        D = D, C = as.vector(outer(flow1$C, flow2$C)),
        labels = stats::setNames(expand.grid(flow1$labels, flow2$labels, stringsAsFactors = FALSE), group.name),
        len.scale = flow1$len.scale * flow2$len.scale,
        Dlev = D[first, , drop = FALSE] # rows of the combinations reported (labels)
      )
    }
  }
  term
}

# A phylogenetic term without its non-phylogenetic partner (pglmm_compare()),
# reported as the default code does: a term with one value per observation
# (s2n), with the estimates of the species in the data
pglmm_sparse_term_phylo_only <- function(ctx, rt) {
  n <- ctx$n
  lhs <- rt$lhs
  group.name <- rt$group
  if (lhs != "1") phyr_abort("Only intercepts of phylogenetic terms, e.g. (1 | sp__), are allowed here.")
  group.factor <- pglmm_sparse_group(ctx, group.name)
  tree.info <- pglmm_sparse_tree(ctx, group.name, group.factor)
  if (isTRUE(tree.info$is.field)) pglmm_field_stop_term(group.name, "pglmm_compare()")
  col <- match(as.character(group.factor), tree.info$tip.label)
  first <- !duplicated(col)
  labels <- data.frame(as.character(group.factor)[first], stringsAsFactors = FALSE)
  names(labels) <- group.name
  term <- list(
    name = rt$name, group = group.name, lhs = lhs, phy = TRUE, nested = TRUE,
    repulsion = FALSE,
    Z = Matrix::sparseMatrix(i = seq_len(n), j = col, x = 1, dims = c(n, nrow(tree.info$Q))),
    Q = tree.info$Q, logdetQ = tree.info$logdetQ, aux = list(),
    labels = labels, pick = col[first], mean.diag = mean(tree.info$tip.var[col])
  )
  flow.var <- if (ctx$flow) pglmm_sparse_flow_var(ctx, group.name, TRUE)
  if (!is.null(flow.var)) {
    term$flow <- list(D = flow.var$D, C = flow.var$C, labels = flow.var$labels,
                      len.scale = flow.var$len.scale,
                      Dlev = flow.var$D[first, , drop = FALSE])
  }
  term
}

# A term of one group variable, with (e.g. 1|sp__, x|sp__) or without (e.g.
# 1|site, x|sp) its phylogeny or covariance matrix
pglmm_sparse_term_simple <- function(ctx, rt) {
  n <- ctx$n
  lhs <- rt$lhs
  group.name <- rt$group
  group.factor <- pglmm_sparse_group(ctx, group.name)
  covariate <- if (lhs == "1") rep(1, n) else as.numeric(ctx$data[[lhs]])
  if (!rt$phy) {
    return(list(
      name = rt$name, group = group.name, lhs = lhs, phy = FALSE, nested = FALSE,
      Z = Matrix::sparseMatrix(i = seq_len(n), j = as.integer(group.factor), x = covariate,
                               dims = c(n, nlevels(group.factor))),
      Q = Matrix::Diagonal(nlevels(group.factor)), logdetQ = 0, labels = levels(group.factor),
      n.levels = nlevels(group.factor), mean.diag = 1
    ))
  }
  tree.info <- pglmm_sparse_tree(ctx, group.name, group.factor)
  n.nodes <- nrow(tree.info$Q)
  if (isTRUE(tree.info$is.field)) {
    # a spatial field: the value of each observation is that of its site, a
    # combination of the nodes of the mesh (rows of A), times the covariate;
    # the estimates are reported for the sites (A.levels: the rows of A of
    # the levels, see pglmm_cond_modes_sparse())
    A.obs <- tree.info$A[match(as.character(group.factor), tree.info$tip.label), , drop = FALSE]
    return(list(
      name = rt$name, group = group.name, lhs = lhs, phy = TRUE, nested = FALSE,
      Z = as(Matrix::Diagonal(x = covariate) %*% A.obs, "CsparseMatrix"),
      Q = tree.info$Q, logdetQ = tree.info$logdetQ, field = tree.info$field,
      labels = levels(group.factor), n.levels = nlevels(group.factor), mean.diag = 1,
      A.levels = tree.info$A[levels(group.factor), , drop = FALSE],
      # (for models that also have nested terms with the mesh)
      reduce = if (identical(tree.info$field$type, "spde")) {
        function() {
          reduced <- pglmm_mesh_reduced(tree.info, levels(group.factor))
          if (!is.null(reduced)) {
            list(Z = as(Matrix::Diagonal(x = covariate) %*% reduced$T[as.character(group.factor), , drop = FALSE],
                        "CsparseMatrix"), field = reduced$field,
                 A.levels = reduced$T[levels(group.factor), , drop = FALSE])
          }
        }
      }
    ))
  }
  term <- list(
    name = rt$name, group = group.name, lhs = lhs, phy = TRUE, nested = FALSE,
    Z = Matrix::sparseMatrix(i = seq_len(n), j = match(as.character(group.factor), tree.info$tip.label),
                             x = covariate, dims = c(n, n.nodes)),
    Q = tree.info$Q, logdetQ = tree.info$logdetQ,
    # the estimates are reported in the order of the levels, then internal nodes
    labels = tree.info$node.label, n.levels = nlevels(group.factor),
    level.order = match(levels(group.factor), tree.info$tip.label), mean.diag = tree.info$mean.diag
  )
  flow.var <- if (ctx$flow) pglmm_sparse_flow_var(ctx, group.name, TRUE)
  if (!is.null(flow.var)) {
    # Dlev: the rows of the levels (in the order of the levels), without
    # the covariate of slopes
    term$flow <- list(D = Matrix::Diagonal(x = covariate) %*% flow.var$D, C = flow.var$C,
                      labels = flow.var$labels, len.scale = flow.var$len.scale,
                      Dlev = tree.info$F[match(levels(group.factor), tree.info$tip.label), , drop = FALSE])
  }
  term
}

# Everything that does not depend on theta, for the profiled likelihood.
# Terms with repulsion have auxiliary variables (see pglmm_sparse_terms()):
# the matrix factorized is then K = [M0, C; C', -B], with M = M0 + C B^-1 C'
# the Schur complement of -B. K is symmetric indefinite but quasi-definite
# (M0 and B are positive definite for all theta), so its LDL' factorization
# exists for any ordering; the top block of K^-1 is M^-1, and
# log|M| = log|det K| - log|B|.
#
# With weights = TRUE (binomial and poisson models), the values of
# A = Z' diag(w) Z on the pattern of M are wmap %*% w: each row of Z has at
# most one non-zero value for each term, so the map is built from the pairs of
# terms, without forming Z' diag(w) Z for each value of the weights w.
# Linear map A of the columns of X used for the computations, Xs = X A: the
# columns other than the intercept are centred (when X has an intercept) and
# scaled to a standard deviation of one (to a root mean square of one without
# an intercept). The normal equations square the condition number of X, so
# that covariates with a large mean (e.g. years, or coordinates in metres) give
# inaccurate or singular X' V^-1 X otherwise. The coefficients of X are A b,
# with b those of Xs, and log|X' V^-1 X| = log|Xs' V^-1 Xs| - 2 log|det A|.
# Returns A, logdetA (log|det A|) and intercept.col (the column of the intercept, NA if
# none).
pglmm_x_cond <- function(X) {
  p <- ncol(X)
  A <- diag(p)
  intercept.col <- NA_integer_
  if (p == 0 || nrow(X) < 2) return(list(A = A, logdetA = 0, int = intercept.col))
  ones <- which(apply(X, 2, function(x) all(x == 1)))
  if (length(ones)) intercept.col <- ones[1]
  logdetA <- 0
  for (j in setdiff(seq_len(p), intercept.col)) {
    x <- X[, j]
    center <- if (is.na(intercept.col)) 0 else mean(x)
    sd.x <- sqrt(mean((x - center)^2))
    if (!is.finite(sd.x) || sd.x <= 0) next
    A[j, j] <- 1 / sd.x
    if (!is.na(intercept.col)) A[intercept.col, j] <- -center / sd.x
    logdetA <- logdetA - log(sd.x)
  }
  list(A = A, logdetA = logdetA, int = intercept.col)
}

# Coefficients of X from those (bs) of the centred and scaled Xs and response
# of pglmm_sparse_setup() (identity for setup without them, e.g. of models
# fitted with earlier versions)
pglmm_sparse_B <- function(setup, bs) {
  if (is.null(setup$xA)) return(bs)
  B <- as.vector(setup$xA %*% bs)
  if (!is.na(setup$xint)) B[setup$xint] <- B[setup$xint] + setup$yc
  B
}

# Covariance matrix of the coefficients of X, s2 (X' V^-1 X)^-1, from the
# pieces evaluation of pglmm_sparse_eval()
pglmm_sparse_bcov <- function(setup, evaluation, s2) {
  B.cov <- s2 * solve(evaluation$XiVX)
  if (!is.null(setup$xA)) B.cov <- setup$xA %*% B.cov %*% t(setup$xA)
  B.cov
}

# Cross products of [Xs y] (centred and scaled as in pglmm_sparse_setup())
# for the response y, from the fitted model's X, for refits
pglmm_sparse_set_y <- function(setup, X, y) {
  w.prior <- if (is.null(setup$prior.w)) 1 else setup$prior.w
  if (!is.null(setup$xA)) {
    X <- X %*% setup$xA
    y <- y - setup$yc
  }
  col.Y <- ncol(X) + 1L
  setup$ZtXY[, col.Y] <- as.vector(Matrix::crossprod(setup$Z, w.prior * y))
  XYt.y <- as.vector(crossprod(cbind(X, y), w.prior * y))
  setup$XYtXY[, col.Y] <- XYt.y
  setup$XYtXY[col.Y, ] <- XYt.y
  setup
}

# (factor = FALSE: without the factorization, whose elimination ordering is most
# of the time for large meshes, see pglmm_field_reduce())
pglmm_sparse_setup <- function(X, Y, terms, weights = FALSE, prior.weights = NULL, factor = TRUE) {
  n <- nrow(X)
  p <- ncol(X)
  Z <- do.call(cbind, lapply(terms, function(z) z$Z))
  q <- ncol(Z)
  n.cols <- vapply(terms, function(z) ncol(z$Z), 1L)
  term.of.col <- rep(seq_along(terms), n.cols)
  Q <- Matrix::bdiag(lapply(terms, function(z) z$Q))
  # prior weights w of gaussian models: V = s2 (W^-1 + Z Theta Q^-1 Theta Z'),
  # so that the cross products of Z, X and Y are weighted (Z' W Z, ...), as
  # for the rows of Z, X and Y multiplied by sqrt(w), and log|V| has the extra
  # -sum(log(w)) (wconst, see pglmm_sparse_LL_value())
  prior.w <- if (is.null(prior.weights)) 1 else prior.weights
  A <- if (is.null(prior.weights)) Matrix::crossprod(Z) else Matrix::crossprod(Z, prior.w * Z)
  if (weights) {
    # the products of the values of Z of each pair of its nonzeros in the same
    # row (an observation), on the upper triangle of Z'Z: one value per row
    # for most terms, several for spatial terms (the nodes of the triangle of
    # the mesh of a site)
    pair.entries <- pglmm_sparse_row_pairs(Z)
  }
  logdetB <- 0
  term.of.col.all <- term.of.col # term of all columns, including auxiliary ones
  aux.vars <- unlist(lapply(seq_along(terms), function(k) {
    lapply(terms[[k]]$aux, function(a) c(a, k = k))
  }), recursive = FALSE)
  if (length(aux.vars)) {
    offset <- cumsum(c(0L, n.cols))
    C <- do.call(cbind, lapply(aux.vars, function(a) {
      Ct <- as(as(as(a$C, "generalMatrix"), "CsparseMatrix"), "TsparseMatrix")
      Matrix::sparseMatrix(i = offset[a$k] + Ct@i + 1L, j = Ct@j + 1L, x = Ct@x,
                           dims = c(q, ncol(Ct)))
    }))
    B <- Matrix::bdiag(lapply(aux.vars, function(a) a$B))
    Q <- rbind(cbind(as(Q, "generalMatrix"), C), cbind(Matrix::t(C), -as(B, "generalMatrix")))
    A <- Matrix::bdiag(A, Matrix::Matrix(0, ncol(C), ncol(C), sparse = TRUE))
    term.of.col.all <- c(term.of.col, rep(vapply(aux.vars, function(a) a$k, 1L), vapply(aux.vars, function(a) ncol(a$C), 1L)))
    logdetB <- sum(vapply(aux.vars, function(a) a$logdetB, 1))
  }
  q.aux <- nrow(Q)

  # common pattern (upper triangle) of Q and A, with their values aligned
  upper <- function(M) {
    M <- as(as(as(M, "generalMatrix"), "CsparseMatrix"), "TsparseMatrix")
    k <- M@i <= M@j
    list(i = M@i[k], j = M@j[k], x = M@x[k])
  }
  Q.upper <- upper(Q)
  A.upper <- upper(A)
  key <- function(t) t$i + as.numeric(t$j) * q.aux # as numeric: no integer overflow
  keys <- sort(unique(c(key(Q.upper), key(A.upper), if (weights) key(pair.entries)))) # ordered by column, then row
  Q.values <- A.values <- numeric(length(keys))
  Q.values[match(key(Q.upper), keys)] <- Q.upper$x
  A.values[match(key(A.upper), keys)] <- A.upper$x
  wmap <- NULL
  if (weights) {
    # repeated (key, row) are summed
    wmap <- Matrix::sparseMatrix(i = match(key(pair.entries), keys), j = pair.entries$row, x = pair.entries$x,
                                 dims = c(length(keys), n))
  }
  rows.M <- as.integer(keys %% q.aux)
  cols.M <- as.integer(keys %/% q.aux)
  M <- Matrix::sparseMatrix(i = rows.M, j = cols.M, x = Q.values + A.values, dims = c(q.aux, q.aux),
                            symmetric = TRUE, index1 = FALSE)
  stopifnot(length(M@x) == length(keys), identical(M@i, rows.M))
  # for the gradients: the entries of the pattern with values of A (A.entries), A
  # as a symmetric matrix (its values are replaced by those of Z' W Z for
  # weights), the multiplicity of the entries of the upper triangle in a sum
  # over all entries (amult), and the columns of each term
  A.entries <- sort(unique(match(c(key(A.upper), if (weights) key(pair.entries)), keys)))
  Asym <- Matrix::sparseMatrix(i = rows.M[A.entries], j = cols.M[A.entries], x = A.values[A.entries], dims = c(q, q),
                               symmetric = TRUE, index1 = FALSE)
  stopifnot(identical(Asym@i, rows.M[A.entries]))
  # gaussian models: X centred and scaled (pglmm_x_cond()), and Y centred
  # when X has an intercept (which changes only the intercept)
  x.scaling <- NULL
  Y.center <- 0
  if (!is.null(Y)) {
    x.scaling <- pglmm_x_cond(X)
    X <- X %*% x.scaling$A
    if (!is.na(x.scaling$int)) {
      Y.center <- mean(Y)
      Y <- Y - Y.center
    }
  }
  XY <- cbind(X, Y)
  use.ldl <- q.aux > q
  # supernodal LL' factorizations (several times faster than simplicial
  # ones for large models), simplicial LDL' ones for auxiliary variables
  # (K is indefinite)
  L <- if (factor) Matrix::Cholesky(M, perm = TRUE, LDL = use.ldl, super = !use.ldl)
  M@factors <- list() # Cholesky() caches the factorization in M
  setup <- list(
    n = n, p = p, q = q, qa = q.aux, Z = Z, term.of.col = term.of.col,
    M = M, qx = Q.values, ax = A.values, wmap = wmap, ti = as.integer(term.of.col.all[rows.M + 1L]), tj = as.integer(term.of.col.all[cols.M + 1L]),
    ldl = use.ldl,
    mi = rows.M, mj = cols.M, ia = A.entries, Asym = Asym, amult = ifelse(rows.M[A.entries] == cols.M[A.entries], 1, 2),
    # the terms of the entries of the pattern of A, and their values times
    # their multiplicity, for the gradients (pglmm_sparse_ia_terms())
    ti.ia = as.integer(term.of.col.all[rows.M[A.entries] + 1L]), tj.ia = as.integer(term.of.col.all[cols.M[A.entries] + 1L]),
    wa.ia = ifelse(rows.M[A.entries] == cols.M[A.entries], 1, 2) * A.values[A.entries],
    wmap.ia = if (weights) wmap[A.entries, , drop = FALSE],
    cols = split(seq_len(q), factor(term.of.col, levels = seq_along(terms))),
    L = L, inv.pos = if (factor) pglmm_sparse_inv_pos(L, rows.M[A.entries], cols.M[A.entries]),
    logdetQ = sum(vapply(terms, function(z) z$logdetQ, 1)) + logdetB,
    ZtXY = as.matrix(Matrix::crossprod(Z, prior.w * XY)), XYtXY = crossprod(XY, prior.w * XY),
    prior.w = prior.weights, wconst = if (is.null(prior.weights)) 0 else 0.5 * sum(log(prior.weights)),
    xA = x.scaling$A, xint = x.scaling$int, logdetA = if (is.null(x.scaling)) 0 else x.scaling$logdetA, yc = Y.center
  )
  # dense factorizations when they are faster (pglmm_dense_choose())
  if (factor) pglmm_dense_choose(setup) else setup
}

# Entries of M^-1 (or of K^-1 with auxiliary variables) at the positions
# (i, j) (0-based) of M, from the factorization L of M (supernodal or
# simplicial): the selected inverse on the pattern of the factor (see
# src/sparse_inverse.cpp), which includes the pattern of M. It costs about as
# much as the factorization.
pglmm_sparse_inv_at <- function(L, i, j) {
  if (inherits(L, "pglmm_dense_factor")) return(pglmm_dense_inv_at(L, i, j))
  inv.perm <- integer(length(L@perm))
  inv.perm[L@perm + 1L] <- seq_along(L@perm) - 1L # position of each row of M in the factor
  if (methods::is(L, "dCHMsuper")) {
    sparse_inv_subset_super(L@super, L@pi, L@px, L@s, L@x, inv.perm[i + 1L], inv.perm[j + 1L])
  } else {
    sparse_inv_subset(L@p, L@i, L@x, L@nz, L@type[2] == 1L, inv.perm[i + 1L], inv.perm[j + 1L])
  }
}

# Positions in the slot x of a supernodal factorization L of the entries
# (i, j) of M (0-based), for sparse_inv_super_pos(); they depend only on the
# symbolic factorization (the same for all values of M). NULL for simplicial
# factorizations.
pglmm_sparse_inv_pos <- function(L, i, j) {
  if (!methods::is(L, "dCHMsuper")) return(NULL)
  inv.perm <- integer(length(L@perm))
  inv.perm[L@perm + 1L] <- seq_along(L@perm) - 1L
  sparse_inv_pos_super(L@super, L@pi, L@px, L@s, inv.perm[i + 1L], inv.perm[j + 1L])
}

# The terms (ti, tj) of the entries of the pattern of A = Z'Z (positions
# setup$ia of the pattern of M), and their values times their multiplicity
# (wa), as computed by pglmm_sparse_setup() (or here, for models fitted by
# earlier versions)
pglmm_sparse_ia_terms <- function(setup) {
  if (!is.null(setup$ti.ia)) return(list(ti = setup$ti.ia, tj = setup$tj.ia, wa = setup$wa.ia))
  A.entries <- setup$ia
  list(ti = as.integer(setup$ti[A.entries]), tj = as.integer(setup$tj[A.entries]), wa = setup$amult * setup$ax[A.entries])
}

# A v and A' v for a sparse matrix A: with C++ loops for dgCMatrix objects
# (the matrices Z and wmap of pglmm_sparse_setup()), which avoid the dispatch
# and conversions of the Matrix package in the inner loops; with the Matrix
# package otherwise
pglmm_spmv <- function(A, v) {
  if (inherits(A, "dgCMatrix")) {
    csc_mv_cpp(A@p, A@i, A@x, A@Dim[1], as.numeric(v))
  } else {
    as.vector(A %*% v)
  }
}

pglmm_sptmv <- function(A, v) {
  if (inherits(A, "dgCMatrix")) {
    csc_tmv_cpp(A@p, A@i, A@x, A@Dim[1], as.numeric(v))
  } else {
    as.vector(Matrix::crossprod(A, v))
  }
}

# A' B for a sparse matrix A and a dense matrix B (a base matrix), as above
pglmm_sptmm <- function(A, B) {
  if (inherits(A, "dgCMatrix")) {
    csc_tmm_cpp(A@p, A@i, A@x, A@Dim[1], B)
  } else {
    as.matrix(Matrix::crossprod(A, B))
  }
}

# Values of M = Q + Theta A Theta on its pattern, for the standard deviations
# theta of the terms, with the values A.values of A (Z'Z, or Z' W Z)
pglmm_sparse_mvals <- function(setup, theta, A.values = setup$ax) {
  sparse_mvals_cpp(setup$qx, as.numeric(A.values), as.integer(setup$ti), as.integer(setup$tj), as.numeric(theta))
}

# Entries of M^-1 on the pattern of A = Z'Z (positions setup$ia of the pattern
# of M), from a factorization L of M obtained from setup$L
# (pglmm_sparse_factor()), with the positions of setup$inv.pos when available
pglmm_sparse_inv_ia <- function(L, setup) {
  if (!is.null(setup$inv.pos) && !is.null(setup$L) && methods::is(L, "dCHMsuper")) {
    sparse_inv_super_pos(L@super, L@pi, L@px, L@s, L@x, setup$inv.pos)
  } else {
    pglmm_sparse_inv_at(L, setup$mi[setup$ia], setup$mj[setup$ia])
  }
}

# Factorization of M (with the values of setup$M replaced), from the symbolic
# factorization setup$L, which fitted models do not keep (pglmm_sparse_keep())
pglmm_sparse_factor <- function(setup, M) {
  if (isTRUE(setup$dense)) return(pglmm_dense_factor(setup, M))
  if (is.null(setup$L)) {
    use.ldl <- isTRUE(setup$ldl)
    # not the factorization cached in M for other values of M@x
    M@factors <- list()
    Matrix::Cholesky(M, perm = TRUE, LDL = use.ldl, super = !use.ldl)
  } else {
    Matrix::update(setup$L, M)
  }
}

# setup (pglmm_sparse_setup()) of the terms terms (with the fields fields) as
# kept in fitted models: only the parts it can be built from again
# (pglmm_setup_parts(), pglmm_fit_setup()), without the factorization, the
# matrix M and the maps of its entries, most of the size of the fits. (Those
# with reduced terms already have only the parts.)
pglmm_sparse_keep <- function(setup, terms, X, fields = list(), weights = FALSE, prior.weights = NULL) {
  if (!is.null(setup$parts)) return(setup)
  out <- pglmm_setup_parts(X, terms, fields, weights = weights, prior.weights = prior.weights)
  out$dense <- isTRUE(setup$dense) # (the choice of pglmm_dense_choose())
  out
}

# setup with the symbolic factorization L (computed again when it was dropped
# by pglmm_sparse_keep()), and the positions in L of the entries of M^-1
# needed by the gradients (pglmm_sparse_inv_ia())
pglmm_sparse_with_L <- function(setup) {
  if (is.null(setup$L) && !isTRUE(setup$dense)) {
    setup$L <- pglmm_sparse_factor(setup, setup$M)
    setup$inv.pos <- pglmm_sparse_inv_pos(setup$L, setup$mi[setup$ia], setup$mj[setup$ia])
  }
  setup
}

# M^-1 R, with the factorization L of M (or of K, with auxiliary variables)
pglmm_sparse_solve <- function(L, setup, R) {
  R <- as.matrix(R)
  if (inherits(L, "pglmm_dense_factor")) return(pglmm_dense_solve(L, R))
  if (setup$qa > setup$q) R <- rbind(R, matrix(0, setup$qa - setup$q, ncol(R)))
  out <- Matrix::solve(L, R, system = "A")
  out <- if (inherits(out, "dgeMatrix")) array(out@x, out@Dim) else as.matrix(out)
  if (setup$qa > setup$q) out[seq_len(setup$q), , drop = FALSE] else out
}

# Pieces of the likelihood for a value of theta (standard deviations of the
# random terms, relative to the residual standard deviation)
pglmm_sparse_eval <- function(theta, setup) {
  if (!is.null(setup$balanced)) return(pglmm_balanced_eval(theta, setup))
  M <- setup$M
  M@x <- pglmm_sparse_mvals(setup, theta)
  L <- pglmm_sparse_factor(setup, M)
  R <- theta[setup$term.of.col] * setup$ZtXY
  Minv.R <- pglmm_sparse_solve(L, setup, R)
  # G = [X Y]' V^-1 [X Y]
  G <- setup$XYtXY - crossprod(R, Minv.R)
  # log|det K| from D of the LDL' factorization (negative for auxiliary variables)
  logdetM <- if (isTRUE(setup$ldl)) {
    sum(log(abs(Matrix::diag(L))))
  } else {
    pglmm_factor_logdet(L)
  }
  c(list(L = L), pglmm_sparse_gls(G, setup), list(
    logdetV = logdetM - setup$logdetQ,
    U = Minv.R # M^-1 R, for the gradient
  ))
}

# The fixed effects and the residual sum of squares from G = [X Y]' V^-1 [X Y]
pglmm_sparse_gls <- function(G, setup) {
  p <- setup$p
  cols.X <- seq_len(p)
  XiVX <- G[cols.X, cols.X, drop = FALSE]
  XiVY <- G[cols.X, p + 1L]
  B.scaled <- solve(XiVX, XiVY)
  # (XiVX and B.scaled: for the centred and scaled Xs and Y of pglmm_sparse_setup();
  # B and logdetXiVX: for X and Y)
  list(
    B = pglmm_sparse_B(setup, B.scaled), Bs = B.scaled, XiVX = XiVX,
    logdetXiVX = as.numeric(determinant(XiVX)$modulus) -
      2 * (if (is.null(setup$logdetA)) 0 else setup$logdetA),
    rss = G[p + 1L, p + 1L] - sum(XiVY * B.scaled) # H' V^-1 H
  )
}

# The same function to minimize as pglmm_gaussian_LL_calc(), from the pieces
# evaluation of pglmm_sparse_eval() (NULL if the evaluation failed)
pglmm_sparse_LL_value <- function(evaluation, setup, REML) {
  if (is.null(evaluation) || !is.finite(evaluation$rss) || evaluation$rss <= 0) return(1e10)
  n <- setup$n
  p <- setup$p
  # prior weights: log|V| = log|V*| - sum(log(w)) (see pglmm_sparse_setup())
  wconst <- if (is.null(setup$wconst)) 0 else setup$wconst
  if (REML) {
    0.5 * ((n - p) * log(evaluation$rss / (n - p)) + evaluation$logdetV + (n - p) +
      evaluation$logdetXiVX) - wconst
  } else {
    0.5 * (n * log(evaluation$rss / n) + evaluation$logdetV + n) - wconst
  }
}

pglmm_sparse_LL <- function(theta, setup, REML, verbose = FALSE) {
  evaluation <- tryCatch(pglmm_sparse_eval(theta, setup), error = function(e) NULL)
  LL <- pglmm_sparse_LL_value(evaluation, setup, REML)
  if (verbose) show(c(LL, theta))
  LL
}

# sums of x by group g (integers 1 to k)
pglmm_sum_by <- function(x, g, k) {
  group_sum_cpp(as.numeric(x), as.integer(g), as.integer(k))
}

# Gradient of pglmm_sparse_LL() over theta (the standard deviations of the
# terms relative to the residual one), from evaluation = pglmm_sparse_eval(theta).
# With M = Q + Theta A Theta (A = Z'Z), d M / d theta_k = D_k A Theta +
# Theta A D_k (D_k: the indicator of the columns of term k), so that
#   d log|V| / d theta_k = tr(M^-1 dM_k),
# from the entries of M^-1 on the pattern of A (pglmm_sparse_inv_at()), and
# with G = [X Y]' V^-1 [X Y] = [X Y]'[X Y] - R' M^-1 R, R = Theta Z'[X Y],
# U = M^-1 R,
#   dG_k = - dR_k' U - U' dR_k + U' dM_k U,  dR_k = D_k Z'[X Y],
# from which the derivatives of the residual sum of squares and of
# log|X' V^-1 X| (REML). With s2, the gradient of minus the log-likelihood
# (up to a constant) at the residual variance s2 instead of its estimate
# (with the residual variance profiled out), for confint().
pglmm_sparse_LL_grad <- function(theta, setup, evaluation, REML, s2 = NULL, Minv.ia = NULL) {
  if (!is.null(setup$balanced)) return(pglmm_balanced_grad(theta, setup, evaluation, REML, s2))
  n <- setup$n
  p <- setup$p
  n.terms <- length(theta)
  cols.X <- seq_len(p)
  col.Y <- p + 1L
  entry.terms <- pglmm_sparse_ia_terms(setup)
  # (Minv.ia: the entries of M^-1 on the pattern of A, when already computed)
  if (is.null(Minv.ia)) Minv.ia <- pglmm_sparse_inv_ia(evaluation$L, setup)
  dlogdetM <- sparse_trace_terms_cpp(Minv.ia, entry.terms$wa, entry.terms$ti, entry.terms$tj,
                                     as.numeric(theta))
  U <- evaluation$U
  A.theta.U <- as.matrix(setup$Asym %*% (theta[setup$term.of.col] * U))
  B <- evaluation$Bs # (Xs and Y of pglmm_sparse_setup(), as setup$ZtXY)
  XiVX.inv <- if (REML) solve(evaluation$XiVX)
  vapply(seq_len(n.terms), function(k) {
    cols.k <- setup$cols[[k]]
    S <- crossprod(U[cols.k, , drop = FALSE], A.theta.U[cols.k, , drop = FALSE])
    E <- crossprod(setup$ZtXY[cols.k, , drop = FALSE], U[cols.k, , drop = FALSE])
    dG <- S + t(S) - E - t(E)
    dG.X <- dG[cols.X, cols.X, drop = FALSE]
    d.rss <- dG[col.Y, col.Y] - 2 * sum(dG[col.Y, cols.X] * B) + sum(B * (dG.X %*% B))
    inv.s2 <- if (is.null(s2)) (if (REML) n - p else n) / evaluation$rss else 1 / s2
    if (REML) {
      0.5 * (inv.s2 * d.rss + dlogdetM[k] + sum(XiVX.inv * dG.X))
    } else {
      0.5 * (inv.s2 * d.rss + dlogdetM[k])
    }
  }, 1)
}

# Approximate Hessian of pglmm_sparse_LL() over theta and the parameters of the
# fields (in the order of pglmm_field_par()), from evaluation =
# pglmm_sparse_eval(): the average information (Gilmour, Thompson and Cullis
# 1995; see also pglmm_laplace_curvature()) of the likelihood with the residual
# variance profiled out, s2 = rss / m (m = n, or n - p with REML):
#   I_kl = (q_k' P q_l / s2 - (q_k' P y) (q_l' P y) / (m s2^2)) / 2,
# with q_k = dV_k P y = Z c_k: c_k = 2 D_k v for theta_k and - Theta Q^-1 dQ v
# for the parameters of fields, v = M^-1 Theta Z' (y - X b). The products
# with q_k only need those of setup (A = Z'Z and Z'[X Y]) and one solve with M.
# NULL when it is not available for a field.
pglmm_sparse_LL_info <- function(theta, setup, evaluation, REML, fields = list()) {
  if (!is.null(setup$balanced)) return(pglmm_balanced_info(theta, setup, evaluation, REML))
  n.terms <- length(theta)
  p <- setup$p
  cols.X <- seq_len(p)
  B <- evaluation$Bs
  theta.col <- theta[setup$term.of.col]
  v <- evaluation$U[, p + 1L] - as.vector(evaluation$U[, cols.X, drop = FALSE] %*% B)
  c.terms <- vapply(seq_len(n.terms), function(k) {
    out <- numeric(setup$q)
    out[setup$cols[[k]]] <- 2 * v[setup$cols[[k]]]
    out
  }, numeric(setup$q))
  c.fields <- pglmm_field_directions(fields, setup, v)
  if (is.null(c.fields)) return(NULL)
  C <- cbind(matrix(c.terms, ncol = n.terms), -theta.col * c.fields$Qi.dQv)
  AC <- as.matrix(setup$Asym %*% C)
  R <- theta.col * AC
  XtC <- crossprod(setup$ZtXY, C) # [X Y]' q
  # [X Y]' V^-1 q and q' V^-1 q
  XVq <- XtC - crossprod(evaluation$U, R)
  qVq <- crossprod(C, AC) - crossprod(R, pglmm_sparse_solve(evaluation$L, setup, R))
  XVq.X <- XVq[cols.X, , drop = FALSE]
  qPq <- qVq - crossprod(XVq.X, solve(evaluation$XiVX, XVq.X))
  qPy <- XVq[p + 1L, ] - as.vector(crossprod(XVq.X, B))
  m <- if (REML) setup$n - p else setup$n
  s2 <- evaluation$rss / m
  0.5 * (qPq / s2 - tcrossprod(qPy) / (m * s2^2))
}

# Lower bound of the scaled variances optimized with analytic gradients:
# d/dv = d/dtheta / (2 theta) cannot be computed at theta = 0, but it is
# accurate for tiny theta (the limit at zero, to 1e-7 relative or better in
# our checks). Variances at this bound are reported as zero
# (pglmm_var_snap()).
pglmm_var_lb <- 1e-12

pglmm_var_snap <- function(v) {
  v[v <= pglmm_var_lb * (1 + 1e-8)] <- 0
  v
}

# Minimize the function fn of the scaled variances x with nlminb() and the
# analytic gradient gradient(x) (pglmm_laplace_optim(); it gives NA for the
# coordinates whose derivative is computed by finite differences). fn and gradient
# share the evaluation at x through an environment, so that the gradient does
# not refactorize. info: the approximate Hessian, if any.
pglmm_grad_optim <- function(fn, gradient, x0, lower, control, info = NULL) {
  pglmm_laplace_optim(fn, x0, lower, control, grad = gradient, info = info)
}

# Pairs of positions (in terms) of a phylogenetic term and its
# non-phylogenetic partner, e.g. 1|sp and 1|sp__ (non-nested terms): by name
# (formula terms), or else by content (random.effects lists, whose terms have
# the names of the list): a non-phylogenetic, non-nested term with the same
# covariate on the same rows and the same groups of rows
pglmm_sparse_pairs <- function(terms) {
  nm <- names(terms)
  out <- list()
  used <- integer(0)
  for (k in seq_along(terms)) {
    z <- terms[[k]]
    if (isTRUE(z$phy) && !isTRUE(z$nested)) {
      l <- match(paste0(z$lhs, "|", z$group), nm)
      if (is.na(l) || isTRUE(terms[[l]]$phy) || isTRUE(terms[[l]]$nested)) {
        l <- NA_integer_
        for (j in setdiff(seq_along(terms), c(k, used))) {
          if (!isTRUE(terms[[j]]$phy) && !isTRUE(terms[[j]]$nested) &&
              pglmm_same_groups(z$Z, terms[[j]]$Z)) {
            l <- j
            break
          }
        }
      }
      if (!is.na(l)) {
        out[[length(out) + 1]] <- c(l, k)
        used <- c(used, l)
      }
    }
  }
  out
}

# Whether the design matrices Z1 and Z2 of two non-nested terms (one value of
# the covariate per row, in the column of its level) have the same covariate
# on the same rows, and levels that correspond one to one
pglmm_same_groups <- function(Z1, Z2) {
  if (is.null(Z1) || is.null(Z2) || nrow(Z1) != nrow(Z2)) return(FALSE)
  trip <- function(Z) {
    z.trip <- Matrix::summary(as(as(Z, "generalMatrix"), "CsparseMatrix"))
    z.trip[order(z.trip$i), c("i", "j", "x")]
  }
  a <- trip(Z1)
  b <- trip(Z2)
  if (nrow(a) != nrow(b) || anyDuplicated(a$i) || !identical(as.integer(a$i), as.integer(b$i)) ||
      !isTRUE(all.equal(a$x, b$x))) {
    return(FALSE)
  }
  na <- length(unique(a$j))
  na == length(unique(b$j)) && na == nrow(unique(cbind(a$j, b$j)))
}

# Local optimization run(x0) (a function returning the result of nlminb()),
# restarted from the "corners" of each pair of positions in pairs (the
# variances of a phylogenetic term and its non-phylogenetic partner, on the
# same scale, see pglmm_sparse_pairs()). These two terms are nearly
# confounded (one value per species, with or without phylogenetic
# covariance), and the likelihood can have a local optimum with both
# variances, and a better one with one of them at zero (or the reverse),
# separated by a barrier. The corners give the sum of the two variances to
# one of them; the corner the solution is already at is skipped. Each corner
# is first screened with a few iterations (run(x, iter.max)): the optimization
# goes on only if it is then already better than the best solution (in our
# checks, two iterations from the right corner were enough to get below a
# local optimum, while the runs from the other corners went back to it in 15
# to 20 iterations; with 120 simulated data sets of 200 species and
# gaussian, binomial and poisson models, REML, ML and PQL, screening with 2
# iterations gave the same fits as with 4, and one iteration missed an
# optimum better by 0.38).
#
# A corner whose objective is then within 10 units of the best solution gets 4
# more iterations (a gamma model of 60 species: 3.7 units worse after 2
# iterations, but 0.7 better at its optimum).
#
# With zeros = TRUE, each variance at zero is then checked for a better
# optimum inside: the likelihood can have a small local optimum at zero,
# separated by a low barrier from the global one, and a long first step of
# nlminb() from the starting value can land in it (gaussian ML fits of
# pglmm_compare(sparse = TRUE): 6 of 80 simulated data sets of 100 and 300
# species, with log-likelihoods lower by 0.5 to 25 than those of
# phylolm::phylolm()). The optimization is run for 3 iterations (run(x, 3))
# from the variance at x0 / 10, ..., x0 / 10^4, and restarted from the best of
# them if it is better than the solution. With zero.screen (a function giving
# the objective at x, for fits whose evaluations are expensive, e.g. those
# with spatial terms), the four starting values are first screened with one
# evaluation each, and only the best one is run for 3 iterations (about 9
# evaluations instead of 20 for each variance at zero).
#
# field.vars: for the models with spatial or temporal terms (fields), the
# position in x of each of their parameters (par: e.g. the log range) and of
# the variances of the terms that have it (vars). When these variances are at
# zero, the likelihood does not depend on the parameter, whose value is then
# arbitrary: the restarts take its starting value (an unlucky value kept the
# variance at zero, up to 0.9 log-likelihood units below the optimum). A
# solution with such a parameter at one of its bounds (bounds) is checked by a
# run from its starting value.
#
# disp.idx: the positions in x of dispersion parameters that are checked as the
# variances at zero, when they are nearly zero.
#
# starts: other starting points, screened as the corners (those of a previous
# optimization of nearly the same function).
#
# The best solution is returned, with the total number of evaluations of the
# function, and the results of the screening of the corners (trials).
pglmm_optim_corners <- function(run, x0, pairs, lower = pglmm_var_lb, screen = 2, zeros = TRUE,
                                var.idx = seq_along(x0), zero.screen = NULL, starts = list(),
                                field.vars = list(), disp.idx = integer(0)) {
  # x (from the best solution) with the starting values (+ shift) of the
  # parameters of the fields whose variances are all at zero in it
  free.fields <- function(x, shift = 0) {
    for (f in field.vars) {
      if (all(best$par[f$vars] <= lower * (1 + 1e-8))) x[f$par] <- x0[f$par] + shift
    }
    x
  }
  best <- run(x0)
  trials <- list()
  n.eval <- best$evaluations[["function"]]
  # a parameter of a field at one of its bounds: again from its starting value
  # (and those of its variances)
  for (f in field.vars) {
    if (min(abs(best$par[f$par] - f$bounds)) > 1e-3 || all(best$par[f$vars] <= lower * (1 + 1e-8))) next
    x <- best$par
    x[c(f$par, f$vars)] <- x0[c(f$par, f$vars)]
    trial <- run(x, 5)
    n.eval <- n.eval + trial$evaluations[["function"]]
    if (trial$objective < best$objective + 0.5) trial <- run(trial$par)
    if (trial$objective < best$objective) best <- trial
  }
  for (pair.entries in pairs) {
    # When one variance of the pair is at zero or small (under 10% of their
    # sum), the corners are also tried with 4 and 16 times the sum: the other
    # optimum can be far beyond it (in the simulations of Williams et al. 2025,
    # 25 species with 30 observations each, a phylogenetic variance of 1.38 for
    # a sum of 0.27, 1.1 log-likelihood units better), and a run from the sum
    # goes back to the solution.
    pair.par <- best$par[pair.entries[1:2]]
    scales <- if (min(pair.par) <= 0.1 * sum(pair.par)) c(1, 4, 16) else 1
    field.pair <- any(pair.entries %in% unlist(lapply(field.vars, `[[`, "vars")))
    corner <- function(side, scale) {
      x <- best$par
      x[pair.entries[side]] <- sum(x[pair.entries[1:2]]) * scale
      x[pair.entries[3 - side]] <- lower
      free.fields(x)
    }
    for (side in 1:2) for (scale in scales) {
      if (sum(best$par[pair.entries[1:2]]) <= 1e-8 || best$par[pair.entries[3 - side]] <= lower * (1 + 1e-8)) next
      if (field.pair && !is.null(zero.screen) && length(scales) > 1) {
        # (spatial and temporal terms, whose evaluations are expensive: only
        # the scale with the best objective)
        if (scale != scales[1]) next
        obj.screen <- vapply(scales, function(k) zero.screen(corner(side, k)), 1)
        n.eval <- n.eval + length(scales)
        obj.screen[!is.finite(obj.screen)] <- Inf
        scale <- scales[which.min(obj.screen)]
      }
      trial <- run(corner(side, scale), screen)
      n.eval <- n.eval + trial$evaluations[["function"]]
      # (not better yet, but close enough to become so: some more iterations)
      # (not for the pairs of spatial and temporal terms, whose evaluations are
      # expensive: it found no better optimum in our simulations)
      if (!field.pair && trial$objective >= best$objective && trial$objective < best$objective + 10) {
        trial <- run(trial$par, 4)
        n.eval <- n.eval + trial$evaluations[["function"]]
      }
      trials <- c(trials, list(trial[c("par", "objective")]))
      if (trial$objective < best$objective) {
        trial <- run(trial$par)
        n.eval <- n.eval + trial$evaluations[["function"]]
        if (trial$objective < best$objective) best <- trial
      }
    }
  }
  for (x in starts) {
    trial <- run(x, screen)
    n.eval <- n.eval + trial$evaluations[["function"]]
    if (trial$objective < best$objective) {
      trial <- run(trial$par)
      n.eval <- n.eval + trial$evaluations[["function"]]
      if (trial$objective < best$objective) best <- trial
    }
  }
  if (zeros) {
    # (var.idx: the positions of the variances in x, e.g. after the fixed
    # effects of the joint ML fits of the Laplace approximation)
    at.zero <- c(intersect(which(best$par <= lower * (1 + 1e-8) & x0 > 10 * lower), var.idx),
                 disp.idx[best$par[disp.idx] < 1e-4 * x0[disp.idx]])
    for (k in at.zero) {
      cand <- lapply(x0[k] * 10^-(1:4), function(v) {
        x <- best$par
        x[k] <- v
        free.fields(x)
      })
      # (a field with no other variance above zero: also with a longer range,
      # or a larger correlation)
      if (!identical(free.fields(x0, 1), x0) && any(vapply(field.vars, function(f) k %in% f$vars, TRUE))) {
        cand <- c(cand, lapply(cand, function(x) free.fields(x, 0.7)))
      }
      if (!is.null(zero.screen)) {
        # (the best candidate by one evaluation, then 3 iterations from it)
        obj.screen <- vapply(cand, zero.screen, 1)
        n.eval <- n.eval + length(cand)
        obj.screen[!is.finite(obj.screen)] <- Inf
        cand <- cand[which.min(obj.screen)]
      }
      # (3 iterations from each candidate: one evaluation missed optima just
      # inside the boundary, 0.2 log-likelihood units better, in those simulations)
      cand.fits <- lapply(cand, run, iter.max = 3)
      n.eval <- n.eval + sum(vapply(cand.fits, function(trial) trial$evaluations[["function"]], 1))
      obj <- vapply(cand.fits, function(trial) trial$objective, 1)
      j <- which.min(obj)
      if (length(j) && obj[j] < best$objective - 1e-8 * (abs(best$objective) + 1)) {
        trial <- run(cand[[j]])
        n.eval <- n.eval + trial$evaluations[["function"]]
        if (trial$objective < best$objective) best <- trial
      }
    }
  }
  best$evaluations[["function"]] <- n.eval
  best$trials <- trials
  best
}

# Binomial and poisson models (PQL) ----
#
# Each step of the penalized quasi-likelihood fit is a gaussian model for the
# working response z with V = W^-1 + s2_obs I + Z G Z' (W: the working
# weights, s2_obs: the variance of the observation-level term 1|obs, if any;
# no residual variance to profile out). The diagonal part is folded into the
# weights w.tilde = 1 / (1 / w + s2_obs), and with u ~ N(0, Theta Q^-1 Theta)
# (Theta: standard deviations of the terms, not relative ones),
#   M = Q + Theta Z' Wt Z Theta,
#   V^-1 = Wt - Wt Z Theta M^-1 Theta Z' Wt,
#   log|V| = log|M| - log|Q| - sum(log(w.tilde)).
# The pattern of M is that of the gaussian model: only its values change with
# the weights (see pglmm_sparse_setup(weights = TRUE)).

# weighted pieces for the standard deviations sd.terms (terms, then 1|obs if
# has.obs) and the working weights w: the factorization L of M, and
# G = [X R]' V^-1 [X R] for the columns XR (n by k). With full = TRUE,
# also Minv.R = M^-1 Theta Z' diag(w.tilde) XR and w.tilde.
pglmm_sparse_weval <- function(sd.terms, setup, w, XR, has.obs, full = FALSE) {
  n.terms <- length(sd.terms) - has.obs
  theta <- abs(sd.terms[seq_len(n.terms)])
  w.tilde <- if (has.obs) w / (1 + sd.terms[n.terms + 1]^2 * w) else w
  M <- setup$M
  ZtWZ.values <- as.vector(setup$wmap %*% w.tilde) # values of Z' Wt Z on the pattern of M
  M@x <- pglmm_sparse_mvals(setup, theta, ZtWZ.values)
  L <- pglmm_sparse_factor(setup, M)
  w.tilde.XR <- w.tilde * XR
  Zt.W.XR <- as.matrix(Matrix::crossprod(setup$Z, w.tilde.XR))
  R <- theta[setup$term.of.col] * Zt.W.XR
  Minv.R <- pglmm_sparse_solve(L, setup, R)
  G <- crossprod(XR, w.tilde.XR) - crossprod(R, Minv.R)
  logdetM <- if (isTRUE(setup$ldl)) {
    sum(log(abs(Matrix::diag(L))))
  } else {
    pglmm_factor_logdet(L)
  }
  # (the weights of the Laplace approximation, used for the conditional
  # variances, can be negative where the log density is not concave: V is then
  # not a covariance matrix, and log|V| is not used)
  out <- list(L = L, G = G, logdetV = if (all(w.tilde > 0)) logdetM - setup$logdetQ - sum(log(w.tilde)) else NaN)
  if (full) {
    out$MiR <- Minv.R
    out$wt <- w.tilde
    out$th <- theta
    out$aw <- ZtWZ.values
    out$ZW <- Zt.W.XR
  }
  out
}

# The same function to minimize as pglmm_LL_cpp() (the variance step of PQL):
# 0.5 * (log|V| + H' V^-1 H + log|X' V^-1 X| (REML)), from the pieces evaluation of
# pglmm_sparse_weval() (NULL if the evaluation failed)
pglmm_sparse_glmm_LL_value <- function(evaluation, REML) {
  if (is.null(evaluation)) return(1e10)
  p <- ncol(evaluation$G) - 1L
  cols.X <- seq_len(p)
  LL <- 0.5 * (evaluation$logdetV + evaluation$G[p + 1L, p + 1L])
  if (REML) LL <- LL + 0.5 * as.numeric(determinant(evaluation$G[cols.X, cols.X, drop = FALSE])$modulus)
  if (!is.finite(LL)) LL <- 1e10
  LL
}

pglmm_sparse_glmm_LL <- function(sd.terms, setup, w, XH, REML, has.obs, verbose = FALSE) {
  evaluation <- tryCatch(pglmm_sparse_weval(sd.terms, setup, w, XH, has.obs), error = function(e) NULL)
  LL <- pglmm_sparse_glmm_LL_value(evaluation, REML)
  if (verbose) show(c(LL, sd.terms))
  LL
}

# Gradient of pglmm_sparse_glmm_LL() over the standard deviations of the terms
# and the variance s2 of 1|obs (if any), from evaluation = pglmm_sparse_weval(full =
# TRUE), as pglmm_sparse_LL_grad() with A = Z' Wt Z and R = Theta Z' Wt [X H]
# (H is not profiled out here). For s2, with d wt / d s2 = -wt^2:
#   d log|V| / d s2 = tr(M^-1 Theta Z' diag(-w.tilde^2) Z Theta) + sum(wt),
#   dG = -[X H]' diag(w.tilde^2) [X H] - d.R' U - U' d.R + U' dM U,
#   d.R = Theta Z' diag(-w.tilde^2) [X H].
pglmm_sparse_glmm_LL_grad <- function(evaluation, setup, XH, REML, has.obs) {
  theta <- evaluation$th
  n.terms <- length(theta)
  p <- ncol(XH) - 1L
  cols.X <- seq_len(p)
  col.Y <- p + 1L
  A.entries <- setup$ia
  entry.terms <- pglmm_sparse_ia_terms(setup)
  term.i <- entry.terms$ti
  term.j <- entry.terms$tj
  z <- setup$amult * pglmm_sparse_inv_ia(evaluation$L, setup)
  dlogdetM <- sparse_trace_terms_cpp(z, evaluation$aw[A.entries], entry.terms$ti, entry.terms$tj, as.numeric(theta))
  U <- evaluation$MiR
  theta.U <- theta[setup$term.of.col] * U
  A.sym <- setup$Asym
  A.sym@x <- evaluation$aw[A.entries]
  A.theta.U <- as.matrix(A.sym %*% theta.U)
  XiVX.inv <- if (REML) solve(evaluation$G[cols.X, cols.X, drop = FALSE])
  dfun <- function(dG, dlogdet) {
    0.5 * (dlogdet + dG[col.Y, col.Y] + (if (REML) sum(XiVX.inv * dG[cols.X, cols.X, drop = FALSE]) else 0))
  }
  grad <- vapply(seq_len(n.terms), function(k) {
    cols.k <- setup$cols[[k]]
    S <- crossprod(U[cols.k, , drop = FALSE], A.theta.U[cols.k, , drop = FALSE])
    E <- crossprod(evaluation$ZW[cols.k, , drop = FALSE], U[cols.k, , drop = FALSE])
    dfun(S + t(S) - E - t(E), dlogdetM[k])
  }, 1)
  if (has.obs) {
    w.tilde2 <- evaluation$wt^2
    dA.values <- -as.vector(setup$wmap.ia %*% w.tilde2) # values of Z' diag(-w.tilde^2) Z
    dA.sym <- setup$Asym
    dA.sym@x <- dA.values
    d.R <- theta[setup$term.of.col] * as.matrix(Matrix::crossprod(setup$Z, -w.tilde2 * XH))
    E <- crossprod(d.R, U)
    dG <- -crossprod(XH, w.tilde2 * XH) - E - t(E) + crossprod(theta.U, as.matrix(dA.sym %*% theta.U))
    grad <- c(grad, dfun(dG, sum(z * theta[term.i] * theta[term.j] * dA.values) + sum(evaluation$wt)))
  }
  grad
}

# Data of a binomial or poisson model for the sparse and Laplace code: the
# observation-level term (as in prep_dat_pglmm()): for poisson models and
# binomial models with more than one trial, unless a nested term without
# phylogeny already has one level per observation; rows with missing values
# in the response, predictors, or random terms are dropped.
pglmm_glmm_data <- function(formula, data, family, add.obs.re = TRUE, re.list = FALSE,
                            re.parsed = NULL) {
  formula.nobars <- pglmm_nobars(formula)
  parsed.re <- if (is.null(re.parsed)) pglmm_parse_re(formula, data) else re.parsed
  # observation-level term (as prep_dat_pglmm()); not with random.effects
  # lists (re.list = TRUE), which give all the random terms
  has.obs <- !re.list && pglmm_re_obs(parsed.re$terms, data, formula.nobars, family, add.obs.re)
  # rows with missing values in the response, predictors, or random terms are dropped
  data <- data[pglmm_complete_rows(formula, data, parsed.re$vars), , drop = FALSE]
  mframe <- model.frame(formula.nobars, data = data, na.action = NULL)
  X <- model.matrix(attr(mframe, "terms"), data = mframe)
  Y <- model.response(mframe)
  # a factor response of binomial models: the first level is a failure, the
  # others successes (as glm()); logical: TRUE is a success
  if (family == "binomial" && is.factor(Y)) Y <- as.numeric(Y != levels(Y)[1])
  if (is.logical(Y)) Y <- as.numeric(Y)
  if (is.matrix(Y) && ncol(Y) == 2) { # success, failure
    size <- rowSums(Y)
    Y <- Y[, 1]
  } else {
    size <- rep(1, length(Y))
  }
  Y <- as.numeric(Y)
  # prior weights (weights of pglmm()): for binomial models, the numbers of
  # trials of a proportion as response, as in glm(), so that they go in size;
  # for the other families, they multiply the log density (wt)
  prior.weights <- pglmm_prior_weights(data)
  wt <- NULL
  if (!is.null(prior.weights)) {
    if (pglmm_trials_family(family)) {
      if (any(size != 1)) {
        phyr_abort("give binomial data either as cbind(successes, failures) or as proportions with ",
                   "weights (the numbers of trials), not both.")
      }
      if (any(Y < 0 | Y > 1)) {
        phyr_abort("with weights, the response of binomial models should be proportions ",
                   "(successes / trials, the weights).")
      }
      Y <- Y * prior.weights
      size <- prior.weights
      # (non-integer numbers of successes: an error of the check of the family)
    } else {
      wt <- prior.weights
    }
  }
  # the response is valid for the family (also checked by the Laplace code)
  spec <- pglmm_family_spec(family)
  if (!is.null(spec)) spec$check(Y, size)
  # offset() terms of the formula (NULL if none), used with method = "Laplace"
  offset <- model.offset(mframe)
  if (!is.null(offset)) offset <- as.numeric(offset)
  list(formula.nobars = formula.nobars, data = data, X = X, Y = Y, size = size,
       has.obs = has.obs, offset = offset, wt = wt, prior.weights = prior.weights)
}

# Fit a binomial or poisson pglmm (PQL) with the sparse precision matrix of the
# phylogeny. The PQL loop is the same as in pglmm_engine_dense_pql() (and
# pglmm_internal_cpp()): the same updates, convergence rules and tolerances.
pglmm_engine_sparse_pql <- function(model) {
  data <- model$data
  s2.init <- model$s2.init
  B.init <- model$B.init
  reltol <- pglmm_default_reltol("sparse", model)
  optimizer <- pglmm_sparse_optimizer(model)
  model.data <- pglmm_glmm_data(model$formula, data, model$family, model$add.obs.re, re.list = !is.null(model$re.terms),
                        re.parsed = model$re.parsed)
  formula.nobars <- model.data$formula.nobars
  data <- model.data$data
  X.orig <- model.data$X
  Y <- model.data$Y
  size <- model.data$size
  has.obs <- model.data$has.obs
  n <- nrow(X.orig)
  p <- ncol(X.orig)
  # the fixed effects are estimated for X centred and scaled (pglmm_x_cond()),
  # and transformed back at the end: the log-likelihood (with that at zero
  # variances computed with the same X) needs no correction
  x.scaling <- pglmm_x_cond(X.orig)
  X <- X.orig %*% x.scaling$A
  dimnames(X) <- dimnames(X.orig)

  model.terms <- pglmm_sparse_model_terms(model$formula, data, model$cov_ranef, model$standardize_cov,
                                          model$repulsion, model$phylo_only,
                                 model$re.terms, model$re.parsed)
  terms <- model.terms$terms
  n.terms <- length(terms)
  nested <- model.terms$nested
  setup <- pglmm_sparse_setup(X, NULL, terms, weights = TRUE)
  q <- n.terms + has.obs

  if (!is.null(B.init) && length(B.init) != p) {
    phyr_warn("B.init not correct length, so computed B.init using glm()")
    B.init <- NULL
  }
  if (is.null(B.init)) {
    B.init <- glm(formula = formula.nobars, data = data, family = model$family, na.action = na.omit)$coefficients
  }
  B.init <- matrix(as.numeric(B.init), ncol = 1)
  B <- solve(x.scaling$A, B.init)
  # scale factors of the variances (terms, then 1|obs), for nlminb()
  scale.factors <- c(pglmm_sparse_sf(terms), if (has.obs) 1)
  use.grad <- optimizer %in% c("nlminb", "lbfgs")
  # starting values: 0.25 (by default) for the variances, or with nlminb()
  # for the variances multiplied by the scale factors
  sd.terms <- if (is.null(s2.init)) {
    if (use.grad) sqrt(0.25 / scale.factors) else rep(sqrt(0.25), q)
  } else {
    sqrt(pglmm_s2_init(s2.init, q))
  }
  s2.init <- sd.terms^2

  linkinv <- if (model$family == "binomial") stats::plogis else exp
  workW <- function(mu) if (model$family == "binomial") size * mu * (1 - mu) else mu
  workZ <- function(B, b, mu) {
    if (model$family == "binomial") {
      as.vector(X %*% B) + b + (Y / size - mu) / (mu * (1 - mu))
    } else {
      as.vector(X %*% B) + b + (Y - mu) / mu
    }
  }

  nlopt_algor <- switch(optimizer,
    "bobyqa" = "NLOPT_LN_BOBYQA", "nelder-mead-nlopt" = , "Nelder-Mead" = "NLOPT_LN_NELDERMEAD",
    "NLOPT_LN_SBPLX"
  )
  lower.bound <- if (nlopt_algor == "NLOPT_LN_BOBYQA") rep(0, q)
  opts <- list(algorithm = nlopt_algor, ftol_rel = reltol, ftol_abs = reltol,
               xtol_rel = 1e-6, maxeval = model$maxit)

  b <- rep(0, n)
  mu <- linkinv(as.vector(X %*% B))
  tol2 <- model$tol.pql^2
  est.ss <- sd.terms
  est.B <- B
  old.ss <- rep(1e6, q)
  old.B <- rep(1e6, p)
  iteration <- 0
  n.eval <- 0
  LL <- NA
  convcode <- 0
  while ((sum((est.ss - old.ss)^2) > tol2 || sum((est.B - old.B)^2) > tol2) &&
         iteration <= model$maxit.pql) {
    old.ss <- est.ss
    old.B <- est.B
    iteration.m <- 0
    est.B.m <- B
    old.B.m <- rep(1e6, p)
    # mean component: B and b for the current sd.terms
    while (sum((est.B.m - old.B.m)^2) > tol2 && iteration.m <= model$maxit.pql) {
      old.B.m <- est.B.m
      w <- workW(mu)
      z <- workZ(B, b, mu)
      evaluation <- pglmm_sparse_weval(sd.terms, setup, w, cbind(X, z), has.obs, full = TRUE)
      cols.X <- seq_len(p)
      B <- solve(evaluation$G[cols.X, cols.X, drop = FALSE], evaluation$G[cols.X, p + 1L])
      # V^-1 r = Wt (r - Z Theta M^-1 Theta Z' Wt r), r = z - X B;
      # b = (V - W^-1) V^-1 r = r - V^-1 r / w
      r <- z - as.vector(X %*% B)
      v <- evaluation$th[setup$term.of.col] * as.vector(evaluation$MiR[, p + 1L] - evaluation$MiR[, cols.X, drop = FALSE] %*% B)
      iV.r <- evaluation$wt * (r - as.vector(setup$Z %*% v))
      b <- r - iV.r / w
      mu <- linkinv(as.vector(X %*% B) + b)
      B <- matrix(B, ncol = 1)
      est.B.m <- B
      iteration.m <- iteration.m + 1
      if (model$verbose) show(c(iteration, B))
      if (any(is.nan(B))) {
        phyr_abort("Estimation of B failed. Check for lack of variation in Y. You could try with a smaller s2.init, but this might not help.")
      }
    }
    # variance component
    w <- workW(mu)
    H <- workZ(B, b, mu) - as.vector(X %*% B)
    XH <- cbind(X, H)
    if (use.grad) {
      # nlminb() with the analytic gradient (pglmm_sparse_glmm_LL_grad()), on
      # the scale of the variances multiplied by their scale factors, as for
      # gaussian models (pglmm_engine_sparse_gaussian())
      cache <- new.env(parent = emptyenv())
      fn <- function(v) {
        s <- sqrt(pmax(v, 0) / scale.factors)
        cache$ev <- NULL # (frees the previous factorization before the next one)
        evaluation <- tryCatch(pglmm_sparse_weval(s, setup, w, XH, has.obs, full = TRUE), error = function(e) NULL)
        cache$v <- v
        cache$ev <- evaluation
        LL <- pglmm_sparse_glmm_LL_value(evaluation, model$REML)
        if (model$verbose) show(c(LL, s))
        LL
      }
      gradient <- function(v) {
        if (!identical(cache$v, v)) fn(v)
        if (is.null(cache$ev)) return(rep(NA_real_, q))
        grad <- pglmm_sparse_glmm_LL_grad(cache$ev, setup, XH, model$REML, has.obs)
        term.idx <- seq_len(n.terms)
        # d / dv = d / d theta / (2 theta scale.factors) for the terms; d / d s2 for 1|obs
        grad[term.idx] <- grad[term.idx] / (2 * cache$ev$th * scale.factors[term.idx])
        grad[!is.finite(grad)] <- NA
        grad
      }
      # lower bound: pglmm_var_lb for the terms, zero for 1|obs (its
      # derivative is defined at zero)
      lower <- c(rep(pglmm_var_lb, n.terms), if (has.obs) 0)
      run <- function(x, iter.max = model$maxit) {
        pglmm_grad_optim(fn, gradient, pmax(x, lower), lower,
                         list(rel.tol = reltol, eval.max = model$maxit, iter.max = iter.max))
      }
      # the corners of phylogenetic terms and their partners (see
      # pglmm_optim_corners()) at the first iteration only: the next ones start
      # from the solution of the previous one
      corner.fit <- pglmm_optim_corners(run, sd.terms^2 * scale.factors, if (iteration == 0) pglmm_sparse_pairs(terms) else list(),
                                zeros = iteration == 0)
      n.eval <- n.eval + corner.fit$evaluations[["function"]]
      sd.terms <- sqrt(c(pglmm_var_snap(corner.fit$par[seq_len(n.terms)]), corner.fit$par[-seq_len(n.terms)]) / scale.factors)
      LL <- corner.fit$objective
      convcode <- corner.fit$convergence
    } else {
      corner.fit <- nloptr::nloptr(
        x0 = sd.terms, eval_f = pglmm_sparse_glmm_LL, lb = lower.bound, opts = opts, setup = setup, w = w, XH = XH,
        REML = model$REML, has.obs = has.obs, verbose = model$verbose
      )
      n.eval <- n.eval + corner.fit$iterations
      sd.terms <- abs(corner.fit$solution)
      LL <- corner.fit$objective
      convcode <- corner.fit$status
    }
    if (model$verbose) cat("var part:", iteration, LL, sd.terms, "\n")
    est.ss <- sd.terms
    est.B <- B
    iteration <- iteration + 1
  }
  rownames(B) <- colnames(X)

  # final pieces, at the final sd.terms and mu
  w <- workW(mu)
  evaluation <- pglmm_sparse_weval(sd.terms, setup, w, cbind(X, H), has.obs, full = TRUE)
  cols.X <- seq_len(p)
  B.cov <- solve(evaluation$G[cols.X, cols.X, drop = FALSE])
  # the fixed effects of the data (X.orig); B and X stay centred and scaled for the
  # log-likelihood below
  B.orig <- x.scaling$A %*% B
  rownames(B.orig) <- colnames(X.orig)
  B.cov <- as.matrix(x.scaling$A %*% B.cov %*% t(x.scaling$A))
  dimnames(B.cov) <- list(colnames(X.orig), colnames(X.orig))
  B.se <- as.matrix(unname(diag(B.cov)))^0.5
  B.zscore <- B.orig / B.se
  # conditional modes: u = Theta M^-1 Theta Z' Wt H for the terms, and
  # s2_obs V^-1 H for 1|obs
  th.col <- evaluation$th[setup$term.of.col]
  u <- th.col * evaluation$MiR[, p + 1L]
  iV.H <- evaluation$wt * (H - as.vector(setup$Z %*% u))
  u.obs <- if (has.obs) sd.terms[q]^2 * iV.H

  names(sd.terms) <- c(names(terms), if (has.obs) "1|obs")
  s2 <- sd.terms^2
  i.nested <- c(which(nested), if (has.obs) q)
  s2n <- if (length(i.nested)) s2[i.nested] else NULL
  s2r <- if (any(!nested)) s2[which(!nested)] else NULL

  # log-likelihood, as pglmm_engine_dense_pql()
  # (on the log scale: plogis(eta) is 0 or 1 for large |eta|, which gave
  # 0 * log(0) = NaN)
  eta_hat <- as.vector(X %*% B)
  if (model$family == "binomial") {
    logLik.glm <- sum(Y * plogis(eta_hat, log.p = TRUE) + (size - Y) * plogis(-eta_hat, log.p = TRUE) +
                        lchoose(size, Y))
  } else {
    logLik.glm <- sum(-exp(eta_hat) + Y * eta_hat - lfactorial(Y))
  }
  logdetV_null <- -sum(log(w))
  HiVH_null <- sum(H^2 * w)
  if (model$REML) {
    LL_null <- 0.5 * (logdetV_null + HiVH_null + as.numeric(determinant(crossprod(X * sqrt(w)))$modulus))
  } else {
    LL_null <- 0.5 * (logdetV_null + HiVH_null)
  }
  logLik <- logLik.glm + as.numeric(-LL + LL_null)
  # the fixed effects and the variances (binomial and poisson models have no
  # residual variance)
  k <- p + q
  if (if (use.grad) convcode != 0 else (convcode >= 5 || convcode < 0)) {
    phyr_warn("Optimizer (", optimizer, ") did not converge (",
              if (use.grad) paste("nlminb:", corner.fit$message) else paste("nloptr status =", convcode),
              "). Estimates may be unreliable. Consider increasing maxit.")
  }
  # (convcode 0 for success with all optimizers: nloptr's 1-4)
  if (!use.grad && convcode >= 1 && convcode <= 4) convcode <- 0
  if (iteration > model$maxit.pql) {
    phyr_warn("The PQL iterations did not converge (maxit.pql = ", model$maxit.pql, ").")
  }

  # (random.effects lists are stored as given, by pglmm_fit())
  random.effects <- pglmm_sparse_re_store(terms, data, model.terms, model$re.terms, has.obs)

  results <- list(
    formula = formula.nobars, data = data, family = model$family, random.effects = random.effects,
    B = B.orig, B.se = B.se, B.cov = B.cov, B.zscore = B.zscore,
    B.pvalue = 2 * pnorm(abs(B.zscore), lower.tail = FALSE),
    ss = sd.terms, s2n = s2n, s2r = s2r, s2resid = NULL,
    scale_factors = pglmm_sparse_scale_factors(terms, model.terms, has.obs),
    logLik = logLik, df = k, AIC = -2 * logLik + 2 * k, BIC = -2 * logLik + k * log(n),
    REML = model$REML, bayes = FALSE, s2.init = s2.init, B.init = B.init, Y = Y, size = size, X = X.orig,
    H = matrix(H, ncol = 1), mu = matrix(mu, ncol = 1, dimnames = list(seq_len(n), NULL)),
    nested = list(), Zt = NULL, St = NULL,
    convcode = convcode, niter = n.eval, iterations.pql = iteration,
    sparse = list(
      pre = pglmm_sparse_keep(setup, terms, X, weights = TRUE), u = u, u.obs = u.obs, theta = evaluation$th, has.obs = has.obs, w = w,
      formula.order = model.terms$formula.order,
      terms = pglmm_sparse_keep_terms(terms)
    ),
    cov_ranef_updated = model.terms$cov_ranef_updated
  )
  results <- new_communityPGLMM(results, "sparse_pql")
  results
}

# random.effects of a model fitted with sparse = TRUE: the same structure as
# the random.effects of the default code (in the order of the parameters),
# without the (dense) covariance matrices; nested terms are given as
# list(1, sp, covar, site)
pglmm_sparse_random_effects <- function(terms, data) {
  lapply(terms, function(z) {
    f <- lapply(z$group, function(g) factor(data[[g]], levels = unique(as.character(data[[g]]))))
    group.names <- ifelse(z$phy, paste0(z$group, "__"), z$group)
    if (z$nested && length(z$group) == 1) { # phylo_only (pglmm_compare())
      out <- list(1, f[[1]], covar = NULL)
      names(out)[2] <- group.names
    } else if (z$nested) {
      out <- list(1, f[[1]], covar = NULL, f[[2]])
      names(out)[c(2, 4)] <- group.names
    } else {
      out <- list(if (z$lhs == "1") 1 else data[[z$lhs]], f[[1]], covar = NULL)
      names(out)[2] <- group.names
    }
    out
  })
}

# Fit a gaussian pglmm with the sparse precision matrix of the phylogeny
pglmm_engine_sparse_gaussian <- function(model) {
  data <- model$data
  reltol <- pglmm_default_reltol("sparse", model)
  optimizer <- pglmm_sparse_optimizer(model)
  model.data <- pglmm_gaussian_data(model$formula, data, model$re.parsed, model$phylo_only)
  formula.nobars <- model.data$formula.nobars
  data <- model.data$data
  X <- model.data$X
  Y0 <- model.data$Y0
  offset <- model.data$offset
  Y <- model.data$Y
  n <- nrow(X)
  p <- ncol(X)
  prior.weights <- pglmm_prior_weights(data) # weights of pglmm() (NULL if none)

  model.terms <- pglmm_sparse_model_terms(model$formula, data, model$cov_ranef, model$standardize_cov,
                                          model$repulsion, model$phylo_only,
                                 model$re.terms, model.data$re, lazy = TRUE)
  terms <- model.terms$terms
  n.terms <- length(terms)
  nested <- model.terms$nested
  # (terms estimated with less random effects, see pglmm_reduce())
  make.setup <- function(z, factor = TRUE) pglmm_sparse_setup(X, Y, z, prior.weights = prior.weights, factor = factor)
  model.setup <- pglmm_reduce(terms, make.setup)
  reduced <- model.setup$reduced
  setup <- model.setup$setup # (NULL if reduced)
  terms <- model.setup$terms

  scale.factors <- pglmm_sparse_sf(terms)
  # spatial terms (fields, see pglmm_field_terms()): their parameters (e.g.
  # the range) are optimized with the variances, and setup has the values of
  # their precision matrices at the estimates
  setup.u <- if (is.null(reduced)) setup else reduced$setup
  fields <- pglmm_field_terms(setup.u, if (is.null(reduced)) terms else reduced$terms)
  if (length(fields) || !is.null(reduced)) {
    optim.result <- pglmm_field_gaussian_optim(setup.u, fields, scale.factors, pglmm_sparse_pairs(terms), model$REML,
                                               model$s2.init, reltol, model$maxit, model$verbose, optimizer)
    # setup.u: the setup of the estimation; setup: that of the fit, for
    # reduced terms only its parts (pglmm_setup_parts())
    setup.u <- optim.result$setup
    fields <- optim.result$fields
    setup <- if (is.null(reduced)) setup.u else pglmm_setup_parts(X, terms, fields, prior.weights = prior.weights)
  } else {
    optimize <- function(setup) {
      pglmm_sparse_gaussian_optim(setup, scale.factors, pglmm_sparse_pairs(terms), model$REML, model$s2.init,
                                  reltol, model$maxit, model$verbose, optimizer)
    }
    # (complete data with a nested term: without factorizations)
    balanced <- pglmm_balanced(setup, pglmm_balanced_structure(setup, terms, data), X, Y)
    optim.result <- optimize(balanced)
    if (!is.null(balanced$balanced)) {
      LL <- pglmm_sparse_LL(optim.result$theta, setup, model$REML)
      if (abs(LL - optim.result$LL) > 1e-7 * (1 + abs(LL))) optim.result <- optimize(setup) else optim.result$LL <- LL
    }
  }
  theta <- optim.result$theta
  LL <- optim.result$LL
  # (1e10: the value of pglmm_sparse_LL_value() where the likelihood cannot
  # be evaluated, e.g. with a residual sum of squares of zero)
  if (!is.finite(LL) || LL >= 1e10) {
    phyr_abort("The likelihood of the gaussian model could not be evaluated at any value of the ",
               "variances (e.g. residuals of zero): check the response and the fixed effects.")
  }
  convcode <- optim.result$convcode
  conv.msg <- optim.result$conv.msg
  n.eval <- optim.result$n.eval
  evaluation <- pglmm_sparse_eval(theta, setup.u)

  s2resid <- evaluation$rss / (if (model$REML) n - p else n)
  B <- matrix(evaluation$B, ncol = 1, dimnames = list(colnames(X), NULL))
  B.cov <- pglmm_sparse_bcov(setup.u, evaluation, s2resid)
  dimnames(B.cov) <- NULL
  if (length(fields)) {
    # (spatial and temporal terms: with the uncertainty of the variances and
    # ranges, as sdmTMB)
    B.cov.par <- pglmm_field_bcov(setup.u, fields, theta, optim.result$field.par, scale.factors, model$REML)
    if (!is.null(B.cov.par)) B.cov <- B.cov + B.cov.par
  }
  B.se <- matrix(sqrt(diag(B.cov)), ncol = 1)
  H <- Y - as.vector(X %*% B)
  # conditional modes of all levels and nodes: u = Theta M^-1 Theta Z'H
  th.col <- theta[setup.u$term.of.col]
  u <- th.col * as.vector(pglmm_sparse_solve(evaluation$L, setup.u,
    th.col * as.vector(Matrix::crossprod(setup.u$Z, (if (is.null(prior.weights)) 1 else prior.weights) * H))))
  if (!is.null(reduced)) u <- pglmm_field_expand(u, setup.u, setup, fields, reduced$terms)
  names(u) <- names(terms)[setup$term.of.col]

  if (model$REML) {
    logLik <- -0.5 * (n - p) * log(2 * pi) - LL
  } else {
    logLik <- -0.5 * n * log(2 * pi) - LL
  }
  s2 <- s2resid * theta^2
  names(theta) <- names(s2) <- names(terms)
  names(s2resid) <- "residual"
  ss <- c(theta, sqrt(s2resid))
  B.zscore <- B / B.se
  k <- p + n.terms + 1 + length(optim.result$field.par)
  if (!is.null(conv.msg)) {
    phyr_warn("The optimizer did not converge (", conv.msg,
              "). Estimates may be unreliable. Consider increasing maxit.")
  }

  # same structure as the random.effects of the default code (in the order of
  # the formula), without the (dense) covariance matrices; nested terms are
  # given as list(1, sp, covar, site)
  # (random.effects lists are stored as given, by pglmm_fit())
  random.effects <- pglmm_sparse_re_store(terms, data, model.terms, model$re.terms)

  results <- list(
    formula = formula.nobars, data = data, family = "gaussian",
    random.effects = random.effects,
    B = B, B.se = B.se, B.cov = B.cov, B.zscore = B.zscore,
    B.pvalue = 2 * pnorm(abs(B.zscore), lower.tail = FALSE),
    ss = ss, s2n = if (any(nested)) s2[nested] else numeric(0),
    s2r = if (any(!nested)) s2[!nested] else numeric(0), s2resid = s2resid,
    scale_factors = pglmm_sparse_scale_factors(terms, model.terms),
    logLik = logLik, df = k, AIC = -2 * logLik + 2 * k,
    BIC = -2 * logLik + k * log(n),
    REML = model$REML, bayes = FALSE, s2.init = model$s2.init, B.init = NULL, Y = Y0, X = X, offset = offset,
    prior.weights = prior.weights,
    H = matrix(H, ncol = 1), mu = NULL, nested = list(), Zt = NULL, St = NULL,
    convcode = convcode, niter = n.eval,
    sparse = list(
      pre = pglmm_sparse_keep(setup, terms, X, fields, prior.weights = prior.weights), u = u, theta = theta, formula.order = model.terms$formula.order,
      # for refits to new responses (pglmm_refitter())
      sf = scale.factors, pairs = pglmm_sparse_pairs(terms),
      control = list(reltol = reltol, maxit = model$maxit, optimizer = optimizer),
      terms = pglmm_sparse_keep_terms(terms),
      fields = if (length(fields)) pglmm_field_keep(fields, !is.null(reduced)),
      reduced = !is.null(reduced) # (pglmm_field_restore_reduced())
    ),
    # spatial terms: their ranges (estimated or fixed), and the parameters
    # estimated (e.g. the log range)
    spatial = if (length(fields)) pglmm_field_summary(fields, optim.result$field.par),
    # (and in sparse, what refits and profiles need of them: pglmm_field_restore())
    cov_ranef_updated = model.terms$cov_ranef_updated
  )
  results <- new_communityPGLMM(results, "sparse_gaussian")
  results
}

# s2.init of the sparse and Laplace code, with one value per random term (q):
# a single value is recycled, other lengths are an error
pglmm_s2_init <- function(s2.init, q, resid = FALSE) {
  # gaussian models (resid = TRUE), parameterized with the ratios of the
  # variances to the residual variance: q + 1 values are those of ss^2 of a
  # fit (the ratios, then the residual variance, which is not used)
  if (resid && length(s2.init) == q + 1 && q > 0) return(s2.init[seq_len(q)])
  if (length(s2.init) != 1 && length(s2.init) != q) {
    phyr_abort("s2.init should have one value, or one value per random term (", q, ")",
               if (resid) paste0(" (or ", q + 1, " values, as ss^2 of a fit, whose last one is not used)"),
               "; it has ", length(s2.init), ".")
  }
  rep_len(s2.init, q)
}

# Scale factors of the terms, by which their variances are multiplied for the
# optimization: the mean diagonal of their standardized covariance matrices,
# times the mean square of the covariate of random slopes, i.e. the variances
# of the values of the terms (with a covariate in small units, e.g. a sd of
# 1e-6, the variance of its slope is very large, and the optimizer stayed at
# zero, with a log-likelihood 38 to 250 units below the maximum)
pglmm_sparse_sf <- function(terms) {
  scale.factors <- vapply(terms, function(z) z$mean.diag * pglmm_rms(z$Z)^2, 1)
  scale.factors[!is.finite(scale.factors) | scale.factors <= 0] <- 1
  scale.factors
}

# Maximization of the profiled (restricted) likelihood of a gaussian model
# over the standard deviations theta of its terms (relative to the residual
# one), from setup (pglmm_sparse_setup(), with its symbolic factorization L),
# the scale factors scale.factors of the terms (pglmm_sparse_sf()) and their pairs
# (pglmm_sparse_pairs()). s2.init: the starting values of theta^2 (NULL: the
# default). Returns theta, the minimized function LL, the convergence code and
# message (NULL if it converged) and the number of evaluations. Used by
# pglmm_engine_sparse_gaussian() and pglmm_refitter().
pglmm_sparse_gaussian_optim <- function(setup, scale.factors, pairs, REML, s2.init = NULL, reltol = 1e-10,
                                        maxit = 500, verbose = FALSE, optimizer = "nlminb") {
  n.terms <- length(scale.factors)
  if (optimizer %in% c("nlminb", "lbfgs")) {
    # Default: nlminb() with the analytic gradient (pglmm_sparse_LL_grad()),
    # on the scale of the variances (relative to the residual variance)
    # multiplied by the scale factors of their terms (as method = "Laplace"),
    # with a lower bound of zero: the likelihood is a smooth function of the
    # variances, with a derivative at zero that tells whether a variance should
    # be larger. The derivative of a variance at (nearly) zero is computed by
    # finite differences (d/dv = d/dtheta / (2 theta) is not defined there).
    var.init <- if (is.null(s2.init)) rep(1, n.terms) else pglmm_s2_init(s2.init, n.terms, resid = TRUE) * scale.factors
    cache <- new.env(parent = emptyenv())
    fn <- function(v) {
      theta <- sqrt(pmax(v, 0) / scale.factors)
      cache$ev <- NULL # (frees the previous factorization before the next one)
      evaluation <- tryCatch(pglmm_sparse_eval(theta, setup), error = function(e) NULL)
      cache$v <- v
      cache$theta <- theta
      cache$ev <- evaluation
      LL <- pglmm_sparse_LL_value(evaluation, setup, REML)
      if (verbose) show(c(LL, theta))
      LL
    }
    gradient <- function(v) {
      if (!identical(cache$v, v)) fn(v)
      if (is.null(cache$ev)) return(rep(NA_real_, n.terms))
      grad <- pglmm_sparse_LL_grad(cache$theta, setup, cache$ev, REML) / (2 * cache$theta * scale.factors)
      grad[!is.finite(grad)] <- NA
      grad
    }
    information <- function(v) {
      if (!identical(cache$v, v)) fn(v)
      if (is.null(cache$ev)) return(NULL)
      pglmm_sparse_LL_info(cache$theta, setup, cache$ev, REML) * tcrossprod(1 / (2 * cache$theta * scale.factors))
    }
    ctrl <- list(rel.tol = reltol, eval.max = maxit, iter.max = maxit)
    lower <- rep(pglmm_var_lb, n.terms)
    run <- function(x, iter.max = maxit) {
      pglmm_grad_optim(fn, gradient, pmax(x, lower), lower, modifyList(ctrl, list(iter.max = iter.max)),
                       info = information)
    }
    corner.fit <- pglmm_optim_corners(run, var.init, pairs)
    n.eval <- corner.fit$evaluations[["function"]]
    theta <- sqrt(pglmm_var_snap(corner.fit$par) / scale.factors)
    LL <- pglmm_sparse_LL(theta, setup, REML)
    convcode <- corner.fit$convergence
    conv.msg <- if (convcode != 0) paste0("nlminb: ", corner.fit$message)
  } else {
    theta0 <- if (is.null(s2.init)) rep(1, n.terms) else sqrt(pglmm_s2_init(s2.init, n.terms, resid = TRUE))
    # Derivative-free optimizers from nloptr: Subplex, Nelder-Mead and BOBYQA.
    # The likelihood depends on theta^2 only, so there are no bounds and
    # abs(theta) is used (with a lower bound of zero, Nelder-Mead often stops at
    # theta = 0); BOBYQA keeps the bound of zero, as in lme4. Derivative-free
    # optimizers can stop too early on a flat likelihood surface, so the
    # optimizer is restarted from the solution until there is no improvement.
    # In a comparison with 72 simulated data sets (nested and non-nested
    # terms, small to large), Subplex with a tolerance of 1e-8 and restarts
    # reached the best likelihood found by any method (to 1e-4) in all of them;
    # Nelder-Mead and BOBYQA did not in about half of them (shortfalls up to
    # 0.2 log-likelihood units).
    nlopt_algor <- switch(optimizer,
      "bobyqa" = "NLOPT_LN_BOBYQA", "nelder-mead-nlopt" = , "Nelder-Mead" = "NLOPT_LN_NELDERMEAD",
      "NLOPT_LN_SBPLX"
    )
    lower.bound <- if (nlopt_algor == "NLOPT_LN_BOBYQA") rep(0, n.terms)
    opts <- list(algorithm = nlopt_algor, ftol_rel = reltol, ftol_abs = reltol,
                 xtol_rel = 1e-6, maxeval = maxit)
    n.eval <- 0
    corner.fit <- NULL
    for (i.start in 1:10) {
      nlopt.fit <- nloptr::nloptr(
        x0 = if (is.null(corner.fit)) theta0 else corner.fit$solution, eval_f = pglmm_sparse_LL, lb = lower.bound,
        opts = opts, setup = setup, REML = REML, verbose = verbose
      )
      n.eval <- n.eval + nlopt.fit$iterations
      done <- !is.null(corner.fit) && corner.fit$objective - nlopt.fit$objective < 1e-7 * (abs(corner.fit$objective) + 1)
      if (is.null(corner.fit) || nlopt.fit$objective < corner.fit$objective) corner.fit <- nlopt.fit
      if (done) break
    }
    theta <- abs(corner.fit$solution)
    LL <- corner.fit$objective
    convcode <- corner.fit$status
    conv.msg <- if (convcode >= 5 || convcode < 0) paste0(optimizer, ", nloptr status = ", convcode)
    # (convcode 0 for success with all optimizers: nloptr's 1-4)
    if (convcode >= 1 && convcode <= 4) convcode <- 0
  }
  list(theta = theta, LL = LL, convcode = convcode, conv.msg = conv.msg, n.eval = n.eval)
}

# The value of sparse = NULL (the default of pglmm()): TRUE when the sparse
# code supports the model, i.e. with random terms in the formula or
# random.effects (pglmm_fit() uses the dense code if a covariance matrix of the
# observations in random.effects is singular), also with bayes = TRUE and
# repulsion = TRUE (see phylo_repulsion_kirchhoff()); FALSE otherwise, and for
# nested terms of slopes (x|sp__@site) with bayes = TRUE, which only the dense
# code fits
pglmm_sparse_default <- function(formula, random.effects, bayes = FALSE) {
  if (!is.null(random.effects)) return(TRUE)
  bars <- reformulas::findbars(formula)
  # nested terms of slopes (x|sp__@site) need the dense code
  nested.slope <- vapply(bars, function(b) {
    lhs <- gsub(" ", "", deparse1(b[[2]]))
    grepl("@", deparse1(b[[3]]), fixed = TRUE) && !lhs %in% c("1", "0+1", "1+0")
  }, TRUE)
  length(bars) > 0 && !(bayes && any(nested.slope))
}

# Stop for the methods that are not available yet for the sparse path
pglmm_sparse_stop <- function(object, what) {
  if (!is.null(object$sparse)) {
    phyr_abort(what, " is not available yet for models fitted with sparse = TRUE or method = \"Laplace\".")
  }
  invisible(NULL)
}

# The inverse V^-1 of the marginal covariance matrix of a model fitted with
# sparse = TRUE or method = "Laplace", from the Woodbury identity: with
# V = D + Z Theta Q^-1 Theta Z' (gaussian models: V = s2resid (I + Z Theta
# Q^-1 Theta Z'), Theta relative to the residual standard deviation; binomial
# and poisson models: D = diag(1 / wt), wt = w / (1 + s2_obs w), with the
# working weights w of PQL or the observed information at the mode for the
# Laplace approximation, and the variance s2_obs of 1|obs, if any),
#   V^-1 = c (Dw - Dw Z Theta M^-1 Theta Z' Dw),
# with the matrix M = Q + Theta Z' Dw Z Theta of the fit (c = 1 / s2resid and
# Dw = I for gaussian models; c = 1 and Dw = diag(wt) otherwise). Returns the
# pieces of pglmm_sparse_iV_mult() and pglmm_sparse_iV_diag().
# (setup: that of all the nodes of the terms, or of the reduced terms, which
# have the same V, see pglmm_likelihood_setup())
pglmm_sparse_iV_pieces <- function(object, setup = pglmm_likelihood_setup(object)) {
  sp <- object$sparse
  if (!is.null(object$samp_var)) {
    # known sampling variances: D = diag(v + s2_e), Theta absolute
    evaluation <- pglmm_sv_weval(object)
    list(pre = setup, L = evaluation$L, thc = evaluation$th[setup$term.of.col], dw = evaluation$wt, c = 1)
  } else if (object$family == "gaussian") {
    evaluation <- pglmm_sparse_eval(sp$theta, setup)
    w.prior <- if (is.null(setup$prior.w)) rep(1, nrow(object$X)) else setup$prior.w
    list(pre = setup, L = evaluation$L, thc = sp$theta[setup$term.of.col], dw = w.prior,
         c = 1 / as.numeric(object$s2resid))
  } else {
    evaluation <- pglmm_sparse_weval(object$ss, setup, sp$w, object$X, sp$has.obs, full = TRUE)
    list(pre = setup, L = evaluation$L, thc = evaluation$th[setup$term.of.col], dw = evaluation$wt, c = 1)
  }
}

# V^-1 R (pieces parsed.cov of pglmm_sparse_iV_pieces())
pglmm_sparse_iV_mult <- function(parsed.cov, R) {
  DR <- parsed.cov$dw * as.matrix(R)
  S <- pglmm_sparse_solve(parsed.cov$L, parsed.cov$pre, parsed.cov$thc * as.matrix(Matrix::crossprod(parsed.cov$pre$Z, DR)))
  parsed.cov$c * (DR - parsed.cov$dw * as.matrix(parsed.cov$pre$Z %*% (parsed.cov$thc * S)))
}

# diag(V^-1) = c (dw - dw^2 diag(Z Theta M^-1 Theta Z'))
pglmm_sparse_iV_diag <- function(parsed.cov) {
  parsed.cov$c * (parsed.cov$dw - parsed.cov$dw^2 * pglmm_sparse_diag_ZMiZ(parsed.cov$pre, parsed.cov$L, parsed.cov$thc))
}

# diag(Z Theta M^-1 Theta Z'): for each row of Z, the sum over the pairs of
# its nonzero columns (j, k) of Z_ij thc_j (M^-1)_jk thc_k Z_ik, with the
# entries of M^-1 from the selected inverse (the pairs are on the pattern of
# Z'Z, and thus of the factor of M)
pglmm_sparse_diag_ZMiZ <- function(setup, L, thc) {
  Zt.csc <- as(Matrix::t(setup$Z), "CsparseMatrix") # column i: row i of Z
  Zt.csc@x <- Zt.csc@x * thc[Zt.csc@i + 1L]
  pglmm_sparse_quad_rows(Zt.csc, L)
}

# diag(E M^-1 E') for the rows of a sparse matrix E, given as its transpose Et
# (a CsparseMatrix with q rows, column i: row i of E), whose pairs of nonzero
# columns in each row are on the pattern of M: from the entries of M^-1 of the
# selected inverse (factorization L of M)
pglmm_sparse_quad_rows <- function(Et, L) {
  n <- ncol(Et)
  n.per.row <- diff(Et@p)
  row <- rep.int(seq_len(n), n.per.row)
  col <- Et@i # 0-based
  x <- Et@x
  if (!length(x)) return(numeric(n))
  nn <- length(x)
  a <- b <- vector("list", max(n.per.row))
  for (k in seq_len(max(n.per.row)) - 1L) { # pairs of the nonzeros k apart in the same row
    t1 <- seq_len(nn - k)
    t1 <- t1[row[t1] == row[t1 + k]]
    a[[k + 1L]] <- t1
    b[[k + 1L]] <- t1 + k
  }
  mult <- rep(c(1, rep(2, length(a) - 1L)), lengths(a))
  a <- unlist(a)
  b <- unlist(b)
  z <- pglmm_sparse_inv_at(L, col[a], col[b])
  pglmm_sum_by(mult * x[a] * x[b] * z, row[a], n)
}

# Conditional modes of the random effects of a model fitted with sparse = TRUE,
# in the same format (and order of terms) as pglmm_cond_modes(). With
# nodes = TRUE, the estimates of the internal nodes of the phylogeny are
# included for non-nested phylogenetic terms. For nested terms, the estimates
# are those of the combinations of levels in the data.
# var(u | y) = s2resid * Theta M^-1 Theta (gaussian models; for binomial and
# poisson models, Theta M^-1 Theta, with M for the final working weights).
# The observation-level term 1|obs of binomial and poisson models has the
# estimates s2_obs V^-1 H, with var = s2_obs - s2_obs^2 diag(V^-1).
pglmm_cond_modes_sparse <- function(object, condVar = FALSE, nodes = FALSE) {
  sp <- object$sparse
  reduced <- if (condVar && !is.null(sp$pre$parts)) pglmm_field_restore_reduced(object, start = "fit")
  if (!is.null(reduced)) {
    # the standard errors with the reduced terms of the fit, which have all the
    # levels and combinations reported (the setup of the whole terms can be
    # much larger)
    out <- pglmm_cond_modes_sparse(object, nodes = nodes)
    object$sparse$pre <- reduced$setup
    object$sparse$terms <- pglmm_sparse_keep_terms(reduced$terms)
    object$sparse$u <- numeric(reduced$setup$q)
    with.se <- pglmm_cond_modes_sparse(object, condVar = TRUE, nodes = nodes)
    for (k in setdiff(names(out), "1|obs")) out[[k]]$se <- with.se[[k]]$se
    if ("1|obs" %in% names(out)) out[["1|obs"]] <- with.se[["1|obs"]]
    return(out)
  }
  setup <- if (condVar) pglmm_fit_setup(object) else sp$pre
  glmm <- object$family != "gaussian"
  has.sv <- !is.null(object$samp_var)
  evaluation <- NULL
  if (condVar) {
    evaluation <- if (has.sv) {
      pglmm_sv_weval(object)
    } else if (glmm) {
      pglmm_sparse_weval(object$ss, setup, sp$w, object$X, sp$has.obs, full = TRUE)
    } else {
      pglmm_sparse_eval(sp$theta, setup)
    }
  }
  # columns of each term in u, and the ones to report
  offset <- match(seq_along(sp$terms), setup$term.of.col) - 1L
  pick <- lapply(seq_along(sp$terms), function(k) {
    z <- sp$terms[[k]]
    n.cols.k <- sum(setup$term.of.col == k)
    if (isTRUE(z$nested)) {
      z$pick
    } else if (!is.null(z$A.levels)) {
      integer(0) # (spatial fields: their sites, from the nodes, see pglmm_field_cond_modes())
    } else if (z$phy) {
      c(z$level.order, if (nodes) setdiff(seq_len(n.cols.k), z$level.order))
    } else {
      seq_len(n.cols.k)
    }
  })
  se <- NULL
  q.aux <- if (is.null(setup$qa)) setup$q else setup$qa
  # x' M^-1 x for the columns x of E (q.aux rows): with M = P'LDL'P (D = I for an
  # LL' factorization; M is the top block of K with auxiliary variables),
  # x' M^-1 x = v' D^-1 v with v = L^-1 P x
  quad_Mi <- function(E) {
    if (inherits(evaluation$L, "pglmm_dense_factor")) return(pglmm_dense_quad(evaluation$L, E))
    W <- Matrix::solve(evaluation$L, Matrix::solve(evaluation$L, E, system = "P"), system = "L")
    Matrix::colSums(W * Matrix::solve(evaluation$L, W, system = "D"))
  }
  # selected inverse of M; the solves of quad_Mi() for models fitted with
  # earlier versions (without the pattern of A)
  selinv <- condVar && !is.null(setup$ia)
  if (condVar) {
    # diagonal of M^-1 for these columns (in chunks of columns to limit memory
    # without the selected inverse)
    need <- sort(unique(unlist(Map(`+`, offset, pick))))
    diag.Minv <- numeric(setup$q)
    if (selinv) {
      diag.Minv[need] <- pglmm_sparse_inv_at(evaluation$L, need - 1L, need - 1L)
    } else {
      for (idx in split(need, ceiling(seq_along(need) / 500))) {
        diag.Minv[idx] <- quad_Mi(Matrix::sparseMatrix(i = idx, j = seq_along(idx), x = 1,
                                                 dims = c(q.aux, length(idx))))
      }
    }
    s2 <- if (glmm) 1 else pglmm_gaussian_scale(object)
    se <- sp$theta[setup$term.of.col] * sqrt(s2 * pmax(diag.Minv, 0))
  }
  out <- lapply(seq_along(sp$terms), function(k) {
    z <- sp$terms[[k]]
    if (!is.null(z$A.levels)) return(pglmm_field_cond_modes(z, sp, setup, offset[k], evaluation, condVar, object))
    if (isTRUE(z$nested)) {
      d <- z$labels
    } else {
      d <- data.frame(z$labels[pick[[k]]], stringsAsFactors = FALSE)
      names(d) <- z$group
    }
    cols <- offset[k] + pick[[k]]
    d$estimate <- sp$u[cols]
    if (condVar) d$se <- se[cols]
    d
  })
  names(out) <- names(sp$terms)
  # in the order of the terms in the formula
  if (!is.null(sp$formula.order)) out <- out[sp$formula.order]
  if (isTRUE(sp$has.obs)) {
    obs <- rownames(object$X)
    if (is.null(obs)) obs <- seq_len(nrow(object$X))
    d <- data.frame(obs = obs, stringsAsFactors = FALSE)
    d$estimate <- sp$u.obs
    if (condVar) {
      # diag(V^-1) = wt - wt^2 diag(Z Theta M^-1 Theta Z'): for each row, the
      # sum over the pairs of its columns, from the entries of M^-1 on the
      # pattern of Z'Z (wmap gives the products of the values of Z of these
      # pairs), or solves in chunks of rows
      s2.obs <- object$ss[[length(object$ss)]]^2
      if (selinv) {
        A.entries <- setup$ia
        th <- sp$theta
        z <- pglmm_sparse_inv_ia(evaluation$L, setup)
        dZ <- as.vector(Matrix::crossprod(setup$wmap.ia, setup$amult * z * th[setup$ti[A.entries]] * th[setup$tj[A.entries]]))
      } else {
        Et <- Matrix::t(setup$Z) * sp$theta[setup$term.of.col]
        if (q.aux > setup$q) Et <- rbind(Et, Matrix::Matrix(0, q.aux - setup$q, ncol(Et), sparse = TRUE))
        n <- ncol(Et)
        dZ <- numeric(n)
        for (idx in split(seq_len(n), ceiling(seq_len(n) / 500))) {
          dZ[idx] <- quad_Mi(Et[, idx, drop = FALSE])
        }
      }
      dV <- evaluation$wt - evaluation$wt^2 * dZ
      d$se <- sqrt(pmax(s2.obs - s2.obs^2 * dV, 0))
    }
    out[["1|obs"]] <- d
  }
  out
}


# ---- steps shared by the engines of the sparse code ----
# (pglmm_engine_sparse_gaussian(), pglmm_engine_sparse_sv(),
# pglmm_engine_sparse_pql() and pglmm_engine_laplace())

# The data of the gaussian models: the rows with values of all the variables
# (response, fixed effects, random terms), the model matrix X, the response
# Y0, the offset (NULL if none), and the response the model is fitted to,
# Y = Y0 - offset; parsed.re: the parsed random terms
pglmm_gaussian_data <- function(formula, data, re.parsed, phylo_only) {
  formula.nobars <- pglmm_nobars(formula)
  parsed.re <- if (is.null(re.parsed)) pglmm_parse_re(formula, data, phylo_only = phylo_only) else re.parsed
  data <- data[pglmm_complete_rows(formula, data, parsed.re$vars), , drop = FALSE]
  mframe <- model.frame(formula.nobars, data = data, na.action = NULL)
  X <- model.matrix(attr(mframe, "terms"), data = mframe)
  Y0 <- as.numeric(model.response(mframe))
  offset <- model.offset(mframe)
  if (!is.null(offset)) offset <- as.numeric(offset)
  list(formula.nobars = formula.nobars, data = data, re = parsed.re, X = X, Y0 = Y0, offset = offset,
       Y = if (is.null(offset)) Y0 else Y0 - offset)
}

# The random terms: those of pglmm_sparse_terms() for the terms of the
# formula, or those of random.effects lists (re.terms, from
# pglmm_sparse_terms_re()); with nested, whether each term is nested
pglmm_sparse_model_terms <- function(formula, data, cov_ranef, standardize_cov, repulsion,
                                     phylo_only, re.terms, re.parsed, lazy = FALSE) {
  model.terms <- if (is.null(re.terms)) {
    pglmm_sparse_terms(formula, data, cov_ranef, standardize_cov, repulsion, phylo_only,
                       re.parsed = re.parsed, lazy = lazy)
  } else {
    re.terms
  }
  model.terms$nested <- vapply(model.terms$terms, function(z) z$nested, TRUE)
  model.terms
}

# random.effects of the results: the same structure as those of the default
# code, in the order of the formula (pglmm_sparse_random_effects()), with 1|obs;
# NULL for random.effects lists, which pglmm_fit() stores as given
pglmm_sparse_re_store <- function(terms, data, model.terms, re.terms, has.obs = FALSE) {
  random.effects <- if (is.null(re.terms)) pglmm_sparse_random_effects(terms, data)[model.terms$formula.order]
  if (has.obs) random.effects[["1|obs"]] <- list(Matrix::Diagonal(nrow(data)))
  random.effects
}

# The scale factors of the variances (the mean diagonal of the covariance
# matrices), in the order of the formula, with 1 for 1|obs
pglmm_sparse_scale_factors <- function(terms, model.terms, has.obs = FALSE) {
  c(vapply(terms, function(z) z$mean.diag, 1)[model.terms$formula.order], if (has.obs) c("1|obs" = 1))
}

# What the methods need of each term (its name, grouping variables,
# phylogeny, levels, ...), without its matrices
pglmm_sparse_keep_terms <- function(terms) {
  lapply(terms, function(z) {
    z[intersect(c("name", "group", "phy", "nested", "labels", "n.levels", "level.order", "pick", "A.levels",
                  "col.labels"), names(z))]
  })
}

# The pairs (i <= j, 0-based columns) of the nonzeros of each row of Z, with
# their row and the product of their values: the entries of the upper
# triangle of Z' W Z = sum over the rows of w times these products (each
# unordered pair once)
pglmm_sparse_row_pairs <- function(Z) {
  Zt <- Matrix::t(as(as(Z, "generalMatrix"), "CsparseMatrix")) # (columns: the rows of Z)
  n.per.row <- diff(Zt@p)
  row <- rep.int(seq_along(n.per.row), n.per.row)
  col <- Zt@i
  x <- Zt@x
  nn <- length(x)
  pairs <- lapply(seq_len(max(c(0L, n.per.row))) - 1L, function(k) { # nonzeros k apart in the same row
    first <- seq_len(nn - k)
    first <- first[row[first] == row[first + k]]
    list(a = first, b = first + k)
  })
  a <- unlist(lapply(pairs, `[[`, "a"))
  b <- unlist(lapply(pairs, `[[`, "b"))
  list(i = pmin(col[a], col[b]), j = pmax(col[a], col[b]), row = row[a], x = x[a] * x[b])
}

# Dense factorizations ----
#
# When the Cholesky factor of M is nearly dense (e.g. with species crossed
# with sites: every species at every site couples all their columns), dense
# factorizations (LAPACK, with the BLAS of R) are much faster than CHOLMOD's
# supernodal ones, and the full inverse than the selected one (crossed model
# of 200 species and 1000 sites, 1598 columns: 0.012 vs 0.17 s for the
# factorization, 0.035 vs 0.35 s with the inverse). pglmm_sparse_setup() then
# sets dense = TRUE and keeps the positions of the values of M in a dense
# matrix (dense.idx) instead of the symbolic factorization; the factorization
# (pglmm_sparse_factor()) is an object of class "pglmm_dense_factor", which
# pglmm_sparse_solve(), pglmm_sparse_inv_at() and pglmm_factor_logdet() take.
# Not for models with auxiliary variables (LDL' factorizations of indefinite
# matrices).

# The elapsed time of f(), without the garbage collection that system.time()
# runs first (it took most of the time of the fits of small models: 0.05 s,
# more with many packages loaded); the shortest of two for short times, in
# which a garbage collection can happen
pglmm_time_of <- function(f) {
  elapsed <- system.time(f(), gcFirst = FALSE)[["elapsed"]]
  if (elapsed >= 0.005 && elapsed < 0.1) elapsed <- min(elapsed, system.time(f(), gcFirst = FALSE)[["elapsed"]])
  elapsed
}

# setup of pglmm_sparse_setup() with dense factorizations (dense = TRUE, the
# positions dense.idx of the values of M in a dense matrix, no symbolic
# factorization) when they are faster. The time of CHOLMOD's factorization and
# selected inverse depends on the structure of the factor as well as on its
# number of operations (in our benchmarks of species crossed with sites, at
# the same number of operations relative to a dense factorization, the times
# differed 100-fold with the sizes of the supernodes), so both are timed once
# (the factorization and the entries of M^-1 of one evaluation), for the
# candidates: matrices of at most getOption("phyr.dense.max", 4000) columns
# (three dense matrices of 128 MB) whose factor needs at least 4.5% of the
# operations of a dense one (dense ones were never faster below 5.4% in
# those benchmarks, and timing them costs about two evaluations), and whose sparse evaluation takes at least 5 ms.
# Dense ones are used when they take less than 80% of the time (in those
# benchmarks: crossed models with every species at every site, e.g. 3.5 times
# faster with 100 species and 500 sites, 6.8 times with 200 and 1000; never
# with 10% or 30% of the species at each site). options(phyr.dense = TRUE)
# uses them for every candidate of at most phyr.dense.max columns,
# phyr.dense = FALSE never. Not for models with auxiliary variables (LDL'
# factorizations of indefinite matrices).
pglmm_dense_choose <- function(setup) {
  setup$dense <- FALSE
  choice <- getOption("phyr.dense", NA)
  L <- setup$L
  q <- setup$qa
  if (isFALSE(choice) || isTRUE(setup$ldl) || q < 2 || q > getOption("phyr.dense.max", 4000) ||
      !methods::is(L, "dCHMsuper")) {
    return(setup)
  }
  use <- isTRUE(choice)
  if (!use) {
    n.cols <- diff(L@super)
    n.rows <- diff(L@pi)
    ops <- sum(vapply(seq_along(n.cols), function(k) sum((n.rows[k] - seq_len(n.cols[k]) + 1)^2), 1))
    if (ops < 0.045 * q^3 / 3) return(setup)
    M <- setup$M
    time.sparse <- pglmm_time_of(function() pglmm_sparse_inv_ia(Matrix::update(L, M), setup))
    if (time.sparse < 0.005) return(setup)
    dense.idx <- pglmm_dense_index(M)
    time.dense <- pglmm_time_of(function() pglmm_dense_inverse(pglmm_dense_factor(list(dense.idx = dense.idx), M)))
    use <- time.dense < 0.8 * time.sparse
  }
  if (use) {
    setup$dense <- TRUE
    setup$dense.idx <- pglmm_dense_index(setup$M)
    setup$L <- NULL
    setup$inv.pos <- NULL
  }
  setup
}

# Positions of the values of M (upper triangle) in a dense q x q matrix
pglmm_dense_index <- function(M) {
  q <- nrow(M)
  j <- rep.int(seq_len(q), diff(M@p))
  i <- M@i + 1L
  # (the upper triangle, which chol() reads)
  as.numeric(pmin(i, j)) + (as.numeric(pmax(i, j)) - 1) * q
}

# The dense factorization M = R'R (an error when M is not positive definite),
# with an environment for its inverse (computed once, pglmm_dense_inverse())
pglmm_dense_factor <- function(setup, M) {
  q <- nrow(M)
  D <- matrix(0, q, q)
  D[setup$dense.idx] <- M@x
  structure(list(R = chol(D), cache = new.env(parent = emptyenv())), class = "pglmm_dense_factor")
}

pglmm_dense_inverse <- function(L) {
  if (is.null(L$cache$inv)) L$cache$inv <- chol2inv(L$R)
  L$cache$inv
}

# Entries (i, j) (0-based) of M^-1
pglmm_dense_inv_at <- function(L, i, j) {
  pglmm_dense_inverse(L)[as.numeric(i) + 1 + as.numeric(j) * nrow(L$R)]
}

# M^-1 B
pglmm_dense_solve <- function(L, B) {
  backsolve(L$R, backsolve(L$R, as.matrix(B), transpose = TRUE))
}

# x' M^-1 x for the columns x of E
pglmm_dense_quad <- function(L, E) {
  colSums(backsolve(L$R, as.matrix(E), transpose = TRUE)^2)
}

# log|M| from a factorization of M: CHOLMOD (LL') or dense
pglmm_factor_logdet <- function(L) {
  if (inherits(L, "pglmm_dense_factor")) return(2 * sum(log(diag(L$R))))
  as.numeric(Matrix::determinant(L, sqrt = FALSE)$modulus)
}
