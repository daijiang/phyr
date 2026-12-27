# Precision matrices of phylogenies and covariance matrices (sparse code) ----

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
      S <- Matrix::solve(L.internal, E, system = "A") # (sparse, as E)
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
