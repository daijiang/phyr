# Random terms of the sparse code: Z and precision matrix of each term ----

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
  term.list <- lapply(re.terms, function(re.term) {
    if (re.term$nested) pglmm_sparse_term_nested(ctx, re.term)
    else if (re.term$phylo_only) pglmm_sparse_term_phylo_only(ctx, re.term)
    else pglmm_sparse_term_simple(ctx, re.term)
  })
  names(term.list) <- vapply(term.list, function(z) z$name, "")
  # (the correlated intercepts and slopes)
  term.list <- pglmm_cor_join(term.list, re.parsed$cor.pairs)
  # non-nested terms first, as the parameters (ss) of the default code
  ord <- order(vapply(term.list, function(z) z$nested, TRUE))
  list(terms = term.list[ord], formula.order = order(ord),
       cov_ranef_updated = lapply(ctx$trees, function(z) z$tree))
}

# The group variable group.name of the data as a factor, with the levels in the
# order of appearance (ctx: see pglmm_sparse_terms())
pglmm_sparse_group <- function(ctx, group.name) {
  dat <- ctx$data
  if (group.name %nin% names(dat)) phyr_abort("Group variable ", group.name, " is not in the data.")
  factor(dat[[group.name]], levels = unique(as.character(dat[[group.name]])))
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
    level.labels <- data.frame(group.factor)
    names(level.labels) <- group.name
    parsed.cov <- parse_conv_ranef(stats::setNames(list(tree), group.name), level.labels, standardize = ctx$standardize_cov)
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
    identity.mat <- Matrix::Diagonal(nlevels(group.factor))
    return(list(A = identity.mat, H = identity.mat, logdetF = 0, col = as.integer(group.factor), var = rep(1, ctx$n),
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
pglmm_sparse_term_nested <- function(ctx, re.term) {
  dat <- ctx$data
  n <- ctx$n
  lhs <- re.term$lhs
  group.name <- re.term$group
  phy <- re.term$phy
  if (lhs != "1") {
    phyr_abort("Nested random terms of slopes (e.g. x|sp__@site) are only available with bayes = TRUE ",
               "(and sparse = FALSE, the default for these terms).")
  }
  get_H <- function(v) if (is.function(v$H)) v$H() else v$H
  repul <- re.term$repulsion
  term1 <- pglmm_sparse_nested_var(ctx, group.name[1], phy[1], repul[1])
  term2 <- pglmm_sparse_nested_var(ctx, group.name[2], phy[2], repul[2])
  if (!is.null(term1$field) || !is.null(term2$field)) {
    if (any(repul)) pglmm_field_stop_term(group.name[!is.null(term1$field) + 1L], "repulsion")
    return(pglmm_field_term_nested(ctx, re.term, term1, term2))
  }
  n.levels1 <- nrow(term1$A)
  n.levels2 <- nrow(term2$A)
  # column of each observation: the pair (term2, term1), as in kronecker(F2, F1)
  col.index <- (as.numeric(term2$col) - 1) * n.levels1 + term1$col
  first <- !duplicated(col.index) # combinations in the data, in the order of appearance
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
    col.index <- match(col.index, col.index[first])
    Q <- Matrix::Diagonal(sum(first))
    logdetQ <- 0
  }
  level.labels <- data.frame(as.character(dat[[group.name[1]]])[first], as.character(dat[[group.name[2]]])[first],
                             stringsAsFactors = FALSE)
  names(level.labels) <- group.name
  term <- list(
    name = re.term$name, group = group.name, lhs = lhs, phy = phy, nested = TRUE,
    repulsion = repul,
    Z = Matrix::sparseMatrix(i = seq_len(n), j = col.index, x = 1, dims = c(n, if (is.null(Q)) n.levels1 * n.levels2 else nrow(Q))),
    Q = Q, kron.factors = kron.factors, logdetQ = logdetQ, aux = aux.vars,
    # the estimates are reported for the combinations in the data
    labels = level.labels, pick = col.index[first], mean.diag = mean(term1$var * term2$var)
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
      D.mat <- row_kronecker(flow1$D, flow2$D)
      term$flow <- list(
        D = D.mat, C = as.vector(outer(flow1$C, flow2$C)),
        labels = stats::setNames(expand.grid(flow1$labels, flow2$labels, stringsAsFactors = FALSE), group.name),
        len.scale = flow1$len.scale * flow2$len.scale,
        Dlev = D.mat[first, , drop = FALSE] # rows of the combinations reported (labels)
      )
    }
  }
  term
}

# A phylogenetic term without its non-phylogenetic partner (pglmm_compare()),
# reported as the default code does: a term with one value per observation
# (s2n), with the estimates of the species in the data
pglmm_sparse_term_phylo_only <- function(ctx, re.term) {
  n <- ctx$n
  lhs <- re.term$lhs
  group.name <- re.term$group
  if (lhs != "1") phyr_abort("Only intercepts of phylogenetic terms, e.g. (1 | sp__), are allowed here.")
  group.factor <- pglmm_sparse_group(ctx, group.name)
  tree.info <- pglmm_sparse_tree(ctx, group.name, group.factor)
  if (isTRUE(tree.info$is.field)) pglmm_field_stop_term(group.name, "pglmm_compare()")
  col.index <- match(as.character(group.factor), tree.info$tip.label)
  first <- !duplicated(col.index)
  level.labels <- data.frame(as.character(group.factor)[first], stringsAsFactors = FALSE)
  names(level.labels) <- group.name
  term <- list(
    name = re.term$name, group = group.name, lhs = lhs, phy = TRUE, nested = TRUE,
    repulsion = FALSE,
    Z = Matrix::sparseMatrix(i = seq_len(n), j = col.index, x = 1, dims = c(n, nrow(tree.info$Q))),
    Q = tree.info$Q, logdetQ = tree.info$logdetQ, aux = list(),
    labels = level.labels, pick = col.index[first], mean.diag = mean(tree.info$tip.var[col.index])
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
pglmm_sparse_term_simple <- function(ctx, re.term) {
  n <- ctx$n
  lhs <- re.term$lhs
  group.name <- re.term$group
  group.factor <- pglmm_sparse_group(ctx, group.name)
  covariate <- if (lhs == "1") rep(1, n) else as.numeric(ctx$data[[lhs]])
  if (!re.term$phy) {
    return(list(
      name = re.term$name, group = group.name, lhs = lhs, phy = FALSE, nested = FALSE,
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
      name = re.term$name, group = group.name, lhs = lhs, phy = TRUE, nested = FALSE,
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
    name = re.term$name, group = group.name, lhs = lhs, phy = TRUE, nested = FALSE,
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
