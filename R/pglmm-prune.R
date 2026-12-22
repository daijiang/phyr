# Nested terms of a phylogeny and an independent variable, e.g. sp__@site, in
# data without all the combinations (e.g. the species present at each site) ---
#
# The term has the values of all nodes of the phylogeny at each site
# (precision matrix I x Q). At a site, the data depend only on the species
# observed there, whose values have the same distribution with the phylogeny
# pruned to them: without the nodes that have no observed descendants, and
# with the nodes that are not the most recent common ancestor of observed
# species replaced by one longer branch. The likelihood is the same, with (at
# most) twice as many random effects as observed combinations, instead of
# twice the number of species times that of sites. The variances and fixed
# effects are estimated with the pruned terms; the random effects of the other
# nodes are then their conditional means (pglmm_field_expand()), so that the
# fitted model is that of the whole phylogeny.

# The function that prunes a term of pglmm_sparse_term_nested(): tree (parent
# and edge.len of phylo_precision()), the node and the level of the other
# variable (of n.other) of each observation, and whether the nodes vary the
# fastest in the columns of the term. It returns Z, Q and logdetQ of the pruned
# term, and expand(), which gives the random effects of the term from its own.
pglmm_prune_term <- function(tree, node, other, n.other, node.first) {
  force(list(tree, node, other, n.other, node.first))
  function() {
    n.nodes <- length(tree$parent)
    parent <- as.integer(tree$parent)
    # the parents before their children
    level <- integer(n.nodes)
    up <- parent
    while (any(up > 0)) {
      level <- level + (up > 0)
      up[up > 0] <- parent[up[up > 0]]
    }
    node.order <- order(level)
    n.cells <- as.numeric(n.nodes) * n.other
    observed <- which(!duplicated((as.numeric(other) - 1) * n.nodes + node))
    pruned <- prune_tree_cpp(parent, tree$edge.len, node.order, as.integer(node)[observed], as.integer(other)[observed],
                             n.other)
    n.kept <- length(pruned$node)
    # (little to gain)
    if (n.kept > 0.9 * n.cells) return(NULL)
    col <- match((as.numeric(other) - 1) * n.nodes + node, (as.numeric(pruned$site) - 1) * n.nodes + pruned$node)
    inv.len <- 1 / pruned$len
    inner <- which(pruned$ancestor > 0)
    ancestor <- pruned$ancestor[inner]
    list(
      Z = Matrix::sparseMatrix(i = seq_along(node), j = col, x = 1, dims = c(length(node), n.kept)),
      # (repeated entries are summed)
      Q = Matrix::sparseMatrix(i = c(seq_len(n.kept), ancestor, pmin(ancestor, inner)),
                               j = c(seq_len(n.kept), ancestor, pmax(ancestor, inner)),
                               x = c(inv.len, inv.len[inner], -inv.len[inner]), dims = c(n.kept, n.kept), symmetric = TRUE),
      logdetQ = -sum(log(pruned$len)),
      expand = function(u) {
        U <- unprune_tree_cpp(parent, tree$edge.len, node.order, pruned$node, pruned$site, u, n.other)
        as.vector(if (node.first) U else t(U))
      }
    )
  }
}

# terms with their nested terms pruned; NULL if none is (no such terms, data
# with nearly all combinations, or small models)
pglmm_prune_terms <- function(terms) {
  pruned <- FALSE
  for (k in seq_along(terms)) {
    if (is.null(terms[[k]]$prune) || ncol(terms[[k]]$Z) < 1000) next
    parts <- terms[[k]]$prune()
    if (is.null(parts)) next
    terms[[k]][names(parts)] <- parts
    pruned <- TRUE
  }
  if (pruned) terms
}
