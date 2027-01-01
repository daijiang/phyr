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
    col.index <- match((as.numeric(other) - 1) * n.nodes + node, (as.numeric(pruned$site) - 1) * n.nodes + pruned$node)
    inv.len <- 1 / pruned$len
    inner <- which(pruned$ancestor > 0)
    ancestor <- pruned$ancestor[inner]
    list(
      Z = Matrix::sparseMatrix(i = seq_along(node), j = col.index, x = 1, dims = c(length(node), n.kept)),
      # (repeated entries are summed)
      Q = Matrix::sparseMatrix(i = c(seq_len(n.kept), ancestor, pmin(ancestor, inner)),
                               j = c(seq_len(n.kept), ancestor, pmax(ancestor, inner)),
                               x = c(inv.len, inv.len[inner], -inv.len[inner]), dims = c(n.kept, n.kept), symmetric = TRUE),
      logdetQ = -sum(log(pruned$len)),
      # (the columns of the combinations in the data, in their order)
      pick = col.index[!duplicated((as.numeric(other) - 1) * n.nodes + node)],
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

# Nested terms with a mesh, e.g. sp__@site__ ----------------------------------
#
# With the field reduced to the r values w of pglmm_field_reduced()
# (covariance matrix C, e.g. the sites), the term has r values for each node v
# of the phylogeny: x_v = x_parent(v) + e_v, e_v ~ N(0, len_v C). The data
# depend on those of the observed combinations only, and those of x_v in a set
# U_v depend on the values of its parent in the same set only, so that x_v is
# only needed for the union U_v of the sets of its descendants. The prior of
# these values is exact, x_v[U_v] ~ N(x_parent[U_v], len_v C[U_v, U_v]), with
# the precision matrix
#   sum_v (x_v - x_parent)[U_v]' (len_v C[U_v, U_v])^-1 (x_v - x_parent)[U_v]
# (independent levels, e.g. sp@site__: no parents). The sets of the nodes that
# need nearly all the values are complete, which avoids many inverses.

# With the times of an AR1 process (sp__@year__) instead of the sites, the
# same holds, without the mesh: the values at a subset of the times are an AR1
# process too, whose precision matrix is tridiagonal and has a closed form
# (pglmm_ar1_blocks()).

# The matrices P = C[U, U]^-1 of pglmm_field_pruned() for the sets U (sets),
# their entries (a, b) (both triangles; from: their positions in values()),
# derivatives, and log|C[U, U]| with its derivatives; dense matrices, for the
# covariance matrix C of a reduced field
pglmm_dense_blocks <- function(reduced, sets) {
  start.at <- cumsum(c(0, lengths(sets)^2))
  list(
    n = start.at[length(start.at)],
    entries = function(s) {
      size <- length(sets[[s]])
      list(a = rep(seq_len(size), size), b = rep(seq_len(size), each = size), from = start.at[s] + seq_len(size^2))
    },
    state = function(par) {
      cov.mat <- reduced$factor(par)$C
      chol.C <- lapply(sets, function(set) chol(cov.mat[set, set, drop = FALSE]))
      list(C = cov.mat, P = lapply(chol.C, chol2inv), logdet = vapply(chol.C, function(R) 2 * sum(log(diag(R))), 1))
    },
    values = function(state) unlist(state$P),
    # dP = -P dC P
    dvalues = function(par, state) {
      minus.dC <- reduced$minus.dcov(par)
      unlist(lapply(seq_along(sets), function(s) {
        state$P[[s]] %*% minus.dC[sets[[s]], sets[[s]], drop = FALSE] %*% state$P[[s]]
      }))
    },
    dlogdet = function(par, state) {
      minus.dC <- reduced$minus.dcov(par)
      -vapply(seq_along(sets), function(s) sum(state$P[[s]] * minus.dC[sets[[s]], sets[[s]]]), 1)
    },
    P = function(state, s) state$P[[s]]
  )
}

# tree: parent and edge.len; reduced: the field of the mesh; observed: matrix
# (r x nodes) of the values used by the data. NULL if there is little to gain
pglmm_field_pruned <- function(tree, reduced, observed) {
  r <- nrow(observed)
  n.nodes <- ncol(observed)
  parent <- as.integer(tree$parent)
  len <- tree$edge.len
  level <- integer(n.nodes)
  up <- parent
  node.pairs <- list(cbind(seq_len(n.nodes), seq_len(n.nodes))) # (each node and its ancestors)
  while (any(up > 0)) {
    level <- level + (up > 0)
    node.pairs[[length(node.pairs) + 1L]] <- cbind(up, seq_len(n.nodes))[up > 0, , drop = FALSE]
    up[up > 0] <- parent[up[up > 0]]
  }
  # needed: the sets U_v; ancestors: 1 for the ancestors (rows) of each node
  # (columns), itself included (sparse: thousands of species)
  needed <- observed
  for (v in order(-level)) if (parent[v] > 0) needed[, parent[v]] <- needed[, parent[v]] | needed[, v]
  needed[, colSums(needed) > 0.8 * r] <- TRUE
  if (sum(needed) > 0.9 * length(needed)) return(NULL)
  node.pairs <- do.call(rbind, node.pairs)
  ancestors <- Matrix::sparseMatrix(i = node.pairs[, 1], j = node.pairs[, 2], x = 1, dims = c(n.nodes, n.nodes))
  rm(node.pairs)

  # the different sets, whose inverses P = C[U, U]^-1 are computed once
  key <- apply(needed, 2, function(z) paste(which(z), collapse = " "))
  first <- which(!duplicated(key))
  sets <- lapply(first, function(v) which(needed[, v]))
  set.of <- match(key, key[first])
  blocks <- (if (is.null(reduced$blocks)) pglmm_dense_blocks else reduced$blocks)(reduced, sets)
  id <- matrix(0L, r, n.nodes)
  id[needed] <- seq_len(sum(needed))
  n <- sum(needed)
  # the entries of the upper triangle of Q (row, col), and the elements of
  # the matrices P (from) that they are the sums of (times coef)
  parts <- lapply(which(colSums(needed) > 0), function(v) {
    set <- sets[[set.of[v]]]
    own <- id[set, v]
    block <- blocks$entries(set.of[v])
    a <- block$a
    b <- block$b
    from <- block$from
    half <- a <= b
    out <- list(row = own[a[half]], col = own[b[half]], from = from[half], coef = rep(1 / len[v], sum(half)))
    if (parent[v] > 0) {
      above <- id[set, parent[v]]
      i <- c(above[a[half]], pmin(above[a], own[b]))
      j <- c(above[b[half]], pmax(above[a], own[b]))
      out <- list(row = c(out$row, i), col = c(out$col, j), from = c(out$from, from[half], from),
                  coef = c(out$coef, out$coef, rep(-1 / len[v], length(a))))
    }
    out
  })
  bind <- function(what) unlist(lapply(parts, `[[`, what))
  entry <- (bind("col") - 1) * n + bind("row")
  entries <- sort(unique(entry))
  map <- Matrix::sparseMatrix(i = match(entry, entries), j = bind("from"), x = bind("coef"),
                              dims = c(length(entries), blocks$n))
  rm(parts, entry)
  counts <- tabulate(set.of, length(sets))

  # the matrices P and log|C[U, U]| at the last parameters
  cache <- new.env(parent = emptyenv())
  at <- function(par) {
    if (!identical(cache$par, unname(par))) {
      cache$par <- NULL
      cache$state <- blocks$state(par)
      cache$par <- unname(par)
    }
    cache$state
  }
  # covariance matrix of the values of all nodes times B (r x nodes)
  times.cov <- function(phi.steps, B) {
    changes <- (phi.steps %*% as.matrix(Matrix::tcrossprod(B, ancestors))) * rep(len, each = r)
    as.matrix(changes %*% ancestors)
  }
  embed.block <- function(b) {
    out <- matrix(0, r, n.nodes)
    out[needed] <- b
    out
  }
  out <- reduced[intersect(c("par", "lower", "upper", "fixed", "what", "natural", "unnatural", "k", "share", "unit",
                             "lower.is.null"), names(reduced))]
  field <- pglmm_field_pattern(c(out, list(
    new.cov = reduced$new.cov, type = "pruned", n = n, i = as.integer((entries - 1) %% n), j = as.integer((entries - 1) %/% n),
    values = function(par) pglmm_spmv(map, blocks$values(at(par))),
    dvalues = function(par) matrix(pglmm_spmv(map, blocks$dvalues(par, at(par))), ncol = 1),
    factor = function(par) at(par),
    logdet = function(state) -sum(counts * state$logdet) - sum(colSums(needed) * log(len)),
    dlogdet = function(par, state) {
      if (!length(par)) return(numeric(0))
      -sum(counts * blocks$dlogdet(par, state))
    },
    # Q^-1 b
    solve = function(state, b) times.cov(state$C, embed.block(b))[needed]
  )))
  # the values of all nodes (r x nodes) given those u of the term: their
  # conditional means
  field$expand <- function(par, u) {
    reduced$expand(par, times.cov(at(par)$C, embed.block(as.vector(pglmm_field_Q(field, par) %*% u))))
  }
  field$columns <- which(needed)
  # for new values (columns of cov and elements of var: from new.cov() of the
  # field of the mesh) at the nodes node: their weights on the values of the
  # term (row: of the new value, col, x), and the variances of what these do
  # not give. The new value f_v at node v is f_parent + (its change along the
  # branch, whose conditional mean given that of the values in U_v,
  # x_v - x_parent, has the weights h = C[U, U]^-1 cov[U]), and so on for
  # f_parent, up to a node that has all the values f needs (or the root).
  field$weights <- function(par, node, cov, var) {
    state <- at(par)
    all.weights <- chol2inv(chol(state$C)) %*% cov
    all.weights[abs(all.weights) < 1e-10] <- 0
    left <- pmax(var - colSums(all.weights * cov), 0)
    V.node <- Matrix::colSums(ancestors * len) # (the variance of each node)
    rest <- numeric(length(node))
    out <- list()
    add <- function(set, v, cols, x) {
      out[[length(out) + 1L]] <<- list(row = rep(cols, each = length(set)), col = rep(id[set, v], length(cols)), x = as.vector(x))
    }
    for (start.node in unique(node)) {
      cols <- which(node == start.node)
      v <- start.node
      while (v > 0 && length(cols)) {
        done <- colSums(all.weights[!needed[, v], cols, drop = FALSE] != 0) == 0
        if (any(done)) {
          set <- which(needed[, v])
          add(set, v, cols[done], all.weights[set, cols[done], drop = FALSE])
          rest[cols[done]] <- rest[cols[done]] + V.node[v] * left[cols[done]]
          cols <- cols[!done]
        }
        if (!length(cols)) break
        set <- sets[[set.of[v]]]
        if (length(set)) {
          h <- blocks$P(state, set.of[v]) %*% cov[set, cols, drop = FALSE]
          add(set, v, cols, h)
          if (parent[v] > 0) add(set, parent[v], cols, -h)
          rest[cols] <- rest[cols] + len[v] * pmax(var[cols] - colSums(h * cov[set, cols, drop = FALSE]), 0)
        } else {
          rest[cols] <- rest[cols] + len[v] * var[cols]
        }
        v <- parent[v]
      }
    }
    bind <- function(what) unlist(lapply(out, `[[`, what))
    list(row = bind("row"), col = bind("col"), x = bind("x"), var = rest)
  }
  field
}
