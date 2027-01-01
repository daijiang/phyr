# Spatial random terms from a mesh (SPDE) ----
#
# A spatial term such as (1 | site__), with cov_ranef = list(site = mesh) and
# mesh = pglmm_mesh(...), is a Gaussian field with a Matern covariance
# (smoothness nu = 1) over the sites, approximated by the SPDE approach of
# Lindgren, Rue and Lindstrom (2011): the field is written on the nodes of a
# triangular mesh, u ~ N(0, s2 Q(kappa)^-1), and the value at a site is a
# linear combination of the values of the corners of its triangle (the rows of
# the projector matrix A of the sites). With the finite element matrices C
# (lumped, diagonal), G1 and G2 of the mesh (fmesher::fm_fem()),
#   Q(kappa) = (kappa^4 C + 2 kappa^2 G1 + G2) / (4 pi kappa^2),
# whose marginal variance is one (away from the boundary of the mesh), so that
# s2 is the variance of the field, and range = sqrt(8) / kappa (the distance
# at which the correlation is about 0.13).
#
# In the sparse code, the term is a term like 1|sp__ (see
# pglmm_sparse_terms()) with Z = A[site of each observation, ] and the
# precision matrix Q(kappa); the pattern of Q does not depend on kappa, so the
# symbolic factorization of M of pglmm_sparse_setup() is done once, and only
# the values of Q (and log|Q|) change with the range.
#

# Meshes for spatial terms ----

#' Mesh for a spatial random term of pglmm()
#'
#' Builds a triangular mesh over the locations of the sites, for a spatial
#' random term of [pglmm()] such as `(1 | site__)`, given as
#' `cov_ranef = list(site = pglmm_mesh(...))`. The term is then a Gaussian field
#' with a Matern covariance (smoothness 1) over space, whose variance and range
#' are estimated by `pglmm()` (with the sparse precision matrix of the SPDE
#' approach of Lindgren et al. 2011). Each site has one location. Gaussian
#' models (`sparse = TRUE`) and the other families fitted by the Laplace
#' approximation (`method = "Laplace"`, the default; e.g. poisson, binomial,
#' negative binomial) can use it, and the Bayesian fits of INLA (`bayes =
#' TRUE`, see below); not yet `method = "PQL"`, sampling variances
#' (`samp_var`), or repulsion in nested terms with the mesh. The standard errors of the fixed
#' effects include the uncertainty of the variances and the range, as those of
#' sdmTMB.
#'
#' In the fitted model, `summary()` gives the range (the distance at which the
#' correlation of the field is about 0.13), `ranef()` the values of the field
#' at the sites (with `condVar = TRUE`, their conditional standard deviations),
#' and `confint()` a profile interval of the range (row `"1|site__:range"`)
#' with those of the variances. `predict()` and `simulate()` with `newdata`
#' give the field at new sites from their locations: the columns of the
#' formula of `coords` (or named as the columns of `coords`) in `newdata`, or
#' sites given to `pglmm_mesh()` without data. The non-spatial term of the
#' sites, `(1 | site)`, has no value at new sites: use `allow.new.levels = TRUE`
#' (its effect is then zero). Refits (e.g. [pglmm_boot_LRT()]) estimate the
#' range again.
#'
#' The mesh can also be one of the variables of a nested term: `(1 | sp@site__)`
#' gives each species its own spatial field (independent, with the same
#' variance and range), and `(1 | sp__@site__)` fields that are correlated
#' among species by their phylogeny (the covariance matrix is the Kronecker
#' product of those of the phylogeny and of the field; a tree for `site__` in
#' `cov_ranef` gives the same term with a phylogeny of the sites). With the
#' times of [pglmm_ar1()], `(1 | site__@year__)` is a field that changes over
#' time (a space-time term). By default
#' (`share_range = TRUE`, as in sdmTMB), all the spatial terms of the grouping
#' variable of the mesh in `cov_ranef` (e.g. `1|site__`, `1|sp@site__` and
#' `1|sp__@site__` with `cov_ranef = list(site = mesh)`) have the same range,
#' with their own variances: each species' field is then the sum of
#' independent parts with one spatial scale, and the likelihood ratio test of
#' a variance (e.g. that of `1|sp__@site__`, phylogenetic signal in the spatial
#' distributions of the species) adds no other parameter. In simulations (20
#' species, 50 sites) it rejected 6.5 to 7% of null data sets at the 5% level,
#' as the test of `1|sp__@site` without space; with a range of its own, which
#' exists only under the alternative, 12%. [pglmm_boot_LRT()] gives an exact
#' level. With `share_range = FALSE`, each spatial term has its own range. Slopes such as `(0 + x | site__)` give a
#' spatially varying effect of `x`. The time to fit a nested term grows with
#' the number of species (or of nodes of the phylogeny) times the number of
#' nodes of the mesh: a coarser mesh (larger `max.edge`) makes it much faster.
#'
#' With `bayes = TRUE`, the spatial term is the SPDE model of INLA
#' (`INLA::inla.spde2.pcmatern()`, the same field), with penalized complexity
#' priors: for its standard deviation, that of the other random terms (see
#' `prior` in [pglmm()]), and for its range, `prior.range` (Fuglstad et al.
#' 2019). `summary()` and `confint()` then give the posterior mean (or
#' `marginal.summ`) of the range and its credible interval, and `ranef()`,
#' `predict()` (with new sites from their locations) and `simulate()` work as
#' for the other terms. Nested terms of a mesh and an independent variable
#' (`(1 | sp@site__)`, replicates of the field) are available, not yet those
#' of a mesh and a phylogeny (`(1 | sp__@site__)`). INLA cannot share one
#' range between terms: with `bayes = TRUE`, each spatial term has its own
#' range (with a message when `share_range = TRUE`). Spatial terms and
#' `sparse_method = "flow"` can be used together.
#'
#' @param coords The locations of the sites: a matrix or data frame with two
#'   numeric columns (e.g. x and y) and the names of the sites as row names; or
#'   a one-sided formula such as `~ x + y`, with `data` and `group`.
#' @param data,group With a formula as `coords`: the data (e.g. those of
#'   `pglmm()`) and the name of its column of the sites. Each site must have a
#'   single location.
#' @param mesh A mesh made with `fmesher::fm_mesh_2d()` (or `INLA::inla.mesh.2d()`)
#'   to use instead of the default one.
#' @param max.edge,cutoff,offset Arguments of `fmesher::fm_mesh_2d()` for the default
#'   mesh: the largest length of the edges of the triangles (inside the domain
#'   of the sites, and in its extension), the smallest distance between nodes,
#'   and the width of the extension. By default, `max.edge` is a fifteenth of the
#'   diameter of the sites (and in the extension, three times that or half the
#'   diameter, whichever is larger), `cutoff` a fifth of `max.edge`, and
#'   `offset` a tenth of the diameter and the whole diameter (the fine inner and
#'   the coarse outer extension, against the inflated variance of the field near
#'   the boundary of the mesh, which grows with the range). The mesh should have
#'   edges shorter than about a fifth of the range, and the extension should be
#'   at least as wide as the range. The time of the fits grows quickly with the number of nodes,
#'   above all with nested terms (e.g. `(1 | sp__@site__)`, one field per node of
#'   the phylogeny): a coarser mesh is much faster, as long as its edges stay
#'   short relative to the estimated range. The default mesh does not depend on the
#'   origin and the units of the coordinates, but fits with different meshes are
#'   different approximations of the same model, whose log-likelihoods can differ by a
#'   few tenths: give the same `pglmm_mesh()` object to models to compare.
#' @param range A fixed range of the field (the distance at which the
#'   correlation is about 0.13), not estimated; `NULL` (default): estimated.
#' @param prior.range For `bayes = TRUE`: the penalized complexity prior of the
#'   range, `c(r0, p)` with P(range < r0) = p (Fuglstad et al. 2019), which
#'   shrinks the field towards a large range (a smooth field); `NULL`
#'   (default): `r0` a twentieth of the diameter of the sites and `p = 0.05`,
#'   a weak prior.
#' @param share_range If `TRUE` (default), the spatial terms of the grouping
#'   variable of the mesh (e.g. `1|site__` and `1|sp@site__`) have one range,
#'   estimated with their variances; if `FALSE`, each term has its own range.
#'   (Terms of two grouping variables have their own ranges, even with the
#'   same mesh.)
#' @return An object of class `pglmm_mesh`.
#' @examples
#' \donttest{
#' if (requireNamespace("fmesher", quietly = TRUE)) {
#'   set.seed(1)
#'   xy <- data.frame(site = paste0("s", 1:60), X = runif(60, 0, 10), Y = runif(60, 0, 10))
#'   d <- merge(expand.grid(sp = paste0("sp", 1:5), site = xy$site), xy)
#'   d$x <- rnorm(nrow(d))
#'   d$y <- 0.5 * d$x + sin(d$X / 2) + rnorm(5)[as.integer(factor(d$sp))] + rnorm(nrow(d))
#'   mesh <- pglmm_mesh(~ X + Y, data = d, group = "site")
#'   fit <- pglmm(y ~ x + (1 | sp) + (1 | site__), data = d, cov_ranef = list(site = mesh))
#'   print(summary(fit))
#'   print(head(ranef(fit)[["1|site__"]]))
#'   # a new site, from its location
#'   predict(fit, newdata = data.frame(sp = "sp1", site = "new", X = 5, Y = 5, x = 0),
#'           allow.new.levels = TRUE)
#' }
#' }
#' @references Lindgren F, Rue H, Lindstrom J (2011). An explicit link between
#'   Gaussian fields and Gaussian Markov random fields: the stochastic partial
#'   differential equation approach. Journal of the Royal Statistical Society B
#'   73: 423-498.
#'
#'   Fuglstad GA, Simpson D, Lindgren F, Rue H (2019). Constructing priors that
#'   penalize the complexity of Gaussian random fields. Journal of the American
#'   Statistical Association 114: 445-452.
#' @section Coordinates and distances:
#' The coordinates should be in the same unit of distance in the two
#' directions, e.g. km. Do not give longitudes and latitudes: away from the
#' equator, a degree of longitude is shorter than one of latitude (79 and 111
#' km at 45 degrees). Project them first, e.g. to the UTM zone of the sites:
#' `xy <- sf::st_coordinates(sf::st_transform(sf::st_as_sf(d, coords =
#' c("long", "lat"), crs = 4326), 32616)) / 1000`.
#'
#' For distances that are not those of a map (along the branches of a river,
#' or travel times), `cov_ranef` can have a covariance matrix of the sites
#' made from the matrix `D` of their distances, `cov_ranef = list(site =
#' exp(-D / scale))`, with the names of the sites as row and column names.
#' `D` itself is not a covariance matrix. `scale` is not estimated: compare
#' the log-likelihoods of several values (and count it as a parameter in AIC).
#' With such distances, the matrix may not be a valid covariance matrix:
#' check that its eigenvalues are positive. For sites along a line, see
#' [pglmm_ar1()].
#' @seealso The vignette "Phylogenetic, spatial and temporal models with pglmm()"
#' @export
pglmm_mesh <- function(coords, data = NULL, group = NULL, mesh = NULL, max.edge = NULL, cutoff = NULL,
                       offset = NULL, range = NULL, prior.range = NULL, share_range = TRUE) {
  pglmm_need_pkgs("fmesher", "pglmm_mesh")
  if (!isTRUE(share_range) && !isFALSE(share_range)) phyr_abort("share_range should be TRUE or FALSE.")
  coord.vars <- if (inherits(coords, "formula")) all.vars(coords) else colnames(coords)
  coords <- pglmm_mesh_coords(coords, data, group)
  diameter <- sqrt(sum(apply(coords, 2, function(x) diff(range(x)))^2))
  if (!is.finite(diameter) || diameter <= 0) phyr_abort("The sites should have at least two different locations.")
  if (is.null(mesh)) {
    if (is.null(max.edge)) max.edge <- diameter / 15
    # (coarse triangles in the outer extension: few nodes for a wide one)
    if (length(max.edge) == 1) max.edge <- c(max.edge, max(3 * max.edge, diameter / 2))
    if (is.null(cutoff)) cutoff <- max.edge[1] / 5
    # the extension: fine triangles over a tenth of the diameter, then coarse
    # ones (edges of half the diameter) to a whole diameter. Near the boundary
    # of the mesh the variance of the field is inflated, the more so the
    # longer its range: at the sites, with a range of one diameter, by about
    # 1% with this extension, against 50% with c(diameter / 10, diameter / 4)
    # and edges of three times max.edge outside; for 8% more nodes (a nested
    # term (1 | sp__@site__) of 30 species at 100 sites: 22% more time, 15%
    # per evaluation and 9% more evaluations)
    if (is.null(offset)) offset <- c(diameter / 10, diameter)
    mesh <- pglmm_mesh_2d(coords, diameter, max.edge, cutoff, offset)
  }
  if (!is.null(range) && (!is.numeric(range) || length(range) != 1 || !is.finite(range) || range <= 0)) {
    phyr_abort("range should be a positive number (or NULL, to estimate it).")
  }
  if (is.null(prior.range)) prior.range <- c(diameter / 20, 0.05)
  if (!is.numeric(prior.range) || length(prior.range) != 2 || !all(is.finite(prior.range)) ||
      prior.range[1] <= 0 || prior.range[2] <= 0 || prior.range[2] >= 1) {
    phyr_abort("prior.range should be c(r0, p): a positive range r0 and a probability p (0 < p < 1) ",
               "with P(range < r0) = p.")
  }
  fem <- fmesher::fm_fem(mesh, order = 2)
  fem <- lapply(fem[c("c0", "g1", "g2")], function(x) as(as(x, "generalMatrix"), "CsparseMatrix"))
  A <- pglmm_mesh_A(mesh, coords)
  if (any(Matrix::rowSums(A) < 1 - 1e-8)) phyr_abort("Some sites are outside the mesh.")
  rownames(A) <- rownames(coords)
  # bounds of the range: twice the median length of the edges between the
  # nodes of the sites (shorter ranges than that are not represented by the
  # mesh: the variance of the field at the sites becomes uneven, and the term
  # an uneven independent one), and three times the diameter of the sites
  # (the field is then nearly a plane over the sites)
  tv <- mesh$graph$tv
  loc <- mesh$loc[, 1:2, drop = FALSE]
  edges <- rbind(tv[, 1:2], tv[, 2:3], tv[, c(3, 1)])
  # (fmesher stores rounding-sized weights, about 1e-16, next to the weight
  # 1 of a site at a node: they are not nodes of the site. They stay in A:
  # dropping them makes the factor of M sparser, but its supernodes narrower
  # and the selected inverse slower, 0.89 s instead of 0.50 s for 30 species
  # at 100 sites with (1 | sp__@site__))
  site.nodes <- which(Matrix::colSums(A > 1e-10) > 0)
  inner <- edges[, 1] %in% site.nodes & edges[, 2] %in% site.nodes
  if (sum(inner) >= 3) edges <- edges[inner, , drop = FALSE]
  edge.len <- sqrt(rowSums((loc[edges[, 1], , drop = FALSE] - loc[edges[, 2], , drop = FALSE])^2))
  structure(list(mesh = mesh, coords = coords, coord.vars = coord.vars, fem = fem, A = A, range = range,
                 diameter = diameter, prior.range = prior.range, share_range = share_range,
                 range.bounds = c(2 * stats::median(edge.len), 3 * diameter), n.nodes = nrow(fem$c0)),
            class = c("pglmm_mesh", "pglmm_field_spec"))
}

# The mesh of fmesher::fm_mesh_2d() for the coordinates of the sites. The
# triangulation depends on the origin and the units of the coordinates (its
# nodes, and the log-likelihood by up to 0.8 units with a short range), so it is
# made for the coordinates from their minimum in units of the diameter of the
# sites, rounded against the rounding errors of the shift, and its nodes are
# then put back in the units of the coordinates.
pglmm_mesh_2d <- function(coords, diameter, max.edge, cutoff, offset) {
  origin <- apply(coords, 2, min)
  std <- round(sweep(coords, 2, origin) / diameter, 9)
  # (fmesher: negative offsets are relative to the diameter)
  offset <- ifelse(offset > 0, offset / diameter, offset)
  mesh <- fmesher::fm_mesh_2d(loc = std, max.edge = round(max.edge / diameter, 9),
                              cutoff = round(cutoff / diameter, 9), offset = round(offset, 9))
  to.units <- function(loc) {
    if (is.null(loc)) return(NULL)
    for (j in 1:2) loc[, j] <- loc[, j] * diameter + origin[[j]]
    loc
  }
  # (the nodes at sites: exactly at their coordinates, not rounded ones)
  node <- mesh$idx$loc
  at.node <- which(!is.na(node) & !duplicated(node))
  at.node <- at.node[rowSums(abs(mesh$loc[node[at.node], 1:2, drop = FALSE] - std[at.node, , drop = FALSE])) < 1e-10]
  mesh$loc <- to.units(mesh$loc)
  mesh$loc[node[at.node], 1:2] <- coords[at.node, ]
  for (k in names(mesh$segm)) if (!is.null(mesh$segm[[k]]$loc)) mesh$segm[[k]]$loc <- to.units(mesh$segm[[k]]$loc)
  mesh
}

# The matrix A of the values of the basis functions of a mesh at locations
# (rows; a matrix of coordinates). fmesher finds the triangle of a location
# with absolute tolerances (with coordinates over 0.01 units, it found none),
# so the mesh and the locations are given in units of the width of the mesh.
pglmm_mesh_A <- function(mesh, loc) {
  loc <- as.matrix(loc)
  if (identical(mesh$manifold, "R2")) {
    origin <- apply(mesh$loc[, 1:2, drop = FALSE], 2, min)
    width <- max(sweep(mesh$loc[, 1:2, drop = FALSE], 2, origin))
    to.std <- function(xy) {
      for (j in 1:2) xy[, j] <- (xy[, j] - origin[[j]]) / width
      xy
    }
    mesh$loc <- to.std(mesh$loc)
    loc <- to.std(loc)
  }
  as(as(fmesher::fm_basis(mesh, loc = loc), "generalMatrix"), "CsparseMatrix")
}

# The locations of the sites for pglmm_mesh(): a matrix with two columns and
# the sites as row names
pglmm_mesh_coords <- function(coords, data, group) {
  if (inherits(coords, "formula")) {
    if (is.null(data) || is.null(group)) phyr_abort("With a formula as coords, give data and group.")
    vars <- all.vars(coords)
    if (length(vars) != 2) phyr_abort("coords should name two columns, e.g. ~ x + y.")
    if (!all(c(vars, group) %in% names(data))) {
      phyr_abort("data has no column ", paste(setdiff(c(vars, group), names(data)), collapse = ", "), ".")
    }
    # (e.g. of sf objects, whose geometry is not a coordinate; rows without a
    # site are dropped by pglmm())
    data <- as.data.frame(data)
    data <- data[!is.na(data[[group]]), , drop = FALSE]
    not.numeric <- vars[!vapply(data[vars], is.numeric, TRUE)]
    if (length(not.numeric)) {
      phyr_abort("The coordinates should be numeric columns: ", paste(not.numeric, collapse = ", "), " is not.")
    }
    site <- as.character(data[[group]])
    xy <- as.matrix(data[vars])
    first <- !duplicated(site)
    coords <- xy[first, , drop = FALSE]
    rownames(coords) <- site[first]
    moved <- rowSums(abs(xy - coords[site, , drop = FALSE])) > 0
    if (any(moved, na.rm = TRUE)) {
      phyr_abort("Some sites have more than one location (e.g. ", site[which(moved)[1]], "): each site ",
                 "should have a single location.")
    }
  }
  coords <- as.matrix(coords)
  if (ncol(coords) != 2 || !is.numeric(coords)) phyr_abort("coords should have two numeric columns.")
  if (is.null(rownames(coords)) || anyDuplicated(rownames(coords))) {
    phyr_abort("coords should have the (unique) names of the sites as row names.")
  }
  if (anyNA(coords)) phyr_abort("coords has missing values.")
  if (any(!is.finite(coords))) phyr_abort("coords has infinite values.")
  coords
}

#' @export
print.pglmm_mesh <- function(x, ...) {
  cat("Mesh of ", nrow(x$coords), " sites with ", x$n.nodes, " nodes; range ",
      if (is.null(x$range)) "estimated" else paste("fixed at", format(x$range)),
      if (is.null(x$range)) (if (isFALSE(x$share_range)) " (one per term)" else " (shared by its terms)"), "\n", sep = "")
  invisible(x)
}

#' @export
plot.pglmm_mesh <- function(x, ...) {
  plot(x$mesh, ...)
  graphics::points(x$coords, col = "red", pch = 19, cex = 0.5)
  invisible(x)
}

# The precision of a mesh of cov_ranef for the levels (sites) of a grouping
# variable, in the format of pglmm_sparse_tree() (tree.info), with the field
# and the rows of the projector matrix A for the levels
pglmm_mesh_tree_info <- function(mesh, group.name, levels) {
  miss <- setdiff(levels, rownames(mesh$A))
  if (length(miss)) pglmm_stop_missing_levels(group.name, levels, rownames(mesh$A), what = "mesh")
  field <- pglmm_field_spde(mesh)
  # (share_range: the spatial terms of the mesh share one range, see
  # pglmm_field_index())
  if (isTRUE(mesh$share_range)) field$share <- group.name
  list(Q = pglmm_field_Q(field), logdetQ = field$logdet(field$factor(field$par)), field = field, A = mesh$A, tip.label = rownames(mesh$A),
       node.label = paste0("node", seq_len(field$n)), tip.var = rep(1, nrow(mesh$A)), mean.diag = 1,
       tree = mesh, is.field = TRUE, reduced = new.env(parent = emptyenv()))
}

# Error for a spatial or temporal term (grouping variable g) in a model that
# is not fitted yet (what: e.g. "nested terms")
pglmm_field_stop_term <- function(g, what) {
  phyr_abort("The spatial or temporal term of ", g, " (pglmm_mesh() or pglmm_ar1() in cov_ranef) cannot be ",
             "used in ", what, " yet.")
}

# Error for a mesh in cov_ranef with a model that is not fitted with it yet:
# only the sparse code (gaussian models, and bayes = TRUE) and the other
# families with the Laplace approximation (no known sampling variances, no
# random.effects lists)
pglmm_field_check_model <- function(cov_ranef, family, bayes, sparse, has.sv, prep_re, laplace = FALSE) {
  if (!any(vapply(cov_ranef, inherits, TRUE, "pglmm_field_spec"))) return(invisible(TRUE))
  what <- "Spatial and temporal terms (pglmm_mesh() or pglmm_ar1() in cov_ranef)"
  if ((family == "gaussian" || bayes) && !isTRUE(sparse)) phyr_abort(what, " need sparse = TRUE.")
  if (has.sv || !prep_re) {
    phyr_abort(what, " are not available with sampling variances (samp_var) or random.effects lists yet.")
  }
  if (family != "gaussian" && !bayes && !laplace) {
    phyr_abort(what, " need method = \"Laplace\" for families other than gaussian.")
  }
  invisible(TRUE)
}

# A message for the meshes and AR1 processes of cov_ranef that no random term
# uses, e.g. (1 | site) instead of (1 | site__)
pglmm_field_check_used <- function(cov_ranef, terms) {
  used <- unlist(lapply(terms, function(nested.terms) nested.terms$group[nested.terms$phy]))
  fields <- names(cov_ranef)[vapply(cov_ranef, inherits, TRUE, "pglmm_field_spec")]
  for (g in setdiff(fields, used)) {
    phyr_inform("cov_ranef$", g, " (", class(cov_ranef[[g]])[1], ") is not used: no random term has ", g,
                "__, e.g. (1 | ", g, "__).")
  }
  invisible(NULL)
}

# Nested terms with a mesh ----

# A nested term (e.g. 1|sp@site__, 1|sp__@site__) with a mesh for one of its
# variables (term1, term2: pglmm_sparse_nested_var()): the field is the
# Kronecker product of those of the two variables (pglmm_field_kron(); a
# phylogeny or the identity matrix is a field without parameters), and each
# observation is the row-wise Kronecker product of its rows of the two
# variables (one column of a level or tip; the rows of A of its site). The
# estimates are reported for the combinations of levels in the data
# (A.levels: their rows, see pglmm_field_cond_modes()).
pglmm_field_term_nested <- function(ctx, re.term, term1, term2) {
  n <- ctx$n
  dat <- ctx$data
  group.name <- re.term$group
  field.of <- function(v) if (!is.null(v$field)) v$field else pglmm_field_fixed(v$A, v$logdetF)
  f1 <- field.of(term1)
  f2 <- field.of(term2)
  lazy <- isTRUE(ctx$lazy) && (!is.null(term1$reduce) || !is.null(term2$reduce))
  field <- pglmm_field_kron(f2, f1, entries = !lazy)
  rows.of <- function(v, n.cols) {
    if (!is.null(v$rows)) return(v$rows)
    Matrix::sparseMatrix(i = seq_len(n), j = v$col, x = 1, dims = c(n, n.cols))
  }
  Z <- as(row_kronecker(rows.of(term1, f1$n), rows.of(term2, f2$n)), "CsparseMatrix")
  key <- paste(as.character(dat[[group.name[1]]]), as.character(dat[[group.name[2]]]), sep = "\r")
  first <- !duplicated(key)
  level.labels <- data.frame(as.character(dat[[group.name[1]]])[first], as.character(dat[[group.name[2]]])[first],
                             stringsAsFactors = FALSE)
  names(level.labels) <- group.name
  list(
    name = re.term$name, group = group.name, lhs = re.term$lhs, phy = re.term$phy, nested = TRUE, repulsion = re.term$repulsion,
    Z = Z, Q = if (!lazy) pglmm_field_Q(field), logdetQ = field$logdet(field$factor(field$par)), aux = list(),
    field = field, labels = level.labels, A.levels = Z[first, , drop = FALSE],
    col.labels = list(term1$col.labels, term2$col.labels), mean.diag = mean(term1$var * term2$var),
    # (Z and the field with the values of the mesh at the sites only, for
    # pglmm_field_reduce())
    reduce = function() {
      # (space-time terms: the values of the mesh at the sites, for all the
      # times; the precision matrix of a subset of the combinations is not
      # sparse)
      is.ar1 <- vapply(list(term1, term2), function(v) identical(v$field$type, "ar1"), TRUE)
      space.time <- !is.null(term1$field) && !is.null(term2$field)
      parts <- lapply(1:2, function(v) {
        term <- list(term1, term2)[[v]]
        if (!is.null(term$reduce) && !(space.time && is.ar1[v])) term$reduce() else term
      })
      if (any(vapply(parts, is.null, TRUE))) return(NULL)
      # (the values of an AR1 process are not reduced, only pruned: list() when
      # there is little to gain)
      prune.only <- isTRUE(parts[[1]]$prune.only) || isTRUE(parts[[2]]$prune.only)
      f1 <- field.of(parts[[1]])
      f2 <- field.of(parts[[2]])
      # (as many entries as pglmm_field_reduce() refuses)
      if (space.time && 1.5 * as.numeric(f1$n) * f2$n * (if (is.ar1[1]) f2$n else f1$n) > 2e7) return(NULL)
      Z <- as(row_kronecker(rows.of(parts[[1]], f1$n), rows.of(parts[[2]], f2$n)), "CsparseMatrix")
      # data without all the combinations: without the values that they do not
      # need (pglmm_field_pruned())
      is.reduced <- c(identical(f1$type, "reduced"), identical(f2$type, "reduced"))
      if (sum(is.reduced) == 1 && ncol(Z) >= 1000) {
        tree <- parts[[which(!is.reduced)]]$tree
        used <- matrix(Matrix::colSums(Z != 0) > 0, f1$n, f2$n)
        order.columns <- matrix(seq_len(ncol(Z)), f1$n, f2$n)
        if (is.reduced[2]) {
          used <- t(used)
          order.columns <- t(order.columns)
        }
        pruned <- if (!is.null(tree)) pglmm_field_pruned(tree, if (is.reduced[1]) f1 else f2, used)
        if (!is.null(pruned)) {
          pruned$mesh.first <- is.reduced[1]
          Z <- Z[, order.columns[pruned$columns], drop = FALSE]
          return(list(Z = Z, field = pruned, A.levels = Z[first, , drop = FALSE], pruned = prune.only))
        }
      }
      if (prune.only) return(list())
      list(Z = Z, field = pglmm_field_kron(f2, f1), A.levels = Z[first, , drop = FALSE])
    }
  )
}

# The names of the coordinates of a mesh (e.g. x and y) can be those of other
# variables of the data (a covariate x): predict() then took these as the
# locations of the sites. They are not used if their values in the data are others
pglmm_mesh_check_vars <- function(cov_ranef, data) {
  for (g in names(cov_ranef)) {
    mesh <- cov_ranef[[g]]
    if (!inherits(mesh, "pglmm_mesh") || is.null(mesh$coord.vars) || is.null(data[[g]])) next
    vars <- intersect(mesh$coord.vars, names(data))
    row.index <- match(as.character(data[[g]]), rownames(mesh$coords))
    same <- vapply(vars, function(v) {
      x <- data[[v]]
      is.numeric(x) && all(abs(x - mesh$coords[row.index, match(v, mesh$coord.vars)]) <= 1e-8 * mesh$diameter, na.rm = TRUE)
    }, TRUE)
    if (all(same)) next
    phyr_inform("The columns ", paste(vars[!same], collapse = ", "), " of the data are not the coordinates of ", g,
                " given to pglmm_mesh() with the same names: predict() will not take the locations of new levels of ", g,
                " from newdata. Give the coordinates other names (e.g. longitude and latitude) to predict them.")
    cov_ranef[[g]]["coord.vars"] <- list(NULL)
  }
  cov_ranef
}
