# plotting functions for pglmm ----

#' Plot the original dataset and predicted values (optional)
#' 
#' @rdname pglmm-plot-data
#' @importFrom graphics image
#' @param x A fitted model with class communityPGLMM.
#' @param sp.var,site.var The names of the variables of the species (y-axis of the image) and of
#'   the sites (x-axis). By default `"sp"` and `"site"`, or if the data do not have
#'   these columns, the grouping variables of the random terms: of `(1 | species__@plot)`,
#'   `species` and `plot`.
#' @param show.sp.names Whether to print species names as y-axis labels.
#' @param show.site.names Whether to print site names as x-axis labels.
#' @param digits Not used.
#' @param predicted Whether to plot predicted values side by side with observed ones
#'   (the values of [pglmm_predicted_values()], on the scale of the linear predictor
#'   for the families other than gaussian).
#' @param ... Additional arguments for [`graphics::image`].
#' @note The underlying plot grid object is returned but invisible. It can be saved for later uses.
#' @example inst/examples/pglmm-fit.R
#' @examples
#' if (requireNamespace("gridExtra", quietly = TRUE)) plot_data(fit, predicted = TRUE)
#' @export
plot_data <- function(x, sp.var = "sp", site.var = "site",
                      show.sp.names = FALSE, show.site.names = FALSE,
                      digits = max(3, getOption("digits") - 3), 
                      predicted = FALSE, ...) {
  dat = x$data
  plot.vars <- pglmm_plot_vars(if (is.null(x$formula_original)) x$formula else x$formula_original, dat,
                               if (!missing(sp.var)) sp.var, if (!missing(site.var)) site.var)
  sp.var <- plot.vars[["sp"]]
  site.var <- plot.vars[["site"]]
  # (several observations of a species at a site, e.g. in different years: their
  # mean)
  cell.means <- function(y) {
    W <- data.frame(Y = as.vector(y), sp = dat[[sp.var]], site = dat[[site.var]])
    W$Y <- stats::ave(W$Y, W$sp, W$site, FUN = function(v) mean(v, na.rm = TRUE))
    W[!duplicated(W[c("sp", "site")]), ]
  }
  W <- cell.means(x$Y)
  Y <- reshape(W, v.names = "Y", idvar = "sp", timevar = "site", direction = "wide")
  row.names(Y) = Y$sp
  Y <- Y[, -1, drop = FALSE]
  y = as(as.matrix(Y), "dgCMatrix")
  p = image(y, xlab = ifelse(site.var == "site", "Site", site.var), 
            ylab = ifelse(sp.var == "sp", "Species", sp.var), 
            sub = "", useAbs = FALSE, main = "Observed value",
            scales = list(tck = c(1,0)), ...)
  if(show.sp.names){
    p = update(p, scales = list(y = list(at = 1:length(rownames(y)), labels = rownames(y))))
  }
  if(show.site.names){
    p = update(p, scales = list(x = list(at = 1:length(colnames(y)), labels = colnames(y))))
  }
  # print(p)
  
  if(predicted){
    W2 <- cell.means(pglmm_predicted_values(x)$Y_hat)
    Y2 <- reshape(W2, v.names = "Y", idvar = "sp", timevar = "site", direction = "wide")
    row.names(Y2) = Y2$sp
    Y2 <- Y2[, -1, drop = FALSE]
    y2 = as(as.matrix(Y2), "dgCMatrix")
    img = image(y2, xlab = ifelse(site.var == "site", "Site", site.var), 
               ylab = ifelse(sp.var == "sp", "Species", sp.var), 
               main = "Predicted value",
               sub = "", useAbs = FALSE, 
               scales = list(tck = c(1,0)), ...)
    if(show.sp.names){
      img = update(img, scales = list(y = list(at = 1:length(rownames(y2)), labels = rownames(y2))))
    }
    if(show.site.names){
      img = update(img, scales = list(x = list(at = 1:length(colnames(y2)), labels = colnames(y2))))
    }
    p = update(p, main = "Observed value")
    pglmm_need_pkgs("gridExtra", "plot_data")
    p = gridExtra::grid.arrange(p, img, nrow = 1)
  }
  
  return(invisible(p))
}

#' Plot Bayesian communityPGLMM model results
#' 
#' Plots a representation of the marginal posterior distribution of model parameters: the
#' fixed effects, and the standard deviations of the random terms (and the residual standard
#' deviation of gaussian models), drawn from the posterior marginals of their log precisions.
#' The dispersion parameters of the other families (e.g. \code{theta} of negative binomial
#' models, \code{zi} of zero-inflated ones) are not shown. Note this
#' function requires the packages \code{ggplot2}, \code{ggridges}, \code{dplyr} and
#' \code{tidyr} to be installed.
#' 
#' @param x A communityPGLMM object fit with \code{bayes = TRUE}.
#' @param n_samp Number of samples of the marginal posterior to take in order to estimate the posterior density.
#' @param sort Whether to plot different terms in the order of their estimates. Default is 'TRUE'.
#' @param ... Further arguments to pass to or from other methods.
#'
#' @return A ggplot object
#' @export
#' @rdname pglmm-plot-data
plot_bayes.communityPGLMM <- function(x, n_samp = 1000, sort = TRUE, ...) {
  
  if(!requireNamespace("ggplot2", quietly = TRUE)) {
    phyr_abort('plot_bayes requires the ggplot2 package but it is unavailable. Use install.packages("ggplot2") to install it.')
  }
  
  if(!pglmm_is_bayes(x)) {
    phyr_abort("plot_bayes only works on communityPGLMM objects fit with bayes = TRUE")
  }
  
  if(!requireNamespace("ggridges", quietly = TRUE)) {
    phyr_abort('plot_bayes requires the ggridges package but it is unavailable. Use install.packages("ggridges") to install it.')
  }
  pglmm_need_pkgs(c("dplyr", "tidyr"), "plot_bayes")
  
  # the log precisions of the random terms and of the residuals (gaussian
  # models), by name: the other hyperparameters (e.g. the size of negative
  # binomial models, the probability of zero inflation) are not standard
  # deviations (spatial terms: the logs of their standard deviations, not
  # their ranges)
  marg.hyper <- x$inla.model$internal.marginals.hyperpar
  is.sd <- grepl("^log\\(Stdev\\) for ", names(marg.hyper))
  is.prec <- grepl("^Log precision for ", names(marg.hyper)) | is.sd
  re.names <- sub("^(Log precision|log\\(Stdev\\)) for ", "", names(marg.hyper)[is.prec])
  re.names[grepl("Gaussian observations", re.names)] <- "residual"
  inside <- grepl('inla_effects\\[\\["', re.names)
  re.names[inside] <- sub('^.*inla_effects\\[\\["(.*)"\\]\\].*$', "\\1", re.names[inside])
  # the names of the terms of the fit, in the order of the hyperparameters
  # (e.g. "non-nested 1" for unnamed random.effects lists, as VarCorr())
  if (length(x$hyper.terms) == length(marg.hyper)) re.names <- x$hyper.terms[is.prec]
  # standard deviations sampled from the marginals of the log precisions: the
  # marginals of the precisions can have long right tails, which
  # inla.tmarginal() interpolates to negative precisions (NaN standard deviations)
  random_samps <- lapply(which(is.prec), function(k) {
    draws <- INLA::inla.rmarginal(n_samp, marg.hyper[[k]])
    if (is.sd[k]) exp(draws) else exp(-draws / 2)
  }) |>
    setNames(re.names) |>
    dplyr::as_tibble() |>
    tidyr::pivot_longer(cols = dplyr::everything(),
                        names_to = "var",
                        values_to = "val") |>
    dplyr::mutate(effect_type = "Random Effects")
 
  fixed_samps <- lapply(x$inla.model$marginals.fixed, function(x) INLA::inla.rmarginal(n_samp, x)) |>
    dplyr::as_tibble() |>
    tidyr::pivot_longer(cols = dplyr::everything(),
                        names_to = "var",
                        values_to = "val") |>
    dplyr::mutate(effect_type = "Fixed Effects")
  
  zi_samps <- if (!is.null(x$zi.scaling)) {
    draws <- pglmm_bayes_zi_draws(x$inla.model, x$zi.scaling, n_samp)
    dplyr::tibble(var = rep(names(x$zi.coef), n_samp), val = as.vector(draws), effect_type = "Zero Inflation")
  }

  # (key: the type of effect and the name, as a random term can have the name
  # of a fixed effect, e.g. a random slope x of a random.effects list; the
  # axis shows the name)
  sep <- "\u001f"
  samps <- dplyr::bind_rows(random_samps, fixed_samps, zi_samps) |>
    dplyr::mutate(key = paste0(effect_type, sep, var),
                  effect_type = factor(effect_type, 
                                   levels = c("Random Effects", "Fixed Effects", if (!is.null(zi_samps)) "Zero Inflation")))
  
  ci <- samps |>
    dplyr::group_by(key, var, effect_type) |>
    dplyr::summarise(lower = quantile(val, 0.025),
              upper = quantile(val, 0.975),
              mean = mean(val),
              .groups = "drop")
  
  if(sort){
    ci <- dplyr::arrange(ci, mean) |> dplyr::ungroup() |> 
      dplyr::mutate(key = factor(key, levels = key))
  }
  
  sig_vars <- ci |>
    dplyr::mutate(sig = ifelse(effect_type == "Random Effects",
                               "CI no overlap with zero",
                               ifelse(sign(lower) == sign(upper),
                                      "CI no overlap with zero",
                                      "CI overlaps zero"))) |>
    dplyr::select(key, sig)
  
  if(sort){
    samps <- dplyr::mutate(samps, key = factor(key, levels = levels(sig_vars$key)))
  }
  
  samps <- samps |>
    dplyr::left_join(sig_vars, by = "key") |>
    dplyr::group_by(key) |>
    dplyr::filter(abs(val - mean(val)) < (10 * sd(val))) |> 
    dplyr::ungroup()
  
  pal <- c("#fc8d62", "#8da0cb")
  p <- ggplot2::ggplot(samps, ggplot2::aes(val, key, height = ggplot2::after_stat(density))) +
    ggridges::geom_density_ridges(ggplot2::aes(alpha = sig, fill = sig), 
                                  stat = "density", adjust = 2, color = "gray70") +
    ggplot2::geom_point(ggplot2::aes(x = mean, y = key), data = ci, inherit.aes = FALSE) +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = lower, xmax = upper, y = key), data = ci,
                           inherit.aes = FALSE, width = 0.1, orientation = "y") +
    ggplot2::geom_vline(xintercept = 0, linetype = 2, colour = "grey40") +
    ggplot2::scale_alpha_manual(values = c(0.8, 0.2)) +
    ggplot2::scale_fill_manual(values = rev(pal)) +
    ggplot2::facet_wrap(~ effect_type, nrow = if (is.null(zi_samps)) 2 else 3, scales = "free") +
    ggplot2::scale_y_discrete(labels = function(k) sub(paste0("^[^", sep, "]*", sep), "", k)) +
    ggplot2::ylab("") +
    ggplot2::xlab("Estimate") +
    ggplot2::theme_minimal() +
    ggplot2::theme(legend.position = "none",
          axis.text = ggplot2::element_text(size = 14),
          strip.text = ggplot2::element_text(size = 16))
  
  p
}

#' plot_bayes generic
#'
#' @param x A communityPGLMM object fit with \code{bayes = TRUE}. 
#' @param ... Further arguments to pass to or from other methods.
#'
#' @return A ggplot object
#' @examples
#' \donttest{
#' if (requireNamespace("INLA", quietly = TRUE) && requireNamespace("ggplot2", quietly = TRUE) &&
#'     requireNamespace("ggridges", quietly = TRUE)) {
#'   dat <- data.frame(
#'     site = rep(rownames(comm_a), times = ncol(comm_a)),
#'     sp = rep(colnames(comm_a), each = nrow(comm_a)),
#'     freq = unlist(comm_a, use.names = FALSE)
#'   )
#'   dat$shade <- envi$shade[match(dat$site, envi$site)]
#'   phy <- ape::keep.tip(phylotree, unique(dat$sp))
#'   fit_b <- pglmm(freq ~ shade + (1 | sp__) + (1 | site), data = dat,
#'     cov_ranef = list(sp = phy), bayes = TRUE)
#'   plot_bayes(fit_b)
#' }
#' }
#' @export
plot_bayes <- function(x, ...) {
  UseMethod("plot_bayes", x)
}

# The variables of the species and the sites for the plots: those given, or "sp" and
# "site", or the grouping variables of the random terms of the formula when the data do not
# have these columns (those of a nested term first, then those with a phylogeny)
pglmm_plot_vars <- function(formula, data, sp.var = NULL, site.var = NULL) {
  given <- c(sp.var, site.var)
  wrong <- setdiff(given, names(data))
  if (length(wrong)) {
    phyr_abort("The variable ", wrong[1], " (sp.var or site.var) is not in the data.")
  }
  groups <- if (inherits(formula, "formula")) {
    vapply(reformulas::findbars(formula), function(b) paste(deparse(b[[3]]), collapse = ""), "")
  }
  groups <- strsplit(gsub("[[:space:]]", "", groups), "@", fixed = TRUE)
  groups <- groups[order(-lengths(groups))]
  candidates <- as.character(unlist(groups))
  if (!any(lengths(groups) > 1)) candidates <- candidates[order(!endsWith(candidates, "__"))]
  candidates <- intersect(sub("__$", "", candidates), names(data))
  choose.var <- function(value, default, other) {
    if (!is.null(value)) return(value)
    if (default %in% names(data)) return(default)
    setdiff(candidates, c(other, "obs"))[1]
  }
  sp <- choose.var(sp.var, "sp", if (is.null(site.var) && "site" %in% names(data)) "site" else site.var)
  site <- choose.var(site.var, "site", sp)
  if (is.na(sp) || is.na(site)) {
    phyr_abort("The variables of the species and the sites are not clear from the random terms: give their ",
               "names, e.g. sp.var = \"species\", site.var = \"plot\".")
  }
  c(sp = sp, site = site)
}

#' Visualize random terms of communityPGLMMs
#' 
#' Plot variance-cov matrix of random terms; also it is optional to simulate and 
#' visualize data based on these var-cov matrices. The input can be a communityPGLMM
#' model (by setting argument \code{x}). If no model has been fitted, you can also specify
#' data, formula, and family, etc. without actually fitting the model, which will
#' save time.
#' 
#' @rdname pglmm-plot-re
#' @inheritParams pglmm
#' @inheritParams plot_data
#' @param tree,tree_site Defunct: give the phylogenies in
#'   \code{cov_ranef}, e.g. \code{cov_ranef = list(sp = tree, site = tree_site)}.
#' @param x A fitted model with class communityPGLMM (it can also be given as the first
#'   argument).
#' @param show.image Whether to show the images of random effects.
#' @param show.sim.image Whether to show the images of simulated site by sp matrix. 
#'   This can be useful to see how the phylogenetic information were included.
#' @param add.tree.sp Whether to add a phylogeny of species at the top of the 
#'   simulated site by sp matrix plot, default is TRUE. Needs the package
#'   latticeExtra; ignored when no image is shown (`show.image = FALSE` and
#'   `show.sim.image = FALSE`).
#' @param add.tree.site Whether to add a phylogeny of sites at the right of the 
#'   simulated site by sp matrix plot, default is FALSE. As `add.tree.sp`.
#' @param tree.panel.space The number of lines between the phylogeny and 
#'   the matrix plot, if add.tree is TRUE.
#' @param title.space The number of lines between the title and the matrix plot, if add.tree is TRUE.
#' @param tree.size The height of the phylogeny to be plotted (number of lines), if add.tree is TRUE.
#' @param ... Additional arguments for \code{Matrix::image()} or \code{lattice::levelplot()}. 
#'   Common ones are:
#'   - \code{useAbs} whether to use absolute values of the matrix; if no negative values, 
#'     this will be set to TRUE if not specified. When \code{useAbs = TRUE} the color scheme
#'      will be black-white, otherwise, it will be red/blue. 
#'   - \code{colorkey} whether to draw the scale legend at the right side of each plot?
#' @return A list, returned invisibly, with the covariance matrices and simulated site by species matrices.
#'  Individual plots are saved as \code{plt_re_list} and \code{plt_sim_list}. If \code{show.image} or 
#'  \code{show.sim.image} is TRUE, the corresponding final plot (\code{plt_re_all_in_one} or 
#'  \code{plt_sim_all_in_one}) can be saved as external file using \code{ggplot2::ggsave} as 
#'  it is a grid object.
#' @aliases pglmm_plot_re
#' @examples
#' dat <- data.frame(
#'   site = rep(rownames(comm_a), times = ncol(comm_a)),
#'   sp = rep(colnames(comm_a), each = nrow(comm_a)),
#'   freq = unlist(comm_a, use.names = FALSE)
#' )
#' phy <- ape::keep.tip(phylotree, unique(dat$sp))
#' # the covariance matrices of the random terms, as images
#' if (requireNamespace("gridExtra", quietly = TRUE)) {
#'   pglmm_plot_ranef(freq ~ 1 + (1 | sp__) + (1 | site) + (1 | sp__@site),
#'     data = dat, cov_ranef = list(sp = phy), show.image = TRUE, show.sim.image = FALSE)
#' }
#' @export
pglmm_plot_ranef <- function(
  formula = NULL, data = NULL, family = "gaussian", 
  sp.var = "sp", site.var = "site",
  tree = NULL, tree_site = NULL, repulsion = FALSE, x = NULL, 
  show.image = TRUE, show.sim.image = FALSE, random.effects = NULL, 
  add.tree.sp = TRUE, add.tree.site = FALSE, cov_ranef = NULL,
  tree.panel.space = 0.5, title.space = 5, tree.size = 3, ...) {
  pglmm_defunct_tree(tree, tree_site)

  # a fitted model given as the first argument
  if (inherits(formula, "communityPGLMM") && is.null(x)) {
    x <- formula
    formula <- NULL
  }
  
  if (inherits(x, "pglmm_compare")) {
    phyr_abort("pglmm_plot_ranef() is for community data (species and sites); the covariance ",
               "matrix of a pglmm_compare() model is in its element vcv.phy.")
  }
  # the phylogenies are drawn only on the images
  if (!show.image && !show.sim.image) {
    add.tree.sp <- FALSE
    add.tree.site <- FALSE
  }
  pglmm_need_pkgs(c(if (show.image || show.sim.image) "gridExtra",
                    if (add.tree.sp || add.tree.site) "latticeExtra"), "pglmm_plot_ranef")
  cov_ranef_update <- NULL
  formula.given <- if (is.null(x)) formula else if (is.null(x$formula_original)) x$formula else x$formula_original
  if(!is.null(x)){ # model input
    random.effects <- x$random.effects
    formula <- x$formula
    data <- x$data
    cov_ranef_update = x$cov_ranef
    if (any(vapply(random.effects, function(r) !length(r) || (length(r) >= 3 && is.null(r[[3]])),
                   TRUE))) {
      # models fitted with sparse = TRUE or method = "Laplace" (and bayesian
      # fits with sparse = TRUE, which keep only the names of the terms) do not
      # keep the covariance matrices of their random terms: built as the dense
      # code does
      dense.re <- pglmm_dense_random_effects(x)
      random.effects <- dense.re$random.effects
      cov_ranef_update <- dense.re$cov_ranef_updated
    }
  } else {
    if (is.null(random.effects)) {
      dense.re <- prep_dat_pglmm(formula = formula, data = data, cov_ranef,
                           repulsion = repulsion, family = family)
      random.effects <- dense.re$random.effects
      formula <- dense.re$formula
      cov_ranef_update <- dense.re$cov_ranef_updated 
    } else {
      # in case users prepared their own list of re
      names(random.effects) <- paste0("re_", 1:length(random.effects))
      # sp <- data$sp
      # site <- data$site
    }
  }
  
  plot.vars <- pglmm_plot_vars(formula.given, data, if (!missing(sp.var)) sp.var,
                               if (!missing(site.var)) site.var)
  sp.var <- plot.vars[["sp"]]
  site.var <- plot.vars[["site"]]
  sp.site <- data.frame(sp = as.factor(data[[sp.var]]), site = as.factor(data[[site.var]]))
  n.sp <- nlevels(sp.site$sp)
  nsite <- nlevels(sp.site$site)
  
  n.re <- length(random.effects)
  vcv <- vector("list", length = n.re)
  for (i in 1:n.re) {
    design <- get_design_matrix(formula = formula, data = data,
                            random.effects = random.effects[i])
    if (design$q.nonNested == 1) {
      vcv[[i]] <- t(crossprod(design$Zt))  # why? it is already a symmetric matrix.
    }
    if (design$q.Nested == 1) {
      vcv[[i]] <- t(design$nested[[1]])
    }
    # row.names(vcv[[i]]) = data$sp # because data already re-arranged
    # colnames(vcv[[i]]) = data$site
  }
  names(vcv) <- names(random.effects)
  
  n_col <- ceiling(length(vcv)^0.5)
  n_row <- (length(vcv) - 1) %/% n_col + 1
  
  plots = vector("list", length = n.re)
  names(plots) = names(random.effects)
  if(nrow(data) <= 200){ # tick marks at edge of each site
    for (i in 1:n.re) {
      plots[[i]] = image(vcv[[i]], main = names(vcv)[i], ylab = "", xlab = "", sub = "",
                      scales = list(x = list(at = n.sp * (1:nsite)), 
                                    y = list(at = n.sp * (1:nsite))), ...)
    }
  } else { # even tick marks
    for (i in 1:n.re) {
      plots[[i]] = image(vcv[[i]], main = names(vcv)[i], ylab = "", xlab = "", sub = "", ...)
    }
  }
  
  if (show.image) {
    do.call(gridExtra::grid.arrange, c(plots, ncol = n_col, nrow = n_row))
    pl_re_all = do.call(gridExtra::arrangeGrob, c(plots, ncol = n_col, nrow = n_row))
  }
  
  # models with random.effects given by the user, or without phylogenies (NA,
  # NULL or an empty list)
  has.cov <- is.list(cov_ranef_update) && length(cov_ranef_update) > 0
  if (!has.cov) {
    add.tree.sp = FALSE
    add.tree.site = FALSE
  }
  
  if (add.tree.sp) {
    tree <- cov_ranef_update[[sp.var]]
    clust <- pglmm_plot_hclust(tree, "species")
    add.tree.sp <- !is.null(clust)
  }
  if (add.tree.site) {
    hc_site <- pglmm_plot_hclust(cov_ranef_update[[site.var]], "site")
    add.tree.site <- !is.null(hc_site)
  }
  
  # simulated data
  sim <- vector("list", length = n.re)
  for(i in 1:n.re){
    Y <- array(rmvnorm_cov(as.matrix(vcv[[i]]), 1))
    dat.sim = data.frame(site = sp.site$site, sp = sp.site$sp, Y = Y)
    # (one image of the species and sites: the first observation of each pair)
    dat.sim <- dat.sim[!duplicated(dat.sim[c("site", "sp")]), ]
    Y.mat <- reshape(data = dat.sim, timevar = "sp", idvar = "site", direction = "wide", sep = "")
    row.names(Y.mat) = Y.mat$site
    Y.mat$site = NULL
    names(Y.mat) = gsub(pattern = "^Y", replacement = "", names(Y.mat))
    sim[[i]] <- as(as.matrix(Y.mat), "denseMatrix")
    # reorder data to match cov matrix (or the tips as drawn beside the images)
    if (has.cov) {
      sp.levels <- if (add.tree.sp) clust$labels[clust$order] else pglmm_plot_labels(cov_ranef_update[[sp.var]])
      if (all(names(Y.mat) %in% sp.levels)) sim[[i]] <- sim[[i]][, sp.levels, drop = FALSE]
      # bipartite problems
      site.levels <- if (add.tree.site) hc_site$labels[hc_site$order] else pglmm_plot_labels(cov_ranef_update[[site.var]])
      if (all(rownames(Y.mat) %in% site.levels)) sim[[i]] <- sim[[i]][site.levels, , drop = FALSE]
    }
  }
  names(sim) <- names(random.effects)
  
  # the phylogenies, beside the images
  dendrogram <- function(d, side) {
    list(fun = latticeExtra::dendrogramGrob,
         args = list(x = d, side = side, size = tree.size))
  }
  # (the first site is at the top of the images, and the first tip of a
  # dendrogram on the right at the bottom)
  legends <- c(if (add.tree.sp) list(top = dendrogram(as.dendrogram(clust), "top")),
               if (add.tree.site) list(right = dendrogram(rev(as.dendrogram(hc_site)), "right")))
  with.tree <- if (length(legends)) list(scales = list(tck = c(1, 0)), legend = legends)
  # (the color key is on the right by default, the side of the phylogeny of the
  # sites, which was an error)
  if (add.tree.site && is.null(list(...)$colorkey)) with.tree$colorkey <- list(space = "left")
  pl_sim <- lapply(seq_len(n.re), function(i) {
    do.call(image, c(list(sim[[i]], main = names(sim)[i],
                          ylab = ifelse(site.var == "site", "Site", site.var),
                          xlab = ifelse(sp.var == "sp", "Species", sp.var), sub = ""),
                     with.tree, list(...)))
  })
  names(pl_sim) <- names(random.effects)
  
  if (show.sim.image) {
    if((add.tree.site | add.tree.sp) & length(random.effects) > 6){
      phyr_inform("Too many random terms to show, consider turn off phylogeny via \n `add.tree.sp = FALSE` and `add.tree.site = FALSE`")
    }
    
    if(add.tree.sp & !add.tree.site){
      # plot to device
      do.call(gridExtra::grid.arrange, 
              c(lapply(pl_sim, update, 
                       par.settings = list(layout.heights = list(key.top = tree.panel.space,
                                                                 main = title.space))), 
                ncol = n_col, nrow = n_row))
      # output so can be saved later
      pl_sim_all = do.call(gridExtra::arrangeGrob, 
                           c(lapply(pl_sim, update, 
                                    par.settings = list(layout.heights = list(key.top = tree.panel.space, 
                                                                              main = title.space))), 
                             ncol = n_col, nrow = n_row))
    } else {
      do.call(gridExtra::grid.arrange, c(pl_sim, ncol = n_col, nrow = n_row))
      pl_sim_all = do.call(gridExtra::arrangeGrob, c(pl_sim, ncol = n_col, nrow = n_row))
    }
  }
  
  invisible(c(
    list(vcv = lapply(vcv, as.matrix), sim = lapply(sim, as.matrix), tree = tree),
    if (show.image) list(plt_re_all_in_one = pl_re_all),
    if (show.sim.image) list(plt_sim_all_in_one = pl_sim_all),
    list(plt_re_list = plots, plt_sim_list = pl_sim)
  ))
}

#' @export
#' @rdname pglmm-plot-re
#' @aliases pglmm_plot_ranef
pglmm_plot_re <- pglmm_plot_ranef

# The hclust object of a phylogeny, for its dendrogram beside the images of
# pglmm_plot_ranef() (tips moved to the same depth when the phylogeny is not
# ultrametric); NULL with a warning for other objects (covariance matrices)
pglmm_plot_hclust <- function(tree, what) {
  if (!inherits(tree, "phylo")) {
    phyr_warn("Tree of ", what, " is not a phylogeny, skipped")
    return(NULL)
  }
  if (!ape::is.ultrametric(tree)) {
    tip.depth <- ape::node.depth.edgelength(tree)[seq_len(ape::Ntip(tree))]
    tip.edge <- match(seq_len(ape::Ntip(tree)), tree$edge[, 2])
    tree$edge.length[tip.edge] <- tree$edge.length[tip.edge] + max(tip.depth) - tip.depth
  }
  ape::as.hclust.phylo(tree)
}

# The labels of a phylogeny or covariance matrix (NULL for other objects)
pglmm_plot_labels <- function(x) if (inherits(x, "phylo")) x$tip.label else rownames(x)
