# the oldest treestats that computes all statistics of the networks under their names (1.71.10 added mean_inv_branch_dist,
# 1.71.13 renamed blum to sshape in calc_all_stats()); keep in step with Suggests in DESCRIPTION
pbd_nn_min_treestats <- "1.71.13"

#' Summary statistics of a tree for the neural network of PBD_NN
#'
#' Computes the summary statistics of a reconstructed tree that are the input
#' of \code{\link{PBD_NN}}: all statistics of the package \pkg{treestats}
#' (\code{treestats::calc_all_stats()}, see Janzen & Etienne 2024) of the tree
#' scaled to a crown age of 1, except the crown age and the tree height (which
#' are then 1), each transformed with \code{sign(x) * log(1 + abs(x))}. It needs
#' \pkg{treestats} 1.71.13 or newer (older versions do not compute
#' \code{mean_inv_branch_dist} and call \code{sshape} \code{blum}); the networks
#' were trained with \pkg{treestats} 1.71.13.
#'
#' The tree is scaled to a crown age of 1, so the statistics do not depend on
#' the time unit; the parameters that \code{PBD_NN} estimates are per crown age
#' and are converted to your time unit afterwards.
#'
#' @param phy An ultrametric, binary, rooted tree of class \code{phylo} with at
#'   least 4 tips (or a Newick string). A root edge is ignored. Small
#'   deviations from ultrametricity (rounding in a Newick file, up to a
#'   relative 1e-3 of the crown age) are removed by adjusting the terminal
#'   branches; larger ones are an error.
#' @param stat_names The names of the statistics, in the order of the input of
#'   the network (default: \code{pbd_nn_feature_names()}).
#' @return A named numeric vector with one value per statistic (69 with
#'   \pkg{treestats} 1.71), with attributes \code{crown_age} (of the tree
#'   before scaling) and \code{n_tips}.
#' @references Janzen, T. & Etienne, R.S. (2024). Phylogenetic tree
#'   statistics: a systematic overview using the new R package 'treestats'.
#'   Molecular Phylogenetics and Evolution 200: 108168.
#'   doi:10.1016/j.ympev.2024.108168
#' @seealso \code{\link{PBD_NN}}
#' @examples
#' \donttest{
#' if (requireNamespace("treestats", quietly = TRUE)) {
#'   set.seed(1)
#'   s <- pbd_sim_fast(c(3, 2, 3, 0.3, 0.3), age = 1)
#'   f <- pbd_nn_features(s$tree)
#'   head(f)
#' }
#' }
#' @export pbd_nn_features
pbd_nn_features <- function(phy, stat_names = pbd_nn_feature_names()) {
  if (!requireNamespace("treestats", quietly = TRUE)) {
    stop("pbd_nn_features() needs the package 'treestats' (install.packages(\"treestats\"))")
  }
  if (utils::packageVersion("treestats") < pbd_nn_min_treestats) {
    stop("pbd_nn_features() and PBD_NN() need treestats ", pbd_nn_min_treestats, " or newer; you have ",
         as.character(utils::packageVersion("treestats")), ". Update it with install.packages(\"treestats\")", call. = FALSE)
  }
  phy <- pbd_nn_prepare_tree(phy)
  crown_age <- attr(phy, "crown_age")
  s <- treestats::calc_all_stats(phy, normalize = FALSE)
  missing_stats <- setdiff(stat_names, names(s))
  if (length(missing_stats) > 0) {
    stop("treestats ", as.character(utils::packageVersion("treestats")), " does not compute ",
         paste(missing_stats, collapse = ", "), ", which the network needs")
  }
  x <- as.numeric(s[stat_names])
  x <- sign(x) * log1p(abs(x))
  names(x) <- stat_names
  attr(x, "crown_age") <- crown_age
  attr(x, "n_tips") <- length(phy$tip.label)
  x
}

#' @rdname pbd_nn_features
#' @export pbd_nn_feature_names
pbd_nn_feature_names <- function() {
  # all statistics of treestats::list_statistics() (treestats 1.71: 71) but the
  # crown age and the tree height, which are 1 for a tree scaled to crown age 1
  c("area_per_pair", "average_leaf_depth", "avg_ladder", "avg_vert_depth", "b1", "b2",
    "beta", "cherries", "colless", "colless_corr", "colless_quad", "diameter",
    "double_cherries", "eigen_centrality", "eigen_centralityW", "ew_colless", "four_prong",
    "gamma", "i_stat", "il_number", "imbalance_steps", "j_one", "j_stat",
    "laplace_spectrum_a", "laplace_spectrum_e", "laplace_spectrum_g", "laplace_spectrum_p",
    "max_adj", "max_betweenness", "max_closeness", "max_closenessW", "max_del_width",
    "max_depth", "max_ladder", "max_laplace", "max_width", "mean_branch_length",
    "mean_branch_length_ext", "mean_branch_length_int", "mean_inv_branch_dist", "min_adj",
    "min_laplace", "mntd", "mpd", "mw_over_md", "nltt_base", "number_of_lineages",
    "phylogenetic_div", "pigot_rho", "pitchforks", "psv", "rogers", "root_imbalance",
    "rquartet", "sackin", "sshape", "stairs", "stairs2", "symmetry_nodes", "tot_coph",
    "tot_internal_path", "tot_path", "treeness", "var_branch_length",
    "var_branch_length_ext", "var_branch_length_int", "var_depth", "vpd", "wiener")
}

# A tree for the features: phylo, binary, rooted, ultrametric (small deviations
# are removed), without root edge, scaled to crown age 1 (attribute crown_age).
pbd_nn_prepare_tree <- function(phy, tol = 1e-3) {
  if (is.character(phy)) phy <- ape::read.tree(text = phy)
  if (!inherits(phy, "phylo")) stop("the tree must be of class 'phylo' or a Newick string")
  if (is.null(phy$edge.length)) stop("the tree has no branch lengths")
  if (!ape::is.rooted(phy)) stop("the tree must be rooted")
  if (!ape::is.binary(phy)) stop("the tree must be binary (no polytomies)")
  n <- length(phy$tip.label)
  if (n < 4) stop("the tree must have at least 4 tips")
  phy$root.edge <- NULL
  depth <- ape::node.depth.edgelength(phy)
  crown_age <- max(depth[1:n])
  if (!(crown_age > 0)) stop("the crown age must be positive")
  dev <- crown_age - depth[1:n]
  if (max(dev) > tol * crown_age) {
    stop("the tree is not ultrametric: a tip is ", signif(max(dev) / crown_age, 3),
         " crown ages from the present")
  }
  if (max(dev) > 0) {
    term <- match(1:n, phy$edge[, 2])
    phy$edge.length[term] <- phy$edge.length[term] + dev
  }
  phy$edge.length <- phy$edge.length / crown_age
  attr(phy, "crown_age") <- crown_age
  phy
}
