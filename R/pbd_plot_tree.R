# the styles of pbd_plot_tree(): colour and line type of the good ("g") and incipient ("i") parts of the edges
pbd_plot_styles <- list(
  "black-gray"   = list(col = c(g = "black", i = "gray"),  lty = c(g = 1, i = 1)),
  "solid-dashed" = list(col = c(g = "black", i = "black"), lty = c(g = 1, i = 2)),
  "black-red"    = list(col = c(g = "black", i = "red"),   lty = c(g = 1, i = 1))
)

#' Plot a tree with its good and incipient parts
#'
#' Plots a tree whose edges are mapped to the states good (\code{"g"}) and
#' incipient (\code{"i"}), such as the tree of all lineages of
#' \code{\link{pbd_sim_fast}} (\code{full_tree}) or the trees
#' \code{igtree.extinct} and \code{igtree.extant} of \code{\link{pbd_sim}},
#' with the incipient parts drawn in gray, dashed or red. \code{plot()} of these
#' trees calls this function.
#'
#' The tree is drawn as a phylogram from left (root) to right (present). The
#' vertical line from a node to a daughter edge has the style of the start of
#' that edge: a daughter lineage starts as an incipient species. A tree without
#' a mapping (an ordinary \code{phylo} tree) is drawn in the style of good
#' species.
#'
#' @param tree A tree of class \code{phylo} with the element \code{maps} of a
#'   \code{simmap} tree (a named vector of durations per edge, from the parent
#'   to the child, with names \code{"g"} and \code{"i"}).
#' @param x The same, for \code{plot()}.
#' @param style \code{"black-gray"} (default: good black, incipient gray),
#'   \code{"solid-dashed"} (good solid, incipient dashed, both black) or
#'   \code{"black-red"} (good black, incipient red).
#' @param col,lty Colours and line types that replace those of \code{style},
#'   as named vectors, for example \code{col = c(i = "blue")} or
#'   \code{lty = c(i = 3)}.
#' @param lwd Line width.
#' @param show.tip.label Show the names of the tips (default: only for trees
#'   of at most 100 tips).
#' @param legend Add a legend (good, incipient) in the top left corner, in a
#'   band above the tree that is kept free for it (unless \code{y.lim} is
#'   given).
#' @param ... Passed to \code{ape::plot.phylo()}, for example \code{cex},
#'   \code{root.edge}, \code{x.lim} or \code{main} (only the default type
#'   \code{"phylogram"} and direction \code{"rightwards"} are possible).
#' @return Invisibly, the colours and line types used (a list with \code{col}
#'   and \code{lty}).
#' @seealso \code{\link{pbd_sim_fast}}, \code{\link{pbd_sim}}
#' @examples
#' set.seed(2)
#' s <- pbd_sim_fast(c(1, 0.5, 1, 0.3, 0.3), age = 3, full_tree = TRUE)
#' oldpar <- graphics::par(mfrow = c(1, 3))
#' pbd_plot_tree(s$full_tree)                            # good black, incipient gray
#' pbd_plot_tree(s$full_tree, style = "solid-dashed")    # incipient dashed
#' plot(s$full_tree, style = "black-red", legend = TRUE) # the same function
#' graphics::par(oldpar)
#' @export
pbd_plot_tree <- function(tree,
                          style = c("black-gray", "solid-dashed", "black-red"),
                          col = NULL,
                          lty = NULL,
                          lwd = 2,
                          show.tip.label = ape::Ntip(tree) <= 100,
                          legend = FALSE,
                          ...) {
  if (!inherits(tree, "phylo")) stop("tree must be of class 'phylo', for example full_tree of pbd_sim_fast() or igtree.extinct of pbd_sim()")
  style <- match.arg(style)
  st <- pbd_plot_styles[[style]]
  for (a in c("col", "lty")) {
    v <- get(a)
    if (is.null(v)) next
    if (is.null(names(v)) || !all(names(v) %in% c("g", "i"))) stop(a, " must be a named vector with names \"g\" and/or \"i\"")
    st[[a]][names(v)] <- v
  }
  dots <- list(...)
  if (!is.null(dots$type) && dots$type != "phylogram") stop("only type = \"phylogram\" is possible")
  if (!is.null(dots$direction) && dots$direction != "rightwards") stop("only direction = \"rightwards\" is possible")
  E <- tree$edge
  maps <- tree$maps
  if (is.null(maps)) {
    el <- if (is.null(tree$edge.length)) rep(1, nrow(E)) else tree$edge.length
    maps <- lapply(el, function(x) c(g = x))
  }
  if (length(maps) != nrow(E)) stop("tree$maps must have one element per edge")
  states <- unique(unlist(lapply(maps, names)))
  if (!all(states %in% c("g", "i"))) stop("the edges must be mapped to the states \"g\" and \"i\" (found: ", paste(states, collapse = ", "), ")")
  # with a legend: room for it above the tree
  if (isTRUE(legend) && is.null(dots$y.lim)) {
    nt <- length(tree$tip.label)
    dots$y.lim <- c(1, nt + max(2, 0.1 * nt))
  }
  # draw the tree without edges (for the layout and the tip labels), then the edges
  phy <- list(edge = E, edge.length = tree$edge.length, Nnode = tree$Nnode, tip.label = tree$tip.label, root.edge = tree$root.edge)
  class(phy) <- "phylo"
  do.call(ape::plot.phylo, c(list(x = phy, edge.color = "transparent", show.tip.label = show.tip.label), dots))
  lp <- get("last_plot.phylo", envir = ape::.PlotPhyloEnv)
  xx <- lp$xx; yy <- lp$yy
  n <- lengths(maps)
  e <- rep(seq_len(nrow(E)), n)                                 # one horizontal segment per mapped part
  p <- E[e, 1]; ch <- E[e, 2]
  dur <- unlist(maps, use.names = FALSE); s <- unlist(lapply(maps, names), use.names = FALSE)
  tot <- rep(vapply(maps, sum, 0), n)
  span <- xx[ch] - xx[p]
  frac_end <- ifelse(tot > 0, stats::ave(dur, e, FUN = cumsum) / tot, 1)
  frac_start <- frac_end - ifelse(tot > 0, dur / tot, 1)
  first <- !duplicated(e)
  # vertical lines: from the node to the start of each daughter edge, in the style of that start
  graphics::segments(xx[p[first]], yy[p[first]], xx[p[first]], yy[ch[first]], col = st$col[s[first]], lty = st$lty[s[first]], lwd = lwd)
  graphics::segments(xx[p] + frac_start * span, yy[ch], xx[p] + frac_end * span, yy[ch], col = st$col[s], lty = st$lty[s], lwd = lwd)
  if (isTRUE(dots$root.edge) && !is.null(tree$root.edge) && tree$root.edge > 0) {
    r <- ape::Ntip(tree) + 1L
    s0 <- s[first][match(r, p[first])]
    graphics::segments(xx[r] - tree$root.edge, yy[r], xx[r], yy[r], col = st$col[s0], lty = st$lty[s0], lwd = lwd)
  }
  if (isTRUE(legend)) {
    graphics::legend("topleft", legend = c("good", "incipient"), col = st$col[c("g", "i")], lty = st$lty[c("g", "i")],
                     lwd = lwd, bty = "n", inset = c(0.01, 0), horiz = TRUE, seg.len = 2.5)
  }
  invisible(st)
}

#' @rdname pbd_plot_tree
#' @export
plot.pbd_tree <- function(x, style = c("black-gray", "solid-dashed", "black-red"), ...) {
  pbd_plot_tree(x, style = style, ...)
}
