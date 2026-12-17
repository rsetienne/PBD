#' Fast simulation of the protracted speciation process, returning the
#' tree of sampled species
#'
#' Simulates the same process as \code{\link{pbd_sim}} (the exact protracted
#' speciation process, in which the speciation-initiation rates of good and of
#' incipient species can differ), but in C++ and only up to the tree of one
#' representative per extant species. It is many times faster than
#' \code{pbd_sim} and is the simulator of the training trees of
#' \code{\link{PBD_NN}}. On request it also returns the full tree of all
#' lineages, extinct ones included.
#'
#' The process starts at the crown age with two lineages, as in
#' \code{pbd_sim}: a good species and an incipient daughter of it, both of
#' species 1. A good species initiates an incipient species at rate b_g and goes
#' extinct at rate mu_g; an incipient species completes speciation at rate la
#' (and becomes a good species of a new species), initiates an incipient species
#' at rate b_i and goes extinct at rate mu_i. A daughter belongs to the species
#' of its parent at its birth.
#'
#' Every extant species is represented by one of its extant members
#' (\code{sampling}: a random one, the oldest or the youngest, as
#' \code{samplemethod} of \code{pbd_sim}), and the tree of these
#' representatives is returned.
#'
#' Conditioning (\code{cond}):
#' \code{"sampled"} (default): both crown lineages must have a representative,
#' so that the root of the tree is the crown (at \code{age} before the present).
#' The second crown lineage is simulated again until it has extant lineages;
#' if the representatives fail the condition, both crown lineages are
#' simulated again.
#' \code{"pbd_sim"}: the conditioning of \code{pbd_sim}: the first crown
#' lineage survives, and the second has an extant member of a species that
#' arose in it; each crown lineage is simulated again on its own. The tree of
#' the representatives can then have a root younger than \code{age} (when all
#' members of species 1 that were chosen are in the second crown lineage); its
#' root edge is then the time from the crown to its root.
#'
#' Memory: by default only the lineages that are alive or are ancestors of
#' living lineages are kept, so the memory grows with the number of living
#' lineages (about 50 bytes each), not with the number of lineages ever born.
#' With \code{full_tree = TRUE} or \code{return_L = TRUE} all lineages are kept
#' (the tree of all lineages and the table \code{L} need them); the simulation
#' then stops with an error if more than \code{max_full} lineages are born.
#'
#' Limits: the number of lineages is not limited unless \code{max_lineages} is
#' set. A simulation whose sampled tree would have more than
#' \code{max_species} tips ends with status \code{"too many species"}. To save
#' time, a crown lineage is not simulated further once it has more than
#' \code{species_stop} species alive: it is then taken to end with more than
#' \code{max_species} species. Whether such an attempt would have been
#' simulated again because of the conditioning (the other crown lineage has
#' only members of species 1, and the representative of species 1 is not one
#' of them) is decided exactly, by drawing the members of species 1 that the
#' stopped crown lineage would have at the present from their exact
#' distribution; only an attempt that would have been accepted ends with
#' status \code{"too many species"}. With the default \code{species_stop = 2 *
#' max_species}, a crown lineage with more than twice as many species as
#' wanted is practically certain to end with more than \code{max_species}
#' species.
#'
#' Early rejection (\code{cond = "sampled"}, \code{sampling = "random"}): when
#' the first crown lineage has only members of species 1, an attempt is
#' accepted only if the representative of species 1 is one of them, which is
#' unlikely when the second crown lineage has many members of species 1. Once
#' it has at least 10,000 of them, the attempt goes on only with a probability
#' q, a bound of that chance (otherwise it is repeated at once), and at the end
#' the representative of species 1 is put in the first crown lineage with its
#' exact probability divided by q. This changes nothing in the distribution of
#' the trees and saves the simulation of many large crown lineages that would
#' be thrown away.
#'
#' For a given seed, a simulation that ends with status \code{"ok"} without an
#' early stop or early rejection gives the same tree as \code{pbd_sim_fast} of
#' PBD 1.7 (which had neither), and the same tree with and without
#' \code{full_tree}. So with \code{early_reject = FALSE} and no limits (the
#' default limits), every tree of PBD 1.7 is made again from its seed; with the
#' early rejection, only those trees differ whose second crown lineage reached
#' 10,000 members of species 1 while the first had only members of species 1.
#'
#' @param pars Vector of 5 rates, in the order of \code{pbd_sim}:
#'   \code{pars[1]} = b_g, speciation-initiation rate of good species;
#'   \code{pars[2]} = la, speciation-completion rate;
#'   \code{pars[3]} = b_i, speciation-initiation rate of incipient species;
#'   \code{pars[4]} = mu_g, extinction rate of good species;
#'   \code{pars[5]} = mu_i, extinction rate of incipient species.
#'   \code{pars[2] = Inf} gives the model without protractedness: an incipient
#'   species completes speciation at its initiation, so the process is the
#'   constant-rate birth-death process with speciation rate b_g and extinction
#'   rate mu_g (b_i and mu_i play no role), and every lineage is a species of
#'   its own.
#' @param age Crown age.
#' @param sampling \code{"random"}, \code{"oldest"} or \code{"youngest"}.
#' @param cond \code{"sampled"} or \code{"pbd_sim"} (see Details).
#' @param max_lineages Emergency brake: the simulation stops (status
#'   \code{"too many lineages"}) as soon as more lineages (good and incipient,
#'   both crown lineages together) are alive. \code{Inf} (default): no limit.
#' @param max_species Largest number of tips of interest: a simulation whose
#'   tree would have more tips ends with status \code{"too many species"} (see
#'   Details). \code{Inf} (default): no limit.
#' @param species_stop A crown lineage is not simulated further once it has more
#'   than this number of species alive (see Details). Must be at least
#'   \code{max_species}.
#' @param maxtries Largest number of simulations of a crown lineage before
#'   giving up (status \code{"no surviving clade"}).
#' @param time_limit CPU time limit in seconds (status \code{"time limit"};
#'   0 or \code{Inf} for none).
#' @param full_tree Also return the tree of all lineages, extinct ones included
#'   (\code{full_tree}, see Value).
#' @param return_L Also return the table of all lineages (\code{L}).
#' @param max_full With \code{full_tree} or \code{return_L}: the simulation
#'   stops with an error when more lineages are born (to protect the memory:
#'   about 0.5 kilobyte per lineage with \code{full_tree}).
#' @param early_reject Use the early rejection (see Details; only for
#'   \code{cond = "sampled"} and \code{sampling = "random"}). It never changes
#'   the distribution of the trees; \code{FALSE} gives the trees of PBD 1.7 for
#'   the same seeds.
#' @param plotit Plot the tree of all lineages (with \code{\link{pbd_plot_tree}})
#'   and the sampled tree (implies \code{full_tree = TRUE}).
#' @param plot_style How \code{plotit} draws the incipient parts of the tree of
#'   all lineages: \code{"black-gray"} (default), \code{"solid-dashed"} or
#'   \code{"black-red"} (see \code{\link{pbd_plot_tree}}).
#' @return A list: \code{status} (\code{"ok"} or why the simulation was
#'   stopped), \code{tries}, \code{n_stored} (lineages kept in memory at the
#'   end), \code{big_retries} (attempts that had a crown lineage with more than
#'   \code{species_stop} species and were simulated again because of the
#'   conditioning), \code{early_rejects} (attempts repeated by the early
#'   rejection), \code{early_violations} (times the bound of the early rejection
#'   failed; never seen, and then the tree is drawn with a slightly wrong
#'   probability), and if the status is \code{"ok"}: \code{tree} (class \code{phylo},
#'   tips at the present, root edge from the crown to the root),
#'   \code{n_species} (number of tips), \code{n_good} and \code{n_incipient}
#'   (extant good and incipient lineages), \code{tip_lineage} (the number of
#'   the lineage, in order of birth, that every tip represents: its row of
#'   \code{L}); with \code{full_tree}: \code{full_tree}, the tree of all
#'   lineages (class \code{c("pbd_tree", "simmap", "phylo")} with the incipient
#'   (\code{"i"}) and good (\code{"g"}) parts of the edges, like
#'   \code{igtree.extinct} of \code{pbd_sim}; tips named
#'   \code{S<species>-<species>-<lineage>}, extinct lineages end at their
#'   extinction; \code{plot()} draws it with \code{\link{pbd_plot_tree}}); with \code{return_L}: \code{L}, a matrix
#'   with a row per lineage: id, parent (negative if the parent was incipient
#'   at the birth), birth time, completion time (-1 if never), extinction time
#'   (-1 if extant), species label, crown lineage (1 or 2); times from the
#'   crown forward.
#' @seealso \code{\link{pbd_sim}}, \code{\link{PBD_NN}}, \code{\link{pbd_plot_tree}}
#' @examples
#' set.seed(1)
#' s <- pbd_sim_fast(c(2, 1, 1, 0.2, 0.2), age = 3)
#' s$status
#' s$tree
#' # the tree of all lineages, extinct ones included
#' set.seed(2)
#' s <- pbd_sim_fast(c(1, 0.5, 1, 0.3, 0.3), age = 3, full_tree = TRUE)
#' s$full_tree
#' plot(s$full_tree)                          # incipient parts gray
#' plot(s$full_tree, style = "solid-dashed")  # incipient parts dashed
#' @export pbd_sim_fast
pbd_sim_fast <- function(pars,
                         age,
                         sampling = c("random", "oldest", "youngest"),
                         cond = c("sampled", "pbd_sim"),
                         max_lineages = Inf,
                         max_species = Inf,
                         species_stop = 2 * max_species,
                         maxtries = 1e5,
                         time_limit = 60,
                         full_tree = FALSE,
                         return_L = FALSE,
                         max_full = 2e6,
                         early_reject = TRUE,
                         plotit = FALSE,
                         plot_style = c("black-gray", "solid-dashed", "black-red")) {
  sampling <- match.arg(sampling)
  cond <- match.arg(cond)
  plot_style <- match.arg(plot_style)
  if (length(pars) != 5 || any(is.na(pars)) || any(pars < 0) || any(!is.finite(pars[-2]))) {
    stop("pars must be 5 rates >= 0: b_g, la, b_i, mu_g, mu_i (only la can be Inf)")
  }
  if (length(age) != 1 || !is.finite(age) || age <= 0) stop("age must be a positive number")
  for (a in c("max_lineages", "max_species", "species_stop", "max_full")) {
    v <- get(a)
    if (length(v) != 1 || is.na(v) || v < 1) stop(a, " must be a number >= 1 (or Inf)")
  }
  if (species_stop < max_species) stop("species_stop must be at least max_species")
  if (isTRUE(plotit)) full_tree <- TRUE
  full <- isTRUE(full_tree) || isTRUE(return_L)
  s <- pbd_sim_fast_cpp(as.numeric(pars), as.numeric(age),
                        match(cond, c("sampled", "pbd_sim")) - 1L,
                        match(sampling, c("random", "oldest", "youngest")) - 1L,
                        as.numeric(max_lineages), as.numeric(max_species), as.numeric(species_stop),
                        as.numeric(maxtries), as.numeric(time_limit), full, as.numeric(max_full),
                        full, full && isTRUE(full_tree), FALSE, isTRUE(early_reject))
  if (s$status == "ok") {
    s$tip_lineage <- s$tree$tip_lineage
    s$tree <- pbd_fast_tree_to_phylo(s$tree)
  }
  if (!is.null(s$L)) {
    colnames(s$L) <- c("id", "parent", "birth", "completion", "extinction", "species", "crown_lineage")
    if (!is.null(s$full_tree)) s$full_tree <- pbd_fast_full_tree_to_simmap(s$full_tree, s$L)
    if (!isTRUE(return_L)) s$L <- NULL
  }
  if (isTRUE(plotit) && s$status == "ok") {
    op <- graphics::par(mfrow = c(1, 2))
    on.exit(graphics::par(op))
    pbd_plot_tree(s$full_tree, style = plot_style, show.tip.label = FALSE)
    graphics::plot(s$tree, edge.width = 2, show.tip.label = FALSE, root.edge = TRUE)
  }
  s
}

# the tree list of pbd_sim_fast_cpp() as an ape phylo object (cladewise order)
pbd_fast_tree_to_phylo <- function(tr) {
  n <- tr$n_tips
  if (n == 1) {
    phy <- list(edge = matrix(c(2L, 1L), 1, 2), edge.length = 0, Nnode = 1L, tip.label = "t1",
                root.edge = tr$root_time)
  } else {
    phy <- list(edge = tr$edge, edge.length = tr$edge.length, Nnode = as.integer(tr$Nnode),
                tip.label = paste0("t", seq_len(n)), root.edge = tr$root_time)
  }
  class(phy) <- "phylo"
  attr(phy, "order") <- "cladewise"
  phy
}

# the tree of all lineages of pbd_sim_fast_cpp() as a simmap tree: every edge is mapped to the states
# "i" (incipient: before the completion of its lineage) and "g" (good: after it)
pbd_fast_full_tree_to_simmap <- function(tr, L) {
  len <- tr$edge.length
  start <- tr$edge_start
  comp <- L[tr$edge_lineage, "completion"]
  g <- ifelse(comp < 0, 0, pmin(pmax(start + len - comp, 0), len))
  i <- len - g
  maps <- vector("list", length(len))
  only_i <- g <= 0; only_g <- i <= 0 & !only_i; both <- !only_i & !only_g
  maps[only_i] <- lapply(len[only_i], function(x) c(i = x))
  maps[only_g] <- lapply(len[only_g], function(x) c(g = x))
  maps[both] <- mapply(function(a, b) c(i = a, g = b), i[both], g[both], SIMPLIFY = FALSE)
  lin <- tr$tip_lineage
  phy <- list(edge = tr$edge, edge.length = len, Nnode = as.integer(tr$Nnode),
              tip.label = paste0("S", L[lin, "species"], "-", L[lin, "species"], "-", lin),
              root.edge = tr$root_time, maps = maps,
              mapped.edge = cbind(g = g, i = i))
  rownames(phy$mapped.edge) <- paste(tr$edge[, 1], tr$edge[, 2], sep = ",")
  class(phy) <- c("pbd_tree", "simmap", "phylo")
  attr(phy, "order") <- "cladewise"
  phy
}
