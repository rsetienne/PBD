#' Fast simulation of the protracted speciation process, returning the
#' tree of sampled species
#'
#' Simulates the same process as \code{\link{pbd_sim}} (the exact protracted
#' speciation process, in which the speciation-initiation rates of good and of
#' incipient species can differ), but in C++ and only up to the tree of one
#' representative per extant species. It is many times faster than
#' \code{pbd_sim} and is the simulator of the training trees of
#' \code{\link{PBD_NN}}.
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
#' Otherwise the whole crown is simulated again.
#' \code{"pbd_sim"}: the conditioning of \code{pbd_sim}: the first crown
#' lineage survives, and the second has an extant member of a species that
#' arose in it; each crown lineage is simulated again on its own. The tree of
#' the representatives can then have a root younger than \code{age} (when all
#' members of species 1 that were chosen are in the second crown lineage); its
#' root edge is then the time from the crown to its root.
#'
#' @param pars Vector of 5 rates, in the order of \code{pbd_sim}:
#'   \code{pars[1]} = b_g, speciation-initiation rate of good species;
#'   \code{pars[2]} = la, speciation-completion rate;
#'   \code{pars[3]} = b_i, speciation-initiation rate of incipient species;
#'   \code{pars[4]} = mu_g, extinction rate of good species;
#'   \code{pars[5]} = mu_i, extinction rate of incipient species.
#' @param age Crown age.
#' @param sampling \code{"random"}, \code{"oldest"} or \code{"youngest"}.
#' @param cond \code{"sampled"} or \code{"pbd_sim"} (see Details).
#' @param max_lineages The simulation stops (status \code{"too many lineages"})
#'   as soon as more lineages (good and incipient) are alive, or more than 25
#'   times as many lineages have been born (a limit on the memory).
#' @param max_species The simulation stops (status \code{"too many species"})
#'   as soon as more species are alive.
#' @param maxtries Largest number of simulations of a crown lineage before
#'   giving up (status \code{"no surviving clade"}).
#' @param time_limit CPU time limit in seconds (status \code{"time limit"};
#'   0 for none).
#' @param return_L Also return the table of all lineages.
#' @return A list: \code{status} (\code{"ok"} or why the simulation was
#'   stopped), \code{tries}, and if the status is \code{"ok"}: \code{tree}
#'   (class \code{phylo}, tips at the present, root edge from the crown to the
#'   root), \code{n_species} (number of tips), \code{n_good} and
#'   \code{n_incipient} (extant good and incipient lineages),
#'   \code{tip_lineage} (the lineage, a row of \code{L}, that every tip
#'   represents); with
#'   \code{return_L}: \code{L}, a matrix with a row per lineage: id, parent
#'   (negative if the parent was incipient at the birth), birth time,
#'   completion time (-1 if never), extinction time (-1 if extant), species
#'   label, crown lineage (1 or 2); times from the crown forward.
#' @seealso \code{\link{pbd_sim}}, \code{\link{PBD_NN}}
#' @examples
#' set.seed(1)
#' s <- pbd_sim_fast(c(2, 1, 1, 0.2, 0.2), age = 3)
#' s$status
#' s$tree
#' @export pbd_sim_fast
pbd_sim_fast <- function(pars,
                         age,
                         sampling = c("random", "oldest", "youngest"),
                         cond = c("sampled", "pbd_sim"),
                         max_lineages = 1e5,
                         max_species = Inf,
                         maxtries = 1e5,
                         time_limit = 60,
                         return_L = FALSE) {
  sampling <- match.arg(sampling)
  cond <- match.arg(cond)
  if (length(pars) != 5 || any(!is.finite(pars)) || any(pars < 0)) {
    stop("pars must be 5 finite rates >= 0: b_g, la, b_i, mu_g, mu_i")
  }
  if (length(age) != 1 || !is.finite(age) || age <= 0) stop("age must be a positive number")
  s <- pbd_sim_fast_cpp(as.numeric(pars), as.numeric(age),
                        match(cond, c("sampled", "pbd_sim")) - 1L,
                        match(sampling, c("random", "oldest", "youngest")) - 1L,
                        as.numeric(max_lineages), as.numeric(max_species),
                        as.numeric(maxtries), as.numeric(time_limit), isTRUE(return_L))
  if (s$status == "ok") {
    s$tip_lineage <- s$tree$tip_lineage
    s$tree <- pbd_fast_tree_to_phylo(s$tree)
  }
  if (!is.null(s$L)) {
    colnames(s$L) <- c("id", "parent", "birth", "completion", "extinction", "species", "crown_lineage")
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
