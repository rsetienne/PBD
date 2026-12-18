#' Function to simulate the protracted speciation process
#'
#' Simulating the protracted speciation process using the Doob-Gillespie
#' algorithm. This function differs from pbd_sim_cpp that 1) it does not
#' require that the speciation-initiation rate is the same for good and
#' incipient species, and 2) that it simulates the exact protracted speciation
#' process, and not the approximation made by the coalescent point process.
#' This function provides also the conversion to the approximation as output.
#'
#'
#' @param pars Vector of parameters: \cr \cr \code{pars[1]} corresponds to b_1,
#' the speciation-initiation rate of good species \cr \code{pars[2]}
#' corresponds to la_1, the speciation-completion rate \cr \code{pars[3]}
#' corresponds to b_2, the speciation-initiation rate of incipient species \cr
#' \code{pars[4]} corresponds to mu_1, the extinction rate of good species \cr
#' \code{pars[5]} corresponds to mu_2, the extinction rate of incipient species
#' \cr \cr
#' \code{pars[2] = Inf} gives the model without protractedness: an
#' incipient species completes speciation at the moment it is initiated, so
#' the process is the constant-rate birth-death process with speciation rate
#' b_1 and extinction rate mu_1 (b_2 and mu_2 play no role). Every lineage
#' is then a species of its own, and the trees of the result have no
#' incipient parts.
#' @param age Sets the age for the simulation
#' @param soc Sets whether this age is the stem (1) or crown (2) age
#' @param plotit Sets whether the various trees produced by the function should
#' be plotted or not
#' @param plot_style How \code{plotit} draws the incipient parts of
#' \code{igtree.extinct} and \code{igtree.extant}: \code{"black-gray"}
#' (default), \code{"solid-dashed"} or \code{"black-red"} (see
#' \code{\link{pbd_plot_tree}})
#' @param limitsize Sets a maximum to the number of incipient + good species
#' that are created during the simulation; if exceeded, the simulation is
#' aborted and removed.
#' @param maxtries Maximum number of attempts per starting lineage. An error
#'   is raised when a surviving lineage meeting the conditioning and size
#'   requirements cannot be simulated within this limit.
#' @param add_shortest_and_longest If \code{TRUE}, also return the sampled
#'   trees \code{stree_shortest} and \code{stree_longest} and their lineage
#'   tables \code{sL_shortest} and \code{sL_longest}. Default is \code{FALSE}.
#' @details For \code{shortest} and \code{longest}, each extant lineage is
#' scored by the distance along the tree to its nearest extant lineage of a
#' different species, before choosing representatives. The \code{shortest}
#' rule selects the lineage with the smallest such distance within each
#' species, and \code{longest} selects the lineage with the largest. Only
#' lineages alive at the end of the simulation enter the comparison.
#' Ties are resolved by choosing the lowest lineage ID (column 1 of
#' \code{L}). Both rules choose
#' that same representative if only one species survives. The choices are
#' made separately for each species and do not optimize the total branch
#' length of the resulting tree.
#' @return \item{out}{ A list with the following elements: \cr \cr \code{tree}
#' is the tree of extant species in phylo format \cr \code{stree_random} is a
#' tree with one random sample per species in phylo format \cr
#' \code{stree_oldest} is a tree with the oldest sample per species in phylo
#' format \cr \code{stree_youngest} is a tree with the youngest sample per
#' species in phylo format \cr \code{L} is a matrix of all events in the
#' simulation where \cr - the first column is the incipient-level label of a
#' species \cr - the second column is the incipient-level label of the parent
#' of the species \cr - the third column is the time at which a species is born
#' as incipient species\cr - the fourth column is the time of
#' speciation-completion of the species \cr If the fourth element equals -1,
#' then the species is still incipient.  - the fifth column is the time of
#' extinction of the species \cr If the fifth element equals -1, then the
#' species is still extant.  - The sixth column is the species-level label of
#' the species \cr \code{sL_random} is a matrix like L but for
#' \code{stree_random} \cr \code{sL_oldest} is a matrix like L but for
#' \code{stree_oldest} \cr \code{sL_youngest} is a matrix like L but for
#' \code{stree_youngest} \cr \code{igtree.extinct} is the tree in simmap format
#' with incipient and good flags and including extinct species \cr
#' \code{igtree.extant} is the tree in simmap format with incipient and good
#' flags without extinct species (both of class \code{c("pbd_tree", "simmap",
#' "phylo")}: \code{plot()} draws them with \code{\link{pbd_plot_tree}}) \cr \code{recontree} is the reconstructed tree
#' in phylo format, reconstructed using the approximation in Lambert et al.
#' 2014 \cr \code{reconL} is the matrix corresponding to \code{recontree} \cr
#' \code{L0} is a matrix where the crown age is at 0; for internal use only \cr
#' When \code{add_shortest_and_longest = TRUE}, \code{stree_shortest} and
#' \code{stree_longest} are \code{phylo} trees with one representative per
#' extant species. \code{sL_shortest} and \code{sL_longest} are their
#' corresponding lineage tables, in the same format as \code{sL_random}. A
#' lineage is a selected representative if its extinction time (column 5)
#' is \code{-1}.
#' }
#' @author Rampal S. Etienne
#' @seealso \code{\link{pbd_sim_cpp}}
#' @keywords models
#' @examples
#'  pbd_sim(c(0.2,1,0.2,0.1,0.1),15)
#' @export pbd_sim
pbd_sim <- function(pars,
                   age,
                   soc = 2,
                   plotit = FALSE,
                   limitsize = Inf,
                   add_shortest_and_longest = FALSE,
                   plot_style = c("black-gray", "solid-dashed", "black-red"),
                   maxtries = 1e5)
{
plot_style <- match.arg(plot_style)
if (!is.numeric(age) || length(age) != 1L || !is.finite(age) || age <= 0) {
   stop("age must be one finite, positive number", call. = FALSE)
}
if (length(soc) != 1L || !soc %in% c(1, 2)) {
   stop("soc must be 1 (stem) or 2 (crown)", call. = FALSE)
}
if (!is.numeric(limitsize) || length(limitsize) != 1L ||
    is.na(limitsize) || limitsize < 1) {
   stop("limitsize must be at least one", call. = FALSE)
}
if (!is.numeric(maxtries) || length(maxtries) != 1L || !is.finite(maxtries) ||
    maxtries < 1 || maxtries != floor(maxtries)) {
   stop("maxtries must be a positive whole number", call. = FALSE)
}
if(length(pars) < 5 || any(is.na(pars[1:5])) || any(pars[1:5] < 0))
{
   stop("pars must hold 5 rates >= 0: b_1, la_1, b_2, mu_1, mu_2")
}
if(any(is.infinite(pars[c(1,3,4,5)])))
{
   stop("only the speciation-completion rate pars[2] can be Inf")
}
la1 <- pars[1]
la2 <- pars[2]
if (soc == 2 && la2 == 0) {
   stop("crown conditioning requires a positive speciation-completion rate",
        call. = FALSE)
}
la3 <- pars[3]
mu1 <- pars[4]
mu2 <- pars[5]
# la2 = Inf: no protractedness. An incipient species completes speciation at once (at its initiation), so there are
# never incipient species: a good species gives rise to a new good species at rate la1 and goes extinct at rate mu1.
instant <- is.infinite(la2)
event_rates <- function(Ng, Ni) c(la1*Ng, mu1*Ng, if(instant) 0 else la2*Ni, la3*Ni, mu2*Ni)

i <- 1
tries <- 0
while(i <= soc)
{
   if (tries >= maxtries) {
      stop("could not simulate starting lineage ", i, " within ", maxtries,
           " attempts under the requested conditioning and size limit", call. = FALSE)
   }
   tries <- tries + 1
   t <- 0
   if(i == 1)
   {
      id1 <- 0
      id <- id1 + 1
      Sid1 <- 0
      Sid <- 1
      sg <- id
      si <- NULL
      L <- t(as.matrix(c(id,0,-1e-10,t,-1,1)))
   }
   if(i == 2)
   {
      id <- id1 + 1
      Sid <- Sid1
      sg <- NULL
      si <- -id
      L <- t(as.matrix(c(id,1,t,-1,-1,1)))
      if(instant)
      {
         # the second crown lineage completes speciation at once: a new species
         Sid <- Sid + 1
         L[1,4] <- t
         L[1,6] <- Sid
         sg <- id
         si <- NULL
      }
   }

   Ng <- length(sg)
   Ni <- length(si)
   rates <- event_rates(Ng,Ni)
   if(sum(rates) != 0) {
     t <- t + stats::rexp(n = 1, rate = sum(rates))
   } else {
     t <- age
   }

   while(t < age)
   {
      event <- DDD::sample2(1:5,size = 1,prob = rates)
      if(event == 1)
      {
          parent <- as.numeric(DDD::sample2(sg,1))
          id <- id + 1
          if(instant)
          {
             # the new incipient species completes speciation at once
             Sid <- Sid + 1
             L <- rbind(L,c(id,parent,t,t,-1,Sid))
             sg <- c(sg,id)
             Ng <- Ng + 1
          } else {
             L <- rbind(L,c(id,parent,t,-1,-1,L[abs(parent) - id1,6]))
             si <- c(si,-id)
             Ni <- Ni + 1
          }
      }
      if(event == 2)
      {
          todie <- as.numeric(DDD::sample2(sg,1))
          L[todie - id1,5] <- t
          sg <- sg[-which(sg == todie)]
          Ng <- Ng - 1
      }
      if(event == 3)
      {
          tocomplete <- abs(as.numeric(DDD::sample2(si,1)))
          L[tocomplete - id1,4] <- t
          Sid <- Sid + 1
          L[tocomplete - id1,6] <- Sid
          sg <- c(sg,tocomplete)
          si <- si[-which(abs(si) == tocomplete)]
          Ng <- Ng + 1
          Ni <- Ni - 1
      }
      if(event == 4)
      {
          parent <- as.numeric(DDD::sample2(si,1))
          id <- id + 1
          L <- rbind(L,c(id,parent,t,-1,-1,L[abs(parent) - id1,6]))
          si <- c(si,-id)
          Ni <- Ni + 1
      }
      if(event == 5)
      {
          todie <- abs(as.numeric(DDD::sample2(si,1)))
          L[todie - id1,5] <- t
          si <- si[-which(abs(si) == todie)]
          Ni <- Ni - 1
      }
      if(Ng + Ni > limitsize)
      {
        # abort this lineage: it is simulated again. Emptying sg and si as
        # well makes sure that checkgood() rejects an aborted second crown
        # lineage (before, it was accepted, cut off at the time the limit
        # was exceeded, with its lineages extended to the present).
        Ni <- 0
        Ng <- 0
        sg <- NULL
        si <- NULL
      }
      rates <- event_rates(Ng,Ni)
      if(sum(rates) != 0) {
        t <- t + stats::rexp(n = 1, rate = sum(rates))
      } else {
        t <- age
      }
   }
   if(i == 1)
   {
       if((Ng + Ni) > 0)
       {
           i <- i + 1
           tries <- 0
           L1 <- L
           id1 <- id
           Sid1 <- Sid
           si1 <- si
           sg1 <- sg
       }
   } else {
   if(i == 2)
   {
       if(checkgood(L,si,sg) == 1)
       {
           i <- i + 1
           L2 <- L
           si2 <- si
           sg2 <- sg
       }
   }}
}
L <- L1
if(soc == 2)
{
    L <- rbind(L1,L2)
}
L0 <- L
absL <- L
absL[,2] <- abs(L[,2])
trans <- NULL
igtree.extinct <- phytools::read.simmap(text = detphy(absL,age,ig = T,dropextinct = F))
igtree.extant <- phytools::read.simmap(text = detphy(absL,age,ig = T,dropextinct = T))
class(igtree.extinct) <- c("pbd_tree", setdiff(class(igtree.extinct), "pbd_tree"))
class(igtree.extant) <- c("pbd_tree", setdiff(class(igtree.extant), "pbd_tree"))
tree <- ape::as.phylo(ape::read.tree(text = detphy(absL,age)))

# Random sampling
sL_random <- sampletree(absL, age, samplemethod = "random")
stree_random <- ape::as.phylo(ape::read.tree(text = detphy(sL_random, age)))
# Sampling the oldest
sL_oldest <- sampletree(absL, age, samplemethod = "oldest")
stree_oldest <- ape::as.phylo(ape::read.tree(text = detphy(sL_oldest, age)))
# Sampling the youngest
sL_youngest <- sampletree(absL, age, samplemethod = "youngest")
stree_youngest <- ape::as.phylo(ape::read.tree(text = detphy(sL_youngest, age)))

sL_random[, 3:5][which(sL_random[, 3:5] == -1)] <- age + 1
sL_random[, 3:5] <- age - sL_random[, 3:5]
sL_random <- sL_random[order(sL_random[, 1]), , drop = FALSE]
sL_oldest[, 3:5][which(sL_oldest[, 3:5] == -1)] <- age + 1
sL_oldest[, 3:5] <- age - sL_oldest[, 3:5]
sL_oldest <- sL_oldest[order(sL_oldest[, 1]), , drop = FALSE]
sL_youngest[, 3:5][which(sL_youngest[, 3:5] == -1)] <- age + 1
sL_youngest[, 3:5] <- age - sL_youngest[, 3:5]
sL_youngest <- sL_youngest[order(sL_youngest[, 1]), , drop = FALSE]

#sL = sampletree(absL,age)
#stree = as.phylo(read.tree(text = detphy(sL,age)))
#sL[,3:5][which(sL[,3:5] == -1)] = age + 1
#sL[,3:5] = age - sL[,3:5]
#sL = sL[order(sL[,1]),]

#rbrts = sort(age - pbd_sim_step2a(L)[[1]])
reconL <- pbd_reconstruct(L0)
recontree <- ape::as.phylo(ape::read.tree(text = detphy(reconL,age)))
L[,3:5][which(L[,3:5] == -1)] <- age + 1
L[,3:5] <- age - L[,3:5]
L <- L[order(L[,1]),,drop = FALSE]
#reducL = cbind(L[,3],abs(L[,2:1]),L[,5],L[,4],L[,6])
#fulltree = L2phylo2(reducL,dropextinct = F)
reconL[,3:5][which(reconL[,3:5] == -1)] <- age + 1
reconL[,3:5] <- age - reconL[,3:5]
reconL <- reconL[order(reconL[,1]),,drop = FALSE]

if(plotit == TRUE)
{
   graphics::par(mfrow = c(3,3))
   pbd_plot_tree(igtree.extinct, style = plot_style)
   pbd_plot_tree(igtree.extant, style = plot_style)
   graphics::plot(tree, edge.width = 2, font = 1, label.offset = 0.1, cex = 1.0)
   graphics::plot(stree_random, edge.width = 2, font = 1, label.offset = 0.1, cex = 1.0)
   graphics::plot(stree_oldest, edge.width = 2, font = 1, label.offset = 0.1, cex = 1.0)
   graphics::plot(stree_youngest, edge.width = 2, font = 1, label.offset = 0.1, cex = 1.0)
   graphics::plot(recontree, edge.width = 2, font = 1, label.offset = 0.1, cex = 1.0)
   graphics::par(mfrow = c(1,1))
}

Ltreeslist <- list(tree = tree,stree_random = stree_random,stree_oldest = stree_oldest,stree_youngest = stree_youngest,L = L,sL_random = sL_random,sL_oldest = sL_oldest,sL_youngest = sL_youngest,igtree.extinct = igtree.extinct,igtree.extant = igtree.extant,recontree = recontree,reconL = reconL,L0 = L0)
if (add_shortest_and_longest == TRUE) {
  sampled_trees <- list()
  sampled_tables <- list()
  for (method in c("shortest", "longest")) {
    sampled <- sampletree(absL, age, samplemethod = method)
    sampled_trees[[paste0("stree_", method)]] <- ape::as.phylo(
      ape::read.tree(text = detphy(sampled, age))
    )
    times <- sampled[, 3:5, drop = FALSE]
    sampled[, 3:5] <- ifelse(times == -1, -1, age - times)
    sampled_tables[[paste0("sL_", method)]] <- sampled[order(sampled[, 1]), , drop = FALSE]
  }
  Ltreeslist <- c(Ltreeslist, sampled_trees, sampled_tables)
}
return(Ltreeslist)
}
