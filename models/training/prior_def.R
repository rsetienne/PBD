# The prior and the window of the PBD_NN training: ONE place, read by sim_task.R, merge_stream.R, validate_prod.R and ml_task.R.
# Change it here only (and then simulate and train again).
#
# Version 2 of the networks (v1: b, b_g, b_i from 1 to 100, lambda from 0.1 to 100, 10 to 500 tips; see results_v1/).
#
# Every rate (per crown age; the trees are simulated with crown age 1) has a LOGNORMAL prior, independent of the others.  [L, U] is its central 95% interval:
#       meanlog = ln(sqrt(U * L)),   sdlog = ln(U / L) / 3.92
# model "full":    b_g, b_i, lambda, mu_g, mu_i    (b_g and b_i independent, with the same prior)
# model "equal_b": b, lambda, mu_g, mu_i           (b = b_g = b_i)
prior_of <- function(model) PBD:::pbd_nn_lognormal_prior(model,
  L = c(b_g = 0.1, b_i = 0.1, b = 0.1, lambda = 0.001, mu_g = 0.01, mu_i = 0.01)[PBD:::pbd_nn_par_names[[model]]],
  U = c(b_g = 100, b_i = 100, b = 100, lambda = 100,   mu_g = 10,   mu_i = 10)[PBD:::pbd_nn_par_names[[model]]])
prior_draw <- function(pr) { x <- exp(stats::rnorm(length(pr$meanlog), pr$meanlog, pr$sdlog)); names(x) <- pr$par; x }

# The window of the data (a statement about the trees, not about the rates):
MIN_TIPS     <- 10L        # trees with fewer tips are thrown away
MAX_TIPS     <- 1000L      # trees with more tips are thrown away (the summary statistics of a tree of 1,000 tips take about 2.5 s)
# How the simulation saves time (pbd_sim_fast; none of these changes which trees are accepted, see README.md):
SPECIES_STOP <- 2000       # a crown lineage is not simulated further once it has more than this many species alive (or once its incipient lineages are
                           # bound to found more than 3 x MAX_TIPS species); whether the conditioning would have repeated the attempt is decided exactly
MAX_LINEAGES <- 3e7        # emergency brake: a draw is given up when more lineages than this are alive (memory: about 55 bytes per lineage, 1.7 GB);
                           # such draws are counted and stored (seed, rates) in the pool files
TIME_LIMIT   <- 300        # a draw is given up after this many seconds of CPU time (counted and stored as well)
SAMPLING     <- "random"   # one random extant member represents every species (pbd_sim_fast(sampling = ...); "oldest" and "youngest" are possible)
COND         <- "sampled"  # both crown lineages must have a representative, so that the root of the tree is the crown
