# The prior and the window of the PBD_NN training: ONE place, read by sim_task.R, merge_stream.R, validate_prod.R and ml_task.R.
# Change it here only (and then simulate and train again).
#
# Every rate (per crown age; the trees are simulated with crown age 1) has a LOGNORMAL prior, independent of the others.  [L, U] is its central 95% interval:
#       meanlog = ln(sqrt(U * L)),   sdlog = ln(U / L) / 3.92
# model "full":    b_g, b_i, lambda, mu_g, mu_i    (b_g and b_i independent, with the same prior)
# model "equal_b": b, lambda, mu_g, mu_i           (b = b_g = b_i)
prior_of <- function(model) PBD:::pbd_nn_lognormal_prior(model,
  L = c(b_g = 1,   b_i = 1,   b = 1,   lambda = 0.1, mu_g = 0.01, mu_i = 0.01)[PBD:::pbd_nn_par_names[[model]]],
  U = c(b_g = 100, b_i = 100, b = 100, lambda = 100, mu_g = 10,   mu_i = 10)[PBD:::pbd_nn_par_names[[model]]])
prior_draw <- function(pr) { x <- exp(stats::rnorm(length(pr$meanlog), pr$meanlog, pr$sdlog)); names(x) <- pr$par; x }

# The window of the data (a statement about the trees, not about the rates):
MIN_TIPS     <- 10L        # trees with fewer tips are thrown away
MAX_TIPS     <- 500L       # trees with more tips are thrown away (the summary statistics of a tree of 1,000 tips take 5 s)
MAX_SPECIES  <- 1000       # a simulation is stopped as soon as more than this many species are alive (twice the window)
MAX_LINEAGES <- 2e5        # ... or more than this many lineages (good + incipient). Checked: of 29 draws of 1,500 that reached this limit, none ended
                           # within the window when they were simulated again with a limit of 3 million (they all passed 1,000 species)
SAMPLING     <- "random"   # one random extant member represents every species (pbd_sim_fast(sampling = ...); "oldest" and "youngest" are possible)
COND         <- "sampled"  # both crown lineages must have a representative, so that the root of the tree is the crown
