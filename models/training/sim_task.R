# One simulation task of the PBD_NN training.
#   Rscript sim_task.R <full|equal_b> <number of accepted trees> <first seed> <output .rds> <keep trees: 0|1>
# For every draw: the rates are drawn from the prior (prior_def.R), a tree is simulated with crown age 1 (pbd_sim_fast) and kept if it has MIN_TIPS
# to MAX_TIPS tips; then its summary statistics (pbd_nn_features) are computed.  Draws given up (emergency brake on the number of lineages, time limit,
# no surviving clade) are counted and their seeds and rates stored (bad).  The seed of every draw is stored: set.seed(seed), prior_draw() and
# pbd_sim_fast() regenerate the tree.  With keep trees = 1 (the check task) the branching times of every tree are stored too (for maximum likelihood).
suppressMessages(library(PBD))
a <- commandArgs(TRUE); model <- a[1]; nacc <- as.integer(a[2]); seed0 <- as.integer(a[3]); outfile <- a[4]; keep <- a[5] == "1"
seeds_per_task <- as.numeric(Sys.getenv("SEEDS_PER_TASK", "1000000"))
source("prior_def.R")
pr <- prior_of(model); D <- length(pr$par); fn <- pbd_nn_feature_names()
M <- matrix(NA_real_, nacc, 1 + D + 5 + length(fn)); colnames(M) <- c("seed", pr$par, "tips", "n_good", "n_incipient", "tries", "secs", fn)
brts <- if (keep) vector("list", nacc) else NULL
i <- 0; k <- 0; cnt <- c(small = 0, large = 0, many_species = 0, many_lineages = 0, no_survival = 0, time_limit = 0, nonfinite = 0)
bad <- list(); big_retries <- 0; early_rejects <- 0; early_violations <- 0; t00 <- Sys.time()
while (k < nacc) {
  i <- i + 1; if (i > seeds_per_task) stop("this task needs more than ", seeds_per_task, " seeds: increase SEEDS_PER_TASK in config.sh (and the seed bases)")
  seed <- seed0 + i; set.seed(seed); th <- prior_draw(pr)
  t1 <- Sys.time()
  s <- pbd_sim_fast(PBD:::pbd_nn_sim_pars(th, model), age = 1, sampling = SAMPLING, cond = COND, max_lineages = MAX_LINEAGES,
                    max_species = MAX_TIPS, species_stop = SPECIES_STOP, maxtries = 1e5, time_limit = TIME_LIMIT)
  big_retries <- big_retries + s$big_retries; early_rejects <- early_rejects + s$early_rejects; early_violations <- early_violations + s$early_violations
  if (s$status != "ok") {
    j <- switch(s$status, "too many species" = "many_species", "too many lineages" = "many_lineages", "time limit" = "time_limit", "no_survival")
    cnt[j] <- cnt[j] + 1
    if (j != "many_species") bad[[length(bad) + 1]] <- c(seed = seed, th, status = j, secs = as.numeric(difftime(Sys.time(), t1, units = "secs")))
    next
  }
  if (s$n_species < MIN_TIPS) { cnt["small"] <- cnt["small"] + 1; next }
  if (s$n_species > MAX_TIPS) { cnt["large"] <- cnt["large"] + 1; next }
  f <- tryCatch(pbd_nn_features(s$tree), error = function(e) rep(NA_real_, length(fn)))
  if (any(!is.finite(f))) { cnt["nonfinite"] <- cnt["nonfinite"] + 1; bad[[length(bad) + 1]] <- c(seed = seed, th, status = "nonfinite"); next }
  k <- k + 1
  M[k, ] <- c(seed, th, s$n_species, s$n_good, s$n_incipient, s$tries, as.numeric(difftime(Sys.time(), t1, units = "secs")), f)
  if (keep) brts[[k]] <- as.numeric(ape::branching.times(s$tree))
  if (k %% 5000 == 0) cat(model, k, "accepted,", round(as.numeric(difftime(Sys.time(), t00, units = "mins")), 1), "min\n", file = stderr())
}
res <- list(model = model, M = M, brts = brts, draws = i, counts = cnt, bad = bad, big_retries = big_retries, early_rejects = early_rejects, early_violations = early_violations, secs = as.numeric(difftime(Sys.time(), t00, units = "secs")), seed0 = seed0,
            treestats_version = as.character(packageVersion("treestats")), pbd_version = as.character(packageVersion("PBD")))
saveRDS(res, outfile)
cat(model, ": accepted", nacc, " draws", i, " ", paste(names(cnt), cnt, sep = " ", collapse = ", "), " seconds", round(res$secs), "\n")
