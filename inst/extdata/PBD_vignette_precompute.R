# PBD_vignette_precompute.R
#
# Makes the file PBD_vignette_results.rds that the vignette "PBD_NN" reads.
# The vignette would need the trained neural networks (which are not in the package) and would take long to build (maximum likelihood, profile
# likelihoods, Markov chain Monte Carlo) if it did these computations itself.  Everything here is made by the functions of the package (and the
# package coda for the convergence diagnostics), with the seeds given below, so the file can be made again:
#
#   Rscript PBD_vignette_precompute.R <folder with PBD_NN_full_v2.rds and PBD_NN_equal_b_v2.rds> <output file> [folder results_v2 of the repository]
#
# (the model files are those of pbd_nn_download_model("full") and pbd_nn_download_model("equal_b"), version 2; the output file is
# PBD_vignette_results.rds; the third argument is the folder models/training/results_v2 of the repository, with the tables of the validation of the
# version 2 models).
# The environment variable PBD_VIGNETTE_CORES sets the number of processes (default 2; the results do not depend on it). With 2 cores the
# script takes about one hour.
args <- commandArgs(trailingOnly = TRUE)
model_dir <- args[1]
out_file <- if (length(args) >= 2) args[2] else "PBD_vignette_results.rds"
results_dir <- if (length(args) >= 3) args[3] else NA
cores <- as.integer(Sys.getenv("PBD_VIGNETTE_CORES", "2"))
quick <- Sys.getenv("PBD_VIGNETTE_QUICK") == "1"           # only for testing this script: few trees, short chains
suppressPackageStartupMessages(library(PBD))
stopifnot(requireNamespace("coda", quietly = TRUE), requireNamespace("treestats", quietly = TRUE), utils::packageVersion("treestats") >= "1.71.13")
files <- c(full = file.path(model_dir, "PBD_NN_full_v2.rds"), equal_b = file.path(model_dir, "PBD_NN_equal_b_v2.rds"))
stopifnot(all(file.exists(files)))
models <- lapply(files, readRDS)
t_start <- proc.time()[["elapsed"]]
say <- function(...) cat(sprintf("[%5.0f s] ", proc.time()[["elapsed"]] - t_start), ..., "\n", sep = "")

res <- list(info = list(PBD_version = as.character(packageVersion("PBD")), treestats_version = as.character(packageVersion("treestats")),
                        R_version = R.version.string, date = as.character(Sys.Date()), model_files = unname(basename(files)), quick = quick))

# ---- helpers ------------------------------------------------------------------------------------------------------------------------------
# pbd_loglik and pbd_ML use the rates in the order b, mu_1 (= mu_g), lambda_1 (= lambda), mu_2 (= mu_i); PBD_NN uses b, lambda, mu_g, mu_i.
loglik <- function(b, lambda, mu_g, mu_i, brts) {
  v <- tryCatch(suppressWarnings(pbd_loglik(c(b, mu_g, lambda, mu_i), pars2 = c(1, 1, 2, 0, "lsoda", 0, 0), brts = brts)), error = function(e) -Inf)
  if (is.finite(v)) v else -Inf
}
# maximum likelihood with all four rates free (exteq = 0), conditioned on the survival of the crown (cond = 1), from several starting values;
# the best fit is kept. A start fails if pbd_ML returns df = -1.
ml_best <- function(brts, starts, idparsfix = NULL, parsfix = NULL) {
  idopt <- setdiff(1:4, idparsfix); best <- NULL; t0 <- proc.time()[["elapsed"]]; won <- NA
  for (k in seq_along(starts)) {
    junk <- utils::capture.output(o <- tryCatch(suppressWarnings(
      pbd_ML(brts, initparsopt = starts[[k]][idopt], idparsopt = idopt, idparsfix = idparsfix, parsfix = parsfix, exteq = 0, cond = 1, btorph = 1,
             soc = 2, verbose = FALSE)), error = function(e) NULL))
    if (is.null(o) || o$df == -1 || !is.finite(o$loglik)) next
    if (is.null(best) || o$loglik > best$loglik) { best <- o; won <- names(starts)[k] }
  }
  if (is.null(best)) best <- data.frame(b = NA, mu_1 = NA, lambda_1 = NA, mu_2 = NA, loglik = NA, df = length(idopt), conv = NA)
  best$start <- won; best$seconds <- proc.time()[["elapsed"]] - t0
  best
}
ml_start <- function(b, mu_g, lambda, mu_i) c(b, mu_g, lambda, mu_i)        # in the order of pbd_ML
nn_median <- function(fit) stats::setNames(fit$summary$median, fit$summary$parameter)
nn_q <- function(fit, p) { s <- fit$summary[fit$summary$parameter == p, ]; c(median = s$median, lower = s$lower, upper = s$upper) }
# The posterior of the likelihood: random-walk Metropolis on the log rates per crown age, with the prior of the network (independent lognormal
# per crown age) and the likelihood of pbd_loglik (cond = 1, as the simulations of the training). The proposal covariance is that of the log
# posterior draws of the network, times 2.38^2 / 4; the chains start at random draws of the network.
lik_posterior <- function(brts, prior, nn_draws, n_iter, n_burn, n_chains, seed, thin = 1) {
  ca <- max(brts); pn <- prior$par
  lp <- function(th) {
    r <- exp(th) / ca
    ll <- loglik(r[["b"]], r[["lambda"]], r[["mu_g"]], r[["mu_i"]], brts)
    if (!is.finite(ll)) return(-Inf)
    ll + sum(stats::dnorm(th, prior$meanlog[pn], prior$sdlog[pn], log = TRUE))
  }
  L <- log(nn_draws[, pn]); R <- chol(2.38^2 / length(pn) * stats::cov(L))
  set.seed(seed); starts <- L[sample(nrow(L), n_chains), , drop = FALSE]
  t0 <- proc.time()[["elapsed"]]
  chains <- lapply(seq_len(n_chains), function(k) {
    set.seed(seed + k); th <- starts[k, ]; names(th) <- pn; cur <- lp(th); acc <- 0
    out <- matrix(NA_real_, n_iter, length(pn), dimnames = list(NULL, pn))
    for (i in seq_len(n_iter)) {
      prop <- th + drop(stats::rnorm(length(pn)) %*% R); names(prop) <- pn
      lpp <- lp(prop)
      if (log(stats::runif(1)) < lpp - cur) { th <- prop; cur <- lpp; acc <- acc + 1 }
      out[i, ] <- th
    }
    keep <- seq(n_burn + 1, n_iter, by = thin)
    structure(out[keep, , drop = FALSE], acc = acc / n_iter)
  })
  mc <- coda::mcmc.list(lapply(chains, coda::mcmc))
  draws <- exp(do.call(rbind, chains)) / ca                                    # per unit of time
  list(draws = draws, acceptance = sapply(chains, attr, "acc"), rhat = coda::gelman.diag(mc, autoburnin = FALSE)$psrf[, 1],
       ess = coda::effectiveSize(mc), n_iter = n_iter, n_burn = n_burn, n_chains = n_chains, thin = thin, seconds = proc.time()[["elapsed"]] - t0)
}
durspec_of <- function(b, lambda, mu_i) mapply(function(x, y, z) pbd_durspec_mean(c(x, y, z)), b, lambda, mu_i)

# ---- 1. a tree with equal speciation-initiation rates (b_g = b_i), the model of pbd_loglik and pbd_ML ---------------------------------------
# pbd_sim_fast takes the rates in the order of pbd_sim: b_g, lambda, b_i, mu_g, mu_i
pars1 <- c(b_g = 0.5, lambda = 0.3, b_i = 0.5, mu_g = 0.05, mu_i = 0.05)
set.seed(1)
sim1 <- pbd_sim_fast(pars1, age = 10)
tree1 <- sim1$tree
res$example1 <- list(pars = pars1, age = 10, seed = 1, newick = ape::write.tree(tree1), tips = length(tree1$tip.label),
                     n_good = sim1$n_good, n_incipient = sim1$n_incipient)

# maximum likelihood: all four rates of the likelihood free (b, mu_1 = mu_g, lambda_1 = lambda, mu_2 = mu_i), conditioned on survival
brts1 <- ape::branching.times(tree1)
t0 <- proc.time()[["elapsed"]]
junk <- utils::capture.output(ml1 <- pbd_ML(brts1, initparsopt = c(0.4, 0.1, 0.4, 0.1), idparsopt = 1:4, exteq = 0, cond = 1, btorph = 1, soc = 2, verbose = FALSE))
res$ml1 <- list(fit = ml1, seconds = proc.time()[["elapsed"]] - t0,
                durspec = pbd_durspec_mean(c(ml1$b, ml1$lambda_1, ml1$mu_2)),
                loglik_truth = pbd_loglik(c(0.5, 0.05, 0.3, 0.05), pars2 = c(1, 1, 2, 0, "lsoda", 0, 0), brts = brts1))
print(ml1)

# the two networks on the same tree
t0 <- proc.time()[["elapsed"]]
res$nn1_equal_b <- PBD_NN(tree1, type = "equal_b", model = files["equal_b"], seed = 1, n_draws = 2000)
res$nn1_seconds <- proc.time()[["elapsed"]] - t0
res$nn1_full <- PBD_NN(tree1, type = "full", model = files["full"], seed = 1, n_draws = 2000)
print(res$nn1_equal_b); print(res$nn1_full)
m1 <- nn_median(res$nn1_equal_b)
res$ml1$loglik_nn_median <- loglik(m1[["b"]], m1[["lambda"]], m1[["mu_g"]], m1[["mu_i"]], brts1)

# maximum likelihood started at the posterior medians of the network
t0 <- proc.time()[["elapsed"]]
junk <- utils::capture.output(ml1n <- pbd_ML(brts1, initparsopt = ml_start(m1[["b"]], m1[["mu_g"]], m1[["lambda"]], m1[["mu_i"]]), idparsopt = 1:4,
                                             exteq = 0, cond = 1, btorph = 1, soc = 2, verbose = FALSE))
res$ml1_nnstart <- list(fit = ml1n, seconds = proc.time()[["elapsed"]] - t0, durspec = pbd_durspec_mean(c(ml1n$b, ml1n$lambda_1, ml1n$mu_2)))
print(ml1n)

# the message of PBD_NN for a tree with fewer tips than the training window
set.seed(3); small <- ape::rcoal(6)
res$message_small_tree <- tryCatch(PBD_NN(small, type = "equal_b", model = files["equal_b"]), error = function(e) conditionMessage(e))
say("example 1 done")

# ---- 1b. profile likelihoods on tree 1 ------------------------------------------------------------------------------------------------------
# For every rate: the rate is fixed at the values of a grid and the other three are optimized with pbd_ML (idparsfix, parsfix), started at the
# maximum likelihood estimates and at the optimum of the previous grid value. For the mean duration of speciation: the completion rate is
# solved from (b, mu_i, duration) and the log-likelihood is maximized over b, mu_g and mu_i with optim (Nelder-Mead).
ngrid <- if (quick) 6 else 30
grids <- list(b = exp(seq(log(0.2), log(50), length.out = ngrid)), mu_g = exp(seq(log(1e-4), log(10), length.out = ngrid)),
              lambda = exp(seq(log(0.005), log(20), length.out = ngrid)), mu_i = exp(seq(log(1e-4), log(50), length.out = ngrid)))
mlp <- c(ml1$b, ml1$mu_1, ml1$lambda_1, ml1$mu_2)
prof <- do.call(rbind, parallel::mclapply(1:4, function(j) {
  prev <- mlp; out <- NULL
  for (v in grids[[j]]) {
    o <- ml_best(brts1, list(ml = replace(mlp, j, v), previous = replace(prev, j, v)), idparsfix = j, parsfix = v)
    p <- c(o$b, o$mu_1, o$lambda_1, o$mu_2); if (all(is.finite(p))) prev <- p
    out <- rbind(out, data.frame(parameter = c("b", "mu_g", "lambda", "mu_i")[j], value = v, loglik = o$loglik, conv = o$conv,
                                 b = p[1], lambda = p[3], mu_g = p[2], mu_i = p[4]))
  }
  out
}, mc.cores = cores))
ok <- is.finite(prof$b) & is.finite(prof$lambda) & is.finite(prof$mu_i)
prof$durspec <- NA_real_; prof$durspec[ok] <- durspec_of(prof$b[ok], prof$lambda[ok], prof$mu_i[ok])
lambda_for <- function(b, mu_i, d) {
  f <- function(x) pbd_durspec_mean(c(b, exp(x), mu_i)) - d
  r <- tryCatch(suppressWarnings(stats::uniroot(f, c(-30, 15), tol = 1e-10)$root), error = function(e) NA)   # warnings: f is infinite at a bracket end
  exp(r)
}
# The likelihood surface has several ridges, so the profile of the duration is searched thoroughly: for every duration on the grid, the
# log-likelihood is evaluated at all points of the four profiles above (with the completion rate solved for this duration), the 4 best are
# optimized, and then the optimum of every grid value is used as a start for its neighbours (sweeps up and down the grid).
nll_d <- function(x, d) { la <- lambda_for(exp(x[1]), exp(x[3]), d); if (!is.finite(la)) return(1e10); -loglik(exp(x[1]), la, exp(x[2]), exp(x[3]), brts1) }
cand <- unique(log(pmax(rbind(as.matrix(prof[is.finite(prof$loglik), c("b", "mu_g", "mu_i")]), c(ml1$b, ml1$mu_1, ml1$mu_2)), 1e-6)))
opt_d <- function(s0, d) stats::optim(s0, nll_d, d = d, control = list(maxit = 1000, reltol = 1e-10))
dgrid <- exp(seq(log(0.4), log(6), length.out = if (quick) 5 else 25))
best_d <- parallel::mclapply(dgrid, function(d) {
  v <- apply(cand, 1, nll_d, d = d)
  starts <- cand[order(v)[1:min(4, nrow(cand))], , drop = FALSE]
  best <- NULL
  for (i in seq_len(nrow(starts))) { o <- opt_d(starts[i, ], d); if (is.null(best) || o$value < best$value) best <- o }
  best
}, mc.cores = cores)
for (sweep in list(seq_along(dgrid)[-1], rev(seq_along(dgrid))[-1])) for (i in sweep) {
  j <- if (sweep[1] == 2) i - 1 else i + 1
  o <- opt_d(best_d[[j]]$par, dgrid[i]); if (o$value < best_d[[i]]$value) best_d[[i]] <- o
}
pd <- do.call(rbind, lapply(seq_along(dgrid), function(i) {
  x <- exp(best_d[[i]]$par); d <- dgrid[i]
  data.frame(parameter = "durspec", value = d, loglik = -best_d[[i]]$value, conv = best_d[[i]]$convergence, b = x[1], lambda = lambda_for(x[1], x[3], d),
             mu_g = x[2], mu_i = x[3], durspec = d)
}))
prof <- rbind(prof, pd)
res$profile1 <- list(profile = prof, max_loglik = max(c(prof$loglik, ml1$loglik), na.rm = TRUE), ml_loglik = ml1$loglik)
say("profiles done")

# ---- 1c. the posterior of the likelihood on tree 1 (same prior as the network) --------------------------------------------------------------
res$likpost1 <- lik_posterior(brts1, models$equal_b$prior, res$nn1_equal_b$draws, n_iter = if (quick) 600 else 12000, n_burn = if (quick) 100 else 2000,
                              n_chains = 4, seed = 2026, thin = 5)
res$likpost1$durspec <- durspec_of(res$likpost1$draws[, "b"], res$likpost1$draws[, "lambda"], res$likpost1$draws[, "mu_i"])
print(res$likpost1[c("acceptance", "rhat", "ess", "seconds")])
say("likelihood posterior of tree 1 done")

# ---- 2. a tree with different speciation-initiation rates (b_i = 3 b_g): only the full model fits ------------------------------------------
pars2 <- c(b_g = 0.3, lambda = 0.3, b_i = 0.9, mu_g = 0.05, mu_i = 0.05)
set.seed(2)
sim2 <- pbd_sim_fast(pars2, age = 10)
tree2 <- sim2$tree
res$example2 <- list(pars = pars2, age = 10, seed = 2, newick = ape::write.tree(tree2), tips = length(tree2$tip.label),
                     n_good = sim2$n_good, n_incipient = sim2$n_incipient)
res$nn2_full <- PBD_NN(tree2, type = "full", model = files["full"], seed = 1, n_draws = 2000)
junk <- utils::capture.output(ml2 <- pbd_ML(ape::branching.times(tree2), initparsopt = c(0.5, 0.1, 0.4, 0.1), idparsopt = 1:4, exteq = 0, cond = 1, btorph = 1, soc = 2, verbose = FALSE))
res$ml2 <- list(fit = ml2, durspec = pbd_durspec_mean(c(ml2$b, ml2$lambda_1, ml2$mu_2)))
print(res$nn2_full); print(ml2)
say("example 2 done")

# ---- 3. 100 trees with the rates of tree 1 ------------------------------------------------------------------------------------------------
# Trees are simulated with the seeds 1001, 1002, ... and kept if they have 10 to 1000 tips (the window of the networks), until there are 100.
# On every tree: both networks (2000 draws, seed = the seed of the tree) and maximum likelihood with two starting values (the starting values of
# example 1, and the posterior medians of the equal_b network); the better fit is kept.
n_rep <- if (quick) 6 else 100
seeds <- integer(0); sd <- 1000
while (length(seeds) < n_rep) {
  sd <- sd + 1; set.seed(sd); s <- pbd_sim_fast(pars1, age = 10)
  if (s$status == "ok" && s$n_species >= models$equal_b$window[1] && s$n_species <= models$equal_b$window[2]) seeds <- c(seeds, sd)
}
res$reps_skipped <- sd - 1000 - n_rep
rep_one <- function(sd) {
  set.seed(sd); tr <- pbd_sim_fast(pars1, age = 10)$tree; br <- ape::branching.times(tr)
  t0 <- proc.time()[["elapsed"]]
  fe <- suppressWarnings(PBD_NN(tr, type = "equal_b", model = models$equal_b, seed = sd, n_draws = 2000))
  t_nn <- proc.time()[["elapsed"]] - t0
  ff <- suppressWarnings(PBD_NN(tr, type = "full", model = models$full, seed = sd, n_draws = 2000))
  m <- nn_median(fe)
  ml <- ml_best(br, list(fixed = c(0.4, 0.1, 0.4, 0.1), nn = ml_start(m[["b"]], m[["mu_g"]], m[["lambda"]], m[["mu_i"]])))
  out <- data.frame(seed = sd, tips = length(tr$tip.label), nn_seconds = t_nn, ml_seconds = ml$seconds, ml_status = ifelse(is.na(ml$conv), "failed", ifelse(ml$conv == 0, "converged", "iteration limit")),
                    ml_start = ml$start, ml_loglik = ml$loglik,
                    ml_b = ml$b, ml_lambda = ml$lambda_1, ml_mu_g = ml$mu_1, ml_mu_i = ml$mu_2, ml_durspec = if (is.finite(ml$b)) pbd_durspec_mean(c(ml$b, ml$lambda_1, ml$mu_2)) else NA,
                    loglik_truth = loglik(0.5, 0.3, 0.05, 0.05, br), loglik_nn = loglik(m[["b"]], m[["lambda"]], m[["mu_g"]], m[["mu_i"]], br),
                    full_b_g = nn_median(ff)[["b_g"]], full_b_i = nn_median(ff)[["b_i"]], full_prob_bi_gt_bg = ff$prob_bi_gt_bg,
                    full_b_g_lower = nn_q(ff, "b_g")[["lower"]], full_b_g_upper = nn_q(ff, "b_g")[["upper"]],
                    full_b_i_lower = nn_q(ff, "b_i")[["lower"]], full_b_i_upper = nn_q(ff, "b_i")[["upper"]])
  for (p in c("b", "lambda", "mu_g", "mu_i", "durspec_mean")) { q <- nn_q(fe, p); out[paste0("nn_", p, c("", "_lower", "_upper"))] <- as.list(q) }
  out
}
res$reps1 <- do.call(rbind, parallel::mclapply(seeds, rep_one, mc.cores = cores))
say("100 trees done")

# the posterior of the likelihood on the first 20 of these trees (4 chains of 10000 iterations, of which 2000 burn-in, every 2nd kept)
n_lp <- if (quick) 2 else 20
res$reps1_likpost <- do.call(rbind, parallel::mclapply(seeds[1:n_lp], function(sd) {
  set.seed(sd); tr <- pbd_sim_fast(pars1, age = 10)$tree; br <- ape::branching.times(tr)
  fe <- suppressWarnings(PBD_NN(tr, type = "equal_b", model = models$equal_b, seed = sd, n_draws = 2000))
  lpo <- lik_posterior(br, models$equal_b$prior, fe$draws, n_iter = if (quick) 400 else 10000, n_burn = if (quick) 100 else 2000, n_chains = 4, seed = sd, thin = 2)
  d <- cbind(lpo$draws, durspec_mean = durspec_of(lpo$draws[, "b"], lpo$draws[, "lambda"], lpo$draws[, "mu_i"]))
  out <- data.frame(seed = sd, tips = length(tr$tip.label), seconds = lpo$seconds, max_rhat = max(lpo$rhat), min_ess = min(lpo$ess))
  for (p in colnames(d)) out[paste0("lik_", p, c("", "_lower", "_upper"))] <- as.list(stats::quantile(d[, p], c(0.5, 0.025, 0.975), names = FALSE))
  out
}, mc.cores = cores))
say("likelihood posteriors of 20 trees done")

# ---- 4. the validation of the version 2 models (tables and per-tree results of the report of the training run) -------------------------------
if (!is.na(results_dir)) {
  res$validation <- list(full = utils::read.csv(file.path(results_dir, "validation_full.csv")),
                         equal_b = utils::read.csv(file.path(results_dir, "validation_equal_b.csv")),
                         ml_errors = utils::read.csv(file.path(results_dir, "ml_vs_nn_equal_b_errors.csv")),
                         report_lines = readLines(file.path(results_dir, "report.md")))
  # per tree (2000 check trees of the equal_b model): log10 of the true rates, of the maximum likelihood estimates and of the posterior medians,
  # all per crown age (the trees have crown age 1)
  e <- utils::read.csv(file.path(results_dir, "ml_vs_nn_equal_b.csv"))
  f <- utils::read.csv(file.path(results_dir, "full_network_on_equal_b_trees.csv"))
  stopifnot(identical(e$row, f$row))
  r4 <- function(x) round(x, 4)
  res$validation$ml_trees <- data.frame(tips = e$tips, ml_status = e$status,
    truth_b = r4(e$truth.b), truth_lambda = r4(e$truth.lambda), truth_mu_g = r4(e$truth.mu_g), truth_mu_i = r4(e$truth.mu_i), truth_durspec = r4(e$truth.durspec),
    ml_b = r4(log10(e$ml_b)), ml_lambda = r4(log10(e$ml_lambda)), ml_mu_g = r4(log10(e$ml_mu_g)), ml_mu_i = r4(log10(e$ml_mu_i)), ml_durspec = r4(log10(e$ml_durspec)),
    nn_b = r4(e$nn_equal_b.b), nn_lambda = r4(e$nn_equal_b.lambda), nn_mu_g = r4(e$nn_equal_b.mu_g), nn_mu_i = r4(e$nn_equal_b.mu_i), nn_durspec = r4(e$nn_equal_b.durspec),
    full_b_g = r4(f$b_g), full_b_i = r4(f$b_i))
}
# the draws of the chains are stored with 4 significant digits (enough for the figures; it keeps the package smaller)
res$likpost1$draws <- signif(res$likpost1$draws, 4); res$likpost1$durspec <- signif(res$likpost1$durspec, 4)
res$seconds <- proc.time()[["elapsed"]] - t_start
saveRDS(res, out_file, compress = "xz")
say("written: ", out_file)
