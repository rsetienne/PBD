## ----setup, include = FALSE---------------------------------------------------
knitr::opts_chunk$set(collapse = TRUE, comment = "#>", fig.width = 7, fig.height = 4.2, dpi = 110, fig.align = "center", out.width = "100%",
                      fig.show = "hold")
library(PBD)
# Results that take too long to compute while the vignette is built (maximum likelihood on many trees, profile likelihoods, Markov chain
# Monte Carlo, 100 simulated trees) or that need the trained neural networks, which are not part of the package. They were made by the
# function calls shown below, with the script in the folder 'extdata' of the package (last section).
stored <- readRDS(system.file("extdata", "PBD_vignette_results.rds", package = "PBD"))
has_ts <- requireNamespace("treestats", quietly = TRUE) && utils::packageVersion("treestats") >= "1.71.13"   # the statistics of the networks
fmt <- function(x, d = 3) formatC(signif(x, d), digits = d, format = "g")
pct <- function(x) paste0(round(100 * x), "%")
med <- function(fit, p) fit$summary$median[fit$summary$parameter == p]
ci  <- function(fit, p) paste0(fmt(fit$summary$lower[fit$summary$parameter == p]), " to ", fmt(fit$summary$upper[fit$summary$parameter == p]))
# a PBD_NN call that is run here if a trained model is installed on the computer that builds this document, and is otherwise taken from the stored results
# (this document shows version 2 of the networks: only that version is used here)
nn_or_stored <- function(tree, type, stored_fit) {
  f <- file.path(PBD:::pbd_nn_model_dir(), paste0("PBD_NN_", type, "_v2.rds"))
  fit <- if (length(f) == 1 && file.exists(f)) tryCatch(suppressWarnings(PBD_NN(tree, type = type, model = f, seed = 1, n_draws = 2000)),
                                                        error = function(e) NULL) else NULL
  if (is.null(fit)) structure(stored_fit, live = FALSE) else structure(fit, live = TRUE)
}
# one colour per method in all figures (and a different line type or marker, so that colour is never the only cue)
col_nn <- "#257de0"; col_ml <- "#f47230"; col_lik <- "#00b894"; col_truth <- "#191919"; col_prior <- "#666666"
band <- function(col, a = 0.18) grDevices::adjustcolor(col, alpha.f = a)
rates <- c("b", "lambda", "mu_g", "mu_i")
lab <- c(b = "b", lambda = "lambda", mu_g = "mu_g", mu_i = "mu_i", durspec = "mean duration of speciation", durspec_mean = "mean duration of speciation")
log_axis <- function(side, lim, cex.axis = 0.85) {    # axis of a log10 scale: labels 0.01, 0.1, 1, ... (and 2, 5 x 10^k when the range is
  k <- floor(lim[1]):ceiling(lim[2])                   # short), or 10^k for every tick when one of them is below 0.001 or above 1000
  at <- if (diff(lim) < 2.5) sort(c(k, k + log10(2), k + log10(5))) else k
  at <- at[at >= lim[1] - 1e-9 & at <= lim[2] + 1e-9]
  if (diff(lim) >= 2.5 && length(at) > 7) at <- at[at %% 2 == 0]
  if (any(abs(at) > 3 + 1e-9)) {
    at <- at[abs(at - round(at)) < 1e-9]
    labs <- as.expression(lapply(round(at), function(e) bquote(10^.(e))))
  } else {
    labs <- vapply(10^at, function(v) format(signif(v, 1), scientific = FALSE, drop0trailing = TRUE, trim = TRUE), "")
  }
  graphics::axis(side, at = at, labels = labs, las = 1, cex.axis = cex.axis)
}
legend_panel <- function(...) {                       # a legend in an empty panel of a multi-panel figure
  graphics::par(mar = c(0, 0, 0, 0)); graphics::plot.new()
  graphics::legend("left", bty = "n", cex = 0.9, seg.len = 2.2, inset = 0.02, ...)
}

## ----sim----------------------------------------------------------------------
b_g <- 0.3      # speciation-initiation rate of good species
lambda <- 0.2   # speciation-completion rate
b_i <- b_g      # speciation-initiation rate of incipient species
mu_g <- 0.1     # extinction rate of good species
mu_i <- mu_g    # extinction rate of incipient species
pars <- c(b_g, lambda, b_i, mu_g, mu_i)
set.seed(43)
sim <- pbd_sim(pars = pars, age = 15)
names(sim)

## ----sim-trees, echo = FALSE, fig.height = 6.6, fig.cap = "The trees of one simulation of pbd_sim() (crown age 15). Top: all lineages and the extant lineages, with the good (black) and incipient (gray) parts. Bottom: the tree of one random extant lineage per species, and the reconstructed tree. Time before the present on the axes."----
op <- par(mfrow = c(2, 2), mar = c(2.6, 0.5, 2.2, 0.5), oma = c(1.6, 0, 0, 0))
xl <- c(0, 15.3)
st <- plot(sim$igtree.extinct, show.tip.label = FALSE, lwd = 1.5, x.lim = xl, main = "igtree.extinct: all lineages", cex.main = 1, font.main = 1)
ape::axisPhylo(cex.axis = 0.85)
plot(sim$igtree.extant, show.tip.label = FALSE, lwd = 1.5, x.lim = xl, main = "igtree.extant: the extant lineages", cex.main = 1, font.main = 1)
ape::axisPhylo(cex.axis = 0.85)
plot(sim$stree_random, show.tip.label = FALSE, edge.width = 1.5, x.lim = xl, main = "stree_random: one lineage per species", cex.main = 1, font.main = 1)
ape::axisPhylo(cex.axis = 0.85)
plot(sim$recontree, show.tip.label = FALSE, edge.width = 1.5, x.lim = xl, main = "recontree: the reconstructed tree", cex.main = 1, font.main = 1)
ape::axisPhylo(cex.axis = 0.85)
par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE); plot.new()
legend("bottom", legend = c("good", "incipient"), col = st$col[c("g", "i")], lty = st$lty[c("g", "i")], lwd = 1.5, horiz = TRUE, bty = "n", seg.len = 2.5, cex = 0.9)
par(op)

## ----sim-fast-----------------------------------------------------------------
set.seed(1)
fast <- pbd_sim_fast(pars, age = 15, full_tree = TRUE)
fast$tree
c(species = fast$n_species, good = fast$n_good, incipient = fast$n_incipient)

## ----plot-styles, fig.height = 4.8, fig.cap = "The three styles of pbd_plot_tree(), on the tree of all lineages of the simulation of Section 2.1."----
op <- par(mfrow = c(1, 3), mar = c(2.6, 0.5, 2.2, 0.5))
for (style in c("black-gray", "solid-dashed", "black-red")) {
  plot(sim$igtree.extinct, style = style, show.tip.label = FALSE, lwd = 1.5, legend = TRUE,
       main = paste0("style = \"", style, "\""), cex.main = 1, font.main = 1)
  ape::axisPhylo(cex.axis = 0.85)
}
par(op)

## ----plot-own, fig.height = 4.4, fig.cap = "Left: incipient parts in blue and dotted, with the legend of pbd_plot_tree(). Right: the tree of all lineages of the simulation of pbd_sim_fast() of Section 2.2, with dashed incipient parts."----
op <- par(mfrow = c(1, 2), mar = c(2.6, 0.5, 2.2, 0.5))
pbd_plot_tree(sim$igtree.extant, col = c(i = "#257de0"), lty = c(i = 3), lwd = 2, show.tip.label = FALSE, legend = TRUE,
              main = "col = c(i = \"#257de0\"), lty = c(i = 3)", cex.main = 0.9, font.main = 1)
ape::axisPhylo(cex.axis = 0.85)
plot(fast$full_tree, style = "solid-dashed", show.tip.label = FALSE, lwd = 1.5, main = "pbd_sim_fast(): full_tree", cex.main = 0.9, font.main = 1)
ape::axisPhylo(cex.axis = 0.85)
par(op)

## ----ml, results = "hide"-----------------------------------------------------
brts <- ape::branching.times(sim$recontree)   # branching times
r <- pbd_ML(
  brts = brts,
  initparsopt = c(0.2, 0.05, 0.3),   # initial values of b, mu_1 (= mu_g) and lambda_1 (= lambda)
  exteq = TRUE,                      # mu_2 = mu_1: the extinction rates of incipient and good species are equal
  soc = 2,                           # the first branching time is the crown age (not the stem age)
  cond = 1,                          # condition on the survival of the crown
  btorph = 1,                        # the likelihood of the tree (not of the branching times)
  verbose = FALSE
)

## ----ml-truth-----------------------------------------------------------------
loglik_true <- pbd_loglik(pars1 = c(b_g, mu_g, lambda, mu_i), pars2 = c(1, 1, 2, 0, "lsoda"), brts = brts)
est <- rbind(ML = r, true = data.frame(b = b_g, mu_1 = mu_g, lambda_1 = lambda, mu_2 = mu_i, loglik = loglik_true, df = NA, conv = NA))
est$durspec_mean <- apply(est, 1, function(x) pbd_durspec_mean(c(x[["b"]], x[["lambda_1"]], x[["mu_2"]])))
knitr::kable(est, digits = 4)

## ----ml-bd, results = "hide"--------------------------------------------------
r_bd <- pbd_ML(brts = brts, initparsopt = c(0.2, 0.05), idparsopt = 1:2, idparsfix = 3, parsfix = Inf,
               exteq = TRUE, soc = 2, cond = 1, btorph = 1, verbose = FALSE)

## ----bootstrap, results = "hide"----------------------------------------------
bs <- pbd_bootstrap(brts = brts, initparsopt = c(0.2, 0.05, 0.3), exteq = TRUE, soc = 2, cond = 1, btorph = 1,
                    plotltt = FALSE, endmc = 10, seed = 43)

## ----bootstrap-show-----------------------------------------------------------
tab <- rbind(bs[[1]], bs[[3]])
rownames(tab) <- c("ML", paste0("bootstrap ", seq_len(nrow(bs[[3]]))))
knitr::kable(tab[, c("ntips", "b", "mu_1", "lambda_1", "loglik", "conv", "exp_durspec", "median_durspec")], digits = 4)

## ----nn-download, eval = FALSE------------------------------------------------
#  options(PBD.model_dir = "~/PBD_models")   # a folder of your choice; put this line in your .Rprofile to keep it
#  pbd_nn_download_model("equal_b")          # and/or "full"

## ----nn-model-object, eval = FALSE--------------------------------------------
#  m_eq <- readRDS(file.path(getOption("PBD.model_dir"), "PBD_NN_equal_b_v2.rds"))
#  fit <- PBD_NN(tree, type = "equal_b", model = m_eq)

## ----sim1---------------------------------------------------------------------
pars1 <- c(b_g = 0.5, lambda = 0.3, b_i = 0.5, mu_g = 0.05, mu_i = 0.05)
set.seed(1)
sim1 <- pbd_sim_fast(pars1, age = 10)
tree1 <- sim1$tree

## ----sim1-check, include = FALSE----------------------------------------------
# the same tree as in the stored results (the simulation is the same on every computer; this is only a safeguard)
if (!identical(ape::write.tree(tree1), stored$example1$newick)) {
  tree1 <- ape::read.tree(text = stored$example1$newick); sim1 <- stored$example1
}
truth1 <- c(b = 0.5, lambda = 0.3, mu_g = 0.05, mu_i = 0.05, durspec = pbd_durspec_mean(c(0.5, 0.3, 0.05)))

## ----sim1-plot, fig.height = 5.5, fig.cap = "The simulated tree (68 species, crown age 10)."----
plot(tree1, show.tip.label = FALSE); ape::axisPhylo()

## ----nn-call, eval = FALSE----------------------------------------------------
#  fit_eq <- PBD_NN(tree1, type = "equal_b", seed = 1, n_draws = 2000)

## ----nn-run, include = FALSE--------------------------------------------------
fit_eq <- nn_or_stored(tree1, "equal_b", stored$nn1_equal_b)
fit_full <- nn_or_stored(tree1, "full", stored$nn1_full)
live <- isTRUE(attr(fit_eq, "live"))

## ----nn-print-----------------------------------------------------------------
fit_eq

## ----nn-plot, fig.height = 5, fig.cap = "plot(fit_eq): the posterior of every rate (histogram) and the prior (dashed line), per crown age on a log scale."----
plot(fit_eq)

## ----nn-summary---------------------------------------------------------------
summary(fit_eq)

## ----nn-draws-----------------------------------------------------------------
draws <- fit_eq$draws / fit_eq$crown_age          # rates per unit of time
head(draws, 3)
quantile(draws[, "lambda"], c(0.05, 0.5, 0.95))   # median and 90% interval of the completion rate
mean(draws[, "lambda"] < 0.5)                      # posterior probability that lambda < 0.5

## ----nn-derived---------------------------------------------------------------
ds_median <- apply(draws, 1, function(r) pbd_durspec_quantile(c(r[["b"]], r[["lambda"]], r[["mu_i"]]), 0.5))
quantile(ds_median, c(0.025, 0.5, 0.975))
mean(ds_median > 1)

## ----nn-pairs, fig.height = 6, fig.width = 6, out.width = "75%", fig.cap = "plot(fit_eq, which = \"pairs\"): the posterior draws of every pair of rates (log10, per crown age)."----
plot(fit_eq, which = "pairs")
round(cor(log(fit_eq$draws)), 2)

## ----nn-cor, include = FALSE--------------------------------------------------
cr <- cor(log(fit_eq$draws))

## ----nn-shrink----------------------------------------------------------------
round(apply(log(fit_eq$draws), 2, sd) / fit_eq$prior$sdlog[colnames(fit_eq$draws)], 2)

## ----nn-small, eval = FALSE---------------------------------------------------
#  PBD_NN(ape::rcoal(6), type = "equal_b")

## ----units, eval = has_ts, message = FALSE------------------------------------
tree1_ky <- tree1
tree1_ky$edge.length <- tree1_ky$edge.length * 1000   # the same tree, in thousands of years
all.equal(pbd_nn_features(tree1), pbd_nn_features(tree1_ky), check.attributes = FALSE)

## ----crown-age, eval = FALSE--------------------------------------------------
#  tree1_rel <- tree1
#  tree1_rel$edge.length <- tree1_rel$edge.length / max(ape::branching.times(tree1))   # height 1
#  PBD_NN(tree1_rel, type = "equal_b", crown_age = 10, seed = 1, n_draws = 2000)     # the same as fit_eq

## ----several-trees, eval = FALSE----------------------------------------------
#  trees <- ape::read.nexus("posterior_trees.nex")          # e.g. 100 dated trees
#  m_eq <- readRDS(file.path(getOption("PBD.model_dir"), "PBD_NN_equal_b_v2.rds"))   # read the model once
#  fits <- lapply(trees, PBD_NN, type = "equal_b", model = m_eq, n_draws = 1000)
#  pooled <- do.call(rbind, lapply(fits, function(f) f$draws / f$crown_age))
#  apply(pooled, 2, quantile, c(0.025, 0.5, 0.975))

## ----ml1, eval = FALSE--------------------------------------------------------
#  brts1 <- ape::branching.times(tree1)
#  ml1 <- pbd_ML(brts1, initparsopt = c(0.4, 0.1, 0.4, 0.1), idparsopt = 1:4, exteq = 0,
#                cond = 1, btorph = 1, soc = 2)

## ----ml1-show-----------------------------------------------------------------
ml1 <- stored$ml1$fit
ml1

## ----profile-code, eval = FALSE-----------------------------------------------
#  ml_est <- c(ml1$b, ml1$mu_1, ml1$lambda_1, ml1$mu_2)   # in the order of pbd_ML: b, mu_1, lambda_1, mu_2
#  b_grid <- exp(seq(log(0.2), log(50), length.out = 30))
#  profile_b <- sapply(b_grid, function(b) {
#    pbd_ML(brts1, initparsopt = ml_est[2:4], idparsopt = 2:4, idparsfix = 1, parsfix = b,
#           exteq = 0, cond = 1, btorph = 1, soc = 2, verbose = FALSE)$loglik
#  })

## ----profile-data, include = FALSE--------------------------------------------
prof <- stored$profile1$profile; maxll <- stored$profile1$max_loglik; crit <- stats::qchisq(0.95, 1) / 2
ml_vals <- c(b = ml1$b, lambda = ml1$lambda_1, mu_g = ml1$mu_1, mu_i = ml1$mu_2, durspec = stored$ml1$durspec)
lr_interval <- function(p) {
  d <- prof[prof$parameter == p & is.finite(prof$loglik), ]; d <- d[order(d$value), ]
  i <- which(d$loglik >= maxll - crit)
  cross <- function(j1, j2) exp(stats::approx(d$loglik[c(j1, j2)], log(d$value[c(j1, j2)]), maxll - crit)$y)
  lo <- if (i[1] == 1) NA else cross(i[1] - 1, i[1])
  up <- if (max(i) == nrow(d)) NA else cross(max(i), max(i) + 1)
  c(lower = lo, upper = up, grid_min = min(d$value), grid_max = max(d$value), min_drop = min(d$loglik) - maxll)
}
lr <- sapply(c(rates, "durspec"), lr_interval)
lr_text <- function(p) paste0(if (is.na(lr["lower", p])) paste0("< ", fmt(lr["grid_min", p])) else fmt(lr["lower", p]), " to ",
                               if (is.na(lr["upper", p])) paste0("> ", fmt(lr["grid_max", p])) else fmt(lr["upper", p]))
dprof <- prof[prof$parameter == "durspec" & is.finite(prof$loglik), ]; dprof <- dprof[order(dprof$value), ]
ridge <- prof[prof$parameter == "b" & is.finite(prof$loglik) & prof$value >= ml1$b, ]
ridge_change <- diff(range(ridge$loglik))
ceil_sig <- function(x) { m <- 10^floor(log10(x)); ceiling(x / m) * m }
nn_int <- function(fit, p) unlist(fit$summary[fit$summary$parameter == p, c("lower", "median", "upper")])

## ----profile-plot, echo = FALSE, fig.height = 5.4, fig.cap = "Profile log-likelihoods (orange line; relative to the highest log-likelihood found) of the four rates and of the mean duration of speciation on tree 1, per unit of time. Triangle: maximum likelihood estimate. Dotted line: -1.92, the limit of the likelihood-ratio 95% confidence interval. Blue band: the 95% credible interval of the equal_b network. Dashed line: the true value. Values below -12 are drawn at -12."----
op <- par(mfrow = c(2, 3), mar = c(4, 4.2, 2, 0.6), mgp = c(2.4, 0.7, 0))
for (p in c(rates, "durspec")) {
  d <- prof[prof$parameter == p & is.finite(prof$loglik), ]; d <- d[order(d$value), ]
  x <- log10(d$value); y <- pmax(d$loglik - maxll, -12)
  plot(x, y, type = "n", ylim = c(-12, 0.8), xlab = paste(if (p == "durspec") "mean duration" else lab[[p]], "(log scale)"), ylab = "log-likelihood - maximum", main = lab[[p]], xaxt = "n", las = 1, cex.main = 1)
  log_axis(1, range(x))
  q <- nn_int(fit_eq, if (p == "durspec") "durspec_mean" else p)
  rect(log10(q[["lower"]]), -13, log10(q[["upper"]]), 2, col = band(col_nn), border = NA)
  abline(h = -crit, lty = 3, col = col_prior); abline(v = log10(truth1[[p]]), lty = 2, col = col_truth)
  lines(x, y, col = col_ml, lwd = 2)
  points(log10(ml_vals[[p]]), max(stored$ml1$fit$loglik - maxll, -12), pch = 17, col = col_ml, cex = 1.5)
}
legend_panel(legend = c("profile log-likelihood", "ML estimate", "95% interval, network", "95% confidence limit", "true value"),
             col = c(col_ml, col_ml, band(col_nn, 0.5), col_prior, col_truth), lty = c(1, NA, NA, 3, 2), lwd = c(2, NA, NA, 1, 1), pch = c(NA, 17, 15, NA, NA), pt.cex = c(1, 1.5, 2.5, 1, 1))
par(op)

## ----table-example, echo = FALSE----------------------------------------------
lp <- stored$likpost1
lpd <- cbind(lp$draws, durspec = lp$durspec)
q3 <- function(x) stats::quantile(x, c(0.5, 0.025, 0.975), names = FALSE)
row_txt <- function(q) paste0(fmt(q[1]), " (", fmt(q[2]), " to ", fmt(q[3]), ")")
tab <- data.frame(rate = c(rates, "durspec"), truth = fmt(truth1[c(rates, "durspec")]), ML = fmt(ml_vals[c(rates, "durspec")]),
                  `likelihood-ratio 95% interval` = sapply(c(rates, "durspec"), lr_text),
                  `posterior of the likelihood` = sapply(c(rates, "durspec"), function(p) row_txt(q3(lpd[, p]))),
                  `network (equal_b)` = sapply(c(rates, "durspec_mean"), function(p) row_txt(nn_int(fit_eq, p)[c(2, 1, 3)])), check.names = FALSE)
tab$rate[5] <- "durspec_mean"
knitr::kable(tab, row.names = FALSE, align = "lrrrrr", caption = "Tree 1: true values, maximum likelihood estimates with likelihood-ratio 95% confidence intervals (\"<\" and \">\": the profile stays within 1.92 of the maximum down to the smallest or up to the largest value of the grid at which a fit was found), and posterior medians with 95% credible intervals of the posterior of the likelihood (Section 6.3) and of the network. Rates per unit of time; durspec_mean in units of time.")

## ----mcmc-code, eval = FALSE--------------------------------------------------
#  prior <- fit_eq$prior                          # independent lognormal priors of the rates per crown age
#  ca <- fit_eq$crown_age
#  log_post <- function(th) {                     # th: ln of b, lambda, mu_g, mu_i per crown age
#    r <- exp(th) / ca                            # per unit of time; pbd_loglik wants b, mu_g, lambda, mu_i
#    ll <- tryCatch(pbd_loglik(c(r[1], r[3], r[2], r[4]), pars2 = c(1, 1, 2, 0, "lsoda", 0, 0), brts = brts1),
#                   error = function(e) -Inf)
#    if (!is.finite(ll)) return(-Inf)
#    ll + sum(dnorm(th, prior$meanlog, prior$sdlog, log = TRUE))
#  }
#  L <- log(fit_eq$draws)
#  R <- chol(2.38^2 / 4 * cov(L))                 # proposal: the covariance of the network's posterior
#  th <- L[1, ]; cur <- log_post(th); chain <- matrix(NA, 12000, 4, dimnames = list(NULL, colnames(L)))
#  for (i in 1:12000) {
#    prop <- th + drop(rnorm(4) %*% R); new <- log_post(prop)
#    if (log(runif(1)) < new - cur) { th <- prop; cur <- new }
#    chain[i, ] <- th
#  }
#  lik_draws <- exp(chain[-(1:2000), ]) / ca      # per unit of time, without the burn-in

## ----post-plot, echo = FALSE, fig.height = 5.4, fig.cap = "Tree 1: posterior of the network (blue histogram) and posterior of the likelihood with the same prior (aqua line), log10 of the rates per unit of time, and the prior (grey dashed). Orange triangle: maximum likelihood estimate. Dashed line: the true value."----
set.seed(5)
pr <- fit_eq$prior
prior_draws <- sapply(rates, function(p) exp(rnorm(20000, pr$meanlog[[p]], pr$sdlog[[p]])) / fit_eq$crown_age)
prior_ds <- apply(prior_draws[1:5000, ], 1, function(r) pbd_durspec_mean(c(r[["b"]], r[["lambda"]], r[["mu_i"]])))
nn_ds <- apply(draws, 1, function(r) pbd_durspec_mean(c(r[["b"]], r[["lambda"]], r[["mu_i"]])))
op <- par(mfrow = c(2, 3), mar = c(4, 4.2, 2, 0.6), mgp = c(2.4, 0.7, 0))
for (p in c(rates, "durspec")) {
  xn <- log10(if (p == "durspec") nn_ds else draws[, p]); xl <- log10(lpd[, p]); xp <- log10(if (p == "durspec") prior_ds else prior_draws[, p])
  lim <- range(stats::quantile(c(xn, xl), c(0.001, 0.999)), log10(truth1[[p]]), log10(ml_vals[[p]]))
  lim <- lim + c(-0.1, 0.1) * diff(lim)
  dl <- stats::density(xl, adjust = 1.2); dp <- stats::density(xp, adjust = 1.2)
  h <- graphics::hist(xn[xn >= lim[1] & xn <= lim[2]], breaks = 30, plot = FALSE)
  plot(h, freq = FALSE, col = band(col_nn, 0.45), border = "white", xlim = lim, ylim = c(0, 1.15 * max(h$density, dl$y)), main = lab[[p]],
       xlab = paste(if (p == "durspec") "mean duration" else lab[[p]], "(log scale)"), ylab = "density", xaxt = "n", las = 1, cex.main = 1)
  log_axis(1, lim)
  lines(dp, lty = 2, col = col_prior); lines(dl, col = col_lik, lwd = 2.5)
  abline(v = log10(truth1[[p]]), lty = 2, col = col_truth)
  points(log10(ml_vals[[p]]), 0, pch = 17, col = col_ml, cex = 1.6, xpd = TRUE)
}
legend_panel(legend = c("posterior, network", "posterior, likelihood", "prior", "ML estimate", "true value"),
             col = c(band(col_nn, 0.6), col_lik, col_prior, col_ml, col_truth), pch = c(15, NA, NA, 17, NA), pt.cex = c(2.5, 1, 1, 1.5, 1),
             lty = c(NA, 1, 2, NA, 2), lwd = c(NA, 2.5, 1, NA, 1))
par(op)

## ----post-compare, include = FALSE--------------------------------------------
dmed <- sapply(rates, function(p) abs(log10(stats::median(draws[, p]) / stats::median(lpd[, p]))))

## ----ml-nnstart, eval = FALSE-------------------------------------------------
#  m <- fit_eq$summary$median; names(m) <- fit_eq$summary$parameter
#  ml1_nn <- pbd_ML(brts1, initparsopt = c(m[["b"]], m[["mu_g"]], m[["lambda"]], m[["mu_i"]]), idparsopt = 1:4,
#                   exteq = 0, cond = 1, btorph = 1, soc = 2, verbose = FALSE)

## ----ml-nnstart-show----------------------------------------------------------
ml1_nn <- stored$ml1_nnstart$fit
ml1_nn

## ----reps-data, include = FALSE-----------------------------------------------
rp <- stored$reps1
truth_r <- c(b = 0.5, lambda = 0.3, mu_g = 0.05, mu_i = 0.05, durspec = truth1[["durspec"]])
est <- function(src, p) {
  if (src == "ml") rp[[paste0("ml_", if (p == "durspec") "durspec" else p)]] else rp[[paste0("nn_", if (p == "durspec") "durspec_mean" else p)]]
}
ae <- function(src, p) stats::median(abs(log10(est(src, p) / truth_r[[p]])), na.rm = TRUE)
cover <- function(p) { pp <- if (p == "durspec") "durspec_mean" else p; mean(rp[[paste0("nn_", pp, "_lower")]] <= truth_r[[p]] & truth_r[[p]] <= rp[[paste0("nn_", pp, "_upper")]]) }
n_rp <- nrow(rp)
ml_conv <- mean(rp$ml_status == "converged"); ml_iter <- mean(rp$ml_status == "iteration limit"); ml_fail <- mean(rp$ml_status == "failed")
lpr <- stored$reps1_likpost

## ----reps-plot, echo = FALSE, fig.height = 5.4, fig.cap = "100 trees with the rates of tree 1: maximum likelihood estimates (orange) and posterior medians of the equal_b network (blue), log10 per unit of time. Dashed line: the true value. Estimates below 1e-4 are drawn at 1e-4."----
op <- par(mfrow = c(2, 3), mar = c(3, 4.2, 2, 0.6), mgp = c(2.4, 0.7, 0))
for (p in c(rates, "durspec")) {
  v <- list(ML = log10(pmax(est("ml", p), 1e-4)), network = log10(est("nn", p)))
  lim <- range(unlist(v), log10(truth_r[[p]]), na.rm = TRUE)
  graphics::boxplot(v, col = c(band(col_ml, 0.35), band(col_nn, 0.35)), border = c(col_ml, col_nn), yaxt = "n", ylim = lim, main = lab[[p]],
                    ylab = paste(lab[[p]], "(log scale)"), las = 1, cex.main = 1, outpch = c(17, 16), outcex = 0.7, boxwex = 0.6, staplewex = 0.4)
  log_axis(2, lim)
  abline(h = log10(truth_r[[p]]), lty = 2, col = col_truth)
}
legend_panel(legend = c("maximum likelihood", "network, posterior median", "true value"),
             col = c(col_ml, col_nn, col_truth), pch = c(15, 15, NA), pt.cex = c(2.5, 2.5, 1), lty = c(NA, NA, 2))
par(op)

## ----reps-table, echo = FALSE-------------------------------------------------
knitr::kable(data.frame(rate = c(rates, "durspec_mean"),
                        `ML` = sapply(c(rates, "durspec"), function(p) fmt(ae("ml", p), 2)),
                        `network` = sapply(c(rates, "durspec"), function(p) fmt(ae("nn", p), 2)),
                        `network: 95% interval contains the truth` = sapply(c(rates, "durspec"), function(p) pct(cover(p))), check.names = FALSE),
             row.names = FALSE, align = "lrrr", caption = paste0("100 trees with the rates of tree 1: median absolute error of the log10 estimates (ML: maximum likelihood estimate; network: posterior median of the equal_b network), and how often the 95% credible interval of the network contains the true value (expected: 95%, with 100 trees about 91% to 99%)."))

## ----lik20-plot, echo = FALSE, fig.height = 5.4, fig.cap = "20 trees with the rates of tree 1: posterior median (circles) and the limits of the 95% interval (triangles: lower, upside down: upper) of the network against those of the posterior of the likelihood, log10 per unit of time. Line: equality."----
sel <- match(lpr$seed, rp$seed)
op <- par(mfrow = c(2, 3), mar = c(4, 4.2, 2, 0.6), mgp = c(2.4, 0.7, 0))
for (p in c(rates, "durspec_mean")) {
  x <- log10(cbind(lpr[[paste0("lik_", p)]], lpr[[paste0("lik_", p, "_lower")]], lpr[[paste0("lik_", p, "_upper")]]))
  y <- log10(cbind(rp[[paste0("nn_", p)]][sel], rp[[paste0("nn_", p, "_lower")]][sel], rp[[paste0("nn_", p, "_upper")]][sel]))
  lim <- range(x, y)
  plot(x[, 1], y[, 1], xlim = lim, ylim = lim, pch = 16, col = col_truth, xaxt = "n", yaxt = "n", main = lab[[p]], cex.main = 1,
       xlab = "posterior of the likelihood", ylab = "network")
  log_axis(1, lim); log_axis(2, lim)
  abline(0, 1, col = col_prior)
  points(x[, 2], y[, 2], pch = 2, col = col_truth, cex = 0.8); points(x[, 3], y[, 3], pch = 6, col = col_truth, cex = 0.8)
}
legend_panel(legend = c("posterior median", "lower 95% limit", "upper 95% limit", "equality"),
             pch = c(16, 2, 6, NA), lty = c(NA, NA, NA, 1), col = c(col_truth, col_truth, col_truth, col_prior))
par(op)

## ----lik20-numbers, include = FALSE-------------------------------------------
d20 <- sapply(c(rates, "durspec_mean"), function(p) stats::median(abs(log10(rp[[paste0("nn_", p)]][sel] / lpr[[paste0("lik_", p)]]))))

## ----validation, echo = FALSE-------------------------------------------------
vt <- function(v, nm) { v <- v[, c("parameter", "MAE_log10", "rel_width90", "cov50", "cov90", "cov95")]; v$model <- nm; v[, c(7, 1:6)] }
if (!is.null(stored$validation)) {
  tab <- rbind(vt(stored$validation$equal_b, "equal_b"), vt(stored$validation$full, "full"))
  tab[3:4] <- lapply(tab[3:4], function(x) ifelse(is.na(x), "", fmt(x, 2)))
  tab[5:7] <- lapply(tab[5:7], function(x) formatC(x, digits = 3, format = "f"))
  knitr::kable(tab, row.names = FALSE, align = "llrrrrr", col.names = c("model", "rate", "MAE (log10)", "width of 90% / prior", "50%", "90%", "95%"),
               caption = "Validation of the version 2 networks on 20,000 held-out trees per model. durspec = mean duration of speciation; b_i_over_b_g = log10 of the ratio.")
}

## ----mlprior-data, include = FALSE--------------------------------------------
mt <- stored$validation$ml_trees

## ----mlprior-plot, echo = FALSE, eval = !is.null(stored$validation), fig.height = 4.6, fig.cap = "2,000 trees with rates drawn from the prior (crown age 1): estimates against the true values (log10 per crown age) of maximum likelihood (top, orange) and of the posterior median of the equal_b network (bottom, blue). Line: equality. Estimates outside the panel are drawn at its edge."----
op <- par(mfrow = c(2, 4), mar = c(3.6, 3.8, 2, 0.5), mgp = c(2.3, 0.7, 0), oma = c(0, 1.6, 0, 0))
short <- c(b = "b", lambda = "lambda", durspec = "mean duration", mu_g = "mu_g")
for (src in c("ml", "nn")) for (p in c("b", "lambda", "durspec", "mu_g")) {
  x <- mt[[paste0("truth_", p)]]; y <- mt[[paste0(src, "_", p)]]
  lim <- range(x) + c(-0.6, 0.6)
  plot(x, pmin(pmax(y, lim[1]), lim[2]), xlim = lim, ylim = lim, pch = if (src == "ml") 17 else 16, cex = 0.35,
       col = band(if (src == "ml") col_ml else col_nn, 0.35), xaxt = "n", yaxt = "n", cex.main = 1,
       main = short[[p]], xlab = "true value", ylab = "estimate")
  log_axis(1, lim); log_axis(2, lim); abline(0, 1, col = col_truth)
}
mtext(c("network (equal_b)", "maximum likelihood"), side = 2, outer = TRUE, at = c(0.25, 0.75), line = 0.3, font = 2, cex = 0.85)
par(op)

## ----mlcomp, echo = FALSE-----------------------------------------------------
if (!is.null(stored$validation)) {
  e <- stored$validation$ml_errors; e <- e[e$estimator %in% c("ML", "NN equal_b", "NN full (b_i)"), ]
  w <- reshape(e[, c("estimator", "parameter", "median_AE")], idvar = "parameter", timevar = "estimator", direction = "wide")
  names(w) <- c("rate", "ML", "network equal_b", "network full")
  w[2:4] <- lapply(w[2:4], fmt, d = 2)
  knitr::kable(w, row.names = FALSE, align = "lrrr", caption = "Median absolute error (log10) on 2,000 trees with equal initiation rates. For the full network the row b is its estimate of b_i.")
}

## ----mlprior-tips, echo = FALSE, eval = !is.null(stored$validation), fig.height = 3.6, fig.cap = "Median absolute error (log10) of maximum likelihood (orange, triangles) and of the equal_b network (blue, circles) against the number of tips, on the same 2,000 trees."----
grp <- cut(mt$tips, c(9, 20, 50, 100, 200, 500, 1000), labels = c("10-20", "21-50", "51-100", "101-200", "201-500", "501-1000"))
ng <- nlevels(grp)
op <- par(mfrow = c(1, 3), mar = c(5.4, 4.2, 2, 0.6), mgp = c(2.6, 0.7, 0))
for (p in c("b", "lambda", "durspec")) {
  m <- sapply(c("ml", "nn"), function(src) tapply(abs(mt[[paste0(src, "_", p)]] - mt[[paste0("truth_", p)]]), grp, stats::median, na.rm = TRUE))
  matplot(1:ng, m, type = "b", pch = c(17, 16), lty = 1, lwd = 2, col = c(col_ml, col_nn), xaxt = "n", ylim = c(0, 1.05 * max(m)), las = 1,
          xlab = "", ylab = "median absolute error (log10)", main = lab[[p]], cex.main = 1, cex.axis = 0.85)
  axis(1, at = 1:ng, labels = levels(grp), las = 2, cex.axis = 0.85); mtext("number of tips", side = 1, line = 4.2, cex = 0.8)
  if (p == "b") legend("topright", c("maximum likelihood", "network"), col = c(col_ml, col_nn), pch = c(17, 16), lty = 1, lwd = 2, bty = "n", cex = 0.9)
}
par(op)

## ----mlprior-numbers, include = FALSE-----------------------------------------
mc <- mean(mt$ml_status == "converged"); m0g <- mean(mt$ml_mu_g < -4, na.rm = TRUE); m0i <- mean(mt$ml_mu_i < -4, na.rm = TRUE)
closer <- function(p) mean(abs(mt[[paste0("nn_", p)]] - mt[[paste0("truth_", p)]]) < abs(mt[[paste0("ml_", p)]] - mt[[paste0("truth_", p)]]), na.rm = TRUE)

## ----sim2---------------------------------------------------------------------
pars2 <- c(b_g = 0.3, lambda = 0.3, b_i = 0.9, mu_g = 0.05, mu_i = 0.05)
set.seed(2)
tree2 <- pbd_sim_fast(pars2, age = 10)$tree

## ----sim2-check, include = FALSE----------------------------------------------
if (!identical(ape::write.tree(tree2), stored$example2$newick)) tree2 <- ape::read.tree(text = stored$example2$newick)
fit2 <- nn_or_stored(tree2, "full", stored$nn2_full)

## ----nn2, eval = FALSE--------------------------------------------------------
#  fit2 <- PBD_NN(tree2, type = "full", seed = 1, n_draws = 2000)

## ----nn2-print----------------------------------------------------------------
fit2

