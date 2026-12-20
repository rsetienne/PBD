# Re-simulation of the draws given up, step 4: how do the trained networks do on the trees of the window that the re-simulation found, the trees
# that were missing from the training data?
#   Rscript rerun_network_check.R <run folder (run_v2)> <folder of the model files (..)> [<suffix of the model files (_v2)>]
# Reads <run>/rerun/rerun_results_<model>.rds (rerun_summary.R) and the validation <run>/val_<model>_val.rds, and the models
# <folder>/PBD_NN_<model><suffix>.rds. Writes <run>/rerun/network_check.csv and network_check.txt (and prints the latter).
# Three groups of trees are compared: the missing trees, the check trees of the validation in the corner (b_i, or b, above 15 and lambda
# below 0.003 per crown age) and all check trees. The missing trees lie deeper in the corner than the check trees there, so they are also
# compared with what check trees with the same true rates and number of tips give (linear and logistic regressions on the check trees with
# log10 b above 0.9 and log10 lambda below -1.5).
options(width = 200)
suppressMessages(library(PBD))
a <- commandArgs(TRUE); run <- a[1]; mdir <- a[2]; suffix <- if (length(a) >= 3) a[3] else "_v2"
set.seed(20261219)
corner <- function(b, la) b > 15 & la < 3e-3
tab <- list(); txt <- c(sprintf("The networks on the trees that were missing from the training data (%s)", format(Sys.time(), "%Y-%m-%d %H:%M")), "",
                       "bias and MAE: of the log10 posterior median; cover90: share of the 90% intervals that contain the true value; mean_rank: of the true value",
                       "among the posterior draws (0.5 if unbiased); width90: of the 90% interval (log10). Rates per crown age; durspec: mean duration of speciation.", "")
for (type in c("full", "equal_b")) {
  rr <- readRDS(file.path(run, "rerun", paste0("rerun_results_", type, ".rds")))
  val <- readRDS(file.path(run, paste0("val_", type, "_val.rds")))
  m <- PBD:::pbd_nn_load_model(file.path(mdir, paste0("PBD_NN_", type, suffix, ".rds")), type)
  M <- rr$M; F <- M[, m$feature_names, drop = FALSE]
  ok <- rowSums(!is.finite(F)) == 0; M <- M[ok, , drop = FALSE]; F <- F[ok, , drop = FALSE]
  post <- PBD:::pbd_nn_posterior(m, F, n_draws = 1000)
  ext <- colnames(val$truth); bn <- if (type == "full") "b_i" else "b"
  derive <- function(th) {                     # the quantities of the validation, log10, from rates per crown age
    d <- th[, intersect(ext, colnames(th)), drop = FALSE]
    if ("durspec" %in% ext) d <- cbind(d, durspec = PBD:::pbd_nn_durspec_mean(th[, bn], th[, "lambda"], th[, "mu_i"]))
    if ("b_i_over_b_g" %in% ext) d <- cbind(d, b_i_over_b_g = th[, "b_i"] / th[, "b_g"])
    log10(d[, ext, drop = FALSE])
  }
  truth <- derive(M[, m$par, drop = FALSE]); q <- lapply(post, derive)
  med <- t(sapply(q, function(x) apply(x, 2, stats::median)))
  lo <- t(sapply(q, function(x) apply(x, 2, stats::quantile, 0.05))); hi <- t(sapply(q, function(x) apply(x, 2, stats::quantile, 0.95)))
  rank <- t(sapply(seq_along(q), function(i) colMeans(sweep(q[[i]], 2, truth[i, ], "<"))))
  inc <- sapply(post, function(x) PBD:::pbd_nn_share_incomplete(x, PBD:::pbd_nn_incomplete_region(m)))
  vc <- corner(10^val$truth[, bn], 10^val$truth[, "lambda"])
  grp <- list(missing = list(truth = truth, med = med, lo = lo, hi = hi, rank = rank),
              check_corner = list(truth = val$truth[vc, ], med = val$med[vc, ], lo = val$lo90[vc, ], hi = val$hi90[vc, ], rank = val$rank[vc, ] / val$nd),
              check_all = list(truth = val$truth, med = val$med, lo = val$lo90, hi = val$hi90, rank = val$rank / val$nd))
  t1 <- do.call(rbind, lapply(names(grp), function(g) {
    x <- grp[[g]]
    data.frame(model = type, trees = g, n = nrow(x$truth), quantity = ext, bias = colMeans(x$med - x$truth), MAE = colMeans(abs(x$med - x$truth)),
               cover90 = colMeans(x$lo <= x$truth & x$truth <= x$hi), mean_rank = colMeans(x$rank), width90 = colMeans(x$hi - x$lo), row.names = NULL)
  }))
  # the missing trees against check trees with the same true rates and number of tips
  nb <- val$truth[, bn] > 0.9 & val$truth[, "lambda"] < -1.5
  X <- data.frame(ll = val$truth[nb, "lambda"], lb = val$truth[nb, bn], lt = log10(val$meta$tips[nb]))
  nd <- data.frame(ll = truth[, "lambda"], lb = truth[, bn], lt = log10(M[, "tips"]))
  t2 <- do.call(rbind, lapply(c(bn, "lambda", "durspec"), function(p) {
    err <- val$med[nb, p] - val$truth[nb, p]; cov <- val$lo90[nb, p] <= val$truth[nb, p] & val$truth[nb, p] <= val$hi90[nb, p]
    data.frame(model = type, trees = "check, same rates and tips", n = sum(nb), quantity = p,
               bias = mean(stats::predict(stats::lm(err ~ ll + lb + lt, data = cbind(X, err = err)), nd)), MAE = NA,
               cover90 = mean(stats::predict(stats::glm(cov ~ ll + lb + lt, family = stats::binomial, data = cbind(X, cov = cov)), nd, type = "response")),
               mean_rank = NA, width90 = NA)
  }))
  tab[[type]] <- rbind(t1, t2)
  fl <- 10^(med[, "lambda"] - truth[, "lambda"])
  txt <- c(txt, sprintf("== %s: %d missing trees (tips: median %d; true log10 lambda: median %.2f, %.2f to %.2f), %d check trees in the corner (tips: median %d; log10 lambda: median %.2f)",
                        type, nrow(M), as.integer(stats::median(M[, "tips"])), stats::median(truth[, "lambda"]), min(truth[, "lambda"]), max(truth[, "lambda"]),
                        sum(vc), as.integer(stats::median(val$meta$tips[vc])), stats::median(val$truth[vc, "lambda"])),
           sprintf("the warning of PBD_NN() (more than 5%% of the posterior in the corner) is given for %d of the %d missing trees (share of the posterior in the corner: median %.2f)",
                   sum(inc > 0.05), length(inc), stats::median(inc)),
           sprintf("lambda of the missing trees is overestimated by a factor: median %.2f (90%% of the trees: %.2f to %.2f)", stats::median(fl), stats::quantile(fl, 0.05), stats::quantile(fl, 0.95)),
           utils::capture.output(print(format(tab[[type]], digits = 3), row.names = FALSE)), "")
}
dir.create(file.path(run, "rerun"), showWarnings = FALSE)
utils::write.csv(do.call(rbind, tab), file.path(run, "rerun", "network_check.csv"), row.names = FALSE)
writeLines(txt, file.path(run, "rerun", "network_check.txt")); cat(txt, sep = "\n")
