# Tables and figures of the run: the validation of both networks, and the comparison with maximum likelihood.
#   Rscript report_prod.R <run folder> <output folder> [model file full] [model file equal_b]
# Reads <run>/val_<model>_val.rds, <run>/ml/ml_<model>_*.rds and <run>/data_<model>/; writes <output>/report.md, <output>/*.csv and figures (pdf, png).
#
# The comparison where the likelihood is the right model: the check trees of the equal_b model (b_g = b_i = b).  On the same trees:
#   ML        pbd_ML with 4 free rates (b, lambda, mu_g, mu_i), best of two starts (ml_task.R)
#   NN equal  the posterior median of the equal_b network (the same model as ML)
#   NN full   the posterior median of the full network (b_g and b_i estimated separately; both compared with the true b)
# and, as an extra, the check trees of the full model (b_g != b_i), where ML (with b_g = b_i) is misspecified and the full network is not.
# Errors are on the log10 scale of the rates per crown age.  ML estimates of 0 (extinction) or infinity (completion) are limited to 1e-4 and 1e5 before
# taking log10 (the share of such estimates is in the tables).
suppressMessages(library(PBD))
a <- commandArgs(TRUE); run <- a[1]; outd <- a[2]
mf <- c(full = if (length(a) > 2) a[3] else "", equal_b = if (length(a) > 3) a[4] else "")
dir.create(outd, showWarnings = FALSE, recursive = TRUE)
md <- character(0); add <- function(...) md <<- c(md, ...)
fmt_tab <- function(d, digits = 3) {
  d <- as.data.frame(d)
  for (j in seq_along(d)) if (is.numeric(d[[j]])) d[[j]] <- if (all(d[[j]] == round(d[[j]]), na.rm = TRUE)) format(d[[j]]) else formatC(d[[j]], digits = digits, format = "fg", flag = "#")
  c(paste("|", paste(names(d), collapse = " | "), "|"), paste("|", paste(rep("---", ncol(d)), collapse = " | "), "|"),
    apply(d, 1, function(r) paste("|", paste(trimws(r), collapse = " | "), "|")), "")
}
read_rows <- function(f, ncol, rows) { con <- file(f, "rb"); on.exit(close(con)); seek(con, (rows[1] - 1) * ncol * 4); matrix(readBin(con, "numeric", n = length(rows) * ncol, size = 4), ncol = ncol, byrow = TRUE) }
check_features <- function(model) {
  dd <- file.path(run, paste0("data_", model)); dims <- as.integer(strsplit(readLines(file.path(dd, "dims.txt")), " ")[[1]])
  read_rows(file.path(dd, "X.bin"), dims[2], (dims[4] + 1):dims[1])
}
add(paste0("# PBD_NN: validation and comparison with maximum likelihood (", format(Sys.time(), "%Y-%m-%d %H:%M"), ")"), "",
    paste0("Run folder: `", normalizePath(run), "`. PBD ", as.character(packageVersion("PBD")), ", treestats ", as.character(packageVersion("treestats")), "."), "")

# ---- 1. validation of the two networks --------------------------------------------------------------------
val <- list()
for (model in c("full", "equal_b")) {
  f <- file.path(run, paste0("val_", model, "_val.rds")); if (!file.exists(f)) { add(paste0("(no validation of the ", model, " model)"), ""); next }
  v <- readRDS(f); val[[model]] <- v
  add(paste0("## 1", if (model == "full") "a" else "b", ". Network `", model, "` on ", v$n, " held-out check trees (", v$ntrain, " training trees)"), "",
      paste0("Held-out loss (mean -log q of the true ln rates): ", round(v$loss, 3), "; members: ", paste(round(v$loss_members, 3), collapse = ", "), "."), "",
      "Posterior median against the truth (log10 of the rates per crown age; durspec = mean duration of speciation), width of the 90% interval relative to the prior, and coverage of the central intervals:", "")
  add(fmt_tab(v$overall))
  add("By number of tips (MAE of log10, coverage of the 90% interval):", "")
  bt <- v$by_tips; w <- reshape(bt[, c("group", "parameter", "MAE_log10")], idvar = "parameter", timevar = "group", direction = "wide"); names(w) <- sub("MAE_log10.", "MAE ", names(w))
  w2 <- reshape(bt[, c("group", "parameter", "cov90")], idvar = "parameter", timevar = "group", direction = "wide"); names(w2) <- sub("cov90.", "cov90 ", names(w2))
  add(fmt_tab(cbind(w, w2[, -1])))
  add(paste0("Rank statistics (chi-square, 9 df, 95% limit 16.9): ", paste(names(v$rank_chisq), round(v$rank_chisq, 1), collapse = ", "), "."), "",
      paste0("Warning rates on the check trees: ", paste(names(v$warn_rate), signif(v$warn_rate, 3), collapse = ", "), "."), "")
  if (!is.null(v$sign_bi_bg)) add(paste0("Is b_i > b_g? Brier score of the posterior probability ", round(v$sign_bi_bg["brier"], 3), " (0.25 without information); share of trees with P(b_i > b_g) above 0.95 or below 0.05: ",
                                         round(v$sign_bi_bg["share_confident"], 3), ", of which correct: ", round(v$sign_bi_bg["correct_when_confident"], 3), "."), "")
  write.csv(v$overall, file.path(outd, paste0("validation_", model, ".csv")), row.names = FALSE)
}

# ---- 2. maximum likelihood --------------------------------------------------------------------------------
read_ml <- function(model) { fs <- list.files(file.path(run, "ml"), paste0("^ml_", model, "_[0-9]+\\.rds$"), full.names = TRUE); if (!length(fs)) return(NULL); d <- do.call(rbind, lapply(fs, readRDS)); d[order(d$row), ] }
lim <- function(x) log10(pmin(pmax(x, 1e-4), 1e5))
err_tab <- function(est, truth, names_) {
  do.call(rbind, lapply(seq_along(names_), function(j) { e <- est[, j] - truth[, j]; ok <- is.finite(e)
    data.frame(parameter = names_[j], n = sum(ok), MAE_log10 = mean(abs(e[ok])), median_AE = stats::median(abs(e[ok])), RMSE_log10 = sqrt(mean(e[ok]^2)), bias_log10 = mean(e[ok])) }))
}
ml_figure <- function(file, truth, ests, labs, main) {
  for (dev in c("pdf", "png")) {
    if (dev == "png" && !capabilities("png")) next
    if (dev == "pdf") grDevices::pdf(paste0(file, ".pdf"), width = 3 * length(labs), height = 3 * length(ests)) else grDevices::png(paste0(file, ".png"), width = 300 * length(labs), height = 300 * length(ests), res = 100)
    graphics::par(mfrow = c(length(ests), length(labs)), mar = c(4, 4, 2, 1), mgp = c(2.2, 0.7, 0))
    for (k in seq_along(ests)) for (j in seq_along(labs)) {
      x <- truth[, j]; y <- ests[[k]][, j]; r <- range(c(x, y), finite = TRUE)
      graphics::plot(x, y, pch = 16, cex = 0.35, col = grDevices::adjustcolor("black", 0.35), xlim = r, ylim = r, xlab = paste("true log10", labs[j]), ylab = paste(names(ests)[k], "log10"), main = if (k == 1) main[j] else "")
      graphics::abline(0, 1, col = "red")
    }
    grDevices::dev.off()
  }
}
nn_on_trees <- function(model_file, F, nd = 500) {
  m <- readRDS(model_file); set.seed(7); med <- matrix(NA, nrow(F), length(m$par), dimnames = list(NULL, m$par)); lo <- hi <- med
  for (b in split(seq_len(nrow(F)), ceiling(seq_len(nrow(F)) / 1000))) {
    dr <- PBD:::pbd_nn_posterior(m, F[b, , drop = FALSE], nd)
    for (ii in seq_along(b)) { L <- log10(dr[[ii]]); med[b[ii], ] <- apply(L, 2, stats::median); lo[b[ii], ] <- apply(L, 2, stats::quantile, 0.05); hi[b[ii], ] <- apply(L, 2, stats::quantile, 0.95) }
  }
  list(med = med, lo = lo, hi = hi, par = m$par)
}

ml_e <- read_ml("equal_b")
if (!is.null(ml_e) && !is.null(val$equal_b)) {
  v <- val$equal_b; rows <- ml_e$row
  truth <- v$truth[rows, c("b", "lambda", "mu_g", "mu_i", "durspec")]
  ml <- cbind(lim(ml_e$ml_b), lim(ml_e$ml_lambda), lim(ml_e$ml_mu_g), lim(ml_e$ml_mu_i), lim(ml_e$ml_durspec))
  ok_ml <- ml_e$status == "converged"; got_ml <- ml_e$status != "failed"
  nn_e <- v$med[rows, c("b", "lambda", "mu_g", "mu_i", "durspec")]
  pn <- c("b", "lambda", "mu_g", "mu_i", "durspec")
  ests <- list(ML = ml, `NN equal_b` = nn_e)
  if (nzchar(mf["full"]) && file.exists(mf["full"])) {        # the full network on the same trees (true b_g = b_i = b)
    F <- check_features("equal_b"); nf <- nn_on_trees(mf["full"], F[rows, , drop = FALSE])
    m <- readRDS(mf["full"]); set.seed(8); dsf <- sapply(PBD:::pbd_nn_posterior(m, F[rows, , drop = FALSE], 500), function(th) stats::median(log10(PBD:::pbd_nn_durspec_mean(th[, "b_i"], th[, "lambda"], th[, "mu_i"]))))
    ests$`NN full (b_g)` <- cbind(nf$med[, "b_g"], nf$med[, "lambda"], nf$med[, "mu_g"], nf$med[, "mu_i"], dsf)
    ests$`NN full (b_i)` <- cbind(nf$med[, "b_i"], nf$med[, "lambda"], nf$med[, "mu_g"], nf$med[, "mu_i"], dsf)
    full_on_equal <- data.frame(row = rows, b_g = nf$med[, "b_g"], b_i = nf$med[, "b_i"], cov90_bg = truth[, "b"] >= nf$lo[, "b_g"] & truth[, "b"] <= nf$hi[, "b_g"],
                                cov90_bi = truth[, "b"] >= nf$lo[, "b_i"] & truth[, "b"] <= nf$hi[, "b_i"], log10_ratio = nf$med[, "b_i"] - nf$med[, "b_g"])
    write.csv(full_on_equal, file.path(outd, "full_network_on_equal_b_trees.csv"), row.names = FALSE)
  }
  tabs <- do.call(rbind, lapply(names(ests), function(k) cbind(estimator = k, err_tab(ests[[k]][got_ml, , drop = FALSE], truth[got_ml, , drop = FALSE], pn))))
  tabs_conv <- do.call(rbind, lapply(names(ests), function(k) cbind(estimator = k, err_tab(ests[[k]][ok_ml, , drop = FALSE], truth[ok_ml, , drop = FALSE], pn))))
  add(paste0("## 2. Maximum likelihood against the networks on ", nrow(ml_e), " check trees of the equal_b model (b_g = b_i)"), "",
      paste0("ML converged on ", sum(ok_ml), " trees (", round(100 * mean(ok_ml), 1), "%), stopped at the iteration limit of pbd_ML (the estimate is the best point found) on ",
             sum(ml_e$status == "iteration limit"), ", and failed on ", sum(ml_e$status == "failed"), "; median time per tree (two starts) ", round(stats::median(ml_e$secs), 1), " s. ",
             "The start at the true rates gave the best likelihood on ", round(100 * mean(ml_e$start == "truth"), 1), "% of the trees. ",
             "ML estimates at the edge: mu_g < 1e-4 in ", round(100 * mean(ml_e$ml_mu_g < 1e-4, na.rm = TRUE), 1), "%, mu_i < 1e-4 in ", round(100 * mean(ml_e$ml_mu_i < 1e-4, na.rm = TRUE), 1),
             "%, lambda > 1e5 in ", round(100 * mean(ml_e$ml_lambda > 1e5, na.rm = TRUE), 1), "% of the trees."), "",
      "Error of the estimates (log10 of the rates per crown age; for the networks the posterior median), on the trees where ML gave an estimate (converged or at the iteration limit):", "")
  add(fmt_tab(tabs))
  add("Only the trees on which ML converged:", "", fmt_tab(tabs_conv))
  # per tree: is the network closer to the truth than ML?
  closer <- sapply(seq_along(pn), function(j) mean(abs(nn_e[got_ml, j] - truth[got_ml, j]) < abs(ml[got_ml, j] - truth[got_ml, j]), na.rm = TRUE))
  add(paste0("Share of the trees (where ML gave an estimate) on which the equal_b network is closer to the truth than ML: ", paste(pn, round(closer, 3), collapse = ", "), "."), "")
  if (exists("full_on_equal")) add(paste0("The full network on these trees (true b_g = b_i): the 90% interval of b_g contains the true b in ", round(100 * mean(full_on_equal$cov90_bg), 1),
                                          "% of the trees, that of b_i in ", round(100 * mean(full_on_equal$cov90_bi), 1), "%; median of log10(b_i / b_g) ", round(stats::median(full_on_equal$log10_ratio), 3), "."), "")
  tb <- cut(ml_e$tips, c(9, 20, 50, 100, 200, 500, 1000), labels = c("10-20", "21-50", "51-100", "101-200", "201-500", "501-1000"))
  bytips <- do.call(rbind, lapply(levels(tb), function(g) { i <- which(tb == g & got_ml); if (!length(i)) return(NULL)
    e <- sapply(pn, function(p) c(ML = mean(abs(ml[i, match(p, pn)] - truth[i, p]), na.rm = TRUE), NN = mean(abs(nn_e[i, p] - truth[i, p]))))
    data.frame(tips = g, n = length(i), t(stats::setNames(as.vector(e), paste(rep(pn, each = 2), c("ML", "NN"))))) }))
  if (!is.null(bytips)) { add("MAE of log10 by number of tips (trees where ML gave an estimate), ML against the equal_b network:", ""); add(fmt_tab(bytips)) }
  write.csv(cbind(ml_e, truth = truth, nn_equal_b = nn_e), file.path(outd, "ml_vs_nn_equal_b.csv"), row.names = FALSE)
  write.csv(tabs, file.path(outd, "ml_vs_nn_equal_b_errors.csv"), row.names = FALSE)
  ml_figure(file.path(outd, "ml_vs_nn_equal_b"), truth, ests[1:min(3, length(ests))], pn, c("b", "lambda", "mu_g", "mu_i", "mean duration of speciation"))
  add("Figure: `ml_vs_nn_equal_b.pdf` (true against estimated, log10; rows: ML, equal_b network, full network).", "")
}

ml_f <- read_ml("full")
if (!is.null(ml_f) && !is.null(val$full)) {
  v <- val$full; rows <- ml_f$row; pn <- c("lambda", "mu_g", "mu_i", "durspec")
  truth <- v$truth[rows, pn]; ok_ml <- ml_f$status == "converged"; got_ml <- ml_f$status != "failed"
  ml <- cbind(lim(ml_f$ml_lambda), lim(ml_f$ml_mu_g), lim(ml_f$ml_mu_i), lim(ml_f$ml_durspec))
  nn <- v$med[rows, pn]
  tabs <- rbind(cbind(estimator = "ML (b_g = b_i, misspecified)", err_tab(ml[got_ml, , drop = FALSE], truth[got_ml, , drop = FALSE], pn)),
                cbind(estimator = "NN full", err_tab(nn[got_ml, , drop = FALSE], truth[got_ml, , drop = FALSE], pn)))
  bt <- data.frame(true_log10_bg = v$truth[rows, "b_g"], true_log10_bi = v$truth[rows, "b_i"], ml_log10_b = lim(ml_f$ml_b))
  # which of b_g and b_i does the ML estimate of b follow?  (Spearman correlations on the trees where ML gave an estimate)
  cg <- if (sum(got_ml) > 5) stats::cor(bt$ml_log10_b[got_ml], bt$true_log10_bg[got_ml], method = "spearman") else NA
  ci <- if (sum(got_ml) > 5) stats::cor(bt$ml_log10_b[got_ml], bt$true_log10_bi[got_ml], method = "spearman") else NA
  btxt <- if (is.na(cg)) "(too few fits for the correlation of the ML estimate of b with b_g and b_i)" else
    paste0("Spearman correlation of the ML estimate of b with the true b_g: ", round(cg, 3), ", with the true b_i: ", round(ci, 3), ".")
  add(paste0("## 3. The full model's check trees (b_g != b_i): ML with b_g = b_i (misspecified) against the full network, ", nrow(ml_f), " trees"), "",
      paste0("ML converged on ", round(100 * mean(ok_ml), 1), "% of the trees, stopped at the iteration limit on ", round(100 * mean(ml_f$status == "iteration limit"), 1),
             "% and failed on ", round(100 * mean(ml_f$status == "failed"), 1), "%. ", btxt), "", "Errors on the trees where ML gave an estimate:", "", fmt_tab(tabs))
  write.csv(cbind(ml_f, truth = truth, nn_full = nn), file.path(outd, "ml_vs_nn_full.csv"), row.names = FALSE)
  ml_figure(file.path(outd, "ml_vs_nn_full"), truth, list(`ML (b_g = b_i)` = ml, `NN full` = nn), pn, c("lambda", "mu_g", "mu_i", "mean duration of speciation"))
  add("Figure: `ml_vs_nn_full.pdf`.", "")
}
writeLines(md, file.path(outd, "report.md")); cat(md, sep = "\n")
