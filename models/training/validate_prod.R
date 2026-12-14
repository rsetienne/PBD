# Build the model file and check it on the held-out check trees, with the R code that users run (PBD's own functions).
#   Rscript validate_prod.R <data folder> <full|equal_b> <model folder (member0..)> <output prefix> [posterior draws per tree]
# Writes <output prefix>_model.rds (the model file for PBD_NN) and <output prefix>_val.rds (all results), and prints the tables.
# Accuracy is measured on the log10 scale of the rates (per crown age); "relative width" is the width of the 90% interval divided by the width of the
# central 95% interval of the prior.  The mean duration of speciation (durspec, from b_i (or b), lambda and mu_i) is checked as well.
suppressMessages(library(PBD))
a <- commandArgs(TRUE); datadir <- a[1]; model_type <- a[2]; modeldir <- a[3]; outp <- a[4]; nd <- if (length(a) > 4) as.integer(a[5]) else 1000L
dims <- as.integer(strsplit(readLines(file.path(datadir, "dims.txt")), " ")[[1]]); n_all <- dims[1]; nf <- dims[2]; D <- dims[3]; n_train <- dims[4]; nc <- n_all - n_train
read_rows <- function(f, ncol, rows) { con <- file(f, "rb"); on.exit(close(con)); seek(con, (rows[1] - 1) * ncol * 4); matrix(readBin(con, "numeric", n = length(rows) * ncol, size = 4), ncol = ncol, byrow = TRUE) }
pr <- readRDS(file.path(datadir, "prior.rds"))
ref <- read_rows(file.path(datadir, "X.bin"), nf, 1:min(n_train, 200000)); colnames(ref) <- pr$feature_names
chk <- (n_train + 1):n_all; F <- read_rows(file.path(datadir, "X.bin"), nf, chk); Zc <- read_rows(file.path(datadir, "Z.bin"), D, chk)
meta <- as.data.frame(readRDS(file.path(datadir, "meta_check.rds"))); stopifnot(nrow(meta) == nc); S <- meta$tips
prior <- PBD:::pbd_nn_lognormal_prior(model_type, pr$L, pr$U)
model <- PBD:::pbd_nn_build_model(modeldir, model_type, ref, prior, window = c(pr$min_tips, pr$max_tips),
                                  info = list(n_train = n_train, n_members = length(list.files(modeldir, "^member")), sampling = pr$sampling, cond = pr$cond,
                                              max_species = pr$max_species, max_lineages = pr$max_lineages, treestats_version = pr$treestats_version),
                                  file = paste0(outp, "_model.rds"))
pn <- model$par; truth <- log10(exp(Zc)); colnames(truth) <- pn
# held-out loss per tree: -log q(true ln rates) of the ensemble, and of every member
nll <- -PBD:::pbd_nn_ensemble_logq(model, F, Zc)
Xs <- sweep(sweep(F, 2, model$x_mean), 2, model$x_sd, "/"); Zs <- sweep(sweep(Zc, 2, model$z_mean), 2, model$z_sd, "/")
nll_members <- -colMeans(matrix(sapply(model$members, function(m) PBD:::pbd_nn_logp(m, Xs, Zs)), nrow = nc)) + sum(log(model$z_sd))
# the mean duration of speciation (per crown age) and, for the full model, the ratio b_i / b_g
th_true <- exp(Zc); colnames(th_true) <- pn
bi_name <- if (model_type == "full") "b_i" else "b"
ds_true <- log10(PBD:::pbd_nn_durspec_mean(th_true[, bi_name], th_true[, "lambda"], th_true[, "mu_i"]))
ext <- c(pn, "durspec", if (model_type == "full") "b_i_over_b_g")
truth_ext <- cbind(truth, durspec = ds_true, if (model_type == "full") cbind(b_i_over_b_g = truth[, "b_i"] - truth[, "b_g"]))
set.seed(2026); levs <- c(0.5, 0.8, 0.9, 0.95); K <- length(ext)
med <- lo <- hi <- matrix(0, nc, K, dimnames = list(NULL, ext)); rk <- matrix(0L, nc, K); cov_in <- array(FALSE, c(nc, K, length(levs))); share_out <- numeric(nc); p_bi_gt_bg <- rep(NA_real_, nc)
t0 <- Sys.time(); blocks <- split(seq_len(nc), ceiling(seq_len(nc) / 2000))
for (b in blocks) {
  dr <- PBD:::pbd_nn_posterior(model, F[b, , drop = FALSE], nd)
  for (ii in seq_along(b)) {
    i <- b[ii]; th <- dr[[ii]]; share_out[i] <- attr(th, "share_outside")
    Ld <- cbind(log10(th), durspec = log10(PBD:::pbd_nn_durspec_mean(th[, bi_name], th[, "lambda"], th[, "mu_i"])))
    if (model_type == "full") { Ld <- cbind(Ld, b_i_over_b_g = log10(th[, "b_i"]) - log10(th[, "b_g"])); p_bi_gt_bg[i] <- mean(th[, "b_i"] > th[, "b_g"]) }
    med[i, ] <- apply(Ld, 2, stats::median)
    for (j in 1:K) {
      x <- Ld[, j]; rk[i, j] <- sum(x < truth_ext[i, j])
      for (l in seq_along(levs)) {
        q <- stats::quantile(x, c((1 - levs[l]) / 2, 1 - (1 - levs[l]) / 2), names = FALSE)
        cov_in[i, j, l] <- truth_ext[i, j] >= q[1] & truth_ext[i, j] <= q[2]
        if (levs[l] == 0.9) { lo[i, j] <- q[1]; hi[i, j] <- q[2] }
      }
    }
  }
  cat("posterior draws for", max(b), "of", nc, "trees\n")
}
secs <- as.numeric(difftime(Sys.time(), t0, units = "secs")); width <- hi - lo
prior_w <- matrix(c(log10(prior$U / prior$L), rep(NA, K - D)), nc, K, byrow = TRUE)
res <- list(type = model_type, par = pn, ext = ext, nll = nll, nll_members = nll_members, ntrain = n_train, nd = nd, secs_posterior = secs, n = nc, meta = meta,
            truth = truth_ext, med = med, lo90 = lo, hi90 = hi, rank = rk, cov = cov_in, levs = levs, prior = prior, S = S, share_outside = share_out, p_bi_gt_bg = p_bi_gt_bg)
cv <- function(idx, l) colMeans(matrix(cov_in[idx, , l], ncol = K))
tab <- function(idx) data.frame(parameter = ext, n = length(idx), MAE_log10 = colMeans(abs(med[idx, , drop = FALSE] - truth_ext[idx, , drop = FALSE])),
                                RMSE_log10 = sqrt(colMeans((med[idx, , drop = FALSE] - truth_ext[idx, , drop = FALSE])^2)),
                                bias_log10 = colMeans(med[idx, , drop = FALSE] - truth_ext[idx, , drop = FALSE]),
                                rel_width90 = colMeans(width[idx, , drop = FALSE] / prior_w[idx, , drop = FALSE]),
                                cov50 = cv(idx, 1), cov80 = cv(idx, 2), cov90 = cv(idx, 3), cov95 = cv(idx, 4), row.names = NULL)
res$overall <- tab(seq_len(nc)); res$loss <- mean(nll); res$loss_members <- nll_members
tb <- cut(S, c(9, 20, 50, 100, 200, 500, 1000), labels = c("10-20", "21-50", "51-100", "101-200", "201-500", "501-1000"))
res$by_tips <- do.call(rbind, lapply(levels(tb), function(k) if (any(tb == k)) cbind(group = k, tab(which(tb == k))))); res$loss_by_tips <- tapply(nll, tb, mean); res$n_by_tips <- table(tb)
res$rank_hist <- sapply(1:K, function(j) tabulate(pmin(10, floor(rk[, j] / (nd + 1) * 10) + 1), 10)); colnames(res$rank_hist) <- ext
res$rank_chisq <- apply(res$rank_hist, 2, function(h) sum((h - sum(h) / 10)^2 / (sum(h) / 10)))
d2 <- rowSums(((Xs %*% model$ref$V)^2) %*% diag(1 / model$ref$lam, length(model$ref$lam)))
res$warn_rate <- c(mahal = mean(d2 > model$ref$thr), outside_range = mean(rowSums(PBD:::pbd_nn_outside_range(F, model$ref)) > 0), share_outside_above_1pct = mean(share_out > 0.01))
if (model_type == "full") {   # is the sign of b_i - b_g recovered?  Brier score of P(b_i > b_g), and how often P > 0.95 or < 0.05 is right
  y <- as.numeric(truth[, "b_i"] > truth[, "b_g"]); p <- p_bi_gt_bg
  res$sign_bi_bg <- c(brier = mean((p - y)^2), brier_prior = 0.25, share_confident = mean(p > 0.95 | p < 0.05),
                      correct_when_confident = mean(((p > 0.95) & y == 1) | ((p < 0.05) & y == 0)) / max(mean(p > 0.95 | p < 0.05), 1e-12))
}
saveRDS(res, paste0(outp, "_val.rds"))
cat("== ", model_type, " training trees", n_train, " check trees", nc, " posterior time", round(secs, 1), "s for", nc, "x", nd, "draws\n")
print(format(res$overall, digits = 3), row.names = FALSE)
cat("held-out loss -log q(true ln rates): ensemble", round(res$loss, 3), " members", paste(round(nll_members, 3), collapse = " "), "\nby tips:", paste(names(res$loss_by_tips), round(res$loss_by_tips, 3), collapse = "; "), "\n")
cat("rank chi-square (9 df; 95% limit 16.9):", paste(ext, round(res$rank_chisq, 1), collapse = ", "), "\nwarning rates:", paste(names(res$warn_rate), round(res$warn_rate, 4), collapse = ", "), "\n")
if (!is.null(res$sign_bi_bg)) cat("sign of b_i - b_g:", paste(names(res$sign_bi_bg), round(res$sign_bi_bg, 3), collapse = ", "), "\n")
