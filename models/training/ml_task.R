# Maximum likelihood (pbd_ML) on check trees, for the comparison with the neural networks.
#   Rscript ml_task.R <full|equal_b> <data folder> <task (0, 1, ...)> <trees per task> <number of trees> <output .rds> [seconds per fit]
# The likelihood of PBD (pbd_loglik) is that of the model with b_g = b_i (b), mu_g (mu_1), lambda (lambda_1) and mu_i (mu_2); all 4 are estimated
# (exteq = 0), conditioned on the survival of the crown (cond = 1), likelihood of the tree (btorph = 1), crown age (soc = 2).  The trees have crown age 1,
# so the estimates are per crown age, as the rates of the networks.  For the full model's trees (b_g != b_i) the likelihood is misspecified.
# Two starting points; the fit with the highest likelihood is kept:  (1) the true rates (for the full model b = sqrt(b_g * b_i)),
# (2) a start that does not know the truth: b = max(1, 1.5 ln(tips)), mu_1 = mu_2 = 0.2 b, lambda_1 = b.
suppressMessages(library(PBD))
a <- commandArgs(TRUE); model <- a[1]; datadir <- a[2]; task <- as.integer(a[3]); per <- as.integer(a[4]); ntot <- as.integer(a[5]); outfile <- a[6]
max_sec <- if (length(a) > 6) as.numeric(a[7]) else 1800
maxiter <- as.numeric(Sys.getenv("ML_MAXITER", "2000"))        # the default of pbd_ML for 4 free rates: 1000 * round(1.25^4) = 2000
# pbd_ML returns conv = 0 (converged), conv = -1 with estimates (subplex stopped at maxiter: the estimate is the best point found), or conv = -1 with all
# estimates -1 (failure).  A fit is usable if its estimates are >= 0 and its log-likelihood is finite; the usable fit with the highest likelihood is kept.
meta <- as.data.frame(readRDS(file.path(datadir, "meta_check.rds"))); brts_all <- readRDS(file.path(datadir, "check_brts.rds"))
ntot <- min(ntot, nrow(meta)); idx <- seq(task * per + 1, min((task + 1) * per, ntot))
if (task * per + 1 > ntot) { saveRDS(data.frame(), outfile); quit(save = "no") }
fit <- function(brts, init) {
  t0 <- Sys.time()
  r <- tryCatch({
    setTimeLimit(elapsed = max_sec, transient = TRUE)
    junk <- utils::capture.output(o <- suppressWarnings(pbd_ML(brts, initparsopt = init, idparsopt = 1:4, exteq = 0, cond = 1, btorph = 1, soc = 2, verbose = FALSE,
                                                                maxiter = maxiter)))
    o
  }, error = function(e) data.frame(b = NA, mu_1 = NA, lambda_1 = NA, mu_2 = NA, loglik = NA, df = 4, conv = if (grepl("time limit", conditionMessage(e))) -2 else -3))
  setTimeLimit(elapsed = Inf)
  r$secs <- as.numeric(difftime(Sys.time(), t0, units = "secs")); r
}
out <- list()
for (i in idx) {
  m <- meta[i, ]; brts <- brts_all[[i]]; n <- length(brts) + 1
  b_true <- if (model == "full") sqrt(m$b_g * m$b_i) else m$b
  starts <- list(truth = c(b_true, m$mu_g, m$lambda, m$mu_i), naive = { b0 <- max(1, 1.5 * log(n)); c(b0, 0.2 * b0, b0, 0.2 * b0) })
  fits <- lapply(starts, function(s) fit(brts, s))
  usable <- sapply(fits, function(f) !is.na(f$conv) && f$conv %in% c(0, -1) && is.finite(f$loglik) && all(is.finite(unlist(f[c("b", "mu_1", "mu_2")]))) && all(unlist(f[c("b", "mu_1", "lambda_1", "mu_2")]) >= 0))
  ll <- ifelse(usable, sapply(fits, function(f) f$loglik), -Inf)
  best <- if (all(ll == -Inf)) 1 else which.max(ll); f <- fits[[best]]
  status <- if (all(ll == -Inf)) "failed" else if (f$conv == 0) "converged" else "iteration limit"
  if (status == "failed") f[c("b", "mu_1", "lambda_1", "mu_2", "loglik")] <- NA
  ll_true <- tryCatch(pbd_loglik(c(b_true, m$mu_g, m$lambda, m$mu_i), pars2 = c(1, 1, 2, 0, "lsoda", 0, 0), brts = brts), error = function(e) NA)
  ds <- if (all(ll == -Inf)) NA else tryCatch(pbd_durspec_mean(c(f$b, f$lambda_1, f$mu_2)), error = function(e) NA)
  out[[length(out) + 1]] <- data.frame(row = i, seed = m$seed, tips = n, ml_b = f$b, ml_mu_g = f$mu_1, ml_lambda = f$lambda_1, ml_mu_i = f$mu_2, ml_durspec = ds,
                                       loglik = f$loglik, conv = f$conv, status = status, start = names(starts)[best], loglik_truth_start = ll[1], loglik_naive_start = ll[2],
                                       loglik_at_truth = ll_true, secs = sum(sapply(fits, `[[`, "secs")))
  cat(sprintf("tree %d (%d tips): %s, %s, %.1f s\n", i, n, status, paste(names(f)[1:5], signif(unlist(f[1:5]), 4), collapse = " "), out[[length(out)]]$secs))
}
saveRDS(do.call(rbind, out), outfile)
