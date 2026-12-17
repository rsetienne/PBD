# Re-simulation of the draws given up, step 2: one array task.
#   Rscript rerun_task.R <full|equal_b> <sample .rds of rerun_setup.R> <task (0, 1, ...)> <draws per task> <output .rds>
# For every draw: set.seed(seed) and prior_draw() give the rates again (checked against the stored rates), and pbd_sim_fast() runs with the arguments
# of sim_task.R, except a higher limit on the lineages (RERUN_MAX_LINEAGES) and a longer time limit (RERUN_TIME_LIMIT).  The simulation follows the
# same path as the first time up to the old limit and then goes on.  Trees with MIN_TIPS to MAX_TIPS tips get their summary statistics, as in
# sim_task.R, so that they could be added to the training data.
suppressMessages(library(PBD))
a <- commandArgs(TRUE); model <- a[1]; sfile <- a[2]; t <- as.integer(a[3]); per <- as.integer(a[4]); out <- a[5]
source("prior_def.R")
maxlin <- as.numeric(Sys.getenv("RERUN_MAX_LINEAGES", "2e8")); tlim <- as.numeric(Sys.getenv("RERUN_TIME_LIMIT", "1800"))
smp <- readRDS(sfile); stopifnot(smp$model == model)
rows <- seq(t * per + 1, min((t + 1) * per, nrow(smp$draws)))
pr <- prior_of(model); fn <- pbd_nn_feature_names()
peak_gb <- function() {                                   # the peak memory of this process so far (Linux)
  x <- tryCatch(grep("^VmHWM", readLines("/proc/self/status"), value = TRUE), error = function(e) character(0))
  if (length(x)) as.numeric(gsub("[^0-9]", "", x)) / 1024^2 else NA_real_
}
res <- vector("list", length(rows)); feats <- vector("list", length(rows))
for (k in seq_along(rows)) {
  i <- rows[k]; seed <- smp$draws$seed[i]
  set.seed(seed); th <- prior_draw(pr)
  stored <- as.numeric(smp$rates[i, pr$par])
  if (max(abs(th / stored - 1)) > 1e-9) stop("the rates of seed ", seed, " are not the stored ones: another prior or another version of R's random numbers?")
  t1 <- proc.time()[["elapsed"]]
  s <- pbd_sim_fast(PBD:::pbd_nn_sim_pars(th, model), age = 1, sampling = SAMPLING, cond = COND, max_lineages = maxlin,
                    max_species = MAX_TIPS, species_stop = SPECIES_STOP, maxtries = 1e5, time_limit = tlim)
  secs <- proc.time()[["elapsed"]] - t1
  tips <- if (s$status == "ok") s$n_species else NA_integer_
  outcome <- if (s$status != "ok") s$status else if (tips < MIN_TIPS) "fewer than MIN_TIPS" else if (tips > MAX_TIPS) "more than MAX_TIPS" else "window"
  res[[k]] <- data.frame(seed = seed, t(th), status_before = smp$draws$status_before[i], status = s$status, outcome = outcome, tips = tips,
                         n_good = if (s$status == "ok") s$n_good else NA, n_incipient = if (s$status == "ok") s$n_incipient else NA,
                         n_stored = s$n_stored, tries = s$tries, big_retries = s$big_retries, early_rejects = s$early_rejects,
                         early_violations = s$early_violations, secs = secs, peak_gb = peak_gb(), stringsAsFactors = FALSE)
  if (outcome == "window") {
    f <- tryCatch(pbd_nn_features(s$tree), error = function(e) rep(NA_real_, length(fn)))
    feats[[k]] <- c(seed = seed, th, tips = tips, n_good = s$n_good, n_incipient = s$n_incipient, tries = s$tries, secs = secs, f)
  }
  cat(sprintf("draw %d (seed %.0f, given up before at %s): %s, %s tips, %.3g lineages %s, %.0f s, peak %.1f GB\n", i, seed, smp$draws$status_before[i],
              outcome, format(tips), if (s$status == "ok") s$n_good + s$n_incipient else s$n_stored,
              if (s$status == "ok") "alive at the end" else "stored when stopped", secs, peak_gb()))
}
M <- do.call(rbind, feats[!vapply(feats, is.null, TRUE)])
saveRDS(list(model = model, task = t, results = do.call(rbind, res), M = M, max_lineages = maxlin, time_limit = tlim,
             pbd_version = as.character(packageVersion("PBD")), treestats_version = as.character(packageVersion("treestats"))), out)
