# Re-simulation of the draws given up, step 3: what came out, and what it means for the training data.
#   Rscript rerun_summary.R <run folder (run_v2)> <model> [<model> ...]
# Reads <run>/rerun/sample_<model>.rds, <run>/rerun/rerun_<model>_*.rds, <run>/data_<model>/bad_draws.rds and meta_train.rds; writes
# <run>/rerun/rerun_summary.txt (and prints it) and <run>/rerun/rerun_results_<model>.rds (one row per draw, and the summary statistics of the trees
# of the window).  The corner of the prior: b_i (full) or b (equal_b) above 15 and lambda below 0.003 per crown age.
a <- commandArgs(TRUE); run <- a[1]; models <- a[-1]
source("prior_def.R")
pct <- function(x) sprintf("%.1f%%", 100 * x)
ci <- function(k, n) if (n > 0) stats::binom.test(k, n)$conf.int else c(NA, NA)       # exact 95% interval of a proportion
txt <- c(sprintf("Re-simulation of the draws given up (%s)", format(Sys.time(), "%Y-%m-%d %H:%M")), "")
for (model in models) {
  smp <- readRDS(file.path(run, "rerun", paste0("sample_", model, ".rds")))
  fs <- list.files(file.path(run, "rerun"), paste0("^rerun_", model, "_[0-9]+\\.rds$"), full.names = TRUE)
  rr <- lapply(fs, readRDS)
  Rall <- do.call(rbind, lapply(rr, `[[`, "results")); M <- do.call(rbind, lapply(rr, `[[`, "M"))
  n_planned <- nrow(smp$draws)
  # the shares are estimated on the draws given up at the emergency brake (a random sample of them); the few draws given up at the time limit are
  # all re-simulated and reported apart
  R <- Rall[Rall$status_before == "many_lineages", , drop = FALSE]; Rt <- Rall[Rall$status_before == "time_limit", , drop = FALSE]
  n <- nrow(R)
  bpar <- if (model == "full") "b_i" else "b"
  corner <- function(b, la) b > 15 & la < 3e-3
  out <- table(factor(R$outcome, levels = c("window", "more than MAX_TIPS", "too many species", "fewer than MIN_TIPS", "too many lineages", "time limit", "no surviving clade")))
  k_win <- out[["window"]]; k_open <- out[["too many lineages"]] + out[["time limit"]]
  f_lo <- k_win / n; f_hi <- (k_win + k_open) / n                    # share of the window: the draws still open count as no / as yes
  # the training trees and the draws given up, in all and in the corner
  meta <- readRDS(file.path(run, paste0("data_", model), "meta_train.rds"))
  n_train <- nrow(meta); n_train_c <- sum(corner(meta[, bpar], meta[, "lambda"])); rm(meta); invisible(gc())
  b <- readRDS(file.path(run, paste0("data_", model), "bad_draws.rds")); n_time <- sum(b[, "status"] == "time_limit")
  b <- b[b[, "status"] == "many_lineages", , drop = FALSE]
  n_given <- nrow(b); n_given_c <- sum(corner(as.numeric(b[, bpar]), as.numeric(b[, "lambda"])))
  inc <- corner(R[[bpar]], R$lambda); n_c <- sum(inc); kc_win <- sum(R$outcome[inc] == "window"); kc_open <- sum(R$outcome[inc] %in% c("too many lineages", "time limit"))
  fc_lo <- if (n_c) kc_win / n_c else NA; fc_hi <- if (n_c) (kc_win + kc_open) / n_c else NA
  miss <- function(f, given, train) f * given / (train + f * given)   # the share of the trees of the window that is missing
  ci_lo <- ci(k_win, n); ci_hi <- ci(k_win + k_open, n); cic_lo <- ci(kc_win, n_c); cic_hi <- ci(kc_win + kc_open, n_c)
  secs <- R$secs
  txt <- c(txt, sprintf("== %s: %d of %d chosen draws done: %d of the %d draws given up at the emergency brake, %d of the %d at the time limit (new limit %g living lineages, %g s)",
                        model, nrow(Rall), n_planned, n, n_given, nrow(Rt), n_time, rr[[1]]$max_lineages, rr[[1]]$time_limit),
           "outcome of the re-simulation of the draws given up at the emergency brake:", paste0("  ", names(out), ": ", as.integer(out), " (", pct(as.integer(out) / n), ")"),
           if (nrow(Rt)) paste0("the draws given up at the time limit: ", paste(Rt$outcome, collapse = ", ")) else NULL,
           sprintf("share of the draws given up that give a tree of the window: at least %s (95%% interval %s to %s), at most %s (%s to %s) if all draws that are still open (%d) would give one",
                   pct(f_lo), pct(ci_lo[1]), pct(ci_lo[2]), pct(f_hi), pct(ci_hi[1]), pct(ci_hi[2]), k_open),
           sprintf("training trees: %d, of which %d (%s) in the corner (%s > 15, lambda < 0.003); draws given up at the emergency brake: %d, of which %d in the corner",
                   n_train, n_train_c, pct(n_train_c / n_train), bpar, n_given, n_given_c),
           sprintf("in the corner (%d re-simulated draws): a tree of the window from %s to %s of them; missing share of the trees of the window in the corner: %s to %s (95%% intervals: %s to %s)",
                   n_c, pct(fc_lo), pct(fc_hi), pct(miss(fc_lo, n_given_c, n_train_c)), pct(miss(fc_hi, n_given_c, n_train_c)),
                   pct(miss(cic_lo[1], n_given_c, n_train_c)), pct(miss(cic_hi[2], n_given_c, n_train_c))),
           sprintf("missing share of all trees of the window: %s to %s", pct(miss(f_lo, n_given, n_train)), pct(miss(f_hi, n_given, n_train))),
           if (k_win > 0) sprintf("trees of the window that were found: %d; tips: median %d, range %d to %d; living lineages at the end: median %.3g, largest %.3g",
                                  k_win, as.integer(stats::median(R$tips[R$outcome == "window"])), min(R$tips[R$outcome == "window"]), max(R$tips[R$outcome == "window"]),
                                  stats::median((R$n_good + R$n_incipient)[R$outcome == "window"]), max((R$n_good + R$n_incipient)[R$outcome == "window"])) else "no tree of the window was found",
           sprintf("time per draw: median %.0f s, mean %.0f s, largest %.0f s; peak memory of a task: up to %.1f GB; early-rejection bound failures: %d",
                   stats::median(secs), mean(secs), max(secs), max(Rall$peak_gb, na.rm = TRUE), sum(Rall$early_violations)),
           sprintf("re-simulating all %d draws given up at the emergency brake would take about %.0f core-hours (from the mean time per draw)",
                   n_given, n_given * mean(secs) / 3600), "")
  saveRDS(list(results = Rall, M = M, sample = smp, n_train = n_train, n_train_corner = n_train_c, n_given = n_given, n_given_corner = n_given_c),
          file.path(run, "rerun", paste0("rerun_results_", model, ".rds")))
}
writeLines(txt, file.path(run, "rerun", "rerun_summary.txt")); cat(txt, sep = "\n")
