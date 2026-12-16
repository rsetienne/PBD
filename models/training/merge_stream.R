# Merge the pool files of the simulation tasks into the binary files for training, without holding all trees in memory.
#   Rscript merge_stream.R <full|equal_b> <pool folder> <output folder> <number of training tasks>
# Training pools pool_<model>_000.rds ... pool_<model>_<ntasks-1>.rds (in this order); the check pool pool_<model>_<ntasks>.rds goes last.
# Writes: X.bin (n x 69 float32, row-major), Z.bin (n x D float32; z = ln(rate per crown age)), dims.txt ("n 69 D n_train"),
#         meta_train.rds, meta_check.rds (seed, rates, tips, ...), check_brts.rds (branching times of the check trees), sim_summary.rds, bad_draws.rds,
#         prior.rds, data_summary.txt.
suppressMessages(library(PBD))
a <- commandArgs(TRUE); model <- a[1]; pd <- a[2]; out <- a[3]; nt <- as.integer(a[4])
source("prior_def.R"); pr <- prior_of(model); D <- length(pr$par); fn <- pbd_nn_feature_names(); nf <- length(fn)
files <- file.path(pd, sprintf("pool_%s_%03d.rds", model, 0:nt)); stopifnot(all(file.exists(files)))
dir.create(out, showWarnings = FALSE, recursive = TRUE)
cx <- file(file.path(out, "X.bin"), "wb"); cz <- file(file.path(out, "Z.bin"), "wb")
meta <- vector("list", nt + 1); stats <- vector("list", nt + 1); nrows <- integer(nt + 1); zs1 <- rep(0, D); zs2 <- rep(0, D); ntot <- 0; tsv <- character(0)
metacols <- c("seed", pr$par, "tips", "n_good", "n_incipient", "tries", "secs"); bad <- vector("list", nt + 1)
for (i in seq_along(files)) {
  res <- readRDS(files[i]); stopifnot(res$model == model); M <- res$M; n <- nrow(M); stopifnot(!anyNA(M))
  Z <- log(M[, pr$par, drop = FALSE]); X <- M[, fn, drop = FALSE]
  stopifnot(all(is.finite(X)), all(is.finite(Z)), all(M[, "tips"] >= MIN_TIPS & M[, "tips"] <= MAX_TIPS))
  writeBin(as.numeric(t(X)), cx, size = 4); writeBin(as.numeric(t(Z)), cz, size = 4)
  meta[[i]] <- M[, metacols, drop = FALSE]; nrows[i] <- n; tsv <- c(tsv, res$treestats_version)
  if (i <= nt) { zs1 <- zs1 + colSums(Z); zs2 <- zs2 + colSums(Z^2); ntot <- ntot + n }
  stats[[i]] <- data.frame(file = basename(files[i]), accepted = n, draws = res$draws, t(res$counts), big_retries = if (is.null(res$big_retries)) NA else res$big_retries,
                           early_rejects = if (is.null(res$early_rejects)) NA else res$early_rejects,
                           early_violations = if (is.null(res$early_violations)) NA else res$early_violations,
                           seconds = res$secs, seed0 = res$seed0)
  if (length(res$bad)) bad[[i]] <- do.call(rbind, res$bad)
  if (i == nt + 1) saveRDS(res$brts, file.path(out, "check_brts.rds"))
  cat(sprintf("%s: %d trees\n", basename(files[i]), n))
}
close(cx); close(cz)
if (length(unique(tsv)) > 1) warning("the pool files were made with different versions of treestats: ", paste(unique(tsv), collapse = ", "))
seeds <- unlist(lapply(meta, function(m) m[, "seed"])); if (anyDuplicated(seeds)) stop("duplicate seeds in the pools")
n_train <- sum(nrows[1:nt]); n_all <- sum(nrows)
writeLines(paste(n_all, nf, D, n_train), file.path(out, "dims.txt"))
saveRDS(do.call(rbind, meta[1:nt]), file.path(out, "meta_train.rds")); saveRDS(meta[[nt + 1]], file.path(out, "meta_check.rds"))
S <- do.call(rbind, stats); saveRDS(list(per_file = S, treestats_version = unique(tsv)), file.path(out, "sim_summary.rds"))
saveRDS(do.call(rbind, bad), file.path(out, "bad_draws.rds"))   # draws given up (emergency brake, time limit, no surviving clade, statistic not finite)
saveRDS(c(pr, list(model = model, min_tips = MIN_TIPS, max_tips = MAX_TIPS, max_species = MAX_TIPS, species_stop = SPECIES_STOP, max_lineages = MAX_LINEAGES, time_limit = TIME_LIMIT, sampling = SAMPLING, cond = COND,
                   feature_names = fn, treestats_version = unique(tsv)[1])), file.path(out, "prior.rds"))
tot <- colSums(S[, setdiff(names(S), c("file", "seed0"))], na.rm = TRUE)
zm <- zs1 / ntot; zsd <- sqrt(zs2 / ntot - zm^2)
txt <- c(sprintf("model %s: %d training trees + %d check trees (%d rows); treestats %s", model, n_train, nrows[nt + 1], n_all, paste(unique(tsv), collapse = ",")),
         sprintf("draws %d, accepted %d (%.1f%%); rejected: fewer than %d tips %d, more than %d tips %d (of them found early: %d), emergency brake at %g lineages %d, no surviving clade %d, time limit %d, statistic not finite %d; time %.1f core-hours",
                 tot[["draws"]], tot[["accepted"]], 100 * tot[["accepted"]] / tot[["draws"]], MIN_TIPS, tot[["small"]], MAX_TIPS, tot[["large"]] + tot[["many_species"]], tot[["many_species"]],
                 MAX_LINEAGES, tot[["many_lineages"]], tot[["no_survival"]], tot[["time_limit"]], tot[["nonfinite"]], tot[["seconds"]] / 3600),
         sprintf("attempts repeated after an early stop for too many species: %d; attempts repeated by the early rejection: %d; failures of its bound (should be 0): %d",
                 as.integer(tot[["big_retries"]]), as.integer(tot[["early_rejects"]]), as.integer(tot[["early_violations"]])),
         paste("rates:", paste(pr$par, collapse = " ")),
         "mean of ln(rate) in the training trees:", paste(round(zm, 3), collapse = " "), "   (prior alone):", paste(round(pr$meanlog, 3), collapse = " "),
         "sd of ln(rate):", paste(round(zsd, 3), collapse = " "), "   (prior alone):", paste(round(pr$sdlog, 3), collapse = " "))
writeLines(txt, file.path(out, "data_summary.txt")); cat(txt, sep = "\n")
